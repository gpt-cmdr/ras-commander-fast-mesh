# face_centric performance profile (RAS2025 mesher), 2026-11-22

This note profiles the `face_centric` mesher (RAS2025 behavior, `src/face_centric/`) and its
7.0.1 HDF export at `origin/main` `2bc4a6b`. It measures the run time and memory of each mesh
layout from 1k to 2M cells and splits each run into pipeline stages. It then ranks the hot
spots, estimates the gain of each fix and says whether the fix can keep every output byte
identical. No meshing code was changed. This branch adds a `profiling` build profile and the
harness in [`tools/fc-profile`](../tools/fc-profile/README.md).

**Follow-up (2026-11-23):** phases 1 to 3, the exact parallel steps and parallel HDF compression
are implemented with byte-identical output: 1.5× in wall time on generate and 1.4× on export.
See [face-centric-speedups](face-centric-speedups.md) for the results and what limits further
speed-up.

## Summary

- **The mesher scales about linearly.** Above 25k cells, CPU time grows as cells^0.9 to
  cells^1.2 on every layout except the quad channel, whose fixed-cost harmonic solve makes it
  sublinear (cells^0.5) up to 700k cells. The v5 accelerations removed the super-linear refine
  path: `nods` now takes 25 CPU-s at 832k cells.
- **Typical cost, raw paving:**
  - 1.0M triangular cells: `generate` takes 9.5 CPU-s, the validator 5.0 and the HDF write
    with read-back 6.5.
  - 1.1M cells of the mixed quad + Cartesian + hole layout: `generate` takes 25 CPU-s.
  - Peak working set is 0.5 to 1.6 KB per cell: 532 MB at 1M triangles, 1.4 GB at 877k
    Cartesian cells.
- **The `Default()` recipe triples the triangular cost.** tri_square at 237k cells takes
  2.0 CPU-s in `generate` raw and 8.6 with `Default()`; the sliding-mesh smoothing is 73% of
  that run. Most of that time is in allocation: `cell_area` builds a `Vec` on every call.
- **Allocation is the largest single cost.** The Windows heap takes 14% to 35% of all CPU
  time. Tens of millions of small, short-lived `Vec`s and SipHash maps are created, for
  example 44.6M blocks for one 237k-cell `Default()` mesh.
- **Hot spots, ranked by the CPU they would save, all fixable without changing output:**
  1. the `Default()` recipe's allocations;
  2. a global allocator and hasher swap;
  3. `table_layout::derive_with` (8% to 24% of export runs; run twice);
  4. Cartesian `FaceIndex` and `cell_skew` (up to 30% of Cartesian runs);
  5. `QuadMap::build_cubic` locating every TIN vertex twice by a walk (37% of a 41k-cell
     quad run);
  6. the validator;
  7. `split_parts` rebuilding a topology for every candidate strip;
  8. paver and TIN cavity allocations;
  9. the HDF5 read-back.

  Only the harmonic solve's algorithm (IC(0)-PCG) and the walk start points of the RAS2025
  TIN locator are pinned to RAS2025's arithmetic. Changing either would break the bit-exact
  parity cases.
- **Expected effect of the byte-identical plan:** about 1.6× less CPU for raw triangular and
  inference meshes, 2 to 3× for `Default()` meshes, 1.4× for Cartesian meshes, and 1.3 to 1.5×
  for quad channels (see [Optimization plan](#optimization-plan)).
- **Compared with RAS2025 itself on the same inputs** (`ras geometry generate-mesh`, headless;
  the cell counts agree to within 0.5%):
  - face_centric is 1.3 to 2.0× faster in wall time at 117k to 237k cells, and 1.9 to 49× at
    1k to 50k cells.
  - RAS2025 is mostly single-threaded (about one core, and 1.4 cores on the quad channel).
- **Compared with HEC-RAS 7.0.1:** `Ras.exe`'s geometry compile took 125 to 336 s for 122k to
  1.5M cells in docs/benchmarks.md. That compile is not mesh-only, so no like-for-like ratio
  exists. face_centric generates 1M cells in 10 to 25 CPU-s.

## Method

### Host, load and binaries

- **Host:** Intel i7-11700K (8 cores, 8 logical processors), 47.9 GB RAM, Windows 11 Pro for
  Workstations. Inputs and outputs were on local `I:`.
- **Session:** 2026-11-22, from 21:11 to about midnight.
- **Load:** the workstation was shared and saturated. Before most runs, CPU load over 1 s was
  100%:
  - the timing pass: 156 runs, median 100%, minimum 39%;
  - the export pass: mean 70%;
  - the `Default()` and RAS2025 passes: mean 89 to 90%.

  The driver waited up to 10 s (30 s in the profile pass) for load under 90% before each
  run, and recorded the processes running alongside it. Throughout, about a dozen other
  agents' Python drivers, pytest and MCP servers, plus `cargo`/`rustc`/`link` builds, were
  running. During 98 of the 156 timing runs, another agent's `ras-commander-fast-mesh`
  (`perf_identity.py`, profiling the 7.0.1 mesher) was running too, and `bench_legacy` and
  `Ras.exe`/`RasProcess.exe` ran during some runs. Heavy runs here were staggered: the
  RAS2025, timing, export and profile passes never overlapped each other.
- **Wall time is not reliable here.** The same run's wall time varied up to 4× against its
  CPU time. The tables therefore give main-thread CPU seconds (`GetThreadTimes`) beside the
  wall median, and the scaling exponents and stage splits use CPU time. CPU time is a lower
  bound for wall time on an idle host.
- **Binaries:** `rustc 1.99.1`, `--profile profiling` (release codegen, `overflow-checks`,
  plus debug symbols), `--features hdf5`, single-threaded.
  - `ras-commander-fast-mesh.exe` SHA-256 `BB756947…AB730`.
  - `fc-profile.exe` (the counting-allocator build used for every timing) `F2C4CAB1…862B9`.
- **RAS2025:** `ras.exe` 0.1.0.5048-dev, SHA-256 `75DA18ED…2D19D`
  (a local evidence folder). Only the command-line tools ran; no GUI
  was opened and no Terms prompt appeared.
- **Repeats:** every figure is the median of 3, except the sampled profiles and the RAS2025
  CPU-time check (n=1 each).

### Profilers

- **samply could not run.** samply 0.13 was installed (`cargo install --locked samply`). On
  Windows it records through xperf and ETW, which need the Windows Performance Toolkit (an
  administrator install) and an elevated token. This session runs at medium integrity, and
  samply stopped with "Could not find an xperf installation". `wpr.exe` is present but also
  needs elevation. No ETW-based profiler (samply, WPR/xperf, cargo-flamegraph) can run on this
  account without an administrator.
- **The in-process sampler.** `fc-profile --sample` therefore samples the mesher's main thread
  from a second thread every 1 ms:
  - `SuspendThread`, `GetThreadContext` and an x64 unwind with `RtlLookupFunctionEntry` and
    `RtlVirtualUnwind`, with no allocation while the target is suspended;
  - symbols, including inlined frames, are resolved afterwards with `backtrace` (dbghelp).
  - Each sample is weighted by the main thread's CPU cycles since the previous sample
    (`QueryThreadCycleTime`). On this host the sampler thread itself is starved: about 130
    samples/s instead of 1000. Unweighted wall-clock samples would be biased, while cycle
    weights make the profile proportional to CPU time actually spent.
  - Output is folded stacks (`*.folded`, cycle-weighted; `*.samples.folded`, counts) for
    `inferno-flamegraph`. Runs under about 0.2 CPU-s have too few samples to split, so only
    their stage timers are used.
- **Heap.** Every timing run used a counting global allocator: heap peak and allocation count
  per stage.
  - dhat-rs 0.3.3 (`--features dhat-heap`) produced valid totals: bytes, blocks and the
    global peak.
  - On this Windows build dhat recorded no backtraces (every program point has an empty frame
    list), so allocation sites come from the CPU samples instead: the time under
    `RtlAllocateHeap`/`RtlFreeHeap`/`RtlSizeHeap`, grouped by their caller.
- **Harness overhead.** The counting allocator costs CPU. Against the CLI (`face-centric`)
  on the same inputs, 3 interleaved runs each, the harness used 7% (tri_square ×16,
  Cartesian ×16) to 14% (channel_quad ×8.7) more process CPU. The meshes were the same (equal
  cell counts; the harness calls the same library functions as the CLI). The stage tables
  come from the harness and are therefore an upper bound by that margin.

### Inputs

`tools/fc-profile/make_inputs.py` writes 52 inputs to a local evidence folder.
Each one divides every spacing, region size, dx and dy of a source by a factor (as
the corpus harness does) and keeps `count` arcs. The factors are chosen so that each
layout reaches about 10k, 50k, 200k and 1M cells.

| Layout | Source | Sizes (cells) |
|---|---|---|
| all-triangle (RAS2025 paver) | `ras2025/tri_square` | 938 to 1,954,356 |
| unset-arc size inference | `ras2025/unset_arcs` | 1,234 to 518,536 |
| blank arcs and region (inference) | isolation `v5/i_blank_both` | 859 to 910,325 |
| Cartesian region (30° rotation) | `ras2025/cart_rotated` | 918 to 876,756 |
| quad channel + triangular floodplains | `ras2025/channel_quad` | 3,304 to 683,861 |
| quad + Cartesian + hole + 2 floodplains | `floodplain_channel` | 2,135 to 1,126,366 |
| the same, no `default_spacing` (inferred floodplain sizes) | `nods` (as in v5) | 1,924 to 831,978 |
| hole tied to the perimeter | `ras2025/hole_square` | 1,218 to 805,776 |
| part with a hole plus a second part | isolation `v5/m_part_with_hole` | 1,136 to 917,694 |
| Fix Conceptual Mesh | synthetic `fix_grid`: k horizontal and k vertical breaklines that cross without nodes, `fix_conceptual: true` (k = 4 to 32; 32 gives 1,024 crossings, 64 split arcs) | 5,368 to 468,142 |

On today's `main`, nods ×5 meshes 24,903 cells. The v5 table's 21,903 is from an earlier
build; the old and new inputs mesh identically.

For RAS2025, `tools/fc-profile/make_ras2025_set.py` copies 19 of these inputs with
`options.recipe = "Default()"`. `build_reference.py` writes RAS2025's `Default()` recipe for
every region, so both meshers do the same work. The copies of channel_quad carry its scaled
`.ras2025.json` sidecar (quad size 25 ft / factor).

## Timing and scaling

`fc-profile <input>` does generate and validate, the work of the `face-centric` CLI command.
CPU is the main thread's. Each stage column is the median CPU-s of that stage. Peak WS is the
process peak working set. The full 52-row table is in [Appendix A](#appendix-a-all-timing-runs).

| Layout | Input | Cells | Wall s | CPU s | read | generate | validate | Peak WS MB |
|---|---|---|---|---|---|---|---|---|
| all-triangle | `tri_square_x3.3` | 10,052 | 0.97 | 0.09 | 0.00 | 0.06 | 0.03 | 13 |
| | `tri_square_x16` | 236,866 | 13.9 | 3.00 | 0.00 | 1.97 | 1.03 | 132 |
| | `tri_square_x33` | 1,006,072 | 26.1 | 14.4 | 0.00 | 9.47 | 4.97 | 532 |
| | `tri_square_x46` | 1,954,356 | 50.5 | 29.7 | 0.00 | 18.9 | 10.8 | 1022 |
| unset-arc inference | `unset_arcs_x14` | 117,758 | 4.71 | 1.72 | 0.00 | 1.22 | 0.48 | 72 |
| | `unset_arcs_x30` | 518,536 | 21.3 | 8.03 | 0.00 | 5.73 | 2.30 | 282 |
| blank arcs and region | `i_blank_both_x36` | 910,325 | 13.9 | 12.0 | 0.00 | 8.00 | 4.02 | 483 |
| Cartesian | `cart_rotated_x7.3` | 43,817 | 3.08 | 1.91 | 0.00 | 1.80 | 0.11 | 80 |
| | `cart_rotated_x16` | 207,389 | 17.3 | 6.91 | 0.00 | 6.17 | 0.69 | 344 |
| | `cart_rotated_x33` | 876,756 | 34.8 | 26.5 | 0.01 | 20.6 | 3.27 | 1406 |
| quad channel | `channel_quad_x4` | 41,014 | 20.6 | 5.16 | 0.00 | 5.05 | 0.11 | 77 |
| | `channel_quad_x8.7` | 183,230 | 22.9 | 9.03 | 0.00 | 8.31 | 0.70 | 156 |
| | `channel_quad_x17` | 683,861 | 28.2 | 19.8 | 0.00 | 16.7 | 3.17 | 428 |
| quad + Cartesian + hole | `floodplain_channel_x10` | 111,464 | 9.20 | 7.33 | 0.00 | 6.98 | 0.38 | 124 |
| | `floodplain_channel_x20` | 422,623 | 27.0 | 16.5 | 0.00 | 14.7 | 1.78 | 318 |
| | `floodplain_channel_x33` | 1,126,366 | 35.4 | 30.4 | 0.00 | 25.2 | 4.34 | 755 |
| no default spacing | `nods_x20` | 315,990 | 25.4 | 13.7 | 0.00 | 12.4 | 1.25 | 267 |
| | `nods_x33` | 831,978 | 41.0 | 29.4 | 0.00 | 25.3 | 4.05 | 622 |
| hole | `hole_square_x30` | 805,776 | 21.5 | 13.1 | 0.00 | 8.86 | 4.19 | 432 |
| part with hole + part | `m_part_with_hole_x31` | 917,694 | 48.3 | 13.5 | 0.00 | 9.09 | 4.36 | 488 |
| Fix Conceptual Mesh | `fix_grid_k32` | 468,142 | 24.4 | 7.06 | 0.00 | 5.34 | 1.72 | 242 |

**Scaling exponents.** These are least-squares slopes of log(time) on log(cells), over the
sizes of at least 25k cells:

| Layout | CPU exponent | Wall exponent | Range (cells), sizes |
|---|---|---|---|
| all-triangle | 1.12 | 0.84 | 49k to 1.95M, 4 |
| unset-arc inference | 1.11 | 0.78 | 27k to 519k, 3 |
| blank arcs and region | 1.09 | 0.51 | 42k to 910k, 3 |
| Cartesian | 0.88 | 0.81 | 44k to 877k, 3 |
| quad channel | 0.48 | 0.11 | 41k to 684k, 3 |
| quad + Cartesian + hole | 0.69 | 0.39 | 31k to 1.13M, 4 |
| no default spacing | 0.60 | 0.66 | 86k to 832k, 3 |
| hole | 1.11 | 0.75 | 38k to 806k, 3 |
| part with hole + part | 1.15 | 0.88 | 42k to 918k, 3 |
| Fix Conceptual Mesh | 1.19 | 0.98 | 120k to 468k, 2 |

- **Read the CPU column.** The wall exponents swing with the host's load; for example, the
  41k-cell channel_quad run took 20.6 s wall for 5.2 CPU-s.
- **The quad layouts are sublinear.** The quad region's harmonic map and its PCG solve are a
  large cost that grows far more slowly than the cell count:
  - 4.7 CPU-s at 41k cells, 6.6 at 183k and 8.7 at 684k (the quad share of the sampled
    `generate` CPU);
  - the triangular, Cartesian and recipe parts grow linearly and take over above about 500k.
- **The exponent of about 1.1** on the triangular layouts holds over each size step: 1.08 from
  237k to 1M and 1.09 from 1M to 2M. `generate` (1.04 to 1.09) and the validator (1.09 to 1.17)
  both grow this way. No stage shows an algorithmic super-linear term; the likely cause is
  memory locality in larger working sets.

### Stage split

The sampled pass ([profile.jsonl](#evidence)) splits `generate`'s CPU by the outermost
face_centric frame below `generate`:

- **disc:** `discretize`.
- **size:** `ras::infer`, `ras::sizefn`, the inherited-size search.
- **paver:** `ras_pave_face`, `ras::paver`, `ras::tin`.
- **quad:** `ras::quadmap`, `quadbank`, `quadpatch`, `laplace` and the structured quad code.
- **cart:** `ras::cartesian`, `cartesian_cleanup`.
- **CDT/refine:** `mesh::` and spade (lattice, refinement, smoothing and the final CDT
  labelling).
- **recipe:** `cleanup`, `ras::recipe`. The `Default()` recipe runs inside the paver call; it
  is counted here.
- **cells/centres:** `cells`, `curved`, `MeshTopology::from_cells`, `quality`.

Shares of `generate` CPU (· is under 0.5%):

| Input | Cells | generate CPU s | disc | size | paver | quad | cart | CDT/refine | recipe | cells/centres | other |
|---|---|---|---|---|---|---|---|---|---|---|---|
| `tri_square_x16` | 236,866 | 1.97 | · | 3% | 48% | · | · | 13% | · | 28% | 8% |
| `tri_square_x46` | 1,954,356 | 18.9 | · | 3% | 40% | · | · | 16% | · | 34% | 8% |
| `tri_square_x16` with `Default()` | 236,866 | 8.55 | · | 1% | 9% | · | · | 2% | 81% | 5% | 2% |
| `unset_arcs_x14` with `Default()` | 117,758 | 4.09 | · | 7% | 11% | · | · | 2% | 75% | 4% | 2% |
| `channel_quad_x8.7` with `Default()` | 183,382 | 11.2 | · | 3% | 5% | 46% | · | 2% | 39% | 5% | 1% |
| `cart_rotated_x16` with `Default()` | 207,389 | 5.48 | · | 2% | · | · | 80% | 9% | · | 7% | 3% |
| `unset_arcs_x30` | 518,536 | 5.73 | · | 20% | 39% | · | · | 11% | · | 23% | 6% |
| `i_blank_both_x36` | 910,325 | 8.00 | · | 7% | 40% | · | · | 15% | · | 31% | 8% |
| `cart_rotated_x16` | 207,389 | 6.17 | · | 2% | · | · | 80% | 9% | · | 7% | 3% |
| `cart_rotated_x33` | 876,756 | 20.6 | · | 2% | · | · | 73% | 11% | · | 10% | 4% |
| `channel_quad_x4` | 41,014 | 5.05 | · | 2% | 2% | 94% | · | 1% | · | 2% | · |
| `channel_quad_x17` | 683,861 | 16.7 | · | 6% | 16% | 52% | · | 5% | · | 17% | 3% |
| `floodplain_channel_x10` | 111,464 | 6.98 | · | 3% | 4% | 68% | 19% | 2% | · | 3% | 1% |
| `floodplain_channel_x33` | 1,126,366 | 25.2 | · | 8% | 13% | 21% | 30% | 6% | · | 17% | 3% |
| `nods_x33` | 831,978 | 25.3 | · | 8% | 11% | 26% | 35% | 5% | · | 12% | 3% |
| `hole_square_x30` | 805,776 | 8.86 | · | 7% | 47% | · | · | 12% | · | 27% | 7% |
| `m_part_with_hole_x31` | 917,694 | 9.09 | · | 8% | 44% | · | · | 13% | · | 28% | 7% |
| `fix_grid_k32` | 468,142 | 5.34 | · | · | · | · | · | 74% | · | 20% | 6% |

- **Discretization** stays under 0.5% everywhere. Arc counts grow only with the perimeter.
- **Fix Conceptual Mesh is cheap.** The fix (1,024 crossings; 68 arcs become 2,116, 64 of
  them split) does not register: `fix::` frames take 0.0% of the samples. Its triangular region takes the
  lattice path, so CDT/refine dominates.
- **CDT/refine on paved meshes** (13% to 16% of tri_square) is the final CDT build, labelling
  and classification that runs even when every triangular region was paved:
  `ras_paved_regions` 1, `refine_passes` 0.

### Export to a 7.0.1 geometry HDF

The `face-centric-export` path is `generate`, then `split_parts`, then the write: 7.x table
derivation, HDF5 write with gzip-1 chunks, then a read-back that verifies the write. The
`into` mode replaces area `BaldEagleCr` in a copy of BaldEagleDamBrk `g09.hdf` (11.7 MB, from
the public HEC example; local copy `prof2025-data\src_g09.hdf`). The table gives medians of 3,
in CPU-s.

| Input | Cells | Areas written | Mode | split_parts | write + verify | write + verify, wall | Peak WS MB |
|---|---|---|---|---|---|---|---|
| `tri_square_x7.3` | 49,226 | 1 | standalone / into | 0.02 / 0.00 | 0.28 / 0.31 | 0.32 / 0.37 | 64 / 66 |
| `unset_arcs_x14` | 117,758 | 1 | standalone / into | 0.02 / 0.00 | 0.72 / 0.66 | 0.76 / 0.67 | 125 / 128 |
| `hole_square_x14` | 177,390 | 2 | standalone / into | 0.45 / 0.39 | 1.12 / 1.11 | 1.18 / 1.12 | 172 / 172 |
| `channel_quad_x8.7` | 183,230 | 1 | standalone / into | 0.02 / 0.02 | 1.12 / 1.09 | 1.15 / 1.11 | 191 / 196 |
| `cart_rotated_x16` | 207,389 | 1 | standalone / into | 0.03 / 0.02 | 1.03 / 0.97 | 1.11 / 0.99 | 344 / 344 |
| `m_part_with_hole_x15` | 215,788 | 3 | standalone / into | 0.38 / 0.30 | 1.30 / 1.38 | 1.30 / 1.43 | 169 / 150 |
| `tri_square_x16` | 236,866 | 1 | standalone / into | 0.02 / 0.02 | 1.41 / 1.34 | 1.68 / 1.39 | 230 / 235 |
| `tri_square_x33` | 1,006,072 | 1 | standalone / into | 0.09 / 0.09 | 6.47 / 6.14 | 7.54 / 6.31 | 870 / 887 |

- **The write costs about 6 µs per cell**, and `into` costs about the same as standalone. At
  1M cells the write and read-back take 6.1 to 6.5 CPU-s.
- **Composition of the write**, from the sampled 1M-cell tri_square run:
  - `export::writer::prepare` is 15% of all CPU, almost all of it `table_layout::derive_with`;
  - closing the HDF5 objects, which flushes the gzip-1 chunks, is 6%;
  - `write_with` is 6%;
  - the read-back (`reader::read_area` in `verify_area`) is 4% to 11%;
  - zlib's `deflate_fast`/`longest_match` and `inflate_fast` are the leaf frames under them.
- **Wall time above CPU.** With an idle disk, wall time stays close to CPU time. Under load,
  the standalone write's wall time ran above its CPU time (1.68 against 1.41 s at 237k), from
  file I/O.
- **Holes and parts:** `split_parts` costs 0.3 to 0.45 CPU-s at 180k to 220k cells. It builds
  a full topology `subset` (`MeshTopology::from_cells`) for every candidate strip; that is
  9.4% of the sampled hole_square ×30 run.

### Memory

| Input | Cells | Peak WS (generate + validate) | dhat (standalone export run): total allocated, blocks, live at the global peak |
|---|---|---|---|
| `tri_square_x16` | 236,866 | 132 MB | 1,371 MiB in 10.96M blocks; 197 MiB |
| `tri_square_x16`, `Default()` | 236,866 | 132 MB | 3,287 MiB in 44.6M blocks; 197 MiB |
| `cart_rotated_x16` | 207,389 | 344 MB | 3,347 MiB in 37.6M blocks; 348 MiB |
| `channel_quad_x8.7` | 183,230 | 156 MB | 1,854 MiB in 11.5M blocks; 167 MiB |
| `m_part_with_hole_x15` | 215,788 | 124 MB | 1,540 MiB in 11.3M blocks; 166 MiB |
| `tri_square_x46` | 1,954,356 | 1022 MB | – |
| `cart_rotated_x33` | 876,756 | 1406 MB | – |

- **Peak memory:** about 520 B per cell for triangular meshes and 1.6 KB per cell for
  Cartesian ones. The Cartesian mesher builds the whole oversized rotated grid (a `DMesh` of
  half-edge lists) before clipping it.
- **Allocation churn:** total allocation is 7 to 17× the live peak, and 46 to 188 blocks are
  allocated per cell. The CPU samples show where that churn costs time; see the hot spots.

## Flame-graph summaries

Rendered SVGs are kept with the evidence (`prof2025-data\flame\*.svg`, cycle-weighted,
`inferno-flamegraph`). The paths below are inclusive shares of the whole sampled run, which
includes validate, `split_parts` and the standalone write.

- **tri_square ×33 (1M cells, raw):**
  - `ras_pave_face` → `Paver::run` 18% (`Tin::insert` and `fill_cavity` 7.6% self, the heap
    `pop` 2.3%, `EdgeSet::contains` 1.9%, `Tin::locate` 1.8%);
  - `validate::validate` 22%, of which 12% is a second `table_layout::derive_with`;
  - `export::writer::prepare` 15% (`derive_with`) and HDF5 close/write 12%;
  - `MeshTopology::from_cells` 4%, `curved::cell_faces` 3.9%, `quality::measure` 3.3%;
  - `mesh::refine` (CDT and classification) 3.9%.
- **tri_square ×16 with `Default()`:** `ras::recipe` is 73% of the run. The time is in
  `SlidingMesh::cell_area` (14.5% self, plus its `Vec` collection 10.3% and closure 5.6%), the
  `fold` inside `cell_area` (16.6%), `half_edges` (11.6%) and `scaled_point` (8.0%). 14.5% of
  the run is in the allocator under `cell_area` alone.
- **cart_rotated ×33:**
  - `ras::cartesian::generate` 52% (`FaceIndex::new` 13.8% self, `keys` 2.2%, `add_face`
    3.9%, `node_loss` 3.0%, `gaps` 2.5%);
  - `cartesian_cleanup` `cell_skew` 5.7%;
  - in the `Default()` run, 35% of the CPU is the allocator, and `DMesh::cell_skew` causes
    10.6% of it.
- **channel_quad ×4 (41k):** `QuadMap::build` dominates the run:
  - `build_cubic`'s two vertex-location loops (`Tin::locate`) 37.4%;
  - `solve_laplacian` with `Ic::apply` 21.7%;
  - `QuadMap::forward` → `locate_zm`, from the patch's `t` map, 11.8%.

  At ×17 (684k) these fall to 8.4%, 5% and 8.6%, and paver, validate and export take over.
- **unset_arcs ×30:** `ras::sizefn` builds the global size function:
  - `telescope`'s `Tin::locate` 6.1%;
  - `SizeFunction::query` from `Paver::target_radius` 2.5%;
  - paver 39% of `generate`.
- **hole_square ×30:** as tri_square, plus `split_parts` 15% (`subset` → `from_cells` 9.4%).
- **fix_grid k32:** `mesh::classify_with` 15.6% (refine 11.5%, smooth 4.2%),
  `SampleTree::min` 3.3%, spade insertion; `fix::` 0%.

## Ranked hot spots

Gains are estimates from the measured shares and the cost of the code in question. "Exact"
means the change can keep every mesh, dump and HDF byte-identical: it changes data
structures, allocation or redundancy, not the floating-point operations or their order.

| # | Hot spot | Where it matters (measured share) | Change | Estimated gain | Byte-identical? |
|---|---|---|---|---|---|
| 1 | `ras::recipe::SlidingMesh` smoothing allocates per call: `cell_area` collects a `Vec<Point>` for every cell and is called twice per half-edge in `scaled_point`; `half_edges` returns a new `Vec`; `valid_move` re-sorts by `atan2` bearing on every move | `Default()` meshes: 81% of `generate` for tri_square ×16 (8.6 CPU-s), 75% for unset_arcs ×14, 39% for channel_quad ×8.7 | Sum the shoelace terms over `cell_faces` in the same order without collecting; fill `half_edges` into a reused buffer; cache each node's bearing order between moves; optionally cache cell areas per sweep, recomputed when a node of the cell moves | recipe 2 to 3× faster: −40% to −50% of `Default()` totals | **Exact.** The same arithmetic in the same order |
| 2 | Windows heap and SipHash everywhere: 14% to 35% of all CPU in `RtlAllocateHeap`/`RtlFreeHeap`/`RtlSizeHeap`; many `HashMap<(u32,u32),_>` with `RandomState` | every layout; worst in Cartesian (35%) and `Default()` (25%) | A faster global allocator (for example mimalloc) in the binaries; `FxHashMap`/`FxHashSet` (or `ahash`) for integer keys | −8% to −15% overall, on top of the targeted fixes | **Exact.** Allocation addresses never reach the output. Output is deterministic under per-process random SipHash seeds, so no output depends on hash iteration order; the parity and dump comparison checks that |
| 3 | `table_layout::derive_with`: SipHash edge lookup for every cell edge, a `Vec` per cell and per facepoint, built twice per CLI run (in `validate` and in the export's `prepare`) | 8% to 24% of export runs; 12% of all CPU inside `validate` at 1M | Flat CSR tables; an integer-hash or sorted lookup (the `MeshTopology` faces already know their cells); derive once and pass the tables to both validate and write | derive 2 to 3×, and one fewer: −10% to −15% of export totals | **Exact.** Lookups are exact; the tables are the same |
| 4 | Cartesian `FaceIndex`: every face of the oversized grid is hashed into 9 or more SipHash buckets, with a new key `Vec` per face; `cell_skew` and `he_out` allocate per call | 8.5% to 16% of Cartesian runs (`FaceIndex::new` + `keys`), plus 10.6% allocator time under `cell_skew` | A dense bucket array over the grid's extent with the same keys (the query result is sorted and deduplicated, so the storage order is invisible); non-allocating `cell_skew` and `he_out` | −20% to −30% of Cartesian region time | **Exact** |
| 5 | `QuadMap::build_cubic` locates every TIN vertex twice with a visibility walk from the previous vertex's triangle: loop 1 for gradients, loop 2 for edge ordinates | 37% of channel_quad ×4, 4% of floodplain ×33 | Loop 2 makes the same locate calls from the same start (t = 0, then the previous result), so it can reuse loop 1's triangles (store `t` per vertex). Loop 2's fan writes are order-independent | −15% to −18% of mid-size quad runs | **Exact** for the reuse. Replacing loop 1's walk is not, because its fan start changes the order of the gradient sums |
| 6 | `validate::validate`: 8% (quad) to 36% (triangular) of the `face-centric` command, cells^1.1 | all layouts | Reuse the derived tables (#3), integer hashing, flatten its per-cell vectors | validate 1.5 to 2×: −10% of `face-centric` totals | **Exact.** The findings are unchanged; the validator stays independent of the mesher |
| 7 | `split_parts` builds `subset()` topologies (`from_cells`) for every queued part and candidate strip, and clones the whole topology for one-loop meshes | 11% to 15% of hole and part export runs | Count perimeter loops and holes on cell sets directly; build topologies only for accepted parts; move instead of clone | split 3 to 5×: −5% to −10% of hole exports | **Exact.** The same decisions in the same order |
| 8 | Paver TIN: `fill_cavity` allocates a `Vec` and two SipHash maps per insertion, `free.contains` scans linearly, and `EdgeSet` uses SipHash | 7% to 10% of all-triangle runs (`insert` + `fill_cavity` + `EdgeSet`) | Small reused buffers and linear maps (a cavity has a handful of edges); FxHash `EdgeSet` | paver −20% to −30%: −8% to −12% of triangular totals | **Exact.** Maps are exact lookups; insertion order is kept |
| 9 | HDF5 read-back verify, and closing (gzip-1 flush) | 4% to 11% (verify), 6% to 12% (close and write) of export runs | Verify against the in-memory tables while writing, or make full read-back optional (`--verify`, on in CI); compression stays (HEC's layout) | −5% to −10% of export totals | **Exact** for the HDF bytes; it changes only what is checked after writing |
| 10 | `Tin::locate` walks in `ras::sizefn` (`telescope`, `query`), `QuadMap::forward`/`reverse` (`locate_zm`) | 6% to 10% (inference), 9% to 14% (quad ×17) | Start each walk from a spatial-grid guess. Accept the result only if it contains the query strictly (all three crosses > 0, where the containing triangle is unique); otherwise rerun the original walk from the original start | −5% to −10% of those runs | **Likely exact.** A strictly interior point has one containing triangle. The exception is the walk's `nxt == prev` oscillation exit, which can return a non-containing triangle; a debug check against the original walk and the parity suite must confirm it never occurs |
| 11 | Cells, topology and centres: `from_cells`, `curved::cell_faces`, `face_polyline`/`ring_points` (allocating `Vec<Point>`), `quality::measure` | 12% to 17% of all CPU at 1M cells | Borrowed slices instead of collected `Vec`s; compute quality once | −5% | **Exact** |
| 12 | `mesh::refine`'s CDT build and classification when every triangular region was paved | 4% to 6.5% of all-triangle runs | Skip the lattice/refine machinery when no region needs it | −4% to −6% | **Must be proven.** If the final cells or their numbering come from this CDT, skipping it changes the output; this needs a study of `generate`'s data flow first |
| 13 | IC(0)-PCG harmonic solve (`solve_laplacian`, `Ic::apply`) | 22% of channel_quad ×4; 5% at ×17 | (a) Reuse the `yv` scratch buffer, hoist bounds checks, fuse the x/r updates. (b) A better ordering, preconditioner or multigrid | (a) −3% to −6%; (b) up to −15% on quad runs | (a) exact; **(b) not:** RAS2025's PCG iterates and dot-product reduction order are reproduced bit for bit for the quad parity cases |
| 14 | Threads: independent regions (paved faces, Cartesian blocks, quad patches) and the post-mesh stages (validate, derive, HDF write) | multi-region and export runs | Run independent work on threads and merge in a fixed order | up to the region count / 2 to 3× on multi-region inputs | Exact if each unit's inputs do not depend on the others' results (the shared size function is built first) and the merge order is fixed. This needs a data-flow audit; RAS2025 itself is single-threaded here |

**What is not a hot spot:**

- discretization, input parsing and the arrangement (each under 0.5%);
- Fix Conceptual Mesh (0.0%);
- size inference outside `sizefn`'s locate (under 2%);
- the `--into` copy (about the same cost as standalone).

## Comparison with RAS2025 and HEC-RAS 7.0.1

### RAS2025 (0.1.0.5048), same inputs, same recipe

- **RAS2025 can be timed headlessly:** `ras.exe geometry generate-mesh <geometry.h5>`, after
  `ras project create`/`add-new` and the conceptual mesh written by `build_reference.py`'s
  writer (`tools/fc-profile/ras2025_time.py`).
- **What its figure includes.** It is the process wall time: .NET start-up (`ras --version`
  takes 0.23 s warm, 2.6 s cold), reading the geometry, meshing, and writing the
  computational mesh into the `.h5`.
- **What ours includes.** Ours is read plus `generate` in-process (harness timers). It
  excludes start-up (under 0.1 s) and any HDF write (about 6 µs per cell, see the export
  table).
- RAS2025 ran with no other heavy job of this session. The load before its runs averaged 89%.

| Input (`Default()`) | RAS2025 cells | Our cells | RAS2025 wall s | RAS2025 process CPU s (n=1, max threads) | Our wall s | Our CPU s | Wall ratio |
|---|---|---|---|---|---|---|---|
| `tri_square_x1` | 938 | 938 | 1.06 | – | 0.02 | 0.02 | 49× |
| `tri_square_x3.3` | 10,052 | 10,052 | 1.88 | – | 0.25 | 0.23 | 7.7× |
| `tri_square_x7.3` | 49,226 | 49,226 | 4.46 | – | 1.83 | 1.52 | 2.4× |
| `tri_square_x16` | 236,866 | 236,866 | 11.7 | 12.7 (14) | 9.02 | 8.55 | 1.3× |
| `unset_arcs_x6.4` | 26,822 | 26,822 | 3.65 | – | 0.80 | 0.67 | 4.6× |
| `unset_arcs_x14` | 117,758 | 117,758 | 8.44 | 8.05 (12) | 5.82 | 4.09 | 1.5× |
| `cart_rotated_x7.3` | 43,817 | 43,817 | 4.39 | – | 1.82 | 1.59 | 2.4× |
| `cart_rotated_x16` | 207,388 | 207,389 | 12.5 | 9.34 (12) | 6.13 | 5.48 | 2.0× |
| `hole_square_x2.9` | 8,306 | 8,266 | 1.65 | – | 0.23 | 0.23 | 7.1× |
| `hole_square_x6.4` | 38,016 | 38,016 | 4.00 | – | 1.21 | 1.19 | 3.3× |
| `channel_quad_x1` | 3,304 | 3,304 | 2.62 | – | 0.24 | 0.25 | 10.8× |
| `channel_quad_x4` | 41,016 | 41,016 | 10.3 | – | 5.28 | 5.05 | 1.9× |
| `channel_quad_x8.7` | 183,379 | 183,382 | 21.4 | 22.6 (24) | 11.8 | 11.2 | 1.8× |

All 19 cases are in the evidence (`ras2025.jsonl`). The process CPU is the last `psutil` poll
before exit, a lower bound.

- **Throughput.** On large inputs, face_centric needs 1.3 to 2× less wall time than RAS2025
  and 1.5 to 2× less CPU. Most of the large ratios at small sizes are RAS2025's start-up and
  file I/O.
- **Threads.** RAS2025's CPU is 0.75 to 0.9× its wall time for the triangular, inference and
  Cartesian inputs, and 1.4× for the quad channel. It meshes on about one core.
- **After the byte-identical plan,** `Default()` meshes would take 3 to 4 CPU-s at 237k cells
  instead of 8.6: about 3× RAS2025's throughput, with the same output as today.
- **Cell counts** agree exactly, or within 0.5%. The small differences (1 cell in Cartesian
  ×16, 3 in quad ×8.7, 40 in hole ×2.9) are the known non-bit-exact cases, magnified by
  scaling. These inputs have no pinned reference.

### HEC-RAS 7.0.1

This session did not run HEC-RAS 7.0.1; another agent was profiling it at the time. The
comparison uses [benchmarks](benchmarks.md) (2026-11-21/22, the same host under similar
load):

| | Cells | Time |
|---|---|---|
| `Ras.exe` 7.0.1 geometry compile, no terrain (San Gabriel LBSG_503 / 505 / 504) | 122k / 291k / 404k | 125 / 176 / 301 s |
| `Ras.exe` 7.0.1 geometry compile, text only (Cummins2D) | 1.5M | 336 s |
| RAS Mapper 7.0.1 `GeomMesh.generate` (davis area2) | 2,705 | 15.3 s |
| fast-mesh `legacy_701` `mesh` stage, stored seeds (Cummins2D) | 1.5M | 59 to 82 s |
| face_centric `generate`, raw (tri_square ×33 / ×46) | 1.0M / 2.0M | 9.5 / 18.9 CPU-s |
| face_centric `generate`, mixed layout (floodplain_channel ×33) | 1.1M | 25 CPU-s |
| face_centric `generate` + 7.0.1 HDF write and verify (tri_square ×33) | 1.0M | 16 CPU-s |

- **No like-for-like ratio.** These are different meshers on different meshes. `Ras.exe`'s
  compile also does structure, 1D and HDF work, and has no mesh-only timer. face_centric
  meshes conceptual inputs, while the 7.0.1 mesher meshes seeds and breaklines.
- **What the numbers do show.** face_centric generates and writes a 1M-cell area in well under
  a minute of CPU. HEC-RAS 7.0.1 needs several minutes of compile for similar cell counts, and
  RAS2025 meshes about 1.5 to 2× slower than face_centric.

## Optimization plan

Every step keeps output byte-identical and is checked by the same protocol:

1. Run the RAS2025 parity test (`tests/face_centric_parity.rs`, 156 pinned cases,
   `FAST_MESH_RAS2025_DIR`); it must report no change.
2. Byte-compare `--dump` and stdout between the old and new builds on:
   - the 156 parity inputs with their recipes;
   - the repository examples;
   - all 52 inputs here, and the 19 `Default()` copies;
   - the 7.0.1 HDF written by `face-centric-export` (standalone and `--into`), at the
     dataset level.
3. Rerun this harness interleaved (`bench.py`, before and after, 3 reps). Report CPU-s per
   stage, because wall time is not stable on this host.

| Phase | Steps (hot spot #) | Expected effect (CPU) | Risk |
|---|---|---|---|
| 1. Allocation and hashing | #1 recipe buffers; #2 FxHash for integer-keyed maps, then the allocator; #8 TIN cavity buffers; #11 borrowed slices | `Default()` −45% to −55%; triangular −15% to −20%; Cartesian −15% | Low. Mechanical; only order-free maps are changed |
| 2. Redundant work | #3 derive once and flatten; #6 validator on the shared tables; #5 reuse loop 1's triangles in `build_cubic`; #7 `split_parts` on cell sets; #9 in-memory verify | export −20% to −25%; mid-size quad −15%; holes −5% to −10% | Low to medium. #9 changes what is verified, so keep full read-back in CI |
| 3. Cartesian | #4 dense face index; non-allocating `cell_skew`/`he_out`; then profile again | Cartesian region −25% to −35% | Low |
| 4. Studies (each its own PR after proof) | #10 guessed walk starts with a strict-containment check; #12 skipping refine on fully paved meshes; #13a PCG micro-work; #14 threads for independent regions and post-mesh stages | 5% to 15% each; threads 2 to 3× on multi-region inputs | Medium. Each needs a proof or a debug equivalence check against the original path |
| Not recommended | #13b another preconditioner or multigrid for the harmonic map; a different walk in `build_cubic` loop 1 | up to −15% on quad runs | Breaks bit-exact parity of the quad and bend references |

Estimated combined effect of phases 1 to 3, by multiplying each stage's measured share by its
expected speed-up:

- raw triangular or inference meshes: 1.5 to 1.7× less CPU (tri_square ×33 `face-centric`:
  14.4 → about 9 CPU-s);
- `Default()` meshes: 2 to 3× (tri_square ×16: 8.6 → 3 to 4 CPU-s);
- Cartesian: 1.3 to 1.5×;
- quad channels: 1.2 to 1.4× (the bit-exact solve remains);
- `face-centric-export` at 1M cells: about 1.6× (16 → about 10 CPU-s).

## Not measured

- **No quiet-host figures.** Every run shared the CPU (see Host and load). CPU-s are the
  comparable figures; wall times are upper bounds.
- **The `mesh --mode face_centric` command** (geometry text and project copy) was not timed.
  Its extra work is text I/O around the same export.
- **dhat allocation sites:** dhat recorded none on Windows (see Profilers). The allocator time
  per caller comes from CPU samples.
- **Sizes above 2M cells.** The largest input is 1.95M (tri_square ×46, 1.0 GB). The quad
  layout was measured only to 684k cells.
- **RAS2025 above 237k cells** was not timed. Its per-size trend matches ours (linear), so
  the ratio is not expected to change much.

## Reproducing

```powershell
# Build (cmake from Visual Studio Build Tools on PATH for the bundled HDF5)
cargo build --profile profiling --features hdf5
$env:CARGO_TARGET_DIR = "$PWD\target"; cd tools\fc-profile; cargo build --profile profiling
# Inputs
python -I tools/fc-profile/make_inputs.py . <isolation-input-root> <out>
python -I tools/fc-profile/make_ras2025_set.py . <out> <out-ras>
# Timing (3 reps), sampled profile, export, RAS2025
python -I tools/fc-profile/bench.py timing.jsonl --exe target/profiling/fc-profile.exe --repeat 3 --mode generate -- <inputs>
python -I tools/fc-profile/bench.py profile.jsonl --exe ... --repeat 1 --mode standalone --sample -- <inputs>
python -I tools/fc-profile/bench.py export.jsonl --exe ... --mode into --into <g##.hdf> --area <name> -- <inputs>
python -I tools/fc-profile/ras2025_time.py --ras-root <RAS2025> --projection <prj> --work <dir> --out ras2025.jsonl <inputs>
# Analysis
python -I tools/fc-profile/analyze.py <run>.folded
python -I tools/fc-profile/callers.py <run>.folded "ras::tin::Tin::locate$" --depth 2
python -I tools/fc-profile/tables.py <data-dir>
inferno-flamegraph < <run>.folded > <run>.svg
```

## Evidence

All raw data is in a local evidence folder:

- `timing.jsonl` with `timing\*.json` (per-stage CPU and heap);
- `profile.jsonl` with `prof\*.folded` (the sampled pass, standalone export) and
  `prof_default\` (`Default()` profiles);
- `export.jsonl`, `ours_default.jsonl`, `overhead.jsonl`;
- `ras2025.jsonl`, `ras2025_cpu.jsonl` and the RAS2025 projects in `ras2025run\`;
- `dhat\*\dhat-heap.json`;
- `flame\*.svg`;
- `tables.md` (every table, generated by `tables.py`).

The inputs are in a local evidence folder and `fc2025_ras`.

## Appendix A: all timing runs

Generate and validate, medians of 3 (`timing.jsonl`). CPU and the stage columns are
main-thread CPU-s.

| Input | Cells | Wall s | CPU s | generate | validate | Peak WS MB | CPU before (%) |
|---|---|---|---|---|---|---|---|
| `cart_rotated_x1` | 918 | 2.46 | 0.08 | 0.06 | 0.00 | 9 | 100–100 |
| `cart_rotated_x3.3` | 9,113 | 3.10 | 0.50 | 0.45 | 0.03 | 24 | 100–100 |
| `cart_rotated_x7.3` | 43,817 | 3.08 | 1.91 | 1.80 | 0.11 | 80 | 100–100 |
| `cart_rotated_x16` | 207,389 | 17.3 | 6.91 | 6.17 | 0.69 | 344 | 57–100 |
| `cart_rotated_x33` | 876,756 | 34.8 | 26.5 | 20.6 | 3.27 | 1406 | 39–100 |
| `channel_quad_x1` | 3,304 | 1.38 | 0.19 | 0.17 | 0.02 | 16 | 100–100 |
| `channel_quad_x1.8` | 9,258 | 4.64 | 1.02 | 0.98 | 0.03 | 31 | 100–100 |
| `channel_quad_x4` | 41,014 | 20.6 | 5.16 | 5.05 | 0.11 | 77 | 100–100 |
| `channel_quad_x8.7` | 183,230 | 22.9 | 9.03 | 8.31 | 0.70 | 156 | 100–100 |
| `channel_quad_x17` | 683,861 | 28.2 | 19.8 | 16.7 | 3.17 | 428 | 100–100 |
| `fix_grid_k4` | 5,368 | 0.98 | 0.05 | 0.05 | 0.00 | 10 | 100–100 |
| `fix_grid_k8` | 24,046 | 1.62 | 0.19 | 0.14 | 0.05 | 21 | 100–100 |
| `fix_grid_k16` | 119,926 | 6.40 | 1.39 | 1.03 | 0.36 | 68 | 78–100 |
| `fix_grid_k32` | 468,142 | 24.4 | 7.06 | 5.34 | 1.72 | 242 | 100–100 |
| `floodplain_channel_x1` | 2,135 | 1.15 | 0.11 | 0.11 | 0.00 | 12 | 100–100 |
| `floodplain_channel_x2.2` | 7,600 | 2.18 | 0.42 | 0.39 | 0.03 | 19 | 100–100 |
| `floodplain_channel_x5` | 30,828 | 10.3 | 2.42 | 2.33 | 0.09 | 55 | 100–100 |
| `floodplain_channel_x10` | 111,464 | 9.20 | 7.33 | 6.98 | 0.38 | 124 | 86–100 |
| `floodplain_channel_x20` | 422,623 | 27.0 | 16.5 | 14.7 | 1.78 | 318 | 100–100 |
| `floodplain_channel_x33` | 1,126,366 | 35.4 | 30.4 | 25.2 | 4.34 | 755 | 85–100 |
| `hole_square_x1` | 1,218 | 1.09 | 0.02 | 0.02 | 0.00 | 8 | 88–100 |
| `hole_square_x2.9` | 8,266 | 1.08 | 0.08 | 0.06 | 0.03 | 12 | 100–100 |
| `hole_square_x6.4` | 38,016 | 2.19 | 0.44 | 0.31 | 0.11 | 30 | 100–100 |
| `hole_square_x14` | 177,390 | 3.94 | 2.47 | 1.75 | 0.72 | 104 | 86–100 |
| `hole_square_x30` | 805,776 | 21.5 | 13.1 | 8.86 | 4.19 | 432 | 100–100 |
| `i_blank_both_x1` | 859 | 0.99 | 0.02 | 0.02 | 0.00 | 8 | 100–100 |
| `i_blank_both_x3.4` | 8,629 | 1.22 | 0.08 | 0.06 | 0.02 | 13 | 100–100 |
| `i_blank_both_x7.6` | 41,551 | 2.93 | 0.42 | 0.31 | 0.11 | 31 | 100–100 |
| `i_blank_both_x17` | 204,436 | 10.6 | 2.61 | 1.69 | 0.78 | 117 | 100–100 |
| `i_blank_both_x36` | 910,325 | 13.9 | 12.0 | 8.00 | 4.02 | 483 | 71–100 |
| `m_part_with_hole_x1` | 1,136 | 0.82 | 0.02 | 0.02 | 0.00 | 8 | 88–100 |
| `m_part_with_hole_x3` | 9,020 | 1.21 | 0.09 | 0.09 | 0.03 | 13 | 100–100 |
| `m_part_with_hole_x6.6` | 42,264 | 3.10 | 0.39 | 0.28 | 0.11 | 31 | 80–100 |
| `m_part_with_hole_x15` | 215,788 | 5.59 | 2.66 | 1.83 | 0.83 | 124 | 87–100 |
| `m_part_with_hole_x31` | 917,694 | 48.3 | 13.5 | 9.09 | 4.36 | 488 | 100–100 |
| `nods_x1` | 1,924 | 1.03 | 0.11 | 0.11 | 0.00 | 12 | 100–100 |
| `nods_x2.2` | 6,749 | 2.12 | 0.38 | 0.34 | 0.03 | 19 | 100–100 |
| `nods_x5` | 24,903 | 4.68 | 2.36 | 2.31 | 0.05 | 51 | 100–100 |
| `nods_x10` | 85,951 | 9.38 | 7.41 | 7.12 | 0.28 | 110 | 100–100 |
| `nods_x20` | 315,990 | 25.4 | 13.7 | 12.4 | 1.25 | 267 | 100–100 |
| `nods_x33` | 831,978 | 41.0 | 29.4 | 25.3 | 4.05 | 622 | 100–100 |
| `tri_square_x1` | 938 | 1.63 | 0.00 | 0.00 | 0.00 | 8 | 100–100 |
| `tri_square_x3.3` | 10,052 | 0.97 | 0.09 | 0.06 | 0.03 | 13 | 100–100 |
| `tri_square_x7.3` | 49,226 | 1.97 | 0.47 | 0.33 | 0.14 | 35 | 80–100 |
| `tri_square_x16` | 236,866 | 13.9 | 3.00 | 1.97 | 1.03 | 132 | 100–100 |
| `tri_square_x33` | 1,006,072 | 26.1 | 14.4 | 9.47 | 4.97 | 532 | 100–100 |
| `tri_square_x46` | 1,954,356 | 50.5 | 29.7 | 18.9 | 10.8 | 1022 | 49–100 |
| `unset_arcs_x1` | 1,234 | 0.82 | 0.02 | 0.02 | 0.00 | 8 | 100–100 |
| `unset_arcs_x2.9` | 6,478 | 0.91 | 0.08 | 0.05 | 0.03 | 11 | 100–100 |
| `unset_arcs_x6.4` | 26,822 | 2.12 | 0.30 | 0.22 | 0.08 | 23 | 100–100 |
| `unset_arcs_x14` | 117,758 | 4.71 | 1.72 | 1.22 | 0.48 | 72 | 90–100 |
| `unset_arcs_x30` | 518,536 | 21.3 | 8.03 | 5.73 | 2.30 | 282 | 100–100 |
