# face_centric speed-ups with byte-identical output (2026-11-23)

This note covers the exact optimizations of the `face_centric` mesher (RAS2025 behavior) and
its 7.0.1 HDF export from the plan in [performance-face-centric](performance-face-centric.md).
Every mesh, `--dump` and exported HDF is byte-identical to `main`, as shown in
[Identity evidence](#identity-evidence).

## Result

On the profile's inputs, one of these commands is faster:

- **generate + validate** (`face-centric`): 1.50× in wall time (geometric mean of 34 inputs
  of 1 s or more), 1.17× to 1.92× per input.
- **generate + export** (`face-centric-export`): 1.43× in wall time (9 inputs), 1.25× to
  1.57× per input.

For example, a 1M-cell triangular mesh now takes 6.0 s instead of 10.1 s, and a 2M-cell one
11.7 s instead of 21.1 s.

**This is short of the 5–10× target, and of what 8 cores could give.** The gain comes mostly
from removing serial work, not from parallelism:

- Run single-threaded (`FAST_MESH_THREADS=1`), the new build takes 0.93× to 1.49× the speed
  of `main` (median about 1.2×).
- The new build's CPU-to-wall ratio is 1.0 to 1.5.
- Estimated by Amdahl's law from the 1-thread and 8-thread runs, 58% to 91% of the remaining
  wall time is serial.

That remaining serial work is the RAS2025 algorithms whose arithmetic order the parity suite
pins (see [What limits further speed-up](#what-limits-further-speed-up)).

## What changed

Each change keeps every floating-point operation and its order. Parallel steps compute
independent items, then reduce or merge them in the original sequential order.

### Parallelism (dependency-free, `src/par.rs`)

`par::map`, `par::map_ranges` and `par::join` run on `std::thread::scope` and return
results in input order. `par::with_threads` caps the count for one call, and the workers it
starts inherit the cap.
`FAST_MESH_THREADS` sets the thread count; `0` or `1` runs everything on the calling thread.
Without it, the count defaults to `min(4, available_parallelism())` (capped at 4 threads from
`0.1.1`; earlier commits, including the `b16d8e1` benchmark below, defaulted to all logical CPUs).
The parallel steps are:

- **Per-cell and per-face work.**
  - The validator's cell checks, face lengths and coincidence scan. Findings are added in
    cell and face order; sums and minima stay sequential.
  - The validator's crossing scan, whose pair set is order-independent.
  - `quality::measure`, whose `Summary` sorts are now unstable: equal `total_cmp` keys are
    the same bits.
  - Cell centres, `curved::cell_faces`, the ring checks of `MeshTopology::from_cells` (the
    first error in cell order is kept), and `table_layout::derive_with`'s cell face lists and
    facepoint fans. Rows are appended in order, and the first error in facepoint order is
    returned.
- **The validator and the HEC table derivation run concurrently.** The derivation's finding
  is added at its sequential position.
- **Regions (a): RAS2025 paving of independent triangular regions.**
  - Each region is paved on a fork of the global size function, and the results are merged
    in face order as before.
  - The only state carried from one region to the next is the size function's walk cursor
    (RAS2025 reproduces it). Every query starts from the triangle the previous query found;
    an unlocated query leaves the cursor as it was.
  - A fork records its first query and the triangle it found. `SizeFunction::adopt` uses the
    fork's result only when one of these holds:
    - the fork made no query (the cursor is left alone);
    - it started from the current cursor;
    - its first query found a triangle, and the real sequential walk (`Tin::locate`) from
      the current cursor finds the same one.
  - In each case both runs hold the same cursor after the first query, so every later query
    repeats exactly. Otherwise the region is paved again, in order, on the shared size
    function.
  - **Review fix (PR #102, Neon).** The first version instead certified a first query whose
    point lay strictly inside a triangle. That proves the containing triangle is unique, not
    that every start reaches it: a walk on the size function's constrained TIN can cycle
    through 3 or more triangles and give up. The review's 10-region pinwheel meshed to 39
    cells at 8 threads, against 53 on `main`. A fork that made no query also rewound the
    cursor.
  - `tests/face_centric_threads.rs` now runs that input at 8 and 1 threads, and 96 seeded
    random multi-region inputs (jittered grids of triangular regions, and pinwheel variants)
    at 8 against 1 thread. Both tests fail when the merge accepts every fork.
- **`split_parts` (holes and multi-part meshes).** Strip candidates are checked in parallel
  batches of up to 3, and results are taken in order: the first error, or the first accepted
  candidate, ends the scan as before. Each candidate builds topologies of up to the whole
  part, which bounds the batch size.
- **(c) Parallel HDF chunk compression (`src/export/pzip.rs`).**
  - The writer compresses the chunks of every row-chunked dataset of 256 KB or more on all
    threads before `H5Dwrite`.
  - The bundled HDF5's deflate filter is replaced (through the library-internal
    `H5Z_register`, because the public `H5Zregister` refuses ids below 256). The replacement
    returns a stored result when the chunk HDF5 hands it has the same length and bytes, and
    otherwise compresses inline.
  - It calls `compress2` at the same level into a `compressBound` buffer, as
    `H5Z__filter_deflate` does, through the same statically linked zlib (`libz-sys`, unified
    with HDF5's). Chunking, the chunk cache, flush order, file space allocation and metadata
    stay HDF5's.
  - On the 237k-cell tri_square export, 617 of 624 chunks came from the parallel pass
    (`FAST_MESH_PZIP_TRACE`). The other 7 are datasets under the threshold, and one
    single-chunk dataset.
  - Safeguards added after the review:
    - stored results are keyed by level, length and hash, and cleared when a file closes;
    - chunks over zlib's 32-bit lengths are refused, as HDF5's own filter does;
    - the inflate buffer grows without overflow;
    - the private `H5Z_register` is called only on the bundled HDF5 2.2.0 it was checked
      against (otherwise the built-in filter stays and precompression is off);
    - precompression runs before the write takes the HDF5 lock.
  - The filter's decompression path is HDF5's `inflate` loop. The writer's read-back uses the
    pure-Rust reader since #93.

### (b) Jacobi or Gauss-Seidel: no `Default()` step is Jacobi

- **RAS2025's `Default()`** for paved and quad regions was reproduced and verified bit for bit (v4, docs/face-centric.md, "Post-processing recipes").
  - `Smooth` is Gauss-Seidel in node order: each node's new position is used by the next.
  - `SwapEdges` flips sequentially, up to five passes.
  - `RemoveFaces` merges sequentially in key order.
  - The quad recipe's smoothing is also Gauss-Seidel.
  - So none of these steps is parallelized.
- **The Jacobi passes in `cleanup.rs`** (`CentroidSmooth`, the v3 recipe) run only for
  explicit non-default recipes, and on lattice regions that RAS2025's paver does not take.
  None of the profile inputs reaches them, so they were left unchanged.
- **What `Default()` gained** came from allocation removal instead (1.4× to 1.9× on the
  `Default()` inputs of 0.5 s or more):
  - `cell_area` no longer collects each cell's ring into a `Vec`;
  - `half_edges` is an iterator;
  - `valid_move` sorts the bearings on a stack buffer with the same stable order;
  - triangle flips rewrite rings in place;
  - `merge_triangles` caches circumcircles in a `Vec`.

### Fewer allocations and hashes (serial, exact)

- **Integer-keyed maps use a local FxHash** (`src/fxhash.rs`): topology, curved faces, HEC
  tables, the paver's `EdgeSet`, the size-function walks, and the Cartesian mesher's maps.
  These maps are only looked up, or iterated and then sorted. They already ran under
  per-process random SipHash seeds, so no output can depend on their order.
- **TIN cavity insertion** reuses its buffers. Its two hash maps became "last inserted wins"
  lists, which give the same lookup results.
- **The Cartesian face index** is a dense CSR grid over the same keys, with faces in face
  order.
  - When the axis-aligned grid would exceed a budget (8 entries per face plus 2^20), it falls
    back to hash-map buckets. This happens for a long, narrow region rotated against the
    axes; the answers are identical, as a unit test checks.
  - `cell_skew`, `node_loss` and the face-length error no longer allocate, and `he_bearing`
    reads the polyline's first segment without copying it.
- **`QuadMap::build_cubic`'s second loop reuses the first loop's vertex walks.** Its own
  walks could stop in a different triangle around the vertex, but `tris_around` returns the
  vertex's whole fan from any incident start. Each fan triangle's writes depend only on that
  triangle and the vertex, so the result is unchanged. The first loop's walk, whose fan
  start orders the gradient sums, is unchanged.
- **The IC(0) preconditioner reuses its scratch vector.** Every entry is written before it is
  read. The solver's arithmetic is unchanged.
- **`split_parts`** builds its face-interior map once, and builds the used-facepoint list
  from a bitmap instead of a sort; the list is the same.

### (d) Allocator

No allocator was added. The allocations on the hot paths were removed instead. Windows has no
mature, fast, pure-Rust general-purpose global allocator: mimalloc, jemalloc and snmalloc are
C or C++, which the request excludes.

### Also in this branch

The branch is rebased on `main` `35a6b6f` (#96), which includes the `--features hdf5` build
fix `1f85484`. The branch's own copy of that fix was dropped in the rebase.

## Identity evidence

**Builds compared** (Rust 1.100.0, release, `--features hdf5`):

- `base`: `main` `35a6b6f`.
- `new`: this branch at `b16d8e1` (the code; later commits change docs only), run twice: at its default thread count (8) and with
  `FAST_MESH_THREADS=1`.

**Cases.** `tools/fc-profile/identity.py` ran 254 cases:

- the 156 parity cases with their recipes, which are 139 distinct inputs;
- the 3 repository examples;
- the 52 scaled profile inputs (859 to 1,954,356 cells);
- the 19 `Default()` comparison inputs;
- 41 multi-region inputs added after the review:
  - the review's pinwheel reproducer;
  - 20 seeded random grids of 4 to 36 triangular regions;
  - 20 pinwheel variants (`tools/fc-profile/make_multiregion.py`).

**Hashes recorded for each case:**

- SHA-256 of the full `face-centric --dump` JSON, stdout and stderr;
- `face-centric-export` (fixed `--data-date`), standalone and `--into` a copy of BaldEagle
  `g09.hdf`: SHA-256 of each HDF, stdout and stderr, and every exit code.

**HDF5 object modification times are masked.** HDF5 writes each object's modification time
(object-header message `0x0012`, 4 bytes), so two exports of the same mesh a second apart
differ there and only there, even on `main`. All other bytes are compared.

**Result: 254 cases, 4,564 compared fields, 0 differences, in both comparisons:**

- `base` against `new` at 8 threads;
- `new` at 1 thread against `new` at 8 threads.

Details:

- 253 dumps (2.92 GB) and 506 HDFs (5.04 GB) match.
- One random pinwheel (`mr_pinwheel_19`) fails to mesh on every build, with the same exit
  code and error text.
- The review's pinwheel gives 53 cells on every build; the previous PR head gave 39 at 8
  threads.
- All three runs read the same case files. The 9 inputs given relative to the repository
  ran from this branch's checkout root on every build.

**Tests** (Rust 1.100.0, default, `--features hdf` and `--features hdf5`,
`FAST_MESH_RAS2025_DIR` set):

- `cargo fmt --check` and `cargo clippy --all-targets -- -D warnings` are clean.
- `cargo test --locked` passes, including:
  - the 156-case parity regression (`tests/face_centric_parity.rs`);
  - #94's `ras2025_projects_reproduce_their_references` (134 native RAS2025 projects);
  - `tests/face_centric_threads.rs`;
  - the `SizeFunction::adopt` and Cartesian face-index unit tests.

**Timing.** The timing below was measured at `59c7968`. The review fix changes only the
paving merge rule; on the large multi-region inputs it runs within noise of `59c7968`
(for example, `floodplain_channel_x33`: 14.6 to 15.4 s wall for both).

## Before and after

**Method:**

- `tools/fc-profile/compare.py` timed both builds, interleaved per input and repetition, with
  alternating order. Each figure is the median of 3.
- CPU is process CPU (user + system).
- *Serial fraction* is from Amdahl's law, using the new build's 1-thread and 8-thread wall
  times.

**Host:** i7-11700K, 8 cores and 8 threads, shared:

- CPU load before each run had a median of 49% (generate), 29% (export) and 33%
  (single-thread pass).
- Another agent's `ras-commander-fast-mesh`, `bench_legacy` and cargo builds were running
  during about half the runs (each record lists them).
- 603 runs in total, 0 failures.

### Largest input per layout (generate + validate)

| Layout | Input | Cells | Base wall s | New wall s | Speed-up | Base CPU s | New CPU s | New, 1 thread, wall s | Serial fraction |
|---|---|---|---|---|---|---|---|---|---|
| all-triangle | `tri_square_x46` | 1,954,356 | 21.08 | 11.68 | 1.80× | 20.83 | 16.48 | 18.20 | 0.59 |
| all-triangle | `tri_square_x33` | 1,006,072 | 10.10 | 5.98 | 1.69× | 9.97 | 8.30 | 8.23 | 0.69 |
| `Default()` recipe | `tri_square_x16_default` | 236,866 | 7.19 | 4.69 | 1.53× | 7.12 | 4.92 | 5.46 | 0.84 |
| blank arcs and region | `i_blank_both_x36` | 910,325 | 8.93 | 4.62 | 1.93× | 8.70 | 7.02 | 7.28 | 0.58 |
| unset-arc inference | `unset_arcs_x30` | 518,536 | 5.81 | 4.37 | 1.33× | 5.75 | 5.17 | 5.57 | 0.75 |
| Cartesian | `cart_rotated_x33` | 876,756 | 19.25 | 12.00 | 1.60× | 19.03 | 13.19 | 12.96 | 0.91 |
| quad channel | `channel_quad_x17` | 683,861 | 12.77 | 8.48 | 1.51× | 12.53 | 10.62 | 11.19 | 0.72 |
| quad, `Default()` | `channel_quad_x8p7_default` | 183,382 | 8.55 | 5.67 | 1.51× | 8.48 | 7.14 | 6.26 | 0.89 |
| quad + Cartesian + hole | `floodplain_channel_x33` | 1,126,366 | 22.90 | 15.56 | 1.47× | 22.70 | 18.58 | 18.84 | 0.80 |
| no default spacing | `nods_x33` | 831,978 | 19.86 | 12.93 | 1.54× | 19.73 | 15.11 | 15.36 | 0.82 |
| hole | `hole_square_x30` | 805,776 | 8.49 | 5.23 | 1.62× | 8.38 | 6.86 | 6.95 | 0.72 |
| part with hole + part | `m_part_with_hole_x31` | 917,694 | 8.94 | 5.14 | 1.74× | 8.77 | 7.86 | 7.69 | 0.62 |
| Fix Conceptual Mesh | `fix_grid_k32` | 468,142 | 4.73 | 3.91 | 1.21× | 4.67 | 4.81 | 5.06 | 0.74 |

### Export (generate + split + 7.0.1 HDF write and verify, standalone)

| Input | Cells | Base wall s | New wall s | Speed-up | Base CPU s | New CPU s | Base peak MB | New peak MB |
|---|---|---|---|---|---|---|---|---|
| `tri_square_x33` | 1,006,072 | 12.75 | 8.12 | 1.57× | 12.53 | 10.77 | 1016 | 1017 |
| `floodplain_channel_x33` | 1,126,366 | 29.22 | 19.83 | 1.47× | 28.75 | 24.66 | 1209 | 1366 |
| `tri_square_x16` | 236,866 | 2.55 | 1.65 | 1.54× | 2.48 | 2.38 | 279 | 280 |
| `m_part_with_hole_x15` | 215,788 | 2.72 | 1.80 | 1.51× | 2.67 | 2.61 | 200 | 202 |
| `cart_rotated_x16` | 207,389 | 5.53 | 3.71 | 1.49× | 5.47 | 4.12 | 344 | 299 |
| `channel_quad_x8.7` | 183,230 | 5.96 | 4.78 | 1.25× | 5.86 | 5.34 | 240 | 242 |
| `hole_square_x14` | 177,390 | 2.64 | 1.84 | 1.44× | 2.56 | 2.41 | 213 | 215 |
| `unset_arcs_x14` | 117,758 | 1.53 | 1.18 | 1.30× | 1.47 | 1.30 | 154 | 155 |
| `floodplain_channel_x10` | 111,464 | 5.57 | 4.12 | 1.35× | 5.48 | 4.41 | 159 | 160 |

**Small inputs.**

- Inputs under about 0.5 s run within noise of `main`: 0.93× to 1.2× for most.
- Two small inputs were slower, both after runs where load was 100% before the run:
  - `m_part_with_hole_x3`: 0.11 → 0.35 s;
  - `unset_arcs_x2.9`: 0.09 → 0.16 s.

**Peak memory** rose 15% to 25% on the paver layouts. The parallel steps hold per-cell and
per-face results before the ordered merge. It fell 20% on Cartesian meshes, from the dense
face index.

The full per-input tables are in the evidence folder (`t_gen.md`, `t_exp.md`, `t_single.md`).

## What limits further speed-up

The remaining serial fraction is 0.58 to 0.91. Amdahl's law caps the 8-thread speed-up
over the current build at about 1.1× to 1.7×. The serial parts are:

1. **The RAS2025 paver within one region.** It inserts points in front order, and each
   insertion changes the triangulation the next one walks. It is the largest share for
   one-region triangular meshes; the region-level parallelism helps only meshes with several
   paved regions.
2. **The Cartesian mesher** (`ras::cartesian::generate` and its Gauss-Seidel skew optimizer,
   RAS2025's order) is 70% to 80% of a Cartesian region.
3. **The quad map.** The IC(0)-PCG solve reproduces RAS2025's iterates bit for bit. The map
   walks of `QuadMap::forward`/`reverse` carry a hint from point to point, whose triangle
   choice for points on edges is part of the bit-exact output.
4. **`Default()`'s Gauss-Seidel smoothing and sequential swaps** (see (b)).
5. **Mesh-wide sequential steps:**
   - the CDT, labelling and classification of `mesh::refine`, which still run when every
     region was paved (4% to 6%);
   - face creation in `from_cells`;
   - `curved::attach`, which is order-dependent;
   - the perimeter loops;
   - HDF5's metadata writes and its single-threaded read-back.

**Exact next steps that remain** (estimates from the profile):

- Skip `mesh::refine` on fully paved meshes, once it is proven to change nothing (4% to 6%).
- Apply the start-certification technique used for region paving to the quad patch's map
  batches (up to 10% on quad meshes).
- Parallelize the read-back's decompression.

None of these reaches 5×. Getting there would need parallel versions of the paver, the
Cartesian optimizer or the PCG solve, all of which change the arithmetic order and break the
pinned bit-exact parity.

## Reproducing

```powershell
python -I tools/fc-profile/identity.py make_cases . <isolation-input-root> <cases-dir> <scaled-glob>...
python -I tools/fc-profile/identity.py <base.exe> base.json --cases <cases.json> --into <g##.hdf> --into-area <area>
python -I tools/fc-profile/identity.py <new.exe>  new.json  --cases <cases.json> --into <g##.hdf> --into-area <area>
python -I tools/fc-profile/identity.py compare base.json new.json
python -I tools/fc-profile/compare.py t.jsonl --base <base.exe> --new <new.exe> --repeat 3 --mode generate [--single] -- <inputs>
python -I tools/fc-profile/compare.py summary t.jsonl
```

Evidence (manifests, timing JSONL and tables, logs): a local evidence folder on the
benchmark workstation:

- `id_main_35a6b6f_final.json`, `id_rb_t8_final.json` and `id_rb_t1_final.json`, compared in
  `id_cmp_main_rb.txt` and `id_cmp_rb_t1_t8.txt`;
- `t_gen.jsonl`, `t_exp.jsonl` and `t_single.jsonl`, with their `.md` tables;
- `ci-perf.log`, `ci-fix.log` and `checks_rb.log` (the post-rebase checks).
