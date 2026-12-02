# legacy_701 performance: profiles, changes and remaining hot spots (2026-11-22)

This pass profiled the HEC-RAS 7.0.1 mesher (`legacy_701`: `src/legacy/`, `src/pipeline/`) with
a sampling profiler and an allocation counter, then removed the largest costs. **Every output is
unchanged**: the HDF tables, the geometry text, the seed order, every repair decision and the
manifests are the same as those of `2bc4a6b` on every corpus and reference case (see
[Identity](#identity)). No exact-arithmetic code changed numerically: the x87 emulation, the .NET
`Math.Pow` model and the predicates compute the same values, and no floating-point operation was
reordered.

The before/after timings are in [benchmarks.md](benchmarks.md#performance-pass-legacy-701-perf-2026-11-22).

## How it was profiled

- **Sampling profiler.** samply, WPR and xperf need administrator rights (ETW) on Windows, and
  this account has none. So the profiles come from a small user-mode sampler written for this
  pass (`wsample`, kept outside the repository): it starts the target, suspends each busy
  thread about every 2 ms, walks its stack with dbghelp `StackWalkEx` (inline frames included),
  resumes it, and writes folded stacks. [inferno](https://github.com/jonhoo/inferno) renders
  them as flame graphs. Threads that used no CPU since the last sample are skipped, so the
  samples measure CPU time, not waiting.
- **Symbols.** `cargo build --profile profiling --features hdf5`: the release profile with
  `debug = true` (added to `Cargo.toml`). Optimization settings are the release ones.
- **Allocations.** `examples/alloc_profile.rs` runs the `mesh` command in process under a
  counting global allocator: allocations, reallocations, bytes requested, peak live heap and a
  50 ms timeline of the live heap. It was also built against `2bc4a6b` for the before figures.
- **Stage timers.** `FAST_MESH_PROFILE=1` (`src/pipeline/prof.rs`), as before.
- **Load.** The workstation (i7-11700K, 8 cores) was shared with other agents throughout: the
  system CPU was 77–100% busy before and during every profile (recorded per run). Shares of
  samples are reliable under load; absolute times are not, so the profiles report CPU seconds.

The cases: Cummins2D 1 m (1.5M cells) stored seeds and generated seeds with `--repair`; San
Gabriel LBSG_504 (404k) both ways; BaldEagle g01 (87k) both ways; Muncie g02 (5,391 cells, the
x87 host) and Chippewa g01 (354) stored.

## What the profiles showed (`2bc4a6b`)

Shares are of all CPU samples of the process.

**Cummins 1 m, stored seeds** (70 s CPU):

| Share | Where |
|---|---|
| 52% | `generate_with_parts` (one mesh): `edge_owner` 10%, HEC TIN `hec_order` 8%, `place_facepoints` 7%, `collapse_passes` 7%, `apply_order` 6%, `Ledger::new` 5%, `magnetize` 4%, spade Delaunay 2% |
| 15% | HDF write: deflate 8%, table derivation 4%, writer read-back 3% |
| 11% | `validate` (4% of it the HEC fan-walk derivation, run only to detect an error) |
| 11% | SHA-256 of the inputs: the 2.5 GB source HDF is hashed at the start and again before publishing, read from a network share |
| 7% | geometry text: parse 2–5%, apply 2%, verify 3% (verify parsed the old text a second time) |
| ~30% | heap functions (`RtlAllocateHeap`, `RtlFreeHeap`, `RtlSizeHeap`, `RtlReAllocateHeap`), spread over the stages above |

`edge_owner` built a SipHash `HashMap<(u32, u32), u32>` of every directed ring edge (4.5M
entries), and it was rebuilt by `apply_order`, `place_facepoints` and every collapse pass (up
to eight per mesh). SipHash (`std`'s `RandomState`) was the dominant cost of most maps.

**Cummins 1 m, generated seeds, `--repair`** (212 s CPU, four full meshes): the four mesh rounds
took 70%. Per round the same functions as above, plus HEC's face replay (`cell_faces::replay`,
10%), which `--repair` runs on every round. **Seed generation took 10%**, 8.6% of it in
`RingIndex::distance`: every lattice point asked for its exact distance to the perimeter and
grew a search box by doubling, collecting and sorting candidate segments each time, although
the caller only compared that distance with the buffer.

**LBSG_504, stored seeds** (30 s CPU): **26% in `pipeline::lines::pair_breaklines`**, 23% of it
`Feature::name`: every text breakline was compared with every HDF breakline row, building a new
`String` of the row's name for each comparison (O(lines²) allocations; LBSG_504 has 7,733 lines).

**Muncie g02** (x87 host): **46% in `x87::Ext::sqrt`**. Its integer square root started from a
double estimate (53 bits) of a 64-bit root and corrected it by single steps, up to about 2,000
128-bit multiplications per call, in every x87 in-circle test.

**Allocations** (`alloc_profile`, `2bc4a6b`): LBSG_504 stored made 100M allocations (6.5 GB
requested) and `--repair` 135M; g01 7.3M and 14.9M. The peak live heap is about the mesh itself
(631 MB for LBSG_504; Cummins' peak working set 2.0 GB stored, 2.3 GB with `--repair`).

## Changes

Each change keeps the computation's result exactly; the argument is given with it.

| Change | Where | Why the output is the same |
|---|---|---|
| `pair_breaklines` groups HDF rows by name once (a map name -> row indices in row order) and tests each text line only against its own name's rows | `pipeline/lines.rs` | The candidate list of every text line is the same list in the same order; the matching (Kuhn) is unchanged. |
| An Fx hasher (`src/fxhash.rs`, rustc's multiply-rotate hash, no new dependency) replaces SipHash in the mesher's internal maps | `legacy/{mod,hec,mesh_numbering,cell_faces,seeds701}.rs`, `topology.rs`, `table_layout.rs`, `validate.rs` (local maps), `pipeline/repair.rs` | Lookups are hash-independent. `RandomState` already changed iteration order from process to process; every iteration over these maps is either sorted afterwards or folded order-independently (checked at each site), so no output can depend on it. |
| `edge_owner` is a flat per-node edge list (counting sort) with last-insert-wins lookup | `legacy/hec.rs` | Same answers as the map filled in the same order: when two cells list one directed edge, the later one wins in both. |
| `place_facepoints` reads node -> cells from one flat array; `apply_order` reuses one buffer | `legacy/hec.rs` | Same lists in the same order. |
| `magnetize` skips a facepoint when no line segment lies within its shortest face | `legacy/hec.rs` | The search radius is `min(shortest face, average / 2)` rounded to f32, never above the shortest face, so the skipped box contains the searched one: no segment can be found, and the facepoint was skipped before too. Nothing is mutated before that point. |
| HEC TIN insertion reuses its stack and edge buffers | `legacy/mesh_tin.rs` | Same operations on the same data. |
| `cell_faces::replay` memoizes circumcentres in a vector and tests each TIN triangle's circumcentre for containment once | `legacy/cell_faces.rs` | Both are pure functions of the triangle index. |
| `RingIndex::at_least(p, r)` decides `distance >= r` from the segments in a small box around `p` when that is provably `distance`'s answer, and calls `distance` otherwise; the seed lattice and breakline candidates use it | `legacy/ringindex.rs`, `legacy/seeds701.rs` | HEC's Pythagorean `seg_dist` (`sqrt(da*da - proj*proj)`) can underestimate a long segment's distance by about `sqrt(eps) * L` (measured: up to 0.03 on a 2,000 km edge). The box half-width is therefore `(r + 1e-6 L_max) / (1 - 2e-6)` (`AT_LEAST_REL` = 1e-6, about 8× the worst cancellation): a segment outside it has `seg_dist >= r`, so `distance` is at least `r` whenever every segment inside is; and only when the box fits inside `distance`'s first search box (`p ± h`) does a segment inside below `r` decide `false`, otherwise `distance` decides. Regression test on a Rust-exact counterexample of the first version, and a 48,000-point differential test against `distance` on long near-axis edges just below grid lines with tiny `r` (the first version fails it). |
| `Ext::sqrt` takes two integer Newton steps before the existing exact adjustment | `legacy/x87.rs` | The adjustment still ends at `floor(sqrt(v))`, which is unique; the rounding step is unchanged. Tested against the step-by-step version on 80,000 values, including exact squares and their neighbours. |
| `format_field` starts its width scan at the widest width that can fit | `pipeline/text.rs` | Every skipped width is provably too long (sign + integer digits + point + decimals > 16; rounding never removes an integer digit). Tested against the full scan on 400,000 values. |
| `text::verify_parsed` reuses the parse of the old text the pipeline already made | `pipeline/text.rs`, `pipeline/write.rs` | It is the parse of the same bytes. |
| SHA-256 of a file larger than 4 MiB reads blocks on a reader thread while the caller hashes; three buffers circulate; small files and `FAST_MESH_THREADS=1` read on the calling thread | `pipeline/fsx.rs` | The bytes are hashed in file order; both paths are tested against the in-memory digest at block boundaries. Hashes are still taken at the same points (before the source HDF is read, and again before publishing). |
| **Parallel:** HEC's TIN (`hec_order`) and, with `--repair` (`hec_face_checks`), HEC's face replay run on a helper thread while the main thread builds the Voronoi cells (started after the triangulation checks) | `legacy/mod.rs` (`Background`, `replay_verdict`) | Both are pure functions of the seeds, the perimeter and the filter tolerance; they are joined where they are computed inline, and the replay is the same function on the same inputs. `hec_or` (HEC's verdict after a clipping failure) uses the helper's result instead of a second TIN. A helper's `netpow` counts are kept on the helper and added only when its result is used, so discarded work (an early error return) is not counted; a helper that panics prints nothing and the work is redone on the calling thread, which panics as the inline code would. With `FAST_MESH_THREADS=0` or `1` no helper is created and the code path is the single-threaded one. |
| **Parallel:** `validate` runs the fan-walk derivation and the face-crossing scan on two helper threads | `validate.rs` | Their findings are added at their usual place in the sequence (`Report::merge` replays the `add` calls), so findings, counts and metrics are the same; unit tests compare threaded and sequential reports and `merge` with overlapping codes and every example limit. A panicking helper is redone inline, as above. |
| `Ledger::new` names the lowest interior face with one cell in its broken-numbering message | `legacy/mesh_numbering.rs` | That message reaches the manifest (`numbering_error`). It used to come from the first match in map order (random per process under `RandomState`); the lowest index is deterministic. |
| The pipeline's read-back of the written HDF uses the writer's own read-back where the writer read the same final file (standalone mode; the last or only area in replace mode); earlier areas of a multi-area replace chain are still read from the final file | `export/writer.rs`, `pipeline/write.rs` | The writer's `verify_area` reads the area in full (the same `reader::read_area`) from the file that is then renamed into place, and checks every table; the values reported (`cell_count`, `locked`, `File Version`, `Units System`) are those. |
| `pair_breaklines`' augmenting-path search marks visited rows with a stamp per text line instead of a new cleared vector per line | `pipeline/lines.rs` | The same visited set per search. Tested against the pre-index full scan (trimmed names, case, missing names, duplicate names with a reassignment). |

What was considered and not done:

- **Incremental re-meshing inside `--repair`.** Not achievable with identical decisions. HEC's
  numbering comes from its Bowyer–Watson TIN, whose triangle slots, the cell initialization
  order (the first triangle that meets each cell) and every fan start depend on the whole
  insertion history: removing one seed or appending midpoints changes the slot reuse of every
  later insertion. The face replay, the numbering and the collapse order all read that order.
  Each round therefore still rebuilds the mesh, now with the faster stages above.
- **Faster HDF writing.** The deflate level and the chunking decide the file bytes, so they
  stay. The HDF5 library is built without thread safety, so its calls stay on one thread.
- **Overlapping the input hashes with meshing or writing.** That would weaken the guarantee
  that a change to an input up to publishing is detected, so the hashes keep their places.
- **A different allocator** (mimalloc): a new native dependency; allocation churn was reduced
  at the sources instead.

## Results

Release builds, median of 3 interleaved runs (the corpus harness); CPU is the process
total over all threads. The full table, with peak memory and load, is in
[benchmarks.md](benchmarks.md#performance-pass-legacy-701-perf-2026-11-22).

| Case | Wall before | Wall after | CPU before | CPU after |
|---|---|---|---|---|
| Cummins 1 m, stored | 53.7 s | 34.6 s | 48.9 s | 37.7 s |
| Cummins 1 m, generated + `--repair` | 151 s | 74.5 s | 147 s | 95.6 s |
| LBSG_504, stored | 19.6 s | 10.3 s | 19.4 s | 11.3 s |
| LBSG_504, generated + `--repair` | 38.8 s | 17.9 s | 38.2 s | 21.3 s |
| BaldEagle g01, stored | 1.86 s | 1.32 s | 1.81 s | 1.55 s |
| BaldEagle g01, generated + `--repair` | 4.36 s | 2.66 s | 4.31 s | 3.27 s |
| Muncie g02 (x87 host), stored | 0.34 s | 0.21 s | 0.30 s | 0.19 s |

Seed generation at 1.5M cells: 19.1 s → 3.5 s. On the busier host of the profiling runs the
CPU totals were 70 → 49 s (Cummins stored) and 212 → 114 s (Cummins `--repair`).

Allocations (`alloc_profile`):

| Case | Allocations before | after | Bytes requested before | after | Peak live heap before | after |
|---|---|---|---|---|---|---|
| g01 stored | 7.25M | 6.38M | 0.8 GB | 0.8 GB | 114 MB | 115 MB |
| g01 `--repair` | 14.9M | 12.1M | 1.6 GB | 1.4 GB | 132 MB | 133 MB |
| LBSG_504 stored | 99.9M | 36.4M | 6.5 GB | 5.7 GB | 631 MB | 618 MB |
| LBSG_504 `--repair` | 135.5M | 61.2M | 11.4 GB | 8.5 GB | 624 MB | 632 MB |

The peak live heap is the mesh and its tables, so it is unchanged within noise. Cummins' peak
working set is 2.0 GB stored and 2.3 GB with `--repair`, as before (the helper threads hold a
copy of the seeds and the perimeter, about 25 MB at 1.5M cells).

## Remaining hot spots, ranked

Cummins 1 m after this pass (shares of all CPU samples; the helper thread's share in brackets).

**Generated seeds, `--repair`** (114 s CPU):

1. Mesh rounds on the main thread, 45%: spade Delaunay 5.1%, `Ledger::new` (HEC numbering)
   4.6%, `magnetize` 4.2%, the Voronoi/clipping loops 5.7%, `collapse_passes` 3.2%,
   `place_facepoints` 2.8%, seed containment (`RingIndex::inside`) 3.6%,
   `MeshTopology::from_faces` 2.1%.
2. HEC TIN (`hec_order`) [helper thread] 13.8%, of which the in-circle test 7.9% and its .NET
   `Math.Pow` model (`netpow::square`) 6.1%. The model must be evaluated for every square, so
   only its bookkeeping (two atomic counters per call) could still be trimmed.
3. HEC face replay [helper thread] 5.0%.
4. HDF write 7% (deflate 5.4%), input hashes 4.8%, seed generation 2.4%, text 3%.

**Stored seeds** (49 s CPU):

1. The mesh, 33% (the HEC TIN on the helper thread 6.9% more).
2. HDF write 20%: deflate 12.3% (fixed by the format), table derivation 8.6% (computed twice:
   by the writer and by `validate`'s fan-walk check), read-back 3.7%.
3. Input hashes 7.7% (reading 2.5 GB from a network share, twice).
4. Geometry text 12%: parse 5.3%, apply 3.8%, verify 2.6%.
5. `validate` 3.8% on the main thread.

Opportunities left (from the independent review of PR #96, O1–O9; each would keep the outputs
identical, but needs its own argument and evidence):

| ID | Opportunity | Status |
|---|---|---|
| O1 | Skip duplicate HDF read-backs | Done where the writer already read the same final file. **Not done** for `source_hdf_checks`: a lighter reader there would record different manifest entries for a source HDF whose other datasets do not read (today the whole area must read), and earlier areas of a multi-area replace keep their independent read of the final file. |
| O2 | One `table_layout::derive` for `validate` and the writer | Not done: `validate` derives without layout hints and only keeps its error, the writer derives with HEC's `fan_start`; proving the error conditions equal needs its own argument. |
| O3 | Flat arrays for `outgoing` (one `BTreeMap` per cell), `class_sum`/`class_node`, `Ledger::node_fp`; pre-size `Ledger::new`'s map | Not done (`outgoing`'s `BTreeMap` iteration order picks each ring's start node, so a replacement must keep that order). |
| O4 | Allocation-free geometry text parse/format, lock edit inside `text::apply`, text apply/verify concurrent with the HDF write | Not done (needs byte-exact proof for the parser and kept error precedence for the overlap). |
| O5 | No atomic counter per `netpow` call | Partly: helper threads now count into a thread-local tally (the TIN runs there); the main thread still uses atomics. |
| O6 | Skip `perim_edges` lookups for interior edges; CSR fans and node cells in `magnetize`/`collapse_passes`; ledger faces instead of `edge_owner` in collapse passes | Not done (the `perim` flag invariant across splits and collapses needs proof). |
| O7 | Seed lattice rows in parallel stripes | Not done (seed generation is now 3.5 s at 1.5M cells). |
| O8 | Recycle the hashing buffers | Done (with F2). |
| O9 | One Newton step in `Ext::sqrt`; stamp array in `pair_breaklines` | Stamp array done; the second Newton step is kept (proved unnecessary by the review, but harmless). |
## Identity

the corpus harness runs one build on every case and keeps every output; `compare`
checks two such trees file by file. The cases:

- the `mesh` command on the 16 HEC-RAS 7.0.1 corpus geometries (`chain.py`'s stored areas) with
  stored seeds, generated seeds, and generated seeds with `--repair` (48 runs);
- the `chain.py` end-to-end cases: Cummins 1 m generated with `--repair` and stored, Cummins low
  detail, the ten sg_* SA/2D-connection and multi-part cases and the three RAS Mapper areas,
  each RAS Mapper reference also with `--numbering rasmapper` (21 runs);
- `bench_legacy` on every fixture of fx5, inputs-v3, inputs-v4 and inputs-v5-seedgen (86
  fixtures) with stored and with generated seeds (172 runs), writing a standalone HDF with a
  fixed data date. Each run also captures the `legacy-compare --hec-face-checks` verdict
  and arithmetic counters.

The comparison covers exit codes, stdout, stderr, geometry text, manifests, bench reports,
and HDF files. The driver normalizes run timings, run output roots, and the SHA-256 of
the timestamped output HDF. It compares input SHA-256 values, `breakline_source` and
numbering diagnostics. HDF bytes must match after normalizing object-header modification
timestamps (message 0x12) and the DSS `Data Date` strings written by `mesh`.

### Post-merge qualification

Both comparisons used release builds with Rust 1.100.0 and `--features hdf5`. Main at
`5a868ca` could not build with this feature because the native RAS2025 reader still
called HDF5 C-wrapper methods removed in #93. The baseline and the merged branch both
include the same compatibility fix (`1f85484`), which routes those reads through the
pure-Rust HDF reader. The legacy baseline contains the main mesher and pipeline.

| Comparison | Mesh runs | Stored and generated fixture runs | Files compared | HDF outputs | Differences |
|---|---:|---:|---:|---:|---:|
| Main with the compatibility fix vs merged branch | 69 | 172 | 1,660 | 232 | 0 |
| Merged branch threaded vs `FAST_MESH_THREADS=1` | 69 | 172 | 1,660 | 232 | 0 |

The original pre-review comparison of `9ac2cdf` against `2bc4a6b` is recorded in
[benchmarks.md](benchmarks.md#identity-evidence).

## Fast exact HEC TIN (`legacy-fast-tin`, 2026-11-23)

This pass replaces the unfiltered Bowyer–Watson TIN in `src/legacy/mesh_tin.rs` with an exact accelerated implementation while keeping the previous unfiltered implementation under `#[cfg(test)]` (`src/legacy/mesh_tin_ref.rs`) as a differential oracle. **Every mesh output is bit-identical** to `legacy-701-perf` (`7a80f4a`) across both `TinArithmetic::Double` (64-bit) and `TinArithmetic::X87Extended` (32-bit `<= 5500` cells). The rules were read from RAS Mapper 7.0.1 to form hypotheses and re-implemented from prose descriptions; no HEC code is copied.

### Why `hec_order` was slow

Profiling `hec_order` on Cummins2D 1 m (1,511,766 cells) showed that row-major top-to-bottom insertion deletes an average of **29.8 triangles/seed** (45.1M total) and runs **60.6 in-circle tests/seed** (91.6M total, 84% of TIN time), because the active row spans an ephemeral ~25–45-triangle frontier comb down to the bottom super-vertex that is torn down and rebuilt on every seed.

This pass also corrects the note in [Remaining hot spots](#remaining-hot-spots-ranked) item 2 (*"The model must be evaluated for every square"*): `in_circle` returns a `bool`, not a coordinate. Each `.NET Math.Pow(x, 2)` differs from `fl(x * x)` by at most 1 ULP, so exact `netpow::square` (and `x87::Ext`) evaluations can be skipped whenever a conservative error bound proves sign invariance, eliminating ~96–98.5% of `Math.Pow` calls on large `Double` meshes and ~89–93% on `X87Extended` meshes with zero unresolved calls and zero decision flips.

### Changes (`src/legacy/mesh_tin.rs`)

| Change | Mechanism | Why the output is bit-identical |
|---|---|---|
| **64-byte inline `Tri`** (`#[repr(C, align(64))]`, compile-time size assertion, zero `unsafe`) | Stores vertices, neighbours, flags, lazy cached double circumcircle `(cc_x, cc_y, cc_r2)`, and axis-alignment metadata (`FLAG_AXIS_*`, `axis_val`) in one cache line. | Non-degenerate triangles have at most one vertical and one horizontal edge; recording the shared coordinate skips vertex loads in `axis_excluded` whenever `q` does not lie on that line. |
| **Two-stage exact-sign predicate filter** (`in_circle_fast_filter`, `in_circle_double_filtered`, `in_cavity_cc_first`) | Stage 1 (division-free, `sqrt`-free, `netpow`-free) guards both `Double` and `X87Extended`; Stage 2 / inline cache guards `Double` on `r2 in (1e-250, 1e250)` with a `±1e-14 * r2` band before calling `netpow::square`. | See [Predicate filter soundness proof](#predicate-filter-soundness-proof) below; accounts explicitly for subnormal/underflowed component products, x87 double spills and box checks, and the empirical `.NET Math.Pow` 1-ULP runtime premise. |
| **Exact point location** (`locate_exact`) | Runs the identical triangle walk from `self.walk` as the reference on general insertions (`insert_v6`), avoiding spatial-grid shortcuts that could bypass floating-point two-cycle early termination (`prev == next`). | Literally identical walk and termination rule to the reference on all non-comb steps; comb steps (`insert_v7`) additionally verify `self.walk` lies in `{s_right, s_perm_b, F[0..W]}` where every walk cross product is `±dx*dy` (`>10^6×` rounding margin). |
| **`v7` O(1) frontier-comb compression** (`CombState`, `try_capture_comb`, `insert_v7`, `flush_comb`) | On steady-state regular lattice runs (`W` in `3..=128`, `0.4 <= dx/dy <= 2.4`, `dx, dy` in `[1e-55, 1e55]`, `coord_max <= 1e6 * dx`, `self.free.is_empty()`), keeps the `W` ephemeral comb triangles symbolically in 256-slot ring buffers and applies the closed-form LIFO slot permutation for `W -> W`, `W -> W - 1`, and `W -> W + 1`. | Inside `[1e-55, 1e55]` with `coord_max <= 1e6 * dx`, every omitted intermediate (`d`, squared lengths, cubic circumcenter numerators `<= 1.8e4 * dx^3`) stays strictly in `(1e-166, 2e169)` (excluding Double overflow at `s = 1e103` and cubic underflow at `s = 1e-105`); `F[k]` (`k >= 1`) satisfies `|q - C_k|^2 - R_k^2 = -2 k dx^2 < 0`; verified top triangles have `y_c = q.y + 1.5 dy` and `R <= 1.3 dy`, failing the y-box check; boundary triangles (`T_bot`, `F[0]`, `Perm_B`, `R_next..R_next3`) use `in_circle_two_stage`; `self.free.is_empty()` certifies fresh `N`/`N+1` slot appends. Any guard miss flushes identically before running `insert_v6`. |
| **Flat CSR `Fans`** (`pub struct Fans`) | Replaces `Vec<Vec<u32>>` with contiguous `offsets` + `data` buffers populated in two passes. | Stores the exact same per-cell neighbour slices in the same order without per-cell heap allocations. |

### Predicate filter soundness proof

1. **Empirical `.NET Math.Pow` 1-ULP runtime premise:** Both filter stages assume `netpow::square(host, z)` differs from `fl(z * z)` by at most 1 ULP ($\le 2u \cdot \text{fl}(z^2)$ on normal squares and $\le 2\eta$ on subnormal squares, where $\eta = \text{MIN\_POSITIVE}/2 < 1.2\times 10^{-308}$). This premise is empirical, verified across 4 million arguments on `[1e-4, 1e8]` in `src/legacy/netpow.rs` plus 58,200 X64 (`ucrtbase_clr0400.dll`) and 18,200 X86 (`netpow32 --pc64`) samples spanning binary exponents `-540..512` (subnormal squares through near-overflow, max error 1 ULP on both hosts).
2. **Stage 1 (`in_circle_fast_filter`, shared by `Double` and `X87Extended`):** Let $\hat{u} = b - a$, $\hat{v} = c - a$, $\hat{w} = q - a$, $\hat{D} = \hat{u}_x \hat{v}_y - \hat{u}_y \hat{v}_x$, and $\hat{\Delta}_3 = \hat{D}|\hat{w}|^2 - (\hat{w}_x \hat{n}_x + \hat{w}_y \hat{n}_y)$, so $|\hat{w}-\hat{o}|^2 - |\hat{o}|^2 = \hat{\Delta}_3 / \hat{D}$ for $\hat{D} > 0$. With $u = 2^{-53} \approx 1.11 \times 10^{-16}$ (dominating x87's $2^{-64}$ and its spilled double `n3`, `x`, `y`, `r`):
   - **Exponent guard & explicit additive underflow bound:** `1e-130 < bc_sum < 1e130`, `q2 < 1e130`, and `a_max < 1e65` keep every triangle intermediate strictly normal and overflow-free (`det2 > 1e-134`, `R^2 >= max(b2, c2)/4 > 1e-131`, `|nx|, |ny| <= 2e195`, `R^2 <= 1e138`). Small query coordinates (e.g. `q = (1e-160, -1e-160)`) or small component differences may still underflow individual products with absolute error $\le \eta$ (or $2\eta$ for `Math.Pow`); scaled by $\hat{D} \le \text{bc\_sum}$, total additive underflow across `det3`, `S_r`, and `S_d` is $\le 6\eta\,\text{bc\_sum} + 3\eta < 10^{-38}(10^{-9}\text{bc\_sum}^2)$ since $\text{bc\_sum}^2 > 10^{-260}$, and is completely absorbed by `bc_sum * bc_sum`.
   - **Aspect guard:** `det2 > 1e-4 * bc_sum` bounds relative error in `det2` / `d` / `n7` below $2 \times 10^4 u \approx 2.2 \times 10^{-12}$, guaranteeing $\hat{D} > 0$ (`Degenerate` impossible) and $\hat{D}|\hat{o}|^2 \le 2501(b_2 + c_2)^2$.
   - **Centre shift, x87 spills & box checks:** Summing `det3` rounding, the circumcentre rounding shift $\delta$ (where $|\delta|^2$ cancels identically in $|\hat{w}-(\hat{o}+\delta)|^2 - |\hat{o}+\delta|^2$), and 1-ULP `Math.Pow` square differences yields total worst-case error $< 2 \times 10^{-11}(\text{perm} + a_{\max}(\text{det2}\,q_{\max} + \text{mag\_nx} + \text{mag\_ny}) + (b_2 + c_2)^2)$. Factor `1e-9` (~50× margin) returns `Some(false)` only when `det3 > err` and `Some(!axis_excluded(...))` only when `det3 < -err` (where in Double $dx, dy < r$ and in x87 `u <= (1+u)*u.to_f64() < re`, so both box checks pass strictly in both hosts).
3. **Stage 2 / inline cache (`in_circle_double_filtered`, `in_cavity_cc_first`, `Double` only):** Uses the exact IEEE-754 operation sequence of `in_circle_double` for `(x, y)` on `r2 in (1e-250, 1e250)` and `d2 < 1e250`. Under the empirical 1-ULP runtime premise, $|S_r - r_2| \le 4.1u\,r_2 + 4\eta$ and $|S_d - d_2| \le 4.1u\,d_2 + 4\eta$, where the additive component underflow budget $8\eta < 10^{-307}$ is $>43$ orders of magnitude below the $\pm 10^{-14} r_2$ ($> 10^{-264}$, $\approx 90u$) band; outside the band both axis box checks and `sqrt(S_d) <= sqrt(S_r)` have provably identical sign to `in_circle_double`.

### Measured vs projected results (`legacy-fast-tin`)

- **Measured pure-TIN speedup (2026-11-23, median of 3 interleaved runs, `mesh_tin::tests::bench_fast_vs_reference_tin`, exact `TinOrder` bit-equality asserted on every area):**
  - Weise g08 (2,702 cells, `X87Extended`): **91.0 ms → 5.0 ms (18.2×)**
  - Muncie g02 (5,391 cells, `X87Extended`): **101.3 ms → 7.0 ms (14.4×)**
  - BaldEagle g01 (87,039 cells, `Double`): **184.3 ms → 28.4 ms (6.48×)**
  - San Gabriel LBSG_504 (403,801 cells, `Double`, 7,733 breaklines): **693.7 ms → 301.3 ms (2.30×)**
  - Cummins2D 1 m (1,511,766 cells, `Double`): **4,993.0 ms → 970.2 ms (5.15×)** (best run `939.6 ms`)
- **Measured end-to-end A/B timings (2026-11-23, `perf_ab.py`, `legacy-701-perf` @ `7a80f4a` vs `legacy-fast-tin`, median of 3 interleaved runs on a shared host):**
  - **Cummins2D 1 m (1,511,766):** stored `48.1 s → 38.7 s` wall (`1.24×`), `42.6 s → 36.1 s` CPU (`mesh_tin` median `956.5 ms`); generated + `--repair` `105 s → 79.6 s` wall (`1.32×`), `110 s → 83.2 s` CPU (`mesh_tin` `3.75 s` across 4 rounds, peak RAM `2.15 GB → 2.09 GB`).
  - **San Gabriel LBSG_504 (403,801):** stored `10.9 s → 11.9 s` wall (load variance 51–98% busy; CPU `11.8 s → 11.6 s`, `mesh_tin` `313.7 ms`); generated + `--repair` `20.6 s → 18.8 s` wall (`1.10×`), `22.7 s → 21.5 s` CPU (`mesh_tin` `755.9 ms` across 3 rounds).
  - **BaldEagle g01 (87,039):** stored `1.41 s → 1.35 s` wall (`1.05×`), `1.58 s → 1.39 s` CPU (`mesh_tin` `27.8 ms`); generated + `--repair` `2.83 s → 2.52 s` wall (`1.12×`), `3.33 s → 2.84 s` CPU (`mesh_tin` `85.8 ms` across 3 rounds).
  - **Muncie g02 (5,391, x87):** stored `0.32 s → 0.19 s` wall (`1.66×`), `0.19 s → 0.12 s` CPU; generated + `--repair` `0.38 s → 0.26 s` wall (`1.47×`), `0.25 s → 0.17 s` CPU.
  - **Weise g08 (2,702, SI, x87):** stored `0.23 s → 0.15 s` wall (`1.56×`), `0.12 s → 0.06 s` CPU (`mesh_tin` `5.0 ms`); generated + `--repair` `0.25 s → 0.19 s` wall (`1.31×`), `0.16 s → 0.11 s` CPU.
  - Full A/B table in [benchmarks.md](benchmarks.md#fast-exact-hec-tin-legacy-fast-tin-2026-11-23). On threaded `Double` runs, `mesh_tin` already runs on a helper thread alongside Voronoi, so wall-clock gains are largest on x87 areas (where the TIN was on the critical path) and multi-round `--repair` runs, while process CPU time drops across every area and the serial TIN bottleneck is removed (`~0.9–1.1 s` at 1.5M cells).
- **Projected downstream headroom (not yet implemented in this PR):** multi-round TIN reuse inside `--repair` (stacked PR `legacy-repair-tin-reuse`), downstream mesh-stage parallelization, `table_layout::derive` deduplication, unified `TinTris` pipeline, and parallel HDF5 chunk deflate remain projected opportunities.

### Identity (`legacy-fast-tin`)

All runs used Rust 1.100.0 release builds with `--features hdf5` and `FAST_MESH_NETPOW32`.

| Comparison | Mesh runs | Stored and generated fixture runs | Files compared | HDF outputs | Differences |
|---|---:|---:|---:|---:|---:|
| `main` (`35a6b6f`) vs `legacy-fast-tin` (`--ignore-netpow-calls`) | 69 | 172 | 1,660 | 232 | 0 |
| `legacy-fast-tin` threaded vs `FAST_MESH_THREADS=1` (strict) | 69 | 172 | 1,660 | 232 | 0 |

`--ignore-netpow-calls` is opt-in and suppresses only the executed `calls`, `in_band`, `resolved`, and `differed` counts in `compare.txt` while keeping the host label (`X64`/`X86`), line presence, and `unresolved` count strict (note that `0 unresolved` covers only the calls actually attempted after filtering; skipped sign-invariant predicates do not exercise native-availability coverage for those sites). In strict mode against `main` (`35a6b6f`, without `--ignore-netpow-calls`), **0 non-`compare.txt` files differ** across all 1,660 files (all 69 `mesh` runs, 232 HDFs, 232 manifests/reports including `breakline_source` and input SHA-256); the 171 `compare.txt` differences are solely the intentional reduction in executed `Math.Pow` call counts (for example: BaldEagle g01 stored X64 `10,358,606 → 431,914`, -95.8%; Muncie g02 stored X86 `330,840 → 24,740`, -92.5%; Weise g08 stored X86 `126,208 → 13,368`, -89.4%), with host labels and `0 unresolved` matching strictly on every run. Release differential tests (`mesh_tin::tests::fixture_differential_matches_reference`) also verified bit-identical `TinOrder` against `mesh_tin_ref` across all **86 / 86 fixtures** (`fx5`: 17, `inputs-v3`: 29, `inputs-v4`: 27, `inputs-v5-seedgen`: 13).

## Multi-round TIN reuse (`legacy-repair-tin-reuse`, 2026-11-23)

Stacked on `legacy-fast-tin` (`5430bbc`), this pass adds exact multi-round TIN reuse (`TinCache`) to `mesh --repair` while preserving 100% identical control flow and error precedence to from-scratch `generate_with_lines`. **Every output is bit-identical** to `legacy-fast-tin` across all 241 corpus and reference cases (1,660 files, 232 HDF outputs, 0 differences in strict mode, both threaded and `FAST_MESH_THREADS=1`).

### Correction to "What was considered and not done" (2026-11-22)

The 2026-11-22 pass noted that incremental re-meshing inside `--repair` could not preserve HEC's numbering because removing a seed or appending midpoints changes later slot reuse. Further differential tests established that HEC inserts seeds strictly in index order without re-sorting, so:

1. **Ratio-escalation rounds (`Ratio:a->b`)** do not change `seeds`, `frame`, `tol`, or `arith`: the entire cached `Arc<TinOrder>` (including `TinTris`) is reused at `0–0.6 ms`.
2. **Add-only midpoint rounds (`MaxFaces:midpoints(+k)`)** append strictly at the end of `seeds`, leaving insertions `0..N-1` bit-identical whenever `compute_frame` is bit-equal (automatically true unless `N -> N+k` crosses a extent-ratio threshold `{100, 1000, 10000}` or expands the minimum dx/dy ratio rule past the perimeter). Restoring `FastTin` from the flushed topology and inserting only the `k` appended points yields a bit-identical `TinOrder`.
3. **Late-suffix seed removals (`FacePerimeterConnection`, `DuplicatePoints`, `CompiledPolygon`)** frequently remove indices near the end of the seed list (for example Cummins2D 1 m removes index `1,396,035 / 1,511,693` = 92.3%, `sg505` removes `234,905 / 235,675` = 99.7%, and `sg_g` removes `1,399..1,402 / 1,665` = 84.0%). Saving compact flushed `TinSnapshot` checkpoints (24 B/tri) at 75% and 90% during full builds (retained even if a late-suffix duplicate aborts Round 1) lets Round 2 resume from the latest valid checkpoint and replay only the suffix.
4. **Certified restored operational state & guard fallback:** every reuse path checks bit-equality of `arith`, `tol`, `frame`, `offset`, and the relevant seed prefix (plus `tin.free.is_empty()`, certifying O(1) that no triangle slot carries `FLAG_DELETED` and the restored free list matches `Vec::new()`). Because `legacy-fast-tin` uses exact triangle-walk location (`locate_exact`, no spatial-grid hint state), `FastTin::from_topology` restores only exact topology, translated points, and `walk`, with lazy circumcircle caches invalidated (`flags = 0`) and `comb` inactive — certifying bit-identical operational state to an uninterrupted build from seed 0. Any guard mismatch releases all stale cached buffers (`last_order`, `last_seeds`, `checkpoints`, `ckpt_seeds`) before allocating the fresh `FastTin` and new checkpoints.
5. **Exact error precedence (Round-1 early reject removed):** an earlier draft short-circuited Round 1 on HEC TIN/replay rejections right after `spade` + circumcenters. Independent review found a 14-seed / 8-vertex slotted-perimeter reproducer where Voronoi clipping returns `InconsistentClipping` before HEC's late `DuplicatePoints` error is translated (`hec_or` keeps `InconsistentClipping` when `tin.is_err()`), so early rejection changed error precedence and downstream repair seeds. `generate_with_lines_cached` therefore spawns the helper after `spade` + circumcenters and follows the exact same control flow and error precedence as `generate_with_lines` (keeping overlapped TIN/replay and multi-round reuse; covered by `rank3_codex_repro_error_precedence_matches_from_scratch` and `rank3_randomized_repair_matches_from_scratch_every_round`).
6. **Cache preservation & memory hygiene:** `TinCache` is handed to the helper thread through a shared `Arc<Mutex<Option<TinCache>>>` drop guard so the cache and its stats/checkpoints are recovered intact even if helper spawn fails, an earlier clipping error drops the helper unused, or the helper unwinds. `construction::Stage.order` holds `Option<Arc<TinOrder>>` (zero clone), stale `last_order` is dropped before `into_hec_order()` (add-only) and before `FastTin::from_topology` (checkpoint resume), `TinCache` is dropped before the final `Ras.exe` text-rounded host rebuild, and the per-edge `seq`/`ids` scratch buffers in `interior faces` (`src/legacy/mod.rs`) are hoisted outside the Voronoi-edge loop (~22.5M heap alloc/free calls avoided per round at 1.5M cells).

### Measured vs projected results (`legacy-repair-tin-reuse`)

- **Measured TIN & end-to-end A/B timings (2026-11-23, `perf_ab.py`, `legacy-fast-tin` @ `5430bbc` vs `legacy-repair-tin-reuse`, median of 3 interleaved runs on the shared workstation):**
  - **Cummins2D 1 m (1,511,766 cells, generated + `--repair`, 3 repair rounds + host rebuild):**
    - Reuse counters: `full=1 ratio=0 add_only=1 ckpt=1 fallback=0`.
    - `[prof] mesh_tin` total: **`3,974.3 ms → 2,479.0 ms` (1.60× overall; `2,902.7 ms → 1,506.3 ms` = 1.93× across the 3 repair rounds)**: Round 1 `961.5 → 1,021.4 ms` (full + 75%/90% ckpts), Round 2 **`960.2 → 296.5 ms` (3.24×, 90% ckpt resume `1,360,523/1,511,692`)**, Round 3 **`981.0 → 188.4 ms` (5.21×, add-only `+74`)**, final host rebuild `963.3 → 972.7 ms`.
    - `repair (total)`: **`42.80 s → 40.56 s`**; end-to-end wall **`70.1 s → 66.3 s` (1.06×, all 3/3 repeats faster: `68.23/78.63/70.06 s → 63.07/66.26/68.09 s`)**, CPU **`78.1 s → 74.0 s`** (3/3 repeats lower); peak RAM `2.09 GB → 2.25 GB` (+0.16 GB for the two compact 24 B/tri checkpoints during repair, released before final host rebuild).
    - Stored seeds (`cummins_1m.stored`): wall **`36.0 s → 32.7 s` (1.10×)**, CPU `33.5 s → 31.7 s`, peak RAM unchanged (`2.07 GB`), benefiting from the zero-allocation `interior faces` scratch reuse.
  - **High-cell-count guard-fallback peak RSS (`Cummins2D 1 m`, `1,511,766 → 1,511,765` seeds with seed 0 removed forcing `guard_fallbacks=1, full_builds=2`, median of 3):** no cache (`tin_nocache_cummins_two_round_peak_rss`) **`442.6 MB`** (`3.01 s`) vs `TinCache` guard fallback (`tin_cache_cummins_guard_fallback_peak_rss`) **`594.8 MB`** (`3.19 s`, **+152.2 MB** — releasing stale `last_order` and `checkpoints` before fallback allocation prevents 2× transient peak overlap).
  - **San Gabriel LBSG_504 (403,801 cells, generated + `--repair`):** reuse `full=1 add_only=1`; `[prof] mesh_tin` `834.3 ms → 632.2 ms` (Round 2 add-only `+42`: **`288.2 ms → 65.2 ms` = 4.42×**); CPU **`20.5 s → 20.0 s`**, peak RAM `692 MB → 691 MB`.
  - **BaldEagle g01 (87,039 cells, generated + `--repair`):** reuse `full=1 add_only=1`; `[prof] mesh_tin` `100.0 ms → 72.7 ms` (Round 2 add-only `+4`: **`29.8 ms → 10.2 ms` = 2.92×**); `repair (total)` `1.37 s → 1.27 s`; wall **`2.74 s → 2.34 s` (1.17×)**, CPU **`2.83 s → 2.61 s`**, peak RAM unchanged (`174 MB`).
  - **Weise g08 (2,702, x87) & Muncie g02 (5,391, x87):** 1 repair round + host rebuild (`full=1`, no multi-round reuse opportunity); wall `0.19 → 0.17 s` and `0.24 → 0.25 s`, CPU lower (`0.16 → 0.11 s` and `0.20 → 0.19 s`).
  - **Cummins low-detail (`2D Face Min Length Ratio=0.05 → 0.10`, 8 repair rounds + host rebuild):** exercises every reuse and fallback path in one real geometry (`full=2 ratio=1 add_only=5 ckpt=0 fallback=1`): `[prof] mesh_tin` across the 8 repair rounds drops **`1,224.1 ms → 457.8 ms` (2.67×)** (`[136.8, 38.6, 30.1, 29.5, 28.7, 27.4, 0.8, 165.9] ms`, with Round 7 `Ratio:0.05->0.1` full reuse at **`0.8 ms`** and Round 8 clean guard fallback after `CompiledPolygon` removes index 473 < 75%); wall median drops **`19.04 s → 17.51 s` (1.09×, 3/3 repeats faster)**, CPU drops **`21.41 s → 19.92 s`**, peak RAM unchanged (`374.7 MB → 374.7 MB`), `repair (total)` `15.43 s → 13.92 s`.
  - Full A/B table in [benchmarks.md](benchmarks.md#multi-round-tin-reuse-legacy-repair-tin-reuse-2026-11-23). Because `mesh_tin` already runs on a helper thread alongside Voronoi after `legacy-fast-tin`, multi-round TIN reuse primarily cuts CPU work, removes TIN tail latency on ratio-bump / multi-midpoint repair ladders, and eliminates Windows heap-lock contention in `interior faces`.
- **Projected downstream headroom (not yet implemented):** downstream mesh-stage parallelization (Voronoi, `place_facepoints`, `Ledger::new`, direct-ledger `collapse_passes`, `magnetize` pre-filter), `table_layout::derive` deduplication, unified `TinTris` pipeline, and parallel HDF5 chunk deflate remain projected opportunities.

### Identity (`legacy-repair-tin-reuse`)

All runs used Rust 1.100.0 release builds with `--features hdf5` and `FAST_MESH_NETPOW32` (strict single- vs multi-thread parity assumes a functioning native `netpow` oracle on both runs, as falling back on native helper failure yields correctly rounded values).

| Comparison | Mesh runs | Stored and generated fixture runs | Files compared | HDF outputs | Differences |
|---|---:|---:|---:|---:|---:|
| `main` (`35a6b6f`) vs `legacy-repair-tin-reuse` (`--ignore-netpow-calls`) | 69 | 172 | 1,660 | 232 | 0 |
| `legacy-fast-tin` (`5430bbc`) vs `legacy-repair-tin-reuse` (strict) | 69 | 172 | 1,660 | 232 | 0 |
| `legacy-repair-tin-reuse` threaded vs `FAST_MESH_THREADS=1` (strict) | 69 | 172 | 1,660 | 232 | 0 |

## Shared HEC layout, parallel validate/seeds701/text and overlapped write (`legacy-w2-rank4-layout-validate-text`, 2026-11-23)

Stacked on `legacy-repair-tin-reuse` (`0c9fe0d`), this pass implements Workstream W2 Rank 4: deduplicating `table_layout::derive` between `validate` and the HDF writer, parallelizing `table_layout::derive_with`, `validate`, `seeds701`, and geometry-text parse/format/round, and overlapping geometry-text work with HDF writing and file hashing. **Every output is bit-identical** to `legacy-repair-tin-reuse` (`0c9fe0d`) across all 241 corpus and reference cases (1,660 files, 232 HDFs, 0 differences in strict mode, both threaded and `FAST_MESH_THREADS=1`).

### Changes and exactness reasoning

| Change | Where | Why the output is identical (fixed merge order, zero FP reordering) |
|---|---|---|
| **Deterministic scoped parallelism** (`par::map_ranges`, `par::map`, `par::join`, `par::with_threads`) | `src/par.rs`, `src/legacy/netpow.rs`, `src/legacy/mod.rs` | Dependency-free `std::thread::scope`. Every helper returns chunk results in input range order; all reductions and error checks merge in exact input order. `FAST_MESH_THREADS=0` or `1` runs everything inline on the calling thread; worker threads inherit thread count and propagate `netpow` capture tallies back on join. |
| **Shared `LayoutTables` between `validate` and the HDF writer** (`validate_with_layout`, `all_interior_fans_closed`, `write_standalone_with_tables`, `replace_or_add_area_in_copy_with_tables`) | `src/table_layout.rs`, `src/validate.rs`, `src/export/writer.rs`, `src/pipeline/mod.rs`, `src/pipeline/write.rs` | `validate_with_layout` calls `table_layout::derive_with(m, hints)` once and hands the `Arc<LayoutTables>` to the writer. Proof that `derive_with(m, hints) == Ok(tables)` plus `all_interior_fans_closed(m, &tables)` implies `derive(m).is_ok()`: Step 1 (`cell_faces`) does not read `hints`; perimeter facepoints (`cells[0]` is a ghost cell) ignore `hints`; for every interior facepoint (`cells[0]` real), `cells.len() == faces.len()` holds iff the deterministic transition `cur -> next(cur)` closed back at `start` after `|incident|` steps without hitting a ghost cell, proving `incident` is a single cycle so `derive(m)`'s default start traverses the same cycle. Any derivation error or open non-perimeter fan falls back to `table_layout::derive(m)` so `non_manifold_vertex` error conditions and messages match `validate` verbatim. |
| **Flat CSR + parallel `table_layout::derive_with`** | `src/table_layout.rs`, `src/export/mod.rs` | Replaces per-face `HashMap` edge lookup and `Vec<Vec<usize>>` incident lists with flat CSR arrays (`edge_flat` scanned in reverse for last-insert-wins equivalence, `fp_flat`). `cell_faces`, `faces_normal_length`, and facepoint fan walks run in parallel across contiguous ranges and merge in exact cell/face/facepoint order, returning the earliest error in index order. `export::area_stats` computes per-cell polygon areas in parallel and sums/min/maxes sequentially in ascending cell order so floating-point addition order is unchanged. |
| **Parallel `validate` with thread budget** | `src/validate.rs` | Runs `(table_layout::derive_with, validate_cells_and_faces)` concurrently with `check_crossings` under a split thread budget (`na + nb = nt`), then `find_coincident` concurrently with `perimeter_loops`. Per-cell geometry uses a 16-vertex stack buffer (zero heap allocation for normal cells) and reduces `area_sum`, min/max, histogram, and findings sequentially in ascending cell order. `check_crossings` computes segment lengths in parallel, sums `mean_len` sequentially in segment order, and merges crossing pairs through a `BTreeSet<(usize, usize)>` so findings emit in sorted `(fa, fb)` order. |
| **Parallel `seeds701` (`lattice`, refinement regions, Steps 1–2, 4, 5)** | `src/legacy/seeds701.rs` | `lattice` evaluates row stripes in parallel and merges in exact `(row, col)` order; when `outer: Some` is present, the sticky `flag` pass scans the merged lattice points sequentially in exact order. Refinement-region `keep` masks, Step 1 (`polylines` + `reg_parts`), and Step 2 (`blocked`) are pure per-item predicates merged in exact index order. Step 4 builds per-line removal `ClearingTin`s (sharing `side0` with `side1` when `reach` and `cap` match on polylines) and runs the pure `bbox`/`seg_dist`/`pix.inside` (+ analytic) pre-filter in memory-bounded parallel batches, then runs `ClearingTin::contains` sequentially in exact `(line, side, near)` order (preserving its mutable `walk` hint). Step 5 computes chords, perpendiculars, `pix.inside`, and `pix.at_least` in parallel across `(row, line, side)` and runs the stateful blanking grid deduplication sequentially in exact `(row, line, side, chord)` order. |
| **Cached x87 powers + parallel `gtext::read_fixed` & zero-alloc/parallel `text`** | `src/gtext.rs`, `src/pipeline/text.rs` | `parse_hec_f64` caches the 28 exact `Ext` powers of 10 (`10^k` and `1/10^k`) in a `LazyLock` and parses ASCII digits without heap allocation. `read_fixed` pre-scans line field counts to locate the exact stopping line and parses line chunks in parallel, preserving exact `BadNumber`-before-`Truncated` precedence. `text::decode`/`encode` take a fast ASCII path; `format_field_buf`/`push_field` use a 16-byte stack `FieldBuf`; `round_points` and `format_points_block` run in parallel and merge in exact point order. `text::apply` uses borrowed/block `Piece`s and applies `2D Locked=` directly in `body` (falling back to `set_locked_in_geometry_text` when the following line is `BC Line Name=` or `LCMann Region Time=`). `verify_parsed` checks point bit equality without allocating temporary vectors. |
| **Overlapped geometry text, `source_hdf_checks`, hashing, and HDF write** | `src/pipeline/write.rs` | (1) Overlaps initial `source_sha` with `(geom_sha, text::decode, gtext::parse)`, checking `source_sha?` first and completing before any HDF read. (2) Overlaps `text::apply + text::verify_parsed + text::encode + out_geom_sha + source_hdf_checks` (keeping the full `reader::read_area` check) with standalone checks, projection resolution, staging, and `write_hdf`; checks `text_res?` first and cleans up staging on error. (3) Overlaps `check_unchanged` with `sha256_file(&st.hdf)`, checking `unchanged_res?` first so input-tamper checks keep their exact barrier and error precedence. |

### Measured results & identity (`legacy-w2-rank4-layout-validate-text`)

Measured via the corpus harness (n = 3 interleaved repeats against `legacy-repair-tin-reuse` @ `0c9fe0d`, Rust 1.100.0 `--release --features hdf5`, `FAST_MESH_NETPOW32`) on the shared workstation (i7-11700K, 8 cores; **host CPU was 55–100%, mostly 85–100% busy** from concurrent agent builds and HEC-RAS runs, making wall times on short runs noisy; full tables in [benchmarks.md](benchmarks.md#shared-hec-layout-parallel-validateseeds701text-and-overlapped-write-legacy-w2-rank4-layout-validate-text-2026-11-23)):

- **Cummins2D 1 m (`H:` share, 1,511,766 cells):**
  - Stored seeds: wall **`55.8 s → 31.2 s` (1.79×)**, CPU **`39.7 s → 31.6 s`**; `validate` `4,223 → 2,268 ms` (**1.86×**), `text apply+verify` `3,972 → 382 ms` (**10.38×**, overlapped), `write_hdf` `12,276 → 6,591 ms` (**1.86×**).
  - Generated + `--repair`: wall **`90.4 s → 84.2 s` (1.07×, 3/3 repeats faster)**, CPU **`87.9 s → 82.0 s`**; `seed generation` `4,841 → 2,722 ms` (**1.78×**), `validate` `4,558 → 2,552 ms` (**1.79×**), `text apply+verify` `3,276 → 434 ms` (**7.55×**, overlapped), `write_hdf` `9,128 → 7,082 ms` (**1.29×**).
- **Cummins2D 1 m (local `D:`, 1,511,766 cells, 96–100% host busy):**
  - Stored seeds: wall **`56.7 s → 35.7 s` (1.59×, 3/3 faster)**, CPU **`39.9 s → 33.0 s`**; `validate` `6,280 → 3,291 ms` (**1.91×**), `text apply+verify` `4,030 → 626 ms` (**6.44×**, overlapped), `write_hdf` `13,668 → 7,794 ms` (**1.75×**).
  - Generated + `--repair`: wall **`109.2 s → 86.9 s` (1.26×, 3/3 faster)**, CPU **`90.5 s → 80.1 s`**; `seed generation` `5,357 → 3,434 ms` (**1.56×**), `validate` `4,701 → 2,939 ms` (**1.60×**), `text apply+verify` `3,171 → 833 ms` (**3.80×**, overlapped), `write_hdf` `11,095 → 9,452 ms` (**1.17×**).
- **San Gabriel LBSG_504 (403,801 cells):** stored wall **`17.8 s → 11.4 s` (1.56×)**, CPU `13.2 → 11.1 s` (`text` `1,350 → 411 ms`, `write_hdf` `4,972 → 2,899 ms`); `--repair` wall **`26.9 s → 23.2 s` (1.16×)**, CPU `24.3 → 22.6 s` (`seed generation` `2,171 → 1,552 ms`, `validate` `1,182 → 790 ms`, `text` `968 → 294 ms`, `write_hdf` `3,249 → 2,614 ms`).
- **BaldEagle g01 (87,039 cells) & Weise g08 (2,702 cells, SI):** short-run wall medians were noise-dominated under 81–100% shared-host contention (`be_g01` stored `2.03 → 2.30 s` / `--repair` `3.77 → 4.12 s`; `weise_g08` stored `0.72 → 0.60 s` / `--repair` `0.46 → 0.54 s`), while process CPU time fell on all four cases (`be_g01` `1.61 → 1.39 s` / `3.27 → 2.62 s`; `weise_g08` `0.11 → 0.08 s` / `0.14 → 0.12 s`) and the least-busy rep 2 showed wall speedups on all four.
- **Projected remaining headroom after Rank 4 (for stacked W2 PRs):** Rank 2 (parallel mesher stages) is projected to cut the ~17–18 s/round single-threaded mesher body at 1.5M cells down to ~4–6 s/round, and Rank 6 (parallel HDF chunk precompression via PR #102's `pzip` + parallel `read_area`) is projected to cut `write_hdf` from ~6.6 s to ~1.5–2.0 s, targeting **6–9 s stored / 10–13 s `--repair`** on local disk.

| Comparison | Mesh runs | Stored and generated fixture runs | Files compared | HDF outputs | Differences |
|---|---:|---:|---:|---:|---:|
| `legacy-repair-tin-reuse` (`0c9fe0d`) vs `legacy-w2-rank4-layout-validate-text` (strict) | 69 | 172 | 1,660 | 232 | 0 |
| `legacy-w2-rank4-layout-validate-text` threaded vs `FAST_MESH_THREADS=1` (strict) | 69 | 172 | 1,660 | 232 | 0 |

## Parallel mesher stages (`legacy-w2-rank2-parallel-mesher`, 2026-11-23)

Stacked on `legacy-w2-rank4-layout-validate-text` (`0ec52aa`), this pass implements Workstream W2 Rank 2: parallelizing the core `legacy_701` mesher stages (`place_facepoints`, `Ledger::new` via prefix sums, parallel short-face scans with per-pass ownership rebuilds, `apply_order`, `magnetize` pre-filter with CSR `NodeCells`, Voronoi clipping, `RingIndex::inside`, and `MeshTopology::from_faces`) and overlapping the HEC TIN helper with `spade`. **Every output is bit-identical** to `legacy-w2-rank4-layout-validate-text` and `legacy-repair-tin-reuse` (`0c9fe0d`) across all 241 corpus and reference cases (1,660 files, 232 HDFs, 0 differences in strict mode, both threaded and `FAST_MESH_THREADS=1`).

### Changes and exactness reasoning

| Change | Where | Why the output is identical (fixed merge order, zero FP reordering) |
|---|---|---|
| **Flat CSR `RingIndex` + zero-alloc queries** (`cell_start`/`cell_segs`, `segments_in_into`, `any_segment_in`) | `src/legacy/ringindex.rs`, `src/pipeline/lines.rs` | Each grid cell stores segments in strictly ascending `0..n` order, so single-cell `segments_in_into` queries skip sorting/deduplicating while producing the exact same ascending unique slice; multi-cell queries sort and dedup identically. `any_segment_in` evaluates pure boolean predicates with zero heap allocation. `area_lines_for` builds one `RingIndex` per area and evaluates breakline touch masks in parallel without double-testing `src.breaklines`. |
| **Overlapped `pending_tin` before `spade`, zero-alloc `cell_faces::replay`, + parallel Voronoi/clipping/rings** | `src/legacy/mod.rs`, `src/legacy/cell_faces.rs` | `pending_tin` depends only on `seeds`, `ring_abs`, `ring`, `nxt`, `origin`, `filter_tol`, `arith`, and `hec_ratio`, so spawning it before `spade` (capped to 1 thread via `spawn_with_threads(1)`, while pre-join main-thread parallel phases use `nt - 1` threads) overlaps `mesh_tin` + `cell_faces::replay` with both `spade` and Voronoi construction; early `spade`/`cc` errors drop `pending_tin` (discarding its `netpow` counts and restoring `TinCache`). `cell_faces::replay` uses compact 16-byte `Face` entries, inline `CellFaces` (`<= 8` faces without heap allocation, spilling rare larger cells to `extra`), a single hoisted `list3` buffer checked inline after each facepoint walk (removing ~`2N` per-cell and per-facepoint heap allocations that contended with the main threads on the Windows heap lock), and a `has_internal` bitmap guarding the `internal` duplicate pass — preserving exact integer/FP evaluation and `Verdict` output. `cc`, circumcenter merge predicates, `vedges`, `clip`, `class_inside`, `SeedOutsidePerimeter`, `centers`, `to_abs`, `check_numbering`, `hec_faces` ghost prefix sums, and `ZeroLengthFace` each evaluate independent items per range and merge in exact ascending index order (keeping exact earliest-error precedence). `uf.union` runs sequentially in `raw_edges` order and `class_sum` accumulates in exact `inner_tris` order so floating-point sums are bit-identical. `crossings` stays contiguous in ascending `ei` order (eliminating `edge_crossings`). Flat CSR `outgoing` chains each cell from its minimum source node `a` (identical to `BTreeMap::iter().next()`) and replays exact sequential `ifaces`-then-`pfaces` insertion on any `DuplicateA` cell so `PinchedCell` precedence is preserved. |
| **Parallel HEC stage preparation** | `src/legacy/construction.rs` | `apply_order` computes each ring's rotation independently and applies the rotations in cell order. A rotation preserves the directed edge multiset for each cell, so the last owning cell for each directed edge is unchanged. `Ledger::new` only reads the rings and can reuse the same owner table as `apply_order` and `place_facepoints`. `place_facepoints` computes from immutable seeds, ownership, perimeter geometry and the node's own starting point. It applies placements and reads or updates perimeter edge contents in ascending node order. `magnetize` computes only the initial eligibility mask in parallel. Moves reactivate the moved node's incident rings and contractions reactivate both endpoints' incident rings. Each later eligible node reads current neighbors and coordinates, with sums and tie-breaking in their original order. |
| **Parallel prefix-sum `Ledger::new_with_owner` & `Ledger::finish`** | `src/legacy/mesh_numbering.rs` | Flat `node_fp: Vec<u32>`. Facepoint creation uses atomic `fetch_min` on `((c << 32) | t)` and collects winners per cell range in ascending `(c, t)` order (identical `fp_node`/`node_fp`/creator). `owner.unique_owner` certifies manifold interior pairing in Pass 2a (falling back to `new_sequential` on any non-manifold/single-cell/mismatched edge so `broken` messages match verbatim); chunk prefix sums assign exact sequential face indices in Pass 2b; twin `cell_faces` slots resolve in parallel in Pass 2c; facepoint fan walks run in parallel and merge `broken` in ascending slot order. `Ledger::finish` builds `rings` and `fan_start` in parallel. |
| **Parallel `MeshTopology::from_faces` & `validate_rings`** | `src/topology.rs` | `validate_rings` uses a 32-entry stack buffer per cell in parallel and returns the earliest cell error. `from_faces` checks face bounds, `cell0`/`cell1`, and contiguous ghost numbering via chunk prefix sums, builds a flat CSR edge table keyed by `min(a, b)` for parallel duplicate checking and parallel ring-edge verification, and falls back to `from_faces_seq_check` on any face-table error so exact interleaved error precedence (`IndexOutOfRange`, `DuplicateFace`, `InvalidFaceCells`) is unchanged. |
| **Parallel repair helpers** | `src/pipeline/repair.rs` | `strictly_inside_all`, `SeedOutsidePerimeter`, and `non_simple_cells` evaluate per-item predicates in parallel and merge in ascending index order; `non_simple_cells` indexes only faces with non-empty `interior` (guarded by `has_int` bitmap) and `max_faces_midpoints` indexes only faces touching cells with `len > 8`. |

### Collapse order after contraction

A contraction can give multiple live ledger faces the same endpoints. The ledger
retains their cell pairs and may remain unbroken. The serial collapse pass rebuilds
ownership from the current rings and uses the last non-perimeter occurrence of
each directed edge. It sorts each candidate by the first ledger slot that matches
its endpoints, then by the two cell indices. These rules can select a different
cell pair or collapse order than traversing the ledger's face slots.

Each pass rebuilds the owner table from the current rings. Contiguous chunks
enumerate directed ring edges and test the same strict ratio against the same
`f32` distances while the stage is read-only. The owner table and candidate
lists are assembled in chunk order, which restores cell and ring traversal order.
The stable sort uses the serial slot and cell keys, including the HEC-order
and cell-only fallbacks. Equal keys therefore retain their original traversal
order. The caller selects the same nonconflicting batch and replays it serially.
The next pass starts from those updated rings and coordinates. The regression
tests compare the review's endpoint collision, randomized near-threshold faces,
and a multi-chunk input against the serial selection from #106.

### Measured results & identity (`legacy-w2-rank2-parallel-mesher`)

The timings below were collected before the per-pass ownership rebuild was restored.

Measured via the corpus harness (n = 3 interleaved repeats against `legacy-w2-rank4-layout-validate-text` @ `0ec52aa`, Rust 1.100.0 `--release --features hdf5`, `FAST_MESH_NETPOW32`) on the shared workstation (i7-11700K, 8 cores; **host CPU was 54–100%, mostly 89–100% busy** from concurrent agent builds and HEC-RAS runs, making wall times on short runs noisy and inflating wall times under oversubscription; quiet-host single-run probes are also reported below; full tables in [benchmarks.md](benchmarks.md#parallel-mesher-stages-legacy-w2-rank2-parallel-mesher-2026-11-23)):

- **Cummins2D 1 m (`H:` share, 1,511,766 cells, 89–100% busy):**
  - Stored seeds: wall **`39.0 s → 31.9 s` (1.22×, 3/3 faster)**, CPU **`33.5 s → 29.5 s`**, peak RAM `2.33 → 2.31 GB`; `mesh_geometry` `19,874 → 12,703 ms` (**1.56×**).
  - Generated + `--repair`: wall **`100.4 s → 56.8 s` (1.77×, 3/3 faster)**, CPU **`87.3 s → 65.4 s`**, peak RAM `2.38 → 2.33 GB`; `repair (total)` `74,603 → 33,201 ms` (**2.25×**), `mesh_geometry` `80,905 → 39,310 ms` (**2.06×**).
- **Cummins2D 1 m (local `D:`, 1,511,766 cells):**
  - Interleaved n = 3 (96–100% busy): stored wall **`40.2 s → 34.9 s` (1.15×)** (`19.12 s` on the least-contended rep 2 vs `30.55 s` = 1.60×), CPU `34.4 → 29.9 s`, `mesh_geometry` `21,604 → 15,522 ms` (**1.39×**); `--repair` wall **`95.6 s → 66.1 s` (1.45×, 3/3 faster; `36.26 s` on rep 2 vs `70.28 s` = 1.94×)**, CPU `85.3 → 66.1 s`, `repair (total)` `72,929 → 42,281 ms` (**1.72×**).
  - Quiet-host local single-run probes (2–7% busy, measured): stored with 2.43 GB `--source-hdf` **`19.43 s` cold / `17.04 s` warm** (`legacy mesh 4.50 s`, `validate 1.45 s`, `mesh_geometry 6.00 s`, `write_hdf 5.30 s`; inner stages: `triangulate 1,386 ms`, `circumcenters 115 ms`, `voronoi edges 69 ms`, `clip 65 ms`, `interior faces 129 ms`, `rings 126 ms`, `hec order 987 ms`, `place facepoints 161 ms`, `lines 520 ms`, `collapse passes 155 ms`, `topology 390 ms`); standalone text-only stored (without hashing the 2.43 GB source HDF) **`12.96 s`**; `--repair` with 2.43 GB `--source-hdf` **`28.63 s`** (`seed generation 1.55 s`, `repair (total) 16.84 s` across 3 repair rounds + final host rebuild, `validate 1.31 s`, `write_hdf 5.63 s`).
- **San Gabriel LBSG_504 (403,801 cells, 71–100% busy):** stored wall **`11.2 s → 7.70 s` (1.45×, 3/3 faster)**, CPU `10.9 → 9.27 s`, `mesh_geometry` `7,815 → 4,573 ms` (**1.71×**); `--repair` wall **`20.4 s → 15.2 s` (1.35×, 3/3 faster)**, CPU `22.5 → 18.5 s`, `repair (total)` `15,036 → 9,424 ms` (**1.60×**).
- **BaldEagle g01 (87,039 cells, 54–100% busy, noisy):** stored wall `1.24 → 1.25 s` (0.99×, `mesh_geometry` `567 → 543 ms`); `--repair` wall **`2.48 → 2.08 s` (1.19×)**, CPU `2.83 → 2.58 s`, `repair (total)` `1,691 → 1,266 ms` (**1.34×**).
- **Weise g08 (2,702 cells, SI, 57–100% busy, noisy):** stored wall `0.62 → 0.39 s` (1.57×, `mesh_geometry` `230 → 176 ms`); `--repair` wall `0.25 → 0.25 s` (1.01×, `repair (total)` `123 → 94 ms`).
- **Projected remaining headroom after Rank 2 (for stacked W2 Rank 6):** parallel HDF5 chunk precompression (reusing PR #102's `pzip`) plus parallel pure-Rust chunk decompression (`Hdf::open_parallel`) and zero-copy write/verify is projected to cut `write_hdf` on Cummins 1.5M from ~`5.3–6.1 s` to ~`1.5–2.2 s`, bringing quiet local Cummins stored standalone text-only into the **~8–9 s** target range (and ~`11–13 s` stored / ~`23–25 s` `--repair` when also double-hashing the 2.43 GB `--source-hdf`).

| Comparison | Mesh runs | Stored and generated fixture runs | Files compared | HDF outputs | Differences |
|---|---:|---:|---:|---:|---:|
| `legacy-w2-rank4-layout-validate-text` (`0ec52aa`) vs `legacy-w2-rank2-parallel-mesher` (strict) | 69 | 172 | 1,660 | 232 | 0 |
| `legacy-repair-tin-reuse` (`0c9fe0d`) vs `legacy-w2-rank2-parallel-mesher` (strict) | 69 | 172 | 1,660 | 232 | 0 |
| `legacy-w2-rank2-parallel-mesher` threaded vs `FAST_MESH_THREADS=1` (strict) | 69 | 172 | 1,660 | 232 | 0 |

## Parallel HDF chunk compression and read-back (`legacy-w2-rank6-parallel-hdf-deflate`, 2026-11-23)

Stacked on `legacy-w2-rank2-parallel-mesher` (`c459365`), this pass implements Workstream W2 Rank 6 by **reusing PR #102's** (`face-centric-perf`, `81eeadb`) parallel chunk precompression and byte-identity guard (`src/export/pzip.rs`, `src/export/h5.rs`, `libz-sys = "1.1.33"` in `Cargo.toml`) and enabling `ras-commander-fast-hdf`'s built-in parallel uncached chunk decompression (`ReadOnlyHdfSession::with_cache_options(path, nt, nt > 1, 0, 1)`) in `reader::read_area`, `verify_area_against`, and `read_area_for_check`. **Every output is byte-identical** to `legacy-w2-rank2-parallel-mesher` and `legacy-repair-tin-reuse` (`0c9fe0d`) across all 241 corpus and reference cases (1,660 files, 232 HDFs, 0 differences in strict mode, both threaded and `FAST_MESH_THREADS=1`).

### Changes and exactness reasoning

| Change | Where | Why the output is byte-identical |
|---|---|---|
| **Parallel HDF5 chunk deflate precompression (reused verbatim from PR #102, `81eeadb`)** (`pzip::precompress`, replacement filter id 1 via `H5Z_register`) | `src/export/pzip.rs`, `src/export/h5.rs`, `src/export/mod.rs`, `Cargo.toml`, `Cargo.lock` | Before `H5Dwrite` takes the HDF5 lock, `precompress_rows` splits every row-chunked dataset of at least 256 KiB with >= 2 chunks into the exact zero-padded chunk buffers HDF5 passes to its deflate filter and compresses them in parallel (`par::map`) with `libz_sys::compress2` (the same statically linked zlib unified with bundled `hdf5-metno-sys`) at level 1 into `compressBound` buffers. The replacement filter (registered via library-internal `H5Z_register` only on verified bundled HDF5 `2.2.0`; otherwise disabled) checks exact `(level, nbytes, hash)` and full byte equality (`inp.as_slice() == input`) before returning a stored compressed chunk, falling back to inline `compress2` on any miss. HDF5 still controls chunking, chunk cache, flush order, file space allocation, and metadata, and `pzip::clear()` drops any unused entries on `File::drop`. With `FAST_MESH_THREADS=1`, precompression is skipped and every chunk compresses inline. |
| **Parallel pure-Rust HDF chunk decompression & zero-copy write/read-back (`Hdf::open_parallel`, `verify_area_against`, `read_area_for_check`, zero-copy `write_area_group` & `write_standalone_with_tables`)** | `src/export/reader.rs`, `src/export/writer.rs`, `src/pipeline/write.rs` | `ReadOnlyHdfSession::with_cache_options(path, nt, nt > 1, 0, 1)` (`nt = crate::par::threads().clamp(1, 1024)`, already compiled in `ras-commander-fast-hdf = "=0.5.0"` via `hdf5-reader/rayon`) bypasses the chunk cache (`chunk_cache_bytes = 0`) so full dataset reads take `read_array_uncached_parallel::<T>()` inside a cached rayon pool (honoring `FAST_MESH_THREADS=1` with `(1, false)`, keeping metadata-only `Hdf::open` single-threaded). `write_standalone_with_tables` accepts `&[&AreaExport]` directly so `pipeline::write` no longer clones `MeshTopology`; `write_shared_tables` pre-sizes `cell_points`/`poly_points` via `as_flattened()`; and `write_area_group` writes 15 of the 16 area datasets directly from contiguous `&[[T; N]]::as_flattened()` slices (padding `Cells FacePoint Indexes` in parallel into a temporary buffer dropped right after writing), avoiding ~600 MB of upfront clones/copies while writing identical bytes. `verify_area_against` and `read_area_for_check` read the exact same datasets and attributes in the exact same order via `Hdf::open_parallel` and validate them directly against flat slices (checking `Cells FacePoint Indexes` rows in parallel without allocating `2N` per-cell `Vec<i32>`s or copying `points`/`pairs` vectors), preserving exact verification coverage and error precedence. In `pipeline::write::run`, the overlapped `text` vs `write_hdf` join biases threads toward `write_hdf` (`text_threads = (nt / 4).max(1)` with a source HDF or `1` without one, `hdf_threads = (nt - text_threads).max(1)`) so `pzip::precompress` and `verify_area_against` use 6–7 threads on an 8-core host while geometry-text edits and `source_hdf_checks` remain hidden behind `write_hdf`. |

### Measured results & identity (`legacy-w2-rank6-parallel-hdf-deflate`)

Measured via 3-way interleaved A/B runs (`n = 3` repeats comparing `base` `0c9fe0d` vs `rank2` `c459365` vs `rank6`, Rust 1.100.0 `--release --features hdf5`, `FAST_MESH_NETPOW32`) on the shared workstation (i7-11700K, 8 cores; host CPU busy was 44–100% during early `perf_ab` repeats and 7–41% during most local-disk repeats; full tables in [benchmarks.md](benchmarks.md#parallel-hdf-chunk-compression-and-read-back-legacy-w2-rank6-parallel-hdf-deflate-2026-11-23)):

- **Cummins2D 1 m (local `D:`, standalone text-only, 1,511,766 cells):**
  - Stored seeds: wall **`26.2 s → 12.3 s → 9.11 s`** (**2.87× vs base**, **1.35× vs rank2**; **`8.66 s`** at 16% busy — inside the 6–9 s W2 stored target), `write_hdf` **`7,567 → 5,128 → 2,029 ms`** (**3.73× vs base, 2.53× vs rank2**), peak RAM **`2.07 → 2.02 → 1.38 GB`** (-640 MB vs rank2).
  - Generated + `--repair`: wall **`56.6 s → 26.3 s → 24.3 s`** (**2.33× vs base**, **1.08× vs rank2**; **`23.50 s`** on rep 2), `write_hdf` **`7,050 → 5,060 → 2,070 ms`** (**3.41× vs base, 2.44× vs rank2**), peak RAM **`2.25 → 2.03 → 1.56 GB`** (-470 MB vs rank2). The remaining gap to the 10–13 s stretch target for `--repair` is dominated by the 4 exact sequential-order repair/host-rebuild mesh passes (`repair (total) = 16.9–18.4 s`, including ~5.5 s of `spade` Delaunay triangulation across 4 rounds plus sequential `hec order`, `magnetize`, and final text-rounded host rebuild).
- **Cummins2D 1 m (local `D:`, with 2.43 GB `--source-hdf`, 1,511,766 cells):**
  - Stored seeds: wall **`28.4 s → 13.8 s → 11.4 s`** (**2.50× vs base, 1.21× vs rank2**; **`10.90 s`** at 7% busy, including ~2.3–3.5 s for double-hashing the 2.43 GB source HDF), `write_hdf` **`7,025 → 5,012 → 1,831 ms`** (**3.84× vs base, 2.74× vs rank2**), peak RAM **`2.07 → 2.31 → 1.37 GB`** (-940 MB vs rank2).
  - Generated + `--repair`: wall **`57.9 s → 28.0 s → 25.3 s`** (**2.29× vs base, 1.10× vs rank2**; **`24.90 s`** on rep 1), `write_hdf` **`6,951 → 4,904 → 2,025 ms`** (**3.43× vs base, 2.42× vs rank2**), peak RAM **`2.25 → 2.31 → 1.56 GB`** (-750 MB vs rank2).
- **Cummins2D 1 m (`H:` share, with 2.43 GB `--source-hdf`, 1,511,766 cells):**
  - Stored seeds: wall **`36.5 s → 15.2 s → 14.5 s`** (**2.51× vs base, 1.04× vs rank2**; **`11.79 s`** on rep 2), `write_hdf` **`7,393 → 5,165 → 2,327 ms`** (**3.18× vs base, 2.22× vs rank2**), peak RAM **`2.07 → 2.31 → 1.38 GB`**.
  - Generated + `--repair`: wall **`70.2 s → 35.8 s → 35.5 s`** (**1.98× vs base, 1.01× vs rank2**; **`31.32 s`** on rep 2), `write_hdf` **`7,719 → 5,663 → 3,441 ms`** (**2.24× vs base, 1.65× vs rank2**), peak RAM **`2.25 → 2.29 → 1.56 GB`**.
- **San Gabriel LBSG_504 (403,801 cells):** stored **`10.7 s → 5.06 s → 4.15 s`** (**2.59× vs base, 1.22× vs rank2**; `3.97 s` rep 2; `write_hdf` **`2,822 → 2,073 → 1,077 ms`**, peak RAM **`770 → 846 → 526 MB`**); `--repair` **`18.8 s → 9.51 s → 8.99 s`** (**2.09× vs base, 1.06× vs rank2**; `8.28 s` rep 2; `write_hdf` **`2,396 → 1,794 → 846 ms`**, peak RAM **`691 → 794 → 469 MB`**).
- **BaldEagle g01 (87,039 cells):** stored **`1.32 s → 0.74 s → 0.71 s`** (**1.86× vs base, 1.04× vs rank2**; `0.52 s` rep 2; `write_hdf` **`421 → 332 → 299 ms`**, peak RAM **`171 → 188 → 95 MB`**); `--repair` **`2.65 s → 1.43 s → 1.15 s`** (**2.31× vs base, 1.24× vs rank2**; `1.10 s` rep 1; `write_hdf` **`495 → 392 → 211 ms`**, peak RAM **`174 → 189 → 104 MB`**).
- **Weise g08 (2,702 cells, SI):** short-run medians (`0.19 → 0.20 → 0.47 s` stored, `0.20 → 0.32 → 0.29 s` `--repair`) reflect 100%-busy rep 0/1 spikes on a ~0.15 s run (on quieter rep 2 at 42–54% busy: stored `0.15 → 0.13 → 0.13 s`, `--repair` `0.20 → 0.18 → 0.15 s`; peak RAM `24 → 24 → 22 MB`).

| Comparison | Mesh runs | Stored and generated fixture runs | Files compared | HDF outputs | Differences |
|---|---:|---:|---:|---:|---:|
| `legacy-w2-rank2-parallel-mesher` (`b4be600`) vs `legacy-w2-rank6-parallel-hdf-deflate` (strict) | 69 | 172 | 1,660 | 232 | 0 |
| `legacy-repair-tin-reuse` (`0c9fe0d`) vs `legacy-w2-rank6-parallel-hdf-deflate` (strict) | 69 | 172 | 1,660 | 232 | 0 |
| `legacy-w2-rank6-parallel-hdf-deflate` threaded vs `FAST_MESH_THREADS=1` (strict) | 69 | 172 | 1,660 | 232 | 0 |
| Rebased `legacy-w2-rank6-parallel-hdf-deflate` (on `c459365`) vs `0c9fe0d` (strict subset: Weise, BaldEagle g01, LBSG_504, Cummins stored & `--repair`) | 11 | 0 | 71 | 9 | 0 |
