# Benchmarks: fast-mesh and HEC-RAS 7.0.1 meshing time

> **eBFE thread-scaling & peak-memory benchmark (2026-12-03):**
> [benchmarks/2026-12-03-ebfe-thread-scaling.md](benchmarks/2026-12-03-ebfe-thread-scaling.md)
> measures published `ras-commander-fast-mesh 0.1.0` (`a46d6774`) across `1, 2, 4, 6, 8` threads
> against HEC-RAS 7.0.1 terrain-less preprocessing on all five qualifying public Texas eBFE areas
> (`291k–1.51M` cells) plus `BaldEagle g01` (`87k` cells) in a single quiet-host session (`n = 5`
> interleaved medians, 15/15 byte-identical and cross-thread deterministic on all 30 pairs).
> `fast-mesh 0.1.0` reaches **11.1×–21.9×** (1T), **19.3×–33.0×** (4T), and **22.5×–36.1×** (8T)
> with lower peak working set than HEC-RAS 7.0.1 on 5 of 6 areas (`1.37` vs `1.98 GiB` at `1.51M` cells).
> **4 threads is typically the best balance of performance and efficiency**
> (typical, not universal; measured on an 8-core Windows host): 4 threads deliver **84%–98%** of
> 8-thread speed at **36%–44%** parallel efficiency (vs **19%–26%** at 8 threads), because
> triangulation and HDF5 writes are serialized (HDF5 chunk precompression runs in parallel, while
> HDF5 library writes run on one thread) and limit further gains. From `0.1.1`, `fast-mesh`
> defaults to `min(4, logical CPUs)` when `FAST_MESH_THREADS` is unset (an explicit
> `FAST_MESH_THREADS` overrides the default). The 15 geometry HDF mesh tables
> are deterministic across thread counts (verified byte-identical across `1, 2, 4, 6, 8` threads
> on all six benchmarked areas; HDF5 timestamps such as `Data Date` still vary per run).
>
> **Controlled comparison (2026-11-25):** [benchmarks/2026-11-25-trusted.md](benchmarks/2026-11-25-trusted.md)
> times rc1, the pre-#103 baseline and HEC-RAS 7.0.1 in one session, interleaved and load-gated,
> with an output identity check. It supersedes the cross-day ratios derived from the sections below.
> fast-mesh rc1 is 22x to 25x faster than HEC-RAS 7.0.1's terrain-less compile with 8 threads
> (11x to 14x on one thread) from 87k to 1.5M cells, and 1.6x to 2.8x faster than the pre-#103
> baseline. The sections below are loaded-host measurements.

## Parallel HDF chunk compression and read-back (`legacy-w2-rank6-parallel-hdf-deflate`), 2026-11-23

Stacked on `legacy-w2-rank2-parallel-mesher` (`c459365`), this pass implements Workstream W2 Rank 6 (details and exactness arguments in [performance-legacy-701.md](performance-legacy-701.md#parallel-hdf-chunk-compression-and-read-back-legacy-w2-rank6-parallel-hdf-deflate-2026-11-23)):

- **Parallel HDF5 chunk deflate precompression (reused verbatim from PR #102, `81eeadb`):** `src/export/pzip.rs`, `src/export/h5.rs`, `mod pzip;` in `src/export/mod.rs`, and `libz-sys = "1.1.33"` in `Cargo.toml`/`Cargo.lock`. Compresses every row-chunked dataset `>= 256 KiB` with `>= 2` chunks across worker threads before `H5Dwrite` takes the HDF5 lock, using the same `compress2` into a `compressBound` buffer and checking full byte equality in the replacement deflate filter (registered only on verified bundled HDF5 `2.2.0`).
- **Parallel pure-Rust HDF chunk decompression & zero-copy write/read-back:** `Hdf::open_parallel` (`ReadOnlyHdfSession::with_cache_options(path, nt, nt > 1, 0, 1)`) bypasses the chunk cache for full dataset reads in `read_area`, `verify_area_against`, and `read_area_for_check`; `write_standalone_with_tables` takes `&[&AreaExport]` (removing a full `MeshTopology` clone), `write_area_group` writes 15 of 16 datasets directly via `as_flattened()` (padding `Cells FacePoint Indexes` in parallel right before writing), `verify_area_against` and `read_area_for_check` validate flat slices without `3M` per-cell `Vec<i32>` heap allocations, and `pipeline::write::run` biases the overlapped `text` vs `write_hdf` thread budget toward `write_hdf`.

All timings below are **measured** on the shared workstation (i7-11700K, 8 cores, 47.9 GB RAM, Windows 11, Rust 1.100.0 `--release --features hdf5`, `FAST_MESH_NETPOW32`).

### End-to-end 3-way A/B timing table (measured, 2026-11-23, base = `0c9fe0d` / #103, rank2 = `legacy-w2-rank2-parallel-mesher` @ `c459365`, rank6 = `legacy-w2-rank6-parallel-hdf-deflate`)

- **Builds:** `base` (`0c9fe0d`, SHA-256 `056094b4…1768`) vs `rank2` (`c459365`, SHA-256 `7b1cf68c…b186`) vs `rank6` (SHA-256 `153798d3…8210`).
- **Driver:** interleaved 3-way A/B (`n = 3` repeats per binary) on `perf_ab` (corpus on `I:`, Cummins2D 1 m on `H:` network share), local-disk Cummins2D 1 m (`D:`, with 2.43 GB `--source-hdf`), and local-disk Cummins2D 1 m standalone text-only (`D:`, without the 2.43 GB source HDF's 2× SHA-256). Times in seconds.

| Area | Cells | Seeds | n | Wall base | Wall rank2 | Wall rank6 | Speed-up (base→rank6) | Speed-up (rank2→rank6) | CPU base | CPU rank2 | CPU rank6 | Peak RAM base | Peak RAM rank2 | Peak RAM rank6 | CPU busy before |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Weise g08 (SI) | 2,702 | stored | 3 | 0.19 | 0.20 | 0.47 | 0.41x | 0.43x | 0.08 | 0.12 | 0.08 | 24 MB | 24 MB | 22 MB | 44–100% (noisy) |
| Weise g08 (SI) | 2,702 | generated + `--repair` | 3 | 0.20 | 0.32 | 0.29 | 0.68x | 1.13x | 0.11 | 0.11 | 0.12 | 24 MB | 25 MB | 23 MB | 42–100% (noisy) |
| BaldEagle g01 | 87,039 | stored | 3 | 1.32 | 0.74 | 0.71 | **1.86x** | **1.04x** | 1.42 | 1.23 | 1.11 | 171 MB | 188 MB | 95 MB | 36–100% (noisy) |
| BaldEagle g01 | 87,039 | generated + `--repair` | 3 | 2.65 | 1.43 | 1.15 | **2.31x** | **1.24x** | 2.92 | 2.19 | 2.42 | 174 MB | 189 MB | 104 MB | 36–100% (noisy) |
| San Gabriel LBSG_504 | 403,801 | stored | 3 | 10.7 | 5.06 | 4.15 | **2.59x** | **1.22x** | 11.4 | 8.34 | 8.48 | 770 MB | 846 MB | 526 MB | 36–100% |
| San Gabriel LBSG_504 | 403,801 | generated + `--repair` | 3 | 18.8 | 9.51 | 8.99 | **2.09x** | **1.06x** | 21.0 | 16.9 | 17.5 | 691 MB | 794 MB | 469 MB | 34–100% |
| Cummins2D 1 m (`H:` share) | 1,511,766 | stored | 3 | 36.5 | 15.2 | 14.5 | **2.51x** | **1.04x** | 33.5 | 25.8 | 25.7 | 2.07 GB | 2.31 GB | 1.38 GB | 36–100% |
| Cummins2D 1 m (`H:` share) | 1,511,766 | generated + `--repair` | 3 | 70.2 | 35.8 | 35.5 | **1.98x** | **1.01x** | 78.5 | 58.6 | 57.3 | 2.25 GB | 2.29 GB | 1.56 GB | 29–92% |
| Cummins2D 1 m (local `D:`, with 2.43 GB source HDF) | 1,511,766 | stored | 3 | 28.4 | 13.8 | 11.4 | **2.50x** | **1.21x** | 31.5 | 23.8 | 23.9 | 2.07 GB | 2.31 GB | 1.37 GB | 7–95% |
| Cummins2D 1 m (local `D:`, with 2.43 GB source HDF) | 1,511,766 | generated + `--repair` | 3 | 57.9 | 28.0 | 25.3 | **2.29x** | **1.10x** | 68.2 | 53.7 | 54.3 | 2.25 GB | 2.31 GB | 1.56 GB | 13–100% |
| Cummins2D 1 m (local `D:`, standalone text-only) | 1,511,766 | stored | 3 | 26.2 | 12.3 | 9.11 | **2.87x** | **1.35x** | 27.6 | 19.6 | 19.1 | 2.07 GB | 2.02 GB | 1.38 GB | 16–85% |
| Cummins2D 1 m (local `D:`, standalone text-only) | 1,511,766 | generated + `--repair` | 3 | 56.6 | 26.3 | 24.3 | **2.33x** | **1.08x** | 65.3 | 49.9 | 51.8 | 2.25 GB | 2.03 GB | 1.56 GB | 14–59% |

Measured per-stage `[prof]` medians (`base → rank2 → rank6`, n = 3 interleaved):

- **Cummins2D 1 m (local `D:`, standalone text-only):** stored **`8.66 s`** on least-busy rep 2 (16% busy; `9.11 s` median — hitting the 6–9 s W2 stored target), `mesh_geometry 14,222 → 6,383 → 6,526 ms`, `validate 3,029 → 1,530 → 1,593 ms`, `text apply+verify 2,522 → 266 → 625 ms` (overlapped behind `write_hdf`), `write_hdf (incl. read-back)` **`7,567 → 5,128 → 2,029 ms`** (**3.73× vs base, 2.53× vs rank2**), peak RAM **`2.07 → 2.02 → 1.38 GB`** (-640 MB); `--repair` **`23.50 s`** on rep 2 (`24.3 s` median; bounded by `repair (total) = 18,409 ms` across 4 exact sequential-order repair/host-rebuild passes), `seed generation 3,368 → 1,726 → 1,521 ms`, `write_hdf` **`7,050 → 5,060 → 2,070 ms`** (**3.41× vs base, 2.44× vs rank2**), peak RAM **`2.25 → 2.03 → 1.56 GB`** (-470 MB).
- **Cummins2D 1 m (local `D:`, with 2.43 GB `--source-hdf`):** stored **`10.90 s`** on 7%-busy rep 2 (`11.4 s` median; includes ~2.3–3.5 s for double-hashing the 2.43 GB source HDF), `write_hdf` **`7,025 → 5,012 → 1,831 ms`** (**3.84× vs base, 2.74× vs rank2**), peak RAM **`2.07 → 2.31 → 1.37 GB`** (-940 MB vs rank2); `--repair` **`24.90 s`** on rep 1 (`25.3 s` median), `repair (total) 36,882 → 16,878 → 16,933 ms`, `write_hdf` **`6,951 → 4,904 → 2,025 ms`** (**3.43× vs base, 2.42× vs rank2**), peak RAM **`2.25 → 2.31 → 1.56 GB`** (-750 MB vs rank2).
- **Cummins2D 1 m (`H:` share, with 2.43 GB `--source-hdf`):** stored `11.79 s` on rep 2 (`14.5 s` median), `write_hdf` **`7,393 → 5,165 → 2,327 ms`** (**3.18× vs base, 2.22× vs rank2**), peak RAM **`2.07 → 2.31 → 1.38 GB`**; `--repair` `31.32 s` on rep 2 (`35.5 s` median), `write_hdf` **`7,719 → 5,663 → 3,441 ms`** (**2.24× vs base, 1.65× vs rank2**), peak RAM **`2.25 → 2.29 → 1.56 GB`**.
- **San Gabriel LBSG_504:** stored `write_hdf` **`2,822 → 2,073 → 1,077 ms`** (**2.62× vs base, 1.93× vs rank2**, `3.97 s` rep 2), peak RAM **`770 → 846 → 526 MB`**; `--repair` `write_hdf` **`2,396 → 1,794 → 846 ms`** (**2.83× vs base, 2.12× vs rank2**, `8.28 s` rep 2), peak RAM **`691 → 794 → 469 MB`**.
- **BaldEagle g01 & Weise g08:** `be_g01` stored `write_hdf` **`421 → 332 → 299 ms`** (`0.52 s` rep 2, peak RAM **`171 → 188 → 95 MB`**) and `--repair` `write_hdf` **`495 → 392 → 211 ms`** (`1.10 s` rep 1, peak RAM **`174 → 189 → 104 MB`**); `weise_g08` short-run medians (`0.47 s` / `0.29 s`) reflect 100%-busy rep 0/1 spikes (`0.13 s` stored and `0.15 s` `--repair` on quieter rep 2).
- **Identity (the corpus harness, 241 cases, 1,660 files, 232 HDFs):**
  - `legacy-w2-rank2-parallel-mesher` (`b4be600`) vs `legacy-w2-rank6-parallel-hdf-deflate` (strict): **0 differences** (1,127 text files, 232 JSON reports, 232 HDFs: 172 match except mtime, 60 match except mtime and `Data Date`).
  - `legacy-repair-tin-reuse` (`0c9fe0d`) vs `legacy-w2-rank6-parallel-hdf-deflate` (strict): **0 differences** (1,660 files, 232 HDFs).
  - `legacy-w2-rank6-parallel-hdf-deflate` threaded vs `FAST_MESH_THREADS=1` (strict): **0 differences** (1,660 files, 232 HDFs).
  - Rebased `legacy-w2-rank6-parallel-hdf-deflate` (on `c459365`) vs `0c9fe0d` (strict subset: Weise, BaldEagle g01, LBSG_504, Cummins stored & `--repair`, 11 mesh runs, 71 files, 9 HDFs): **0 differences**.

## Parallel mesher stages (`legacy-w2-rank2-parallel-mesher`), 2026-11-23

Stacked on `legacy-w2-rank4-layout-validate-text` (`0ec52aa`), this pass implements Workstream W2 Rank 2 (details and exactness arguments in [performance-legacy-701.md](performance-legacy-701.md#parallel-mesher-stages-legacy-w2-rank2-parallel-mesher-2026-11-23)):

- **Parallel mesher stages with exact bit-identical fixed-order merges:** `place_facepoints_with_owner`, `Ledger::new_with_owner` (atomic `fetch_min` + chunk prefix sums + parallel fan walks with `new_sequential` fallback) and `Ledger::finish`, direct-ledger `collapse_passes` (`short_collapsible_faces` scanning `lg.faces` directly without rebuilding `edge_owner()`), shared parallel CSR `EdgeOwner` across `apply_order`/`Ledger::new`/`place_facepoints`, `magnetize` pre-filter with flat CSR `NodeCells`, Voronoi circumcenters/edges/clipping/rings (flat CSR `outgoing` with exact `DuplicateA` `PinchedCell` replay), flat CSR `RingIndex` (`segments_in_into`, `any_segment_in`), parallel `MeshTopology::from_faces` (with `from_faces_seq_check` fallback), and parallel `pipeline::{lines,repair}` helpers.
- **Overlapped `pending_tin` before `spade` & zero-alloc `cell_faces::replay`:** spawns `mesh_tin` + `cell_faces::replay` before `spade` (1 helper thread while main-thread pre-join phases use `nt - 1`), and replaces ~`2N` per-cell/per-facepoint heap allocations in `cell_faces::replay` with compact 16-byte `Face`, inline `CellFaces` (`<= 8` faces), and a single hoisted `list3` buffer so the helper completes cleanly behind `spade`..`rings` without Windows heap-lock contention.

All timings below are **measured** on the shared workstation (i7-11700K, 8 cores, 47.9 GB RAM, Windows 11, Rust 1.100.0 `--release --features hdf5`, `FAST_MESH_NETPOW32`). Host CPU during the interleaved A/B runs was **54–100% (mostly 89–100%) busy** from concurrent agent builds and HEC-RAS runs on the shared machine, so short runs (Weise g08, BaldEagle g01) are noisy and heavily-loaded wall medians understate true quiet-host scaling; quiet-host single-run local Cummins probes (2–7% busy) are also reported alongside the interleaved medians.

### End-to-end A/B timing table (measured, 2026-11-23, rank4 = `legacy-w2-rank4-layout-validate-text`, rank2 = `legacy-w2-rank2-parallel-mesher`)

- **Builds:** `rank4` (`0ec52aa`, `ras-commander-fast-mesh.exe` SHA-256 `998945f4…3f18`) vs `rank2` (SHA-256 `a7eec09a…5cd1`).
- **Driver:** the corpus harness (corpus on `I:`, Cummins2D 1 m on `H:` network share) and local-disk Cummins2D 1 m (`D:`), n = 3 interleaved repeats per binary. Times in seconds.

| Area | Cells | Seeds | n | Wall rank4 | Wall rank2 | Speed-up | CPU rank4 | CPU rank2 | Peak RAM rank4 | Peak RAM rank2 | Seed generation rank4 / rank2 | CPU busy before runs |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Weise g08 (SI) | 2,702 | stored | 3 | 0.62 | 0.39 | 1.57x | 0.08 | 0.09 | 24 MB | 24 MB | – | 61–100% (noisy) |
| Weise g08 (SI) | 2,702 | generated + `--repair` | 3 | 0.25 | 0.25 | 1.01x | 0.08 | 0.09 | 25 MB | 25 MB | 0.00 / 0.00 | 57–100% (noisy) |
| BaldEagle g01 | 87,039 | stored | 3 | 1.24 | 1.25 | 0.99x | 1.25 | 1.36 | 186 MB | 189 MB | – | 54–100% (noisy) |
| BaldEagle g01 | 87,039 | generated + `--repair` | 3 | 2.48 | 2.08 | **1.19x** | 2.83 | 2.58 | 189 MB | 190 MB | 0.10 / 0.08 | 76–100% (noisy) |
| San Gabriel LBSG_504 | 403,801 | stored | 3 | 11.2 | 7.70 | **1.45x** | 10.9 | 9.27 | 843 MB | 837 MB | – | 89–99% |
| San Gabriel LBSG_504 | 403,801 | generated + `--repair` | 3 | 20.4 | 15.2 | **1.35x** | 22.5 | 18.5 | 788 MB | 793 MB | 1.22 / 1.16 | 71–100% |
| Cummins2D 1 m (`H:` share) | 1,511,766 | stored | 3 | 39.0 | 31.9 | **1.22x** | 33.5 | 29.5 | 2.33 GB | 2.31 GB | – | 89–100% |
| Cummins2D 1 m (`H:` share) | 1,511,766 | generated + `--repair` | 3 | 100 | 56.8 | **1.77x** | 87.3 | 65.4 | 2.38 GB | 2.33 GB | 2.89 / 3.11 | 96–100% |
| Cummins2D 1 m (local `D:`) | 1,511,766 | stored | 3 | 40.2 | 34.9 | **1.15x** | 34.4 | 29.9 | 2.31 GB | 2.29 GB | – | 96–100% (noisy) |
| Cummins2D 1 m (local `D:`) | 1,511,766 | generated + `--repair` | 3 | 95.6 | 66.1 | **1.45x** | 85.3 | 66.1 | 2.31 GB | 2.31 GB | 3.65 / 3.26 | 96–100% |

Measured per-stage `[prof]` medians (`rank4 → rank2`, n = 3 interleaved on shared 89–100%-busy host) and quiet-host local probes:

- **Cummins2D 1 m (`H:` share):** stored `mesh_geometry` `19,874 → 12,703 ms` (**1.56×**, 3/3 wall repeats faster: `39.94/35.50/39.02 → 31.94/31.95/26.19 s`), `--repair` `repair (total)` `74,603 → 33,201 ms` (**2.25×**), `mesh_geometry` `80,905 → 39,310 ms` (**2.06×**, 3/3 wall repeats faster: `100.39/116.62/89.29 → 56.79/50.66/68.12 s`), peak RAM down 50 MB (`2.38 → 2.33 GB`).
- **Cummins2D 1 m (local `D:`, interleaved n = 3 under 96–100% load):** stored `mesh_geometry` `21,604 → 15,522 ms` (**1.39×**, rep 2 `30.55 → 19.12 s` = 1.60×); `--repair` `repair (total)` `72,929 → 42,281 ms` (**1.72×**, 3/3 wall repeats faster: `95.64/100.54/70.28 → 70.55/66.06/36.26 s`), inner mesher stages summed across rounds 2–3: `place facepoints` `4,241 → 742 ms` (**5.71×**), `interior faces` `2,648 → 646 ms` (**4.10×**), `collapse passes` `2,753 → 806 ms` (**3.41×**), `rings` `2,105 → 642 ms` (**3.28×**), `voronoi edges` `1,466 → 513 ms` (**2.86×**), `lines` `4,691 → 2,273 ms` (**2.06×**), `circumcenters` `1,590 → 791 ms` (**2.01×**), `clip` `573 → 406 ms` (**1.41×**), `hec order` `8,442 → 6,226 ms` (**1.36×**).
- **Cummins2D 1 m quiet-host local `D:` probes (2–7% busy, single runs, measured):** stored with 2.43 GB `--source-hdf` **`19.43 s` cold / `17.04 s` warm** (`legacy mesh 4,502 ms`, `validate 1,451 ms`, `mesh_geometry 5,998 ms`, `write_hdf 5,298 ms`; inner stages: `triangulate 1,386 ms`, `circumcenters 115 ms`, `voronoi edges 69 ms`, `clip 65 ms`, `interior faces 129 ms`, `rings 126 ms`, `hec order 987 ms`, `place facepoints 161 ms`, `lines 520 ms`, `collapse passes 155 ms`, `topology 390 ms`); standalone text-only stored (no 2.43 GB source HDF) **`12.96 s`**; `--repair` with 2.43 GB `--source-hdf` **`28.63 s`** (`seed generation 1,550 ms`, `repair (total) 16,845 ms`, `validate 1,311 ms`, `mesh_geometry 19,751 ms`, `write_hdf 5,628 ms`).
- **San Gabriel LBSG_504:** stored `mesh_geometry` `7,815 → 4,573 ms` (**1.71×**, 3/3 repeats faster: `11.71/11.20/9.71 → 9.46/7.70/6.43 s`); `--repair` `repair (total)` `15,036 → 9,424 ms` (**1.60×**, 3/3 repeats faster: `19.18/21.89/20.44 → 13.62/15.19/15.96 s`).
- **BaldEagle g01 & Weise g08:** short-run wall medians reflect 54–100% shared-host noise (`be_g01` `--repair` `repair (total)` `1,691 → 1,266 ms` = 1.34×; `weise_g08` stored `mesh_geometry` `230 → 176 ms`, `--repair` `repair (total)` `123 → 94 ms`).
- **Identity (the corpus harness, 241 cases, 1,660 files, 232 HDFs):**
  - `legacy-w2-rank4-layout-validate-text` (`0ec52aa`) vs `legacy-w2-rank2-parallel-mesher` (strict): **0 differences** (1,127 text files, 232 JSON reports, 232 HDFs: 172 match except mtime, 60 match except mtime and `Data Date`).
  - `legacy-repair-tin-reuse` (`0c9fe0d`) vs `legacy-w2-rank2-parallel-mesher` (strict): **0 differences** (1,660 files, 232 HDFs).
  - `legacy-w2-rank2-parallel-mesher` threaded vs `FAST_MESH_THREADS=1` (strict): **0 differences** (1,660 files, 232 HDFs).

## Shared HEC layout, parallel validate/seeds701/text and overlapped write (`legacy-w2-rank4-layout-validate-text`), 2026-11-23

Stacked on `legacy-repair-tin-reuse` (`0c9fe0d`), this pass implements Workstream W2 Rank 4 (details and exactness arguments in [performance-legacy-701.md](performance-legacy-701.md#shared-hec-layout-parallel-validateseeds701text-and-overlapped-write-legacy-w2-rank4-layout-validate-text-2026-11-23)):

- **Shared `table_layout::derive` between `validate` and the HDF writer:** `validate_with_layout` derives `LayoutTables` once with HEC's `fan_start` hints and shares `Arc<LayoutTables>` with the writer when every interior fan closes cleanly (falling back to unhinted `derive` otherwise).
- **Parallel `table_layout`, `validate`, `seeds701`, and geometry text (`gtext` / `text`):** flat CSR edge/facepoint lookup, thread-budgeted concurrent `validate` checks, parallel row-striped `seeds701` lattice and Steps 1–5 pre-filters, cached x87 powers of 10 + parallel `read_fixed`, and zero-alloc/parallel `format_points_block` and `round_points`.
- **Overlapped write pipeline:** overlaps initial `source_sha` with geometry text decode/parse, overlaps `text::apply + text::verify_parsed + text::encode + out_geom_sha + source_hdf_checks` with `write_hdf`, and overlaps final `check_unchanged` with output HDF SHA-256 while preserving exact error precedence.

All timings below are **measured** on the shared workstation (i7-11700K, 8 cores, 47.9 GB RAM, Windows 11, Rust 1.100.0 `--release --features hdf5`, `FAST_MESH_NETPOW32`). Host CPU was **heavily saturated (55–100%, mostly 85–100% busy)** throughout this run due to concurrent agent builds (`cargo`/`rustc`), Python runners, and HEC-RAS jobs (`ras.exe`/`rasunsteady.exe`), so wall times on short runs (Weise, BaldEagle g01) are noisy; **process CPU time dropped on all 8/8 cases** and per-stage `[prof]` timers confirm the large reductions in `validate`, `seeds701`, `text apply+verify`, and `write_hdf`.

### End-to-end A/B timing table (measured, 2026-11-23, base = `legacy-repair-tin-reuse`, rank4 = `legacy-w2-rank4-layout-validate-text`)

- **Builds:** `base` (`0c9fe0d`, `ras-commander-fast-mesh.exe` SHA-256 `056094b4…1768`) vs `rank4` (SHA-256 `998945f4…bd18`).
- **Driver:** the corpus harness, n = 3 interleaved repeats per binary (corpus on `I:`, Cummins2D 1 m on `H:` network share). Times in seconds.

| Area | Cells | Seeds | n | Wall base | Wall rank4 | Speed-up | CPU base | CPU rank4 | Peak RAM base | Peak RAM rank4 | Seed generation base / rank4 | CPU busy before runs |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Weise g08 (SI) | 2,702 | stored | 3 | 0.72 | 0.60 | 1.19x | 0.11 | 0.08 | 24 MB | 25 MB | – | 55–100% (noisy) |
| Weise g08 (SI) | 2,702 | generated + `--repair` | 3 | 0.46 | 0.54 | 0.86x | 0.14 | 0.12 | 24 MB | 25 MB | 0.00 / 0.03 | 83–100% (noisy) |
| BaldEagle g01 | 87,039 | stored | 3 | 2.03 | 2.30 | 0.88x | 1.61 | 1.39 | 171 MB | 181 MB | – | 84–100% (noisy) |
| BaldEagle g01 | 87,039 | generated + `--repair` | 3 | 3.77 | 4.12 | 0.91x | 3.27 | 2.62 | 174 MB | 186 MB | 0.21 / 0.36 | 81–100% (noisy) |
| San Gabriel LBSG_504 | 403,801 | stored | 3 | 17.8 | 11.4 | **1.56x** | 13.2 | 11.1 | 770 MB | 831 MB | – | 83–100% |
| San Gabriel LBSG_504 | 403,801 | generated + `--repair` | 3 | 26.9 | 23.2 | **1.16x** | 24.3 | 22.6 | 691 MB | 787 MB | 2.17 / 1.55 | 99–100% |
| Cummins2D 1 m (`H:` share) | 1,511,766 | stored | 3 | 55.8 | 31.2 | **1.79x** | 39.7 | 31.6 | 2.07 GB | 2.28 GB | – | 91–100% |
| Cummins2D 1 m (`H:` share) | 1,511,766 | generated + `--repair` | 3 | 90.4 | 84.2 | **1.07x** | 87.9 | 82.0 | 2.25 GB | 2.29 GB | 4.84 / 2.72 | 85–100% |
| Cummins2D 1 m (local `D:`) | 1,511,766 | stored | 3 | 56.7 | 35.7 | **1.59x** | 39.9 | 33.0 | 2.07 GB | 2.28 GB | – | 96–100% |
| Cummins2D 1 m (local `D:`) | 1,511,766 | generated + `--repair` | 3 | 109.2 | 86.9 | **1.26x** | 90.5 | 80.1 | 2.26 GB | 2.29 GB | 5.36 / 3.43 | 100% |

Local-disk Cummins2D 1 m (`D:`) per-stage `[prof]` medians (`base → rank4`, n = 3 interleaved, 96–100% busy): stored `validate` `6,280 → 3,291 ms` (**1.91×**), `text apply+verify` `4,030 → 626 ms` (**6.44×**, overlapped), `write_hdf` `13,668 → 7,794 ms` (**1.75×**); `--repair` `seed generation` `5,357 → 3,434 ms` (**1.56×**), `validate` `4,701 → 2,939 ms` (**1.60×**), `text apply+verify` `3,171 → 833 ms` (**3.80×**, overlapped), `write_hdf` `11,095 → 9,452 ms` (**1.17×**). All 3/3 repeats were faster on both stored (`57.78/56.72/42.24 → 33.22/35.67/39.17 s`) and `--repair` (`109.32/99.22/109.17 → 81.82/86.95/99.77 s`).

Measured per-stage `[prof]` medians (`base → rank4`, n = 3 interleaved on shared host):

- **Cummins2D 1 m stored (`H:` share):** `validate` `4,222.8 → 2,267.8 ms` (**1.86×**), `text apply+verify` `3,972.2 → 382.5 ms` (**10.38×**, overlapped behind `write_hdf`), `write_hdf (incl. read-back)` `12,275.9 → 6,591.3 ms` (**1.86×**, skipping duplicate `table_layout::derive`), `mesh_geometry` `21,513.3 → 15,859.9 ms` (**1.36×**). Peak RAM rises by ~0.21 GB (`2.07 → 2.28 GB`) while `Arc<LayoutTables>` stays live across overlapped `text::apply` and `write_hdf`.
- **Cummins2D 1 m generated + `--repair` (`H:` share):** `seed generation` `4,841.0 → 2,722.5 ms` (**1.78×**), `validate` `4,557.9 → 2,551.6 ms` (**1.79×**), `text apply+verify` `3,275.6 → 433.8 ms` (**7.55×**, overlapped), `write_hdf (incl. read-back)` `9,128.0 → 7,081.8 ms` (**1.29×**); all 3/3 repeats faster on wall (`109.39/90.40/84.19 → 103.31/84.19/78.09 s`) and CPU (`89.22/87.86/86.45 → 83.33/80.39/81.95 s`).
- **San Gabriel LBSG_504:** stored `text apply+verify` `1,349.8 → 411.1 ms` (**3.28×**), `write_hdf` `4,972.0 → 2,899.0 ms` (**1.72×**); `--repair` `seed generation` `2,171.4 → 1,552.0 ms` (**1.40×**), `validate` `1,181.7 → 789.9 ms` (**1.50×**), `text apply+verify` `967.8 → 293.8 ms` (**3.29×**), `write_hdf` `3,249.2 → 2,613.8 ms` (**1.24×**).
- **BaldEagle g01 & Weise g08:** wall medians reflect 81–100% shared-host noise on 0.15–4 s runs (on the least-busy rep 2, `be_g01.stored` `1.51 → 1.15 s`, `be_g01.repair` `3.35 → 2.39 s`, `weise_g08.stored` `0.17 → 0.15 s`, `weise_g08.repair` `0.29 → 0.15 s`), while process CPU time dropped across all four cases.
- **Identity (the corpus harness, 241 cases, 1,660 files, 232 HDFs):**
  - `legacy-repair-tin-reuse` (`0c9fe0d`) vs `legacy-w2-rank4-layout-validate-text` (strict): **0 differences** (1,127 text files, 232 JSON reports, 232 HDFs: 172 match except mtime, 60 match except mtime and `Data Date`).
  - `legacy-w2-rank4-layout-validate-text` threaded vs `FAST_MESH_THREADS=1` (strict): **0 differences** (1,660 files, 232 HDFs).

## Multi-round TIN reuse (`legacy-repair-tin-reuse`), 2026-11-23

Stacked on `legacy-fast-tin` (`5430bbc`), this pass adds exact multi-round TIN reuse (`TinCache`) to `mesh --repair` while preserving 100% identical control flow and error precedence to from-scratch `generate_with_lines` (details and invariants in [performance-legacy-701.md](performance-legacy-701.md#multi-round-tin-reuse-legacy-repair-tin-reuse-2026-11-23)):

- **Ratio-bump full reuse (`Ratio:a->b`):** reuses the previous `Arc<TinOrder>` directly (`0–0.8 ms`) when `seeds`, `frame`, `offset`, `tol`, and `arith` match bit-for-bit.
- **Add-only continuation (`MaxFaces:midpoints(+k)`):** restores the flushed topology (`FastTin::from_topology`, with no spatial-grid hint state) and inserts only the appended tail whenever `frame`, `offset`, `tol`, `arith`, and prefix match bit-for-bit (and `free.is_empty()`).
- **Late-suffix checkpoints (75% & 90%):** resumes seed-removal rounds (`FacePerimeterConnection`, `DuplicatePoints`, `CompiledPolygon`) from the latest valid compact `TinSnapshot` (24 B/tri) instead of rebuilding from index 0.
- **Guard fallback, bounded transient RSS, cache preservation & zero-alloc `interior faces`:** any failed guard drops all stale cache buffers (`last_order`, `last_seeds`, `checkpoints`, `ckpt_seeds`) before allocating the fresh `FastTin` and new checkpoints; `TinCache` is handed to the helper via an `Arc<Mutex<Option<TinCache>>>` drop guard so cache state survives spawn failure or early clipping errors; `construction::Stage.order` uses `Option<Arc<TinOrder>>` (zero clone); `TinCache` is dropped before the final `Ras.exe` text-rounded host rebuild; and `interior faces` reuses hoisted `seq`/`ids` scratch vectors to avoid Windows heap-lock contention with the concurrent TIN/replay helper thread.

All timings below are **measured** on the shared workstation (i7-11700K, 8 cores, 47.9 GB RAM, Windows 11, Rust 1.100.0 `--release --features hdf5`, `FAST_MESH_NETPOW32`). Projected downstream opportunities (mesh-stage parallelization, `table_layout::derive` deduplication, unified `TinTris` pipeline, parallel HDF5 chunk deflate) are not included here.

### End-to-end A/B timing table (measured, 2026-11-23, pr100 = `legacy-fast-tin`, pr103 = `legacy-repair-tin-reuse`)

- **Builds:** `pr100` (`legacy-fast-tin` @ `5430bbc`, `ras-commander-fast-mesh.exe` SHA-256 `2c86e639…8dba`) vs `pr103` (`legacy-repair-tin-reuse`, SHA-256 `70219d08…2c45`).
- **Driver & load:** the corpus harness, n = 3 interleaved repeats per binary (plus n = 3 interleaved on Cummins low-detail with `2D Face Min Length Ratio=0.05 -> 0.10`, exercising 5 add-only midpoint rounds + ratio-bump full reuse + guard fallback). Times in seconds.

| Area | Cells | Seeds | n | Wall pr100 | Wall pr103 | Speed-up | CPU pr100 | CPU pr103 | Peak RAM pr100 | Peak RAM pr103 | Seed generation pr100 / pr103 | CPU busy before runs |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Muncie g02 | 5,391 | generated + `--repair` | 3 | 0.24 | 0.25 | 0.93x | 0.20 | 0.19 | 31 MB | 31 MB | 0.01 / 0.01 | 14–35% |
| Weise g08 (SI) | 2,702 | stored | 3 | 0.17 | 0.15 | 1.14x | 0.08 | 0.08 | 24 MB | 24 MB | – | 17–41% |
| Weise g08 (SI) | 2,702 | generated + `--repair` | 3 | 0.19 | 0.17 | 1.12x | 0.16 | 0.11 | 24 MB | 25 MB | 0.00 / 0.00 | 15–56% |
| BaldEagle g01 | 87,039 | stored | 3 | 1.39 | 1.28 | 1.09x | 1.41 | 1.34 | 171 MB | 171 MB | – | 16–49% |
| BaldEagle g01 | 87,039 | generated + `--repair` | 3 | 2.74 | 2.34 | 1.17x | 2.83 | 2.61 | 174 MB | 174 MB | 0.15 / 0.16 | 14–100% |
| San Gabriel LBSG_504 | 403,801 | generated + `--repair` | 3 | 17.9 | 18.1 | 0.99x | 20.5 | 20.0 | 692 MB | 691 MB | 1.51 / 1.61 | 14–87% |
| Cummins2D 1 m | 1,511,766 | stored | 3 | 36.0 | 32.7 | 1.10x | 33.5 | 31.7 | 2.07 GB | 2.07 GB | – | 23–46% |
| Cummins2D 1 m | 1,511,766 | generated + `--repair` | 3 | 70.1 | 66.3 | 1.06x | 78.1 | 74.0 | 2.09 GB | 2.25 GB | 3.37 / 3.66 | 24–37% |

Measured per-round `[prof] mesh_tin`, reuse counters, and high-cell-count guard-fallback peak RSS (`pr100 → pr103`, median of 3):

- **Cummins2D 1 m `--repair`** (`full=1 ratio=0 add_only=1 ckpt=1 fallback=0`): `mesh_tin` total `3,974.3 ms → 2,479.0 ms` (`[961.5, 960.2, 981.0, 963.3] ms → [1,021.4 (full), 296.5 (90% ckpt, 3.24x), 188.4 (add-only +74, 5.21x), 972.7 (final host)] ms`; repair-round TIN `2,902.7 → 1,506.3 ms`, **1.93x**); `repair (total)` `42.80 s → 40.56 s`; all 3/3 repeats lower on wall (`68.23/78.63/70.06 s → 63.07/66.26/68.09 s`) and CPU (`76.19/82.92/78.11 s → 71.52/73.98/74.23 s`); peak RAM `2.09 GB → 2.25 GB` (+0.16 GB for the two compact checkpoints during repair, released before final host rebuild).
- **High-cell-count guard-fallback peak RSS probe (`Cummins2D 1 m`, `1,511,766 → 1,511,765` seeds with seed 0 removed, `guard_fallbacks=1, full_builds=2`, n = 3):** `tin_nocache_cummins_two_round_peak_rss` **`442.6 MB`** (`3.01 s`) vs `tin_cache_cummins_guard_fallback_peak_rss` **`594.8 MB`** (`3.19 s`, **+152.2 MB** — releasing stale `last_order` + `checkpoints` before fallback allocation prevents 2× transient peak overlap).
- **San Gabriel LBSG_504 `--repair`** (`full=1 add_only=1`): `mesh_tin` total `834.3 ms → 632.2 ms` (Round 2 add-only `+42`: `288.2 ms → 65.2 ms`, **4.42x**); CPU `20.5 s → 20.0 s`; peak RAM `692 → 691 MB`.
- **BaldEagle g01 `--repair`** (`full=1 add_only=1`): `mesh_tin` total `100.0 ms → 72.7 ms` (Round 2 add-only `+4`: `29.8 ms → 10.2 ms`, **2.92x**); `repair (total)` `1.37 s → 1.27 s`; wall `2.74 s → 2.34 s` (**1.17x**).
- **Cummins low-detail (`Ratio=0.05 → 0.10`, 8 repair rounds + final host, n = 3 interleaved)** (`full=2 ratio=1 add_only=5 ckpt=0 fallback=1`): repair-round `mesh_tin` `1,224.1 ms → 457.8 ms` (**2.67x**; Round 7 ratio bump `0.8 ms`, 5 add-only rounds `27.4–38.6 ms` vs `134.8–181.4 ms`, Round 8 clean guard fallback `165.9 ms`); wall median **`19.04 s → 17.51 s` (1.09x, 3/3 repeats faster)**, CPU median **`21.41 s → 19.92 s`**, peak RAM unchanged (`374.7 MB → 374.7 MB`), `repair (total)` `15.43 s → 13.92 s`.
- **Identity (the corpus harness, 241 cases, 1,660 files, 232 HDFs):**
  - `main` (`35a6b6f`) vs `legacy-repair-tin-reuse` (`--ignore-netpow-calls`): **0 differences** (strict audit: **0 non-`compare.txt` differences**).
  - `legacy-fast-tin` (`5430bbc`) vs `legacy-repair-tin-reuse` (strict): **0 differences**.
  - `legacy-repair-tin-reuse` threaded vs `FAST_MESH_THREADS=1` (strict): **0 differences**.

## Fast exact HEC TIN (`legacy-fast-tin`), 2026-11-23

Replaces the unfiltered Bowyer–Watson TIN in `src/legacy/mesh_tin.rs` with a 64-byte inline `Tri`, a two-stage exact-sign predicate filter (both `Double` and `X87Extended`), exact triangle-walk point location, `v7` O(1) frontier-comb compression (guarded to `[1e-55, 1e55]` and `free.is_empty()`), and flat CSR `Fans` (details and soundness proofs in [performance-legacy-701.md](performance-legacy-701.md#fast-exact-hec-tin-legacy-fast-tin-2026-11-23)). **Every mesh output is bit-identical** to `main` (`35a6b6f`, squash of #96).

All tables below are **measured** on the shared workstation (i7-11700K, 8 cores, 47.9 GB RAM, Windows 11, Rust 1.100.0 `--release --features hdf5`, `FAST_MESH_NETPOW32`). Projected downstream gains (multi-round repair TIN reuse, mesh-stage parallelization, `table_layout::derive` deduplication, parallel chunk deflate) are not included here.

### Pure-TIN microbenchmark (measured, 2026-11-23)

`cargo test --release --locked --lib mesh_tin::tests::bench_fast_vs_reference_tin -- --ignored --nocapture`: median of 3 interleaved runs comparing the test-only unfiltered reference (`src/legacy/mesh_tin_ref.rs`) against the production `mesh_tin::hec_order_with`, asserting exact bit-equality of `TinOrder` (`init_rank`, `fans`, `offset`, `tin`) on every area.

| Area | Cells | Arithmetic | Reference (`35a6b6f`) | Fast (`legacy-fast-tin`) | Speed-up | `TinOrder` bit-equal |
|---|---:|---|---:|---:|---:|---|
| Weise g08 (SI) | 2,702 | `X87Extended` | 91.0 ms | 5.0 ms | **18.2x** | Yes |
| Muncie g02 | 5,391 | `X87Extended` | 101.3 ms | 7.0 ms | **14.4x** | Yes |
| BaldEagle g01 | 87,039 | `Double` | 184.3 ms | 28.4 ms | **6.48x** | Yes |
| San Gabriel LBSG_504 | 403,801 | `Double` | 693.7 ms | 301.3 ms | **2.30x** | Yes |
| Cummins2D 1 m | 1,511,766 | `Double` | 4,993.0 ms | 970.2 ms | **5.15x** | Yes |

### End-to-end A/B timing table (measured, 2026-11-23, base = `7a80f4a`, after = `legacy-fast-tin`)

- **Builds:** `base` (`legacy-701-perf` @ `7a80f4a`, `ras-commander-fast-mesh.exe` SHA-256 `f020d915…370b`) vs `rank1` (`legacy-fast-tin`, SHA-256 `04ecbf72…1b75`).
- **Driver & load:** the corpus harness, n = 3 interleaved repeats per binary; host CPU was 29–100% busy before runs (other agent builds/MCP processes active on the shared host). Times in seconds.

| Area | Cells | Seeds | n | Wall base | Wall rank1 | Speed-up | CPU base | CPU rank1 | Peak RAM base | Peak RAM rank1 | Seed generation base / rank1 | CPU busy before runs |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Muncie g02 | 5,391 | stored | 3 | 0.32 | 0.19 | 1.66x | 0.19 | 0.12 | 30 MB | 30 MB | – | 29–62% |
| Muncie g02 | 5,391 | generated + `--repair` | 3 | 0.38 | 0.26 | 1.47x | 0.25 | 0.17 | 30 MB | 30 MB | 0.01 / 0.01 | 38–66% |
| Weise g08 (SI) | 2,702 | stored | 3 | 0.23 | 0.15 | 1.56x | 0.12 | 0.06 | 24 MB | 24 MB | – | 40–63% |
| Weise g08 (SI) | 2,702 | generated + `--repair` | 3 | 0.25 | 0.19 | 1.31x | 0.16 | 0.11 | 24 MB | 25 MB | 0.00 / 0.00 | 32–62% |
| BaldEagle g01 | 87,039 | stored | 3 | 1.41 | 1.35 | 1.05x | 1.58 | 1.39 | 171 MB | 171 MB | – | 42–70% |
| BaldEagle g01 | 87,039 | generated + `--repair` | 3 | 2.83 | 2.52 | 1.12x | 3.33 | 2.84 | 174 MB | 174 MB | 0.15 / 0.15 | 32–64% |
| San Gabriel LBSG_504 | 403,801 | stored | 3 | 10.9 | 11.9 | 0.92x | 11.8 | 11.6 | 769 MB | 770 MB | – | 51–98% |
| San Gabriel LBSG_504 | 403,801 | generated + `--repair` | 3 | 20.6 | 18.8 | 1.10x | 22.7 | 21.5 | 692 MB | 691 MB | 1.60 / 1.69 | 38–82% |
| Cummins2D 1 m | 1,511,766 | stored | 3 | 48.1 | 38.7 | 1.24x | 42.6 | 36.1 | 2.07 GB | 2.07 GB | – | 40–95% |
| Cummins2D 1 m | 1,511,766 | generated + `--repair` | 3 | 105 | 79.6 | 1.32x | 110 | 83.2 | 2.15 GB | 2.09 GB | 3.80 / 3.62 | 46–100% |

Measured `[prof] mesh_tin` stage medians inside `mesh` (`legacy-fast-tin`): Weise g08 stored `5.0 ms` / repair `5.6 ms` (`[0.9, 4.7] ms`); Muncie g02 stored `46.3 ms` / repair `45.2 ms` (`[1.8, 43.4] ms`, including one-time `netpow32.exe` process spawn for remaining x86 `Math.Pow` calls); BaldEagle g01 stored `27.8 ms` / repair `85.8 ms` (3 rounds); LBSG_504 stored `313.7 ms` / repair `755.9 ms` (3 rounds); Cummins2D 1 m stored `956.5 ms` / repair `3,746.2 ms` (`[879.1, 881.3, 923.3, 1,062.5] ms` across 4 rounds). Peak working set on Cummins `--repair` drops by ~60 MB (`2.15 GB → 2.09 GB`) due to flat CSR `Fans`.

- **Identity (the corpus harness, 241 cases, 1,660 files, 232 HDFs):** `legacy-701-perf` (`7a80f4a`) vs `legacy-fast-tin` (`--ignore-netpow-calls`): **0 differences** (strict comparison confirms 0 differences outside `compare.txt` `Math.Pow` call-count lines; host labels and `0 unresolved` match strictly); `legacy-fast-tin` threaded vs `FAST_MESH_THREADS=1` (strict): **0 differences**.

## Performance pass (`legacy-701-perf`), 2026-11-22

The `legacy_701` mesher was profiled and its largest costs removed, with **every output
unchanged** (identity evidence below). The profiles, the changes and the remaining hot spots
are in [performance-legacy-701.md](performance-legacy-701.md). On this workstation, `mesh` now
takes, before → after (median of 3):

- **Cummins2D 1 m (1,511,766 cells):** 53.7 s → **34.6 s** from stored seeds; **151 s → 74.5 s**
  from generated seeds with `--repair` (seed generation 19.1 s → 3.5 s).
- **San Gabriel LBSG_504 (403,801):** 19.6 s → 10.3 s stored; 38.8 s → 17.9 s with `--repair`.
- **BaldEagle g01 (87,039):** 1.86 s → 1.32 s stored; 4.36 s → 2.66 s with `--repair`.
- Peak memory is unchanged (1.87 GB stored and 2.1 GB with `--repair` at 1.5M cells).

### Method and load

- **Builds:** `2bc4a6b` (origin/main) and this branch at `9ac2cdf`, both `cargo +1.100.0 build
  --release --features hdf5`.
  - before: `ras-commander-fast-mesh.exe` SHA-256 `7c82a6ef…16be`;
  - after: SHA-256 `544461a2…d7ea`.
- **Driver:** the corpus harness: each repeat runs every case with both builds,
  alternating which goes first, so both see the same load. Each run records the system CPU
  busy over 1 s just before it starts, the heavy processes running, wall time, process CPU time
  (user + system, all threads), the peak working set (polled every 20 ms) and the `[prof]` stage
  timers (`FAST_MESH_PROFILE=1`). `perf_ab_table.py` makes the table. The raw records are not
  kept in the repository.
- **Inputs:** the corpus geometries in a local evidence folder (local disk) and
  the eBFE Cummins2D 1 m geometry read in place from `H:` (network share), as in chain.py, with
  `--hdf standalone`.
- **Host and load:** i7-11700K, 8 cores, 47.9 GB, Windows 11. The workstation was shared: the
  CPU was 26% to 100% busy before the runs (most runs 26–66%), with other agents' `cargo`,
  `rustc`, `link`, Python drivers, a `ras-commander-mcp` server and another fast-mesh process
  running at times. Read the times as typical of a shared host, not as quiet-host minima.
- **Threads:** the new build uses up to three threads in `legacy_701` (HEC's TIN and face replay
  next to the Voronoi construction, two validation checks, and a file-read thread while
  hashing). Its CPU time can therefore exceed its wall time. `FAST_MESH_THREADS=1` runs the same
  work on one thread.

### Timing table (2026-11-22, before = `2bc4a6b`, after = this branch)

Times in seconds; n = 3 per build.

| Area | Real cells | Seeds | Wall before | Wall after | Speed-up | CPU before | CPU after | Peak RAM before | Peak RAM after | Seed generation before / after | CPU busy before runs |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Chippewa_2D g01 | 354 | stored | 0.09 | 0.09 | 1.0x | 0.06 | 0.05 | 20 MB | 23 MB | – | 30–60% |
| Muncie g02 | 5,391 | stored | 0.34 | 0.21 | 1.6x | 0.30 | 0.19 | 28 MB | 28 MB | – | 28–47% |
| Muncie g02 | 5,391 | generated + `--repair` | 0.42 | 0.23 | 1.8x | 0.38 | 0.22 | 29 MB | 29 MB | 0.01 / 0.01 | 28–47% |
| BaldEagle g01 | 87,039 | stored | 1.86 | 1.32 | 1.4x | 1.81 | 1.55 | 139 MB | 139 MB | – | 28–50% |
| BaldEagle g01 | 87,039 | generated + `--repair` | 4.36 | 2.66 | 1.6x | 4.31 | 3.27 | 143 MB | 145 MB | 0.21 / 0.15 | 27–59% |
| San Gabriel LBSG_504 | 403,801 | stored | 19.6 | 10.3 | 1.9x | 19.4 | 11.3 | 668 MB | 670 MB | – | 17–66% |
| San Gabriel LBSG_504 | 403,801 | generated + `--repair` | 38.8 | 17.9 | 2.2x | 38.2 | 21.3 | 635 MB | 644 MB | 5.08 / 1.50 | 27–78% |
| Cummins2D 1 m | 1,511,766 | stored | 53.7 | 34.6 | 1.6x | 48.9 | 37.7 | 1.87 GB | 1.87 GB | – | 28–91% |
| Cummins2D 1 m | 1,511,766 | generated + `--repair` | 151 | 74.5 | 2.0x | 147 | 95.6 | 2.12 GB | 2.15 GB | 19.1 / 3.47 | 26–100% |

Stage medians for Cummins 1 m with `--repair` (`[prof]` timers, seconds, before → after): seed
generation 19.1 → 3.5; the repair rounds (four meshes) 106 → 49; validation 5.3 → 3.3; text
apply and verify 3.4 → 2.5; HDF write with read-back 8.1 → 8.0. LBSG_504 with `--repair`:
seed generation 5.1 → 1.5, repair rounds 23.3 → 10.4, validation 1.3 → 0.7.

- **Small areas** gain little in absolute terms: Chippewa (354 cells) is dominated by start-up
  and file I/O. Muncie (5,391 cells, `Ras.exe`'s x87 arithmetic) gains from the x87 square root.
- **Cummins stored** is limited by work that stayed: the HDF write (deflate), hashing the 2.5 GB
  source HDF twice over the network, and the geometry text (see the ranked hot spots).
- The earlier sections' figures were measured under heavier load (median 94–100% busy) and on
  other builds; compare within a table, not across them.

### Identity evidence

the corpus harness ran both builds on every case and compared their outputs file by
file (method in [performance-legacy-701.md](performance-legacy-701.md#identity)):

- **241 runs:** the `mesh` command on the 16 HEC-RAS 7.0.1 corpus geometries with stored seeds,
  generated seeds and generated seeds with `--repair` (48); the 21 chain.py end-to-end cases
  including Cummins 1 m with `--repair` and the `--numbering rasmapper` variants; and
  `bench_legacy` on all 86 reference fixtures (fx5, inputs-v3, inputs-v4, inputs-v5-seedgen)
  with stored and generated seeds (172).
- **1,144 files compared, 0 differences:** 611 text files (geometry text, stdout, stderr, exit
  codes) byte for byte; 232 manifests and bench reports as JSON without times, dates and paths;
  232 geometry HDFs byte for byte, of which 172 differ from the baseline only in HDF5's
  object-header modification times and 60 (the `mesh` command's) also in the run's `Data Date`
  string. Two runs of the baseline binary differ in exactly those fields (checked on the small
  cases).
- **Against HEC-RAS 7.0.1** (the corpus harness --match-host`, all 32 cases, after build):
  every written seed list is bit-equal to the reference text and all 15 mesh datasets match on
  every case except LBSG_503 stored (13 / 15, the documented line point), with the documented
  repair decisions (for example Cummins 1 m: `-1` FacePerimeterConnection seed, `+74`
  midpoints; Cummins low detail: five midpoint rounds, `Ratio:0.05->0.1`, `-3` polygon seeds).
- **Against RAS Commander** (the corpus harness, 9 areas): the same rows as before;
  RAS Commander's decisions and seeds bit for bit on 8, and LBSG_505's documented extra
  polygon removal (the baseline build gives the identical row).
- **Reference tests** (`tests/legacy_reference.rs`, release, Rust 1.100.0): all four tests pass
  on fx5 (17 fixtures), inputs-v3 (29), inputs-v4 (27) and inputs-v5-seedgen (13);
  `tests/reference_conformance.rs` passes in every one of the 50 fixture folders.

## Integrated build (`legacy-701-integration`), 2026-11-22

How long does the integrated mesher take? On this workstation, under the load described below,
`mesh` takes these times from geometry text to a written and verified HEC-RAS 7.x geometry HDF:

- **0.2 to 0.9 s** from stored seeds for the HEC example areas of up to 24,718 cells, and
  **2.3 s** for BaldEagle g01 (87,039 cells);
- **6 to 34 s** for the 122k to 404k-cell San Gabriel BLE areas;
- **82 s at 1,511,766 cells** (Cummins2D), with a peak working set of 1.9 GB.

The full chain runs from generated seeds through `--repair`; it is qualified end to end in
[corpus-results](corpus-results.md). It takes **0.2 to 2.4 s** up to 24,718 cells, **7.9 s**
for g01, **16 to 109 s** for San Gabriel and **657 s (11 min) at 1.5M cells**. Without
`--repair`, `mesh` refuses most generated-seed meshes, as HEC-RAS would: some cells have more
than 8 faces, and Cummins 1 m has a `FacePerimeterConnection`.

Each figure is the median of 3 runs. The HEC-RAS 7.0.1 compile times are from the 2026-11-21
run below: 25 to 336 s on the same areas. No HEC-RAS run was repeated.

### Host and load (2026-11-22)

- **Host:** the same as below: i7-11700K, 8 logical processors, 47.9 GB RAM. Fixtures and
  outputs were on local `I:`; fast-mesh read the Cummins 1 m text from `H:`.
- **Load: the workstation was shared and heavily loaded.** Each run recorded
  `psutil.cpu_percent` over 1 s just before it started.
  - **CPU before each run:** 44% to 100%, median 94%. 89 of the 195 runs started below 90%.
  - **Concurrent processes:** during the session (00:20 to 01:37), other agents ran
    `Ras.exe`, `RasProcess.exe`, `RasUnsteady.exe`, Python drivers, `cargo`/`rustc`/`link`
    builds and a `ras-commander-mcp` server.
  - Read every figure as an upper bound for this hardware.
- **Binary:** `legacy-701-integration` (code at `1520065`), release with `--features hdf5`, one
  thread, `rustc 1.99.1`.
  - `ras-commander-fast-mesh.exe` SHA-256 `dbb282c8…c170e`.
  - `bench_legacy` SHA-256 `4c027d32…2bed`.
  - The x86 `Math.Pow` helper was available (`FAST_MESH_NETPOW32`).
- **Driver:** the corpus harness with two changes: the binary paths, and a
  `generated+repair` mode that adds `--repair`.
  - The cases are the 2026-11-21 ones.
  - Schema-v5 fixtures (`linecross/fx5`) replace the v4 fixtures for the stage split.
  - The multi-area g06 and Davis geometries are meshed whole, as before.
  - Cummins low detail ran from its saved text, whose ratio is 0.1, so its repair starts at 0.1.

### Timing table (2026-11-22, integrated build)

Times in seconds. *Refused* means `mesh` wrote nothing because validation failed.

| Area | Real cells | `mesh`, stored seeds | Peak RAM | `mesh`, generated seeds | `mesh --repair`, generated seeds | Ras.exe 7.0.1 compile (2026-11-21) | CPU load before runs |
|---|---|---|---|---|---|---|---|
| Chippewa_2D g01 | 354 | 0.21 | 20 MB | 0.14 | 0.16 | 29 | 71–100% |
| g06 (3 areas; LockHaven 1,955) | 4,120 | 0.53 | 30 MB | 0.50 | 0.61 | 241 (n=1) | 82–100% |
| Davis g02 (2 areas; area2 2,705) | 2,716 | 0.40 | 23 MB | 0.39 | 0.44 | 65 | 71–100% |
| BaldEagle g12 | 3,439 | 0.44 | 25 MB | 0.41 | 0.53 | 34 | 67–87% |
| Muncie g02 | 5,391 | 0.55 | 28 MB | 0.56 | 0.70 | 35 | 72–96% |
| BaldEagle g08 | 14,206 | 0.47 | 42 MB | 0.49 | 1.13 | 68 | 60–98% |
| BaldEagle g03 | 24,718 | 0.87 | 57 MB | refused: too_many_sides ×20 | 2.37 | 310 | 58–100% |
| BaldEagle g01 | 87,039 | 2.29 | 138 MB | refused: too_many_sides ×2 | 7.86 | 106 | 57–100% |
| San Gabriel LBSG_503 | 122,457 | 5.87 | 217 MB | refused: too_many_sides ×8 | 16.4 | 125 | 58–100% |
| Cummins2D low detail (SI) | 191,810 | 9.68 | 306 MB | refused: face_crossing ×4, too_many_sides ×399 | 91.4 | – | 100–100% |
| San Gabriel LBSG_505 | 291,423 | 16.8 | 473 MB | refused: face_crossing ×2, too_many_sides ×9 | 95.7 | 176 (n=1) | 100–100% |
| San Gabriel LBSG_504 | 403,801 | 33.6 | 668 MB | refused: too_many_sides ×21 | 109 | 301 | 44–100% |
| Cummins2D 200 ft / 1 m terrain | 1,511,766 | 82.0 | 1.92 GB | refused after about 165 s: `FacePerimeterConnection { cells: [1396035] }` | 657 (2.21 GB) | 336 | 56–100% |

- **Against the `db147f6` build** (table below): the stored-seed times are similar or lower,
  for example 2.29 s against 4.07 s for g01, and 82 s against 87 s for Cummins 1 m. The two
  sessions ran under different load, so this is not a measured speedup. The merged features
  (line crossings, exact clearing, HEC's face replay) add no visible cost.
- **The cost of `--repair`** is mostly the extra mesh rounds. Cummins 1 m meshes its 1.5M cells
  three times, with HEC's face replay each time.
- **Cummins 1 m from generated seeds:** exact seed generation now yields RAS Mapper's seeds,
  and HEC-RAS rejects their cell 1,396,035, as RAS Mapper does. The refusal is HEC's verdict,
  and `--repair` resolves it as RAS Commander does.

### Stage split (2026-11-22, `bench_legacy`, fixture input)

Times in seconds unless marked ms; each is the median of 3. *Fixture load* is the JSON read,
which is not part of a production run.

| Area | Real cells | Seeds (generated) | Mesh (stored) | Validate | HDF write | Fixture load (not production) | Peak RAM (incl. fixture) | Mesh (generated) | CPU before |
|---|---|---|---|---|---|---|---|---|---|
| Chippewa_2D g01 | 354 | 0 ms | 85 ms | 1 ms | 28 ms | 4 ms | 19 MB | 43 ms | 85–100% |

| Chippewa s6 (synthetic, region + line) | 1,201 | 3 ms | 148 ms | 3 ms | 32 ms | 5 ms | 21 MB | 132 ms | 90–100% |

| g06 LockHaven | 1,955 | 3 ms | 153 ms | 4 ms | 34 ms | 10 ms | 22 MB | 158 ms | 92–100% |

| Davis g02 area2 | 2,705 | 3 ms | 219 ms | 5 ms | 41 ms | 37 ms | 24 MB | 236 ms | 77–100% |

| BaldEagle g12 | 3,439 | 8 ms | 280 ms | 8 ms | 50 ms | 6 ms | 25 MB | 251 ms | 63–97% |

| Muncie g02 | 5,391 | 10 ms | 334 ms | 10 ms | 52 ms | 8 ms | 28 MB | 370 ms | 65–96% |

| BaldEagle g08 | 14,206 | 37 ms | 186 ms | 33 ms | 107 ms | 24 ms | 43 MB | 166 ms | 68–95% |

| BaldEagle g03 | 24,718 | 64 ms | 377 ms | 77 ms | 192 ms | 46 ms | 61 MB | 222 ms | 77–100% |

| BaldEagle g01 | 87,039 | 239 ms | 1.1 | 207 ms | 406 ms | 114 ms | 153 MB | 1.8 | 68–100% |

| San Gabriel LBSG_503 | 122,457 | 777 ms | 3.4 | 624 ms | 1.2 | 318 ms | 231 MB | 1.5 | 62–100% |

| Cummins2D low detail (SI) | 191,810 | 2.0 | 6.2 | 737 ms | 1.7 | 361 ms | 340 MB | 5.7 | 85–100% |

| San Gabriel LBSG_505 | 291,423 | 3.1 | 9.1 | 1.5 | 2.5 | 966 ms | 511 MB | 9.0 | 95–100% |

| San Gabriel LBSG_504 | 403,801 | 4.2 | 17.1 | 2.1 | 3.4 | 887 ms | 743 MB | 11.7 | 50–100% |

The Cummins 1 m fixture is no longer on disk, so it has no stage split. Its row in the timing
table is end to end.

## Baseline run (`db147f6`), 2026-11-21

The sections below are the corpus-bench measurements of the `db147f6` build, unchanged.

How long does the mesher take? On this workstation, under the load described below,
`legacy_701` takes:

- **0.3 to 0.9 s** end to end for the HEC example areas of up to 14,206 cells, and 1.4 s for
  g03 (24,718);
- **4.1 s** for the 87,039-cell BaldEagle g01;
- **7 to 45 s** for the 122k to 404k-cell San Gabriel BLE areas;
- **87 s at 1,511,766 cells.**

Each figure is the median of 3 runs of `mesh` from geometry text to a written and verified
HEC-RAS 7.x geometry HDF. Peak RAM at 1.5M cells is 1.9 GB.

On the same areas, HEC-RAS 7.0.1's geometry compile (`Ras.exe -c`, launched by RAS Commander)
has medians of 25 s to 336 s. The two are not the same work: `Ras.exe` also computes property
tables (where a terrain exists) and processes the rest of the geometry.

The terrain-less San Gabriel and Cummins compiles are the closest comparison. `Ras.exe` built
and wrote the mesh from text, and skipped the property tables:

| Area | Cells | `Ras.exe` 7.0.1 compile (median) | fast-mesh `mesh` (median) |
|---|---|---|---|
| LBSG_503 | 122,457 | 125 s | 7.0 s |
| LBSG_505 | 291,423 | 176 s (one run) | 19 s |
| LBSG_504 | 403,801 | 301 s | 45 s |
| Cummins2D | 1,511,766 | 336 s | 87 s |

fast-mesh's mesh is byte-identical to HEC-RAS's for Cummins. For San Gabriel, 99.9% of cells
are identical (see corpus-results). These are wall-clock figures on a loaded host for different
amounts of work, not a measured speedup of equivalent computation.

Corpus correctness is in [corpus-results](corpus-results.md).

### Host and load (2026-11-21)

- **Host:** Intel i7-11700K, 8 cores and 8 logical processors (`psutil`), 47.9 GB RAM,
  Windows 11 Pro for Workstations. Fixtures and outputs were on local `I:`; HEC-RAS run copies
  on `H:` (network).
- **Load: the workstation was not quiet.** About eight other agents shared it. Every run
  recorded `psutil.cpu_percent` over 1 s (2 s for HEC-RAS runs) just before it started, and the
  heavy processes running:
  - **CPU before each run:** 51% to 100% for fast-mesh (268 runs; 13 below 90%) and 95% to
    100% for HEC-RAS (59 runs). The median was 100% for both.
  - **Concurrent processes:** other agents' Python drivers ran throughout. During the last
    hour, other agents also ran a 1.5 GB fast-mesh process on the same Cummins model and a
    face_centric HEC-RAS acceptance run.
  - **My own runs:** fast-mesh benchmarks and HEC-RAS compiles overlapped for part of the
    session; each record lists the processes that were running.
  - No idle CLB host was available without admin changes, so all runs used this one.
- **Effect:** the v3 documentation measured 2.9 s for Cummins low detail and 28 s for 1.5M
  cells on a quieter host. Here the same `mesh` stage took 7.6 s and 59 s. Read every number
  below as an upper bound for this hardware.
- **Binary:** `db147f6` release with `--features hdf5`, one thread, `rustc 1.99.1`.
  - `ras-commander-fast-mesh.exe` SHA-256 `90b0754e…f030`.
  - `bench_legacy` (`examples/bench_legacy.rs`, added on this branch; it only times library
    calls) SHA-256 `a66d3ab2…0c15`. The 1.5M generated-seed rerun used `448b4010…ac11`, which
    also reports stage times when meshing fails.

### Method (2026-11-21)

- **fast-mesh, end to end:** `ras-commander-fast-mesh mesh <g##> --out-geom … --out-hdf …
  --hdf standalone --seeds stored|generated --us|--si`. This reads geometry text, generates or
  reads seeds, meshes, validates, writes text and a standalone 2D geometry HDF, and reads the
  HDF back to verify it.
  - Wall time and peak working set come from `psutil`, polled every 20 ms.
  - For multi-area geometries (g06, Davis), `mesh` meshes every area; the standalone HDF must
    hold them all.
- **fast-mesh, per stage:** `bench_legacy <fixture.json> --seeds … --out <hdf>` times each
  stage with `Instant`:
  - `seeds` (RAS Mapper 7.0.1 rules);
  - `mesh` (TIN, clipping, line enforcement, HEC numbering);
  - `validate`;
  - `write` (7.x table derivation, HDF5 write and read-back).

  The fixture JSON load is reported separately; it is not part of a production run. Peak RAM
  after the mesh stage includes the fixture JSON load. At 1.5M cells, for example, the JSON
  alone takes 1.2 GB, so the `mesh` command's own peak is the better production figure.
- **HEC-RAS 7.0.1 compile:** `GeomPreprocessor.run_geometry_preprocessor(plan,
  ras_object=<RasPrj 7.0.1>)` on a fresh copy. RAS Commander launches `Ras.exe -c <prj> <p##>`;
  this run never invoked `Ras.exe` directly. The figure is RAS Commander's measured wall time,
  and it includes:
  - starting `Ras.exe`;
  - the full geometry compile: mesh, property tables where a terrain is present, 1D and
    structure processing, and the HDF write;
  - RAS Commander's plan-flag handling and output checks.

  The San Gabriel and Cummins 1.5M copies have no terrain (Cummins: text, plan, flow and
  project files only, no geometry HDF), so `Ras.exe` built the mesh from the text seeds and
  skipped the property tables. For Cummins 1.5M, the mesh `Ras.exe` wrote is identical in every
  mesh table to the 2026-11-07 HDF, which `legacy_701` reproduces 15 / 15.
- **RAS Mapper 7.0.1:** `GeomMesh.generate(g##, mesh_name=…, hecras_dir=7.0.1)` in-process
  (RAS Mapper via pythonnet). One warm-up call was followed by 3 timed calls, each on a fresh
  copy. It regenerates seeds from the area's settings, meshes, and saves text and HDF. It runs
  only where RAS Commander's containment gate passes (see corpus-results).
- **Repeats:** each figure is the median of 3, except where *n* says otherwise.

### Timing table (2026-11-21, `db147f6`)

Times in seconds unless marked ms. "Stored" meshes HEC's stored seeds; "generated" generates
seeds first.

| Area | Real cells | fast-mesh `mesh`, stored seeds | Peak RAM (`mesh`) | fast-mesh `mesh`, generated seeds | Ras.exe 7.0.1 compile | Ras.exe work | CPU load before runs |
|---|---|---|---|---|---|---|---|
| Chippewa_2D g01 | 354 | 0.36 | 19 MB | 0.29 | 29 (n=3) | terrain | fast-mesh 87–100%; HEC 100–100% |
| Chippewa s6 (synthetic, region + line) | 1,201 | – | – | not run (fixture only) | – |  | fast-mesh 100–100% |
| g06 LockHaven (g06: 3 areas, 4120 cells) | 1,955 | 0.84 | 30 MB | 0.46 | 241 (n=1, 2026-11-20 corpus run, all 3 areas) | terrain, 3 areas | fast-mesh 95–100% |
| Davis g02 area2 (+ DS Channel) | 2,705 | 0.35 | 24 MB | 0.32 | 65 (n=3) | terrain, 2 areas, pipes | fast-mesh 52–100%; HEC 100–100% |
| BaldEagle g12 | 3,439 | 0.45 | 25 MB | 0.40 | 34 (n=3) | terrain | fast-mesh 100–100%; HEC 100–100% |
| Muncie g02 | 5,391 | 0.91 | 28 MB | 0.56 | 35 (n=3) | terrain | fast-mesh 99–100%; HEC 100–100% |
| BaldEagle g08 | 14,206 | 0.91 | 42 MB | 0.80 | 68 (n=3) | terrain | fast-mesh 100–100%; HEC 99–100% |
| BaldEagle g03 | 24,718 | 1.42 | 56 MB | refused: too_many_sides | 310 (n=3) | terrain, 11 connections | fast-mesh 100–100%; HEC 98–100% |
| BaldEagle g01 | 87,039 | 4.07 | 138 MB | refused: too_many_sides | 106 (n=3) | terrain | fast-mesh 100–100%; HEC 95–100% |
| San Gabriel LBSG_503 | 122,457 | 7.00 | 217 MB | refused: too_many_sides | 125 (n=3) | no terrain | fast-mesh 97–100%; HEC 100–100% |
| Cummins2D low detail (SI) | 191,810 | 12.97 | 306 MB | refused: too_many_sides | – |  | fast-mesh 94–100% |
| San Gabriel LBSG_505 | 291,423 | 19.17 | 473 MB | refused: too_many_sides | 176 (n=1) | no terrain | fast-mesh 97–100%; HEC 100–100% |
| San Gabriel LBSG_504 | 403,801 | 44.54 | 668 MB | refused: too_many_sides | 301 (n=3) | no terrain | fast-mesh 97–100%; HEC 99–100% |
| Cummins2D 200 ft | 1,511,766 | 87.28 | 1.86 GB | refused: DisconnectedCell | 336 (n=3) | no terrain, text only | fast-mesh 82–100% |

Notes:

- **g03** (24,718 cells) has 11 SA/2D connections. Its `Ras.exe` compile (310 s) is mostly
  property-table and connection work: g02 has more cells (28,449) and compiles in 81 s.
- **Generated seeds:** the `mesh` command refuses to write a generated-seed mesh that fails
  validation (`too_many_sides`; see corpus-results). Those rows have stage times but no
  end-to-end time.
- **Cummins 1.5M generated:** seed generation completes (median shown). Meshing stops with
  `DisconnectedCell`; the time until then is shown as *failed after*.

### Stage split, stored seeds

| Area | Real cells | Seeds (generated) | Mesh (stored) | Validate | HDF write | Fixture load (not production) | Peak RAM after mesh (incl. fixture) | Mesh (generated) |
|---|---|---|---|---|---|---|---|---|
| Chippewa_2D g01 | 354 | 0 ms | 12 ms | 1 ms | 52 ms | 69 ms | 7 MB | 1 ms |
| Chippewa s6 (synthetic, region + line) | 1,201 | 2 ms | 45 ms | 3 ms | 36 ms | 9 ms | 8 MB | 44 ms |
| g06 LockHaven (g06: 3 areas, 4120 cells) | 1,955 | 3 ms | 79 ms | 5 ms | 55 ms | 7 ms | 10 MB | 77 ms |
| Davis g02 area2 (+ DS Channel) | 2,705 | 3 ms | 134 ms | 6 ms | 75 ms | 15 ms | 11 MB | 163 ms |
| BaldEagle g12 | 3,439 | 9 ms | 212 ms | 8 ms | 69 ms | 7 ms | 13 MB | 166 ms |
| Muncie g02 | 5,391 | 9 ms | 310 ms | 13 ms | 79 ms | 8 ms | 15 MB | 259 ms |
| BaldEagle g08 | 14,206 | 33 ms | 311 ms | 51 ms | 179 ms | 50 ms | 32 MB | 244 ms |
| BaldEagle g03 | 24,718 | 135 ms | 424 ms | 91 ms | 297 ms | 50 ms | 48 MB | 612 ms |
| BaldEagle g01 | 87,039 | 224 ms | 1.4 | 277 ms | 836 ms | 270 ms | 138 MB | 1.5 |
| San Gabriel LBSG_503 | 122,457 | 981 ms | 3.6 | 694 ms | 1.2 | 319 ms | 218 MB | 2.1 |
| Cummins2D low detail (SI) | 191,810 | 2.8 | 7.6 | 879 ms | 1.6 | 422 ms | 327 MB | 8.2 |
| San Gabriel LBSG_505 | 291,423 | 4.5 | 13.6 | 1.6 | 2.8 | 818 ms | 489 MB | 12.0 |
| San Gabriel LBSG_504 | 403,801 | 11.9 | 23.8 | 2.6 | 4.2 | 1.0 | 715 MB | 18.5 |
| Cummins2D 200 ft | 1,511,766 | 28.5 | 59.4 | 8.6 | 11.0 | 3.0 | 2.17 GB | failed after 11.2 |

Per-cell cost of the mesh stage, stored seeds:

| Area | Breaklines | µs per cell |
|---|---|---|
| g01 (87k) | 1 | 16 |
| San Gabriel (122k to 404k) | 1436 to 7733 | 30 to 59, rising with the breakline count |
| Cummins (192k) | about 900 | 40 |
| Cummins (1.5M) | about 900 | 39 |

The Cummins pair shows that the mesh stage scales about linearly with cells for a fixed line
set; line density adds cost. At 1.5M cells, validation takes 8.6 s, the HDF write 11 s and
seed generation 28.5 s. The v3 documentation measured seed generation at 20 s on a quieter
host.

### HEC-RAS 7.0.1 compile times, all corpus geometries

| Geometry | 2D cells written (incl. ghosts) | Median s | Runs (s) | Terrain | Contract | CPU before |
|---|---|---|---|---|---|---|
| Cummins2D 200 ft (text only) | 1,519,331 | 336 | 336, 279, 436 | no | fail: no terrain (property tables) | 97–100% |
| BaldEagle g01 | 89,879 | 106 | 122, 103, 106 | yes | fail: 1 of 3 unverified | 95–100% |
| BaldEagle g02 | 30,347 | 81 | 76, 82, 81 | yes | pass | 100–100% |
| BaldEagle g03 | 26,265 | 310 | 303, 315, 310 | yes | pass | 98–100% |
| BaldEagle g08 | 15,399 | 68 | 68, 66, 88 | yes | pass | 99–100% |
| BaldEagle g10 | 5,679 | 118 | 191, 118, 103 | yes | pass | 99–100% |
| BaldEagle g12 | 4,026 | 34 | 34, 25, 36 | yes | pass | 100–100% |
| BaldEagle g13 | 15,503 | 43 | 43, 32, 49 | yes | pass | 100–100% |
| Chippewa_2D g01 | 433 | 29 | 29, 30, 24 | yes | pass | 100–100% |
| Davis g02 (2 areas) | 2,977 | 65 | 56, 65, 89 | yes | pass | 100–100% |
| Muncie g02 | 5,765 | 35 | 33, 62, 35 | yes | pass | 100–100% |
| Weise_2D g08 (SI) | 3,073 | 25 | 28, 25, 23 | yes | fail: centre-vs-seed ULP check and land-cover attachments (known, ras701-corpus.md) | 100–100% |
| San Gabriel LBSG_501 g01 | 220,317 | 155 | 155 | no | fail: no terrain (property tables) | 100–100% |
| San Gabriel LBSG_502 g03 | 134,761 | 105 | 105 | no | fail: no terrain (property tables) | 100–100% |
| San Gabriel LBSG_503 g04 | 124,511 | 125 | 125, 115, 145 | no | fail: no terrain (property tables) | 100–100% |
| San Gabriel LBSG_504 g05 | 408,090 | 301 | 286, 301, 444 | no | fail: no terrain (property tables) | 99–100% |
| San Gabriel LBSG_505 g06 | 295,350 | 176 | 176 | no | fail: no terrain (property tables) | 100–100% |

### RAS Mapper 7.0.1 (`GeomMesh.generate`)

| Area | Cells (RAS Mapper) | Median s (n=3, warm) | Warm-up call s | fast-mesh seeds + mesh, same area | CPU before |
|---|---|---|---|---|---|
| chip | 33 | 1.86 | 10.44 | – | 95–100% |
| davis_area2 | 2705 | 15.32 | 16.89 | 166 ms (stages) | 100–100% |
| weise | 1348 | 1.53 | 7.94 | – | 96–100% |

`GeomMesh.generate` also refused g10, g12 and g06 LockHaven in under 3 s
(containment gate). No larger area could be timed through RAS Commander, so no RAS Mapper
figure exists above 2,705 cells.

## face_centric

`face-centric <input.json>` (generate and validate) and `face-centric-export <input.json> --area
"2D Area 1" --out <hdf>` (generate and write). Inputs:

- the six RAS2025 reference inputs (`examples/face_centric/ras2025`);
- the three repository examples;
- tri_square and floodplain_channel with every spacing divided by 5, 10 and 20. These synthetic
  inputs are for timing only and have no RAS2025 reference.

Medians of 3, except floodplain at spacing / 20 (one run, stopped after the first generation
because of its run time).

| Input | Cells | Generate + validate (s) | Generate + write HDF (s) | Peak RAM | CPU before |
|---|---|---|---|---|---|
| example_square_hole | 284 | 0.07 | not written: hole (DegenerateRegion) | 5 MB | 100–100% |
| example_graded_breakline | 654 | 0.10 | 0.14 | 19 MB | 98–100% |
| ras2025_tri_square | 938 | 0.06 | 0.11 | 17 MB | 94–100% |
| ras2025_cart_rotated | 952 | 0.05 | 0.14 | 19 MB | 97–100% |
| ras2025_arc_bias_curve | 1070 | 0.07 | 0.11 | 19 MB | 99–100% |
| ras2025_hole_square | 1218 | 0.13 | not written: hole (DegenerateRegion) | 8 MB | 100–100% |
| ras2025_unset_arcs | 1234 | 0.36 | 0.14 | 19 MB | 100–100% |
| example_floodplain_channel | 2122 | 0.14 | not written: hole (DegenerateRegion) | 9 MB | 94–97% |
| ras2025_channel_quad | 3308 | 0.62 | 0.78 | 22 MB | 100–100% |
| synthetic_tri_square_x5 | 23216 | 0.43 | 0.48 | 37 MB | 100–100% |
| synthetic_floodplain_x5 | 25113 | 8.92 | not written: hole (DegenerateRegion) | 29 MB | 100–100% |
| synthetic_floodplain_x10 | 78159 | 70.06 | not written: hole (DegenerateRegion) | 55 MB | 87–100% |
| synthetic_tri_square_x10 | 92482 | 1.11 | 1.59 | 89 MB | 99–100% |
| synthetic_floodplain_x20 | 268488 | 392.73 (n=1) | not run | 161 MB | 100–100% |
| synthetic_tri_square_x20 | 369682 | 5.04 | 6.34 | 297 MB | 98–100% |

- **Triangular regions scale about linearly:** tri_square takes 0.43 s at 23k cells, 1.1 s at
  92k and 5.0 s at 370k.
- **floodplain_channel grows much faster:** 8.9 s at 25k cells, 70 s at 78k and 393 s at 268k
  (roughly n^1.4 to n^1.9). It has two triangular regions with an inner boundary, a quad channel,
  a Cartesian block and a hole.
  - At 78k cells its triangular regions do not take the RAS paver path (`ras_paved_regions` 0).
    They run 60 refine passes and reject 9946 candidates. This is the likely cost, but it was
    not profiled.
  - This is a performance gap for large conceptual meshes with holes or embedded regions.
- **Meshes with a hole cannot be written:** `face-centric-export` refuses hole_square,
  square_hole and floodplain_channel with `DegenerateRegion` ("holes or disjoint parts cannot be
  written as one 2D flow area").

RAS2025 itself was not timed here. [performance-face-centric](performance-face-centric.md)
(2026-11-22) times RAS2025's headless `ras geometry generate-mesh` on the same inputs and
profiles face_centric's stages up to 2M cells.

## What these numbers do not show

- **No quiet-host figures.** All runs shared the CPU with other agents (see Host and load).
- **No like-for-like HEC-RAS meshing time.** `Ras.exe` exposes no mesh-only timing. RAS Mapper
  could only be timed on three small areas without lines.
- **fast-mesh was single-threaded** for these measurements. No parallel speedup was attempted
  or measured. (Since the 2026-11-22 performance pass, `legacy_701` uses helper threads; see the
  first section.)
