# eBFE Thread-Scaling & Peak-Memory Benchmark: fast-mesh 0.1.0 vs HEC-RAS 7.0.1 (2026-12-03)

This benchmark measures published **`ras-commander-fast-mesh 0.1.0`** (`a46d6774`, PyPI `win_amd64` wheel)
across `FAST_MESH_THREADS` = **`1, 2, 4, 6, 8`** against native **HEC-RAS 7.0.1** terrain-less geometry
preprocessing (launched through RAS Commander's `GeomPreprocessor.run_geometry_preprocessor`) on every
public FEMA eBFE / TWDB BLE corpus area `>= 100k` cells that reaches **15/15** byte-identical geometry HDF
mesh tables from stored seeds, plus `BaldEagle g01` (`87,039` cells) as a smaller reference point.

Every one of the **30 `(area, thread count)` combinations** (`180` timed runs total) was verified
**15/15 byte-identical** against HEC-RAS 7.0.1 and **cross-thread byte-deterministic** across `1–8` threads.
Both wall-clock time and peak memory (Windows kernel `PeakWorkingSetSize` for `fast-mesh` and
simultaneous `Ras.exe` process-tree peak working set for HEC-RAS 7.0.1) were recorded in one quiet-host
session.

## Headline Summary

All times are wall-clock medians of `n = 5` interleaved rounds after one discarded warm-up round.
Peak memory is reported in **GiB** (`1 GiB = 1,024 MiB = 2^30` bytes). Zero adaptive extra rounds
triggered (every `(area, threads)` IQR/median was `<= 5%`).

| Area (public label) | Provenance | Real cells | HEC-RAS 7.0.1 (1w) | HEC Peak RAM | `fast-mesh` 1T | `fast-mesh` 2T | `fast-mesh` 4T | `fast-mesh` 6T | `fast-mesh` 8T | Speedup vs HEC (1T → 8T) | Scaling vs 1T (4T / 8T) | Efficiency `T₁/(p·Tₚ)` (4T / 8T) | `fast-mesh` Peak RAM (1T → 8T) | Tables |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| BaldEagle g01 | HEC `RasExamples` `BaldEagleCrkMulti2D g01` | 87,039 | 13.99 s | 0.33 GiB | 0.727 s | 0.626 s | 0.494 s | 0.476 s | 0.482 s | 19.2× → 29.0× | 1.47× / 1.51× | 36.8% / 18.8% | 0.08 → 0.09 GiB | 15/15 |
| Texas eBFE area A | TX HUC8 `12070205` (`LBSG_505 g06`, `1207020505`) | 291,423 | 48.22 s | 0.63 GiB | 4.177 s | 3.383 s | 2.461 s | 2.187 s | 2.105 s | 11.5× → 22.9× | 1.70× / 1.98× | 42.4% / 24.8% | 0.29 → 0.34 GiB | 15/15 |
| Texas eBFE area B | TX HUC8 `12070205` (`LBSG_504 g05`, `1207020504`) | 403,801 | 70.67 s | 0.80 GiB | 6.101 s | 5.038 s | 3.661 s | 3.300 s | 3.140 s | 11.6× → 22.5× | 1.67× / 1.94× | 41.7% / 24.3% | 0.41 → 0.50 GiB | 15/15 |
| Texas eBFE area C* | TX HUC8 `12050004` (`DMF3 g01`, `DMF_3`, 1 SA/2D conn.) | 440,086 | 154.95 s | 1.03 GiB | 8.875 s | 7.357 s | 6.142 s | 5.752 s | 5.606 s | 17.5× → 27.6× | 1.44× / 1.58× | 36.1% / 19.8% | 1.19 → 1.19 GiB | 15/15 |
| Texas eBFE area D* | TX HUC8 `12050004` (`DMF2 g01`, `DMF2_Mesh`, 4 SA/2D conns.) | 460,815 | 180.18 s | 1.00 GiB | 8.240 s | 6.836 s | 5.463 s | 5.082 s | 4.992 s | 21.9× → 36.1× | 1.51× / 1.65× | 37.7% / 20.6% | 0.78 → 0.78 GiB | 15/15 |
| Cummins2D eBFE | TX HUC8 `12090301` (`Cummins2D 200 ft g01`) | 1,511,766 | 178.28 s | 1.98 GiB | 16.000 s | 12.566 s | 9.024 s | 7.991 s | 7.610 s | 11.1× → 23.4× | 1.77× / 2.10× | 44.3% / 26.3% | 1.16 → 1.37 GiB | 15/15 |

*\*Areas C (`DMF3`) and D (`DMF2`) include internal SA/2D bridge connections whose centerlines `fast-mesh 0.1.0` reads from a source HDF; running with `--hdf standalone --source-hdf <7.0.1 ref HDF>` yields **15/15** byte-identical tables (closing the text-only gap documented in [2026-11-25-trusted.md](2026-11-25-trusted.md#dmf2-and-dmf3-the-products-differ)).*

### Key Takeaways

1. **Default and recommended thread count (`min(4, logical CPUs)`):** **4 threads is typically the best balance of performance and efficiency** on hosts with 4 or more cores (use fewer threads on smaller hosts). From `0.1.1`, `fast-mesh` defaults to `min(4, logical CPUs)` when `FAST_MESH_THREADS` is unset (in `0.1.0`, unset defaulted to all logical CPUs; an explicit `FAST_MESH_THREADS` always overrides the default). This guidance is typical, not universal, and reflects measurements on this 8-core Windows host:
   - **4 threads deliver 84%–98% of 8-thread speed** across all six areas (`19.3×–33.0×` vs HEC-RAS 7.0.1, compared with `22.5×–36.1×` at 8 threads).
   - **Parallel efficiency is 36%–44% (`36.1%–44.3%`) at 4 threads** versus **19%–26% (`18.8%–26.3%`) at 8 threads**.
   - **Triangulation and HDF5 writes are serialized** (chunk precompression runs in parallel across worker threads, but triangulation and the HDF5 library writes run on one thread), limiting further speedups beyond 4 threads alongside geometry text I/O and source-HDF I/O where used.
   - **Mesh-table determinism across threads:** The 15 geometry HDF mesh tables were verified **byte-identical across `1, 2, 4, 6, 8` threads** (`30/30` combinations verified `15/15` and cross-thread deterministic; HDF5 container timestamps such as `Data Date` still vary per run).
2. **Speedup vs HEC-RAS 7.0.1:** `fast-mesh 0.1.0` is **11.1×–21.9×** faster on 1 thread, **19.3×–33.0×** faster on 4 threads, and **22.5×–36.1×** faster on 8 threads across `87k–1.51M` cells — all with **15/15 byte-identical** mesh tables.
3. **Thread scaling by area:** `Cummins2D 1.51M` reaches `2.10×` at 8T vs 1T (`44.3%` efficiency at 4T, `26.3%` at 8T), text-only `291k–404k` eBFE areas reach `1.94×–1.98×`, `--source-hdf` `440k–461k` areas reach `1.58×–1.65×`, and `BaldEagle 87k` reaches `1.53×` at 6T (`1.51×` at 8T).
4. **Peak memory:** `fast-mesh 0.1.0` uses **less peak RAM than HEC-RAS 7.0.1 on 5 of 6 areas** — notably **`1.37 GiB` vs `1.98 GiB` (`-31%`) at `1.51M` cells** and **`0.09 GiB` vs `0.33 GiB` (`-73%`) at `87k` cells** — and `1.19 GiB` vs `1.03 GiB` (`+16%`) on `DMF3` (`--source-hdf`). On text-only runs, peak memory steps up once from `1T → 2T` (`+18%–23%`, overlapped parallel pipeline buffers) and stays flat or slightly declines from `2T → 8T` (`1.43 → 1.37 GiB` on `Cummins2D`). On `--source-hdf` runs (`DMF3`, `DMF2`), peak memory is completely flat from `1T` to `8T`.
5. **HEC-RAS native thread setting (`native_worker_threads`):** Allowing `native_worker_threads=8` or `None` (default) instead of RAS Commander's default `1` reduced HEC-RAS 7.0.1 wall time by only **2.2%–3.6%** across `87k`, `404k`, and `1.51M` cells while increasing HEC-RAS peak memory by **4%–14%**.

## Like-for-Like Caveat

- In all six cases, both engines produce **byte-identical 15/15 geometry HDF mesh tables** from the same stored seeds (with `--source-hdf` supplying internal SA/2D bridge centerlines on `DMF3` and `DMF2`).
- HEC-RAS 7.0.1 runs **terrain-less** geometry preprocessing (`GeomPreprocessor.run_geometry_preprocessor`) on a staged copy with no terrain attached; it still performs work `fast-mesh` does not: `Ras.exe` process startup and project loading, processing non-mesh geometry elements (connections, boundary lines), attempting property-table checks (which report no terrain), and RAS Commander's plan-flag/HDF validation checks.
- Terrain-attached HEC-RAS geometry preprocessing also computes 2D property tables from the terrain raster and takes substantially longer; that work is outside `fast-mesh`'s scope and is not compared here.

## HEC-RAS 7.0.1 `native_worker_threads` Sensitivity Check (`n = 3`)

Measured immediately after Phase 2 in the same quiet-host session (`n = 3` runs per setting, all verified `15/15` against the Phase 1 reference HDF):

| Area | Cells | `nwt = 1` (Phase 2, `n = 5`) | `nwt = 8` (`n = 3`) | `nwt = None` / default (`n = 3`) | Wall Δ (`8w` vs `1w`) | RAM Δ (`8w` vs `1w`) |
|---|---:|---:|---:|---:|---:|---:|
| BaldEagle g01 | 87,039 | 13.99 s (`0.333 GiB`) | 13.48 s (`0.363 GiB`) | 13.53 s (`0.381 GiB`) | -3.6% | +9.0% |
| Texas eBFE area B (`LBSG_504`) | 403,801 | 70.67 s (`0.800 GiB`) | 69.09 s (`0.873 GiB`) | 69.07 s (`0.875 GiB`) | -2.2% | +9.2% |
| Cummins2D eBFE | 1,511,766 | 178.28 s (`1.981 GiB`) | 172.77 s (`2.066 GiB`) | 172.24 s (`2.067 GiB`) | -3.1% | +4.3% |

## Complete Per-Configuration Measurements (`n = 5`)

Peak memory is reported as both `MiB` (`bytes / 1024^2`) and `GiB` (`bytes / 1024^3`). `CPU mean` is the mean system-wide CPU busy percentage sampled every 20 ms during each run.

| Case | Cells | Engine / Threads | n | Median s | Min s | Max s | IQR s | vs HEC | vs 1T | Eff. | Peak MiB | Peak GiB | Host CPU mean | Tables |
|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `be_g01` | 87,039 | HEC-RAS 7.0.1 (1w) | 5 | 13.991 | 13.968 | 14.039 | 0.056 | 1.00× | — | — | 340.9 | 0.333 | 25.4% | 15/15 |
| `be_g01` | 87,039 | `fast-mesh` T=1 | 5 | 0.727 | 0.723 | 0.756 | 0.004 | 19.25× | 1.00× | 100.0% | 78.2 | 0.076 | 22.9% | 15/15 |
| `be_g01` | 87,039 | `fast-mesh` T=2 | 5 | 0.626 | 0.609 | 0.642 | 0.030 | 22.34× | 1.16× | 58.0% | 93.5 | 0.091 | 26.9% | 15/15 |
| `be_g01` | 87,039 | `fast-mesh` T=4 | 5 | 0.494 | 0.493 | 0.507 | 0.006 | 28.32× | 1.47× | 36.8% | 92.4 | 0.090 | 36.7% | 15/15 |
| `be_g01` | 87,039 | `fast-mesh` T=6 | 5 | 0.476 | 0.474 | 0.540 | 0.021 | 29.38× | 1.53× | 25.4% | 92.1 | 0.090 | 40.3% | 15/15 |
| `be_g01` | 87,039 | `fast-mesh` T=8 | 5 | 0.482 | 0.478 | 0.551 | 0.002 | 29.00× | 1.51× | 18.8% | 92.5 | 0.090 | 42.8% | 15/15 |
| `sg505_g06` | 291,423 | HEC-RAS 7.0.1 (1w) | 5 | 48.221 | 48.193 | 48.485 | 0.130 | 1.00× | — | — | 645.1 | 0.630 | 24.4% | 15/15 |
| `sg505_g06` | 291,423 | `fast-mesh` T=1 | 5 | 4.177 | 4.138 | 4.180 | 0.004 | 11.54× | 1.00× | 100.0% | 296.6 | 0.290 | 22.2% | 15/15 |
| `sg505_g06` | 291,423 | `fast-mesh` T=2 | 5 | 3.383 | 3.371 | 3.420 | 0.014 | 14.25× | 1.23× | 61.7% | 350.6 | 0.342 | 26.5% | 15/15 |
| `sg505_g06` | 291,423 | `fast-mesh` T=4 | 5 | 2.461 | 2.455 | 2.503 | 0.027 | 19.59× | 1.70× | 42.4% | 347.2 | 0.339 | 32.1% | 15/15 |
| `sg505_g06` | 291,423 | `fast-mesh` T=6 | 5 | 2.187 | 2.183 | 2.222 | 0.010 | 22.04× | 1.91× | 31.8% | 345.8 | 0.338 | 35.8% | 15/15 |
| `sg505_g06` | 291,423 | `fast-mesh` T=8 | 5 | 2.105 | 2.082 | 2.181 | 0.042 | 22.91× | 1.98× | 24.8% | 347.1 | 0.339 | 39.0% | 15/15 |
| `sg504_g05` | 403,801 | HEC-RAS 7.0.1 (1w) | 5 | 70.670 | 70.259 | 71.134 | 0.102 | 1.00× | — | — | 819.1 | 0.800 | 23.5% | 15/15 |
| `sg504_g05` | 403,801 | `fast-mesh` T=1 | 5 | 6.101 | 6.056 | 6.143 | 0.063 | 11.58× | 1.00× | 100.0% | 422.0 | 0.412 | 22.3% | 15/15 |
| `sg504_g05` | 403,801 | `fast-mesh` T=2 | 5 | 5.038 | 5.006 | 5.073 | 0.030 | 14.03× | 1.21× | 60.6% | 504.0 | 0.492 | 25.3% | 15/15 |
| `sg504_g05` | 403,801 | `fast-mesh` T=4 | 5 | 3.661 | 3.656 | 3.709 | 0.030 | 19.31× | 1.67× | 41.7% | 515.6 | 0.504 | 31.5% | 15/15 |
| `sg504_g05` | 403,801 | `fast-mesh` T=6 | 5 | 3.300 | 3.286 | 3.408 | 0.010 | 21.41× | 1.85× | 30.8% | 518.4 | 0.506 | 36.2% | 15/15 |
| `sg504_g05` | 403,801 | `fast-mesh` T=8 | 5 | 3.140 | 3.107 | 3.160 | 0.044 | 22.50× | 1.94× | 24.3% | 514.6 | 0.503 | 37.6% | 15/15 |
| `dmf3_g01`* | 440,086 | HEC-RAS 7.0.1 (1w) | 5 | 154.945 | 154.177 | 155.466 | 0.549 | 1.00× | — | — | 1,054.1 | 1.029 | 24.6% | 15/15 |
| `dmf3_g01`* | 440,086 | `fast-mesh` T=1 | 5 | 8.875 | 8.798 | 8.967 | 0.075 | 17.46× | 1.00× | 100.0% | 1,218.0 | 1.189 | 22.1% | 15/15 |
| `dmf3_g01`* | 440,086 | `fast-mesh` T=2 | 5 | 7.357 | 7.266 | 7.411 | 0.047 | 21.06× | 1.21× | 60.3% | 1,219.1 | 1.191 | 24.5% | 15/15 |
| `dmf3_g01`* | 440,086 | `fast-mesh` T=4 | 5 | 6.142 | 6.108 | 6.240 | 0.051 | 25.23× | 1.44× | 36.1% | 1,219.2 | 1.191 | 29.5% | 15/15 |
| `dmf3_g01`* | 440,086 | `fast-mesh` T=6 | 5 | 5.752 | 5.674 | 5.918 | 0.021 | 26.94× | 1.54× | 25.7% | 1,219.2 | 1.191 | 30.7% | 15/15 |
| `dmf3_g01`* | 440,086 | `fast-mesh` T=8 | 5 | 5.606 | 5.572 | 5.833 | 0.203 | 27.64× | 1.58× | 19.8% | 1,219.1 | 1.191 | 31.9% | 15/15 |
| `dmf2_g01`* | 460,815 | HEC-RAS 7.0.1 (1w) | 5 | 180.176 | 179.521 | 183.790 | 0.846 | 1.00× | — | — | 1,025.3 | 1.001 | 25.6% | 15/15 |
| `dmf2_g01`* | 460,815 | `fast-mesh` T=1 | 5 | 8.240 | 8.186 | 9.112 | 0.014 | 21.87× | 1.00× | 100.0% | 796.0 | 0.777 | 22.6% | 15/15 |
| `dmf2_g01`* | 460,815 | `fast-mesh` T=2 | 5 | 6.836 | 6.640 | 7.020 | 0.319 | 26.36× | 1.21× | 60.3% | 796.8 | 0.778 | 27.6% | 15/15 |
| `dmf2_g01`* | 460,815 | `fast-mesh` T=4 | 5 | 5.463 | 5.333 | 5.638 | 0.102 | 32.98× | 1.51× | 37.7% | 797.2 | 0.778 | 30.8% | 15/15 |
| `dmf2_g01`* | 460,815 | `fast-mesh` T=6 | 5 | 5.082 | 5.060 | 5.112 | 0.005 | 35.45× | 1.62× | 27.0% | 797.4 | 0.779 | 32.3% | 15/15 |
| `dmf2_g01`* | 460,815 | `fast-mesh` T=8 | 5 | 4.992 | 4.906 | 5.180 | 0.138 | 36.10× | 1.65× | 20.6% | 797.3 | 0.779 | 32.8% | 15/15 |
| `cummins_g01` | 1,511,766 | HEC-RAS 7.0.1 (1w) | 5 | 178.279 | 176.925 | 179.089 | 1.116 | 1.00× | — | — | 2,028.4 | 1.981 | 24.6% | 15/15 |
| `cummins_g01` | 1,511,766 | `fast-mesh` T=1 | 5 | 16.000 | 15.924 | 16.494 | 0.201 | 11.14× | 1.00× | 100.0% | 1,191.9 | 1.164 | 22.2% | 15/15 |
| `cummins_g01` | 1,511,766 | `fast-mesh` T=2 | 5 | 12.566 | 12.529 | 12.886 | 0.014 | 14.19× | 1.27× | 63.7% | 1,462.8 | 1.429 | 25.6% | 15/15 |
| `cummins_g01` | 1,511,766 | `fast-mesh` T=4 | 5 | 9.024 | 8.997 | 9.053 | 0.006 | 19.76× | 1.77× | 44.3% | 1,430.3 | 1.397 | 34.2% | 15/15 |
| `cummins_g01` | 1,511,766 | `fast-mesh` T=6 | 5 | 7.991 | 7.915 | 8.107 | 0.021 | 22.31× | 2.00× | 33.4% | 1,413.0 | 1.380 | 37.9% | 15/15 |
| `cummins_g01` | 1,511,766 | `fast-mesh` T=8 | 5 | 7.610 | 7.547 | 7.697 | 0.117 | 23.43× | 2.10× | 26.3% | 1,404.7 | 1.372 | 38.3% | 15/15 |

## Protocol, Host, and Provenance

- **Host:** Quiet performance workstation `CLB-04` (Windows 11 Pro 10.0.26300, Intel Xeon W-1370P @ 3.60 GHz, 8 cores / 8 logical CPUs, 24 GiB RAM, dedicated 600 GB virtio-SCSI NVMe volume `B:\Bench`, High Performance power plan, Defender real-time on with `B:\Bench` path exclusion).
- **Quiet-host window:** Entered via `Enter-QuietHost.ps1` as `SYSTEM` (`quiet-enter-20261204T005804Z.json`, 60/60 background tasks disabled, 3/3 services stopped) and hypervisor CPU governor pinned to `8× performance/performance`. Restored cleanly at window end (`8× powersave/balance_performance`, `quiet-exit-20261204T025656Z.json`, 60/60 tasks and 3/3 services restored).
- **Session timestamps:** `2026-12-04T01:00:55Z` to `2026-12-04T02:47:54Z` (single uninterrupted session, interactive console Session 1). Median pre-run host CPU load across all six cases was `5.4%–8.9%` (desktop idle baseline).
- **Binaries & software:**
  - `ras-commander-fast-mesh 0.1.0` (`a46d6774b07d75d0dd06e66291ca21e35494f8fc`, published PyPI `win_amd64` wheel), executable SHA-256 `0c7cef2ff75cdefc8b43bdaac60946a14e120c21bbc7d69db739117b2777ce84`.
  - HEC-RAS 7.0.1 `Ras.exe` (SHA-256 `ce2ca395c68c4ee17387376ea3a7152c24db483488dced4eb96a59e85fd72985`), driven exclusively through `ras-commander 0.125.1` (`GeomPreprocessor.run_geometry_preprocessor`).
  - Python 3.12, `psutil 7.2.2`, `h5py 3.16.0`, `numpy 2.5.5`.
- **Memory measurement:**
  - `fast-mesh`: Windows kernel `PeakWorkingSetSize` (`psutil.Process.memory_info().peak_wset` / `GetProcessMemoryInfo`), sampled every 20 ms until process exit.
  - HEC-RAS 7.0.1: simultaneous process-tree working set summed across `Ras.exe` and all spawned child processes every 20 ms from launch until `run_geometry_preprocessor` returned (confirmed equal to peak tree RSS across every run).
- **Order & verification:** Round 0 warmed OS caches and generated the HEC-RAS 7.0.1 reference HDF per area (discarded from timed medians). Rounds `1–5` interleaved all six areas and rotated thread order `1, 2, 4, 6, 8` each round (`(rnd - 1) mod 5`). Every run staged a fresh copy outside the timer and hashed all 15 per-area geometry HDF mesh tables (`shape`, `dtype`, SHA-256) against the HEC-RAS 7.0.1 reference and across thread counts.
- **Excluded corpus areas (`>= 100k` cells):** `sg503_g04` (`13/15` documented stored-seed residual), `sg501_g01` (unstable HEC reference), `dmf4_g01` (refused by `--profile hec701-exact` due to 3 empty breaklines), and private/non-eBFE models.
- **Input geometry text SHA-256:**
  - `be_g01`: `a6790d0f1867a9f994c2c8e5f8eac0c053d0afc34343ffa1d3f4651a6572eb58`
  - `sg505_g06`: `08b0e1d029a51e4afb9117812d6000dc9eb56a11be09855aeacf1de7e21d8e8a`
  - `sg504_g05`: `e5c31260dd19657110dafebd8d1f545c6492b75a66a69a93d2b718c5c8b53db5`
  - `dmf3_g01`: `89c8e3766a14d7e71270845c70d454fd4f9b6d35f951bac5e57909b8723c90db`
  - `dmf2_g01`: `6fa34b65c23bc17fe111fe9600c178f20cbd02d393ed5e0dc242ed3d871dd5fe`
  - `cummins_g01`: `94689079938cd842cc4ed10416735d56a9479f4f758176e22d076790e29f2d53`
