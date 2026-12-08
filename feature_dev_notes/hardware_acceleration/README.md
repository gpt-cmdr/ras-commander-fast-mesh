# Hardware Acceleration Assessment for `ras-commander-fast-mesh`

**Status:** Corrected assessment + CPU bench harness (2026-12-07). Supersedes
an earlier draft of this note, which described a `terrio-clb` `gpu` feature
that does not exist yet and overstated what GPU sizing fields do for HEC
parity.
**Decision (owner, 2026-12-07):** assessment + bench harness first; CPU
speedups before GPU; `wgpu` (iGPU-tolerant) later, implemented in
`terrio-clb` in coordination with the Terrio Acceleration thread (CLB-08).

## 1. Verdict

Keep exact `f64` Delaunay/Voronoi predicates CPU-only. That part of the
original note was right. Almost everything about the GPU side needed
correction — see §2.

Two facts set the real priority order:

1. **Profile the CPU mesher first.** GPU work can only be justified against
   a measured CPU baseline (`docs/benchmarks.md`, `examples/bench_legacy.rs`,
   and now `examples/bench_mesh.rs` for the shared topology/validator
   stages). No GPU candidate in this repo has one yet.
2. **DEM-driven sizing fields do not accelerate `legacy_701` at all.**
   HEC's legacy mesher uses base spacing + refinement regions + breaklines.
   Slope/TPI/proximity sizing is a greenfield/adaptive (`optimesh`-style)
   feature. It may be valuable product-wise, but it is not a mesh-generation
   speedup for the parity goal, and must never be sold as one.

## 2. Corrections to the earlier draft (verified 2026-12-07)

| Earlier claim | Verified reality |
|---|---|
| `terrio-clb` (`gpu`) / GPU JFA proximity | No `gpu`/`wgpu` feature or code in `terrio-clb` v0.10.0. `ops::dem`, `ops::proximity`, `ops::neighbors` are CPU (Rayon via `par.rs`). `proximity` is GDAL's two-pass sweep, not JFA. GPU is a *deferred Phase 3+ proposal* in terrio's own notes. |
| Delegate sizing to terrio GPU now | Nothing to delegate to. Terrio's active plan (P0–P2) is CPU I/O, thread control, and streaming; its GPU roadmap is kill-test gated and not started. |
| iGPU available on this host | CLB01 is VM153 on `CLB01-pve` (.101), `vga: std`, no `hostpci`. No Intel GPU device is enumerated; no Vulkan loader. CPU needs nothing: config is already `cpu: host` (i7-11700K, AVX-512 in-guest). Proxmox assessment: `H:\Backups\proxmox\working\clb01-igpu-assessment-20261207\ASSESSMENT.md`. Bench LXCs now exist instead (§5). |
| Fleet = iGPU only | Discrete cards exist: **CLB04** Quadro P2200 (not CLB08 — live records corrected this; terrio's notes updated to match 2026-12-07; CLB04 is currently offline for a pending physical move), CLB07 GTX 1660 Ti (committed to CT213), CLB03 RTX 3060 (mutually-exclusive assignment). GPU kill-tests belong on those or in a `/dev/dri` LXC, not in the CLB01 VM. |
| AVX-512 for "geometric hot loops" | `orient2d`/`incircle` are scalar latency chains with data-dependent branches; SIMD does not vectorize predicates. SIMD helps *batch* filters (bbox reject, seed containment, quality metrics) — measure before hand-writing intrinsics; LLVM auto-vectorizes simple loops already. |
| Handoff to `fast-preprocess --fast-gpu` | No GPU in fast-preprocess either; it is Rayon CPU. The mesh→preprocess handoff matters, the GPU framing does not. |

## 3. Stage-by-stage hardware fit (revised)

| Stage | Fit | Reason (short) |
|---|---|---|
| Robust predicates, Delaunay/Voronoi, clipping | CPU only | Exact `f64` adaptive precision; irregular topology; iGPU has 0 FP64. WGSL has no `f64` at all. |
| Topology build, 7.x derivation, validate | CPU, thread-partitioned | Already the case on `main` (`src/par.rs`, FxHash maps). Further wins are hash/alloc/micro work (§4), not FLOPs. |
| Seed filtering (point-in-polygon at 10⁶–10⁷ seeds) | CPU batch first; GPU candidate | Embarrassingly parallel, FP32-tolerant as a *filter* with CPU exact recheck of borderline seeds. Only matters at very large seed counts. |
| CVT/Lloyd seed relaxation (if parity needs it) | GPU JFA candidate | Classic GPU Voronoi; approximate iterations on GPU, exact final triangulation on CPU. Parity need is unproven — do not build speculatively. |
| DEM sizing fields (slope/TPI/TRI, breakline SDF, smoothing) | GPU candidate (in terrio) | FP32 raster stencils at 10⁷–10⁹ px. Adaptive/greenfield only, **not** legacy parity. Must pass terrio's Phase 0 kill-tests vs multi-core CPU on shared-bus iGPU. |
| Cell/face terrain sampling, hydraulic tables | Out of scope | That is `fast-preprocess` (already Rayon CPU), not mesh generation. |

Scale sanity: HEC meshes are typically 10k–500k cells. CPU Delaunay at that
scale is sub-second to seconds. DEM rasters are 10M–1B pixels — three orders
of magnitude more elements. That asymmetry, not FLOP counts, is why raster
work is the only serious GPU candidate in this pipeline.

## 4. CPU bench harness + what is already fast on `main`

New harness: `examples/bench_mesh.rs` — synthetic quad grids at state-plane
magnitudes timing `MeshTopology::from_cells`, `table_layout::derive`, and
`validate::validate` (best-of-3/5). It complements `bench_legacy`, which
times the full pipeline on a reference fixture.

History note (avoid double-claiming): an earlier scaffold checkout of this
repo (local commit `d7cd1cb`, never merged) measured a ~2× serial pipeline
gain at 500k cells from FxHash maps, a reused ring buffer, and alloc-free
crossing segments. **All three independently landed on `main` in stronger
form** — `src/fxhash.rs`, a stack-buffered ring in the validator, identical
alloc-free segment iteration, plus thread-partitioned validation
(`src/par.rs`) with deterministic merges. Those scaffold ratios do not
apply to `main` and are not re-claimed here.

What this PR adds on top of `main`, both in the validator only:

- `validate::scan_bucket`: an axis-aligned bounding-box reject before the
  orientation tests. Comparisons only, touching boxes still fall through,
  so no true crossing is dropped. It can drop false positives the f64
  orientation test itself reports for pairs whose boxes are disjoint
  (near-degenerate rounding cases), so "reported pairs unchanged vs the
  old binary" is *not* claimed.
- Evaluated and rejected: replacing the two `hypot` calls in
  `geom::is_convex_ccw`'s tolerance scale with `sqrt(ab2 * bc2)`. The
  squared product overflows to infinity for edges above ~1e77 (accepting
  every turn) and underflows to zero below ~1e-81, so the "few ulp"
  equivalence only holds at ordinary mesh scales. The hypot product
  stays; `geom::tests::convexity_holds_at_extreme_scales` pins both
  verdicts at 1e80 and 1e-90.

No speedup ratio is claimed for these two: on the shared CLB01 VM the same
`bench_mesh` 500k binary measured `validate` between 756 ms and 2,069 ms on
back-to-back runs (baseline 1,790 ms on its run), which swamps the effect.
Re-measure on a quiet host (or one of the bench hosts in §5) before quoting
a number. The harness exists so that measurement is one command:
`cargo run --release --example bench_mesh`.

## 5. GPU plan (deferred, gated, owned by terrio-clb)

Per owner decision, GPU raster kernels will live in **`terrio-clb`** behind
an opt-in `gpu` feature (`wgpu`/WGSL, FP32, CPU fallback mandatory),
coordinated with the Terrio Acceleration for RAS and FIM thread.
`fast-mesh` will consume them through a `SizingField`-style seam and will
not grow its own `wgpu` plumbing. Entry gates, all required before
fast-mesh depends on any of it:

1. **Hardware exposure — satisfied 2026-12-07.** Full Proxmox record:
   `H:\Backups\proxmox\working\clb01-igpu-assessment-20261207\ASSESSMENT.md`,
   `…\gpu-bench-node-pick-20261207\CLOSURE.md`,
   `…\gpu-bench-clb13-clb07-20261207\CLOSURE.md`. Summary: `cpu: host` was
   already set on VM153 (nothing to do); GVT-g mediated vGPU and SR-IOV
   are dead ends on Gen12 UHD 750; full passthrough costs a host reboot
   and darkens the host's only console — not recommended. Bench LXCs
   (Linux Vulkan, `onboot=0`, stop when idle and before Slurm GPU work):
   CLB02 CT101 `gpu-bench` (`bench@192.168.3.230`, UHD 750 `0x4c8a`),
   CLB13 CT100 `gpu-bench-clb13` (`bench@192.168.3.243`, UHD P750
   `0x4c90`), CLB07 CT100 `gpu-bench-clb07` (`bench@192.168.3.249`,
   UHD 750 + GTX 1660 Ti `0x10de:0x2182`, driver 610.43.02 userspace
   copied in-CT; CT213 untouched). Terrio Acceleration acknowledged the
   plan and recorded the API contract below in terrio's GPU evaluation
   notes.
2. **Terrio Phase 0 kill-tests pass** on UHD 750/P750 *and* a discrete
   card, against the multi-core Rayon CPU baseline, at realistic DEM
   sizes (≥10k×10k). On shared-DDR4 iGPU, low-arithmetic-intensity
   kernels (nearest warp, plain proximity) are expected to lose; only
   fused / high-intensity kernels (multi-product DEM, large-window focal,
   fused calc chains) are plausible wins.
3. **Numerical contract stated per kernel**: bitwise vs CPU, or a bounded
   ULP/epsilon with a conformance test. Sizing fields feed seed placement,
   so silent FP32 drift changes meshes; tolerance must be explicit.
4. **fast-mesh side**: sizing fields enter only as an *adaptive-mode
   input*. `legacy_701` and `face_centric` parity paths stay CPU-exact
   and GPU-free regardless of kill-test results.

What fast-mesh needs from terrio when that day comes (API wishes, recorded
by the Terrio Acceleration thread): in-memory (no file round-trip) `f32`
raster results for slope/TPI/TRI/roughness on a caller-supplied grid;
Euclidean distance-to-target-pixels (breakline SDF) with `geo_units`; a
smoothing/Lipschitz-limiting pass composable *in the same residency* as
the distance field; `max_threads`/backend selection per call; and
byte-budgeted tile streaming compatible with a caller memory cap.

## 6. Bottom line

Architecture: **exact CPU geometry core (zero GPU dependency),
thread-partitioned as today, optional terrio `wgpu` sizing fields for
adaptive mode only — after kill-tests on the bench hosts above, not
before.** Anything GPU-shaped before a measured CPU baseline loses to it
on real hardware is speculation.
