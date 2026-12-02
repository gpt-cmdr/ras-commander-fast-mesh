# fast-mesh product roadmap: mesher profiles

fast-mesh offers two kinds of mesher, clearly labelled so nobody mistakes one for the other.

1. **Official-equivalent profiles.** They reproduce a specific HEC release's mesher. The
   `exact` profiles are byte-identical; the `fast` profiles keep the same mesh type and
   quality targets without byte identity.
2. **RAS Commander profiles.** These are better meshes for HEC-RAS 7.x. They are not
   equivalent to any HEC output. They use what RAS2025 improved, chiefly breakline
   enforcement, and they never emit a mesh that still needs fixing.

[roadmap.md](roadmap.md) keeps the milestone history.
[known-gaps.md](known-gaps.md) remains the register of open gaps.

## Profiles

| Profile | Label | Mesh type | Output contract | Status |
|---|---|---|---|---|
| `hec701-exact` | Official equivalent: HEC-RAS 7.0.1 | 7.0.1 seed grid / Voronoi | Byte-identical HDF tables and numbering to HEC-RAS 7.0.1 or RAS Mapper 7.0.1 | Implemented (`legacy_701`); performance pass in review (#96) |
| `ras2025-exact` | Official equivalent: RAS2025 (build 0.1.0.5048) | RAS2025 face-centric | Byte-identical to RAS2025 on the qualified controls | Implemented (`face_centric`); performance phases 1–3 in progress |
| `hec701-fast` | Fast, 7.0.1 type (not official-equivalent) | 7.0.1 seed grid / Voronoi | Same seeds, controls and quality targets; valid topology; HEC-RAS 7.0.1 imports and computes it; not byte-identical | Planned (phase 1) |
| `ras2025-fast` | Fast, RAS2025 type (not official-equivalent) | RAS2025 face-centric | Same controls and quality targets; valid topology; not byte-identical | Planned (phase 1) |
| `rascmdr-7x` | RAS Commander mesher for HEC-RAS 7.x | Hybrid (see phase 3) | Exported as 7.x geometry HDF that HEC-RAS 7.0.1 accepts; breaklines enforced; no repair needed; quality bounds met | Research (phase 2) |

Rules for every profile:
- `exact` stays the default for the official-equivalent mesh types. No other profile may be
  presented as matching HEC.
- Every run writes its profile, label and `official_equivalent: true|false` to the manifest.
  The CLI and Python API print the label. Whether to also mark the HDF itself is open: HEC-RAS
  must ignore any such attribute, so it needs testing before adoption.
- Each profile has its own acceptance gate (below). Speed claims for `fast` profiles are
  measured against the `exact` profile of the same type on the same corpus.

## Phase 0: finish the official-equivalent meshers (now)

| Item | State |
|---|---|
| #96 `legacy_701` performance (1.5–2.2x, byte-identical) | Neon review fixes being verified; Neon re-check before merge |
| RAS2025 performance phases 1–3 | In progress; target 2–3x with the default recipe, exact |
| Exact-path ceiling for 7.0.1: can HEC's TIN tie-breaking and numbering be computed without serial replay? | Research on `mesh_tin.rs` ordering; decides whether exact 7.0.1 can go beyond ~3–5x |
| Add-only repair rounds resume from a saved TIN state | Covered by the same research |
| Remaining exact levers: hash inputs once, layout once, in-memory HDF verify, parallel chunk compression, parallel per-cell/per-face stages, allocation reduction | After #96 |
| Known gaps: LBSG_503 line point, holes through `Ras.exe` (keyhole authoring in RAS Commander), multi-part perimeters | [known-gaps.md](known-gaps.md) |
| #97 Douglas-Peucker perimeter tier | Held on the CLB terrio fork |

Exit criteria: both `exact` profiles are merged, qualified on the corpus, and benchmarked, with
their speed-ups and ceilings recorded in `docs/benchmarks.md`.

## Phase 1: fast profiles

Approach:
- Reuse the exact pipeline's inputs and controls (seed generation, refinement, breakline seeds,
  perimeter, short-face rules).
- Use a parallel, robust triangulator (for example `spade` bulk load or a parallel
  divide-and-conquer) instead of HEC's serial insertion replay.
- Use plain IEEE `f64` with robust predicates, with none of the x87 or .NET `Math.Pow` emulation.
- Run every per-cell and per-face stage in parallel.
- Use a canonical numbering that depends only on the inputs, not on thread count. A run must be
  reproducible on its own terms.

Acceptance gate:
- The validator passes (topology, orientation, facepoint fans, perimeter, minimum face length).
- HEC-RAS 7.0.1 imports the geometry and completes a compute on the corpus projects.
- Quality matches or beats the exact profile of the same type: the distributions of cell count,
  area, face length and aspect ratio, compared per area.
- Hydraulic comparison against the exact mesh on qualifying projects: maximum WSE and depth
  differences reported, not hidden.
- Speed target: 10x or more over the exact profile on Cummins-scale meshes.

## Phase 2: research — where 7.x meshing falls short and how RAS2025 fixed it

Goal: measure, with figures and maps, how HEC-RAS 7.0.1 and RAS2025 differ on the same
inputs. The comparison covers:
- breakline enforcement;
- small and inefficient cells;
- cells that need repair.

Metrics, computed per breakline and per area:

| Metric | Definition |
|---|---|
| Breakline conformity | Share of breakline length within tolerance of a mesh face; Hausdorff distance from breakline to nearest face chain |
| Straddling cells | Cells whose interior the breakline crosses (flow can leak across the line) |
| Face alignment | Angle between breakline and the faces that represent it |
| Small cells | Cells below a fraction of the local target area, as a count and a share |
| Inefficient cells | Aspect ratio, non-orthogonality (centre-to-centre line vs face normal), many-sided cells, cells whose centre lies outside the cell |
| Repair burden | Repair rounds and changes needed before HEC-RAS accepts the mesh |

Deliverable: a research report with side-by-side maps of each case (7.0.1 vs RAS2025),
zoomed breakline panels, metric tables and histograms, and a ranked list of RAS2025
techniques worth adopting for 7.x export.

## Phase 3: `rascmdr-7x`, a better 7.x mesher

Requirements, final scope set by phase 2:
- **Breakline enforcement.** Breaklines become face chains, as in RAS2025. A breakline never
  crosses a cell interior.
- **Fewer small cells.** Short faces and slivers are avoided during construction instead of
  being collapsed afterwards.
- **Fewer inefficient cells.** Aspect-ratio, orthogonality and side-count bounds are applied
  while meshing.
- **Fixes inline.** The mesher never returns a mesh that needs a repair pass. Anything
  `--repair` would change is prevented during construction.
- **7.x compatible.** The export is the shared 7.x geometry HDF. HEC-RAS 7.0.1 preprocesses and
  computes it without errors.

Acceptance gate:
- Every phase-2 metric is at least as good as both official meshes on the corpus.
- HEC-RAS 7.0.1 completes geometry preprocessing and a compute with zero mesh errors.
- Hydraulic results are compared with the official meshes, with the differences explained.

## Decisions

- **Repository name** (decided 2026-12-02): the GitHub repository is `gpt-cmdr/ras-commander-fast-mesh`, matching the
  crate, wheel and CLI name. It was `gpt-cmdr/fast-mesh` from 2026-11-23; GitHub redirects the
  old URLs.
- **CLI shape** (decided 2026-11-23): one `--profile <name>` flag, using the profile names in the
  table above. The `exact` profiles stay the default for their mesh type.

## Open decisions

- Whether `rascmdr-7x` also gets a RAS2025-native export.
