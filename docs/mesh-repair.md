# Mesh repair (`mesh --repair`)

Status 2026-11-21. This page:
- specifies the opt-in repair stage of `ras-commander-fast-mesh mesh`;
- inventories every repair routine in RAS Commander and gives each one's port status;
- records the decision parity with RAS Commander and the HEC-RAS 7.0.1 acceptance.

The inventory was taken from RAS Commander `main` at `e0b1e78` (PyPI 0.124.0). Two of its open
pull requests are covered:
- gpt-cmdr/ras-commander#809 (bounded seed removal for `FacePerimeterConnectionError`), because
  RAS Commander's eBFE runs used it;
- #882 (`allow_boundary_connections`), used for one qualification run.

## Usage

```text
ras-commander-fast-mesh mesh <project.g##> (--out-dir <dir> | --out-geom <x.g##> | --dry-run)
    --repair [--repair-max-iterations <n>] [--repair-seed-budget <n>]
    [--repair-midpoint-rounds <n>] [--repair-polygon-budget <n>]
    [--numbering rasexe|rasmapper] [other mesh options]
```

- Without `--repair` nothing changes. The area is meshed once, and the validation gate refuses
  to write on errors (exit 1 with `--force`, otherwise exit 2).
- With `--repair`, each `legacy_701` area goes through the repair rounds below. The repaired
  mesh still passes the same validation gate, so `--repair` never writes a mesh the gate would
  refuse.
- The text gets the final RAS Mapper mesh's cell centres, each rounded once to the
  16-character field, as `GeomMesh.generate` writes them (`_patch_text_seeds` of `Cells Center
  Coordinate`). The mesh written is the one `Ras.exe` compiles from that text, or with
  `--numbering rasmapper` RAS Mapper's in-memory mesh itself, as `generate` saves it. If the
  perimeter changed, it also gets the repaired
  `Storage Area Surface Line`, and the HDF gets the matching `Perimeter` and polygon rows. If
  the ratio was raised, both get the new `2D Face Min Length Ratio`.
- `face_centric` areas report `"applicable": false`. They have no seeds. The defects this
  stage targets (cells above 8 faces, cells that cannot reach the perimeter) are removed by
  face_centric's own cleanup stage.

Defaults:
- 8 iterations (`GeomMesh.generate`'s `max_iterations`);
- 5 midpoint rounds (`MAX_MIDPOINT_ATTEMPTS`);
- a cumulative budget of 64 identified-seed removals (`native_seed_removal_budget` in
  RAS Commander's eBFE runs). `--repair-seed-budget 0` turns this rule off;
- a budget of 32 cell-polygon removals (`--repair-polygon-budget`, default 32, which is
  `plan_compiled_polygon_seed_removal`'s maximum; values above 32 are rejected).
  This rule is RAS Commander's separate post-compile step, not part of `GeomMesh.generate`.
  Keep the default for production meshing: it matches RAS Commander's full repair (generate,
  then the post-compile polygon step), as on the Cummins2D low-detail build.
  Use `--repair-polygon-budget 0` only to reproduce a mesh that RAS Commander made with
  `GeomMesh.generate` alone, without the post-compile step (for example the San Gabriel
  LBSG references; with the default, LBSG_505 gets one extra polygon removal). 0 turns the
  rule off.

Code: `src/pipeline/repair.rs`. Tests: the unit tests there, `tests/pipeline_repair.rs` and
`repair-compare` (below).

## The repair rounds

Each round meshes the current seeds and perimeter at the current ratio. The decisions use RAS
Mapper's double-precision arithmetic (`TargetHost::RasMapper`), because RAS Commander makes them
on RAS Mapper's mesher. The first matching rule is applied, in RAS Commander's order:

| Mesher result | HEC-RAS `MeshStatus` | Action | Fix tag (RAS Commander's) |
|---|---|---|---|
| no cell above 8 faces, every cell polygon simple | `Complete` | stop | – |
| `DuplicatePoints { seeds }`: HEC's TIN rejects seeds within the filter tolerance of an earlier point (`mesh_tin::hec_duplicates`, every one in index order; the bad indexes RAS Mapper reports) | `DuplicatePoints` | drop those seeds in one round, keeping the order | `DuplicatePoints:bad-index-removal(-n pts)` |
| `DuplicateSeed` (exact repeats, found before the TIN) | `DuplicatePoints` | drop every exact repeat; the first occurrence is kept | `DuplicatePoints:dedupe(-n pts,tol=0)` |
| `SeedOutsidePerimeter` | `PointsOutsidePerimeter` | drop every seed the mesher's ring test puts outside | `PointsOutsidePerimeter:seed-removal(-n pts)` |
| `DisconnectedCell`, `PinchedCell` (and v5's `FacePerimeterConnection { cells }`) | `FacePerimeterConnectionError` | drop the named cells' seeds, within the budget | `FacePerimeterConnectionError:native-seed-removal(-n pts)` |
| `EmptyCell` | `CellMinFaceError` | drop that cell's seed, within the budget | `CellMinFaceError:native-seed-removal(-1pts)` |
| a cell above 8 faces | `MaxFacesPerCellExceeded` | add face midpoints (below), up to 5 rounds | `MaxFaces:midpoints(+n pts)`, `MaxFaces:perimeter-inset(k)` |
| `PerimeterSelfIntersection`, `DegeneratePerimeter`, `InconsistentClipping`, `PerimeterNotCrossed` | `PerimeterPolygonError` | drop near-duplicate perimeter vertices | `Perim:remove(-n pts)` |
| none of the above applies (midpoint rounds used up, no near-duplicate vertex, any other error) | – | raise the ratio to the next ladder value | `Ratio:a->b` |
| ladder exhausted | – | stop; the result goes to the validation gate | – |
| complete, but some cells' polygons are not simple | (post-compile `no_polygon`; RAS Commander's separate `GeomMeshRepair` step) | drop those cells' seeds, within the polygon budget (`--repair-polygon-budget`, default 32; 0 = `generate` alone) | `CompiledPolygon:seed-removal(-n pts)` |

- When the decisions are complete and `Ras.exe` builds the area in x87 arithmetic (5500 cells
  or fewer), the final mesh is built once more for `Ras.exe`. The geometry is identical; only
  the numbering can differ.
- Generated seeds (`--seeds generated`) first lose every seed that is not strictly inside the
  perimeter, as `GeomMesh.generate` does for RAS Mapper's seeds
  (`removed_n_outside_or_boundary_seeds`). Stored seeds are used as given.

### MaxFaces midpoints (`GeomMesh._autofix_max_faces`)

HEC-RAS rejects any cell with more than 8 faces (`ValidateNumFacesPerCell`):
- Cells are visited in index order (cell *i* is seed *i*).
- A cell's eligible faces are its straight faces, the ones without intermediate points
  (two or fewer points on the face). Perimeter faces are not excluded.
- The eligible faces are sorted by facepoint-to-facepoint length, longest first. The sort is
  stable, so equal lengths keep the cell's face order (HEC-RAS 7.0.1's `Cells Face and
  Orientation Info` order).
- The midpoints of the first two faces not yet used are taken. A face shared by two such cells
  is used once.
- A midpoint closer to the perimeter than 0.01 × its face length is moved to that distance
  along the inward normal of its nearest perimeter segment (`PERIMETER_MIDPOINT_INSET_RATIO`;
  the first segment wins a tie). One that would still be outside is dropped and counted.
- Midpoints are kept unrounded between rounds, as RAS Commander keeps them in RAS Mapper's
  point lists. Generated seeds reach the rounds unrounded too. The text is written once, from the
  final RAS Mapper mesh's cell centres (see Usage). Rounding every round to the text instead
  moved the midpoints by up to 1e-7 from RAS Commander's.
- A midpoint that equals an existing seed exactly is skipped and counted (`already_present`).
  RAS Commander has no such check.
- The new seeds are appended after the existing ones.

### Ratio escalation (`generate`'s `Ratio:a->b` tier)

The ratios tried are the area's `2D Face Min Length Ratio` (text, default 0.05), then the
values of RAS Commander's `_RATIO_LADDER` (0.05, 0.10, 0.15, 0.25) above it. When no specific
fix applies, the next ratio is used and the round is spent, as in `generate`.

The final ratio is written to the text key and the HDF `Attributes` row, because HEC-RAS must
compile the area with the ratio its mesh was built with. `generate` persists it the same way,
through `set_2d_flow_area_settings`.

### Identified-seed removal (PR #809, `GeomMeshRepair.plan_native_seed_removal`)

`FacePerimeterConnectionError`) with bad indexes, the cells whose faces
cannot be joined to the perimeter. facepoint construction collects three kinds of cell:
- a cell whose facepoint chain does not reach the perimeter;
- both cells of every face at a perimeter facepoint that does not have exactly 3 faces;
- a cell whose perimeter faces repeat a perimeter vertex. Its clipped region has fallen into
  pieces.

RAS Commander removes the seed of each named cell after an identity check (cell point within
1e-6 of the seed). Cell *i* is seed *i* in fast-mesh, so the check always holds.
- **Without HEC's face replay** (main before legacy_701 v5), the mesher reported these
  cells as `DisconnectedCell` or `PinchedCell`, and a cell without faces (`CellMinFaceError`)
  as `EmptyCell`. It stopped at the first one, so one seed was removed per round.
- **Since legacy_701 v5** (merged), the mesher replays HEC's face construction and returns
  HEC's own verdict with HEC's cell list: `FacePerimeterConnection { cells }`, `CellAreaTotal`,
  `DisconnectedGraphs`. The repair maps them:
  - `FacePerimeterConnection` removes every named cell at once, as RAS Commander does;
  - `CellAreaTotal` and `DisconnectedGraphs` have no RAS Commander seed rule, so they escalate
    the ratio;
  - repair meshes there run with `hec_face_checks`, so the final mesh passes HEC's checks.

The evidence records the index basis (`input_seed_order_for_iteration`), the cumulative count
and the remaining budget, as #809 does.

### Cell-polygon removal (`GeomMeshRepair.plan_compiled_polygon_seed_removal`)

RAS Commander builds each compiled cell's polygon from its face polylines
(`HdfMesh.diagnose_mesh_cell_polygons`). It then removes the seeds of cells reported as
`no_polygon` and recompiles. HEC-RAS accepts such cells, but no valid polygon exists for them:
- two of the cell's own faces cross;
- or a face's intermediate breakline points double back across the next face.

fast-mesh applies the rule once `generate`'s tiers are complete:
- each cell's ring of face polylines is tested for simplicity, with exact predicates;
- the seeds of non-simple cells are dropped, and the area is remeshed;
- these rounds extend the iteration allowance, because RAS Commander runs this rule after
  `generate`.

This rule also resolves the validator's `face_crossing` errors. The validator skips faces that
share a facepoint, so it misses the doubled-back case.

### Perimeter near-duplicates (`GeomMesh._autofix_perimeter`, `GeomStorage.plan_2d_flow_area_perimeter`)

A vertex within 1e-6 (project units) of the last kept vertex is dropped, and then trailing
vertices within 1e-6 of the first one. RAS Commander calls RAS Mapper's
`ConsecutiveNearbyPointsIndices(1e-6)`, whose exact pairing is not documented. fast-mesh
therefore uses the rule of RAS Commander's own `plan_2d_flow_area_perimeter`: the first vertex
of a pair is kept.

The repaired ring is written to the text (16-character fields) and the HDF. Each repair records
the removed vertices, the maximum vertex displacement and the area change. RAS Commander instead
writes the perimeter, recompiles with `Ras.exe` and regenerates the seeds. fast-mesh keeps the
seeds, remeshes, and never runs HEC-RAS.

## Run manifest

`fast-mesh-run-manifest/v1` gains optional members only. A reader that ignores them sees the
manifest it saw before.

- Top level: `"repair": {"enabled": false}`, or `{"enabled": true, "schema":
  "fast-mesh-repair/v1", "options": {...}}`.
- `hdf.projection` (see [Standalone projection](#standalone-projection)).
- Per area, `areas[i].repair`. The example below is abridged from the eBFE Cummins2D 1 m run;
  every value shown is from that run:

```json
{
  "schema": "fast-mesh-repair/v1",
  "applicable": true,
  "options": {"max_iterations": 8, "max_midpoint_rounds": 5, "seed_removal_budget": 64,
              "polygon_removal_budget": 32, "remove_boundary_seeds": true,
              "max_faces_per_cell": 8, "perimeter_midpoint_inset_ratio": 0.01,
              "perimeter_near_duplicate_tol": 1e-6, "decision_host": "RasMapper"},
  "seed_source": "stored",
  "seed_count_before": 1511693, "seed_count_after": 1511766,
  "seeds_added": 74, "seeds_removed": 1,
  "iterations": 3,
  "fixes_applied": ["FacePerimeterConnectionError:native-seed-removal(-1pts)",
                    "MaxFaces:midpoints(+74pts)"],
  "final_state": "Complete", "complete": true, "stopped": null,
  "perimeter_changed": false, "perimeter_repairs": [],
  "min_face_length_ratio": {"start": 0.05, "final": 0.05, "changed": false,
                            "ladder": [0.05, 0.1, 0.15, 0.25]},
  "decisions": [
    {"iteration": 1, "state": "FacePerimeterConnectionError",
     "mesher_error": "DisconnectedCell { cell: 1396035, loops: 2 }",
     "action": "identified_seed_removal", "method": "native_identified_generated_seed_removal",
     "index_basis": "input_seed_order_for_iteration",
     "removed_points": [{"generated_point_index": 1396035, "x": 3418929.29414577, "y": 9889653.2383537}],
     "seed_count_before": 1511693, "seed_count_after": 1511692,
     "cumulative_removed": 1, "remaining_budget": 63},
    {"iteration": 2, "state": "MaxFacesPerCellExceeded", "action": "max_faces_midpoints",
     "cells_over_limit": 37, "midpoint_round": 1, "inset": 0, "discarded_outside": 0,
     "already_present": 0, "seed_count_before": 1511692, "seed_count_after": 1511766,
     "added_points": [{"cell": 54865, "face": 115844, "face_length": 237.0733442083001,
                       "x": 3158029.29414577, "y": 10122234.7016816, "moved_inside": false},
                      "... 73 more"]}
  ]
}
```

Other decision kinds:
- `ratio_escalation` records `min_face_length_ratio_before` and `min_face_length_ratio_after`.
- `cell_polygon_seed_removal` records each removed seed with `reason_code: "no_polygon"` and its
  `face_count`.

An area without `--repair` gets `{"schema": "fast-mesh-repair/v1", "enabled": false}`. A
`face_centric` area gets `{"schema": "fast-mesh-repair/v1", "applicable": false, "reason":
"..."}`.

## Standalone projection

A standalone geometry HDF now carries the root `Projection` attribute when the source declares
one. The first source found is used:
1. the source geometry HDF's `Projection`, when a source HDF exists but `--hdf standalone` was
   given;
2. the project's `<stem>.rasmap` `<RASProjectionFilename Filename="…">`, read as WKT. A relative
   path is resolved from the `.rasmap` folder.

If the `.rasmap` names a file that is missing or is not WKT, the manifest gets a warning and no
attribute is written. HEC-RAS opens such projects; HEC's own Chippewa_2D example names a
projection file it does not ship. The written attribute is read back and compared before the
output is published.

The manifest's `hdf.projection` records:
- whether the attribute was written;
- its source: `source_hdf`, `rasmap`, or `source_hdf_copy` in replace mode, which keeps the
  source's attribute;
- the file it came from (in replace mode, the source geometry HDF), its SHA-256 and the WKT name.

Code: `src/pipeline/projection.rs`.

**HEC-RAS 7.0.1 re-derives `Projection` when it preprocesses.** Observed:
- San Gabriel (standalone, no terrain): fast-mesh wrote the project's 583-character WKT, and
  HEC-RAS left the file with no attribute.
- BaldEagle (replace mode, the source HDF has none): HEC-RAS wrote its own 550-character WKT.
- Cummins (replace mode, the source has one): HEC-RAS kept it.

fast-mesh's attribute therefore serves readers of the written file before HEC-RAS preprocesses
it, for example RAS Mapper or ras2cng. RAS Commander's completion check reports the San Gabriel
change as `GEOMETRY_INPUT_CHANGED: /@Projection`.

## Inventory of RAS Commander repairs

"Port" gives fast-mesh's status for each routine. A routine that calls RAS Mapper is ported
by reading the same decision from fast-mesh's own mesher.

| RAS Commander routine | Inputs → decision rule | Limits | Evidence | HEC-RAS error | Port |
|---|---|---|---|---|---|
| `GeomMesh.generate` fix loop (`GeomMesh.py` 5927–6734) | mesh; first matching state rule (table above) | `max_iterations` 8 | `MeshResult.fixes_applied` | all below | **ported**: rule order, tags, bounds |
| pre-mesh containment gate `_audit_domain_containment_hdf` | breaklines and SA/2D structures must lie inside the one-cell inward buffer | – | `domain_containment` | – (a RAS Commander policy) | **not ported**: it refuses rather than repairs (see the findings) |
| outside/boundary seed filter (`generate`, 6297–6308) | RAS Mapper seeds; drop seeds not strictly inside | – | `removed_n_outside_or_boundary_seeds` | `PointsOutsidePerimeter` | **ported** (generated seeds) |
| `_dedupe_seed_points` and bad-index removal | grid bucketing at a tolerance ladder from `max(cell·1e-8, 1e-6)` to `max(cell·1e-4, 1e-2)` | the ladder index never resets | `DuplicatePoints:…` | `DuplicatePoints` | **partly**: exact duplicates only (fast-mesh's mesher rejects only exact ones) |
| `_seed_indexes_outside_perimeter` | `covers` fallback when RAS Mapper reports no bad indexes | – | `PointsOutsidePerimeter:seed-removal` | `PointsOutsidePerimeter` | **ported** with the mesher's ring test |
| `_autofix_max_faces` + `_inset_perimeter_midpoint` | above | 2 per cell, 5 rounds | `MaxFaces:midpoints`, `perimeter-inset` | `MaxFacesPerCellExceeded` | **ported**; adds text rounding and the exact-repeat skip |
| ratio escalation | `min_face_length_ratio` → 0.05, 0.10, 0.15, 0.25 | the ladder | `Ratio:a->b` | any state without a specific fix | **ported**; the ratio is persisted |
| PR #809 `native_seed_removal_budget` | cells RAS Mapper reports as bad indexes, identity-checked | cumulative budget | `MeshResult.native_seed_repairs` | `FacePerimeterConnectionError`, `CellMinFaceError` | **ported** (on main, one per round; on v5, all at once) |
| `generate_computation_points(repair_generated_points=True)` + `plan_native_seed_removal` | bootstrap preview without breaklines; identified-seed removal | 5 removals | `Bootstrap:native-generated-seed-removal` | as above | **covered** by the same rule on the real mesh; fast-mesh generates its own seeds |
| `plan_compiled_polygon_seed_removal` (with `diagnose_mesh_cell_polygons`) | compiled cells with `no_polygon` / `multiple_polygons` | 32 | `ras-compiled-polygon-seed-repair/v1` | none (HEC-RAS accepts the cells) | **ported** as the cell-polygon rule |
| `_autofix_perimeter` → `apply_perimeter_repair` (persisted, ~1991, 2119–2198) | `ConsecutiveNearbyPointsIndices(1e-6)`; write the text, recompile with `Ras.exe`, regenerate the seeds | iteration bound | `perimeter_repairs` (hashes, displacement, area change, backup) | `FacePerimeterConnectionError`, `PerimeterPolygonError` | **ported**, without `Ras.exe` or reseeding |
| Douglas-Peucker tier (`_localized_douglas_peucker`, `_douglas_peucker_polygon`) | simplify the perimeter near error zones; tolerance 0.1–0.5 × cell | iteration bound | `DP:local`, `DP:global` | last resort | **not ported**: it moves the authored perimeter by up to half a cell; the repair stops instead |
| Tier 0 `_remove_short_perimeter_segments` | diagnostic only | – | log warning | – | not needed (changes nothing) |
| robustness screening `_screen_mesh_robustness` | 3 constraint modes × up to 4 ratios; midpoints inside a 0.5 ft / 0.1524 m buffer | `max_iterations`+1 rounds, 50 % growth | `robustness_screening` | `MaxFacesPerCellExceeded` under other settings | **not ported**: it screens settings HEC-RAS does not use |
| supplied-seed repair `plan/apply/validate_computation_point_repair` (`_seed_repair.py`) | MaxFaces at ratios 0.0025/0.05/0.1 (midpoints rounded to 3 decimals), then nearest-vertex perimeter removal | 7 repairs, 6 perimeter rounds, 0.1 % seed and area loss | `ras-computation-point-repair/v1` | `MaxFacesPerCellExceeded`, `FacePerimeterConnectionError` | **not ported** (a cookie-cutting workflow); it shares the MaxFaces rule |
| `GeomMeshRepair.plan/apply_refinement_support` | a support lattice inside sliver regions (`representative_point`, buffer) | 8192 points, attempt ≤ 2 | `interior_anchored_refinement_support_grid` | under-resolved refinement regions | **not ported**: needs GEOS `representative_point`/`buffer` |
| `repair_refinement_polygon` / `clip_refinement_regions(invalid_regions="repair")` | GEOS `make_valid`, Delaunay hole partition | – | `geos_make_valid_polygon_coverage` | invalid refinement polygons | **not ported**: needs a GEOS-equivalent `make_valid`; fast-mesh reads region rings as stored |
| `fix_bc_conflicts`, `_bc_repair.prepare_repair` | boundary-condition line trimming | 5 passes | `BCFixResult`, audit rows | BC lines sharing a perimeter face | **out of scope** (BC lines, not the mesh) |
| `RasBreakout2D._plan_numeric_breakline_containment` | clip breaklines into the one-cell inward buffer | 0.01 displacement | `ras-numeric-breakline-containment-repair/v1` | the containment gate | **out of scope** (feature authoring) |

The detailed inventory, with line references, exact expressions and the tests behind each
routine, is in the task notes
(a local evidence folder).

## Qualification

### Decision parity with RAS Commander

**Method.** RAS Commander's decisions come from `GeomMesh.generate` (RAS Mapper 7.0.1, in
process). `generate` appends its midpoints after RAS Mapper's seeds and removes the seeds it
identifies. Each comparison therefore runs fast-mesh's repair on the same RAS Mapper seeds and
compares every added and removed seed, in order, within 1e-6. Two tools do this:
- `repair-compare <fixture> --kept-seeds <n> [--removed <i>,<x>,<y>]... [--start-ratio <r>]`,
  for reference fixtures;
- `mesh --seeds stored --repair` on a geometry that holds RAS Mapper's seeds, for the eBFE
  projects.

**From RAS Mapper's seeds (the rule itself):**

These comparisons (`repair-compare`) predate the end-to-end fixes, when midpoints were rounded
to the text every round; their coordinate differences of up to 1.03e-7 are closed in the
generated-seed table below.

| Case | RAS Commander | fast-mesh `--repair` | Added, removed | Final seeds = RAS Commander's | Cells |
|---|---|---|---|---|---|
| eBFE Cummins2D 200 ft / 1 m (1,511,693 seeds) | `FacePerimeterConnectionError:native-seed-removal(-1pts)`, `MaxFaces:midpoints(+74pts)` | the same, 3 iterations | removed index 1,396,035 (the same point); 74/74 in order, max difference 1.03e-7 | yes (1.03e-7) | 1,511,766 |
| eBFE Cummins2D low detail (189,527 seeds, ratio 0.05) | `MaxFaces:midpoints` +1910, +338, +28, +8, +2; `Ratio:0.05->0.1`; then post-compile removal of cells 473, 149,955, 166,143 | the same seven decisions | 2286/2286 in order (2.0e-8); 3/3 removed | yes, HEC-RAS's stored 191,810 | 191,810 |
| s2_bl_oblique (629) | `MaxFaces:midpoints(+2pts)` | the same | 2/2, bit-identical | yes | 631 |
| v3c_region_props_bl (1581) | `MaxFaces:midpoints(+4pts)` ×2 | the same | 8/8, bit-identical | yes | 1589 |
| San Gabriel LBSG_501 g01 (187,669) | `MaxFaces:midpoints(+8pts)` | the same | 8/8 in order (2.0e-8) | – | 187,677 |
| LBSG_502 g03 (101,483) | `+6pts` | the same | 6/6 in order | – | 101,489 |
| LBSG_503 g04 (86,208) | `+16pts` | the same | 16/16 in order | – | 86,224 |
| LBSG_504 g05 (351,035) | `+42pts` | the same | 42/42 in order (1.0e-7) | – | 351,077 |
| LBSG_505 g06 (235,657) | `+18pts`; RAS Commander's diagnostic flags cell 234,905 `no_polygon` | `+18pts`, `CompiledPolygon:seed-removal(-1pts)` of cell 234,905 | 17/18 identical; 1 midpoint 13.8 ft apart (below) | – | 235,674 |
| s1, s3, s4, s5, s6, s7, s8, v3a, v3b, v3e (controls) | no fixes | no fixes | – | yes | 548–1744 |

**From fast-mesh's own generated seeds (the `mesh` command as users run it):**

Integrated build (`legacy-701-integration`) after the end-to-end fixes, 2026-11-22.
"Seeds = RAS Commander's" compares the whole final list with the one RAS Commander wrote, in
order, by bit pattern.

| Area | RAS Commander (same text) | fast-mesh `--seeds generated --repair` | Seeds = RAS Commander's | Cells, errors |
|---|---|---|---|---|
| BaldEagleCrkMulti2D g01 | `MaxFaces:midpoints(+4pts)` | the same | yes, bit-identical | 88,272, 0 |
| g02 | `+2pts` | the same | yes, bit-identical | 28,457, 0 |
| g03 | `+40`, `+8`, `+4pts` | the same | yes, bit-identical | 19,008, 0 |
| g13 | `+2pts` | the same | yes, bit-identical | 14,352, 0 |
| LBSG_501 g01 | `+8pts` | the same | yes, bit-identical | 187,677, 0 |
| LBSG_502 g03 | `+6pts` | the same | yes, bit-identical | 101,489, 0 |
| LBSG_503 g04 | `+16pts` | the same | yes, bit-identical | 86,224, 0 |
| LBSG_504 g05 | `+42pts` | the same | yes, bit-identical | 351,077, 0 |
| LBSG_505 g06, `--repair-polygon-budget 0` | `+18pts` | the same | yes, bit-identical | 235,675, 2 (`face_crossing`; `--force`) |
| LBSG_505 g06, default | `+18pts` | `+18pts`, `CompiledPolygon:seed-removal(-1pts)` | no: the post-compile step removes cell 234,905 | 235,674, 0 |
| Cummins2D low detail (text ratio set back to 0.05) | `+1910`, `+338`, `+28`, `+8`, `+2pts`, `Ratio:0.05->0.1`, post-compile `-3pts` | the same seven decisions | yes, and equal to HEC-RAS's text (`chain.py`) | 191,810, 0 |
| Cummins2D 1 m | `FacePerimeterConnectionError:native-seed-removal(-1pts)`, `MaxFaces:midpoints(+74pts)` | the same | yes, and equal to HEC-RAS's text (`chain.py`) | 1,511,766, 0 |

- **What changed.** Before exact seed generation the San Gabriel rows read "no: RAS Mapper
  generates 28 to 1,192 more seeds", LBSG_504 took +40 instead of +42, and Cummins gave
  190,323 (low detail, from ratio 0.1) and 1,510,511 cells (1 m, +72 midpoints). With RAS
  Mapper's seeds generated in order, every decision now equals RAS Commander's.
- **Cummins low detail** must start at the ratio `generate` started from. Its saved text holds
  the 0.1 that `generate` persisted, so the run above used a copy with
  `2D Face Min Length Ratio=0.05`; from the saved text, the ladder starts at 0.1.
- **LBSG_505.** RAS Commander's `generate` does not act on `no_polygon` cells: that is
  `GeomMeshRepair.plan_compiled_polygon_seed_removal`, a separate post-compile step. The
  Cummins low-detail build ran it (receipt `polygon_repair_20261106T221512Z`: 3 seeds); the
  gate-bypassed San Gabriel references ran `generate` alone. With
  `--repair-polygon-budget 0` fast-mesh reproduces LBSG_505's `generate` run exactly: +18, and
  all 235,675 seeds bit-identical. That mesh has 2 crossing faces, which the validator rejects
  (`--force` writes it).
- **Seed coordinates (since the end-to-end fixes).** Every final seed is bit-identical to the
  list RAS Commander wrote, in all nine areas. The earlier 1e-7 differences came from rounding
  the midpoints to the text every round and from rounding the generated seeds before the
  rounds, not from the midpoint formula: the segment midpoint is `(a + b) * 0.5`, as here.
- **Driver:** the corpus harness, against
  the `*.rcng.json` references of the qualification above.

- **Reference values.** HEC-RAS's stored seeds are cell centers that went through HEC's TIN
  translation, so their last bits differ (see `legacy-mesher.md`). Differences of 1e-8 to 1e-7
  in the tables come from that; the decisions themselves are identical.
- **LBSG_505's 13.8 ft midpoint.** It is the second midpoint of cell 214,247, on a 182 ft face
  whose facepoints differ between RAS Mapper's mesh and fast-mesh's. San Gabriel's stored-seed
  meshes are not exact near crossing breaklines (the `LineCrossing` gap, `corpus-results.md`).
  The difference is in the mesher, not the repair rule.
- **Gate bypass.** RAS Commander's `generate` refuses all nine BaldEagle and San Gabriel areas
  at its pre-mesh containment gate, before any repair (see the findings). Their reference
  decisions come from the unmodified `generate` with only that audit's violations cleared
  (`rc_generate_nogate.py`, recorded in each reference file).
- **Cummins low detail.** `generate`'s decisions are those of RAS Commander's original build
  (receipt in a local evidence folder). The 3 removals are that
  build's post-compile `plan_compiled_polygon_seed_removal`. The text now holds the ratio 0.1
  that `generate` persisted, so fast-mesh's run from generated seeds starts at 0.1.

### The "1,326 repair seeds" case

Earlier versions of [legacy-mesher.md](legacy-mesher.md) attributed all 1,326 seeds that
HEC-RAS's stored set had beyond fast-mesh's generated set (1,511,766 − 1,510,440) to RAS
Commander's repair. The receipt shows otherwise:
- RAS Commander's repair removed 1 seed and added 74, a net of +73.
- The other 1,253 were seeds RAS Mapper generates that fast-mesh's seed generation did not
  produce: a seed-generation gap, not a repair. Exact seed generation (merged from
  `legacy-701-seedgen-qual`) closes it: fast-mesh now generates RAS Mapper's 1,511,693 seeds
  in order.

The failing cell (seed 1,394,915 of the old generated list, 1,396,035 of RAS Mapper's) is an
ordinary lattice seed about 100 m inside a sharp perimeter corner. It has no east neighbour, so
its cell wraps the corner. The mesher reports HEC's verdict for it, `FacePerimeterConnection {
cells: [...] }`, and RAS Mapper 7.0.1 flags the same cell. With `--repair`:
- from the old generated list, that seed was removed and 72 midpoints added (1,510,511 cells);
- from fast-mesh's current generated seeds, 1,396,035 is removed and RAS Commander's 74
  midpoints are added, in order: 1,511,766 cells, as HEC-RAS stored.

### HEC-RAS 7.0.1 acceptance

HEC-RAS ran only through RAS Commander 0.124.0 (PyPI), with
`GeomPreprocessor.run_geometry_preprocessor`, on project copies on I:. The terms of use were
already accepted (`RasTcu.status`), and `accept()` was never called. "Kept" compares the 16
mesh datasets fast-mesh wrote with those after preprocessing.

| Case | Mesh command (all `--repair`) | HEC-RAS outcome | Kept |
|---|---|---|---|
| s2 on HEC's Chippewa_2D example, RAS Mapper's 629 seeds, no source HDF | `--seeds stored --hdf standalone` | SUCCESS | 16/16, 631 cells |
| BaldEagleCrkMulti2D g01 / g03 | `--seeds generated` | SUCCESS | 16/16 each |
| BaldEagleCrkMulti2D g02 (plan 13 retargeted) / g13 | `--seeds generated` | geometry written; RAS Commander's completion check: `preprocessing child … exit status None` | 16/16 each |
| San Gabriel LBSG_501 to 505 (no terrain on disk) | `--seeds generated` | mesh written; "Cannot recompute 2D property tables - No terrain is associated" (as for HEC-RAS's own compile in the corpus run) | 16/16 each |
| eBFE Cummins2D low detail | `--seeds generated` | geometry and property tables written; RAS Commander's check: `Cells Center Coordinate: interior centers differ from authored computation points` (the last-bit center difference) | 16/16, 190,323 cells |
| eBFE Cummins2D 1 m, first run | `--seeds generated` | "Finished Processing Geometry"; property tables computed (2,717 s); RAS Commander returned FAILED without a recorded reason. A second Ras.exe ran part of the time | 16/16, 1,510,511 cells |
| eBFE Cummins2D 1 m, clean rerun (no other Ras.exe of this task) | `--seeds generated` | "Finished Processing Geometry"; property tables computed (4,633 s); RAS Commander's check: `interior centers differ from authored computation points`, at most 1.9e-9 apart | 16/16, 1,510,511 cells |

In every run HEC-RAS kept the repaired mesh unchanged, and its compute messages report no mesh
error.

- **Without `--repair`.** fast-mesh refuses these meshes: `too_many_sides` on every area,
  `face_crossing` on Cummins low detail, and `DisconnectedCell` (on v5,
  `FacePerimeterConnection`) on Cummins 1 m.
- **Drivers.** `tools/e2e_acceptance.py`, with `Path.absolute()` for the H: share; for runs
  without terrain, a small driver (`accept_mesh.py` in the task notes) that does not require
  property tables. Evidence: a local evidence folder.

## Findings in RAS Commander (not reported upstream)

Observed in these runs:
1. **The containment gate refuses every corpus area.**
   - `GeomMesh.generate` returns an error before any repair on HEC's own BaldEagleCrkMulti2D
     g01, g02, g03 and g13 and on all five San Gabriel BLE areas. The causes are SA/2D
     connections on the perimeter, breaklines within one cell of it (702 to 1,965 per San
     Gabriel area) and a 1-point breakline (LBSG_503 `Breakline 48`).
   - #882's `allow_boundary_connections` clears only the connection case.
   - So RAS Commander's repair tier never runs on these projects, although they mesh with only
     MaxFaces midpoints.
2. **`run_geometry_preprocessor` reports false failures.** HEC-RAS wrote the geometry, and
   (where terrain exists) the property tables, in each case:
   - g02 and g13: `GEOMETRY_PROCESS_COMPLETION_UNVERIFIED: preprocessing child <pid> exit status
     None`.
   - Cummins low: `GEOMETRY_PRODUCTS_INCOMPLETE: … interior centers differ from authored
     computation points`, the last-bit center difference.
   - Cummins 1 m: the same center check, although the largest difference is 1.9e-9. The check
     compares exactly.
   - San Gabriel: `GEOMETRY_INPUT_CHANGED: /@Projection`, because HEC-RAS cleared the attribute.
3. **The GDAL bridge for RAS Mapper needs a junction.** It needs `<python dir>\GDAL` and
   creates it with PowerShell under a 15 s timeout, which expired here. On a non-NTFS volume
   (I:) a junction is impossible, so `GeomMesh` cannot load RAS Mapper from a venv there. A
   copy of HEC's `GDAL` folder works.

From reading the code at `e0b1e78`, not reproduced:

4. `_autofix_max_faces` swallows every per-face exception (`except Exception: pass`).
5. The bootstrap repair (`repair_generated_points=True`) is not fail-closed. Points are written
   as complete even when the native error may remain.
6. `plan_native_seed_removal` silently drops out-of-range or identity-failing
   `FacePerimeterConnectionError` / `CellMinFaceError` indexes. Its docstring says they are
   rejected.
7. `_dedupe_seed_points` buckets by `round(x / tol)`, not by distance, and its tolerance-ladder
   index never resets.
8. The `PointsOutsidePerimeter` fallback uses `covers`, which keeps seeds on the perimeter;
   HEC-RAS rejects those.
9. Robustness screening adds midpoints from its `unconstrained_stress` mode to the production
   seeds.
10. Perimeter-repair evidence is measured on the text ring, but the retry uses the ring
    `Ras.exe` recompiled. The tier counters are not reset.
11. `fix_bc_conflicts` reads only the legacy per-area BC layout, so it does nothing on
    HEC-RAS 6.x/7.x geometry HDFs.
12. Absolute, unit-dependent tolerances: 1e-6 perimeter, 0.01 breakline containment, 1.0 BC
    clearance, 1e-3 arbitration tie.

## Not covered

- RAS Commander's tolerance-ladder dedupe of near-duplicate seeds, which `generate` uses
  only when `DuplicatePoints` has no bad indexes. fast-mesh's bad-index rule covers the
  near-duplicates HEC's TIN rejects; exact repeats keep the tol=0 rule.
- Douglas-Peucker perimeter simplification. A mesh that would need it stops with
  `complete: false` and goes through the validation gate.
- On main, several identified cells are removed one per round; v5 removes HEC's list at once.
  Multi-cell cases have not been compared with RAS Commander.
- Seed generation no longer accounts for differences: on San Gabriel and Cummins the
  generated seeds are RAS Mapper's (see the table above).
