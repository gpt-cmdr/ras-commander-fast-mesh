# legacy_701 mesher: v5 (disconnected cells, holes and parts, Weise byte-identical), 2026-11-21

`legacy_701` rebuilds a HEC-RAS cell-centric mesh from an area's perimeter, seed points and
enforced lines, and compares it with the mesh HEC-RAS wrote. It can also generate the seed
points the way RAS Mapper 7.0.1 does.

v5 adds the inputs v4 refused: cells whose clipped region is disconnected, holes and
multi-part perimeters. Each gets HEC-RAS 7.0.1's own outcome. The x87 arithmetic model is
completed, so Weise_2D is now byte-identical too: all 36 reference areas match HEC-RAS in all
15 datasets. See [v5](#v5-disconnected-clipped-cells-holes-and-multi-part-perimeters-weise-centres).
The v4 results below still hold, except Weise.

**Integrated build (`legacy-701-integration`, 2026-11-22).** v5, the HEC-RAS 7.0.1 line-crossing
rules ([line-crossings.md](line-crossings.md)), exact seed generation
([Point clearing](#point-clearing-ras-mappers-construction)) and `mesh --repair`
([mesh-repair.md](mesh-repair.md)) are merged. On the corpus:

- **Stored seeds:** every HEC-RAS 7.0.1 corpus area is byte-identical in all 15 datasets except
  LBSG_503 (13 / 15, one interior line point; see
  [line-crossings.md](line-crossings.md#open-residual-lbsg_503)).
- **Seed generation:** RAS Mapper's seeds in order on every area where they are known, including
  both eBFE Cummins2D builds and the five San Gabriel BLE areas.
- **End to end** (`mesh --seeds generated --repair` from geometry text, `--numbering
  rasmapper` where the reference is RAS Mapper's own mesh): on all 15 areas whose stored seeds
  came from RAS Commander's `GeomMesh.generate`, fast-mesh makes RAS Commander's decisions,
  writes the seeds HEC-RAS compiled, and its mesh is byte-identical in all 15 datasets. That
  includes the 1.5M-cell eBFE Cummins2D build. Per-area results are in
  [corpus-results.md](corpus-results.md).
- **Stored seeds from text** (`mesh --seeds stored`): 15 / 15 on every corpus geometry except
  LBSG_503, with HEC-RAS's own text read (below, [Seed precision](#seed-precision)).

v4 numbers the mesh the way HEC-RAS does. The v3 meshes were already geometrically identical
to HEC-RAS's, but their facepoint, face and ghost numbering, their face directions and their
fan starts were fast-mesh's own. HEC-RAS's solver accumulates in that order, so a locked
fast-mesh mesh gave max WSE up to 0.013 ft away from HEC-RAS's own mesh.

Results:

- **35 reference areas are byte-identical to HEC-RAS in all 15 datasets the comparison
  reads:** every connectivity table, facepoint coordinates, normals and lengths, face
  perimeter values and cell centers. Floats are compared by bit pattern and nothing is
  adopted from HEC's tables. The 35 areas are:
  - 13 of the 14 HEC-RAS 7.0.1 corpus areas, including BaldEagle g01 (87,039 cells), Muncie
    and g10 Upstream2D;
  - the five shipped 6.x areas;
  - all 15 HEC-RAS 7.0.1 experiment areas (RAS Mapper builds and `Ras.exe` compiles);
  - the 191,810-cell eBFE Cummins2D area.
- **Weise_2D (SI) was the exception** in v4; since v5 it is byte-identical, see
  [x87 in-circle storage (v5)](#x87-in-circle-storage-v5).
- **Why 6 of 14 areas were renumbered by 7.0.1.** `Ras.exe` is a 32-bit process. It meshes
  areas of up to 5500 cells in process at x87 extended precision, which decides a few exactly
  cocircular in-circle tests differently. Emulating that arithmetic reproduces 7.0.1's
  numbering exactly. RAS Mapper, and `Ras.exe`'s 64-bit helper for larger areas, use double
  precision; the shipped 6.x files match that arithmetic.
- **HEC-RAS 7.0.1 acceptance: byte-identical results.** Locked meshes from `mesh --seeds stored` on Muncie g04 and BaldEagle g10 give the same preprocessed geometry (all 28 area datasets, property tables included) and the same plan results (every 2D result dataset) as HEC-RAS's own unlocked baseline: |ΔWSE| = 0 in every cell at every time step. See [HEC-RAS 7.0.1 runs (v4)](#hec-ras-701-runs-v4).

## v5: disconnected clipped cells, holes and multi-part perimeters, Weise centres

v5 builds the three inputs v4 refused, the way HEC-RAS 7.0.1 does. It reports what HEC-RAS
reports for each of them.

Results:

- **Disconnected clipped cells are always rejected by HEC-RAS 7.0.1, and v5 rejects them the
  same way.** v4 stopped with `DisconnectedCell`. v5 builds the cell's single face list as
  RAS Mapper's mesher does, replays HEC's perimeter checks, and returns HEC's error:
  - `FacePerimeterConnection { cells }`: "n face errors detected on the perimeter of the
    mesh";
  - `CellAreaTotal { cell }`: "Total area from all cells does not match the perimeter area
    ... Cell n is potentially bad".

  Verdict and cell list equal RAS Mapper 7.0.1's on all 383 slot-sweep draws checked (358 and
  25 of the two errors). Three `Ras.exe` 7.0.1 runs agree; see [Evidence (v5)](#evidence-v5).
- **eBFE Cummins2D at 1.5 M cells, from fast-mesh's generated seeds**, the case v4 could not
  build: v5 returns `FacePerimeterConnection { cells: [1394915] }` in about 170 s. RAS Mapper
  7.0.1 reports the same cell for the same seeds. HEC-RAS cannot mesh these seeds either.
  Removing that one seed is the repair that makes them meshable (RAS Commander's and the
  `mesh --repair` stage's). These were the v3 generator's 1,510,440 seeds. The exact
  generator now produces RAS Mapper's 1,511,693, where the same point is index 1,396,035. The cell and seed context for that work is in
  local run notes.
- **Holes and multi-part perimeters** (`legacy::generate_with_parts`).
  - A rectangle with a hole equals RAS Mapper 7.0.1's mesh in every facepoint, face (cells,
    ghost cells, facepoints, intermediate points) and cell centre, bit for bit.
  - Two disjoint parts, and two parts one of which holds a hole, give `DisconnectedGraphs`
    with HEC's cell list.
- **Weise_2D is byte-identical: 15 of 15 tables** (v4: 5). Two x87 effects were missing.
  - The TIN frame's offset, which fixes all 2702 real cell centres; v4 left 1963 rows wrong.
  - Which in-circle locals the 32-bit JIT stores, which fixes the triangulation, and with it
    the numbering and the facepoints.
- **36 reference areas are byte-identical in all 15 datasets**: v4's 35 and Weise. The
  replay of HEC's checks accepts every one of them
  (`hec_face_replay_accepts_every_reference`).
- **Fixture comparison accepts multi-part perimeters**: the `Polygon Parts` rows go to
  `generate_with_parts`.

### Disconnected clipped cells (v5)

- **What HEC builds.** RAS Mapper's mesher never clips a Voronoi region. A cell's faces come from its
  TIN fan: a face is skipped when both circumcentres lie outside the buffered perimeter and
  the edge between them does not cross it. A perimeter face follows each face whose
  counter-clockwise circumcentre lies outside.
- **What v5 builds** (`disconnected_ring` in `src/legacy/mod.rs`). The interior chains of all
  pieces of the cell are kept in fan order, ordered by the direction to the neighbour across
  each chain's first face. Each chain's exit is joined to the next chain's entry by one
  perimeter face. Its intermediate points are the perimeter vertices between the two ends
  (`Polygon.PointsBetweenExclusive`), however far round the perimeter that runs.
- **Why HEC-RAS always rejects it.** Every extra outside run adds the perimeter once more to
  the cell's polygon. the area check needs the cells' total area within 1e-6 of the
  perimeter's, so it fails whenever the facepoint checks have passed. HEC-RAS names the
  largest cell when it holds more than 1% of the area.
- **HEC's checks are replayed on HEC's own TIN** (`src/legacy/cell_faces.rs`), following RAS
  Mapper's cell, face and facepoint construction. The replay rejects the mesh, naming the
  cells, when:
  - an interior facepoint's walk reaches a perimeter face;
  - a facepoint's two faces in its creating cell lead to the same neighbour;
  - a perimeter facepoint does not have exactly three faces;
  - two perimeter faces of one cell share an intermediate perimeter vertex.

  Interior faces that cross the perimeter take its vertices as intermediate points. With
  three or more crossings the direction is the travel direction through the first three;
  with two it is the shorter arc. HEC's segment loop never wraps round the perimeter, and
  each later outside run appends the earlier points again; both are reproduced, because the
  duplicates feed the last check.
- **When the replay runs.** It runs on every mesh with a disconnected cell, and on any mesh
  with `LegacyOptions::hec_face_checks` (`legacy-compare --hec-face-checks`).
- **When the clipped construction itself fails** (`InconsistentClipping`, typically after a
  crossing was relocated to a merged circumcentre's bisector), v5 asks the replay. If HEC
  rejects the mesh, its error is returned instead. Of 302 sampled sweep draws, 142 took this
  path.
- **Projection fallback.** A perimeter facepoint is the first perimeter crossing of the ray
  along the two centres' normal. When the ray meets no segment, HEC takes the perimeter
  point nearest the midpoint (nearest point on the polyline): the first segment with the smallest
  the point-to-segment distance, at its nearest point.
  - Both use the projection length `(dx (px - ax) + dy (py - ay)) / Length`. Outside the
    segment they take the end point. Inside, the distance is `sqrt(|pa|^2 - along^2)`, with
    `|pa|` itself a rooted `Math.Pow` distance, and the point is `a + t (b - a)` at
    `t = along / Length`.
  - v5 implements these formulas under each host's arithmetic (`tin_geometry`). Fallback
    facepoints occur only in meshes HEC-RAS rejects, so they are checked at the verdict
    level: the three sweep draws that need the fallback give RAS Mapper's verdicts and
    cells.

### Voronoi edges that re-enter the area (2026-11-25)

- **What HEC builds.** One face per TIN edge. When one of the edge's circumcentres is inside,
  the face runs from it to the first perimeter crossing. If the Voronoi edge comes back in
  through a perimeter notch and leaves again, those later crossings make no face. The strip
  between them stays with the neighbouring cell whose perimeter face runs round it, so the
  first cell keeps one outside run and the area check passes.
- **What fast-mesh did before.** Clipping kept every inside interval, so the cell had a second
  loop. It was then built as a disconnected cell and failed the area check
  (`CellAreaTotal`), or the perimeter walk failed (`InconsistentClipping`).
- **What it does now** (`drop_reentries` in `src/legacy/mod.rs`, HEC pipeline only). For an
  edge with an odd number of crossings, three or more, only the crossing nearest the inside
  end is kept. Edges with an even number of crossings are unchanged.
- **Evidence** (HEC's outputs only):
  - LWI Mermentau (`ME_BACH_011_UG` copy of `Mermentau_DS.g01`, 307,151 stored seeds),
    recompiled with HEC-RAS 7.0.1: the edge between cells 11105 and 11106 crosses a perimeter
    notch three times. HEC's face ends at the first crossing, cell 11105 is an ordinary 6-sided
    cell and cell 11106's perimeter face runs round the strip. fast-mesh now writes all 15
    tables byte-identical (before: `CellAreaTotal { cell: Some(11105) }`).
  - A synthetic notch meshed by `Ras.exe` 7.0.1 through RAS Commander (12 seeds; 15 / 15
    tables identical; before: `InconsistentClipping`) is pinned in `tests/legacy_reentry.rs`.
  - No other input changes: `legacy-compare` on the 94 local reference fixtures, stored and
    generated seeds, prints the same report as before (timings aside), and none of them has a
    re-entering edge. The slot sweep (`tests/legacy_disconnected.rs`) keeps RAS Mapper's
    verdict on all 383 draws.

### Holes and multi-part perimeters (v5)

- **Input.** `generate_with_parts` takes the perimeter as parts. An outer part winds
  counter-clockwise and a hole clockwise, after HEC's whole-polygon normalization. When the
  parts' summed area is clockwise, the whole polygon is reversed as one closed point list,
  parts in reverse order. A part that winds the wrong way for its nesting depth is
  `InconsistentPerimeterParts`.
- **Construction.** Every perimeter walk follows each vertex's successor in its own part:
  self-intersection, crossings, the per-part perimeter-face walk, HEC's facepoint
  projection, point-in-polygon and the replay. `PointsBetweenExclusive` returns nothing for
  two points on different parts. The cumulative distance and length behind the shorter-arc
  rule run over all parts in storage order, as HEC holds them.
- **A facepoint exactly on a perimeter vertex.** `PointsBetweenExclusive` lists the vertices
  after a face's start segment up to the start of its end segment. When HEC's projection
  returns segment `k` at fraction 0, the vertex is repeated as an intermediate point of the
  face ending there. At fraction 1 it is repeated in the face starting there. v5 takes the
  segment from HEC's projection (`Stage::attach_vertex_facepoint`). The hole test has one
  such facepoint on a hole corner.
- **the disconnected-cell check.** Cells are grouped through interior faces, groups numbered in
  order of their lowest cell. The largest group is kept, the first of equal largest groups.
  The other groups' cells are reported group by group, each ascending:
  `DisconnectedGraphs { cells }`. It runs after the facepoint checks and before the area
  check, as in HEC-RAS. HEC numbers groups in a byte. Beyond 255 groups its list is not
  modelled.
- **Fixture comparison** (`compare_fixture`, `legacy-compare`) reads the parts from the
  fixture's shared `Polygon` tables: `Polygon Parts` rows `[start, count]` into
  `Polygon Points`. With one part it keeps using the per-area `Perimeter`. The v1 clipped
  pipeline still refuses several parts (`MultiPartPerimeter`).
- **Not qualified against an HDF HEC-RAS wrote.** The reference is RAS Mapper's in-memory
  RAS Mapper's mesher, through RAS Commander's native mesh preview. `Ras.exe` 7.0.1 compiles a mesh
  from the `.g##` text, and there:
  - an area's perimeter is one `Storage Area Surface Line` ring. The text has no multi-part
    perimeter, so the two-part cases cannot reach `Ras.exe` this way;
  - RAS Commander's `GeomStorage.set_2d_flow_area_perimeter` writes one ring and refuses
    an invalid polygon. A hole as HEC stores one in a ring (a keyhole with a doubled
    connector edge, per RAS Commander's preprocess contract) is invalid to shapely, so it
    cannot be written through the API either.

  Qualifying holes through `Ras.exe` therefore needs keyhole-ring authoring in RAS Commander
  first. Writing the text by hand instead would bypass it.

### TIN frame under x87 (v5, `src/legacy/mesh_tin.rs`)

HEC's TIN translates every point by minus its frame's lower-left corner and back, so cell
centres are `(s + o) - o`. Weise's errors were about half an ulp of a value in [0.5, 1) on
both axes, whatever the seed's size. That is one translation with |o| near 0.8. v4 searched
offsets on a 2e-5 grid, which cannot find it: the rounding depends on the offset's last
bits.

- **The frame.** It is the perimeter's extent scaled by 1.1 (for 1000 to 9999 seeds), then
  the seeds' extent with minimum dimensions and a minimum dx/dy ratio of 0.125 enforced, then
  the union of the two.
- **The cause.** `Ratio` keeps `num = DeltaX * f` in a local. In `Ras.exe`'s x87 code that
  local stays in a 64-bit register, so `centre - num * 0.5` rounds once from extended
  precision. Weise's frame corner then becomes `-0x1.a66666666666dp-1` instead of double
  arithmetic's `-0x1.a666666666670p-1`.
- **The model.** Locals and inlined property values stay extended. Fields and call arguments
  are stored as doubles. Under it, all 2702 real centres match.
  - Eight storage variants were scored. Three of the four that keep `num` extended match all
    2702 rows. The fourth also keeps `DeltaX` and the minimum-height rule's argument extended, and
    matches 990. The four that store `num` match 2162.
  - `frame()` implements the chosen variant. `octagon()` places the super points and
    `Translate` the seeds under the same rules. Neither changes a corpus table.
- **Scope.** `TargetHost::RasExe` areas of up to 5500 cells run under x87; double-precision
  hosts are unchanged. The 35 byte-identical areas stay byte-identical.

### x87 in-circle storage (v5, `src/legacy/mesh_tin.rs`, `src/legacy/tin_geometry.rs`)

With the centres exact, Weise's triangulation still split from HEC's early: the cell
initialization order differed from its 47th cell on, in 2524 positions. v4's
in-circle model had kept every intermediate of the circumcentre computation in x87 registers.
It had been checked against a 32-bit .NET evaluation written as one method.

- **The harness.** Weise's 39,364 in-circle evaluations were dumped from fast-mesh and
  replayed in 32-bit Windows PowerShell (.NET Framework, x87 precision control at 64 bits).
  - Against v4's one-method harness, 717 decisions differed.
  - The JIT allocates registers per method, so a second harness splits the computation into
    separate circumcentre, distance and closeness steps. Its decisions differ again, so the
    one-method harness was not a faithful reference.
- **The search.** Each of the circumcentre's seven intermediates and the closeness test's two
  can be stored to double or kept extended, with `Math.Pow(x, 2)` either the rounded square or
  the extended one: 1024 models.
  - Exactly 64 match all decisions. All of them store the first squared length, keep two later
    intermediates extended, and use the rounded square. The other intermediates do not affect
    a decision on this data.
  - v5 stores the first squared length and keeps the rest extended, in the in-circle test and
    in facepoint centres (`compute_center`).
- **Result.** fast-mesh's own Weise run then agrees with the HEC-shaped harness on all
  38,854 evaluations. Weise's 15 tables are byte-identical, and so are the other 35 areas.
- **Point location.** The walk's cross products are stored as doubles, so under x87 each is one rounding of the extended expression (`cross_x87`).
  This changed no table.
- **What this does not claim.** The register allocation is the JIT's, read from decisions,
  not from machine code. Another HEC-RAS build, or another .NET Framework JIT, could
  allocate differently.

### Evidence (v5)

- **HEC-RAS 7.0.1 runs** (RAS Commander 0.124.0, `GeomPreprocessor.run_geometry_preprocessor`
  on Chippewa_2D copies under a local evidence folder). The geometry HDF was set aside
  so `Ras.exe` compiled the mesh from the `.g##` text seeds. The TCU status was accepted
  before and after every run; `accept()` was not called.

  | Run | Cells | HEC-RAS 7.0.1 | v5 |
  |---|---|---|---|
  | v5d0_ctrl: 40 ft slot to 160 ft, lattice | 231 | mesh written | 15/15 tables byte-identical |
  | v5d1_disc: same, one seed dropped | 230 | "2 face errors detected on the perimeter of the mesh" | `FacePerimeterConnection { cells: [67, 85] }` |
  | v5s28: sweep draw 28 | 215 | "Total area ... does not match the perimeter area ... Cell 46 is potentially bad" | `CellAreaTotal { cell: Some(46) }` |

  The preprocessor then reported the plan failed in all three runs. In v5d0 this came
  after the mesh: all 15 tables are present and byte-identical. Its `evidence.json` now
  records that under `mesh_tables` and keeps the original `preprocess_*` fields; the old
  file is kept as `evidence.json.bak-2026-11-21`. `Ras.exe` does not list the face-error
  cells; [67, 85] is RAS Mapper's list.
- **RAS Mapper 7.0.1** (RAS Mapper's mesher through RAS Commander's native mesh preview, in-memory
  state read back). Random slot sweep: xorshift64, seed 12345. Each draw sets the slot's
  width (8–58 ft), position and depth, then jitters a 50 ft lattice by up to 20 ft and drops
  5% of its points. 2500 of the first 4000 draws hold a disconnected cell. On 383 of them,
  the 81 the sweep logged and every eighth of the rest, the verdict and the cells it names
  equal v5's (`disconnected_cells_match_ras_mapper_on_the_slot_sweep`).
- **Holes and parts** (`tests/legacy_parts.rs`). The hole mesh is pinned by a SHA-256 over
  RAS Mapper's facepoints, faces and centres, in table order.
- **Cummins2D 1.5 M.** RAS Mapper's preview of the 1,510,440 seeds the v3 generator produced
  returned `FacePerimeterConnectionError [1394915]`. An earlier probe that closed the ring twice
  returned `PerimeterPolygonError` and is discarded.

### Residuals (v5)

- **Holes through `Ras.exe`**: blocked on keyhole-ring authoring in RAS Commander; see
  [Holes and multi-part perimeters (v5)](#holes-and-multi-part-perimeters-v5). Two-part
  perimeters have no `.g##` form.
- **Groups beyond 255** in the disconnected-cell check: not modelled.
- **The x87 register model** is inferred from decisions on Weise and the corpus; see
  "What this does not claim" above.

## v4: HEC-RAS 7.0.1 numbering and byte-identical tables

### Method

- **Qualification.** Every rule is checked against HDF tables HEC-RAS wrote.
- **Exact comparison.** `legacy-compare` now derives the 15 HDF datasets from the generated
  mesh and compares them with the fixture's, floats by bit pattern ("HDF tables exact: n /
  15"). The env-gated test `legacy_tables_match_reference_byte_for_byte` requires every
  fixture except Weise to be byte-identical under one of the two host arithmetics.
- **One .NET experiment:** a 32-bit and a 64-bit Windows PowerShell evaluated fast-mesh's
  in-circle test (C# via `Add-Type`), with the x87 precision control at 53 and at 64 bits.

### Numbering (`src/legacy/mesh_numbering.rs`)

HEC-RAS keeps the mesh in index lists and numbers each element by the position at which it was
created. The ledger replays that bookkeeping alongside the geometric stages (`construction::Stage`):

1. **Faces** are created as cells are initialized in HEC's TIN order. Each cell lists its
   faces counter-clockwise from face 0. A face not met before gets the next index; its
   creating cell becomes `Cell 0`, and `A -> B` runs counter-clockwise around that cell. A
   perimeter face is numbered at its place in the walk.
2. **Facepoints:** cells by index, each cell's faces in list order. The start of each face
   becomes the next facepoint.
3. **Facepoint face lists** start with the face entering the facepoint in its creating cell's
   ring and run counter-clockwise. Perimeter lists run between their two perimeter faces.
   Each list's first face starts the HDF fan.
4. **Perimeter splits** keep the old face index for the first part. The second part and the
   new facepoint are appended, and the new face is inserted after the old one in the cell.
5. **Collapses** (magnetization collapses and collapse passes) keep the face's `A`
   facepoint. They splice `B`'s face list into `A`'s and remove the face from both cells; the
   ledger then compacts in order. Magnetization takes HEC's facepoint face-list order for its
   shortest-face ties, and the collapse passes select faces in ledger order.
6. The final rings must equal the stage's rings. `MeshTopology::from_faces` then takes the
   ledger's face table, and `LegacyMesh::layout` carries the fan starts to
   `table_layout::derive_with` and the HDF writer.
   - When the TIN order is unavailable or the replay disagrees, the v3 numbering is used and
     `ConstructionStats::numbering_error` says why.

`table_layout`'s default interior fan start (no hints) is now HEC's rule for facepoints that did
not collapse: the face entering the facepoint in the lowest-index cell's ring. Any start is a
valid fan; face_centric output uses this default. Axis-parallel normals carry HEC's negative
zero.

### Coordinates (`src/legacy/tin_geometry.rs`)

The HEC stages now run in absolute coordinates, as HEC-RAS computes them:

- An interior facepoint is the circumcentre of `a, b, c`. Here `a` is the creating cell's centre,
  `b` the cell across its face `i` (leaving the facepoint) and `c` the cell across face `i - 1`.
  v3 passed `(a, c, b)` in translated coordinates, which gave up to 1-ulp differences.
- A perimeter facepoint is HEC's projection: the ray from the two centres' midpoint along the
  left-hand (or right-hand) unit normal, intersected with the perimeter's segments by HEC's
  parametric formula; the smallest ray parameter wins. A projection that moves a node more
  than `1e-6 x` seed distance is not used, so the clipped geometry cannot change.
- Collapse midpoints are `(a + b) * 0.5`, and magnetization targets are
  the nearest point on a segment's `a + t (b - a)`.
- Cell centres are the seeds through HEC's TIN translation and back: `(s + offset) - offset`.
  `Cell Points` and the `.g##` text keep the seeds themselves.
- HEC-RAS takes lengths with `Math.Pow(x, 2)` and `Math.Pow(s, 0.5)`. `legacy::netpow`
  returns .NET Framework's values for them; see [`Math.Pow` emulation](#mathpow-emulation-legacynetpow).

### Host arithmetic (`src/legacy/x87.rs`, `LegacyOptions::hec_host`)

HEC-RAS hands an area of more than 5500 cells from a 32-bit host to a 64-bit helper process. `Ras.exe` 7.0.1 is 32-bit (PE32, machine `0x14c`), so it meshes smaller
areas in its own process. There the x87 unit runs with 64-bit precision control: values keep
64 significand bits until they are stored.

| Evidence | Result |
|---|---|
| Every corpus area above 5500 cells (g01, g08, g09, Cummins) | numbering equal to double precision |
| The six areas whose 6.x and 7.0.1 numbering differ (Muncie, g06 193, g10 Upstream2D, g11 BaldEagleCr, Davis area2, Weise) | all at most 5500 cells, with lattice seeds |
| Upstream2D, my in-circle code on 111,659 TIN evaluations, 32-bit .NET at 53-bit precision | 0 decisions differ from x64 |
| the same at 64-bit precision control | exactly 1 decision differs |
| flipping that one decision in the double-precision TIN | Upstream2D's 7.0.1 tables become exact |
| shipped 6.x files (RAS Mapper, 64-bit) | exact with double precision |

`x87::Ext` is a 64-bit-significand soft float (add, subtract, multiply, divide, square root,
round to nearest even). `mesh_tin` evaluates the in-circle test with it, and `tin_geometry` runs the
centre, projection, midpoint and nearest-point formulas with it. A value is rounded to double
where HEC stores it: a field, an argument or a by-reference result.

`TargetHost::RasExe` is the default. It uses x87 extended precision up to 5500 seeds and double
above. This is what HEC-RAS 7.0.1 writes when it meshes from the `.g##` text.
`TargetHost::RasMapper` (`legacy-compare --hec-host ras-mapper`) is RAS Mapper's arithmetic,
including RAS Commander's `GeomMesh.generate`.

### `Math.Pow` emulation (`legacy::netpow`)

.NET Framework forwards `Math.Pow` to the C runtime's `pow`, which is not the correctly
rounded `x * x` or `sqrt`. These are our own measurements on CLR 4.0.30319.42000, with
log-uniform magnitudes from 1e-4 to 1e8 and both signs. Each input was evaluated by our own
C# probe and compared by bit pattern.

| Host | Arguments | `x * x` differs | `sqrt` differs | Same bits as |
|---|---|---|---|---|
| x64 | 4,000,000 | 0.195% | 0.193% | `pow` in `System32\ucrtbase_clr0400.dll`, called directly |
| x86 | 4,000,000 | 0.111% | 0.109% | `pow` in `SysWOW64\ucrtbase_clr0400.dll` and `msvcr120_clr0400.dll` |

- Every difference is one ulp. The x86 differences are mostly downward, and x86 and x64
  differ from each other for 8198 squares.
- The x87 precision control (53 or 64 bits) does not change the x86 result.
- A difference occurs only when the exact square or root lies within 0.0184 ulp of a rounding
  midpoint. Let `r` be the exact value's distance from the correctly rounded double, in ulps:
  every difference has |r| >= 0.4816 (x64, 40 million arguments) or |r| >= 0.4899 (x86, 4
  million). Outside that band both runtimes return the correctly rounded value.

So the runtime evaluates in a few bits more than double precision and rounds once. Its error
is a deterministic but irregular function of the argument. The measurements do not determine
it, so it is not modelled. Instead:

1. `netpow` computes the correctly rounded value and its exact residual by fused multiply-add.
   When |r| <= 0.47, that is .NET's value.
2. Inside the band (0.7% of the calls on the corpus), the value comes from the runtime's own
   routine:
   - x64: `pow` from `System32\ucrtbase_clr0400.dll`, loaded in process;
   - x86: `netpow32.exe` (`tools/netpow/NetPow.cs`, our own code), a 32-bit .NET Framework
     process that evaluates `Math.Pow` on request with the precision control at 64 bits.
     Build it with the .NET Framework `csc` (see the file) and put it next to the executable,
     or point `FAST_MESH_NETPOW32` at it.
3. Without the routine (other platforms, or `FAST_MESH_NETPOW=off`), the correctly rounded
   value is used. `legacy-compare` reports such calls as unresolved, and the `mesh` manifest
   withholds `official_equivalent`. This is an accepted limitation; its measured effect on
   meshes is in [known gap L701-18](known-gaps.md#l701-18).

The TIN arithmetic selects the host: double for x64, x87 for x86. `tin_geometry` (distance,
`UnitVector`, `Extent.DeltaXY`) and `mesh_tin` (the squares in the circumcircle tests) go
through it. On Muncie g04, for example, 2541 of 329,250 x86 calls fall in the band, and 56 of
them differ from `x * x` / `sqrt`. All 26 byte-identical fixtures of `inputs-v4` and all 26 of
`inputs-v3` stay byte-identical. The test `netpow::tests::sweep_band_holds_against_the_runtime`
(`--ignored`, Windows) repeats the sweep.

### Seed precision

- **Compiling from text.** `Ras.exe` passes the `.g##` text seeds (16-character fields) to
  the mesher. It parses each one in four steps:
  1. drop the fraction's trailing zeros;
  2. take the remaining digits as an integer n with k decimals;
  3. multiply n by 10^-k rounded to the x87 unit's 64-bit significand, and round the product
     to 64 bits;
  4. round that to a double.

  That differs from the correctly rounded value for about 2 values in 100,000. Muncie g04 seed
  5354, `409870.786106132`, is one example. Cummins2D 1 m has 38 such values among 3.0 M,
  LBSG_504 66. The earlier model, which divided by the exact power and kept trailing zeros,
  missed 36 of the 7,340 corpus values that lie near a rounding midpoint. The new rule matches
  every one of them (2026-11-22, `f052352`). `gtext::parse_hec_f64` reads every
  fixed-width field that way, and the pipeline writes and re-reads its text with it. The
  HEC-RAS acceptance runs found this. The 7.0.1 HDF then holds those values as `Cell Points` and, after
  the TIN round trip, as `Cells Center Coordinate`.
  - On the 7.0.1 corpus the round trip is the identity for state-plane coordinates. For
    Weise's 0–16 m coordinates it is not.
  - The pipeline rounds generated seeds to their text values before meshing, as before, and
    defaults to `TargetHost::RasExe`. Its mesh therefore equals what 7.0.1 builds from the text
    it writes.
- **RAS Mapper-generated meshes.** RAS Mapper meshes from the points it has just generated,
  at full precision, and writes them to the HDF. `Ras.exe` then keeps that HDF mesh whenever
  the area's `Data Date` attribute equals the date it passes, or the area is locked; it does
  not remesh from the 8-decimal text.
  - Such meshes are byte-identical with `--hec-host ras-mapper --seeds centers`: s3, s4, s5,
    s6, s8, v3a (with region rings), v3b.
  - The `Ras.exe`-compiled ones are byte-identical with the defaults: s1, s2, s7, v3c, v3f
    and the corpus.
- **Locked areas** are read from the HDF and never rebuilt (`2D Locked=-1` plus
  `Attributes.Locked`). The written numbering is what HEC-RAS uses.

### Byte-identical results (stored seeds or HEC centres)

"Host" is the arithmetic under which all 15 datasets are bit-identical.

| Area | Cells | Host / seeds | Tables exact |
|---|---|---|---|
| 7.0.1 g01 BaldEagleCr | 87,039 | Ras.exe (64-bit helper) / stored | 15/15 |
| 7.0.1 g06 193, 194, LockHaven | 974, 1191, 1955 | Ras.exe / stored | 15/15 each |
| 7.0.1 g08, g09 BaldEagleCr | 14,206, 18,066 | Ras.exe (helper) / stored | 15/15 each |
| 7.0.1 g10 Upstream2D | 5330 | Ras.exe (x87) / stored | 15/15 |
| 7.0.1 g11 BaldEagleCr, Upper 2D Area | 3359, 1066 | Ras.exe (x87) / stored | 15/15 each |
| 7.0.1 Chippewa_2D, Davis area2, DS Channel | 354, 2705, 11 | Ras.exe / stored | 15/15 each |
| 7.0.1 Muncie | 5391 | Ras.exe (x87) / stored | 15/15 |
| 7.0.1 Weise_2D (SI) | 2702 | Ras.exe (x87) / stored | 5/15 in v4; **15/15** since v5 |
| 6.2 g06 194, LockHaven | 1191, 1955 | either / stored | 15/15 each |
| 6.2 g06 193, g10 Upstream2D; 6.3b2 Muncie | 974, 5330, 5391 | RAS Mapper / stored | 15/15 each |
| eBFE Cummins2D low detail (SI) | 191,810 | Ras.exe (helper) / stored | 15/15 |
| m04_nobl_nohdf, s1, s2, s7, v3c, v3f, Chippewa regen | 33–5391 | Ras.exe / stored | 15/15 each |
| s3, s4, s5, s6, s8, v3b | 548–1744 | RAS Mapper / HDF centres | 15/15 each |
| v3a (region rings enforced) | 1201 | RAS Mapper / HDF centres, `--enforce-region-boundaries` | 15/15 |
| v3e g11 BaldEagleCr, Upper 2D Area | 3359, 1067 | Ras.exe / stored | 15/15 each |

v3 already matched every area cell for cell; its tables carried fast-mesh's numbering.

### Disconnected clipped cells

Superseded: implemented and qualified in v5; see
[Disconnected clipped cells (v5)](#disconnected-clipped-cells-v5).

### HEC-RAS 7.0.1 runs (v4)

Two HEC example areas were each run against HEC-RAS 7.0.1's own unlocked baseline.

- **Baseline:** the unmodified project copy, for which HEC-RAS rebuilds the mesh from the `.g##` seeds.
- **Run:** a `mesh --seeds stored` project copy whose area is locked, so HEC-RAS keeps fast-mesh's mesh.
- **Both** then had geometry preprocessing and a shortened plan run.
- **Comparison** (a local evidence folder; results `cmp_m4_v4b.json`, `cmp_b10_v4b.json`): every dataset under the area's `Geometry/2D Flow Areas/<area>` group, plus every dataset of the plan's 2D time-series and summary output, compared by shape, dtype and bytes.
  - The group holds the 16 mesh tables and HEC-RAS's property tables, which HEC computes from the mesh and the terrain.

| Case | Plan / window | Cells | Area geometry datasets identical | Plan result datasets identical | max \|ΔWSE\| (all cells, all steps) | Shared `Attributes` row |
|---|---|---|---|---|---|---|
| Muncie g04 `2D Interior Area` | p04 / 6 h, 73 steps | 5391 | **28 / 28** | **30 / 30** | **0** | equal except `Locked` (1 vs 0) |
| BaldEagleCrkMulti2D g10 `Upstream2D` | p17 / 12 h, 145 steps | 5330 | **28 / 28** | **33 / 33** | **0** | equal except `Locked` (1 vs 0) |

- **v3, for comparison.** With the same meshes but fast-mesh's numbering, max WSE differed by up to 0.0077 ft (Muncie) and 0.013 ft (g10); see [e2e-acceptance](e2e-acceptance.md).
- **The first Muncie v4 run** (binary `1a0a9765…`) already had identical plan results (30/30, ΔWSE 0). Three geometry datasets still differed, which led to two fixes:
  - **`Perimeter`:** HEC-RAS reverses a clockwise text perimeter as a closed list, so the first vertex stays first. `pipeline::ccw_closed` now does the same.
  - **One seed 1 ulp off (Muncie seed 5354).** `Ras.exe` reads `.g##` numbers at x87 extended precision: the exact decimal is rounded to 64 bits and then to double. `409870.786106132` becomes one double below the correctly rounded value, and HEC-RAS also produced that value when compiling Muncie from text with no HDF. `gtext::parse_hec_f64` does this for every fixed-width field.
  - With the rule, 0 of Muncie's 10,782 seed fields differ from HEC's centres; the correctly rounded parse differs in 1.
- **The rows above** use the fixed binary `e97eb45a…` (commit `3613c24`).

**Provenance.**

- **HEC-RAS:** `Ras.exe` 7.0.1, `C:\Program Files (x86)\HEC\HEC-RAS\7.0.1`.
- **RAS Commander:** 0.124.0 (PyPI) in `%LOCALAPPDATA%\CLB\work\venv-fm701x`.
- **HEC-RAS calls:** only `GeomPreprocessor.run_geometry_preprocessor`, `RasPlan.update_simulation_date` and `RasCmdr.compute_plan`. TCU status was `accepted=True` before and after every run, and `accept()` was not called.
- **Projects:** `RasExamples.extract_project` from `Example_Projects_7_0.zip` (SHA-256 `fac04f07…d523`).
- **Runs:** a local evidence folder.
- **Driver:** a scratch copy of `tools/e2e_acceptance.py` with `Path.absolute()` in place of `Path.resolve()`. `resolve()` turns the mapped `H:` drive into a UNC path, and `Ras.exe` 7.0.1 then starts interactively instead of computing. TEMP was on a local disk for the same reason.

### Residuals (v4)

- **Weise_2D (SI, 0–16 m flume).** Its real cell centres differ from the seeds in 1963 of 2702
  rows, by up to 8 ulps. No single translation offset of the seeds reproduces them; the
  offsets tried included the TIN frame with and without the perimeter ratio, and every
  2e-5-spaced offset in [-1, 1]. Its numbering differs too.
  - The 6.6 file showed the same centre offsets, so this is not specific to 7.0.1.
  - The likely cause is x87 arithmetic in more of the TIN than the in-circle test, visible
    only at these small magnitudes. Resolved in v5: the TIN frame fixes the centres, and the
    in-circle storage model fixes the numbering; see
    [x87 in-circle storage (v5)](#x87-in-circle-storage-v5).
- **`Math.Pow`.** Closed where the runtime routine is available; see
  [`Math.Pow` emulation](#mathpow-emulation-legacynetpow). Elsewhere it is exact outside the
  midpoint band and counted inside it.
- **Parallel line crossings: not deterministic in HEC-RAS under x87.**
  - The self-intersection search evaluates its spatial bins in a `Parallel.ForEach`.
  - Each thread collects into its own list. The lists are then concatenated in thread order,
    and the first entry of each segment pair is kept.
  - Our measurement, in a 32-bit .NET Framework process with the main thread's x87 precision
    control set to 64 bits: thread-pool workers ran at 53 bits.
  - The share of items the main thread took varied from run to run: per 64-item loop it took
    16, 49, 56 or 7 items in one run, and 26, 16, 35 or 37 in another.
  - At 53 bits the x87 unit rounds like double arithmetic. So in `Ras.exe` (32-bit, up to 5500
    cells) a crossing's point is the x87 value or the double value, depending on which thread
    evaluated its bin. The list order varies too.
  - No implementation can reproduce a run-dependent result.
  - `construction::Lines` finds crossings by HEC's rule: the segment intersection test with its 1e-6
    parameter tolerance, the point from the unclamped `t1`, and back-and-forth spikes
    excluded. It orders them by segment pair; the rules for crossing and nearly coincident
    lines are in [line-crossings.md](line-crossings.md).
  - With x87 arithmetic it computes each crossing both ways. `legacy-compare` reports the
    crossings whose point differs ("depend on Ras.exe's thread scheduling"), and those are
    the cases where HEC-RAS's own mesh can differ from run to run.
  - No corpus or qualification area has one.
- **Disconnected clipped cells:** resolved in v5.

## v3 (HEC-RAS 7.0.1 triangulation order)

v3 adds the order in which HEC-RAS builds the mesh. HEC-RAS numbers faces and facepoints by
walking its own Delaunay TIN. That order decides three things:
- which of a cell's facepoints snaps to a breakline first;
- how the perimeter split proceeds;
- which of two conflicting short faces collapses.

v3 re-implements the TIN bookkeeping. It also corrects which lines are enforced:
refinement-region boundaries are not mesh lines in HEC-RAS's saved-point compile.

Results:

- **All 29 reference areas of v2 are exact cell for cell** from HEC-RAS's stored seeds (v2: 25).
  g08, g09, g11 and s6 are closed.
- **Six new HEC-RAS 7.0.1 runs.** Four produced meshes, and all four are exact. They qualify
  non-default refinement-region settings, RAS Mapper's region-ring enforcement, a RAS Mapper
  regeneration of a real HEC example area, and HEC-RAS's own compile from text. The other two
  were refused by RAS Commander before meshing.
- **Two eBFE-derived areas** (HUC 12090301, built by HEC-RAS 7.0.1) of 191,810 and 1,511,766
  cells, with 895 and 899 breaklines, are both exact.
- **Seeds.** RAS Mapper 7.0.1's seeds are reproduced point for point and in order on every
  synthetic area. On the 191,810-cell eBFE area they match 189,423 positions.
- **Speed.** Perimeter queries no longer scale with the perimeter's vertex count. The
  191,810-cell area runs end to end in 7.4 s instead of 24.4 s.

## Evidence and method

- **How the rules were found.** Some rules were identified by inspecting HEC-RAS program
  files and its behavior while running, then checked against HEC-RAS results. The programs
  inspected were HEC-RAS 7.x, mainly its RAS Mapper library. For some rules our records
  don't say how they were found. This repository contains no HEC program code or listings,
  and HEC did not review, approve or endorse this work.
- **Qualification.** The mesher's output is checked against meshes that HEC-RAS 7.0.1 or RAS
  Mapper 7.0.1 wrote. These rules came from inspection and no HEC-RAS result fully confirms them:
  - the upper limit of 0.25 on the Min Face Length Ratio, and widening that ratio from
    single precision before use (both assumptions);
  - the floating-point state HEC-RAS programs leave for .NET's `Math.Pow` (assumption);
  - that the mesher did not change from HEC-RAS 7.0.1 to 7.0.2 (partly confirmed, on one
    geometry).
- **Refuted rules.** Where the inspection and the output disagreed, the output decided; see
  the region-boundary correction below.
- **Direct check of the order.** HEC-RAS writes each cell's faces in construction order
  (`Cells Face and Orientation Values`). It writes each face's creating cell as that face's
  first cell (`Faces Cell Indexes[:, 0]`). From these, the fixture gives HEC's face 0 of every
  cell and HEC's cell initialization order. The TIN emulation is therefore checked directly,
  not only through the final mesh.
- **New HEC-RAS 7.0.1 runs** use RAS Commander APIs only; see
  [Provenance of the v3 HEC-RAS runs](#provenance-of-the-v3-hec-ras-runs).

## HEC-RAS 7.0.1 triangulation order (`src/legacy/mesh_tin.rs`)

HEC-RAS builds the mesh TIN from the seeds alone, with an incremental Bowyer–Watson
triangulation. The emulation reproduces its triangle indices:

1. **Frame.**
   - Start from the seed extent.
   - Widen it to at least 10 × the TIN filter tolerance and to an aspect ratio of at least 1/8.
   - Join it with the perimeter extent. With fewer than 100, 1000 or 10000 seeds, the
     perimeter extent is first scaled about its centre by 3, 2 or 1.1.
   - Translate coordinates so the frame's lower-left corner is the origin.
2. **Super points.** Eight points on an octagon around the frame, offset by 5% of its larger
   side, and six fixed triangles. The fan depends on whether the frame is wider than tall.
3. **Insertion** of the seeds in index order:
   - Point location walks from the triangle found last. It steps across the edge with the most
     negative orientation and stops when the step would return to the previous triangle.
   - The cavity grows depth first, with a stack, into neighbours whose circumcircle contains
     the point. The test is inclusive, in plain `f64`, with the centre computed from the
     triangle's first vertex. A few axis-collinear configurations are excluded.
   - Boundary edges are listed starting from the most recently deleted triangle, edges 0, 1
     and 2 of each.
   - New triangles `(edge start, edge end, point)` reuse the deleted slots last in, first out,
     then append.
4. **Cells and faces.**
   - Triangles are scanned by index. A cell is initialized at the first triangle containing
     its seed.
   - Its face list runs counter-clockwise from the edge that leaves that triangle on its
     clockwise side.
   - Faces are numbered as cells are initialized. A face belongs to the cell initialized
     first.

The mesher keeps its geometric construction from v2 and takes only the order from the
emulation:
- every cell ring is rotated to start at HEC's face 0;
- facepoints are created, and therefore magnetized, in that order;
- the collapse passes select conflicting short faces in HEC's global face order.

| Check against HEC's written order | Result |
|---|---|
| g01 BaldEagleCr (87,039 cells), face 0 of every cell | 87,039 / 87,039; 0 inversions among the 174,461 interior faces |
| g08, g09, g11, Muncie, s2, s5 | face 0 of every cell, except cells that a later collapse changed |
| s3, s4, s6, s8, with the HDF cell centres as input | face 0: 1062/1062, 640/640, 1201/1201, 548/548; cell order identical |

**The TIN's input is the HDF cell centres.** RAS Mapper sometimes builds a mesh from points it
has just generated. In that case:
- the HDF `Cells Center Coordinate` carries full precision, while the `.g##` text keeps 8
  decimals;
- breakline offset rows form exact rectangles, so their diagonals depend on those last digits.

With the text seeds, s3, s4, s6 and s8 have the right cells but a different face order. With
the HDF centres the order is identical. `legacy-compare --seeds centers` meshes from the
centres. The geometry is the same either way.

`Math.Pow(x, 2)` on .NET Framework is not always the correctly rounded `x * x`. It differs by
one ulp for about 0.2% of arguments. Substituting the platform `pow` changed no triangle on the
corpus, so the portable product is used.

## Enforced lines: region boundaries are not mesh lines

v2 read RAS Mapper's `GetEnforceableBreaklines` and enforced region boundaries as mesh lines.
The written meshes show that the paths HEC-RAS users take do not:
- **HEC-RAS 7.0.1's saved-point compile** reads the seeds from text, which has no region
  polygons.
- **`GeomMesh.generate`** (RAS Commander 0.124.0) passes only breaklines and structures to
  RAS Mapper's mesher, unless `refinement_region_constraints=True`.

With the region rings removed, s6 is exact (v2: 1185/1201) and s5 stays exact. Run v3a uses
`refinement_region_constraints=True`, which is RAS Mapper's own behavior; it is exact only with
region boundaries enforced.

- `legacy::compare::enforced_lines`, the pipeline's line set, is now the breakline parts
  followed by the structure centerlines.
- `enforced_lines_with_regions` and `legacy-compare --enforce-region-boundaries` give RAS
  Mapper's set.

## Seed generation additions

- **Refinement-region settings.** Perimeter Spacing, Far Spacing and Near Repeats other than
  the defaults are now qualified. RAS Commander's `GeomMesh.replace_refinement_regions` (0.100
  and later) authors them, so no new API was needed.
  - v3b (10 / 35 / 1): 1744/1744 seeds in order; the mesh is exact.
  - v3c (15 / 80 / 2, with a breakline): RAS Mapper's 1581 seeds in order. The other 8 stored
    seeds come from RAS Commander's `MaxFaces:midpoints` repair. The mesh is exact from stored
    seeds.
- **SA/2D connection centerlines (`LegacyMeshSettings::connection_lines`): qualified.**
  - Every `Geometry/Structures` row with `Type = Connection` is a temporary breakline after the
    breaklines. Each uses its own `Cell Spacing Near/Far`, `Near Repeats` and `Protection
    Radius`; unset spacings default as for a breakline. In the mesh, the connection
    centerline is enforced like a breakline, after the breaklines.
  - `GeomLateral.set_connection` wrote the connections; see
    [Seed-generation qualification runs](#seed-generation-qualification-runs-2026-11-21).
  - The connection rows had unset near and far spacing and `Near Repeats` = 1.
  - Runs sg_a and sg_b: RAS Mapper's seeds in order, and every HDF table byte-identical.
- **Hexagon option (`SeedOptions::hexagon`, `hexagon_regions`): not a HEC-RAS 7.0.1
  behavior.** RAS Mapper 7.0.1 adds a "Generate as Hexagon" column to the 2D area layer, but:
  - the column is not a managed (saved) attribute;
  - loading a geometry resets it to false for every area;
  - the generated seeds do not change with it.

  7.0.1 therefore always generates the rectangular lattice, and no run can produce a
  hexagonal one. The option stays a fast-mesh extension; keep it off to match HEC-RAS.
- **Multi-part breaklines: qualified.** The `.g##` text has no part field, so parts exist only
  in the compiled HDF. RAS Commander's new `GeomMesh.set_breakline_parts` writes them; see
  [RAS Commander findings](#ras-commander-findings).
  - **Seeds:** RAS Mapper generates each part as its own line. When an HDF breakline row has
    several parts, `settings` now takes its points and parts in place of the text's single
    line.
  - **Mesh:** RAS Mapper merges the constraint features with
    the multipart-line merge, which makes one part per feature. A
    multi-part breakline is therefore enforced as one line, and the gap between its parts is a
    segment of it. `compare::feature_line` does the same.
  - Runs sg_e and sg_f: RAS Mapper's seeds in order, and RAS Mapper's own mesh byte-identical.
  - `Ras.exe`'s compile from text then writes the text's single-part line back to the HDF. In
    sg_e it also rebuilt the mesh from the text; that mesh is byte-identical too.
- **Multi-part refinement regions: qualified.** `GeomMesh.replace_refinement_regions` now
  writes a `MultiPolygon` as one multi-part region.
  - **The ring.** RAS Mapper 7.0.1 does not keep the parts. It holds the row as one ring: all
    stored points in order, reversed because the ring is counter-clockwise, and closed. Two
    parts become a "keyhole" ring: part 2 reversed, then part 1 reversed, joined by a slit that
    runs from part 2's first point to part 1's first point and back.
    `settings::rasmapper_region_ring` reproduces it, and RAS Mapper saved exactly that ring in
    every run.
  - **Seed generation** treats the ring like any region. Its clearing is RAS Mapper's own
    construction, reproduced exactly; see
    [Point clearing: RAS Mapper's construction](#point-clearing-ras-mappers-construction).
  - **Results.** All six two-part region runs (sg_c, sg_d, sg_g, sg_h, sg_i, sg_j) reproduce
    RAS Mapper's seeds point for point and in order, and all their meshes are byte-identical.
    - In sg_c, sg_d and sg_h, RAS Commander's `MaxFaces` repair appended 2, 6 and 6 midpoints.
    - In sg_g, its `DuplicatePoints` repair removed 4 generated points.
    - Removing or appending those gives the stored lists exactly.

### Point clearing: RAS Mapper's construction

RAS Mapper 7.0.1 clears existing points around each line and region boundary, one side at a
time. The clearing rules below reproduce RAS Mapper's output, and the Clipper library is
ported.

A point is cleared when all of these hold:

- it is within reach of a discretized segment (end chords per `SpecialSegmentCheck`);
- it is inside the perimeter;
- it lies in a non-deleted triangle of the side's **removal TIN**.

The removal TIN is built as follows.

1. **Removal polygon** (`legacy::point_clearing`), with Clipper:
   - polyline: the NonZero union of a square-capped buffer at `1.1 x` the first row offset and
     a butt-ended buffer at the reach;
   - region: the ring buffered by `+reach` (outside) or `-reach` (inside), kept as parts beside
     the ring, with no union.
   - Every call scales by 1000 with truncation, passes points in reverse order, and passes each
     polygon as one path of all its points.
2. **Clearing TIN** (`legacy::clearing_tin`), as RAS Mapper's Delaunay triangulation builds it:
   - Bowyer–Watson insertion of the polygon points (the construction `mesh_tin` already
     emulates);
   - enforcement of every polygon edge, with Steiner points at crossed edges;
   - a flood fill that labels triangles from the super-point triangles. With several parts it
     inverts the label across each flagged edge, and the first visit decides.

The flood fill is where RAS Mapper departs from the polygon:

- A slit's forward and backward copies are one TIN edge, so each slit endpoint lies on three
  flagged edges.
- The labels around such a vertex cannot all be consistent, and the visiting order decides.
  Whole stretches of the removal polygon then come out deleted, and their points are kept.
- The same happens for line buffers with holes.
- Reproducing the TIN's triangle numbering and stack order reproduces the result exactly.

**Clipper.** HEC-RAS 7.0.1 ships `clipper_library.dll`:

| Property | Value |
|---|---|
| Author | Angus Johnson, "Copyright 2010-14" |
| File version | 1.0.0.0 |
| SHA-256 | `eda05d37…8984` |
| Size | 61,440 bytes |
| Licence | Boost Software License 1.0 |
| Release | 6.2.x, consistent with 6.2.1 (October 2014) |
| Open paths | disabled (built without `use_lines`) |

- **Release markers.** It has `FixupFirstLefts2` but not `FixupFirstLefts3`, no maxima list,
  the `HorzSegmentsOverlap(long, …)` signature and a linked-list scanbeam.
- **Not 6.4.2.** `pyclipper` and `clipper-sys` bundle 6.4.2, whose horizontal processing
  differs.
- **Settings.** `ClipperOffset` defaults (MiterLimit 2, ArcTolerance 0.25, unused by square
  joins) and `JoinType.jtSquare`. Ends are `etOpenSquare`/`etOpenButt` for lines and
  `etClosedPolygon` for regions.
- **The port.** `legacy::clipper` ports the parts RAS Mapper uses and keeps the licence text
  in the file (Clipper 6.x, Boost Software License 1.0).
- **Exactness.** Our own C# probe ran the bundled DLL on 3314 cases, and the port's output is
  identical on every one:
  - both buffers of all 899 eBFE Cummins2D 1 m breaklines;
  - the region rings;
  - 1500 random cases with horizontal edges, duplicate points and self-intersections.
- **The hosting process matters.** `List.Sort` orders the intersections of a scanline, and
  .NET Framework picks its algorithm by the host's target framework:
  - **RAS Mapper** targets 4.7.2 and gets the introspective sort.
  - **A pythonnet host** has no target framework and keeps the pre-4.5 depth-limited
    quicksort. That is how RAS Commander's `GeomMesh.generate` runs RAS Mapper's library.
  - **Effect.** The two order equal keys differently, which can rotate a Clipper result's
    starting vertex and so change the TIN.
  - **In fast-mesh.** `clipper::NetSort` provides both, and `seeds::Clearing` defaults to the
    pythonnet order of our references. The port matched the DLL in both modes (3314/3314 each).

**The triangulator** reproduces the insertion order and tie-breaking of RAS Mapper's own
Delaunay triangulation, which is not a bundled third-party library.

**Unchanged elsewhere.** No fixture of `inputs-v3`, `inputs-v4` or the earlier qualification
runs changes its generated seeds. The analytic bands remain as `Clearing::Analytic`.

### Line-end extra points: RAS Mapper's spatial-bin query

The line-end extra-point check drops a polyline's extra point before its first chord
(or after its last) when a segment of another line lies within `2 near` of that end. It finds
the candidates with a point query on a segment spatial index (a point query on the spatial index), so only segments filed in the end's own bin are tested:

- **Grid.** The grid spans the perimeter's extent with `max(1, min(4096, round(segments /
  32)))` bins over all discretized line segments. the bin-raster sizing rule sizes it with
  `rows = floor(sqrt(n / a))`, `cols = floor(sqrt(n / a) * a)` and `a = width / height`, a
  cell of `max(height / rows, width / cols) * 1.01`, centred on the extent.
- **Filing.** Each segment is filed in the cells of its four-connected grid walk
  (segment rasterization).

`seeds701::SegmentBins` reproduces the index, and step 2 now queries it. fast-mesh
previously tested every line within `2 near`, which dropped end points that RAS Mapper
adds. The change reproduces 14 such seeds on eBFE Cummins2D 1 m, and 2 on the low-detail
area. No other fixture's seeds change.

### eBFE Cummins2D: seed generation reproduced

Before, fast-mesh generated 1,510,440 seeds for Cummins2D 1 m. RAS Mapper had generated
1,511,693, and HEC-RAS stored 1,511,766 after RAS Commander's repair removed one and appended
74 midpoints.

**The inputs were never the issue.** The fixture and RAS Commander's receipt show the same
899 breaklines:

- retained coordinate difference 0.0;
- near = far = 200 ft and 0 repeats;
- no refinement regions, structures, SA/2D lines or grid anchor;
- one `GeomMesh.generate` call.

The 1253 missing seeds had three causes:

| Seeds | What they were | Cause | Fixed by |
|---|---|---|---|
| 14 | line-end extra points | the spatial-bin end rule | `seeds701::SegmentBins` (above) |
| 1220 | lattice points RAS Mapper did not clear, along the 12 lines whose 250 ft butt buffer has a hole (lines 8, 26, 73, 84, 89, 116 lose most of their band) | the removal TIN's labelling | the exact clearing |
| 19 | lattice points in square-join corners at sharp turns | Clipper's positive-winding union cuts those corners | the exact Clipper port |

**Cummins2D 1 m now:**

- fast-mesh generates 1,511,693 seeds, RAS Mapper's list in order;
- the stored list is that list with index 1,396,035 removed (the point the receipt names) and
  74 midpoints appended;
- the largest difference, 5e-8 ft, is the stored text's 8-decimal rounding;
- generation takes 25 s (22 s with the analytic bands).

**Cummins2D low detail** (191,810 cells, SI; near 75 m, far 200 m) is also reproduced:

- fast-mesh generates 189,527 seeds in RAS Mapper's order (before: 189,426);
- RAS Commander's `GeomMesh.generate` then appended 1910 + 338 + 28 + 8 + 2 = 2286
  `MaxFaces` midpoints;
- a later polygon repair removed three generated points (indices 473, 149,955 and 166,143);
- taking those out and appending the midpoints gives the stored list, with a largest
  difference of 5e-9;
- the 99 lattice points that the analytic bands cleared wrongly are now kept.

### Seed-generation qualification runs (2026-11-21)

**Method.** The runs below use only RAS Commander APIs:

- `GeomStorage.set_2d_flow_area_perimeter`, `GeomBcLines.replace_bc_lines`,
  `GeomLateral.set_connection`, `GeomStorage.replace_breaklines` and
  `GeomMesh.write_computation_points` (placeholder lattice);
- `GeomPreprocessor.run_geometry_preprocessor` (compile);
- `GeomMesh.replace_refinement_regions` and `GeomMesh.set_breakline_parts`;
- `GeomMesh.generate`;
- `GeomPreprocessor.run_geometry_preprocessor` again.

The base is the Chippewa_2D example with a 1800 x 900 ft rectangular perimeter at 50 ft,
as in v3c.

| Run | Features | Cells | Seeds in order | HDF tables exact (host / seeds) |
|---|---|---|---|---|
| sg_a | internal SA/2D connection (3 points) | 641 | 641 / 641 | 15/15 (Ras.exe / stored) |
| sg_b | connection and breakline (near 10) | 970 | 970 / 970 | 15/15 (Ras.exe / stored) |
| sg_c | two-part region, dx 20 | 1599 | 1597 / 1597 (+2 repair) | 15/15 (Ras.exe / stored) |
| sg_d | the same with 15 / 80 / 1 | 2106 | 2100 / 2100 (+6 repair) | 15/15 (RAS Mapper / centres) |
| sg_e | two-part breakline (near 10) | 1036 | 1036 / 1036 | 15/15 RAS Mapper mesh (RAS Mapper / centres); 15/15 Ras.exe text compile (Ras.exe / stored) |
| sg_f | two-part breakline, bent (15 / 60 / 1) | 1114 | 1114 / 1114 | 15/15 (RAS Mapper / centres) |
| sg_g | two-part region, slit between the parts | 1661 | 1665 / 1665 (−4 repair) | 15/15 (Ras.exe / stored) |
| sg_h | the same with 15 / 80 / 1 | 2201 | 2195 / 2195 (+6 repair) | 15/15 (Ras.exe / stored) |
| sg_i | two-part region, parts touching at the joining vertex | 1346 | 1346 / 1346 | 15/15 (Ras.exe / stored) |
| sg_j | the same with 15 / 80 / 1 | 1767 | 1767 / 1767 | 15/15 (Ras.exe / stored) |

- **Which mesh survives.** `Ras.exe` kept RAS Mapper's mesh when the area's `Data Date`
  matched the text (sg_d, sg_f). Otherwise it rebuilt the mesh from the generated text seeds,
  as in sg_c and sg_e, where the stamps differed by one or two seconds.
- **sg_e's RAS Mapper mesh** therefore comes from the HDF saved right after
  `GeomMesh.generate`. Its `Cell Points` still held the placeholder lattice, so the fixture
  takes its seed list from the final file.
- **Multi-part breakline fixtures** carry the parts from that same post-generate HDF, because
  the final file holds the text's single-part line.
- **Tests.** `seed_generation_matches_ras_mapper_in_order` (`FAST_MESH_SEEDGEN_DIR`) and
  `legacy_tables_match_reference_byte_for_byte` (`FAST_MESH_REFERENCE_DIR`) both pass on the
  fixtures.

**Provenance.**

- **HEC-RAS:** `Ras.exe` 7.0.1, `C:\Program Files (x86)\HEC\HEC-RAS\7.0.1`. TCU status was
  `accepted=True` before and after every run, and `accept()` was not called.
- **RAS Commander:** `main` with the multi-part authoring change (gpt-cmdr/ras-commander#883,
  branch `feat/multipart-mesh-features`), installed in editable mode in a task-local venv.
- **Fixtures:** a local evidence folder.
- **Runs:** a local evidence folder.
- **Local disk for sg_c to sg_j.** On the mapped `H:` drive, RAS Commander's post-run
  validation could not open the new geometry HDF ("Permission denied"), and its rollback
  removed the file. So sg_c to sg_j ran on a local disk, and their run folders were copied
  to `H:` afterwards.
- **`preprocess_success = False`** in those runs is gpt-cmdr/ras-commander#881: `Faces
  Perimeter Values` is empty in the native output. HEC-RAS's compute messages end in
  "Finished Processing Geometry".

## Results (v3)

Exact = sides and vertices within 1e-6 (projected units); cells correspond by seed.

- **v2 stored / v3 stored:** the mesh built from HEC's stored seeds with the default line set.
- **v3 seeds:** generated / stored matched / same index.
- **v3 e2e:** the mesh built from our generated seeds, as exact cells / cells with a matched
  seed.

| Area | Cells | v2 stored | v3 stored | v3 seeds (gen / matched / same index) | v3 e2e |
|---|---|---|---|---|---|
| 6.2 193 / 194 / LockHaven / Upstream2D | 974 / 1191 / 1955 / 5330 | exact | exact | 977/974/30; 1191 all; 6.x; 5330 all | 972/974; 1191; –; 5330 |
| 6.3b2 and 7.0.1 Muncie | 5391 | 5391 | 5391 | 6.x seeds | – |
| 7.0.1 g01 BaldEagleCr | 87,039 | 87,039 | 87,039 | 6.x seeds (425 matched) | – |
| 7.0.1 g08 BaldEagleCr | 14,206 | 14,204 | **14,206** | 6.x seeds | – |
| 7.0.1 g09 BaldEagleCr | 18,066 | 18,064 | **18,066** | 6.x seeds | – |
| 7.0.1 g11 BaldEagleCr | 3359 | 3351 | **3359** | 3280 / 3271 / 875 | 3040/3271 |
| 7.0.1 g11 Upper 2D; Chippewa; Davis area2 / DS Channel; Weise | 1066; 354; 2705 / 11; 2702 | exact | exact | as v2 | as v2 |
| Muncie, no breaklines (`m04_nobl_nohdf`) | 5391 | 5391 | 5391 | – | – |
| s1–s5, s7, s8 (RAS Mapper 7.0.1) | 548–1127 | exact | exact | all, in order¹ | all exact¹ |
| s6, region + 10 ft line | 1201 | 1185 | **1201** | 1201 / 1201 / 1201 | **1201** |
| v3a, s6 with region rings enforced (`refinement_region_constraints=True`) | 1201 | – | 1185; **1201** with `--enforce-region-boundaries` | 1201 all | 1185 |
| v3b, region with Perimeter Spacing 10, Far 35, Near Repeats 1 | 1744 | – | **1744** | **1744 / 1744 / 1744** | **1744** |
| v3c, region (15 / 80 / 2) + 10 ft line | 1589 | – | **1589** | 1581 / 1581 / 1581² | 1553/1581² |
| v3e, g11 Upper 2D Area regenerated by RAS Mapper 7.0.1 | 1067 | – | **1067** | **1067 / 1067 / 1067** | **1067** |
| v3f, s6 compiled by Ras.exe from text (HDF set aside) | 1201 | – | **1201** | not comparable³ | – |
| eBFE 12090301 Cummins2D, low detail (SI, 895 breaklines) | 191,810 | error⁴ | **191,810** | 189,426 / 189,423 / 1168 | 180,675/189,423 |
| eBFE 12090301 Cummins2D, 200 ft cells / 1 m terrain (US, 899 breaklines) | 1,511,766 | error⁴ | **1,511,766** | 1,510,440 / 1,510,439 / 36,035 | `DisconnectedCell`⁵ |

¹ s2: RAS Mapper produced exactly our 629 seeds. The other 2 come from RAS Commander's repair
tier, and e2e is 622/629, as in v2.
² RAS Commander added 8 seeds (`MaxFaces:midpoints(+4pts)` twice).
³ The region polygons were lost with the HDF, so seeds cannot be regenerated from the text.
⁴ v2 stopped with `InconsistentClipping`; see "Sliver edges" below.
⁵ One cell built from our generated seeds has a disconnected clipped region. HEC-RAS's stored
set has 1,326 more seeds than v3 generated (1,511,766 − 1,510,440). RAS Commander's repair did
not add 1,326 seeds: it removed 1 (this cell's seed) and added 74 midpoints, a net of +73. The
other 1,253 were seeds RAS Mapper generates that v3 did not, a seed-generation gap. That gap is
closed: fast-mesh now generates RAS Mapper's 1,511,693 seeds in order (see
[eBFE Cummins2D: seed generation reproduced](#ebfe-cummins2d-seed-generation-reproduced)).
Since v5 the verdict for the v3 seeds is HEC's own, `FacePerimeterConnection { cells:
[1394915] }` (see [v5](#v5-disconnected-clipped-cells-holes-and-multi-part-perimeters-weise-centres)).
`mesh --repair` removes the same point as RAS Commander and adds its 74 midpoints; see
[mesh-repair.md](mesh-repair.md) and [corpus-results.md](corpus-results.md).

- **Adjacency.** Real-real adjacency is identical to HEC-RAS on every area: no adjacency exists
  on only one side.
- **Validity.** The validator reports 0 errors on every generated mesh, and no cell has more
  than 8 sides.
- **eBFE source.** The eBFE areas are a model built from FEMA eBFE inputs with HEC-RAS 7.0.1.
  They are used read-only from a local evidence folder (source HDF SHA-256
  `48f19722…55fd` and `5306787a…360a`).
- **eBFE seed order.** On the eBFE areas our seeds match RAS Mapper's in position, but most
  indices differ. RAS Commander's region and repair ordering is a likely cause; this was not
  investigated.

**Sliver edges.** Next to a sliver triangle on the hull, merged circumcentre classes can move a
Voronoi edge off its seeds' bisector. v2 then stopped with `InconsistentClipping`, which
happened on the eBFE areas. v3 takes the edge's left and right cells from the triangulation's
orientation instead, and both areas are exact. `BuildStats::topological_sides` counts these
edges.

## Performance

The 2026-11-21 corpus benchmark (14 areas from 354 to 1,511,766 cells, median of 3, with stage split, peak RAM and HEC-RAS 7.0.1 compile times, on a shared and fully loaded host) is in [benchmarks](benchmarks.md); per-area exactness is in [corpus-results](corpus-results.md). The table below is the v3 measurement.

Measured with a release build, one thread, on a Windows 11 workstation. The end-to-end time is
`legacy-compare`, which includes reading the JSON fixture, seed generation and the comparison.
`legacy-compare` prints `timings_ms` and `generation_ms`.

| Area | Cells | Mesher (v2 → v3) | Seeds (v2 → v3) | End to end | Peak RAM |
|---|---|---|---|---|---|
| g01 BaldEagleCr | 87,039 | 1.3 s → 0.9 s | 0.2 s | 2.3 s | – |
| Cummins2D low detail | 191,810 | 10.9 s → 2.9 s | ~11 s → 2.1 s | 24.4 s → 7.4 s | 0.2 GB |
| Cummins2D 1 m | 1,511,766 | – → 28 s | 85 s → 20 s | 214 s → 68 s | 2.8 GB |

Every hotspot was O(cells × perimeter vertices) or worse:
- the point-in-polygon and distance-to-perimeter tests for every circumcentre and Voronoi edge;
- the clip loop over every perimeter segment;
- seed clearing over every point for every line;
- an O(n²) blanking scan.

`src/legacy/ringindex.rs`, a uniform-grid segment index, and point grids replace them. Results
are identical: the same predicates run on provable supersets, in ascending order.

Mesher time now grows about linearly: 2.9 s for 191,810 cells, 28 s for 1,511,766. The largest
remaining stage at 1.5M cells is the TIN order (6 s).

## Residuals

- **Order in collapsed cells.** A handful of cells per area (14 in g11 and in Muncie) have a
  face 0 that differs from HEC's, after magnetization collapsed one of their faces. Their cells
  are exact.
- **s1 face order.** 65 cells of s1 have a different face 0 even though its stored seeds equal
  the HDF centres and every test there is exact. The cause is unknown; the cells are exact.
- **Seed generation** reproduces RAS Mapper on every qualification run and on both eBFE
  Cummins2D areas; see [Point clearing](#point-clearing-ras-mappers-construction). The hexagon
  option is not a HEC-RAS 7.0.1 behavior.
- **Unsupported:** holes, multi-part perimeters, and cells whose clipped region is
  disconnected (all three supported since v5).

## RAS Commander findings

- **gpt-cmdr/ras-commander#882** (open, not merged).
  - `GeomMesh.generate`'s pre-mesh containment gate audited every breakline of the geometry
    against the selected area. Any multi-area geometry failed: for example g11 Upper 2D Area
    failed on the other area's three breaklines.
  - The fix skips breaklines that do not touch the area.
  - It adds an opt-in `allow_boundary_connections` for SA/2D connections, which lie on the
    perimeter.
  - Run v3e used the PR branch.
- **gpt-cmdr/ras-commander#881** (empty `Faces Perimeter Values`) is still open. Its contract
  failure is why the harness reports `preprocess_success = False` for runs whose meshes HEC-RAS
  wrote correctly.
- **Region properties.** `GeomMesh.replace_refinement_regions` authors every native region
  property; `add_refinement_region` covers dx and dy only.
- **gpt-cmdr/ras-commander#883** (open, not merged). It adds `GeomMesh.set_breakline_parts`
  (one breakline as a multi-part polyline in the compiled HDF), and it makes
  `replace_refinement_regions` accept a `MultiPolygon` as one multi-part region. Runs sg_c to
  sg_j used the PR branch.

## Provenance of the v3 HEC-RAS runs

- **Software.**
  - RAS Commander 0.124.0 from PyPI, in `%LOCALAPPDATA%\CLB\work\venv-fm701x`.
  - For v3e, and for the refused v3d and v3g, `PYTHONPATH` pointed at a clone of the #882
    branch.
- **HEC-RAS.** `Ras.exe` 7.0.1, SHA-256 `ce2ca395…2985`.
- **TCU.** `RasTcu.status(ras_version="7.0.1")` returned `accepted=True` before and after every
  run. `accept()` was not called, and no prompt appeared or was clicked.
- **Harness.** `%LOCALAPPDATA%\CLB\fm701y\exp.py`, with its specs in `fm701y\specs\`. Each run's
  `evidence.json` is in `fm701y\runs\<run>\`.
- **Sources.** The extracted HEC examples in `%LOCALAPPDATA%\CLB\fm701\src`. Each run used a
  copy, which was deleted after its fixtures were exported.
- **Fixtures.** `%LOCALAPPDATA%\CLB\fast-mesh-fixtures\inputs-v4\ras701-experiments-v3\<run>\`
  and `inputs-v4\ebfe\`.

Runs v3a, v3b, v3c and v3f use v2's synthetic Chippewa rectangle and API sequence (below), with
these changes:

| Run | Change from v2's s6 | `GeomMesh.generate` | Cells | Input `.g01` | Output `.g01.hdf` |
|---|---|---|---|---|---|
| v3a_s6_regionlines | `refinement_region_constraints=True` | no fixes | 1201 | `eb5703a3…` | `111d74b5…` |
| v3b_region_props | no breakline; `replace_refinement_regions` (10, 35, 1) | no fixes | 1744 | `c09791a2…` | `13b49741…` |
| v3c_region_props_bl | `replace_refinement_regions` (15, 80, 2) | `MaxFaces:midpoints(+4pts)` ×2 | 1589 | `c3a97593…` | `aa3d7e8b…` |
| v3e_upper2d_regen | g11 copy; `mesh_name="Upper 2D Area"`, `allow_boundary_connections=True` (#882) | no fixes | 1067 | `a2519e35…` | `6f7409e6…` |
| v3f_s6_textcompile | as s6, but the HDF is set aside before the final preprocess | no fixes | 1201 | `19b58ee4…` | `602673cd…` |

v3d (g06 LockHaven) and v3g (g09 BaldEagleCr) were refused by the containment gate and wrote
nothing. The full hashes are in each `evidence.json`.

## HEC-RAS 7.0.1 construction and seed rules (from v2, still current)

### Mesh construction from seeds (`src/legacy/mod.rs`, `src/legacy/construction.rs`)

The Delaunay triangulation, Voronoi edges and perimeter clipping are unchanged from v1. After
that, the default pipeline (`LegacyOptions::hec_pipeline`) follows HEC-RAS's order. The v1
pipeline is kept behind `--v1-pipeline`.

1. **Short faces are never built.** A Voronoi edge gets no face when it is shorter than
   `Min Face Length Ratio` × the distance between its two seeds and both circumcenters lie
   inside the perimeter. The perimeter is buffered inward by 1/10 of the TIN filter tolerance
   `min(0.1 ft or 0.03 m, 1e-4 × perimeter diagonal)`. The ratio is clamped to [0.05, 0.25].
   Implemented as a circumcenter merge.
2. **Interior facepoint position.** A facepoint is the circumcenter of three seeds: the
   lowest-index cell around the facepoint, and that cell's two neighbours across its faces at
   the facepoint. On HEC's own topology this reproduces every interior facepoint off the
   enforced lines:
   - Muncie without breaklines: 5402 of 5402.
   - Chippewa, whose 354 hand-placed seeds form long merge chains: 382 of 382.
   - LockHaven and Weise: all.

   v1's equidistant rule and its 18 ft Chippewa errors are gone.
3. **Perimeter facepoints of merged edges.** These lie at the first perimeter crossing of the
   ray from the two seeds' midpoint along their bisector (HEC's `Project`), not on the line
   through merged circumcenters. This fixed LockHaven's hand-placed seed 1954 and the last
   Chippewa cell.
4. **Perimeter split.** The rule applies to each perimeter cell, in index order. While the
   cell has fewer than 8 facepoints and its true area (with the perimeter's intermediate
   points) is at least 1.2 × the area of its facepoint polygon, the intermediate point that
   gives the largest polygon becomes a facepoint, provided that polygon is also at least 1.2 ×
   the facepoint area.
   - HEC builds the trial polygons in one list and leaves each face's last trial point in it
     while it tries the next face. That quirk is reproduced.
   - Degenerate cells, with fewer than three facepoints, always split.
   - v1's single split with a 0.2 area fraction was the first iteration of this rule. The
     iteration accounts for the Upper 2D, Chippewa-regen and DS Channel residuals of v1.
5. **Breakline magnetization.** The enforced lines are every breakline part, then every
   structure centerline (SA/2D connections and lateral structures, from
   `Geometry/Structures`), as one multipart polyline. Refinement-region boundaries are
   enforced only when RAS Mapper builds the mesh with its region layer loaded
   (`--enforce-region-boundaries`; see
   [Enforced lines](#enforced-lines-region-boundaries-are-not-mesh-lines)). v2 always
   enforced them.

   Each interior facepoint is visited in creation order, which is the order of HEC's
   `FacePoints` table: cells by index, and in each cell its new facepoints in face order
   from HEC's face 0 (v3; v2 started after an existing facepoint).
   - The snap radius is `r = min(shortest face, 0.5 × mean face)` at the facepoint, in f32.
   - The facepoint moves to the nearest point of the nearest segment when that is closer than
     `r`, or to a crossing of two lines within `r` of that point.
   - The move must keep every cell around the facepoint "convex enough": every turn strictly
     left (`(float)cross > 1e-8`) and every interior angle below 170°.
   - When the plain move fails, the facepoint's shortest face is collapsed onto the line point
     instead. This requires the merged cells to stay convex enough and the face to be shorter
     than 0.4 × its seed distance.
   - RAS Mapper 7.0.1 runs with its "magnetization test" switch on (`EnableTestMagnetizationChanges
     = true`), which enables the radius factor 1, crossing snaps and move-with-collapse.
6. **Line points on faces.** A face whose two facepoints moved onto the same line part, at
   different segments, receives the line's vertices between them as intermediate points. They
   are dropped again if either cell would then self-intersect or lose positive area.
7. **Collapse passes.** Up to 8 passes. Each pass collapses a non-conflicting set of interior
   faces that are shorter than the ratio × seed distance (f32) and whose two cells both have
   more than 3 faces. The merged facepoint is the perimeter endpoint if there is one,
   otherwise the midpoint.
8. **Face limit.** HEC-RAS 7.0.1 *rejects* a mesh with a cell above 8 faces
   (`MaxFacesPerCellExceeded`); it does not repair it. v1's "8-sided limit" collapse was
   compensating for the wrong merge rule. g01 now has no 9-sided cell without it. The repair is
   kept in the v1 pipeline only (`max_sides`).

With these rules, `--enforce-breaklines` is exact and on by default; `--no-enforce-breaklines`
turns it off.

### Seed generation (`src/legacy/seeds701.rs`)

`SeedRules::Ras701` is the default. v1's rules, fitted to seeds that older RAS Mapper releases
stored in the HEC-RAS 6.x examples, remain available as `SeedRules::V6Fit` (`--seed-rules
v6fit`).

1. **Perimeter lattice.** Unchanged from v1. The first point is at `(min x + dx/2, max y −
   dy/2)`. A point is kept inside the perimeter and not within `0.25 max(dx, dy) − 0.0001` of
   it.
2. **Refinement regions**, in order:
   - Delete the points inside the region (and the perimeter).
   - Add the region's own lattice, laid out like the perimeter lattice.
   - RAS Mapper tests a candidate against the perimeter only until the first candidate passes;
     its flag is never reset. That is reproduced.
3. **Enforced lines.** The order is breaklines, then SA/2D connection centerlines (since v3;
   see [Seed generation additions](#seed-generation-additions)), then region boundaries, with
   one closed line per region part.
   - **Spacing defaults.** For a breakline whose near or far spacing is unset, both default to
     the spacing of the first region that contains the whole line, otherwise to the area's dx.
     For a region:
     - near = Perimeter Spacing, otherwise the region dx;
     - outside far = Far Spacing, otherwise the area dx;
     - inside far = the region dx.
   - **Discretization.** `s = L / ceil(L / near)` along the whole point list. Near is then
     capped at the discretized length.
   - **Offset rows** (f32), per side:
     - the first row at `near/2`;
     - `near_repeats` more rows, each `near` further out;
     - then the spacing doubles while it stays ≤ far, and each such row lies `0.75 ×` the new
       spacing further out;
     - with near > far the spacing halves instead, one full step per row. The along-line factor
       is rounded to even.
   - **Clearing.** Lattice and region points are deleted when they are within `last offset +
     0.75 far` of the discretized line and inside the line's removal area. RAS Mapper builds
     that area with Clipper, using square joins: a butt-ended buffer at that reach, joined with
     a square-capped buffer at `1.1 × near/2`. A region uses the band on each side of its ring.
   - **Generation.** Rows are generated across all lines: row 0 of every line, then row 1, and
     so on. For each line the left side comes first, then the right side.
     - Each chord of `factor` discretization steps gets one point at its perpendicular offset.
     - Row 0 of a polyline (not a region) also gets one point before its first chord and one
       after its last, unless another line passes within `2 near` of that end.
     - A point is dropped inside the perimeter's `near/4` edge buffer.
     - A point is also dropped when it is closer than `max(own, other)` blanking distance to an
       earlier line point. The blanking distance is `0.4 ×` the smaller of the gap to the
       neighbouring rows and the step along the line.
4. **Protection radius.** RAS Mapper builds protection zones only around *inactive* lines.
   Full regeneration, which is what `GeomMesh.generate` does, makes every line active, so the
   flag has no effect there. It is parsed and not modelled.

Two differences from 6.x-era seeds:
- The clearing reach is `0.5 near + 0.75 far`, which is 1.25 dx by default. v1 measured 0.9 dx
  on 6.x-generated seeds.
- The rows between near and far are the doubling rows. v1's single "far row" at `far/2` came
  from older seeds.

On the 6.x corpus the 7.0.1 rules therefore reproduce lattice seeds as before. They do not
reproduce those areas' 6.x-generated breakline seeds.

### Fixture schema v4

`tools/export_reference_fixture.py` writes schema v4. It adds `inputs.structures`: the
`Geometry/Structures` rows touching the area, with their attributes and `Centerline`
points/parts. Schemas v1–v3 still load. v4 fixtures:
- `%LOCALAPPDATA%\CLB\fast-mesh-fixtures\inputs-v4\{ras6,ras701,ras701-experiments}`, the
  re-exported corpus;
- `inputs-v3\ras701-experiments-v2\<run>\`, the v2 runs, one folder per run.

The env-gated test `tests/legacy_reference.rs` searches subfolders.

### v2 results (superseded by the v3 table above)

Exact = sides and vertices within 1e-6 (projected units); cells correspond by seed.
- "v1 pipeline" is this build run with `--v1-pipeline --no-enforce-breaklines --seed-rules
  v6fit`. It equals v1's default numbers.
- "v2" is the default: stored seeds and enforced lines.
- "seeds" counts stored seeds reproduced by the generator, plus how many it generated and how
  many share the same index.
- "e2e" builds the mesh from the 7.0.1-generated seeds.

| Fixture | Cells | v1 pipeline | v2 | v2 facepoints | seeds, 7.0.1 rules | seeds, v6fit | e2e (7.0.1 seeds) |
|---|---|---|---|---|---|---|---|
| 6.2 193 | 974 | 974 | 974 | 1157/1157 | 974/974 (977 gen) | same | 972/974 |
| 6.2 194 | 1191 | 1191 | 1191 | 1355/1355 | 1191/1191, same order | same | 1191 |
| 6.2 LockHaven | 1955 | 1955 | 1955 | 2092/2092 | 0 (edited perimeter) | 0 | – |
| 6.2 Upstream2D | 5330 | 5330 | 5330 | 5608/5608 | 5330/5330, same order | same | 5330 |
| 6.3b2 Muncie | 5391 | 5259 | **5391** | 5774/5774 | 126 (6.x seeds) | 126 | – |
| 7.0.1 g01 BaldEagleCr | 87039 | 85408 | **87039** | 90263/90263 | 71 (6.x seeds) | 52 | – |
| 7.0.1 193 / 194 / Upstream2D / LockHaven | – | as 6.2 | as 6.2 | as 6.2 | as 6.2 | as 6.2 | as 6.2 |
| 7.0.1 g08 BaldEagleCr | 14206 | 13501 | **14204** | 15773/15775 | 693 (6.x seeds) | 961 | – |
| 7.0.1 g09 BaldEagleCr | 18066 | 17609 | **18064** | 19527/19529 | 329 (6.x seeds) | 328 | – |
| 7.0.1 g11 BaldEagleCr | 3359 | 3150 | **3351** | 3932/3937 | 3271 | 3314 | 3036/3271 |
| 7.0.1 g11 Upper 2D | 1066 | 1065 | **1066** | 1221/1221 | 0 (edited) | 0 | – |
| 7.0.1 Chippewa (hand seeds) | 354 | 39 | **354** | 461/461 | 0 (hand seeds) | 0 | – |
| 7.0.1 Davis area2 | 2705 | 2705 | 2705 | 2851/2851 | 2705/2705, same order | same | 2705 |
| 7.0.1 Davis DS Channel | 11 | 9 | **11** | 25/25 | 0 | 0 | – |
| 7.0.1 Muncie | 5391 | 5259 | **5391** | 5774/5774 | as 6.3b2 | as 6.3b2 | – |
| 7.0.1 Weise (SI) | 2702 | 2698 | **2702** | 2898/2898 | 2700/2702 | same | 2696/2700 |
| 7.0.1 Chippewa regen | 33 | 32 | **33** | 51/51 | 33/33, same order | same | 33 |
| 7.0.1 Muncie, no breaklines (`m04_nobl_nohdf`) | 5391 | 5262 | **5391** | 5776/5776 | – | – | – |
| s1 straight breakline (defaults) | 648 | 634 | **648** | 703/703 | **648/648, same order** | 644 | **648** |
| s2 30° breakline, near 25 / far 100 | 631 | 623 | **631** | 780/780 | **629/631, same order**¹ | 541 | 622/629¹ |
| s3 bent breakline, near 20 / far 50 / 2 repeats | 1062 | 1010 | **1062** | 1247/1247 | **1062/1062, same order** | 974 | **1062** |
| s4 two crossing breaklines | 640 | 584 | **640** | 810/810 | **640/640, same order** | 624 | **640** |
| s5 refinement region (dx 20) | 1127 | 1127 | **1127** | 1254/1254 | **1127/1127, same order** | 992 | **1127** |
| s6 region + 10 ft breakline across it | 1201 | 1152 | 1185 | 1441/1450 | **1201/1201, same order** | 946 | 1185 |
| s7 near 100 > far 25 (written blind) | 690 | 674 | **690** | 885/885 | **690/690, same order** | 518 | **690** |
| s8 T-junction, near 30 / far 200 / 1 repeat (written blind) | 548 | 488 | **548** | 710/710 | **548/548, same order** | 430 | **548** |

¹ `GeomMesh.generate` applied its own repair tier `MaxFaces:midpoints(+2pts)` after RAS
Mapper. RAS Mapper itself produced exactly our 629 points; the 2 extra are RAS Commander's.

- No area has a real-real adjacency that differs from HEC-RAS, except s6, where HEC has 3 that
  we lack.
- The validator reports 0 errors on every generated mesh, and no generated cell has more than
  8 sides.
- s7 and s8 were specified after the seed rules were implemented, and both were exact on the
  first run.

#### v2 residuals (closed in v3)

- **HEC's TIN order.** Every remaining mesh difference traces to the order of HEC's internal
  triangulation (Delaunay triangulation):
  - g08 2 cells, g09 2, g11 8 and s6 16.
  - That order fixes where each cell's face list starts. It therefore decides three things:
    - which of a cell's new facepoints is magnetized first (g11, s6: two facepoints of one
      cell snap in the other order, and the second then fails the convexity test and
      collapses);
    - the stale-point quirk of the perimeter split (g08/g09: HEC splits a cell twice where we
      split it once; with HEC's face order, our split rule reproduces HEC's two splits
      exactly);
    - the selection order of conflicting short faces.
  - Our order uses the lowest cell index and a CCW start after an existing facepoint, which is
    right for most cells.
  - Reproducing HEC's triangle bookkeeping is the next step.
- **Seed generation, not yet modelled or qualified:**
  - SA/2D connection centerlines as temporary breaklines;
  - region Perimeter Spacing, Far Spacing and Near Repeats other than the defaults (RAS
    Commander has no API to author them; s5/s6 use the defaults);
  - the hexagonal lattice option (`GenerateAsHexagon`);
  - multi-part breaklines, which RAS Mapper discretizes as one point list.
- **6.x-era stored seeds.** The breakline seeds of Muncie, g01, g08, g09 and g11 came from
  older RAS Mapper releases. The 7.0.1 rules are not expected to reproduce them.

### Provenance of the v2 HEC-RAS runs

- **Software.** RAS Commander 0.124.0 (PyPI wheel) in an isolated uv venv
  (`%LOCALAPPDATA%\CLB\work\venv-fm701x`, Python 3.12.11, plus psutil, pywin32, geopandas,
  h5py, shapely, pythonnet, scipy).
- **HEC-RAS 7.0.1.** `Ras.exe` SHA-256
  `ce2ca395c68c4ee17387376ea3a7152c24db483488dced4eb96a59e85fd72985` (the same build as
  [ras701-corpus](ras701-corpus.md)). RAS Mapper runs through `GeomMesh` from the same
  installation.
- **TCU.** Before and after every run, `RasTcu.status(ras_version="7.0.1")` returned
  `accepted=True` (`reason='accepted'`). `RasTcu.accept()` was not called, and no prompt
  appeared or was clicked.
- **Sources.** The extracted HEC example projects in `%LOCALAPPDATA%\CLB\fm701\src` (from
  `Example_Projects_7_0.zip`, SHA-256 `fac04f07…d523`) were copied to
  `%LOCALAPPDATA%\CLB\fm701x\runs\<run>\`. The sources were never modified.
- **Evidence.** Each run's `evidence.json` sits next to it: versions, TCU status, every API
  call, text and HDF hashes, and the preprocess and `generate` results. Harness:
  `%LOCALAPPDATA%\CLB\fm701x\exp.py`.

Synthetic runs: a rectangle 1800 × 900 ft at (1025000, 7852700) inside Chippewa_2D's terrain,
with 50 ft spacing. Each run makes these RAS Commander calls in order:
1. `GeomBcLines.replace_bc_lines(..., lines=[])`;
2. `GeomStorage.set_2d_flow_area_perimeter`;
3. `GeomStorage.replace_breaklines`;
4. `GeomMesh.write_computation_points` (a placeholder lattice);
5. the HDF is set aside, then `GeomPreprocessor.run_geometry_preprocessor` (compile);
6. `GeomMesh.add_refinement_region` (s5, s6 only);
7. `GeomMesh.generate(hecras_dir=7.0.1)`;
8. `GeomPreprocessor.run_geometry_preprocessor`.

| Run | Mutation | `GeomMesh.generate` | 7.0.1 cells | Contract | Input `.g01` SHA-256 | Output `.g01.hdf` SHA-256 |
|---|---|---|---|---|---|---|
| m04_nobl | Muncie: breaklines removed | – | 5391 | pass | `f393f24456c7af10…` | `ee9f9ece2d406b7e…` |
| m04_nobl_nohdf | as m04_nobl, HDF set aside | – | 5391 | pass | `f393f24456c7af10…` | `1d06b3860dd5ded7…` |
| s1_bl_h | straight line, defaults | 648, no fixes | 648 | empty perimeter values² | `7e991581007938ca…` | `c28a33ca6423a8a1…` |
| s2_bl_oblique | 30° line, near 25, far 100 | 631, `MaxFaces:midpoints(+2pts)` | 631 | ² | `20be355009ab77d4…` | `74d4b47b3406c7b2…` |
| s3_bl_bent | bent line, near 20, far 50, repeats 2 | 1062, no fixes | 1062 | center ULP³ | `b25bf3ee977e46ca…` | `9917641f55482438…` |
| s4_bl_cross | two crossing lines | 640, no fixes | 640 | ² | `7855ce33edac2b42…` | `8d66864fe81c839c…` |
| s5_region | region 500 × 400, dx 20 | 1127, no fixes | 1127 | ² | `a076d8df60148afd…` | `b1ef941c5eb72fae…` |
| s6_region_bl | s5 + line near 10 across it | 1201, no fixes | 1201 | ² | `90f8bac1bc2cef22…` | `2eb2484caa5f522e…` |
| s7_near_gt_far | line, near 100, far 25 | 690, no fixes | 690 | ² | `a3e48b2d7071aa09…` | `80318e32c0aaac69…` |
| s8_tee_repeats | bent line near 30/far 200/repeats 1 + T line near 40 | 548, no fixes | 548 | ³ | `3b396b605c05195f…` | `b2178266a2c28c7e…` |

² RAS Commander rejects the empty `Faces Perimeter Values` (see findings, #881). ³ The 1-ULP center
check (#879). In every run, `Ras.exe` returned 0 and wrote `File Version = "HEC-RAS 7.0.1
June 2026"`. The full hashes are in each `evidence.json`.

### v0/v1 history (condensed)

- **v0 (PR #1).** Voronoi clipped at the perimeter, a fitted perimeter split (0.2) and a
  fitted short-face collapse. Exact on three of five 6.x areas.
- **v1 (PR #4).**
  - Typed settings from `.g##` text (`src/settings.rs`, `src/gtext.rs`; `settings <g##>`
    prints them) and the 6.x-fitted seed generator.
  - The equidistant merge, a side-limit collapse and an opt-in breakline snap. All three are
    superseded by the rules above.
  - All PR #1 review findings were addressed. Their tests are kept: no zero-length faces,
    exact nearest search, signed-zero duplicates, inclusive perimeter self-intersection, and
    exporter error handling.
