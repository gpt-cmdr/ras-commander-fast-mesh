# legacy_701: crossing and nearly coincident enforced lines

The corpus run of 2026-11-21 (branch `corpus-bench`, `docs/corpus-results.md`) found a failure
class, `LineCrossing`. HEC-RAS 7.0.1 meshes from the stored seeds were 99.8% to 99.9% cell
exact, but not byte exact, wherever two enforced lines cross or run close together. The
affected areas were the five San Gabriel BLE areas (LBSG_501 to 505) and BaldEagle g13. This
page records how HEC-RAS 7.0.1 resolves such lines and what fast-mesh now does.

Each rule below describes RAS Mapper 7.0.1's observable behaviour and is checked against
meshes HEC-RAS 7.0.1 wrote.

## Results

All runs use HEC's stored seeds (`legacy-compare --seeds stored`) under the default `Ras.exe`
host. "Before" is `legacy-701-v5` at `d334cac` on the corpus fixtures (schema v4). "After" is
this branch on fixtures re-exported with schema v5 from the same HEC-RAS 7.0.1 HDFs.

| Area | Real cells | Faces, before (ours / HEC) | Cells exact, before | Tables, before | Cells exact, after | Tables, after |
|---|---|---|---|---|---|---|
| BaldEagle g13 | 14,364 | 30,307 / 30,307 | 14,336 | 11 / 15 | 14,364 | **15 / 15** |
| LBSG_501 g01 | 217,472 | 491,708 / 491,697 | 217,218 | 0 / 15 | 217,472 | **15 / 15** |
| LBSG_502 g03 | 132,364 | 302,045 / 302,049 | 132,242 | 1 / 15 | 132,364 | **15 / 15** |
| LBSG_503 g04 | 122,457 | 281,689 / 281,682 | 122,280 | 0 / 15 | 122,457 | 13 / 15 |
| LBSG_504 g05 | 403,801 | 932,976 / 932,965 | 403,179 | 0 / 15 | 403,801 | **15 / 15** |
| LBSG_505 g06 | 291,423 | 663,783 / 663,778 | 291,121 | 0 / 15 | 291,423 | **15 / 15** |

- **LBSG_503 has one residual face.** Every cell, facepoint and cell centre is exact. One
  interior face gets one line point (the middle vertex of `Breakline 197`) that HEC-RAS does not
  write. That shifts `Faces Perimeter Info` and `Faces Perimeter Values` (12,454 against 12,453
  rows). See [Open residual](#open-residual-lbsg_503).
- **No regressions.** The reference fixtures (`inputs-v4`, and the v2 experiments in
  `inputs-v3`) give the same per-area results as `d334cac`, and the reference tests pass.
- **The other HEC-RAS 7.0.1 corpus areas stay 15 / 15** from schema-v5 fixtures: BaldEagle g01,
  g02, g03, g08, g10 and g12, Muncie g02, Chippewa g01, and Davis g02 area2 and DS Channel.
  Weise_2D was 5 / 15 here, the x87 numbering residual that `legacy-701-v5` closed. On the
  integrated branch (`legacy-701-integration`) it is 15 / 15 from the same schema-v5 fixture;
  see [corpus-results.md](corpus-results.md).

## How HEC-RAS 7.0.1 enforces lines

The enforced lines reach breakline enforcement as one multipart polyline.
`MagnetizeFacepointsEnsureNonColinear` then visits every interior facepoint in index order. The
earlier description in `docs/legacy-mesher.md` (radius, nearest segment, crossing snap, move
with collapse, `EnforceInternalPoints`) still holds. Seven details were missing or different.
Each one changed at least one corpus face.

### 1. `Ras.exe` passes every breakline of the geometry

`Ras.exe` hands the mesher every breakline of the geometry, in table order, not just the
breaklines that touch the area. Structure centrelines follow. One-point breaklines are passed
too.

The evidence is the labelling rule in item 3. Its result depends on every part before the line
concerned. One LBSG_504 crossing (`Breakline 1510` with `Breakline 4994`) is reproduced only
with the whole-file order; the touching-only order mislabels it. Lines that do not touch the
area can also matter directly: one may run within the magnetization radius of an interior
facepoint near the perimeter.

### 2. Segments that touch or nearly touch cross

The self-intersection search tests segment pairs with the segment intersection test at its default
`Epsilon = 1e-6`:

- the bounding boxes must overlap within 1e-6;
- the lines must not be parallel;
- both fractions must lie in (-1e-6, 1 + 1e-6);
- the point is `A + t1 (B - A)` with the unclamped `t1`.

Shared end points therefore cross. The exceptions are a segment's end that is the next tested
segment's start, and a line that doubles back on itself over one segment.

BaldEagle g13's levee breaklines and their SA/2D connection centrelines share most vertices.
Every shared vertex is a crossing, so facepoints snap to those vertices. fast-mesh required
`t` in [0, 1] exactly and lost these crossings to rounding.

### 3. Crossing labels come from a binary search

A crossing stores two global segment indexes. The magnetizer turns them into `(part, segment)`
with `Polyline.GetPartialSegmentIndex`, which runs .NET's `Array.BinarySearch` over the parts'
first segment indexes.

A one-point part has no segment, so it shares its first index with the next part. The search can
then land on the empty part. The crossing is then labelled with a part that no segment of the
line has. HEC uses the crossing only when one label equals the nearest segment's part, so it
ignores that crossing. Where both labels survive, they also decide which line points
`EnforceInternalPoints` writes.

The San Gabriel geometries hold 4 to 11 one-point breaklines. fast-mesh now keeps one-point
parts in the line list (`compare::enforced_lines`) and reproduces the search exactly
(`hec_part_of`).

**Breaklines with no vertices.** A text breakline can have no vertices (`BreakLine Polyline= 0`).
HEC-RAS 7.0.1 compiles such a geometry and writes the breakline as a zero-count `Polyline Info`
row with a `[0, 0]` part. It also keeps the breakline as a part of the enforced polyline. In the
search table, each part spans `points - 1` segments, so an empty part spans −1 segments. Every
later part therefore starts one segment earlier than its first real segment. The last segment
of the part before it, and every later crossing label, shift with it. A crossing labelled as two
neighbouring segments of one part is not a crossing.

- **Evidence:** eBFE DMF4 g01 (HUC 12050004, `DMF4_Mesh`, 504,323 cells) has three such
  breaklines (Road 162 to 164, table rows 1204 to 1206). With them dropped, as before this rule,
  stored seeds gave 1 / 15 tables. 189 of the 190 breaklines whose face line points differed came
  after row 1206. With the −1 rule, all 15 tables are byte-identical to HEC-RAS 7.0.1's
  terrain-less compile.
- **Source:** the rule was found by comparing fast-mesh's mesh with that HEC-written mesh.
- **Implementation:** the source-HDF reader accepts zero-count breakline rows.
  `compare::enforced_lines` keeps them as empty parts, and `construction::Lines::new` builds the part-start
  table HEC's way (test `empty_part_shifts_later_part_starts_back_one_segment`). An empty
  refinement-region polygon is still refused.

### 4. Crossing candidates come from whole spatial-index bins

The crossing search uses a spatial index laid over the perimeter's extent:
the bin-raster sizing rule with 4096 bins, square cells, a 1% margin, and rows counted from the
top.

The box query returns every crossing in every bin the box overlaps, in row-major bin order.
A crossing is taken when its distance to the snap point (the nearest point of the nearest
segment, not the facepoint) is below the radius. A crossing outside the facepoint's box but in
an overlapping bin is therefore a candidate. BaldEagle g13's 30 ft facepoint offset is one such
crossing. Crossings outside the bin raster (`AddInBounds`) are never candidates.

### 5. `EnforceInternalPoints` walks HEC's faces

HEC visits faces in its face order and reads each face from its `A` facepoint to its `B`
facepoint. The direction decides which facepoint's second label is tried; only one is. The
order decides which cells already hold line points when a face's cells are validated. fast-mesh
now takes both from the replayed numbering (`Ledger::interior_faces`).

### 6. Labels stay with facepoint indexes

The magnetizer keeps its labels in two dictionaries keyed by facepoint index. A move with
collapse keeps the collapsed face's `A` index. When that index belonged to the neighbour, the
neighbour's crossing label stays in place unless the move overwrites it, and the merged
facepoint carries it.

### 7. `ValidateCell` uses the tolerant test

`Polyline.SelfIntersects` tests every ordered pair of non-adjacent segments with the same
the segment intersection test. A line point within about 1e-4 ft of a facepoint makes a cell "self
intersect", and HEC drops the face's line points. fast-mesh's exact predicate accepted them.

## Perimeter facepoints off the clipped position

Nine perimeter facepoints in four San Gabriel areas were off by 0.06 to 62 ft. No line was
within 120 ft of them.
HEC's formula, the projection from the two cells' seeds that `Stage::place_facepoints` already
computes, gave HEC's position exactly. fast-mesh kept the clipped Voronoi position whenever the
formula moved the facepoint by more than 1e-6 × the seed distance.

In these cases the formula point lies on the next or previous perimeter segment. fast-mesh now
moves the facepoint there and re-splits the two perimeter faces' vertices at the new segment
(`Stage::slide_perimeter_facepoint`). A move that leaves the two faces' vertex run is still
refused and counted in `facepoints_not_placed`, as before. The reference areas' meshes are
unchanged.

## Fixture schema v5 and the `mesh` pipeline

- `tools/export_reference_fixture.py` writes schema v5. It adds `inputs.other_breaklines`: the
  file's breaklines that do not touch the area, each with its table `index`.
- `compare::enforced_lines` enforces the breaklines in `index` order whenever
  `other_breaklines` is present. Older fixtures still enforce only the touching breaklines.
- `pipeline::lines::area_lines` (the `mesh` command) fills `other_breaklines` from the same
  source as the touching ones: the HDF rows when they match the text, otherwise the text.

## Open residual: LBSG_503

One interior face is between two magnetized facepoints:

- a facepoint that was moved onto `Breakline 197` segment 1 with a collapse;
- a facepoint snapped to the vertex where `Breakline 197`, `198` and `205` meet. That vertex is
  three crossings, of which the two with `Breakline 197` tie.

Both facepoints carry part `Breakline 197`. fast-mesh therefore writes the line's middle vertex
on the face, and HEC-RAS writes none.

Ruled out:

- The cells being invalid: both cells pass HEC's `ValidateCell` with the point under the
  tolerant test, in either orientation.
- An earlier face of either cell holding points: the only other face with points has a higher
  HEC index.
- Facepoint order: the magnetizer's visiting order equals HEC's slot order on the whole area.
- The collapse survivor's slot: neither facepoint inherits a label from its collapsed
  neighbour.
- The three-way tie at the vertex: both tied crossings give the same first label.

The remaining suspects are HEC's crossing list order, a thread-order artefact of the parallel
`GetAllSelfIntersections`, and the face lists after the magnetizer's collapse.

## Half-spacing offset beside a refinement region

A synthetic case on a disposable Chippewa 2D project copy used a 750 × 550 ft rectangular
perimeter, a 50 ft base grid, and a 600 × 280 ft rectangular refinement region with 20 ft grid
and perimeter spacing, one near repeat, and 50 ft far spacing. The perimeter's lower-left
corner was (1025100, 7852740). Relative to it, the region started at (100, 80) and the breakline
ran through (140, 70), (287, 70), (399, 70), and (640, 70). The breakline was 10 ft outside the
region and used 20 ft near spacing, one near repeat, and 50 ft far spacing. RAS Mapper placed
25 cell centers on the covered part of the region edge.

The geometry preprocessor wrote the initial workspace HDF and reported attribute-write
errors. The reference mesh came from the subsequent successful Mapper run.
RAS Commander `GeomMesh.generate` used the HEC-RAS 7.0.1 Mapper library with
`refinement_region_constraints=False`. The region shaped seed generation and the breakline
was the only enforced line. RAS Commander added two midpoint seeds. The comparison
used the reference HDF's 729 final cell centers as the common seeds because its `Cell Points`
still held the preliminary lattice.

`legacy-compare --hec-host ras-mapper --seeds centers --tol 0.000001` matched all 729 cells,
1,555 faces, and 15 of 15 mesh tables. The breakline moved 26 facepoints, with zero snaps
to crossings and zero collapses. The half-spacing offset produced no extra faces in this
axis-aligned case. Interactions involving bends, nearby lines, or a different local seed
arrangement remain untested.

## Method

- Each failing facepoint was traced through the magnetizer: radius, segment candidates,
  crossing candidates, convexity per cell, and outcome. The trace was compared with the HEC
  rule that would give HEC's position.
- Each rule was confirmed on the corpus before the next was traced:
  - items 2 and 4 closed BaldEagle g13;
  - items 1 and 3 closed most San Gabriel crossings;
  - items 5 to 7 closed the remaining line points;
  - the perimeter rule closed the rest.
- No HEC-RAS run was needed. The corpus HDFs written by `GeomPreprocessor.run_geometry_preprocessor`
  on 2026-11-21 are the references.
