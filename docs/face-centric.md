# Face-centric mesher (`face_centric`)

`face_centric` reimplements in Rust the conceptual-mesh *behavior* of HEC-RAS
2025 (RAS2025). Some of its rules were identified by inspecting RAS2025 program files; see
[How the rules were found](#how-the-rules-were-found). Its output is the shared
[`MeshTopology`](../src/topology.rs), targeting **HEC-RAS 7.x** meshes. RAS2025 is an algorithm reference only, never an
output target, and nothing from it is used at runtime.

Status: **v5** (2026-11-21). Triangular regions are meshed by a Rust
reimplementation of RAS2025's own algorithm (paver, TIN, size function and default
recipe; see [Triangular regions](#triangular-regions)). On every triangular
isolation reference the facepoints match RAS2025 **bit for bit**, raw or with
`recipe: "Default()"`, and faces and centers match too. Arc facepoints are bit-exact on every arc
RAS2025 discretizes on its own. v5 adds RAS2025's quad-region algorithm
(harmonic map with cubic interpolation, bank march, quad patch, 10-point
interior faces and the quad default recipe; see
[Quad (channel) regions](#quad-channel-regions)): on all 11 quad (`q_`) and 15
bend (`b_`) isolation references the facepoints inside the quad regions match
RAS2025 bit for bit, raw or with `Default()`, and the paver next to them now
reproduces the floodplains (bit-exact on all 11 `q_` references).
102 cases are pinned by a regression test
([Parity regression test](#parity-regression-test)), and a face_centric mesh
written as a locked area was preprocessed and run by HEC-RAS 7.0.1 with and
without the default recipe ([HEC-RAS 7.0.1 usability](#hec-ras-701-usability)).

**HEC-RAS 7.0.1 projects directly.** `mesh <g##> --mode face_centric` meshes a 7.0.1 project
without a converter step. It derives the conceptual mesh from the 7.x geometry (fast-mesh's own
mapping, since RAS2025 has none) or reads it from a native RAS2025 project, then writes the
geometry text and HDF, locked. See
[Meshing HEC-RAS 7.0.1 projects directly](#meshing-hec-ras-701-projects-directly).

## How the rules were found

Some rules were identified by inspecting HEC-RAS program files and its behavior while
running, then checked against HEC-RAS results. The programs inspected were
HEC-RAS 2025 (build 0.1.0.5048) for this mesher and HEC-RAS 7.x for the `legacy_701`
mesher, whose rules are described in [legacy-mesher.md](legacy-mesher.md).

For this mesher:

- **v1 to v3.** As far as our records show, the rules came from public HEC documentation,
  listed under [Sources](#sources), and from reference runs: RAS2025 was run on our own
  conceptual inputs and its output files were measured.
- **v4 and v5.** Rules were identified by inspecting RAS2025 program files. They cover the
  region outlines, arc sizes, the triangular paver and its triangulation, quad and
  Cartesian regions, the post-processing recipes and the computational centers.

A rule found by inspection is a hypothesis until RAS2025 output confirms it. The rules were
compared with RAS2025 output from our inputs (the isolation references), and many match
bit for bit. The status of a rule is one of these:

- **Confirmed:** the output comparison is given with the rule or under
  [Parity against RAS2025](#parity-against-ras2025).
- **Not confirmed, or known to differ:** treat these as assumptions. They are listed
  among FC-01 to FC-18 in [known-gaps.md](known-gaps.md) and under
  [Not implemented](#not-implemented-v5). They include some quad and arc configurations
  with no reference run, non-default recipes, and Fix Conceptual Mesh. All references
  come from one beta build, so agreement with any other build is also an assumption.
- **Refuted:** the v3 rule that smoothing updates all points at once. It is kept, marked
  as superseded, under [Post-processing recipes](#post-processing-recipes).

This repository contains no HEC program code or listings. fast-mesh is an
independent open-source project. HEC did not review, approve or endorse this work.

**Labels.** "Documented" means HEC states it. "Observed" means we measured it on RAS2025
output from our inputs. "RAS2025 (v4)" and "RAS2025 (v5)" mark behavior identified by
inspecting RAS2025 program files for that version of this mesher. "v5" (and earlier
versions) is what this implementation does.

## Sources

Public HEC documentation (research date 2026-11-20/21, passive reading): the
HEC-RAS 2025
[Advanced Meshing](https://www.hec.usace.army.mil/confluence/rasdocs/hecras/latest/advanced-meshing)
page (AM), the
[Quick Start Guide](https://www.hec.usace.army.mil/confluence/rasdocs/hecras/latest/quick-start-guide)
(QSG), the
[release notes](https://www.hec.usace.army.mil/confluence/rasdocs/hecras/latest/release-notes),
the [mesh tutorials](https://www.hec.usace.army.mil/confluence/rasdocs/hecras/latest/tutorials)
and their class slides, the RAS Mapper page
[Importing a HEC-RAS 2025 Mesh](https://www.hec.usace.army.mil/confluence/rasdocs/rmum/latest/geometry-data/importing-a-hec-ras-2025-mesh-to-hec-ras-6),
and a non-HEC-hosted
[CWEMF 2024 poster](https://cwemf.org/wp/wp-content/uploads/2024/11/18.6-RAS-2025-Mesh-Gneration-Explicit-Solver.pdf).
The documentation mixes statements from several builds and sometimes conflicts.

Reference runs: HEC-RAS 2025 beta **0.1.0.5048-dev** (31 Aug 2026), from HEC's
official download link, installed side by side as a portable folder. Install
details, hashes and every reference file are recorded outside the repository in
`%LOCALAPPDATA%\CLB\fast-mesh-fixtures\ras2025\PROVENANCE.md`.

## RAS2025 conceptual-mesh file format (observed, build 0.1.0.5048)

A RAS2025 geometry is one HDF5 file, `<project>/Geometries/<name>.h5`, with
`Geometry` group attributes `File Version` (`1.0-dev`), `Name`, `Software
Version` and dates. The conceptual mesh lives in `/Geometry/Mesh Topology`:

| Dataset | Shape / type | Content |
|---|---|---|
| `Nodes` | (n, 2) float64 | Conceptual nodes. |
| `Arc Connectivity` | (a, 2) int32 | Start and end node index of each arc. |
| `Arc Internal Points` | (k, 2) float64, attributes `Start`, `Count` (int32 per arc) | Interior polyline vertices, start to end. Omitted when every arc is straight. |
| `Arc Attributes` | (a,) compound | `ConstantSize` f4, `Count` i4, `Bias` f4, `ConstrainStretching` i4, `DistanceStraightLine` u1, `AreaWeight` f4, `DiscretizeMagnetism` f4, `FollowExactly` u1, `SizeFunction` i4, `LaplaceBC` i4, `ArcAngleLeft` f4, `ArcAngleRight` f4 (aligned, 48 bytes). |
| `Control Points` | (r, 2) float64 | One point inside each region. Regions themselves are not stored; they are derived from the arcs, and a region takes the metadata of the control point inside it. |
| `Control Point Attributes` | (r,) compound | `ConstantSize`, `SecondaryConstantSize`, `RotationDegrees` f4, `Recipe` string (for example `Default()`), `StretchRate` f4, `SizeFunction` i4, `PatchType` i4, `Multipoint`, `TINResolution`, `SizeTolerance` f4. |
| group attributes `TopoGlobal_*` | float32 | Global defaults (zero in new files). |
| `Node Attributes` | | Named by the reader; not present in the files examined. |

Enumeration values, read back after setting each name with
`ras geometry modify <file> "topology.region.type = <name>"` (the grammar listing
order does not give the integers):

| Field | Values |
|---|---|
| `PatchType` (region type) | 0 Quad, 2 TrianglePaver (the GUI "Triangular"), 3 Cartesian, 4 Empty, 5 OneD; 1 is unlisted and also meshes triangles. |
| Arc `SizeFunction` | 0 Constant (`ConstantSize`), 1 CountWithBias (`Count`, `Bias`), 3 Unset (inherited). |
| Arc `LaplaceBC` | 0 Default, 1 ZeroFlux, 2 Dirichlet. |
| Arc `ConstrainStretching` | 0 Default, 1 Constrained, 2 Floating. |
| Region `SizeFunction` | 0 Constant, 1 Tin. |

The generated computational mesh is written to `/Geometry/2D Flow Areas/Mesh`
(`Node Coordinates`, `Cell Coordinates`, ragged `Cell Data` of face indexes and
`Node Data` of face indexes with `Start`/`Count`, `Face Data` `[CellA, CellB,
FpA, FpB]`, `Face Internal Points` with `Start`/`Count`, `Perimeter`, and
`Data/CellFace Streamwise`). `migrate exportmesh` converts it to the 6.x/7.x
geometry layout (`Geometry/2D Flow Areas/2D Area 1`, root `File Version`
"HEC-RAS 5.1.0 Alpha 4 May 2020", title "Exported 2025 Mesh"), which
`tools/export_reference_fixture.py` and `conform` read.

Command-line pipeline (no GUI): `ras project create`, `ras project add-new -t
geometry`, write the topology datasets, `ras geometry generate-mesh <h5>`,
`migrate exportmesh -s <h5> -d <out.hdf> -n "2D Area 1" -f --use-exact`.
[`examples/face_centric/ras2025/build_reference.py`](../examples/face_centric/ras2025/build_reference.py)
does this for any `face-centric-input/v0` file. A `<name>.ras2025.json` sidecar
overrides RAS metadata that our schema does not carry (for example quad cell
sizes).

Build-specific behavior seen while making references: a free-floating inner
ring (an Empty region not connected to the outer boundary) made
`generate-mesh` fail with "Polygon traversal started on face near ... but
ended elsewhere" whenever its type was not Empty. With `PatchType` 4 the hole
works, both as a separate ring and when tied to the perimeter by an arc.

## Behavior: documented, observed, v4

### Conceptual model

- **Documented.** Nodes and arcs; regions are "purely derivative" (walked rings).
  Arcs must not intersect, nodes must touch an arc, hanging arcs are not allowed.
  Floating arcs inside a region act as breaklines. Each region is meshed
  independently, then spliced. "Fix Conceptual Mesh" splits intersections using
  an unpublished tolerance.
- **Observed.** The file format above: regions are derived, metadata attaches
  through control points.
- **RAS2025 (v5).** The mesher's own import path rebuilds a topology from arc
  polylines: every polyline is split at its intersections with the others,
  nodes closer than `NodeSnapToNodeDistance` (1e-4 input units by default)
  merge, arcs shorter than `MinimumArcLength` (1e-4) are dropped, a split point
  within 0.1% of a segment end snaps to that vertex, and afterwards unused
  nodes, zero-length arcs and repeated vertices are removed. The GUI command
  "Fix Conceptual Mesh" is not in the command-line tools, so its exact
  options could not be read or run.
- **v1/v2.** Exact planar arrangement; crossings, overlaps, T-junctions, isolated
  nodes and hanging arcs are typed errors. Inner rings are holes of the
  enclosing region; internal arcs are face constraints. Region metadata
  attaches through a `seed` point, like RAS2025's control points.
- **v5: `options.fix_conceptual`** (opt-in; the typed errors stay the
  default). Before meshing, `fix.rs` applies the import behavior above with
  tolerance `options.fix_tolerance` (default 1e-4, RAS2025's): nodes within
  the tolerance merge (the first one is kept); near-duplicate vertices and
  short arcs are dropped; every pair of arc segments is intersected, and
  crossings, T-junctions (an arc end on another arc) and collinear overlaps
  become split points, one shared point per location; an interior vertex that
  two arcs share (or that an arc shares with its own end node) is a split
  point too (`shared_vertices`), because no segment pair crosses there; arcs are split there,
  each piece keeping its arc's controls (the first piece keeps the arc id, a
  count arc's count is shared by length); duplicate pieces from overlaps are
  dropped. These steps repeat until a pass changes nothing (at most 8 passes,
  `passes`): a split point snapped to a shared point moves a piece end by up
  to the tolerance, and the moved piece can meet a neighbor the previous pass
  did not see. Then hanging arcs (no region on either side) and isolated nodes are
  removed until none is left. The result must pass the exact planarity check,
  so anything the fix cannot resolve still fails with the typed error.
  `stats.fix` reports every change. For a supplied conceptual mesh, `mesh` reports
  the arcs that were left out, whole or in part, hanging ones too, in a warning
  (`line_dropped` in the validation). The manifest area lists all of them, with
  the place and the reason, under `removed_arcs`. Not compared with RAS2025 output
  (the GUI command cannot be run headlessly).
- **Stretches drawn twice.** The steps above lose a stretch that one arc draws out
  and back (a spur, a hairpin) or as the two sides of a wall narrower than the
  tolerance, leave its two sides beside each other, or fail on it, depending on
  how each side is digitized. Such an arc is reduced to one path (`fold.rs`) and
  the steps run again, at most three times. The two sides can have different
  vertices, but they have to stay within 1.5 tolerances of each other; at a bend
  of a wall, up to three vertices of the outer corner can lie farther out. For an
  input without such an arc these steps give what they gave in 0.2.0. Three kinds
  of stretch are left as they were:
  - one that ends less than 10% of the arc's face length, or less than 5
    tolerances, from the rest of the arc is left out, so that a digitizing
    overshoot does not make a tiny face;
  - one with another arc within 2 tolerances all along it is left to that arc;
  - one outside every region would be a hanging arc.

  If the mesh fails with the path in it and can be made without it, it is made
  without it, and the stretch is reported.

### Arc discretization and multipoint faces

| Control | Documented | Observed (0.1.0.5048) | v2 |
|---|---|---|---|
| Cell Size / Count | Mutually exclusive. | Constant arcs are uniform, `n = round(L / spacing)`, and are never moved by post-processing. **RAS2025 (v4):** a sized arc is marched from its start node: at each facepoint `o` the distance covered is recomputed as `along = S_i - |o - P_i|` (`P_i` the next arc vertex, `S_i` its cumulative length), the rest `rem = L - along` is split into `n = round_half_even(rem / h)` parts, and the next facepoint lies at arc length `along + rem / n`, interpolated as `P_{j-1} (1 - t) + P_j t`; all distances are `sqrt(dx^2 + dy^2)`. A count arc places facepoint `k` at arc length `f_k L` (`k / n`, or the bias progression), `a + t (b - a)` on its segment. Sizes and biases are float32. | The RAS2025 rule (v4), evaluated in input coordinates (not the translated frame): **bit-exact** on every constant and count arc of the references (v3: the interpolation `k / n` matched 2552 of 3260 facepoints). |
| Bias with Count | "Ratio of cell-sizes from the beginning to the end." | Geometric, last / first = bias (bias < 1 reverses). | Same; exact. |
| Bias with Cell Size | | 25 faces on a 1000 ft arc at spacing 40, bias 3, sizes from 21.7 to 59.9 ft growing about linearly; fits `h(s) = a + b s` marched as below, with a in 21.5 to 21.9 and b in 0.046 to 0.048, but not with end ratio exactly 3. **RAS2025 (v5):** with the fractional point count `m = 1 + L / h`, `r = bias^(1 / (m - 2))`, the start size is `L (1 - r) / (1 - r^(m - 1))` and the size grows linearly, `h(s) = start + (r - 1) s`, marched like a constant arc (`m <= 2.05` gives one face). | The RAS2025 rule (v5): **bit-exact** (`a_bias3_spacing40`, and on the curved arc `ac_bias3_spacing40`). v4: geometric with `n = round(L / spacing)` (not exact). |
| Unset (inherited) | "Define a few sparse cell sizes and the system will interpolate." | **Exact rule** (all ten unset-arc sequences of the `u_*` references, both arc directions, fine sizes 5/10/20, stretch 0.1/0.2, region size 50/80): a global size function `h(x) = min(cap, min_i (len_i + g * dist(x, face_i)))` over the faces of sized arcs, with `cap` the region size and `g` the region stretch rate; the arc is marched from its start node and at each facepoint the remaining length `r` is split into `n = round_half_even(r / h(s))` equal parts (at least 1) and one part `r / n` is taken. From a coarse start this gives the observed 50, ..., 37.5, 37.5, 25, 25, 12.5, 12.5 endings. The default recipe then slides unset-arc facepoints along the arc (constant arcs stay). **RAS2025 (v4):** unset arcs get the region size where they bound a sized region and are marched in arc order with the global size function as `h` (the same march as sized arcs). | The same march with the global size function when the exact path applies (v4), else the observed size rule; bit-exact on the unset references, and the default recipe's sliding is reproduced bit for bit. |
| ConstrainStretching | Default, Constrained, Floating. | Constrained = Default on a constant arc. Floating: the constant arc follows a size gradient from its start node (50, 39.6, 33.7, 32.5 ...) and is slid by the default recipe. **RAS2025 (v5):** Default becomes Constrained for an arc with a size and Floating without one. Constrained arcs are discretized from their own size before the global size function, and their size lines are fixed in it (and weigh 1e6 in node sizes). Floating arcs feed the size function with their size (not fixed, weight 1) and are then discretized from it, like unset arcs, keeping their straight-line and magnetism options; the default recipe slides them. | `constrain_stretching` (v5): the RAS2025 rule, **bit-exact** raw and with `Default()` (`a_floating`, `ac_floating33`). On paths without RAS2025's size function (meshes the paver does not take), a floating arc keeps its own discretization. |
| Distance straight line | "Distance Straight Line"; RAS2025 default on. | No effect on a straight arc or a single curved arc's facepoint count. **RAS2025 (v5):** in the march, the step `d = rem / n` is a chord: vertices closer than `d` to the current facepoint are passed; if none is passed the fraction on the segment advances by `d / |P_i - P_(i-1)|`, else `t = (d - |P_(i-1) - o|) / (|P_i - o| - |P_(i-1) - o|)`; the march ends when the last vertex is passed. | `distance_straight_line` (v5; default false, RAS2025's true with `arc_rules: "ras2025"`): **bit-exact** (`a_curve_straight`, `ac_straight_magnet05`). |
| Discretize magnetism | Listed; RAS2025 default 0.1. | No effect on a straight arc. **RAS2025 (v5):** after each step, with `x = |ln(|o - p| / d)|`, the candidate is the better of the passed vertex and the next vertex (when a vertex was passed) or the point that splits the rest of the segment into whole steps (when none was), costing `c = |ln(len / d)|`; the facepoint snaps to it when `2 c^2 < 2 x^2 + m`. | `magnetism` (v5; default 0, RAS2025's 0.1 with `arc_rules: "ras2025"`): **bit-exact** on the curved arc at 0.5 and 1 (`ac_straight_magnet05`, `ac_magnet1`). |
| AreaWeight | Listed; default 0. | No effect on a straight arc. **RAS2025 (v5):** after discretization, up to 25 Gauss-Seidel passes slide each interior facepoint along the arc, within 10% of the way to its neighbors, minimizing `(|ln(a / h)| + |ln(b / h)|)^2 + w ((A_a + A_b) / (a + b)^2)^2` (`a`, `b` the distances to the neighbors, `A` the areas between face chords and the arc) with a bracketing golden-section search (tolerance `0.01 h`), then snapping to a segment end when that is strictly better. | `area_weight` (v5): **bit-exact** on the curved arc at 1 (`ac_areaweight1`). |
| Corners | No corner rule. | | **RAS2025 (v5):** none; a polyline vertex becomes a facepoint only through magnetism. `arc_rules: "ras2025"` drops our `corner_angle_deg` retention (**bit-exact** on an L-shaped arc, `ac_corner_ras2025`). The default `arc_rules: "v4"` keeps corner retention (corner-free arcs already use RAS2025's march). |
| Follow arc exactly | "Set computational faces to strictly follow this arc. Defaults to on." | Faces along a polyline arc carry its vertices as intermediate points (16 of 16 on the curved-breakline reference). Turning it off or setting straight-line distance on a curved arc does not change the facepoint count (`a_curve_*`). | `follow_exactly` (default true): arc vertices between two facepoints become that face's intermediate points; with `arc_rules: "v4"`, vertices turning more than `corner_angle_deg` stay facepoints. A polyline that would cross a neighboring face is dropped back to a chord (`straightened_faces`); `mesh` names the lines that are then more than 3% of a face length off (`straightened_lines`, [`line_straightened`](#supplied-lines-and-the-derived-mesh)). |
| Arcs of Cartesian regions | | Re-placed by the Cartesian mesher: a 40 ft constant arc of a rotated grid gets 29 to 49 ft faces. **RAS2025 (v5):** sized arcs (default ConstrainStretching) keep their march; unset arcs on the domain boundary are re-placed at grid-line crossings (see [Cartesian regions](#cartesian-regions)); boundary-arc facepoints then slide along the arc in the perimeter cleanup. | The RAS2025 path (v5); bit-exact on 16 of the 18 Cartesian references. |
| Arcs of quad regions | | Placed by RAS2025's bank march (below). | Bank march on a P1 harmonic coordinate (v4); within 5 mm of RAS2025 on straight banks and 0.2 ft on meanders (RAS2025 evaluates its coordinate with cubic TIN interpolation). |

### Size inference (blank arcs and regions)

- **Documented.** "Define a few sparse cell sizes and the system will
  interpolate."
- **RAS2025 (v5).** Before any arc is discretized, RAS2025 interpolates the
  missing sizes in two passes (quad elements, then the others). In the
  non-quad pass, blank arcs on the outer boundary of a sized triangular or
  Cartesian region first take the region size. Then every arc has two
  unknowns, its size at the start and at the end; a sized arc fixes both
  (its start and end sizes). Each unknown is the weighted mean of its
  neighbors: its arc's other end (weight `0.2 / L`), the next arc end
  around each node by bearing (`0.05 / (L1 + L2)` across a region, `0.005 /
  (L1 + L2)` across the exterior or a hole), the size of each sized
  triangular or Cartesian region whose outer ring it is on (`0.1 /
  sqrt(area)`), and, for breaklines and island arcs, the ring arc end
  nearest to them (`0.1 / d`; `0.001 / d` back). RAS2025 solves the sparse
  system with Pardiso. A solved arc between two different cells becomes a
  constant size with bias from its two end sizes (`bias = b / a`; `|bias - 1|
  < 0.001` is uniform; an end of 99% of the arc length or more gives one
  face), still Floating, so it feeds the global size function and is then
  discretized from it. A region without a size takes the largest end size
  along its outer ring. With no size anywhere RAS2025 stops with "No cell
  sizes are set".
- **v5.** `ras::infer` implements the non-quad pass (meshes without quad
  regions), solving the system with LU (or Gauss-Seidel above 1500
  unknowns); unknowns that no size reaches stay unset. It runs when an arc
  has no spacing or count and no `default_spacing` applies, or when a
  triangular region has no `max_size` (and no `default_spacing`). Blank
  regions mesh at the inferred size (`stats.inferred_regions`), and blank arcs
  between regions use the inferred size line (`stats.inferred_arcs`).
  **Bit-exact** raw and with `Default()` on two regions of different sizes
  sharing a blank arc (`i_two_sizes`), a blank region next to a sized one
  (`i_blank_right`), two blank regions sized only by their arcs
  (`i_blank_both`) and a single blank region (`i_blank_single`).
- **RAS2025 quad pass (v5 follow-up).** Before the non-quad pass, RAS2025
  runs the same system reading only quad elements: the sized arcs of quad
  regions and the quad regions' primary and secondary cell sizes (two more
  unknowns per quad region). Along each side, consecutive arc ends are tied
  (`0.2 / (L1 + L2)`); both ends of every side arc are tied to the region
  size of their direction (`1 / side length`, sides 0 and 2 primary, 1 and 3
  secondary); the end of each side to the start of the opposite side (`1 /
  length of the side between`); and neighboring quad regions to each other
  (corner arc ends, and their region sizes at `40 / total side lengths`).
  The two passes are combined: a blank quad arc takes the quad pass's sizes
  (the non-quad pass's where the quad pass has none), a blank non-quad arc
  takes the non-quad pass's (the largest quad-pass size where it has none),
  and a blank region the largest end size along its ring. The region pushes
  of blank outer arcs happen between the passes. A solved quad arc becomes a
  constant size with bias, which the quad mesher then uses like a user size.
- **v5 follow-up.** `ras::infer` runs both passes and the combine step.
  Quad regions take RAS2025's region cell size as `max_size` (and `dy` for the
  secondary size); without one, it is inferred. Blank quad-side arcs get
  their solved size as `spacing` and `bias`, so the RAS2025 quad path (bank
  march and patch) takes them instead of the v4 fallback. **Bit-exact** raw and
  with `Default()` on three channels whose banks are blank, between a quad
  region and two triangular floodplains (`qi_str_unset`, `qi_mea_unset`,
  `qi_str_unset_size50`); the v4 fallback matched 7.6% to 17.7% of their
  facepoints exactly. The quad side order (which pair is primary) follows our
  quad mesher; the references use equal primary and secondary sizes, so a
  region with different sizes per direction is not checked. RAS2025's
  nominal quad size (the sum of discretized side lengths over their face
  count, or a quarter of the ring) is not part of the inference; it stays in
  the global size function, where the quad work put it.

### Triangular regions

- **Documented.** "Triangles ... can scale size up and down rapidly." Default
  recipe `SwapEdges, Smooth, Merge(0), Smooth, Split(0.1)`.
- **Observed (raw paving, Recipe "").** The raw paving is an advancing front:
  - Uniform zones are an **equilateral lattice** with side equal to the region
    size, **aligned with one arc and passing through its facepoints** (`t_*`:
    the long side of a 1000 x 730 rectangle, the 30-degree side of a rotated
    square, the left side of a triangle, the left end arc of a channel
    floodplain). Every anchor arc touches the topmost node, and it is the arc
    there with the **longest faces**: 50 ft over 48.67 ft (rectangle), 49.93 ft
    over 49.57 ft (triangle), 40 ft end arcs over the 25 ft bank (channel
    floodplains). Between arcs with equal faces the longer arc wins (the
    2000 ft outer arc over the 400 ft end arc of a north floodplain).
  - On the raw square **354 of 430 interior facepoints** are exact lattice
    points and 45 are exact apexes; only 31 are seam points.
  - Between arcs whose faces are equal in exact arithmetic the "anchor"
    seemed to follow floating-point noise (v3). It is the paver's queue order
    (below): with RAS2025's exact facepoints and TIN numbering the v4 paver
    reproduces every case.
  - Along the other arcs RAS2025 stands **one row of equilateral apexes** on
    the boundary faces (for example `(25 + 50 i, 43.30)` along the bottom of
    the square); lattice and apex rows close at irregular seams.
  - Graded zones grow in rows from the fine arc. Measured cell size against
    distance from a 10 ft arc grows faster than `h0 + g d` (16.1 ft at 30 ft,
    22.5 at 50, 30.6 at 90 for g = 0.2): rows are about `sqrt(3)/2` of a size
    apart and each grows by the stretch rate. The first row next to a fine arc
    has about one point per two boundary faces, not one apex per face.
  - The default recipe keeps topology and count (938 cells raw and default) and
    moves the seam points (295 of 510 facepoints move on the square).
- **RAS2025 (v4).** The raw paving is a frontal Delaunay insertion in the
  style of Rebay, on RAS2025's own TIN; the lattice and apex rows above are
  what it produces in uniform zones:
  - **TIN.** Eight points of an octagon around the input extent and six
    triangles start the triangulation; ring points are inserted ring by ring
    (first vertex, last vertex, then the others) by Bowyer-Watson cavities
    whose freed triangle slots are reused last-freed-first, with a distance
    in-circle test (points on the circle count as inside); constrained edges
    are recovered by retriangulating the two pseudo-polygons on either side;
    triangles outside the rings stay in the list, flagged deleted. The outer
    ring is the region's cell ring reversed (clockwise), starting where the
    cell ring starts: its lowest-index arc. Arcs with the region on both sides
    (breaklines, and bridges to a hole) are breaklines; holes are islands,
    largest first, each from its lowest-index arc.
  - **Front.** Triangles next to the boundary are "active" in a priority
    queue ordered by their constrained circumradius, largest first; equal
    radii come out in the order of .NET's 4-ary heap, so the anchor arc of the
    v3 study (and its floating-point tie) is just the queue order. The front
    triangle's base edge is a constrained edge if it has one, else its shortest
    accepted or exterior edge; a point is placed on the base edge's inward
    normal at `r + sqrt(r^2 - (b / 2)^2)` (r the target radius, b the edge),
    or at the circumcenter when that is closer; it is rejected near accepted or
    constrained edges (0.1 r). Triangles with a constrained circumradius under
    1.3 times their target radius are accepted, and acceptance cascades to
    waiting neighbors.
  - **Sizes.** The target radius is the global size function divided by
    sqrt(3), clamped by each vertex's size plus or minus its distance times
    `1 - 1 / (1 + 1.1 g)` (g the stretch rate). Boundary points carry the mean
    length of their constrained edges; new points carry their target. The
    global size function is a TIN over the arcs' size polylines (float32 sizes,
    upsampled), with node sizes averaged over the arcs at each node, interior
    fill points, and sizes "telescoped" from the fixed arcs at each region's
    stretch rate along TIN paths; queries interpolate barycentrically with a
    persistent walk cursor.
- **v4.** `face_centric::ras` implements the above (`tin`, `heap`, `sizefn`,
  `paver`). It is used when every meshed region is triangular or a hole and has
  a size (`max_size`, else `default_spacing`, as the reference generator
  writes it), and, in meshes with quad or Cartesian regions, for triangular
  regions whose arcs are all discretized exactly or that are uniform (every
  arc at the region size). Paved regions keep RAS2025's cells. Elsewhere the v3
  lattice seeding below remains:
  - the seed lattice is aligned with the anchor arc (the arc at the topmost
    node with the longest mean face, then the longest arc); seeds are not
    smoothed; front apexes stand on boundary faces of about the region size;
    the lattice hierarchy (`h / 1.2^k`) fills graded zones, then Delaunay
    refinement and damped Laplacian smoothing; the gradient of the size
    function is `1.3` times the stretch rate.
  - Why not everywhere: quad-placed banks differ from RAS2025's by
    millimetres, and a graded front amplifies that into a different paving
    (channel floodplains: 51% of facepoints within 10% with the paver against
    65% with the lattice); uniform fronts are robust (97%).

### Cartesian regions

- **Documented.** Size, secondary size (dy), rotation counter-clockwise,
  triangles to conform to irregular boundaries.
- **Observed.**
  - **Grid origin (exact on the four `c_*`/`cart_rotated` references):** in
    the rotated frame the grid covers the region's bounding box with
    `ceil(extent / d)` cells per direction, centered on the box.
  - The grid runs to about one cell from the arcs; the arcs' facepoints are
    re-placed to meet the grid (a thin band of triangles and cut cells: 918
    cells, 698 quads, 220 triangles).
  - An unrotated grid whose lines coincide with the arcs makes RAS2025 itself
    fail ("Polygon traversal started on face ... but ended elsewhere";
    `c_40_rot0`, `c_40_rot0_arc80`). `cb_40x25_rot30_unset` fails the same
    way, so it has no reference.
  - The default recipe does not change Cartesian regions.
- **RAS2025 (v5).** The Cartesian path, in order:
  0. **Arc facepoints.** Arcs are discretized by RAS2025's own march, which
     keeps no polyline corners as facepoints.
  1. **Oversized grid.** The pivot is the fan centroid of the clockwise raw
     arc ring. The grid covers the rotated bounding box, one cell larger on
     every side. Node `i` lies at `ll (1 - t) + ur t` with `t = i / (n - 1)`;
     extents are float32 products. Faces get target lengths `dx` and `dy`.
  2. **Boundary arc re-placement.** Only unset arcs (and Floating ones) whose
     two sides are this region or the exterior are touched. Their crossings
     with the grid are traced along the raw polyline (plain double cross
     products, `a + t (b - a)` on the arc segment, 1e-6 snaps to grid nodes).
     The new node string walks the crossings and the arc's own facepoints
     projected onto the raw line. At each step a crossing is taken when
     `0.95 s < g < 1.05 s`. `s` is the global size function at the last
     emitted point and `g = sqrt(f32(dx dy))`. Otherwise the next projected
     facepoint is taken. Points closer than 0.001 are merged. Facepoints after
     the last crossing survive; those before the first do not.
  3. **Clip.** Grid cells are removed in three passes: cells cut by the arcs
     and node strings (ragged clip and flood fill); cells closer than 0.2 of
     their size to the boundary (clearance on a TIN of the rings); and, with
     a stretch rate, cells whose size differs from the size function by more
     than `0.05 + (max(dx, dy) / sqrt(dx dy) - 1)`.
  4. **Arcs and gaps.** The arc node strings are added walking the outer ring
     clockwise. Domain-boundary arcs slide; shared and island arcs are fixed.
     Arc faces get target lengths: the arc size for a constant arc, and for
     an unset arc the global size function at the facepoint's projection
     onto the raw arc. The last face of every arc has none.
     The empty cycles between the kept grid and the arcs become gap
     polygons. A hole (the kept grid seen from the gap) is rebuilt as an
     island cell, and its ring starts one node after the reversed cycle's
     start. With a stretch rate, each gap is paved by RAS2025's triangle
     paver with its own size function (ring points at the mean length of
     their edges, telescoped at 0.1), and three Laplacian sweeps move the
     paver's points. Without a stretch rate every triangle is accepted, so a
     gap is the plain constrained triangulation of its rings. The gap mesh
     is welded into the grid at 0.001: ring points weld to the existing
     nodes, and paver points are appended in triangulation point order.
     Those node indexes fix the order of the cleanup below.
  5. **Perimeter cleanup, run twice.** First, face collapses and merges from a
     priority queue with cost `5 g(max skew) + 30 smooth ratio`, where
     `g(s) = s + max(0, 100 (s - 1))`; merges produce at most four sides. Then
     at most ten Gauss-Seidel sweeps of a skew optimizer in ascending node
     order: sliding nodes use a golden-section search along the arc, and free
     nodes use cyclic coordinate search.

  Every stage is checked against RAS2025 0.1.0.5048 output from our inputs.
- **v5.** `ras/cartesian.rs` (grid, crossings, re-placement, clip, gaps) and
  `ras/cartesian_cleanup.rs` (collapse/merge queue, skew optimizer) implement
  the RAS2025 path for every Cartesian region. The region's arcs take its
  final facepoints, and kept grid quads are reported as structured cells.
  Sized arcs owned only by the region are discretized without our corner
  retention (unless the arc sets `corner_angle_deg`). The path is skipped,
  and the v2 block below is used, for a region with bridge arcs, an arc
  without facepoints, or re-placed arcs that would cross another arc
  (`ras_cartesian_failures`). 16 of the 18 Cartesian references are
  bit-exact (every facepoint, face and center); see
  [Parity against RAS2025](#parity-against-ras2025).
- **HEC-RAS 7.0.1 (v5).** Two v5 Cartesian meshes were written into copies
  of the Muncie example with `mesh --mode face_centric` (locked) and run
  through RAS Commander's `GeomPreprocessor.run_geometry_preprocessor` only:

  | Case | Preprocess | Mesh tables | Cell count | Real cells with terrain |
  |---|---|---|---|---|
  | `c_40_rot30` block shifted by whole feet into the domain, as the whole area | success, 16.5 s | 16/16 byte-identical, `Locked` 1 | 538 (RAS2025: 538) | 538/538 finite minimum elevation |
  | Muncie perimeter, the same block as a Cartesian region inside a 60 ft triangular region | success, 26.1 s | 16/16 byte-identical, `Locked` 1 | 9037 (8495 triangular, 542 Cartesian) | 9037/9037 |

  Runs from the NAS project path failed: RAS Commander resolves the mapped
  drive to its UNC path, and HEC-RAS 7.0.1 then stops at a hidden "Error
  loading project data" dialog. The accepted runs used a local copy on I:,
  later copied to a local evidence folder (`evidence.json` per
  case). Inputs: a local evidence folder.
- **v2 (fallback).** Rotated and stretched grid clipped with `buffer` (default
  0.5 x min(dx, dy)); default origin by the observed rule (`origin` overrides
  it); the band is triangulated and refined. The arcs keep their own spacing.

### Quad (channel) regions

- **Documented.** Four sides; with more than 4 arcs the 4 smallest interior
  angles are corners. Vertices come from contours of two Laplace solutions,
  giving near-orthogonal quads. "Triangles will be inserted to step up/down the
  number of quads across the channel." Interior multipoint faces 0 to 1.
- **Observed.** The bank facepoints of a quad region are placed by the quad
  solution, not by uniform arc spacing ("Quad region discretization" is a
  separate step in the `generate-mesh` log). Transverse lines meet both banks
  orthogonally, inner banks get tighter spacing, and interior faces are curves
  (1260 multipoint faces of 5362 in the channel reference).
- **Observed (`q_*` isolation references).** The region cell size is ignored
  when the banks have a spacing (sizes 15, 25 and 50 give the same mesh). A
  straight 2000 x 200 channel gets exactly `L / spacing` quads along (80 at
  25 ft, 50 at 40 ft) for 4 or 8 across. A meander with 2117 ft banks gets 82
  (25 ft) and 52 (40 ft) instead of 85 and 53, whatever the count across (4
  or 8) and the region size.
- **Observed (`b_*` bend references, quad region only).** The along count
  depends on the channel **width**, so it is not a length of the banks or of
  a centerline:

  | Case | Banks (ft) | RAS2025 along (= v4 bank march) | Bank length / spacing | Harmonic rule (v3) |
  |---|---|---|---|---|
  | meander, width 50 | 2117, 2117 | 85 | 84.7 | 84 |
  | meander, width 100 | 2117, 2117 | 84 | 84.7 | 83 |
  | meander, width 200 | 2117, 2117 | 82 | 84.7 | 81 |
  | meander, width 400 | 2117, 2117 | 79 | 84.7 | 77 |
  | meander, width 200, 40 ft spacing | 2117, 2117 | 52 | 52.9 | 51 |
  | amplitude 0.25 / 0.75 / 1.5 | 2008 / 2067 / 2252 | 80 / 82 / 84 | 80.3 / 82.7 / 90.1 | 80 / 80 / 83 |
  | one bank meandering, one straight | 2117, 2000 | 82 | 84.7, 80 | 81 |
  | annulus sector 90 deg, radii 400 and 600 | 628, 942 | 30 | 25.1, 37.7 | 30 |
  | annulus sector 180 deg | 1257, 1885 | 60 | 50.3, 75.4 | 60 |

  The sectors fit the **harmonic mean of the bank lengths** exactly
  (480 x angle; the geometric mean, 490, and the mean radius, 500, do not).
  With `phi` the harmonic along-coordinate (0 and 1 on the end arcs, zero
  flux on the banks) and `l1`, `l2` the bank arc length per unit `phi`, the
  local form `integral of 2 l1 l2 / (l1 + l2) dphi / spacing` (computed with
  a P1 finite-element solve at 4, 12.5 and 25 ft resolution, stable to 0.2)
  gives 30.16 and 60.31 on the sectors and 84.0, 83.2, 81.2 and 78.3 on the
  widths: right on every sector and 0 to 1.4 faces below RAS2025 on
  meanders, so the exact rule is still open. Also ruled out: the bank length;
  corner-cut, Chaikin and spline-smoothed banks; the mean of chord and bank;
  the conformal modulus times the width; RAS2025's own mid-channel line; the
  geometric mean and the minimum of the local stretches; and the harmonic
  mean over all grid lines.
- **v1/v2/v3.**
  - The longer pair of opposite sides runs along the channel; its counts are
    matched as before. The cross-channel count may differ between the two end
    sides.
  - **Bank march (v4; RAS2025).** The along count is not a formula: both
    banks advance together, one facepoint each per step. At each step the
    remaining bank lengths give remaining face counts `r = D / spacing`, the
    step count is their harmonic mean `N = round_half_even(2 / (1 / r_b +
    1 / r_t))`, each bank advances by `D / N`, and both new points move to the
    mean of their harmonic along-coordinates (the contour through both)
    unless less than half a step would remain; the march ends when `N <= 1`.
    On proportional banks (straight, annulus sectors) this is the harmonic
    mean of the whole banks, which is why v3's local integral ran 0 to 1.4
    faces low on meanders. `structured::bank_march_fractions` runs it on a
    P1 finite-element Laplace solution (`face_centric::laplace`: CDT of the
    region at a third of the smallest mean side face, 0 and 1 on the end
    sides, zero flux on the banks, preconditioned conjugate gradients), and
    the march positions are the bank facepoints. Along counts now match
    RAS2025 on every bend reference (widths 50 to 400, amplitudes to 1.5,
    sectors, one straight bank) and on the channel references.
  - Interior nodes come from a **Winslow (inverse Laplace) grid** on a 4x
    refined grid whose boundary samples the side polylines exactly, started
    from transfinite interpolation.
  - For single-arc banks not shared with another quad region, a first solve
    lets the bank nodes **slide** along the banks so grid lines meet them
    orthogonally (the zero-flux bank condition); the bank arcs are then
    re-discretized at those positions, keeping their counts.
  - Interior faces follow the fine solution as polylines with 3 intermediate
    points, blended toward chords by the region option `multipoint` (0 to 1,
    default 1).
  - Where the cross-channel count changes, columns step linearly between the
    end counts and a zipper strip inserts **transition triangles**. A
    non-convex quad is split into two triangles.
  - Transfinite interpolation remains as the fallback when the elliptic grid
    fails and opposite counts are equal.
- **RAS2025 (v5).** Read from the quad-region mesher and verified bit for bit
  on the `q_` and `b_` references:
  - **Harmonic map.** Each quad region gets its own TIN, paved at a constant
    size (a third of the smallest mean side face, with an area floor). Two P1
    harmonic coordinates are solved on it: `X` (0 and 1 on the end sides,
    zero flux on the banks) and `Y` (0 and 1 on the banks, linear in arc
    length along the end sides). The solver is conjugate gradients with a
    shifted incomplete-Cholesky preconditioner, stopping at a residual of
    1e-5, so the coordinates are that iterate, not the converged solution.
    The coordinates are evaluated with a **Clough-Tocher cubic** element on
    each TIN triangle, not linearly. The reverse map evaluates that cubic. The
    forward map (unit `(X, Y)` to the plane) starts from a linear inverse and
    refines it with Newton steps on the cubic. This interpolation is why v4's
    P1 bank march was within 5 mm of RAS2025's banks but not exact.
  - **Bank march.** The march is v4's, evaluated on this map. Arc breaks on
    either bank are first matched across the channel. The end sides are fixed
    beforehand by RAS2025's own single-arc discretization (constant size or
    count).
  - **Row counts (`SizeTolerance < 1`; the references use 0.3).** Two size
    functions are diffused over a TIN of the region ring: one from the node
    spacings of the banks, one from those of the end sides. Each is linear
    within a triangle. Evenly spaced iso-lines of the composite map are
    walked with the size function to get a fractional count per line. The
    counts are relaxed toward their neighbours' mean wherever that mean
    stays within the tolerance of the local count. The first and last
    entries are pinned to the side counts, and each run of equal counts
    becomes a band. With `SizeTolerance >= 1` the counts instead step
    linearly between opposite sides. On `b_a1.5` this gives RAS2025's 652
    cells, where v4's linear stepping gave 672.
  - **Interior nodes.** The four sides are mapped into harmonic space, and a
    Coons (transfinite) patch indexed by the side nodes is built there. A
    node at unit coordinates `(u, v)` is placed at `T(Coons(u, v))`, which
    replaces v4's Winslow grid. Each band is a Cartesian block in unit
    space. Neighbouring blocks are stitched by triangles, and stitched
    triangle pairs that form valid quads are merged back.
  - **Interior faces.** With multipoint on, an interior face is a 10-point
    line: its two end nodes plus 8 points at `t = i / 9` on the unit-space
    segment between them, mapped forward.
  - **Nominal size in the global size function.** The size function's
    per-region parameters give a quad region the stretch rate of the region
    and a target size equal to the total length of its discretized sides
    divided by their total face count. Without a discretized side the target
    is a quarter of the raw ring length. Until v5 we used an unbounded target
    there. That changed the fill points inside the quad region and so the TIN
    the paver's size queries walk. The result was 44 floodplain facepoints
    off in `raw_q_half_b25_c8` (most by about 1e-12 ft, 14 by 0.04 to 0.4 ft)
    and 4 in `raw_q_mea_b40_c8` (3 by 0.5 to 0.9 ft). With the nominal target
    both are bit-exact.
  - **Default recipe (quad region).** Ten passes of an area-weighted,
    scaled Gauss-Seidel smoother move the interior nodes toward the patch's
    target face lengths (from the unit coordinates). A move is kept only if
    every cell around the node stays strictly convex. Then non-orthogonal
    quads are split (`Split(0.25)`, on the diagonal with the larger
    circumcenter separation).
- **v5.** `ras/quadmap.rs`, `ras/quadbank.rs` and `ras/quadpatch.rs` implement
  the above from prose specifications. A quad region takes this path when
  every side arc has a size (`spacing`, `count` or `options.default_spacing`).
  On `channel_quad` the result has 5362 faces, 1260 of them multipoint,
  the same counts as the RAS2025 channel reference. It is written by
  `face-centric-export` (feature `hdf5`) with read-back verification.
  HEC-RAS 7.0.1 keeps v5 quad meshes through geometry preprocessing; see
  [v5 quad acceptance](#v5-quad-acceptance).
  The new region option `size_tolerance` defaults to 0.3. The stats count
  `ras_quad_banks` and `ras_quad_patches`. If the patch fails
  (`ras_quad_patch_failures`), v4's elliptic grid is used. In the paver's
  global size function, sized arcs of a quad region keep their own size after
  the bank march fixes their count, and a quad region's size parameters take
  RAS2025's nominal size (below). So the RAS2025 paver reproduces the graded
  floodplains next to quad regions bit for bit on all 11 raw `q_` references.
- **Observed (v5, translated references).** The floodplains next to a
  quad region depend on where the domain sits, in RAS2025 as in v5.
  `raw_q_str_b25_c8x12` gives 3446 cells. Translated by (1000, 1000) ft
  (`raw_qx_t1k`) RAS2025 gives 3442, and translated by (2030226.375,
  337835.795) ft (`raw_qx_tbe`) it gives 3420. The quad region keeps its 792
  cells; only the paved triangles change. v5 matches both translated
  references bit for bit. For a (0.5, 0.25) ft translation, RAS2025's
  `migrate exportmesh` wrote no mesh group in two attempts, so there is no
  fixture. Its log reports 3434 cells, the count v5 gives there. A likely
  cause, not traced: the paver's priority queue orders near-equal
  circumradii by values whose rounding changes with the coordinates.
- **v5 stress run.** 120 random single-region channels were run through the
  CLI: 300 to 3000 ft long, 30 to 500 ft wide, meander amplitude up to 1.5
  widths, 2 to 14 cells across each end, raw and `Default()`. 113 were meshed
  by the RAS2025 path. 4 fell back to the v4 grid and meshed. 3 failed on both
  paths, with a folded or non-convex cell in the v4 grid: channels only 1.5 to
  2.3 widths long with a meander amplitude of 1.3 to 1.5 widths. RAS2025
  itself was not run on these inputs; see
  [Not implemented (v5)](#not-implemented-v5).

### Computational centers

- **Documented.** Nothing.
- **Observed** on all six references and the 1DModel export:
  - Every cell whose faces are all straight has its center exactly at its area
    centroid (to about 1e-13 relative): every triangle and every Cartesian quad.
  - In the 1DModel export, the 35 triangles not at their centroid are exactly
    the 35 triangles with a multipoint face; the other 105 are exact.
  - For cells with multipoint faces the center is not the facepoint-ring
    centroid, the true-polygon centroid, the vertex mean, the perimeter
    centroid, or the circumcenter. A fitted segment weight is not constant
    (0.3 to 1.6). The center lies within about 1% of sqrt(area) of the
    true-polygon centroid (median 0.2% to 0.8%).
- **v2 study.** On the 694 curved cells of `channel_quad` and the 32 of
  `arc_bias_curve` the true-polygon centroid remains the best of: ring
  centroid, vertex mean, perimeter centroid, mean of true and ring centroids,
  float32 coordinates and de-duplicated vertex mean (median offset 0.19% and
  0.44% of sqrt(area), maximum 4.3% and 0.8%). None is exact; the rule is
  unchanged.
- **v1/v2.** `center_rule = "ras2025"` (default): area centroid of the true cell
  polygon (faces as polylines), pulled toward the facepoint-ring centroid only
  if needed to keep `center_margin` inside the ring. This is exact for
  straight-sided cells and within the observed tolerance otherwise.
  `orthogonal` (least-squares perpendicular-bisector point, the circumcenter of
  triangles) and `centroid` (facepoint-ring centroid) remain options.
- **RAS2025 (v5).** Cells whose faces are all straight use the area centroid
  of the simple polygon. Cells with at least one multipoint face use one of
  three formulas. The faces are taken in stored direction, and `m_k` is the
  arc-length midpoint of face `k`; a midpoint exactly on a vertex returns that
  vertex.
  - Quads use the bilinear-patch center `(m0 + m2) / 2 + (m1 + m3) / 2 -
    corner mean`.
  - Triangles use `sum_k (w c_k + (1 - w) m_opposite(k)) - 2 w sum_k c_k`
    with `w = 0.33333333333333`. If that point is outside the cell, the
    true-polygon centroid is used.
  - Cells with five or more sides use the true-polygon centroid.

  Rebuilding every center from the stored geometry of the 84 RAS2025
  reference meshes reproduces all 88,865 bit for bit, 8,346 bilinear quads
  and 268 triangles among them.
- **v5.** `center_rule = "ras2025"` applies these formulas to cells with
  multipoint faces outside quad-patch regions; quad-patch cells keep the
  quad path's own center computation, which is exact on the raw quad
  references. Our cell face order can start elsewhere than RAS2025's, so
  centers of curved cells agree to rounding (about 1e-12), not bit for bit.

### Post-processing recipes

- **Documented.** Per-region recipe, default `SwapEdges, Smooth, Merge(0),
  Smooth, Split(0.1)`; operations SwapEdges, scaled/sliding Smooth,
  SmoothAngles, Split, Merge, MergeFaces, RemoveFaces.
- **Observed** (`rec_*` references, one operation at a time on a uniform and
  a graded square, against the same input without a recipe):
  - `Recipe ""` skips post-processing (postprocessing time 1% instead of 25%);
    the raw mesh has the same cell count as the default one.
  - `SwapEdges()`, `Merge(0)`, `Merge(0.5)`, `Split(0.1)`: no change.
  - `Smooth()`: moves interior points only (260 of 510); the result equals
    `SwapEdges(), Smooth(), Merge(0), Smooth(), Split(0.1)` written out, which
    differs slightly from `Default()` (295 moved). Unset arcs slide along
    their arcs under the default recipe.
  - v3 study (superseded): on our raw topology every Jacobi variant left
    the same points fixed as RAS2025, which suggested simultaneous updates;
    area-weighted centroids came closest but none was exact. **RAS2025 (v4):**
    for a triangular region `Default()` is `SwapEdges()` (Delaunay flips, up
    to five passes), `Smooth(10)`, `RemoveFaces(0)`, `Smooth(10)`,
    `Split(0.1)`. `Smooth` is **Gauss-Seidel** in node order (the v3 Jacobi
    reading was wrong): each movable node moves by `0.25 T` times the
    area-weighted mean of `d / T` over its free faces and of `-T d / |d|^2`
    over its constrained faces (T the face target length, the size function
    at the face midpoint in float32; weights the adjacent cell areas over the
    face length), unless the move is under `1e-4 T`, invalidates a cell, or
    takes a sliding node past 90% of the way to an arc neighbor. Nodes on
    sized arcs are fixed; nodes on unsized arcs slide along them on the
    domain boundary, along breaklines and next to holes. A quad region's
    default is `Smooth(10)` of interior nodes, then `Split(0.25)`.
  - `SmoothAngles()`: moves more points (430 of 510).
  - `MergeFaces()`: removes interior points whose shortest face is short for
    the local size (11 of 510, 20 of 694), the neighbor staying in place.
  - `RemoveFaces()`: joins triangle pairs into quads (15 and 44 quads).
- **v4**: `recipe: "Default()"` on paved regions runs RAS2025's default
  (`face_centric::ras::recipe`) on a model of RAS2025's region mesh built in
  RAS2025's node, face and adjacency order, so the floating-point sums and the
  update order match: bit-exact on the default-recipe references, the slid
  unset-arc facepoints included. Other recipes, and `Default()` on regions the
  paver does not mesh, use the operations below.
- **v3**: `CentroidSmooth(n)` (default 2): `n` Jacobi passes moving every
  movable vertex to the area-weighted centroid of its cells. A move that
  leaves a cell invalid, or lowers its star's minimum angle below the smaller
  of its previous value and 30 degrees, is put back. Outside paved regions
  `Default()` means `SwapEdges(), CentroidSmooth(3)` (RAS2025's default,
  approximated). On the default-recipe references it restores the
  smoothed-seam matches (`tri_square` facepoints within 10%: 84.7% without a
  recipe, 89.6% with `Default()`).
- **v2** (`options.recipe`, applied to the final cells; empty = none, the
  raw paving): `SwapEdges()` (Delaunay flips of unconstrained
  triangle pairs), `Smooth(n)` (damped umbrella), `SmoothAngles(n)`
  (angle-bisector targets), `MergeFaces(r)` (short-face removal: a paved
  vertex whose shortest face is below `r` x local size merges into that
  neighbor), `RemoveFaces(t)` (triangle pairs whose circumcenters are within
  `t` face lengths become quads), and two of our own: `Orthogonalize(n)` and
  `LimitGrowth(r)` (local search on paved vertices minimizing squared
  orthogonality deviation, plus adjacent-area ratios above `r`). Only paved
  vertices move; arc facepoints and structured nodes never do. Every change
  keeps cells strictly convex; merges keep angles of at least 25 degrees and
  optimizer moves keep the local minimum angle (or 30 degrees). The
  operations reproduce the RAS2025 effects qualitatively, not its positions.
  Measured on the uniform and graded squares: `Orthogonalize(4)` lowers the
  mean orthogonality from 1.10 to 1.05 and 3.39 to 2.50 degrees,
  `LimitGrowth(1.5)` the maximum growth ratio of the graded square from 3.01 to
  2.55. `MergeFaces` in graded zones costs orthogonality (it is opt-in).
  `Merge(t)` stays as `merge_triangles`/`merge_threshold`.

## Isolation references

[`ras2025/isolation/generate.py`](../examples/face_centric/ras2025/isolation/generate.py)
writes the inputs (87 cases; `--raw` adds a no-recipe variant of each), and
[`ras2025/isolation/bend.py`](../examples/face_centric/ras2025/isolation/bend.py)
writes the twelve `b_*` bend inputs; `build_reference.py` turns them into
RAS2025 0.1.0.5048 references. Every reference (input, conceptual and meshed
`.h5`, exported HDF, fixture, `PROVENANCE.json` with commands, output tails
and SHA-256 values) is kept outside the repository under the reference root
`%LOCALAPPDATA%\CLB\fast-mesh-fixtures\ras2025\`: `conceptual/` holds the
six v1 cases, and `isolation/` holds `iso`/`isoref`, `quad`/`quadref`,
`rec`/`recref`, `bend`/`bendref` and `ref` (the raw versions of the six v1
cases). The v5 cases (prefixes `ac_`, `i_`, `m_`, 13 cases written by
`generate.py` in our schema, which `build_reference.py` now maps to RAS2025's
arc attributes, with NaN for a region without a size) are in `isolation/v5`
(inputs, also the `raw_a_*` inputs with their RAS2025 sidecar options written
in our schema) and `isolation/v5ref` (references).

| Prefix | Isolates | Main finding |
|---|---|---|
| `t_` | Paving: square, 1000 x 730 rectangle, rotated square, triangle, reversed arcs, node order, region size 40/80 with 50 ft arcs | Lattice aligned with an arc at the topmost node; apex rows on the other arcs; node order irrelevant, arc direction relevant. |
| `u_` | Unset arcs: direction, fine size 5/10/20, stretch 0.1, region size 80 | Exact march rule (all ten sequences). |
| `a_` | Count 13, spacing 33, bias with count and with spacing, Constrained, Floating, magnetism 0.5/1, straight-line distance, AreaWeight, follow-exactly on/off on a curved arc | Constant and count arcs exact and fixed; Floating grades from the start node; others no effect alone. |
| `s_`, `r_` | Stretch 0.1/0.2/0.4 with a 10 ft arc; region size 25/100 | Row-wise growth (gradient factor); lattice side = region size. |
| `c_` | Cartesian 40 and 40 x 25, rotation 0/30, arcs 20/40/80 | Grid origin rule (exact); RAS2025 fails when unrotated grid lines meet the arcs. |
| `cb_`, `cbs0_` | Cartesian boundary band (v5): rotation 15/30/45/60, 30 x 50 grid, arcs 38.5/80, unset arcs, a hole, a triangular neighbor, a pentagon with a curved arc; `cbs0_`: three of them with stretch rate 0 | Unset arcs re-placed at grid crossings within 5% of the grid size; sized arcs fixed; without a stretch rate the gaps are plain triangulations. Bit-exact on eleven of thirteen. |
| `q_` | Quad channels: bank spacing 25/40, cross count 4/8/8-to-12, region size 15/25/50, meander amplitude 0/0.5/1 | Region size and cross count do not change the along count. |
| `qx_` | `raw_q_str_b25_c8x12` translated by (0.5, 0.25), (1000, 1000) and (2030226.375, 337835.795) ft (`transl`/`translref`) | RAS2025's floodplain paving changes with the translation; the quad region does not. |
| `b_` | Quad-only bends: meander width 50/100/200/400, amplitude 0.25/0.75/1.5, one straight bank, annulus sectors 90/180 degrees, 40 ft spacing | The along count depends on width; on sectors it is the harmonic mean of the banks. |
| `rec_` | One recipe operation at a time | See [Post-processing recipes](#post-processing-recipes). |
| `ac_` (v5) | On the curved arc: straight-line distance with magnetism 0.5, magnetism 1, AreaWeight 1, bias 3 with spacing 40, Floating; RAS2025 arc rules on the curve and on an L-shaped arc | Every arc option bit-exact, raw and with `Default()`. |
| `i_` (v5) | Size inference: two regions (40, 80) sharing a blank arc; a blank region next to a sized one; two blank regions sized by their arcs; one blank region | RAS2025's interpolation reproduced bit for bit. |
| `qi_` (v5) | Blank banks of quad channels (straight, meander; quad size 25 and 50) next to sized floodplains | RAS2025's quad pass reproduced; RAS2025 quad path taken (bit-exact). |
| `m_` (v5) | Two disjoint parts; a part with a hole and a second part | Meshes bit-exact; RAS2025's own `exportmesh` writes only one boundary loop per area (65 perimeter points for two parts). |

## Parity against RAS2025

`face-centric-compare <input.json> <fixture.json>` generates the mesh and
compares it with the RAS2025 export of the same input: the fraction of
reference facepoints, faces (both facepoints matched to the two facepoints of
one of our faces) and cell centers with a match within a tolerance relative to
the median reference face length (exact = 1e-6), the facepoint-set Hausdorff
distance and per-region cell-count deltas. `--mesh <dump>` compares a saved
mesh. Below, v4 is `main` at `db147f6` and v5 is this version, both measured
with the same comparison (the pinned values of `parity_expected.json`). `raw_`
rows compare with RAS2025 run without its recipe; rows without a prefix compare
with RAS2025's default recipe, and `default_recipe_` rows apply our `Default()`
to the same input. "–" marks cases added in v5.

| Case | Cells v4 / v5 (RAS2025) | Facepoints exact v4 / v5 | Facepoints within 10% v4 / v5 | Faces within 10% v4 / v5 | Centers within 10% v4 / v5 |
|---|---|---|---|---|---|
| `tri_square` | 938 / 938 (938) | 42.2 / **42.2** | 85.5 / **85.5** | 77.0 / **77.0** | 94.9 / **94.9** |
| `raw_tri_square` | 938 / 938 (938) | 100.0 / **100.0** | 100.0 / **100.0** | 100.0 / **100.0** | 100.0 / **100.0** |
| `cart_rotated` | 952 / 952 (918) | 86.3 / **86.3** | 91.0 / **91.0** | 84.3 / **84.3** | 84.5 / **84.5** |
| `raw_cart_rotated` | 952 / 952 (918) | 86.3 / **86.3** | 91.0 / **91.0** | 84.3 / **84.3** | 84.5 / **84.5** |
| `hole_square` | 1218 / 1218 (1218) | 20.6 / **20.6** | 64.6 / **64.6** | 42.9 / **42.9** | 81.0 / **81.0** |
| `raw_hole_square` | 1218 / 1218 (1218) | 100.0 / **100.0** | 100.0 / **100.0** | 100.0 / **100.0** | 100.0 / **100.0** |
| `arc_bias_curve` | 1070 / 1070 (1072) | 21.5 / **21.5** | 67.1 / **67.1** | 46.5 / **46.5** | 85.4 / **85.4** |
| `raw_arc_bias_curve` | 1070 / 1070 (1072) | 98.6 / **98.6** | 98.6 / **98.6** | 97.7 / **97.7** | 98.5 / **98.5** |
| `channel_quad` | 3308 / 3304 (3304) | 7.6 / **15.5** | 65.2 / **83.1** | 50.0 / **69.0** | 59.5 / **91.3** |
| `raw_channel_quad` | 3308 / 3304 (3304) | 17.5 / **100.0** | 67.2 / **100.0** | 53.9 / **100.0** | 59.2 / **100.0** |
| `unset_arcs` | 1234 / 1234 (1234) | 14.8 / **14.8** | 58.4 / **58.4** | 39.3 / **39.3** | 72.3 / **72.3** |
| `raw_unset_arcs` | 1234 / 1234 (1234) | 100.0 / **100.0** | 100.0 / **100.0** | 100.0 / **100.0** | 100.0 / **100.0** |
| `default_recipe_tri_square` | 938 / 938 (938) | 100.0 / **100.0** | 100.0 / **100.0** | 100.0 / **100.0** | 100.0 / **100.0** |
| `default_recipe_channel_quad` | 3308 / 3304 (3304) | 7.6 / **100.0** | 65.9 / **100.0** | 51.8 / **100.0** | 59.1 / **100.0** |
| `default_recipe_unset_arcs` | 1234 / 1234 (1234) | 100.0 / **100.0** | 100.0 / **100.0** | 100.0 / **100.0** | 100.0 / **100.0** |
| `raw_t_sq50` | 938 / 938 (938) | 100.0 / **100.0** | 100.0 / **100.0** | 100.0 / **100.0** | 100.0 / **100.0** |
| `raw_t_rot30` | 924 / 924 (924) | 100.0 / **100.0** | 100.0 / **100.0** | 100.0 / **100.0** | 100.0 / **100.0** |
| `raw_t_rect_730` | 696 / 696 (696) | 100.0 / **100.0** | 100.0 / **100.0** | 100.0 / **100.0** | 100.0 / **100.0** |
| `raw_t_tri_shape` | 420 / 420 (420) | 100.0 / **100.0** | 100.0 / **100.0** | 100.0 / **100.0** | 100.0 / **100.0** |
| `raw_t_sq50_cw` | 932 / 932 (932) | 100.0 / **100.0** | 100.0 / **100.0** | 100.0 / **100.0** | 100.0 / **100.0** |
| `raw_r_size25` | 3698 / 3698 (3698) | 100.0 / **100.0** | 100.0 / **100.0** | 100.0 / **100.0** | 100.0 / **100.0** |
| `raw_r_size100` | 240 / 240 (240) | 100.0 / **100.0** | 100.0 / **100.0** | 100.0 / **100.0** | 100.0 / **100.0** |
| `raw_s_stretch01` | 1962 / 1962 (1962) | 100.0 / **100.0** | 100.0 / **100.0** | 100.0 / **100.0** | 100.0 / **100.0** |
| `raw_s_stretch04` | 1270 / 1270 (1270) | 100.0 / **100.0** | 100.0 / **100.0** | 100.0 / **100.0** | 100.0 / **100.0** |
| `raw_u_base` | 1234 / 1234 (1234) | 100.0 / **100.0** | 100.0 / **100.0** | 100.0 / **100.0** | 100.0 / **100.0** |
| `raw_u_fine5` | 1991 / 1991 (1991) | 100.0 / **100.0** | 100.0 / **100.0** | 100.0 / **100.0** | 100.0 / **100.0** |
| `raw_a_count13` | 861 / 861 (861) | 100.0 / **100.0** | 100.0 / **100.0** | 100.0 / **100.0** | 100.0 / **100.0** |
| `raw_c_40x25_rot0` | 918 / 918 (854) | 87.1 / **87.1** | 94.9 / **94.9** | 91.0 / **91.0** | 84.1 / **84.1** |
| `raw_c_40_rot30` | 616 / 616 (538) | 84.5 / **84.5** | 93.7 / **93.7** | 88.7 / **88.7** | 84.4 / **84.4** |
| `q_mea_b40_c8` | 2740 / 2740 (2740) | 9.4 / **15.6** | 80.3 / **81.5** | 66.0 / **67.4** | 85.9 / **89.6** |
| `raw_q_mea_b40_c8` | 2740 / 2740 (2740) | 17.7 / **100.0** | 97.3 / **100.0** | 95.3 / **100.0** | 95.4 / **100.0** |
| `q_str_b25_c8x12` | 3364 / 3446 (3446) | 13.1 / **41.2** | 65.8 / **87.3** | 53.9 / **76.4** | 57.0 / **93.5** |
| `raw_q_str_b25_c8x12` | 3364 / 3446 (3446) | 27.3 / **100.0** | 67.1 / **100.0** | 55.9 / **100.0** | 58.1 / **100.0** |
| `q_str_b25_c8` | 3202 / 3292 (3292) | 7.8 / **42.4** | 48.0 / **86.0** | 32.9 / **73.3** | 37.1 / **94.2** |
| `raw_q_str_b25_c8` | 3202 / 3292 (3292) | 13.5 / **100.0** | 50.2 / **100.0** | 35.6 / **100.0** | 37.2 / **100.0** |
| `q_mea_b25_c8` | 3308 / 3304 (3304) | 7.6 / **15.5** | 65.2 / **83.1** | 50.0 / **69.0** | 59.5 / **91.3** |
| `raw_q_mea_b25_c8` | 3308 / 3304 (3304) | 17.5 / **100.0** | 67.2 / **100.0** | 53.9 / **100.0** | 59.2 / **100.0** |
| `b_sector90` | 240 / 240 (240) | 6.5 / **27.2** | 100.0 / **100.0** | 100.0 / **100.0** | 100.0 / **100.0** |
| `b_sector180` | 480 / 480 (480) | 3.6 / **24.8** | 100.0 / **100.0** | 100.0 / **100.0** | 100.0 / **100.0** |
| `b_w50` | 680 / 680 (680) | 2.6 / **32.6** | 100.0 / **100.0** | 100.0 / **100.0** | 100.0 / **100.0** |
| `b_w200` | 656 / 656 (656) | 2.5 / **24.1** | 98.1 / **100.0** | 97.1 / **100.0** | 98.0 / **100.0** |
| `b_w400` | 632 / 632 (632) | 2.5 / **24.2** | 90.6 / **99.9** | 86.8 / **99.7** | 91.6 / **100.0** |
| `b_w200_sp40` | 416 / 416 (416) | 3.8 / **25.2** | 100.0 / **100.0** | 100.0 / **100.0** | 100.0 / **100.0** |
| `b_a1.5` | 672 / 652 (652) | 2.4 / **24.7** | 63.3 / **96.1** | 52.7 / **93.7** | 64.4 / **98.3** |
| `b_one_meander` | 656 / 656 (656) | 2.4 / **24.1** | 42.6 / **100.0** | 31.5 / **100.0** | 38.9 / **100.0** |
| `raw_b_w50` | – / 680 (680) | – / **100.0** | – / **100.0** | – / **100.0** | – / **100.0** |
| `raw_b_w100` | – / 672 (672) | – / **100.0** | – / **100.0** | – / **100.0** | – / **100.0** |
| `raw_b_w200` | – / 656 (656) | – / **100.0** | – / **100.0** | – / **100.0** | – / **100.0** |
| `raw_b_w400` | – / 632 (632) | – / **100.0** | – / **100.0** | – / **100.0** | – / **100.0** |
| `raw_b_a0.25` | – / 640 (640) | – / **100.0** | – / **100.0** | – / **100.0** | – / **100.0** |
| `raw_b_a0.75` | – / 656 (656) | – / **100.0** | – / **100.0** | – / **100.0** | – / **100.0** |
| `raw_b_a1.5` | – / 652 (652) | – / **100.0** | – / **100.0** | – / **100.0** | – / **100.0** |
| `raw_b_one_meander` | – / 656 (656) | – / **100.0** | – / **100.0** | – / **100.0** | – / **100.0** |
| `raw_b_one_straight` | – / 656 (656) | – / **100.0** | – / **100.0** | – / **100.0** | – / **100.0** |
| `raw_b_sector90` | – / 240 (240) | – / **100.0** | – / **100.0** | – / **100.0** | – / **100.0** |
| `raw_b_sector180` | – / 480 (480) | – / **100.0** | – / **100.0** | – / **100.0** | – / **100.0** |
| `raw_b_w200_sp40` | – / 416 (416) | – / **100.0** | – / **100.0** | – / **100.0** | – / **100.0** |
| `raw_b_str` | – / 640 (640) | – / **100.0** | – / **100.0** | – / **100.0** | – / **100.0** |
| `raw_b_str_c8x12` | – / 792 (792) | – / **100.0** | – / **100.0** | – / **100.0** | – / **100.0** |
| `raw_b_w200_c8x12` | – / 794 (794) | – / **100.0** | – / **100.0** | – / **100.0** | – / **100.0** |
| `default_recipe_b_w50` | – / 680 (680) | – / **100.0** | – / **100.0** | – / **100.0** | – / **100.0** |
| `default_recipe_b_w100` | – / 672 (672) | – / **100.0** | – / **100.0** | – / **100.0** | – / **100.0** |
| `default_recipe_b_w200` | – / 656 (656) | – / **100.0** | – / **100.0** | – / **100.0** | – / **100.0** |
| `default_recipe_b_w400` | – / 632 (632) | – / **100.0** | – / **100.0** | – / **100.0** | – / **100.0** |
| `default_recipe_b_a0.25` | – / 640 (640) | – / **100.0** | – / **100.0** | – / **100.0** | – / **100.0** |
| `default_recipe_b_a0.75` | – / 656 (656) | – / **100.0** | – / **100.0** | – / **100.0** | – / **100.0** |
| `default_recipe_b_a1.5` | – / 652 (652) | – / **100.0** | – / **100.0** | – / **100.0** | – / **100.0** |
| `default_recipe_b_one_meander` | – / 656 (656) | – / **100.0** | – / **100.0** | – / **100.0** | – / **100.0** |
| `default_recipe_b_one_straight` | – / 656 (656) | – / **100.0** | – / **100.0** | – / **100.0** | – / **100.0** |
| `default_recipe_b_sector90` | – / 240 (240) | – / **100.0** | – / **100.0** | – / **100.0** | – / **100.0** |
| `default_recipe_b_sector180` | – / 480 (480) | – / **100.0** | – / **100.0** | – / **100.0** | – / **100.0** |
| `default_recipe_b_w200_sp40` | – / 416 (416) | – / **100.0** | – / **100.0** | – / **100.0** | – / **100.0** |
| `default_recipe_b_str` | – / 640 (640) | – / **100.0** | – / **100.0** | – / **100.0** | – / **100.0** |
| `default_recipe_b_str_c8x12` | – / 792 (792) | – / **100.0** | – / **100.0** | – / **100.0** | – / **100.0** |
| `default_recipe_b_w200_c8x12` | – / 794 (794) | – / **100.0** | – / **100.0** | – / **100.0** | – / **100.0** |
| `default_recipe_q_mea_b25_c8` | – / 3304 (3304) | – / **100.0** | – / **100.0** | – / **100.0** | – / **100.0** |
| `default_recipe_q_mea_b40_c8` | – / 2740 (2740) | – / **100.0** | – / **100.0** | – / **100.0** | – / **100.0** |
| `default_recipe_q_str_b25_c8` | – / 3292 (3292) | – / **100.0** | – / **100.0** | – / **100.0** | – / **100.0** |
| `default_recipe_q_str_b25_c8x12` | – / 3446 (3446) | – / **100.0** | – / **100.0** | – / **100.0** | – / **100.0** |
| `q_half_b25_c8` | – / 3320 (3320) | – / **15.3** | – / **85.0** | – / **71.9** | – / **92.5** |
| `raw_q_half_b25_c8` | – / 3320 (3320) | – / **100.0** | – / **100.0** | – / **100.0** | – / **100.0** |
| `default_recipe_q_half_b25_c8` | – / 3320 (3320) | – / **100.0** | – / **100.0** | – / **100.0** | – / **100.0** |
| `q_mea_b25_c4` | – / 2976 (2976) | – / **18.1** | – / **80.9** | – / **66.2** | – / **91.5** |
| `raw_q_mea_b25_c4` | – / 2976 (2976) | – / **100.0** | – / **100.0** | – / **100.0** | – / **100.0** |
| `default_recipe_q_mea_b25_c4` | – / 2976 (2976) | – / **100.0** | – / **100.0** | – / **100.0** | – / **100.0** |
| `q_mea_b25_c8_size50` | – / 3304 (3304) | – / **15.5** | – / **83.1** | – / **69.0** | – / **91.3** |
| `raw_q_mea_b25_c8_size50` | – / 3304 (3304) | – / **100.0** | – / **100.0** | – / **100.0** | – / **100.0** |
| `default_recipe_q_mea_b25_c8_size50` | – / 3304 (3304) | – / **100.0** | – / **100.0** | – / **100.0** | – / **100.0** |
| `q_str_b25_c4` | – / 2982 (2982) | – / **31.5** | – / **83.8** | – / **70.2** | – / **94.4** |
| `raw_q_str_b25_c4` | – / 2982 (2982) | – / **100.0** | – / **100.0** | – / **100.0** | – / **100.0** |
| `default_recipe_q_str_b25_c4` | – / 2982 (2982) | – / **100.0** | – / **100.0** | – / **100.0** | – / **100.0** |
| `q_str_b25_c8_size15` | – / 3292 (3292) | – / **42.4** | – / **86.0** | – / **73.3** | – / **94.2** |
| `raw_q_str_b25_c8_size15` | – / 3292 (3292) | – / **100.0** | – / **100.0** | – / **100.0** | – / **100.0** |
| `default_recipe_q_str_b25_c8_size15` | – / 3292 (3292) | – / **100.0** | – / **100.0** | – / **100.0** | – / **100.0** |
| `q_str_b25_c8_size50` | – / 3292 (3292) | – / **42.4** | – / **86.0** | – / **73.3** | – / **94.2** |
| `raw_q_str_b25_c8_size50` | – / 3292 (3292) | – / **100.0** | – / **100.0** | – / **100.0** | – / **100.0** |
| `default_recipe_q_str_b25_c8_size50` | – / 3292 (3292) | – / **100.0** | – / **100.0** | – / **100.0** | – / **100.0** |
| `q_str_b40_c8` | – / 2802 (2802) | – / **45.5** | – / **85.8** | – / **78.4** | – / **91.4** |
| `raw_q_str_b40_c8` | – / 2802 (2802) | – / **100.0** | – / **100.0** | – / **100.0** | – / **100.0** |
| `default_recipe_q_str_b40_c8` | – / 2802 (2802) | – / **100.0** | – / **100.0** | – / **100.0** | – / **100.0** |
| `raw_qx_t1k` | – / 3442 (3442) | – / **100.0** | – / **100.0** | – / **100.0** | – / **100.0** |
| `raw_qx_tbe` | – / 3420 (3420) | – / **100.0** | – / **100.0** | – / **100.0** | – / **100.0** |

How to read this:

- Every raw triangular reference is at 100%: facepoints exact (they are
  bit-identical to RAS2025's), faces and centers. The same holds with the
  default recipe (`default_recipe_tri_square`, `default_recipe_unset_arcs`),
  slid boundary facepoints included. Rows without a prefix and without our
  recipe (`tri_square`, `unset_arcs`, `hole_square`, `arc_bias_curve`, and the
  plain `q_` and `b_` rows) compare raw output with RAS2025's post-processed
  mesh.
- Quad regions (v5): every raw `b_` and `q_` reference and every
  `default_recipe_b_` and `default_recipe_q_` case is at 100%: quad regions
  and the paved floodplains next to them are bit-exact, raw or with
  `Default()`, and so are faces and centers.
- Cell counts now equal RAS2025's on every quad and bend reference. These
  include `b_a1.5` (652; v4 had 672) and the `q_str` channels (v4 was 82 and
  90 cells short). `channel_quad` and `q_mea_b25_c8` give identical results.
- `raw_arc_bias_curve` is at 98.6%: 8 interior facepoints next to its biased
  arcs differ.
- Cartesian rows are unchanged in v4 (RAS2025's boundary band was not
  implemented). v5 results are in the next table.
- No pinned v4 fraction dropped. Within v5, the nominal quad size lowered
  only the plain `q_mea_b40_c8` row: facepoints within 10% went from 81.53%
  to 81.47%, and faces from 67.49% to 67.42%. Both are still above v4. That
  row compares raw output with RAS2025's post-processed mesh, and it moved
  because the raw floodplain now equals RAS2025's raw floodplain.

**v5 (Cartesian boundary band).** These rows use the same metrics, v4
against v5 (`-` marks a case new in v5). Every other row of the table above
is unchanged within the 0.0005 tolerance.

| Case | Cells v4 / v5 (RAS2025) | Facepoints exact v4 / v5 | Facepoints within 10% v4 / v5 | Faces within 10% v4 / v5 | Centers within 10% v4 / v5 |
|---|---|---|---|---|---|
| `cart_rotated` | 952 / 918 (918) | 86.3 / **100.0** | 91.0 / **100.0** | 84.3 / **100.0** | 84.5 / **100.0** |
| `raw_cart_rotated` | 952 / 918 (918) | 86.3 / **100.0** | 91.0 / **100.0** | 84.3 / **100.0** | 84.5 / **100.0** |
| `raw_c_40x25_rot0` | 918 / 854 (854) | 87.1 / **94.4** | 94.9 / **100.0** | 91.0 / **100.0** | 84.1 / **100.0** |
| `raw_c_40_rot30` | 616 / 538 (538) | 84.5 / **100.0** | 93.7 / **100.0** | 88.7 / **100.0** | 84.4 / **100.0** |
| `raw_c_40x25_rot30` | - / 918 (918) | - / **100.0** | - / **100.0** | - / **100.0** | - / **100.0** |
| `raw_c_40_rot0_arc20` | - / 1449 (1449) | - / **100.0** | - / **100.0** | - / **100.0** | - / **100.0** |
| `raw_cb_40_rot15` | - / 550 (550) | - / **100.0** | - / **100.0** | - / **100.0** | - / **100.0** |
| `raw_cb_40_rot45` | - / 538 (538) | - / **100.0** | - / **100.0** | - / **100.0** | - / **100.0** |
| `raw_cb_30x50_rot60` | - / 600 (600) | - / **100.0** | - / **100.0** | - / **100.0** | - / **100.0** |
| `raw_cb_40_rot30_arc38` | - / 532 (532) | - / **100.0** | - / **100.0** | - / **100.0** | - / **100.0** |
| `raw_cb_40_rot30_arc80` | - / 560 (560) | - / **100.0** | - / **100.0** | - / **100.0** | - / **100.0** |
| `raw_cb_40_rot30_hole` | - / 518 (518) | - / **100.0** | - / **100.0** | - / **100.0** | - / **100.0** |
| `raw_cb_40_rot30_tri` | - / 800 (800) | - / **100.0** | - / **100.0** | - / **100.0** | - / **100.0** |
| `raw_cb_40_rot20_curve` | - / 516 (516) | - / **99.4** | - / **100.0** | - / **100.0** | - / **100.0** |
| `raw_cb_40_rot30_unset` | - / 608 (608) | - / **100.0** | - / **100.0** | - / **100.0** | - / **100.0** |
| `raw_cb_40_rot15_unset` | - / 578 (578) | - / **97.9** | - / **100.0** | - / **100.0** | - / **100.0** |
| `raw_cbs0_40_rot30_arc80` | - / 450 (450) | - / **100.0** | - / **100.0** | - / **100.0** | - / **100.0** |
| `raw_cbs0_40_rot0_arc20` | - / 590 (590) | - / **100.0** | - / **100.0** | - / **100.0** | - / **100.0** |
| `raw_cbs0_40_rot30_hole` | - / 516 (516) | - / **100.0** | - / **100.0** | - / **100.0** | - / **100.0** |

- 16 of the 18 references are bit-exact, and every cell count matches.
- The stretch-rate-0 references (`cbs0_`) separate the paver from the
  cleanup. Their gaps have no paver points, so an exact `cbs0_` row with an
  inexact stretch-0.2 row of the same geometry places the difference in the
  paving.
- `raw_c_40x25_rot0`: the top and bottom arcs lie on grid lines, and their
  facepoints shift by 1.34 to 1.36 ft along the arc in the opposite direction
  from RAS2025. RAS2025 moves the first interior node of each of these arcs
  toward the arc's start corner, and the rest follow. Ours keeps the first
  node and moves the last one. The left and right arcs are exact. Ruled out:
  the walk numbering (reversing it breaks every other case); the gap ring
  starts (seven outer and seven hole rotations leave the shift unchanged);
  the triangle diagonals (the top row is already all quads when the
  optimizer runs); the face targets (40 at both ends); and a floating-point
  tie (our loss has a clear minimum at the first node). Our optimizer moves
  RAS2025's final positions by at most about 0.02 ft, so its loss is close
  to RAS2025's and the paths differ. The same geometry without a stretch
  rate is exact.
- `raw_cb_40_rot15_unset`: the inexact facepoints are pairs, symmetric
  under a half turn, on the left and right arcs, the same pattern as
  `raw_c_40x25_rot0`.
- `raw_cb_40_rot20_curve`: the cell count matches; five facepoints on the
  curved arc differ by up to 0.003 ft.

### Parity regression test

`tests/face_centric_parity.rs` pins the parity of 156 cases (`raw_`, default
recipe, `Default()` recipe and the `q_` and `b_` channels; v5 added the raw
and `Default()` cases of all 11 `q_` and 15 `b_` references and the two
translated `qx_` references, seven `raw_a_*` arc-option cases, the `ac_`,
`i_` and `m_` cases raw and with `Default()`, the `qi_` blank-bank channels
raw and with `Default()`, and the 15 `c_`/`cb_`/`cbs0_` Cartesian cases) in
[`ras2025/parity_expected.json`](../examples/face_centric/ras2025/parity_expected.json):
facepoints exact, within 1% and within 10%, faces and centers within 10%, and
the cell counts. It needs the reference root:

```text
FAST_MESH_RAS2025_DIR=<fixtures>/ras2025 cargo test --release --test face_centric_parity
```

Without `FAST_MESH_RAS2025_DIR` it reports a skip and passes (CI). A case fails
when a fraction drops more than 0.0005 below its pinned value or the cell-count
difference to RAS2025 grows. Improvements are printed;
`FAST_MESH_PARITY_BLESS=1` rewrites the pinned file from the current build
(review the diff), and `FAST_MESH_PARITY_FILTER=<text>` runs matching cases
only. Inputs prefixed `repo:` are in this repository; the others and every
reference are under the reference root.

The 1DModel tutorial export (no conceptual input exists for it) remains a
statistical reference only: 1202 cells (140 triangles, 1062 quads), 2021 of
2447 faces multipoint.

## HEC-RAS 7.0.1 usability

A face_centric mesh for a real project domain: a copy of the public HEC
Muncie example (7.0 example projects, extracted with `RasExamples`), area
`2D Interior Area` (5391 HEC cells), plan 04. The conceptual mesh is one closed
arc through all 169 perimeter vertices and one triangular region at 60 ft
(8905 cells, 345 perimeter faces). It was written as a locked area
(`Attributes.Locked = 1` and `2D Locked=-1`) twice: by `face-centric-export
--into` with RAS Commander text edits (`GeomStorage.set_2d_flow_area_settings(locked=True)`,
`GeomMesh.write_computation_points` with our centers), and by the end-to-end
`mesh --mode face_centric --conceptual` command (replace mode). HEC-RAS 7.0.1
ran only through RAS Commander (`GeomPreprocessor.run_geometry_preprocessor`,
`RasPlan.update_simulation_date` to 6 h, `RasCmdr.compute_plan`).

| Check | Result (both paths identical) |
|---|---|
| Mesh kept | 16/16 mesh tables of the preprocessed geometry and of the plan HDF byte-identical to the written mesh; `Locked` still 1; property tables computed |
| Cell count | 8905 in the text seeds, `Attributes` and plan results |
| Results | plan completed; 8905/8905 maximum water surfaces finite; all 73 time steps finite; 4199 cells wet; maximum depth 9.5 ft |
| Volume error | -0.987 ac-ft (0.0128%); HEC's own mesh over the same window -0.799 ac-ft (0.0103%) |
| Against HEC's own mesh | maximum water surface of wet cells vs the nearest HEC cell: median +0.018 ft, p95 abs 0.32 ft; wet fraction 0.468 vs 0.483 |

Without the text seeds (first run) HEC-RAS still kept and ran the mesh, but it
rewrote `Attributes.Cell Count` to the 5391 text seeds, so readers that trust
that count (RAS Commander `HdfResultsMesh`) saw only the first 5391 cells.
Write the mesh's centers as the text seeds (the `mesh` command does). RAS
Commander was the PR #880 snapshot (`d153c76`, adds `locked=`); TCU status was
already accepted before and after, so `RasTcu.accept()` was not called.
Evidence: `%LOCALAPPDATA%\CLB\work\fm-facecentric3-tools\runs\` (`evidence.json`
per run, with hashes and every API call).

**v3 re-run.** The same domain and conceptual mesh went through the end-to-end
`mesh --mode face_centric` command (replace mode) twice with the v3 build
(merged with `main` at `e6ae402`, `hdf5` feature): without a recipe (the raw
paving) and with `recipe: "Default()"`. HEC-RAS 7.0.1 again ran only through
RAS Commander (same snapshot and calls); TCU status was accepted before and
after each run and `RasTcu.accept()` was not called.

| Check | Raw paving | `Default()` |
|---|---|---|
| Mesh quality (ours) | orthogonality mean 1.16 deg, 561 faces over 10 deg; minimum angle 12.8 deg; maximum growth 6.26 | orthogonality mean 0.99 deg, 143 faces over 10 deg; minimum angle 12.8 deg; maximum growth 6.26 |
| Mesh kept | 16/16 mesh tables of the preprocessed geometry and of the plan HDF byte-identical to the written mesh; `Locked` 1 | the same |
| Cell count | 8905 in `Attributes` and plan results | 8905 |
| Results | plan completed; 8905/8905 maximum water surfaces finite; all time steps finite; 4210 cells wet; maximum depth 9.52 ft | plan completed; 8905/8905 finite; all time steps finite; 4188 wet; maximum depth 9.52 ft |
| Volume error | -0.978 ac-ft (0.0126%) | -0.986 ac-ft (0.0128%) |

Evidence: `%LOCALAPPDATA%\CLB\work\fm-facecentric4-tools\runs\fc4_muncie_raw` and
`fc4_muncie_default` (`evidence.json` with hashes and every API call,
`manifest.json`, `conceptual.json`; the project copies were deleted after
recording).

**v4 re-run.** The same domain and conceptual mesh, meshed by the v4 build
(commit `14192fd`, `hdf5` feature) through `mesh --mode face_centric` (replace
mode, locked). The single triangular region is paved by the RAS2025 paver, with
and without the RAS2025 default recipe. HEC-RAS 7.0.1 ran only through RAS
Commander (the same snapshot and calls); TCU status was accepted before and
after each run and `RasTcu.accept()` was not called. Evidence and project
copies: a local evidence folder and `fc5_muncie_default`
(`evidence.json`).

| Check | Raw paving | `Default()` |
|---|---|---|
| Mesh quality (ours) | orthogonality mean 1.79 deg, 905 faces over 10 deg; minimum angle 7.7 deg; maximum growth 8.40 | orthogonality mean 0.99 deg, 66 faces over 10 deg; minimum angle 8.4 deg; maximum growth 8.44 |
| Mesh kept | 16/16 mesh tables of the preprocessed geometry and of the plan HDF byte-identical to the written mesh; `Locked` 1 | the same |
| Cell count | 8829 in `Attributes` and plan results | 8829 |
| Results | plan completed; 8829/8829 maximum water surfaces finite; all time steps finite; 4178 cells wet; maximum depth 9.53 ft | plan completed; 8829/8829 finite; all time steps finite; 4195 wet; maximum depth 9.53 ft |
| Volume error | -0.976 ac-ft (0.0126%) | -0.970 ac-ft (0.0125%) |

### Holes and disjoint parts as separate 2D areas (v5)

A HEC-RAS 2D flow area has one simple perimeter, so a mesh with holes or
several disjoint parts is written as several 2D areas
(`face_centric::boundary::split_parts`). Disjoint parts (cells joined by
faces) are separate areas. In a part with a hole, a strip of cells from the
hole to the outer boundary becomes its own area, so that both the rest and the
strip are simply connected. The strip runs along the axis direction (+x, -x,
+y, -y) that needs the fewest cells: the cells whose centers lie beyond the
hole's centroid and within its extent across that direction, widened by up to
one typical cell size if needed. A cut that leaves a pinch point or keeps the
hole closed is rejected and the next direction is tried. The `mesh` command
reads the lateral weir centerlines, connection lines and boundary-condition
lines of the geometry text, and a strip next to one of them is used only when
no other direction works (`protected_conflicts` in the manifest). The largest
part keeps the area's name; the others are `"<name> P2"`, `"<name> P3"`, ...,
shortened to HEC-RAS's 16 characters. Each new area gets a copy of the
area's text block (settings, Manning's n) with its own perimeter and seeds,
and a new `Attributes` row, polygon, seeds and mesh group in the geometry HDF
(`writer::replace_or_add_area_in_copy`). `face-centric-export` writes every
part too, standalone or into a copy.

Consequences, reported as warnings: faces along a cut are perimeter faces of
both areas, so HEC-RAS passes no flow across them unless the areas are
connected, and boundary conditions and connections stay on the original
name. A lateral structure, connection or boundary-condition line on an added
part's boundary is flagged, because it still references the original area.
HEC-RAS 7.0.1 rejects that case: on Muncie, a north-south split that leaves
lateral weir RS 7300 (which follows the north and west boundary) on the second
part stopped the plan run ("the user specified intersection for weir
stationing versus river station is not in numerical order"). RAS2025's own
`migrate exportmesh` writes only one boundary loop for such a mesh.

**HEC-RAS 7.0.1 qualification.** Muncie `2D Interior Area` (the same project
copy, plan 04 and 6 h window as above), meshed by `mesh --mode face_centric`
(replace mode, locked) with the branch build (`hdf5` feature; the executables'
SHA-256 values are in each `evidence.json`; they predate only the final
blank-region rule for unseeded regions, which these seeded inputs do not use),
and run with
`tools/e2e_acceptance.py` (a copy that uses `Path.absolute()` instead of
`resolve()` on the mapped drive). HEC-RAS 7.0.1 ran only through RAS
Commander 0.124.0 (`init_ras_project`,
`GeomPreprocessor.run_geometry_preprocessor`, `RasPlan.update_simulation_date`,
`RasCmdr.compute_plan`); TCU status was accepted before and after each run and
`RasTcu.accept()` was not called. Evidence and project copies:
a local evidence folder; inputs and
their generator in a local evidence folder.

| Check | `fca_muncie_hole`: a 300 ft square pond (hole) | `fca_muncie_island`: a 600 ft pond holding a 240 ft meshed island |
|---|---|---|
| Parts | 2: `2D Interior Area` 8482 cells, `2D Interior A P2` 331 (the strip north of the pond, clear of both lateral weirs) | 3: 8067, strip `P2` 584, island `P3` 46 |
| Mesh kept | 16/16 mesh tables of every area in the preprocessed geometry and in the plan HDF byte-identical to the written mesh; `Locked` 1 | the same, for all three areas |
| Results | plan completed; every maximum water surface finite (8482 + 331); 4069 cells wet; the strip stays dry | plan completed; all finite (8067 + 584 + 46); 3889 wet; strip and island dry |
| Volume error | -0.976 ac-ft (0.0126%) | -0.983 ac-ft (0.0127%) |

The strip and the island stay dry because no flow crosses into them: they
are separate areas without a connection.

The smallest angles and largest growth ratios are at the boundary, where the
perimeter arc keeps its corners (faces down to 4.5 ft); v3's lattice seeding
had 12.8 deg and 6.3 there.

### v5 quad acceptance

Two v5 quad meshes went through HEC-RAS 7.0.1's geometry preprocessor:
`channel_quad` raw and `q_str_b25_c8x12` with `Default()`. Each conceptual
input was translated (x and y offsets only) into the 2D area of a copy of
the public HEC `BaldEagleCrkMulti2D` example (7.0 example projects,
`RasExamples`): geometry `g09`, area `BaldEagleCr`, plan 03. The copy was
meshed by `mesh --mode face_centric --conceptual` (replace mode, locked; the
area perimeter becomes the mesh boundary). Two RAS Commander edits removed
features that were placed for the old domain.
`GeomLateral.delete_connection` removed the internal "Sayers Dam" SA/2D
connection. `GeomBcLines.add_bc_lines(replace_existing=True)` moved the
three BC lines onto the new perimeter: the inflow onto the west end of the
channel, the two normal-depth lines onto the east side. HEC-RAS ran only
through `GeomPreprocessor.run_geometry_preprocessor`. RAS Commander was the
`gpt-cmdr/ras-commander` checkout at `d80e45ace`. TCU status was accepted
before and after each run; `RasTcu.accept()` was not called.

| Check | `channel_quad` (raw) | `q_str_b25_c8x12` (`Default()`) |
|---|---|---|
| Written mesh | 3308 cells, 5368 faces, 2061 facepoints, locked | 3420 cells, 5604 faces, 2185 facepoints, locked |
| HEC-RAS 7.0.1 | return code 0; "2D Flow Area 'BaldEagleCr' tables complete"; "Finished Processing Geometry"; no error lines | the same |
| Mesh kept | 16/16 mesh tables byte-identical to the written mesh; `Locked` 1; cell, face and facepoint counts unchanged | the same |
| Property tables | `Cells Volume Elevation Info` (3464 rows with ghosts), `Faces Area Elevation Info` (5368); 3308/3308 cell minimum elevations finite | 3580 and 5604 rows; 3420/3420 finite |
| `run_geometry_preprocessor` | `FAILED`: `GEOMETRY_INPUT_CHANGED: Geometry/Land Cover (Manning's n)/Calibration Table` | the same |

The translated meshes have 3308 and 3420 cells (3304 and 3446 at the
reference origin). The difference is in the floodplains (see
[Quad (channel) regions](#quad-channel-regions), translated references).

The `FAILED` status does not come from the mesh. HEC-RAS 7.0.1 rewrites the
land-cover calibration table in every run of this project here: it
replaces `/` in class names with `-`, reorders rows and adds rows for other
classes. RAS Commander's completion contract requires that table to stay
byte-identical, but it skips the check for geometries that have structures.
Two controls with HEC's own mesh show this:

| Control | `run_geometry_preprocessor` |
|---|---|
| `g09` / plan 03 untouched (HEC's mesh, Sayers Dam present) | success; the calibration table was rewritten |
| `g09` with only Sayers Dam removed (HEC's mesh) | `FAILED` with the same `GEOMETRY_INPUT_CHANGED` |

The same procedure on Muncie (`g04`, plan 04, `channel_quad` raw) also
kept the mesh: 16/16 tables, 3304 cells, 5362 faces, property tables, 3304
finite elevations. The geometric preprocessor then stopped on Muncie's 1D
lateral structure ("too many 2D face (or 1D XS) intersections on the TW
side"), whose weir line follows the old perimeter. RAS Commander has no API
that removes a lateral structure, so Muncie was not used further.

Evidence: a local evidence folder, `fc6_be_q`, `fc6_cq_raw`,
`fc6_be_control` and `fc6_be_control2`. Each `evidence.json` lists every API
call and the result. The mesh runs add hashes and the table comparison, the
BaldEagle runs add the compute messages, and the controls add the
calibration table before and after.

## Meshing HEC-RAS 7.0.1 projects directly

`mesh <g##> --mode face_centric` writes a face_centric mesh into a HEC-RAS 7.0.1 project
(geometry text and HDF, locked) from three conceptual-mesh sources, chosen per area:

| Source | How | Module |
|---|---|---|
| A conceptual-mesh JSON | `--conceptual <area>=<input.json>` | `input.rs` |
| The 7.x geometry itself (no JSON) | no `--conceptual` for the area | `from701.rs` |
| A native RAS2025 project | `--conceptual <area>=<project.ras or geometry.h5>` (`hdf5` feature) | `ras2025_project.rs` |

Whatever the source, the conceptual mesh that was meshed is written next to the manifest as
`<g##>.<area>.conceptual.json`. It is a `face-centric-input/v0` file with a `derivation` record,
listed with its SHA-256 under `areas[].conceptual_input` and loadable with `--conceptual`. Meshing
it again gives the same mesh, and the same errors and warnings about the lines in
`derivation.lost_lines` and `derivation.moved_lines`. Straightened lines and tiny faces are then
reported by arc, not by the name of the supplied line, and lines merged into another one are not among
them. After a change of the geometry, derive it again. A JSON input is recorded by path and hash
instead.

### From HEC-RAS 7.x geometry (no JSON)

**RAS2025 has no mapping to reproduce.** RAS2025 0.1.0.5048 imports 7.x geometry with `migrate
geometry` (with or without `--classic`, also `migrate project`). For each 2D area it copies the **computed** 7.x
mesh as a finished mesh and writes an empty conceptual topology. An area without a computed mesh
becomes a null mesh, and property tables are a "TODO". Observed on Muncie `g04`: the migrated
`2D Interior Area` has node coordinates identical to the 7.x facepoints, and its `Mesh Topology`
has 0 nodes, 0 arcs and 0 regions. The two breaklines are gone. Nothing in RAS2025 turns 7.x
breaklines, spacings or refinement regions into arcs and regions.

**fast-mesh's own mapping (`fast-mesh 7.x-to-RAS2025 conceptual-mesh mapping v1`).** Because no
RAS2025 rule exists, the mapping below is ours. It is labeled as ours in the manifest
(`areas[].derivation.mapping` and `note`) and in the derived JSON. It reads the settings
`legacy_701` reads (`settings.rs`, with their documented defaults). Wherever it needs a choice, it
uses RAS2025's defaults for a newly drawn region and arc:

| 7.x input | Derived conceptual mesh |
|---|---|
| 2D area perimeter (`Storage Area Surface Line`) | one closed arc, face length = area cell size |
| keyhole perimeter (a slit walked out and back) | split at its repeated vertices; the doubled slit is removed and the inner ring becomes a hole region |
| area cell size (`Point Generation Data` dx, dy) | one triangle-paver region (RAS2025's default region type), size = min(dx, dy) |
| no positive `Spacing dx` (imported seeds; regional-watershed Mermentau `0,0,0,0`) | the area cell size is inferred from the stored seeds: `sqrt(perimeter area / stored seeds)`, the mean stored cell as a square; `spacing_dx`/`spacing_dy` sources read `inferred` and `derivation.approximations` records it. Without stored seeds the derivation stops with the typed error below |
| breakline, each part (HDF rows when they pair with the text, else the text) | an arc, face length = its near spacing (blank, 0 or NaN: the area cell size) |
| SA/2D connection centerline, each part (HDF rows when they pair with the text, else the text) | an arc, face length = its near spacing |
| refinement region, each ring (source HDF) | a closed arc at its perimeter spacing around a triangle-paver region of size min(dx, dy) |
| a breakline or connection on another one (within 1% of the cell size) or on the perimeter (within 25%) | merged into it; the kept arc takes the smaller face length (`derivation.merged_lines`). The distance is taken at the line's vertices and segment midpoints, and may be up to another 1% of the cell size in between. If the other line makes a detour that is farther away, the line is [merged in part](#lines-merged-in-part). A line that ends up more than 3% of its face length from the one that replaces it is [reported](#supplied-lines-and-the-derived-mesh) |
| breakline far spacing, near repeats, protection radius; refinement far spacing and repeats; dx ≠ dy | no RAS2025 equivalent: recorded under `derivation.approximations`, with a manifest warning |
| boundary-condition lines; lateral and inline structures | not mesh features: they stay in the geometry text, and HEC-RAS 7.0.1 assigns them to faces when it preprocesses (RAS Mapper 7.0.1 also enforces only SA/2D connection lines) |

Every region gets RAS2025's new-region defaults: stretch rate 0.3 (its triangle-paver value when
the stretch rate is unset), recipe `Default()` and RAS2025's arc rules (`arc_rules: "ras2025"`:
straight-line distance, magnetism 0.1, no corner retention). Crossing, touching and overlapping
arcs are made planar by [Fix Conceptual Mesh](#conceptual-model), with RAS2025's 1e-4 tolerance.
Pieces outside the perimeter are removed and counted (`derivation.fix`). Each planar face then
gets one region, found by winding number at an interior point:
- outside every 7.x perimeter ring, it is a hole;
- inside a refinement ring, it is that region (the smallest containing ring);
- otherwise, it is the area region.

Generated seeds (`legacy_701 --seeds generated`) need a positive `Spacing dx`, as RAS Mapper's
point generator does. For an area without one, `mesh` stops with a `settings` error that names
the stored `Storage Area Point Generation Data=`, says that RAS Mapper cannot generate seeds there
either, and, when the area has imported seeds, points to `--seeds stored`.

`--region-type` is accepted for a later per-area choice. Only `triangle_paver` is implemented;
`cartesian` and `quad` are typed `unsupported` errors.

**Real projects** (7.0 example projects, extracted with `RasExamples`; dry runs, 0 validation
errors on every area). The ratio is derived cells over the 7.x mesh's cells. Triangles of edge h
give about 2.36 times the square cells of a 7.x area with spacing h.

| Project, geometry | Area | Cell size | Breaklines / connections | 7.x cells | Derived cells | Ratio | Approximations |
|---|---|---|---|---|---|---|---|
| Muncie `g04` | 2D Interior Area | 50 | 2 / 0 | 5391 | 12717 | 2.359 | 0 |
| Muncie `g02` | 2D Interior Area | 50 | 2 / 0 | 5391 | 12717 | 2.359 | 0 |
| Chippewa_2D `g01` | Perimeter 1 | 600 | 0 / 0 | 354 | 97 | 0.274 | 0 |
| BaldEagleCrkMulti2D `g01` | BaldEagleCr | 100 | 1 / 3 | 87039 | 203969 | 2.343 | 9 |
| BaldEagleCrkMulti2D `g02` | BaldEagleCr | 200 | 7 / 2 | 28449 | 67075 | 2.358 | 2 |
| BaldEagleCrkMulti2D `g03` | BaldEagleCr | 250 | 3 / 11 | 24718 | 44829 | 1.814 | 25 |
| BaldEagleCrkMulti2D `g06` | 193 | 200 | 0 / 0 | 974 | 2496 | 2.563 | 0 |
| BaldEagleCrkMulti2D `g06` | 194 | 200 | 0 / 0 | 1191 | 2926 | 2.457 | 0 |
| BaldEagleCrkMulti2D `g06` | LockHaven | 200 | 0 / 1 | 1955 | 4650 | 2.379 | 2 |
| BaldEagleCrkMulti2D `g08` | BaldEagleCr | 250 | 3 / 0 | 14206 | 33788 | 2.378 | 0 |
| BaldEagleCrkMulti2D `g09` | BaldEagleCr | 250 | 4 / 1 | 18066 | 42797 | 2.369 | 2 |
| BaldEagleCrkMulti2D `g10` | Upstream2D | 200 | 0 / 0 | 5330 | 12583 | 2.361 | 0 |
| BaldEagleCrkMulti2D `g11` | BaldEagleCr | 500 | 3 / 0 | 3359 | 8087 | 2.408 | 0 |
| BaldEagleCrkMulti2D `g11` | Upper 2D Area | 500 | 0 / 0 | 1066 | 2597 | 2.436 | 0 |
| BaldEagleCrkMulti2D `g12` | BaldEagleCr | 500 | 0 / 0 | 3439 | 8103 | 2.356 | 0 |
| BaldEagleCrkMulti2D `g13` | BaldEagleCr | 250 | 4 / 3 | 14364 | 34156 | 2.378 | 6 |

Two ratios differ from the triangle-to-square ratio:
- `g03` is lower because its 11 connection lines refine the 7.x mesh, and the mapping
  approximates their near repeats.
- Chippewa's 7.x mesh has more cells than its 600 ft `Point Generation Data` spacing gives, and
  the mapping reads that spacing.

Three BaldEagle geometries (`g03`, `g09`, `g13`) carry a breakline drawn on an SA/2D connection,
0.06 to 0.23 ft apart. One LockHaven connection runs along the perimeter within 4.08 ft. Before
the merge rule these near-coincident arcs left crossings that Fix Conceptual Mesh could not
resolve, and slivers that RAS2025 rejects ("Discretized region 1 is invalid ... Area=0").

**Production BLE models: making the derivation meshable.** The seven organized BLE
models of the [expanded corpus](corpus-expanded.md) (San Gabriel LBSG_501, 503, 504 and 505;
Brazos TXB2, TXB3 and TXB4; 1,200 to 2,000 breaklines each, cell size 200 ft) all stopped
before meshing in v1. Three causes were found, each on every model:

1. **Breaklines that share an interior vertex.** BLE breakline networks are digitized with
   snapping, so two roads cross exactly at a vertex both carry. No pair of segments crosses
   there, so Fix Conceptual Mesh did not split them and the planarity check failed
   (`ArcIntersection`). A breakline that runs back through its own end node failed the same
   way. Both are now split points, and the fix repeats until nothing changes (see
   [Conceptual model](#conceptual-model)).
2. **Discretized chords that cross although the arcs do not.** Breaklines a few feet apart, or
   two breaklines between the same two nodes, are closer than the 200 ft face length, so their
   chords cross or coincide (`DiscretizationCrossing`).
3. **Chords that jump over another arc.** A chord can pass on the far side of a nearby
   dangling breakline without crossing it. The triangulation's barriers are the chords, so the
   region flood fill leaked between two planar faces (`Internal("triangle ... reached from
   planar faces ...")`).

For 2 and 3, `from701::derive_meshable` (used by `mesh`) runs the mapping, then lists every
chord pair that meets other than at a shared facepoint and every facepoint that lies inside
the lens between another arc's chord and the polyline stretch it replaces
(`face_centric::discretization_crossings`, steps 1 to 4 of `generate` only). When the list is
empty, the derived input is returned unchanged; this is the case for every HEC example and
BaldEagle area above (byte-identical mesh tables and labels before and after). Otherwise:
- **Join near-coincident lines.** The mapping runs again with the Fix Conceptual Mesh tolerance
  raised to the line merge tolerance (1% of the cell size, 2 ft here): vertices within it of
  another arc become shared nodes, and pieces that then duplicate each other are dropped. This
  applies to the whole area, so a line whose two sides are closer than that becomes one arc.
- **Refine face lengths.** While the list is not empty, the face length of every arc piece in
  it is halved (at most 12 rounds).

Every step is recorded in the derived JSON and the manifest under
`derivation.discretization_repair` (crossing pairs before and after the join, the join
tolerance, rounds, and each refined piece with its face length before and after), and the Fix
Conceptual Mesh counts under `derivation.fix`. The label stays `derived-7x-conceptual-input`.
This is still fast-mesh's own mapping, not a RAS2025 rule.

#### Lines merged in part

A line can be beside another one at all of its vertices and segment midpoints while the other one
makes a detour in between. 0.2.0 merged such a line as a whole, and the mesh did not have the part
across the detour. Now the line is cut at the detour:
- The pieces beside the other line are merged into it. `merged_lines` gives the ends of each piece
  (`from`, `to`).
- The piece across the detour is kept, with the line's vertices and face length. Its ends are the
  corners of the other line where the detour begins and ends: the last vertex within 1% of the cell
  size of the line before the detour, and the first one after it. Where there is none, the line's
  own end is used.

A bay of the perimeter is a detour, too. What is outside the area does not count, so a line across a
notch of the perimeter is merged as a whole.

The line stays whole if no piece beside the other line would be longer than 2% of the cell size (26%
for the perimeter), if one of these pieces is too far away for a merge, or if the other line is cut
itself. Lines that were merged into it are cut with it, or stay whole if they are too far from the
other line.

A line that stays whole runs beside the other one before and after the detour, and the faces or cells
between them are as narrow as the distance between the lines. If that is less than 1% of the cell
size, a warning names the lines (`tiny_faces`, below). To avoid it, split the line without the detour
into three, with the new ends on the corners of the other line where the detour begins and ends. The
pieces before and after the detour are then merged into that line.

A line can be merged into the perimeter from 25% of the cell size away, but it is cut at a bay only if
it passes the corners of the bay within 1%. From farther away it stays whole. If the perimeter also
has a notch that this line crosses, faces can cross, and the mesh is refused with `face_crossing`.
0.2.0 made a mesh in such cases, mostly without part of the line. To avoid the error, split the line
into three at the bay, with the new ends on the corners of the bay.

#### Supplied lines and the derived mesh

After these steps the mapping compares each breakline, connection and refinement ring that it used
with the arcs that stand for it: those it became, the line it was merged into, and the perimeter. An
unrelated arc that runs close by does not count. Only the part inside the area is compared. With `s`
the line's face length (or the cell size, if that is smaller) and `t` the tolerance of Fix
Conceptual Mesh (1e-4, or 1% of the cell size after the join):
- **Moved:** the line is more than `max(0.03 s, 1.5 t)` from its arcs. A smaller displacement is not
  reported; merged lines are always listed under `derivation.merged_lines`.
- **Lost:** a part of it is more than `max(0.10 s, 5 t)` from its arcs, on top of the distance of a
  merge.

The tolerance decides only for face lengths under 50 `t`: 100 ft after the join of a 200 ft area.

The faces are compared with the lines, too. Where the bends of an arc would cross another face, the
face is drawn straight. A line that is then farther from its faces than the first limit, or than the
distance that is reported for it as moved, is reported as **straightened**. This includes lines that
are merged into another one or into the perimeter, and lines that run on the perimeter or up to 0.3 of
the limit outside it. The perimeter is reported where a face is away from it by more than 3% of the
length of that face. On a short face, an unmerged line is reported by this limit, too, if the first one
does not already report it.

| Code | Meaning | Severity | Listed in (manifest `areas[]`) |
|---|---|---|---|
| `line_lost` | The line, or part of it, has no arc within the second limit. Also a `Connection Line=` that cannot be read ([Profiles](profiles.md)). | error: without `--force` the output is refused | `derivation.lost_lines` |
| `line_dropped` | A rule leaves the line, or part of it, out: it fits within the fix tolerance, it is a short stretch drawn out and back, or it ends inside a tagged corridor ([Mesh tags](mesh-tags.md)). Also a refinement region in which no cell lies. | warning | `derivation.lost_lines` |
| `line_dropped` | Fix Conceptual Mesh left out an arc of a supplied conceptual mesh, or part of it. | warning | `removed_arcs` |
| `line_moved` | The mesh follows the line, but from beyond the first limit: it was merged into another line, through any number of merges, or into the perimeter, or the fix moved it, or to the corner of another line. A line that is merged in part has one record, for its farthest piece. Parts of an HDF line that are not cut have their own. | warning | `derivation.moved_lines` |
| `line_straightened` | A face is straight where the line bends, or where the line or perimeter that it is merged into bends. One record for each line: its farthest place, and the number of places (`places`). | warning | `straightened_lines` |
| `tiny_faces` | A face is shorter than 1% of the cell size, or a cell narrower: one of its facepoints is that close to another of its faces. One record for each group of lines that meet there, with the number of cells, the narrowest one and the shortest face. | warning | `tiny_faces` |

There is one warning for each cause, with the number of lines: lost lines first, then those left out,
those that force tiny faces, those that moved and those that were straightened. A moved or
straightened line is given with its distance, a place, and the distance as a part of the face length,
the largest part first. If a line is straightened at several places, their number follows. Of the
groups with tiny faces, the one with the narrowest cell comes first. A warning names ten lines or
groups, and the validation keeps five examples for each code. The lists in the table have a record of
every line or group.

`lost_length` is the length of the supplied line that is missing; a stretch drawn out and back
counts twice, as it does in `length`. If a mesh was made without a stretch drawn twice because it
failed with it, `derivation.folds_left_out` gives the error.

Not reported:
- a displacement within the first limit;
- short faces and narrow cells from 1% of the cell size on, for example between two lines 2% of a cell
  apart, or across a narrow detour. For a supplied conceptual mesh, none are reported: it has no cell
  size to compare them with. The manifest gives the shortest face, the smallest cell and the smallest
  angle of a triangle (`quality`), but not where they are;
- a part of a line outside the 2D area;
- an SA/2D connection that touches no 2D area. The dam of BaldEagleDamBrk is one: it is drawn
  between the reservoir and the 2D area;
- breaklines of a 2D area that the run does not mesh. A breakline that touches no 2D area of the
  text is named once per run, unless a 2D area has no perimeter to compare it with;
- for a supplied conceptual mesh (`--conceptual`), lines of the geometry text that it does not have,
  which are not compared with it, and an arc that the fix moves by less than its tolerance;
- a perimeter or seed record of the text that a second one in the same `Storage Area=` block
  replaces. The last one counts.

A breakline with no vertices (TXB4 has three, `BreakLine Polyline= 0`) is skipped by the source
HDF reader as having "fewer than 2 distinct feature vertices". `ras2025-exact` accepts that skip
for breakline rows only, since the mapping has nothing to derive from such a line (the label still
carries `source-hdf-features-skipped`); `hec701-exact` still refuses it. A reader that keeps such a
row with no points gives the same mesh: the mapping drops parts with fewer than two vertices and
counts them as `degenerate_parts`. A run gives one warning about the breaklines of the text that have
fewer than two distinct points or touch no 2D area, and about the SA/2D connections with fewer than
two distinct points. The manifest lists all of them (`areas[0].lines_in_no_mesh`). A blank line ends a
record block of the text, so a `BreakLine Polyline=` after a blank line does not belong to the
breakline before it, which then has no points.

Measured results (`mesh --profile ras2025-exact --source-hdf ... --hdf replace`, release build
with `--features hdf5`, 2026-11-25; inputs copied from the organized BLE folders). Crossing pairs
are the chord-pair and lens findings before the join, after it, then the number of refinement
rounds and refined arc pieces. Breakline coverage is the fraction of breakline length inside the
area traced by mesh faces (both facepoints within max(0.01 ft, 0.1% of the cell size) of the
line); the last column applies the same measure to the HEC-RAS 7.0.1 mesh stored in the source
HDF.

| Area | Cells | Faces | Validation (errors / warnings) | Crossing pairs (before, after join; rounds; pieces) | Fix Conceptual Mesh (crossings, T-junctions, shared vertices, passes) | Breakline coverage | 7.0.1 mesh coverage |
|---|---:|---:|---|---|---|---:|---:|
| LBSG_501 `1207020501` | 458,802 | 689,628 | 0 / 100 | 41, 13; 3; 26 | 470, 344, 96, 3 | 98.6% | 89.5% |
| LBSG_503 `1207020503` | 211,680 | 318,531 | 0 / 64 | 42, 21; 3; 42 | 510, 513, 3, 3 | 93.6% | 81.6% |
| LBSG_504 `1207020504` | 862,404 | 1,296,027 | 0 / 252 | 62, 41; 5; 76 | 3,187, 1,769, 6, 4 | 94.5% | 75.5% |
| LBSG_505 `1207020505` | 575,115 | 864,617 | 0 / 138 | 52, 31; 4; 62 | 1,312, 896, 10, 3 | 95.6% | 84.1% |
| TXB2 `TXB2_Mesh` | 1,120,502 | 1,682,850 | 0 / 68 | 7, 1; 1; 2 | 107, 270, 15, 8 | 99.4% | 95.2% |
| TXB3 `TXB_3` | 1,046,199 | 1,570,832 | 0 / 62 | 10, 1; 1; 2 | 54, 294, 36, 8 | 99.5% | 96.1% |
| TXB4 `TXB4_Mesh` | 1,217,396 | 1,828,087 | 0 / 137 | 27, 15; 5; 30 | 251, 723, 121, 8 | 98.9% | 92.5% |

Since then, a stretch that a line draws twice is kept as one path (see
[Conceptual model](#conceptual-model)). This changes two of these areas, which were not meshed
again: one breakline of LBSG_505 gets back 240 ft that the join lost, and one of TXB4 no longer
runs 13 ft back beside itself. The other five derive the same conceptual mesh as in the table;
LBSG_503, meshed again on 2026-12-25, has the same cells and faces. One breakline of LBSG_504
overshoots a bend by 11 ft and turns back. That is less than 10% of its 200 ft face length, so the
overshoot is still left out, now with a warning. The table does not count the `line_dropped`,
`line_moved`, `line_straightened` and `tiny_faces` warnings, which are new: LBSG_503 has 9 lines that
moved, 191 that were straightened, and 54 narrow cells at 42 groups of lines.

The RAS2025 GUI caps a mesh at 600,000 real cells, so four of these meshes could not be checked
against a RAS2025 export of the same derived JSON. The three Brazos meshes are the slowest cases
measured so far (`mesh_geometry` 24 to 44 minutes on a busy shared workstation, of which the
derivation and crossing probes take 15 to 25 minutes). Of this, the join of TXB4 took 16 minutes and
more than 10 GB of memory. It now takes about 1 minute and 0.3 GB, because the fix compares the arcs
in a sweep instead of a grid whose cells were as long as the longest segment. The complete meshes
were not timed again.

**RAS2025 meshes the derived conceptual mesh as we do.** Each derived JSON was written into a
RAS2025 project, meshed by RAS2025 (`examples/face_centric/ras2025/build_reference.py`) and
exported. Our mesh of the same JSON was compared with that export:

| Derived area | Facepoints exact | Within 1% | Faces within 10% | Cells (ours / RAS2025) |
|---|---|---|---|---|
| BaldEagle `g06` 193, 194, LockHaven; `g10`; `g11` Upper 2D Area; `g12`; Chippewa `g01` | 100.0 | 100.0 | 100.0 | equal |
| BaldEagle `g11` BaldEagleCr | 99.95 | 99.95 | 99.96 | 1.0009 |
| Muncie `g04` | 99.70 | 100.0 | 100.0 | equal |
| BaldEagle `g03` | 98.29 | 100.0 | 100.0 | 1.00004 |
| BaldEagle `g08` | 95.25 | 99.76 | 99.92 | 1.0003 |
| BaldEagle `g01`, `g02`, `g09`, `g13` | 93.2 to 93.8 | 99.3 to 99.5 | 99.71 to 99.87 | within 0.01% |

Every arc facepoint is bit-exact in all cases. The unmatched points are interior paver insertions
on large graded domains, the paver's tie sensitivity documented for `raw_arc_bias_curve`. With
straight-line distance and magnetism off in both (one test on `g09`), the exact fraction rises
from 93.2% to 97.1%, and 100% of facepoints are within 1%.

### From a native RAS2025 project

`--conceptual <area>=<project.ras>` (a project with one geometry under `Geometries/`) or
`<area>=<geometry.h5>` reads RAS2025's conceptual mesh straight from the file. This is the
layout under [RAS2025 conceptual-mesh file format](#ras2025-conceptual-mesh-file-format-observed-build-0105048):
nodes, arcs with internal points (RAS2025 omits `Arc Internal Points` when no arc has any), arc
and control-point attributes, `Project Units` and `Project Projection`. The mesh is written to
the 7.0.1 geometry in place of HEC's RAS2025-to-7.x conversion (`migrate exportmesh`). Each
field maps to the input schema:
- arc `SizeFunction` 0, 1 and 3 become spacing, count and unset;
- `ConstrainStretching`, `DistanceStraightLine`, `DiscretizeMagnetism`, `AreaWeight` and
  `FollowExactly` map directly;
- `PatchType` 0 to 4 become quad, triangles, Cartesian and hole;
- `StretchRate` becomes growth, and NaN becomes RAS2025's default (0.3 for triangles, 0
  otherwise);
- the region `Recipe` becomes `options.recipe`.

Any setting that is not implemented is a typed `unsupported` error, never a silent drop:
- `LaplaceBC` or non-zero arc angles;
- arc `SizeFunction` other than 0, 1 or 3;
- region `SizeFunction` other than 0;
- `TINResolution` other than 1 on a quad;
- `PatchType` 5 (OneD);
- regions with different recipes, or quads with different stretch rates;
- non-zero `TopoGlobal_*` defaults;
- `Project Units` other than `USC` or `SI`.

A project in different units from the 7.x geometry is an `input` error.
`ras2025-conceptual <project.ras|geometry.h5> [--out <input.json>]` prints the same input for
audit.

**It meshes as RAS2025 does.** Every parity reference was built from a RAS2025 project.
`ras2025_projects_reproduce_their_references` (in `tests/face_centric_parity.rs`, `hdf5`
feature) reads all 134 of them and meshes each one. Each reference is checked against the best
pinned case that uses it, and no metric falls below that case. Facepoints are bit-exact on 129.
The other 5 are the references already documented as not bit-exact: `raw_arc_bias_curve` and its
`Default()` variant `arc_bias_curve`, plus three Cartesian references (`raw_c_40x25_rot0`,
`raw_cb_40_rot15_unset`, `raw_cb_40_rot20_curve`). Because a project carries the recipe RAS2025
used, a project read matches the `raw_` or `default_recipe_` case, never the plain cross-recipe
case.

**`--create-area`.** A named `--conceptual` area that is not in the geometry text is created
instead of failing. An example is RAS Commander's blank 7.0 template geometry
(`create_project_from_template`). The new block gets the keys HEC-RAS 7.0.1 writes for a 2D area:
- `Storage Area Is2D=-1`;
- the mean face length as `Point Generation Data` spacing;
- `Storage Area Mannings=0.06`;
- the default 2D tolerances, as in Muncie `g04`.

It is inserted before the first global section, then filled like any edited area (perimeter,
cell centers, `2D Locked=-1`). Without `--create-area`, a missing area is a `usage` error.

### HEC-RAS 7.0.1 acceptance

Project copies were written by `mesh --mode face_centric --out-dir`. HEC-RAS 7.0.1 ran only
through RAS Commander (`init_ras_project`, `GeomPreprocessor.run_geometry_preprocessor`,
`HdfResultsPlan.get_compute_messages`; the `gpt-cmdr/ras-commander` checkout at `d80e45ace`). One
`Ras.exe` ran at a time, on local I: paths. TCU status was accepted before and after each run;
`RasTcu.accept()` was not called.

| Run | Source | Plan | Areas (cells) | Result |
|---|---|---|---|---|
| Muncie `g04` | derived from 7.x | 04 | 2D Interior Area (12717) | success, return code 0 |
| BaldEagle `g09` | derived (dam connection as an arc) | 03 | BaldEagleCr (42797) | success, return code 0 |
| BaldEagle `g06` | derived, three areas | 13 | 193 (2496), 194 (2926), LockHaven (4650) | success, return code 0 |
| Chippewa_2D `g01` | derived | 02 | Perimeter 1 (97) | success, return code 0 |
| Muncie `g04` | native RAS2025 project | 04 | 2D Interior Area (12717) | success, return code 0 |
| BaldEagle `g09` | native RAS2025 project | 03 | BaldEagleCr (42797) | success, return code 0 |

On every area, all 16 mesh tables were byte-identical to the written ones after preprocessing.
Cell, face and facepoint counts were unchanged, `Locked` stayed 1, property tables were computed
and every cell minimum elevation was finite. Both RAS2025 projects are native projects that
RAS2025 wrote and meshed (the derived conceptual meshes of the cross-check above). The 7.0.1
mesh read from them equals our mesh of the same input, and RAS2025's own mesh matches it at
99.70% (Muncie) and 93.21% (BaldEagle) exact facepoints. A `--create-area` write into RAS
Commander's template read back correctly, but it was not preprocessed: the template has no plan
or terrain.

## Implementation

Source: `src/face_centric/`. The pipeline is deterministic (same input,
byte-identical `--dump`) and every failure on bad input is a typed `FcError`.

| Stage | Module | What it does |
|---|---|---|
| Input | `input.rs` | Schema `face-centric-input/v0`; unknown fields rejected; ranges, references, type-specific parameters and the recipe checked; hard size limits. |
| Fix (opt-in, v5) | `fix.rs` | `fix_conceptual`: split crossings, T-junctions and overlaps, snap within the tolerance, drop hanging arcs and isolated nodes. |
| Arrangement | `arrangement.rs` | Exact (Shewchuk) segment classification; faces by half-edge traversal; nested components become holes; internal arcs. |
| Region assignment | `mod.rs` | Seed points; default type for unseeded faces. |
| Sizes | `mod.rs`, `ras/infer.rs` | Arc controls; RAS2025 size inference (v5) for blank arcs and regions; global size function and march for unset and floating arcs; quad along-channel count matching. |
| Discretization | `discretize.rs` | RAS2025's line discretization (v5: `ras_line` with straight-line steps and magnetism, `optimize_boundary` for AreaWeight, linear growth with bias); v4 corner retention; face intermediate points; `discretize_at` for planned positions. |
| Quad banks | `structured.rs`, `mod.rs` | Harmonic along count from a provisional sliding grid, sliding-bank elliptic solve, bank re-discretization. |
| Structured interiors | `structured.rs` | Cartesian blocks (RAS2025 origin rule); elliptic quad patches with transitions and curvilinear faces; TFI fallback. |
| Seeding | `structured.rs`, `mod.rs` | Anchor-arc lattice hierarchy and front apexes for triangular regions. |
| RAS2025 path (v4) | `ras/` | `heap` (.NET priority-queue order), `tin` (RAS2025's TIN), `sizefn` (global size function), `paver` (frontal insertion), `recipe` (`Default()` on a sliding-mesh model). |
| Quad harmonic coordinate | `laplace.rs` | P1 Laplace solve (v4 bank march, used when a quad side has no size). |
| RAS2025 quad path (v5) | `ras/quadmap.rs`, `ras/quadbank.rs`, `ras/quadpatch.rs` | Harmonic map (constant-size TIN, preconditioned CG, Clough-Tocher cubic, forward and reverse maps); bank march; quad patch (size-tolerance row counts, Coons map in harmonic space, blocks, stitching, triangle merging, 10-point interior faces, quad `Default()`). |
| Triangulation | `mesh.rs` | spade CDT with every arc chord and structured edge constrained; flood-fill labelling; refinement and smoothing (not in paved regions). |
| Cells | `cells.rs` | Triangles, recombined structured quads, fixed transition triangles, optional merged pairs. |
| Recipes | `cleanup.rs` | `options.recipe` operations on the final cells. |
| Topology | `mod.rs`, `curved.rs` | `MeshTopology::from_cells`, face intermediate points with a planarity check, centers on true polygons. |
| Perimeter | `boundary.rs` | Counter-clockwise outer perimeter for 2D-area export; `split_parts` (v5) for holes and disjoint parts. |
| 7.x derivation | `from701.rs` | fast-mesh's 7.x-to-RAS2025 mapping: perimeter, cell size, breaklines, SA/2D connections and refinement regions to arcs and triangle-paver regions; merge of near-coincident lines; Fix Conceptual Mesh; regions by winding number. |
| RAS2025 project reader | `ras2025_project.rs` (`hdf5`) | `Geometry/Mesh Topology` of a RAS2025 geometry to a `face-centric-input/v0`; typed errors for unimplemented settings. |
| Quality, comparison | `quality.rs`, `compare.rs` | Metrics and RAS2025 parity (per-element matching, saved-mesh comparison). |

### Performance (v5)

Five exact accelerations remove the super-linear terms of the lattice and
refine path. That path meshes triangular regions that RAS2025's paver does
not take. Each acceleration returns the same values as the code it replaces,
so every mesh is byte-identical:

- `SizeField::eval` (`mesh.rs`) took the minimum over every boundary sample
  for each lattice node, refinement triangle and smoothing move. That is
  O(cells x boundary samples), about n^1.5 per refine pass. A k-d tree with
  per-node bounding boxes and minimum sizes now prunes subtrees. Its bound
  `min_hv + g * dist(x, box)` uses only operations that round
  monotonically, with a 1e-12 relative margin, so the bound never exceeds a
  sample's computed value. The search therefore returns the sequential
  scan's value bit for bit.
- The inherited sizes of unset arcs (`SizeSources`, `mod.rs`) searched grid
  rings outward from the query. One long source face (a 4-face end arc)
  kept the ring bound low, so a query walked hundreds of rings: about 8 ms
  per query at x20. A segment k-d tree now returns the same minimum.
- Lattice and front-apex containment (`structured.rs`) ran `winding_inside`
  against the whole ring for every candidate. `RingIndex`
  (`predicates.rs`) buckets the ring's edges by horizontal band. Only edges
  whose closed y-range holds the point can change the winding number or
  contain the point, so the same exact tests run on one band.
- Refinement point location, insertion and smoothing walked spade's
  triangulation from the last used vertex. Candidates arrive in priority
  order, which is spatially scattered, so each walk crossed O(sqrt n)
  triangles. The walks now start at a vertex of the candidate's triangle,
  or at the smoothed vertex itself. A point strictly inside a triangle has
  one containing face, and only that result is used, so the triangulation
  and its numbering are unchanged.
- Each refine pass flood-filled the labels and scanned every triangle.
  Classification now builds the barrier set once and hashes only
  constraint edges. Triangles found acceptable in an earlier pass are
  skipped while their spade face index still holds the same three
  vertices; the verdict depends only on those vertices, the triangle's
  fixed planar face, the face modes and the size fields.

The refine pass count is part of the output, so it stays as it is: 9, 34
and then the 60-pass cap on the inputs below.

Timings use the release build, single-threaded, `face-centric <input>`
(generate and validate). Each figure is the median of 3 interleaved runs.
The workstation was under other load: CPU load was 100% before each of the
42 runs, so expect about ±15% between repeats. "Before" is `9ffc5fd`. The
`floodplain_channel` and `tri_square` inputs are the corpus benchmark's
spacing-divided inputs. `nods` is `floodplain_channel` without
`default_spacing`, which sends its two floodplains through the lattice path
(`ras_paved_regions` 0).

| Input | Cells | Before (s) | v5 (s) |
|---|---|---|---|
| `nods` x5 | 21,903 | 4.13 | 1.99 |
| `nods` x10 | 70,032 | 42.09 | 8.02 |
| `nods` x20 | 241,367 | 356.15 | 20.71 |
| `floodplain_channel` x5 | 30,765 | 2.65 | 2.73 |
| `floodplain_channel` x10 | 111,141 | 8.11 | 7.17 |
| `floodplain_channel` x20 | 421,580 | 22.26 | 15.63 |
| `tri_square` x20 | 369,682 | 4.89 | 4.56 |

From x5 to x20 the `nods` time grows as cells^0.98 (it was cells^1.86).
The corpus benchmark measured `floodplain_channel` with v4 (`db147f6`)
at 8.9, 70 and 393 s. v4 sent its floodplains through the lattice path,
because quad-placed banks were not yet exact; v5 paves them with RAS2025's
paver (`ras_paved_regions` 2), with 30,765, 111,141 and 421,580 cells
instead of v4's 25,113, 78,159 and 268,488. Of the remaining time, 4 to 7
s at x10 and x20 is the quad region's bit-exact harmonic solve.

A sampling profile of every layout from 1k to 2M cells, the remaining hot
spots and an optimization plan are in
[performance-face-centric](performance-face-centric.md).

Output identity was checked by byte comparison of `--dump` and stdout
from both builds: 111 inputs (the 102 parity cases with their recipes, the
3 repository examples, and the x5 and x10 inputs above) plus the three x20
inputs. Unit tests compare each new search with the code it replaces.

## Quality metrics

`quality.rs` measures any `MeshTopology`: orthogonality (face unit normal versus
the center-to-center line, interior faces), growth ratio (larger over smaller
adjacent area), face length and face length over sqrt(mean adjacent area),
triangle minimum angle, cells by side count, centers not strictly inside their
facepoint ring, and multipoint face count. The CLI also runs the independent
validator. Tests require zero validator errors and zero `center_outside_cell`
and `non_convex_cell` warnings for every generated mesh, and a successful
`table_layout::derive`.

Example inputs (`cargo run --release -- face-centric <file>`; all validate
without errors):

| Mesh | Cells (tri / quad) | Multipoint faces | Orthogonality > 10 / > 30 deg | Time |
|---|---|---|---|---|
| `square_hole` | 284 (284 / 0) | 0 | 12 / 0 | 0.1 s |
| `graded_breakline` (Merge 0.6) | 649 (247 / 402) | 0 | 717 / 8 | 0.1 s |
| `floodplain_channel` | 2138 (1746 / 392) | 360 | 401 / 15 | 0.4 s |
| `ras2025/channel_quad` | 3432 (2752 / 680) | 1302 | 196 / 9 | 1.3 s |

The time includes CLI start-up and the validator. The elliptic solve dominates
quad-region inputs.

## CLI and input schema

```text
ras-commander-fast-mesh face-centric <input.json> [--dump <out.json>]
ras-commander-fast-mesh face-centric-compare <input.json> <fixture.json> [--dump <ours.json>] [--json <comparison.json>] [--mesh <saved-dump.json>]
ras-commander-fast-mesh face-centric-measure <reference-fixture.json>
ras-commander-fast-mesh face-centric-export <input.json> --area <name> --out <file.hdf> [--into <source.g##.hdf>] [--locked] [--data-date <d>] [--si] [--overwrite]
ras-commander-fast-mesh mesh <project.g##> --out-dir <new copy> --mode face_centric --conceptual [<area>=]<input.json>
ras-commander-fast-mesh mesh <project.g##> --out-dir <new copy> --mode face_centric            # derived from the 7.x geometry
ras-commander-fast-mesh mesh <project.g##> --out-dir <new copy> --mode face_centric --conceptual <area>=<project.ras|geometry.h5> [--create-area]
ras-commander-fast-mesh ras2025-conceptual <project.ras|geometry.h5> [--out <input.json>]
```

`--dump` writes the topology (faces include `interior` points) plus
`cell_region`, `cell_kind`, `regions`, `stats` and `quality` (schema
`face-centric-mesh/v0`). `face-centric-export` (feature `hdf5`) writes the mesh
as 7.x 2D flow areas through the library writer, standalone or replacing
that area's mesh in a copy of a geometry HDF (the area's settings are kept;
the per-area `Perimeter` is the mesh's outer boundary); a mesh with holes or
disjoint parts becomes several areas (see
[Holes and disjoint parts](#holes-and-disjoint-parts-as-separate-2d-areas-v5)). For project work use
the end-to-end `mesh` command, which also writes the geometry text (lock key
and seeds) in a new project copy (see `docs/e2e-acceptance.md`).

Input (`schema: "face-centric-input/v0"`, one projected CRS; `units` is
informational; an optional top-level `derivation` object records where a derived or
RAS2025-read input came from and is ignored by the mesher):

```jsonc
{
  "schema": "face-centric-input/v0",
  "options": {
    "default_spacing": 50.0,           // arcs without spacing/count; omit to inherit sizes
    "default_region_type": "triangular", // or "hole"
    "growth": 0.2,                     // size-function gradation (stretch rate)
    "smoothing_iterations": 4,
    "max_refine_passes": 60,
    "max_points": 2000000,
    "center_margin": 0.1,              // in [0, 1)
    "merge_triangles": false,
    "merge_threshold": 0.0,
    "merge_max_angle_deg": 160.0,
    "center_rule": "ras2025",          // or "orthogonal", "centroid"
    "recipe": "",                      // "" = RAS2025 raw paving; "Default()" = SwapEdges(), CentroidSmooth(3)
    "arc_rules": "v4",                 // or "ras2025": no corner retention, straight-line distance and magnetism 0.1 by default
    "fix_conceptual": false,           // opt-in RAS2025-style fix of crossings, overlaps, T-junctions, hanging arcs
    "fix_tolerance": 0.0001            // snapping tolerance of the fix (RAS2025's default)
  },
  "nodes": [{"id": 1, "x": 0.0, "y": 0.0}],
  "arcs": [{
    "id": 1, "from": 1, "to": 1,        // from == to: closed arc
    "vertices": [[100, 0], [100, 100], [0, 100]],
    "spacing": 10.0, "count": 12, "bias": 2.0,
    "corner_angle_deg": 15.0,          // arc_rules "v4" only
    "follow_exactly": true,            // arc vertices become face intermediate points
    "constrain_stretching": "default", // or "constrained", "floating"
    "distance_straight_line": false,   // straight-line (chord) steps
    "magnetism": 0.0,                  // RAS2025 "Discretize Magnetism"
    "area_weight": 0.0                 // RAS2025 "Area Weight"
  }],
  "regions": [
    {"name": "fp", "seed": [50, 50], "type": "triangular", "max_size": 80, "growth": 0.15}, // no max_size: inferred
    {"seed": [..], "type": "cartesian", "dx": 30, "dy": 20, "rotation_deg": 25, "origin": [x, y], "buffer": 0.5},
    {"seed": [..], "type": "quad", "corners": [n1, n2, n3, n4], "multipoint": 1.0, "size_tolerance": 0.3, "max_size": 25},
    {"seed": [..], "type": "hole"}
  ]
}
```

Examples: `examples/face_centric/*.json` (synthetic),
`examples/face_centric/ras2025/*.json` (the v1 reference set, with
`build_reference.py`) and `examples/face_centric/ras2025/isolation/generate.py`
(the isolation set).

## Not implemented (v5)

- The RAS2025 paver in graded triangular regions next to Cartesian regions
  (the lattice seeding is used there).
- Deriving the conceptual mesh from 7.x geometry: only triangle-paver regions
  (`--region-type cartesian` and `quad` are typed `unsupported` errors). 7.x settings
  without a RAS2025 equivalent (far spacing, near repeats, protection radius, dx ≠ dy)
  are approximated and recorded, not represented. Multi-part 7.x areas do not occur in
  the text (one `Storage Area Surface Line`). Keyhole perimeters are handled. A breakline
  that overlaps another feature only in part, beyond the merge tolerances, is still a
  typed `mesh` error when Fix Conceptual Mesh cannot resolve it.
- Reading RAS2025 projects: `LaplaceBC`, arc angles, `TINResolution` other than 1,
  OneD regions, region size functions other than constant, different recipes per
  region, different quad stretch rates and non-zero `TopoGlobal_*` defaults are typed
  `unsupported` errors. A project with more than one geometry needs the geometry `*.h5`.
- `--create-area` writes were read back but not preprocessed by HEC-RAS 7.0.1 (RAS
  Commander's template has no plan or terrain).
- Quad regions whose blank side arcs no size reaches use the v4 path (P1
  bank march, Winslow grid); blank side arcs that size inference reaches take
  the RAS2025 path. So do quad regions where the RAS2025 patch fails; v5's
  stress run found short, strongly curved channels where the v4 grid fails
  too. Quad regions with more than one arc per side, and `size_tolerance` of 1 or
  more, have no RAS2025 reference here.
- Two Cartesian references are not bit-exact (v5): the arcs on grid lines
  of `raw_c_40x25_rot0` and the side arcs of `raw_cb_40_rot15_unset` slide
  the opposite way from RAS2025 (see the parity notes). Five facepoints of
  `raw_cb_40_rot20_curve` differ by up to 0.003 ft. Floating arcs in
  Cartesian regions and breaklines inside them are implemented from the
  specification but have no references.
- Floating arcs and RAS2025's arc options on meshes the RAS2025 paver does
  not take (the lattice path keeps their own discretization).
- 8 facepoints of `raw_arc_bias_curve`: one exact tie in the paver's queue.
  RAS2025 variants isolate it to the biased count arc together with the
  curved breakline (without either the mesh is bit-exact). With the
  `FAST_MESH_PAVER_TRACE` trace, the first 27 insertions match RAS2025 bit
  for bit; insertion 27 is the first that does not. The two boundary
  triangles on either side of y = 800 on the right arc, both with the
  breakline's end node (800, 800) as apex, have the same constrained
  circumradius to the last bit (103.07764064044152). We pop the one on face
  y 750-800 and stand an apex at (956.70, 775); RAS2025 pops the one on face
  y 800-850 (its (956.70, 825) is the point we lack), and the fronts differ
  from there. Processing those two triangles in the other order in the
  initial labelling gives 100% of facepoints and faces and RAS2025's 1072
  cells, so nothing else differs. Ruled out, compared step by step
  against RAS2025's outputs: the placement (`r + sqrt(r^2 - h^2)`,
  midpoint, normal normalized twice, circumcenter operand order, `1.33`
  rule), the target radius and its clamps, the size query and barycentric
  weights, telescoping and fill, the heap (.NET 4-ary rules: strict `<`
  sift-up, first-minimum child, `<=` stop), candidate selection (peek and
  drop stale entries), the recursive acceptance cascade, the post-insertion
  updates and eager acceptance, the created-triangle order (reused slots
  first), a normalizing TIN offset (RAS2025's dynamic TIN forces a zero
  offset) and the breakline-before-perimeter edge recovery. Fused
  multiply-add and float/double conversions do not enter here: .NET's JIT
  does not contract, and every quantity on this path is double. No
  acceptance test before the divergence is within 19% of the 1.3 threshold,
  so no size difference flips a decision. What remains is where the two
  triangles' indexes (or their position in the initial heap) come from in
  RAS2025's TIN construction, which this pass did not resolve. Variants,
  references and traces: a local evidence folder.
- The options of RAS2025's GUI "Fix Conceptual Mesh" (`fix_conceptual`
  reproduces its import behavior and tolerance; it cannot be compared with
  RAS2025 output headlessly).
- Connections between the areas of a split mesh (cut faces pass no flow) and
  re-pointing structures that lie on an added part (they are flagged).
