# 2D flow area HDF schema inventory, 2026-11-20

Observed in HEC-RAS-written geometry HDF files. The sections up to "Open questions"
come from files written by HEC-RAS 6.2.0 and 6.3 Beta 2. The section
[HEC-RAS 7.0.1](#hec-ras-701-written-files-2026-11-20) adds 14 areas that HEC-RAS 7.0.1
wrote. Every convention below also holds for those areas. Provenance is in
[ras701-corpus.md](ras701-corpus.md).

## Reference corpus

Public HEC example projects, read in place without modification and copied
locally as fixtures by `tools/export_reference_fixture.py`. Fixtures are held
outside the repository (current location:
`%LOCALAPPDATA%\CLB\fast-mesh-fixtures`) with each fixture's source SHA-256 recorded.

| Source | File Version | Area | Real cells | Ghost cells | Faces | Facepoints |
|---|---|---|---|---|---|---|
| Muncie.g04.hdf | HEC-RAS 6.3 Beta 2 Development | 2D Interior Area | 5391 | 374 | 11164 | 5774 |
| Muncie.g02.hdf | HEC-RAS 6.3 Beta 2 Development | 2D Interior Area | 5391 | 374 | 11164 | 5774 |
| BaldEagleDamBrk.g06.hdf | HEC-RAS 6.2.0 March 2022 | 193 | 974 | 242 | 2130 | 1157 |
| BaldEagleDamBrk.g06.hdf | HEC-RAS 6.2.0 March 2022 | 194 | 1191 | 219 | 2545 | 1355 |
| BaldEagleDamBrk.g06.hdf | HEC-RAS 6.2.0 March 2022 | LockHaven | 1955 | 204 | 4046 | 2092 |
| BaldEagleDamBrk.g10.hdf | HEC-RAS 6.2.0 March 2022 | Upstream2D | 5330 | 349 | 10937 | 5608 |

Muncie g02 and g04 contain identical meshes, so the corpus has five distinct meshes.
All meshes are dominated by quadrilaterals (3–7 sided cells observed; only two
triangles). The corpus lacks triangles from breakline refinement at scale, refinement regions with
transitions, holes and SI units.

## Group layout

`Geometry/2D Flow Areas/` holds shared tables (`Attributes` compound with
`Name`, `Cell Count`, `Spacing dx/dy`, `Shift dx/dy`, tolerances and Manning's n;
`Cell Info`/`Cell Points` for seed points; `Polygon Info/Parts/Points` for
perimeters). Each area has a subgroup `<Name>` with attributes `Cell Average/Minimum/Maximum Size`,
`Cell Maximum Index`, `Data Date`, `Extents`, `Version = "1.0"` and the datasets below.
Every dataset is gzip compressed and carries `Can Plot`, `Column` and `Row` attributes.

| Dataset | Type | Shape | Meaning |
|---|---|---|---|
| FacePoints Coordinate | f64 | (P, 2) | Facepoint XY |
| FacePoints Is Perimeter | i32 | (P,) | -1 on perimeter, 0 otherwise |
| FacePoints Cell Info / Cell Index Values | i32 | (P, 2) / (·,) | Fan cells (start, count) |
| FacePoints Face and Orientation Info / Values | i32 | (P, 2) / (·, 2) | Fan faces; +1 when face points toward the facepoint (it is B) |
| Faces FacePoint Indexes | i32 | (F, 2) | A, B |
| Faces Cell Indexes | i32 | (F, 2) | Cell 0 (left of A→B), Cell 1 (right) |
| Faces NormalUnitVector and Length | f32 | (F, 3) | Unit normal right of A→B; chord length |
| Faces Perimeter Info / Values | i32 / f64 | (F, 2) / (·, 2) | Intermediate face points, A→B order |
| Cells Center Coordinate | f64 | (C, 2) | Real then ghost centers |
| Cells FacePoint Indexes | i32 | (C, W) | CCW rings padded with -1; W = max real ring length in the area (5–7 observed, not a fixed 8) |
| Cells Face and Orientation Info / Values | i32 | (C, 2) / (·, 2) | Faces in ring-edge order; +1 when the cell is Cell 0 |
| Perimeter | f64 | (·, 2) | Area perimeter polygon |

Here P is facepoints, F faces and C real plus ghost cells.

## Conventions (verified on all five distinct meshes)

- Real cells are the first `Attributes.Cell Count` rows; there is one ghost cell
  per perimeter face, numbered after the real cells **in face order**.
- Ghost rows in `Cells FacePoint Indexes` are `[A, B, -1, …]` of their face; their
  face list is one entry with orientation -1.
- Perimeter faces always have the real cell as Cell 0, so the perimeter runs CCW
  with the mesh on its left.
- Real rings are counter-clockwise; edge t is `ring[t] → ring[t+1]`, and
  `Cells Face and Orientation Values` lists faces in that order.
- The face normal is the right-hand normal of the A→B chord and points from Cell 0
  toward Cell 1. Face length is the **chord** length even when the face has
  intermediate points.
- Ghost cell centers are the **arc-length midpoint of the face polyline**
  (chord midpoint for straight faces); worst deviation 7e-10 ft.
- Facepoint fans are CCW. For perimeter facepoints the fan starts at the
  perimeter face whose right side (looking from the facepoint) is a ghost;
  `Cell Index Values` lists each face's right-hand cell, plus one final ghost
  cell (faces + 1 entries). Interior fans start at the face that enters the
  facepoint in the ring of the cell that created it (see
  [Numbering](#numbering-resolved-2026-11-21)).
- Real cell centers differ from vertex means (up to 204 ft), consistent with
  computational centers rather than centroids; they are kept as input data.

## Conformance

`ras-commander-fast-mesh conform <fixture>` adopts HEC's face numbering and
derives every connectivity table above from facepoints, real rings, centers and
face intermediate points. Results on the full corpus:

- Exact: cell facepoint rings (including ghost rows and padding width), cell face
  orientation info/values, face facepoint and cell indexes, perimeter info/values,
  facepoint perimeter flags, real centers.
- Within float32 rounding: normals and lengths (worst 6e-8).
- Exact up to cyclic rotation: interior facepoint fans. Perimeter fans exact.
- Ghost centers: arc-length midpoint rule, all within 7e-10 ft.

Rebuilding faces from rings alone reproduces the identical face set and
incidence, but with different face numbering. About 8–15% of interior faces are
reversed relative to HEC (A/B and Cell 0/1 swapped together). This is equivalent
connectivity, but not byte identity.

`validate` reports zero errors and warnings on every reference mesh. Cell area sum
over enclosed perimeter area is 0.99978 for Upstream2D. The difference comes from
chord-based cell rings against the curved perimeter.

## Open questions

1. ~~**7.0.1 identity.**~~ Resolved for connectivity, see the 7.0.1 section: the same
   schema and conventions apply, and the mesh is rebuilt from seed points on every
   preprocessing run.
2. ~~HEC face numbering, interior face direction and the starting face of interior fans.~~
   Resolved; see [Numbering](#numbering-resolved-2026-11-21).
3. Hydraulic property tables (`Cells Volume Elevation`, `Faces Area Elevation`,
   Manning's n) are terrain-dependent and not yet inventoried.
4. Breakline, refinement region and hole tables (`2D Flow Area Break Lines`, etc.).
5. Whether HEC-RAS accepts a mesh whose face numbering or direction differs from
   its own when importing locked geometry, or whether it renumbers on import.
   7.0.1 partly answers this for unlocked areas: it always rebuilds and renumbers
   from seed points (see below). Locked areas were not tested.

## HEC-RAS 7.0.1-written files, 2026-11-20

HEC-RAS 7.0.1 (`Ras.exe` 7.00.0001) wrote the files below during geometry
preprocessing of copies of public HEC example projects. The RAS Commander API was
`GeomPreprocessor.run_geometry_preprocessor`. Run identities, hashes and commands are in
[ras701-corpus.md](ras701-corpus.md). This section keeps observations and open
questions apart.

### Observations

**Mesh regeneration.** 7.0.1 rebuilds every 2D mesh from the seed points in the
`.g##` text block `Storage Area 2D Points=` on every geometry preprocessing run. It
does not keep the stored mesh. Muncie g04 tests:

| Change to a copy before preprocessing | 7.0.1 result |
|---|---|
| none (stored 6.3 HDF present) | same geometry, renumbered (see below) |
| `.g04.hdf` set aside (text only) | all 16 connectivity tables byte-identical to the previous row |
| one seed moved +7 ft (`GeomMesh.write_computation_points`) | 5778 facepoints / 11168 faces instead of 5774 / 11164; changes are local |
| every second seed removed | 2696 real cells (= seeds), 6344 faces |

7.0.1 did not regenerate the seeds themselves from cell size, breaklines or
refinement regions. Real `Cells Center Coordinate` rows equal `Cell Points`, which equal
the text seeds. The text seeds are authored data. For example, Chippewa_2D stores 354 seeds,
but RAS Mapper 7.0.1 seed generation at the stored 600 ft spacing gives 33.
Seed generation is a RAS Mapper step (in ras-commander, `GeomMesh.generate` /
`generate_computation_points`); building the mesh from seeds is a `Ras.exe` step.
There is no evidence that breaklines move seeds when the mesh is built. In the
breakline areas (Muncie, BaldEagle g01/g08/g09/g11), the real centers still equal the seeds, and
the facepoints equal the 6.x ones. Whether breaklines constrain faces beyond what
the seed layout already produces was not isolated (no breakline-only perturbation was run).

**Same mesh as 6.x.** All 14 areas reproduce the shipped 6.2/6.3/6.4/6.6/6.7-beta
mesh from the same seeds with exactly the same real cells, facepoint coordinates
(bit-exact, or ≤ 3.6e-15 m in the SI flume) and the same face set.

- 8 of 14 areas are byte-identical in all 16 connectivity tables: BaldEagle g06 194
  and LockHaven, g08, g09, g01 (87,039 real cells), g11 Upper 2D Area, Chippewa_2D
  and Davis DS Channel.
- 6 areas differ only in numbering and orientation: Muncie g04, g06 193, g10, g11
  BaldEagleCr, Weise_2D and Davis area2. Examples: Muncie keeps 8369 of 11164 face
  numbers, reverses 28 faces, swaps 2 facepoint indexes and rotates 14 rings. Weise
  keeps 368 of 5599 face numbers and reverses 571 faces.
- Two 7.0.1 runs on the same input (with and without an existing HDF) were
  byte-identical, so 7.0.1 numbering is deterministic for a given input.

**Conventions.** Every convention in "Conventions" above holds on all 14 7.0.1
areas. `conform` reports no mismatches and `validate` no errors:

- exact rings, ghost rows and padding, face and cell indexes, perimeter info and values
- normals within float32
- ghost centres at the arc-length midpoint, worst 9.4e-10
- interior fans equal up to rotation
- one validate warning, `center_outside_cell` on g09 cell 17930

`Cells FacePoint Indexes` width is the maximum real ring length. 8 is now observed
(g01, g08, Muncie with half the seeds), so W ∈ {5, 7, 8} across the 7.0.1 corpus.

**Units.** Weise_2D is the first SI area in the corpus: `Units System = "SI Units"`,
laboratory-flume coordinates 0–16.45 m. Its HDF `Geometry` attribute
`SI Units` is the string `"False"`, while `Units System` says SI. HEC-RAS also writes
real cell centres up to 1 ULP (at area magnitude) away from `Cell Points` there, in both the 6.6 and
7.0.1 files. The effect is only visible because the coordinates are small.

**Root and group attributes (7.0.1 vs shipped files).**

| Item | Shipped 6.x | 7.0.1 output |
|---|---|---|
| `File Version` | e.g. `HEC-RAS 6.2.0 March 2022` | `HEC-RAS 7.0.1 June 2026` |
| `File Type` | `HEC-RAS Geometry` | `HEC-RAS Results`, even for the `.g##.hdf` |
| root `Projection` (WKT) | absent | present |
| `Geometry` attrs | — | `Version = "1.0.22 (07Apr2026)"`, `Complete Geometry = "True"`, `SI Units`, terrain/land cover association attributes |
| `2D Flow Areas/Attributes` compound | 14 fields (6.2/6.3 files) | adds `Locked` (u1), `Composite LC` (u1), `Min Face Length Ratio` (f4), 17 fields; the 6.6 and 6.7-beta files already had them |
| per-area group attrs | `Cell Average/Min/Max Size`, `Cell Maximum Index`, `Data Date`, `Extents`, `Version` | adds tolerances, `Manning's n`, `Composite LC`, `Min Face Length Ratio`, `Connection Profile Hash`, `Infiltration Override Table Hash`, `Property Tables Last Computed`, `Terrain Filename/File Date` |
| `Boundary Condition Lines/Attributes` | Name, SA-2D, Type | adds `Length` (f4) |

The 16 connectivity datasets keep their dtypes, ranks and `Can Plot`/`Column`/`Row`
attributes. None were added or removed.

**Datasets added by preprocessing** (terrain/land-cover dependent and not inventoried
in detail). Per area: `FacePoints Elevation`, `Faces Profile Info/Values`,
`Cells Center Manning's n`, `Cells Minimum Elevation`, `Cells Surface Area`,
`Cells Volume Elevation Info/Values`, `Faces Area Elevation Info/Values`,
`Faces Low Elevation Centroid`, `Faces Minimum Elevation`. Also `Geometry/GeomPreprocess/*`,
cross-section property tables, `River Bank/Edge Lines` and `Cross Section
Interpolation Surfaces`. These may be absent from the shipped files only because
those files were never fully preprocessed, so they are not evidence of a 7.0.1
schema change.

**Breaklines.** `Geometry/2D Flow Area Break Lines` has `Attributes`
(`Name` S32, `Cell Spacing Near` f4, `Cell Spacing Far` f4, `Near Repeats` i4,
`Protection Radius` u1) and `Polyline Info/Parts/Points`. The schema is unchanged
from the shipped files. Present in Muncie (2) and BaldEagle g01/g08/g09/g11
(1–4 lines).

**Perimeters.** Every area in the corpus is single-part. `Polygon Info` rows are
`[start, count, part start, part count = 1]`. There are no holes and no multipart areas.

**Face numbering (partial).** The rows of HEC's face table come in blocks per cell. Visiting a
cell, HEC appends that cell's not-yet-emitted ring edges in ring order with
`A = ring[t]`, `B = ring[t+1]`, `Cell 0` = the visiting cell. This explains the
interior direction rule as "first cell to emit the face is Cell 0". The cell visit
order is not cell index order. Muncie, for example, starts 1, 2, 13, 14, 1325, 1385, 1386, 749, …
The rule, applied with the visit order recovered from HEC's own table, reproduces the
first 6614 of 11164 Muncie faces exactly, in both the 6.3 and 7.0.1 files. It fails
within the first 3–53 faces on BaldEagle areas, where a cell's edges are split
across blocks. `tools/probe_face_numbering.py` reproduces this.

Interior fan start: 76% of Muncie interior fans start at their lowest-numbered face.
1.1% start at the face nearest due east. Neither rule is identified.

### Open questions (7.0.1)

1. ~~The cell visit order behind face numbering, and what splits a cell's edges
   across blocks.~~ Resolved: the numbering is HEC's list bookkeeping, and the 6 areas whose
   6.x and 7.0.1 tables differ are the areas of at most 5500 cells that `Ras.exe` meshes in
   its own 32-bit process. See [Numbering](#numbering-resolved-2026-11-21).
2. Refinement region tables (`Geometry/2D Flow Area Refinement Regions`): no public
   example has one. Authoring one with `GeomMesh.add_refinement_region` on a copy did
   not complete (see ras701-corpus.md). The schema and 7.0.1 transition behavior are
   unobserved.
3. Holes and multipart perimeters: not represented in any public example.
4. Whether a RAS Mapper-saved 7.0.1 geometry also writes `File Type = "HEC-RAS
   Results"`. Only `Ras.exe` preprocessing output was inspected.
5. Locked areas (`Attributes.Locked = 1`): whether 7.0.1 skips the rebuild from seeds.
   All corpus areas have `Locked = 0`.
6. Why `Geometry/SI Units` is `"False"` in the SI Weise_2D file.

## Numbering (resolved, 2026-11-21)

`legacy_701` v4 reproduces the numbering of every connectivity table. Generated meshes are
byte-identical to HEC-RAS 7.0.1 in all 15 datasets the `conform` and `legacy-compare`
checks read (all but `Perimeter`) on 13 of the 14 7.0.1 areas, and on every RAS
Mapper-built and `Ras.exe`-compiled experiment area. Evidence:
[legacy-mesher.md](legacy-mesher.md#v4-hec-ras-701-numbering-and-byte-identical-tables).

The rules come from HEC-RAS keeping its mesh in index lists. Faces and facepoints are
numbered by the position at which they are created; removed entries are compacted in order.

- **Cells** keep their seed index. Ghost cells follow the real cells in face order.
- **Face order.** Cells are initialized in HEC's TIN order: the first triangle in index
  order that contains the seed. Each new cell lists its faces counter-clockwise, starting at
  face 0. Face 0 is the face to the first neighbour of the TIN fan that the cell shares a
  face with. A face not met before gets the next index; a perimeter face is numbered at its
  place in that walk.
- **Face direction.** The first cell of a face (`Cell 0`) is the cell that created it; `A -> B`
  runs counter-clockwise around that cell. This is the "first cell to emit the face" rule
  observed earlier.
- **Ring start.** `Cells FacePoint Indexes` row `t` is the start facepoint of the cell's face
  `t`, so the ring starts at face 0.
- **Facepoint order.** Cells are visited by index, and each cell's faces in list order. The
  start of each face becomes the next facepoint if it has none yet.
- **Interior fan start.** A facepoint's face list starts with the face that enters the
  facepoint in its creating cell's ring: the lowest-index cell around it. The list then runs
  counter-clockwise. The HDF fan (`FacePoints Face and Orientation Values`, `Cell Index Values`)
  follows that list.
- **Perimeter splits** keep the split face's index for its first part. The second part and the
  new facepoint are appended, and the new face is inserted after the old one in the cell's list.
- **Collapses** keep the collapsed face's `A` facepoint index. They splice `B`'s faces into
  `A`'s list in place of the collapsed face and drop the face from both cells. Faces and
  facepoints are then compacted in order.
- **Normals** are the negated left-hand unit normal, so an axis-parallel face carries a
  negative zero.

**Which process builds the mesh decides the triangulation's arithmetic.**
- `Ras.exe` 7.0.1 is a 32-bit process. During geometry preprocessing it meshes an area of at
  most 5500 cells in process, where the x87 unit runs at extended (64-bit significand)
  precision.
- Larger areas go to a separate 64-bit helper process. RAS Mapper is 64-bit.
- The arithmetic flips a few exactly cocircular in-circle decisions of the TIN, and with them
  the numbering (never the geometry). That is why exactly the six areas of at most 5500 cells
  whose seeds form exact lattices (Muncie, g06 193, g10 Upstream2D, g11 BaldEagleCr, Davis
  area2 and Weise) were renumbered by 7.0.1.

**Locked and current meshes.** `Ras.exe` reads an area from the HDF instead of meshing it when
the area is locked, or when its `Data Date` attribute equals the date `Ras.exe` passes for the
area. Otherwise it meshes from the `.g##` text seeds and writes the result.
