# HEC-RAS 7.x geometry HDF writer

Status 2026-11-21. Code: `src/export/` (layout description and geometry-text lock key,
always built), with the HDF5 writer behind the `hdf5` cargo feature. Every read, including the
writer's read-back verification and replace mode's source tables, goes through the pure-Rust
reader of the `hdf` feature (`ras-commander-fast-hdf`; `hdf5` implies it), not the HDF5 C
library: see [hdf-reads.md](hdf-reads.md). The pure-Rust write path is researched in
[hdf-write-path.md](hdf-write-path.md).

```text
cargo build --release --features hdf5        # first build compiles bundled HDF5 (CMake needed)
ras-commander-fast-mesh export <fixture.json | geometry.g##.hdf> --out <file.hdf>
    [--area <name>] [--mesh hec|rings|legacy] [--into <source.g##.hdf>] [--locked]
    [--data-date "ddMmmyyyy HH:MM:SS"] [--si] [--overwrite]
ras-commander-fast-mesh conform-hdf <file.hdf> <area>
ras-commander-fast-mesh set-locked <geometry.g##> <area> --out <copy.g##> [--unlock]
```

`--mesh hec` writes the input's HEC-RAS mesh as given. `rings` keeps the same cells but uses
fast-mesh's own face numbering. `legacy` writes a `legacy_701` mesh generated from the stored
seeds and perimeter.

**To keep an exported mesh in HEC-RAS 7.0.1**, lock the area in both places. Use `export --locked`
for the HDF `Attributes.Locked`, and `set-locked` (or RAS Commander
`GeomStorage.set_2d_flow_area_settings(locked=True)`) for the text `2D Locked=-1`. See
[acceptance](#hec-ras-701-acceptance).

## Modes

Both modes stage their output. They write a temporary sibling (`.<name>.fm-tmp-<pid>`), close
it, read it back, and compare every table exactly with what was meant to be written. Only then
do they rename it into place. On failure the temporary file is removed and the destination is
untouched. An existing destination is replaced only with `--overwrite`. Neither mode modifies a
source file: replace mode refuses a destination that resolves to the source.

1. **Standalone** (`write_standalone`): a new file holding the root attributes, a `Geometry`
   group, the shared `Geometry/2D Flow Areas` tables and one group per area.
2. **Replace in a copy** (`replace_area_in_copy`, `--into`): copies an existing `.g##.hdf` and
   replaces one area's mesh group. Every other group is left as copied.
   `replace_or_add_area_in_copy` can instead add an area the source does not have (a new
   `Attributes` row, polygon, seeds and mesh group); the face_centric export uses it for the
   further parts of a mesh with holes or disjoint parts (docs/face-centric.md).
   `replace_parts_in_copy` (used by `face-centric-export --into`) writes all the parts: the
   replaced area's shared `Polygon Info`/`Parts`/`Points` rows are rewritten to its cut
   perimeter like the added parts', matching a standalone file, and the offsets of every
   following area are rebuilt.
   - The shared tables are rewritten. `Attributes` is converted to the 7.0.1 layout; other areas
     keep their values, and fields absent from the source (6.2/6.3 lack `Locked`, `Composite LC`
     and `Min Face Length Ratio`) get 7.0.1 defaults. `Cell Info`/`Cell Points` are rebuilt with
     this area's seeds, and the source polygon tables are kept.
   - Terrain-dependent datasets of the replaced area are dropped; HEC-RAS recomputes them
     during preprocessing. HDF5 does not reclaim the space freed by unlinking, so the copy can
     be larger than the source.

## Layout written

The sources of truth are HEC-RAS 7.0.1 output (BaldEagle g06/g10 and Muncie g04 copies,
preprocessed by the corpus run and by this work) and meshes RAS Mapper 7.0.1 wrote.
Some rules were identified by inspecting HEC-RAS program files and its behavior while
running, then checked against HEC-RAS results. For the writer, that covers the HEC-RAS
7.0.1 layout and the lock key.

**Root attributes.** HEC-RAS 7.0.1 writes these root attributes:

| Attribute | Value written |
|---|---|
| `File Type` | `HEC-RAS Results`, as in 7.0.1 geometry files |
| `File Version` | `HEC-RAS 7.0.1 June 2026` (the format target) |
| `Units System` | `US Customary` (or `SI Units`) |
| `Projection` | WKT, only when supplied |

`ras-commander-fast-mesh Writer` records this writer, so a file is never mistaken for HEC
output. Replace mode keeps the source's root attributes and adds only the writer attribute.

**`Geometry/2D Flow Areas/Attributes`.** A packed 71-byte compound with 17 members:

| Member | Type |
|---|---|
| `Name` | S16, NULLTERM |
| `Locked` | u1 |
| `Mann` | f4 |
| `Multiple Face Mann n` | u1 |
| `Composite LC` | u1 |
| `Cell Vol Tol`, `Cell Min Area Fraction`, `Face Profile Tol`, `Face Area Tol`, `Face Conv Ratio`, `Laminar Depth`, `Min Face Length Ratio`, `Spacing dx`, `Spacing dy`, `Shift dx`, `Shift dy` | f4 |
| `Cell Count` | i4 |

The dataset is chunked with one chunk per area count, gzip 1, maximum extent unlimited. Area
names are limited to 16 ASCII characters.

**Shared tables.** `Cell Info` (i4, n×2), `Cell Points` (f8), `Polygon Info` (i4, n×4),
`Polygon Parts` (i4, n×2, rows `[0, count]`) and `Polygon Points` (f8). Each is chunked as a
whole dataset with fixed maximum extent and gzip 1, and carries the HEC `Column`, `Row` and
`Feature Type` attributes. `Polygon Points` is the per-area `Perimeter` reversed (clockwise),
exactly as HEC-RAS stores it.

**Area group attributes, in RAS Mapper's write order:**

| Attribute | Value |
|---|---|
| `Version` | `1.0` |
| `Data Date` | DSS date-time |
| `Extents` | f8[4], perimeter bounding box |
| `Min Face Length Ratio` | f8 |
| `Cell Maximum Index` | i4 |
| `Cell Maximum Size`, `Cell Minimum Size`, `Cell Average Size` | f4 |

Cell sizes are full cell-polygon areas, including face intermediate points. They match 7.0.1 to
the last float32 bit on the four checked areas. Chord-ring areas would not.

**Mesh datasets.** All 16 datasets are written in RAS Mapper's write order. Each is created as an
extendible dataset (maximum extent unlimited on every axis), gzip level 1, no shuffle, with the
`Row`, `Column` and `Can Plot = "False"` attributes. Every string attribute is NULLTERM
fixed-length ASCII, sized to its value; `Column` is a string array sized to its longest entry.

- The chunk rule is RAS Mapper's: rows = 65536 / element size / columns, capped at the row
  count when it is known. Ragged `… Values` tables are created before their length is known,
  so their chunks are not capped. For example, `Faces Perimeter Values` with 72 rows has
  4096-row chunks.
- `Cells FacePoint Indexes` has at least 3 columns (RAS Mapper starts the width at 3).
- Files use the earliest HDF5 object formats, with library bounds earliest..v1.8 and
  superblock 0, so that the HDF5 1.10-era library inside HEC-RAS can read them.

The terrain-dependent tables are not written. These are the property tables, `Cells Minimum
Elevation`, `Faces Profile *`, `FacePoints Elevation`, Manning's n and the hashes. HEC-RAS
computes them during geometry preprocessing, including for a locked mesh.

## Round-trip results

All checks are on public HEC example data.

**Writer self-check.** Every write is read back and compared exactly before the rename.

**Re-export of the HEC mesh with `--mesh hec`, from `.g##.hdf`.** Muncie g04 (6.3) and
BaldEagle g10 Upstream2D (7.0.1-written) were each re-exported and compared with the HEC file:

- All 16 datasets have identical dtype, shape, chunks, maximum shape, filters and attributes.
- 14 of the 16 are value-identical, including normals and lengths, which we re-derive, and
  ghost centers.
- The other two (`FacePoints Cell Index Values`, `FacePoints Face and Orientation Values`)
  differ only by the cyclic rotation of interior facepoint fans. RAS Mapper starts each fan at
  the facepoint's first face in mesh-construction order, which a stored mesh does not record.
- RAS Commander 0.124.0 `HdfMesh.get_mesh_cell_polygons`, `get_mesh_cell_points` and
  `get_mesh_cell_faces` return geometry exactly equal to the HEC file's: 5391/5391 polygons,
  5765 points and 11164/11164 faces for Muncie; 5330, 5679 and 10937 for Upstream2D.
- Read back through our reader into `conform`, every derived table is exact or within the
  documented equivalences.

**Real-data tests.** `tests/hdf_export.rs` covers both modes. With
`FAST_MESH_REFERENCE_DIR=<schema-v2 fixtures>`, it writes and reads back every fixture's HEC
mesh, its ring-renumbered form (checking that face intermediate points are kept) and its
`legacy_701` mesh. With `FAST_MESH_GEOMETRY_HDF`/`FAST_MESH_GEOMETRY_AREA`, it runs replace
mode on a copy and checks that the source bytes are unchanged. All of these pass on the 5
schema-v2 fixtures and on BaldEagle g06 LockHaven (a three-area 6.2 file).

**Fixture JSON precision.** Fixture JSON was being parsed with serde_json's default float
parser, which can be one ULP off (2.3e-10 ft here). `serde_json/float_roundtrip` is now enabled,
and `export` can read a mesh directly from a geometry HDF.

## HEC-RAS 7.0.1 acceptance

Runs were made on 2026-11-21, on copies of the public HEC `Example_Projects_7_0.zip` projects
(SHA-256 `fac04f07…d523`) extracted with `RasExamples.extract_project`.

- HEC-RAS: `Ras.exe` 7.00.0001, SHA-256 `ce2ca395…72985`.
- HEC-RAS was launched only through RAS Commander 0.124.0, with the `locked` setting from
  gpt-cmdr/ras-commander#880:
  - `GeomPreprocessor.run_geometry_preprocessor(plan, ras_object=RasPrj(7.0.1))`;
  - `RasPlan.update_simulation_date` and `RasCmdr.compute_plan(plan, force_rerun=True)`.
- Text edits went through `GeomStorage.set_2d_flow_area_settings(locked=True)` and
  `GeomMesh.write_computation_points`.
- `RasTcu.status("7.0.1")` returned `accepted=True` before and after every run; `RasTcu.accept()`
  was not needed and was not called.

**How 7.0.1 behaves.** Observed from HEC-RAS 7.0.1 runs:

1. For an area whose geometry text has `2D Locked=-1`, the area is treated as locked.
2. When HEC-RAS rebuilds the geometry HDF, it copies an existing area group from the old
   file only when that area's old `Attributes.Locked` is true.
3. A locked mesh is then read back from the HDF instead of being generated. An unlocked mesh is
   reused only when its `Data Date` equals the date `Ras.exe` passes, which in practice is never.
   Otherwise the mesh is generated from the text seeds.

| Mesh written into the copy | Text `2D Locked=-1` | HDF `Locked` | 7.0.1 preprocessing result |
|---|---|---|---|
| Muncie, same cells with our face numbering | no | 0 | rebuilt from seeds; faces renumbered |
| same | no | 1 | rebuilt; `Locked` rewritten as 0 |
| same | yes | 0 | **fails** ("Geometry Writer Failed"); area group missing |
| same | yes | 1 | **kept**: all 16 tables byte-identical to ours; property tables computed |
| BaldEagle g10 Upstream2D, our numbering | no | 0 | rebuilt from seeds |
| `legacy_701` mesh, text seeds = its centers | no | 0 | rebuilt; HEC's own 5774/11164 mesh, not ours (5776/11166) |

**Locking needs both keys.** Text `2D Locked=-1` and `Attributes.Locked = 1` must both be set.

**Writing seeds alone is not enough.** Approach (b) writes our cell centers as text seeds and
leaves the area unlocked. It reproduces our mesh only where HEC's own Voronoi of those seeds is
our mesh, so it cannot carry an independently generated mesh.

**Solver usability with locked meshes.** In every locked run the plan HDF's mesh was
byte-identical (16/16) to the written mesh, every cell's maximum water surface was finite, and
the run completed.

| Run (locked) | Window | Max WSE vs unmodified baseline | Volume error (ac-ft) |
|---|---|---|---|
| Muncie p04, HEC mesh re-written by us | 6 h | max \|Δ\| 6.1e-5 ft; 5341/5391 cells exact | −0.7988 (baseline −0.7990) |
| Muncie p04, `legacy_701` mesh (5776 facepoints, 11166 faces) | 6 h | max 0.031 ft; 12 cells > 0.01 ft | −0.7980 |
| BaldEagle p17, Upstream2D with our numbering | 12 h | max 0.0128 ft; 21 cells > 0.01 ft | −0.2168 (baseline −0.2844) |
| BaldEagle p17, `legacy_701` mesh | 12 h | identical to the row above | −0.2168 |

**Baseline and the BaldEagle difference.** The baseline is HEC's own 7.0.1 rebuild from seeds.
For BaldEagle, `legacy_701` reproduces the 6.2 facepoint set exactly, and 7.0.1's rebuild has
the same set. The difference from baseline therefore comes only from face numbering and
direction, which changes the solver's results slightly.

The plan runs used the `legacy_701` v0 mesher, the version before this branch was rebased onto
`legacy_701` v1. After the rebase, a locked `legacy_701` v1 Muncie mesh was preprocessed once
more and kept 16/16. It was not run through a plan.

These runs establish that 7.0.1 accepts, preprocesses and computes with an externally written
locked mesh. They do not establish that `legacy_701` meshes are hydraulically equivalent to HEC
meshes in general; that needs the parity work in `legacy-mesher.md`.

## Open issues

- Interior fan start: HEC's order comes from mesh construction (`FacePoints[fp].Faces` before
  sorting), which a stored mesh does not record. A locked mesh is read with our order as-is.
- Hydraulic property tables, breakline/refinement tables and holes are not written. HEC-RAS
  computes the property tables when preprocessing a locked mesh.
- No SI-unit or multi-part-perimeter area has been accepted by HEC-RAS yet.
- The RAS Mapper GUI import path (`Import Mesh (DEBUG)`, which reads a geometry HDF) was not
  exercised; the headless path (text `2D Locked=-1` plus HDF `Locked`) was.
- After HEC-RAS rewrites a locked geometry HDF, it keeps the area group as written, including
  `Data Date`. It does not keep our root `ras-commander-fast-mesh Writer` attribute.
- Face numbering affects solver results slightly; see the BaldEagle rows. No rule for HEC's own
  face numbering is implemented.
- Standalone mode (a) was verified by read-back and RAS Commander readers, not by HEC-RAS: 7.0.1
  needs a full project geometry, so acceptance used replace mode (b).
