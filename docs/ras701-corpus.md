# HEC-RAS 7.0.1 reference corpus: provenance manifest, 2026-11-20

This manifest records how the 7.0.1-written geometry HDFs and fixtures were produced.
Findings are in [hdf-schema-inventory.md](hdf-schema-inventory.md#hec-ras-701-written-files-2026-11-20).
HDFs, extracted projects and fixtures are kept outside the repository.

## Runtime identity

| Item | Value |
|---|---|
| HEC-RAS | 7.0.1, `C:\Program Files (x86)\HEC\HEC-RAS\7.0.1` |
| `Ras.exe` | FileVersion 7.00.0001, SHA-256 `ce2ca395c68c4ee17387376ea3a7152c24db483488dced4eb96a59e85fd72985` |
| `RasProcess.exe` | 1.0.0.0, SHA-256 `accab6ee51e8617f81f0b2ca7a488011d3f3d1eb31a58ab50a9e825c9be3292e` (not invoked by these runs) |
| RAS Mapper | 2.0.0.0, SHA-256 `8f246aae48a5833288d12568203919693cc15992d750514058467916a203fd7e` (used by `GeomMesh.generate` only) |
| HDF writer identity | `File Version = "HEC-RAS 7.0.1 June 2026"`, `Geometry.Version = "1.0.22 (07Apr2026)"` |
| Host | Windows 11 workstation, local disk (`%LOCALAPPDATA%\CLB\fm701`), paths < 240 chars |
| RAS Commander | 0.124.0 from PyPI in an isolated uv venv (Python 3.12.11), plus h5py, psutil, pywin32, geopandas, shapely, pythonnet |
| TCU | Before the first run, `RasTcu.status(ras_version="7.0.1")` returned `accepted=True` (`reason='accepted'`, key `HKCU\Software\VB and VBA Program Settings\C:\Program Files (x86)\HEC\HEC-RAS\7.0.1\ras.exe`). `RasTcu.accept()` was therefore **not called**, and no GUI prompt appeared or was clicked. Every run recorded the same status before and after. |

## Source data

The source is the HEC example archive `Example_Projects_7_0.zip` (hec-downloads release 1.0.45),
SHA-256 `fac04f071e624c841b20e943e3b68f351b4531f565a0c24ab7d885cf9e38d523`. It was downloaded into a
private RasExamples cache and extracted with `RasExamples.extract_project()`. Each run
copied the extracted project to `runs/<label>/`, and the extracted sources were never modified.

## Procedure (per run)

```python
r = RasPrj(); init_ras_project(copy, "7.0.1", ras_object=r, hide_intro=True)
# optional mutation, see "Experiments"
result = GeomPreprocessor.run_geometry_preprocessor(plan, ras_object=r, max_wait=3600)
# ras-commander launches: "...\7.0.1\Ras.exe" -c "<copy>\<project>.prj" "<copy>\<project>.p##"
```

`run_geometry_preprocessor` temporarily switches off unsteady, post-processing and mapping flags, runs `Ras.exe`,
restores the plan, and checks the output against its completion contract. Before
launch it deletes property-table products only (no connectivity datasets), so any
mesh change comes from HEC-RAS. Fixtures were exported with
`python -I tools/export_reference_fixture.py <out.g##.hdf> %LOCALAPPDATA%\CLB\fast-mesh-fixtures\ras701`.

## Corpus runs

Coverage: multiple 2D areas (g06, g11, Davis), breaklines (Muncie, g01/g08/g09/g11), SI units (Weise_2D) and
a large mesh (g01, 87,039 real cells). Not covered: refinement regions, holes and multipart perimeters, because no public
example contains them (see Experiments).

| Run | Project / plan / geometry | Areas (real cells) | Source File Version | Contract | s |
|---|---|---|---|---|---|
| m04_asis | Muncie / 04 / Muncie.g04 | 2D Interior Area (5391) | HEC-RAS 6.3 Beta 2 Development | pass | 26 |
| be13_g06 | BaldEagleCrkMulti2D / 13 / BaldEagleDamBrk.g06 | 193 (974), 194 (1191), LockHaven (1955) | HEC-RAS 6.2.0 March 2022 | pass | 241 |
| be17_g10 | BaldEagleCrkMulti2D / 17 / BaldEagleDamBrk.g10 | Upstream2D (5330) | HEC-RAS 6.2.0 March 2022 | pass | 225 |
| weise_g08 | Weise_2D / 01 / Weise.g08 (SI) | 2DArea (2702) | HEC-RAS 6.6 September 2024 | **fail**¹ | 39 |
| chip_g01 | Chippewa_2D / 02 / Chippewa_2D.g01 | Perimeter 1 (354) | HEC-RAS 6.4 June 2023 | pass | 27 |
| davis_g02 | Davis / 02 / DavisStormSystem.g02 | area2 (2705), DS Channel (11) | HEC-RAS 6.7 Beta 5 Development | pass | 19 |
| be15_g08 | BaldEagleCrkMulti2D / 15 / BaldEagleDamBrk.g08 | BaldEagleCr (14206) | HEC-RAS 6.2.0 March 2022 | pass | 55 |
| be18_g11 | BaldEagleCrkMulti2D / 18 / BaldEagleDamBrk.g11 | BaldEagleCr (3359), Upper 2D Area (1066) | HEC-RAS 6.2.0 March 2022 | pass | 27 |
| be03_g09 | BaldEagleCrkMulti2D / 03 / BaldEagleDamBrk.g09 | BaldEagleCr (18066) | HEC-RAS 6.2.0 March 2022 | pass | 43 |
| be01_g01 | BaldEagleCrkMulti2D / 01 / BaldEagleDamBrk.g01 | BaldEagleCr (87039) | HEC-RAS 6.2.0 March 2022 | pass | 138 |

Every output has `File Version = "HEC-RAS 7.0.1 June 2026"` and `Ras.exe` return code 0.

¹ HEC-RAS succeeded, but RAS Commander 0.124.0's contract requires interior centres to
equal `Cell Points` exactly. HEC-RAS writes them up to 1 ULP away in this flume (max
3.55e-15 m; the shipped 6.6 file shows the same). The contract also reported missing
land-cover feature attachments. The mesh passes `conform`/`validate`. The ULP check
is fixed in gpt-cmdr/ras-commander#879. The land-cover attachment report was not
investigated.

SHA-256 values (source `.g##` text, shipped `.g##.hdf`, 7.0.1 `.g##.hdf`):

| Run | Source text | Shipped HDF | 7.0.1 HDF |
|---|---|---|---|
| m04_asis | 131e283cbdf7df171f477546948f34b2548306f18c7f57bfc2a3a47c11146884 | 6d1f7029f7b92ec2b14eda16ac99fabd64386348eb7183da000852fbc102dc22 | eaca0cd1c3e972ed4b7b6efb7f236fdef05986997509a1a3b37e930d78e9aa48 |
| be13_g06 | ec756f88e888bcbbb536f9b5ea438c85e2a3f4e223a6ef05cfaf72fd97e649ad | e2e6f8fffbe4241babdc35c0c5996390dc9130861d9b69d3426f35740c8c7279 | dee011ed0289e1113f546951a105dd7b57296e24c626774e3231399723b63f7d |
| be17_g10 | ac6d177444aba561790e9c653e1c4a59496bde47f1c6f86671d73a8c480b2496 | 21d52a610b0ce9e6389c35e34c8cda27f65298b15f4f96eaf0ea01380125441e | e09fa6e4b97959e9e3c9c0a25e9c5e6bf2e49f1d5daf801691f9f868f17c72b2 |
| weise_g08 | 6b44898b114ba2f5af42429f4ffbc2b75731d7754d856d9b7310faade01f1ab1 | 1530e9903b54b9ecc1dbe2ecbdc55f91486148ffe57d6c9a2c4c69c7e35da587 | 0811d5b30f0cfb98816ec035d4b26273efb76569f335201df15f077539ec5e5a |
| chip_g01 | bba632fa64916f9b3a4a75531fc1905a9d871aa68054103bd78f547b645eee0c | 15dd8f2fd274342097d75058cef3bcbee90a9cd6b90ccb59bbd5ccb820ca6848 | 01456b66b9aea19539a853475629c928b7d66f1281f30496d4fdafe53ea660e4 |
| davis_g02 | a52ab0bb946bd4f298bc3de9b7bcce39f2da3f92d524e3adfdc5c78d482182bb | 1a8a2524d74c67f0cdfe7496188a15de53ef0526303a612ebce4e9abcc25ef10 | 68535c29551ce3740a3133922aad283bfd01aa68cbd1a4a2fcb7daca81c7d01f |
| be15_g08 | 3885934292e8ebd279d94be20bd18dafae9936bbeac8b3611db05a0845d69e24 | a383fee67e0707934e7b28fc094d6e354b4915ab053f39a572670792adf1452c | 5c932de6b198d4bcf379ef18b7fec4f11d90dd59f58cbfe09cb4816b52bf9fc5 |
| be18_g11 | d6d651480734d7cf609b7509f1e760b12200d86a9053a08441e73f0e90c740c4 | 811e002bc0e81f5a75d61da67002ca764e396e8a3d6bf55a857a2e9e07e86b9b | 9f25c92568c67f6ec457ab38bb7a060514279bfb6c93ac0ce2e40f8d1eb1f5ae |
| be03_g09 | 8666056c38dfc0edfebdd27dcfd165495d37875c25ea034ec814dbd25eabe3d5 | 2f9a72892816824276efdd12fc758a1c89eba7beac5ec491f15b83b03965173a | df315d29c3af648b14308f7f3a230349bd7ffd60bf202d3da409cf9a68e619b9 |
| be01_g01 | a6790d0f1867a9f994c2c8e5f8eac0c053d0afc34343ffa1d3f4651a6572eb58 | 3ca8e37368efb346a2e69153e23760a52f37d5e845878a0ec075a77064a9f373 | d5764453273d3206caccc3c310255fc84e7f5f90f96741d317c9e8a107304e56 |

A whole-file HDF hash changes from run to run even when the mesh does not (for example, timestamps such as
`Data Date`). Compare datasets, not file hashes.

## Fixtures and checks

`%LOCALAPPDATA%\CLB\fast-mesh-fixtures\ras701\` holds 14 fixtures, one per area. The
existing 6.x fixtures in the parent folder were not touched.

- `cargo run --release -- conform <fixture>`: exit 0 on all 14. Real centers are exact;
  normals are within float32 (worst 7.96e-8; 3.55e-14 in the SI flume); ghost centers are within
  9.4e-10; interior fans are equal up to rotation; faces rebuilt from rings are equivalent.
- `cargo run --release -- validate <fixture>`: exit 0 on all 14 with zero errors.
  One warning: `center_outside_cell` for g09 cell 17930. Davis area2 has a chord area
  over enclosed area of 1.00015, the only value above 1.
- `FAST_MESH_REFERENCE_DIR=<ras701> cargo test --release --locked`: 11 tests passed
  (10 unit tests, plus `reference_fixtures_conform` over all 14 fixtures).

## Experiments (Muncie copies unless noted)

| Run | Mutation (RAS Commander API) | Outcome |
|---|---|---|
| m04_nohdf | `.g04.hdf` moved aside before the run | rebuilt from text alone; 16 tables identical to m04_asis |
| m04_seed7 | one seed +7 ft, `GeomMesh.write_computation_points` | local re-mesh, +4 facepoints/faces |
| m04_drop2 | every second seed kept, `GeomMesh.write_computation_points` | 2696 real cells = seeds; W = 8 |
| m04_regen, be15_regen | `GeomMesh.generate(..., hecras_dir=7.0.1)` | refused by RAS Commander's pre-mesh containment gate (breaklines/structures within one cell of the perimeter in HEC's own examples); seeds unchanged |
| chip_regen | `GeomMesh.generate` | 33 seeds from the stored 600 ft spacing (shipped: 354). 7.0.1 rebuilt a 33-cell mesh; the contract then reported `GEOMETRY_INPUT_CHANGED` on the land-cover calibration table |
| m04_refine, chip_refine, be17_refine | `GeomMesh.add_refinement_region` + `generate` | **not completed**: GDAL bridge junction creation timed out (first try); no candidate square fitted inside Chippewa's narrow perimeter; the g10 text carries a 2D area missing from its HDF, which blocked `generate` |

The forcing path is `GeomPreprocessor.run_geometry_preprocessor` (or
`RasCmdr.compute_plan(force_geompre=True)`). It always rebuilds the mesh from the text
seeds in 7.0.1, so no new RAS Commander API was needed for mesh regeneration.
Regenerating the *seeds* from cell size, breaklines and refinement regions is a
separate RAS Mapper step (`GeomMesh.generate`). Its conservative containment gate
rejected the public examples that have breaklines.

## Reproduction notes

- Use `RasPrj` + `ras_object=` for every call. The plan/geometry pairing comes from
  `plan_df`/`geom_df`.
- The 0.124.0 wheel needs `psutil` (preprocessor), `pywin32` (dialog watchdog) and
  `geopandas` (seed reader) installed explicitly.
- `GeomMesh.setup_gdal_bridge` creates a junction `<venv>\Scripts\GDAL` →
  `...\7.0.1\GDAL` through PowerShell with a 15 s timeout. On a slow host, create the
  junction once beforehand.
- Analysis tools: `tools/compare_reference_meshes.py` (6.x vs 7.0.1 structural diff)
  and `tools/probe_face_numbering.py` (numbering hypothesis). Both are read-only.
