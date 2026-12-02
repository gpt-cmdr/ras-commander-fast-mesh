# legacy_701 corpus results against HEC-RAS 7.0.1

This page compares `legacy_701` meshes with meshes that HEC-RAS wrote, across every HEC-RAS 7.0
example geometry with a 2D area and across the organized eBFE models. Timing
is in [benchmarks](benchmarks.md).

The first part is the integrated build after its end-to-end gaps were closed (2026-11-22). The
second is the first integration pass of the same day. The third is the original corpus run of
2026-11-21 on `db147f6`, kept unchanged as the baseline; its failure classes are marked there.

## End-to-end gaps closed (`legacy-701-integration`), 2026-11-22

Binary: release build with `hdf5` of `72f886e` (later commits change tests and docs only),
SHA-256 `3b6179bc…22bb`, `rustc 1.99.1`, with the x86 `Math.Pow` helper. No HEC-RAS run was
made. Every reference is an HDF that HEC-RAS 7.0.1 wrote in the runs described in the sections
below.

Seven gaps of the first integration pass are closed, one commit each:

| Gap | Cause | Fix (commit) |
|---|---|---|
| Cummins2D 1 m from `mesh --seeds stored`: 13 / 15, with 5 centres 1 ulp off | `Ras.exe` does not read `.g##` numbers as correctly rounded doubles, and fast-mesh's model of its read was wrong for about 2 values in 100,000. The fixture path read HEC's `Cell Points` instead, so it was not affected. | HEC-RAS's text read (`f052352`): drop the fraction's trailing zeros, multiply the digits by `10^-k` rounded to 64 bits, round the product to 64 bits, then to a double. It equals every `Cell Points` value checked. |
| Repair midpoints up to 1e-7 off (Cummins, sg_c, sg_h) | RAS Commander meshes RAS Mapper's seeds and midpoints in memory, unrounded. It writes the text once, from the final mesh's `Cells Center Coordinate`. fast-mesh rounded to the text in every round. | `82572ae`: generated seeds and midpoints stay unrounded through the rounds. The text gets the final RAS Mapper mesh's centres, rounded once, and the mesh is rebuilt from that text for `Ras.exe`. |
| RAS Mapper references numbered differently (sg_d, Davis area2, Weise) | `mesh` builds `Ras.exe`'s compile, which has x87 numbering up to 5500 cells. | `--numbering rasmapper` (`74426de`) builds RAS Mapper's in-memory mesh, as `GeomMesh.generate` saves it. `rasexe` stays the default. |
| Weise seeds 2.5e-7 m off | RAS Mapper's cell size is the feature table's float32: 0.1 becomes 0.100000001490116. | Lattice spacings as float32 (`79b44f3`). |
| sg_e, sg_f: too few seeds | The two-part breakline is only in the HDF; the text holds the first part, and `mesh` used the text line. | A multi-part HDF row now pairs with its first part (`6bfeab7`). Seeds come from the parts. `Ras.exe` enforces the text's line; RAS Mapper enforces the parts joined. |
| sg_g: `--repair` exit 2 | RAS Mapper's `DuplicatePoints` bad indexes (near-duplicate seeds) had no repair rule. | `mesh_tin::hec_duplicates` and `DuplicatePoints:bad-index-removal` (`c933d75`), applied before the exact-duplicate dedupe, as in RAS Commander. |
| LBSG_505: one extra polygon removal | `--repair`'s cell-polygon rule is RAS Commander's separate post-compile step, `GeomMeshRepair.plan_compiled_polygon_seed_removal`, not part of `GeomMesh.generate`. The Cummins low-detail build ran that step; the San Gabriel references ran `generate` alone. | `--repair-polygon-budget <n>` (`72f886e`). 0 reproduces `generate` alone; the default stays 32. |

One more fix: `tests/pipeline_vs_compare.rs` had failed on the schema-v5 corpus set since the
line-crossing merge. It gave the pipeline only the area's touching breaklines; it now passes
the fixture's other breaklines too (`d3f0a0a`).

### Summary (gaps closed)

- **Stored seeds, fixture path:** `legacy-compare` on 103 fixtures, in the reference test's
  configurations.
  - Nothing changed from the first integration pass. No fixture is worse than on that pass or
    on the `legacy-701-v5`, `legacy-701-linecross` and `legacy-701-seedgen-qual` binaries.
  - The generated-seed comparisons are unchanged.
- **Stored seeds, production path:** `mesh --seeds stored` from the text of each of 17 corpus
  geometries.
  - All are 15 / 15, including Cummins2D 1 m.
  - The exception is LBSG_503: 13 / 15, its documented line point.
- **End to end:** `mesh --seeds generated --repair` from geometry, on 15 areas, against
  HEC-RAS 7.0.1's stored meshes.
  - All 15 are byte-identical in all 15 datasets.
  - Their seeds are identical to the seeds in the text HEC-RAS compiled.
  - The 15 are the eBFE Cummins2D builds (191,810 and 1,511,766 cells), all ten
    seed-generation qualification runs and the three corpus regenerations.
- **`--repair` against RAS Commander's gate-bypassed corpus runs:**
  - BaldEagle g01, g02, g03 and g13 and LBSG_501 to 504, with the defaults: the same
    decisions, and every final seed bit-identical to the list RAS Commander wrote.
  - LBSG_505, with `--repair-polygon-budget 0`: the same. Its mesh then has 2 crossing faces,
    which fast-mesh's validator rejects, so writing it needs `--force`.
  - LBSG_505 with the default budget also removes the seed of cell 234,905.

### Stored seeds through `mesh` (production path)

Method: `mesh <g##> --seeds stored`, then the 15 datasets of the written HDF against HEC-RAS
7.0.1's (the corpus harness, cases `stored_*` and `cummins_1m_stored`). The geometries are
in a local evidence folder, except Cummins 1 m
(a local evidence folder).

| Area | Real cells | Tables exact | `mesh` time |
|---|---|---|---|
| BaldEagle g01 | 87,039 | 15 / 15 | 2.0 s |
| BaldEagle g02 | 28,449 | 15 / 15 | 0.8 s |
| BaldEagle g03 | 24,718 | 15 / 15 | 0.7 s |
| BaldEagle g08 | 14,206 | 15 / 15 | 0.4 s |
| BaldEagle g10 | 5,330 | 15 / 15 | 0.5 s |
| BaldEagle g12 | 3,439 | 15 / 15 | 0.4 s |
| BaldEagle g13 | 14,364 | 15 / 15 | 0.4 s |
| Chippewa_2D g01 | 354 | 15 / 15 | 0.2 s |
| Davis g02 area2 | 2,705 | 15 / 15 | 0.3 s |
| Muncie g02 | 5,391 | 15 / 15 | 0.5 s |
| Weise_2D g08 (SI) | 2,702 | 15 / 15 | 0.3 s |
| San Gabriel LBSG_501 g01 | 217,472 | 15 / 15 | 9.8 s |
| LBSG_502 g03 | 132,364 | 15 / 15 | 5.1 s |
| LBSG_503 g04 | 122,457 | 13 / 15 (line point) | 4.4 s |
| LBSG_504 g05 | 403,801 | 15 / 15 | 22.3 s |
| LBSG_505 g06 | 291,423 | 15 / 15 | 11.7 s |
| eBFE Cummins2D 200 ft / 1 m (US) | 1,511,766 | **15 / 15** (was 13) | 62 s |

The fixture-path table of the first integration pass, below, still holds: every value in it is
unchanged.

### End to end (generated seeds, `--repair`, `mesh`)

The method is the first pass's (below). The RAS Mapper references ran with `--numbering
rasmapper` (`chain.py --match-host`).

| Area | Reference mesh written by | RAS Commander's repairs | fast-mesh's repairs | Seeds (ours / HEC's) | Seeds equal | Tables exact | Mesh time |
|---|---|---|---|---|---|---|---|
| eBFE Cummins2D 1 m | `Ras.exe` | −1 (`FacePerimeterConnectionError`), +74 midpoints | the same | 1,511,766 / 1,511,766 | exactly | **15 / 15** (was 12) | 582 s |
| eBFE Cummins2D low detail (SI) | `Ras.exe` | +1910, +338, +28, +8, +2 midpoints; ratio 0.05 → 0.1; −3 polygon | the same | 191,810 / 191,810 | exactly | **15 / 15** (was 12) | 116 s |
| sg_a: SA/2D connection | `Ras.exe` | none | none | 641 / 641 | exactly | 15 / 15 | 0.2 s |
| sg_b: connection + breakline | `Ras.exe` | none | none | 970 / 970 | exactly | 15 / 15 | 0.2 s |
| sg_c: two-part region | `Ras.exe` | +2 midpoints | the same | 1,599 / 1,599 | exactly | **15 / 15** (was 13) | 0.3 s |
| sg_d: two-part region, 15 / 80 / 1 | RAS Mapper | +6 midpoints | the same | 2,106 / 2,106 | exactly | **15 / 15** (was 4) | 0.2 s |
| sg_e: two-part breakline | `Ras.exe` | none | none | 1,036 / 1,036 | exactly | **15 / 15** (was 1) | 0.2 s |
| sg_f: two-part breakline, bent | RAS Mapper | none | none | 1,114 / 1,114 | exactly | **15 / 15** (was 0) | 0.1 s |
| sg_g: two-part region, slit | `Ras.exe` | −4 (`DuplicatePoints:bad-index-removal`) | the same | 1,661 / 1,661 | exactly | **15 / 15** (was exit 2) | 0.3 s |
| sg_h: two-part region, 15 / 80 / 1 | `Ras.exe` | +6 midpoints | the same | 2,201 / 2,201 | exactly | **15 / 15** (was 13) | 0.4 s |
| sg_i: two parts touching | `Ras.exe` | none | none | 1,346 / 1,346 | exactly | 15 / 15 | 0.2 s |
| sg_j: the same, 15 / 80 / 1 | `Ras.exe` | none | none | 1,767 / 1,767 | exactly | 15 / 15 | 0.3 s |
| Chippewa g01 (600 ft) | RAS Mapper | none | none | 33 / 33 | exactly | 15 / 15 | 0.1 s |
| Davis g02 area2 | RAS Mapper | none | none | 2,705 / 2,705 | exactly | **15 / 15** (was 6) | 0.2 s |
| Weise_2D g08 (SI) | RAS Mapper | none | none | 1,348 / 1,348 | exactly | **15 / 15** (was 3) | 0.1 s |

The mesh times are single runs under the shared load, not benchmarks. The Cummins 1 m
`--repair` run took 582 s here, against 657 s (median of 3) in [benchmarks](benchmarks.md).
Work on `--repair` speed is separate.

### `--repair` against RAS Commander (the corpus harness)

| Area | RAS Commander (`generate`, gate bypassed) | fast-mesh `--seeds generated --repair` | Final seeds bit-identical | Cells |
|---|---|---|---|---|
| BaldEagle g01 | +4 midpoints | the same | 88,272 / 88,272 | 88,272 |
| g02 | +2 | the same | 28,457 / 28,457 | 28,457 |
| g03 | +40, +8, +4 | the same | 19,008 / 19,008 | 19,008 |
| g13 | +2 | the same | 14,352 / 14,352 | 14,352 |
| LBSG_501 g01 | +8 | the same | 187,677 / 187,677 | 187,677 |
| LBSG_502 g03 | +6 | the same | 101,489 / 101,489 | 101,489 |
| LBSG_503 g04 | +16 | the same | 86,224 / 86,224 | 86,224 |
| LBSG_504 g05 | +42 | the same | 351,077 / 351,077 | 351,077 |
| LBSG_505 g06 | +18 | `--repair-polygon-budget 0`: the same (written with `--force`: 2 crossing faces) | 235,675 / 235,675 | 235,675 |
| LBSG_505 g06 | +18 | default: +18, then `CompiledPolygon:seed-removal(-1pts)` (cell 234,905) | – (235,674 seeds) | 235,674 |

In the first pass these seeds matched within 1.0e-7. They are now bit-identical.

## First integration pass, 2026-11-22

Superseded by the section above, except where that section says otherwise. Kept for the
record.

### Build (first pass)

Binary: branch `legacy-701-integration`, code at `1520065` (later commits change docs only),
release build with `hdf5`, SHA-256 `dbb282c8…c170e`, `rustc 1.99.1`. The branch merges
`legacy-701-v5`, `legacy-701-linecross`, `legacy-701-seedgen-qual`, `mesh-repair-on-v5` and
`corpus-bench`. The x86 `Math.Pow` helper (`tools/netpow/NetPow.cs`) was built with the .NET
Framework 4 `csc` and passed through `FAST_MESH_NETPOW32`. No HEC-RAS run was made for this
section. Every reference is an HDF that HEC-RAS 7.0.1 wrote in the runs described below.

### Summary (first pass)

- **Stored seeds: 24 of the 26 HEC-RAS 7.0.1 corpus areas are byte-identical in all 15
  datasets** under the `Ras.exe` host arithmetic.
  - **LBSG_503 is 13 / 15**, the known residual: one interior face gets one line point that
    HEC-RAS does not write (see [line-crossings.md](line-crossings.md#open-residual-lbsg_503)).
  - **Cummins2D 1 m is 13 / 15 through `mesh --seeds stored`.** All connectivity is exact; 5
    of 1,511,766 cell centres and 11 facepoints differ by one ulp (1.9e-9 ft). Its fixture
    is no longer on disk, so this area was rerun through the production path only. `main`
    (`db147f6`) writes the same HDF bit for bit, so this is not a regression. The 15 / 15 that
    corpus-bench reported came from `legacy-compare` on the fixture. See the note under the
    table.
  - **Closed since the `db147f6` run below:** the `LineCrossing` class (BaldEagle g13 and four
    San Gabriel areas, schema-v5 fixtures) and Weise_2D (`X87SmallCoordinates`, 5 / 15 → 15 / 15).
- **No regression.** 103 fixtures were run in the configurations of
  `legacy_tables_match_reference_byte_for_byte`: the corpus (schema v4 and v5), `inputs-v3`,
  `inputs-v4` and `inputs-v5-seedgen`. Each fixture was compared with the binaries of
  `legacy-701-v5`, `legacy-701-linecross` and `legacy-701-seedgen-qual`. No fixture is worse
  on the integrated build, and 25 are better. Seed generation equals `legacy-701-seedgen-qual`'s
  on every fixture both can read.
- **End to end (geometry → generated seeds → `--repair` → mesh), against HEC-RAS 7.0.1's
  stored meshes, on every area whose stored seeds came from RAS Commander's `GeomMesh.generate`:**
  - **Cummins2D 1 m (1,511,766 cells):** fast-mesh generates RAS Mapper's 1,511,693 seeds.
    It makes RAS Commander's two repairs (removes the same seed, adds the same 74 midpoints)
    and writes 1,511,766 cells. All 12 connectivity, perimeter and length tables are
    byte-identical. The three coordinate tables differ in 25 centres, 114 facepoints and 3
    face normals, by at most 1.0e-7 ft.
  - **Cummins2D low detail (191,810 cells):** the same seven decisions as RAS Commander, the
    same 191,810 cells, and the same 12 of 15 tables. Coordinates differ by at most 3.1e-8 m.
  - **Seven of the ten seed-generation runs** reproduce RAS Commander's seeds and decisions.
    - Four needed no repair (sg_a, sg_b, sg_i, sg_j) and are byte-identical in all 15 datasets.
    - On sg_c and sg_h, where midpoints were added, coordinates differ by up to 1.5e-8 ft.
    - sg_d's reference is RAS Mapper's own mesh, which has RAS Mapper's numbering.
  - **The three corpus regenerations by RAS Commander** (Chippewa, Davis area2, Weise) are RAS
    Mapper meshes too. Chippewa is byte-identical. Davis's seeds are identical; only its
    numbering differs. Weise's seeds differ by float32 rounding.
  - **Not reproduced:** sg_e and sg_f (multi-part breaklines) and sg_g (RAS Mapper's
    near-duplicate removal). See the reasons below the table.
  - **Why coordinates differ wherever the repair added midpoints:** RAS Commander takes each
    midpoint from the face midpoint on RAS Mapper's in-memory mesh, and
    fast-mesh from the facepoints it writes. The two differ by up to 1e-7, already in the first
    midpoint round. All seeds that were not added are bit-identical, and every decision and
    the mesh connectivity are identical.
- **`--repair` against RAS Commander on its gate-bypassed corpus runs** (BaldEagle g01, g02,
  g03, g13 and LBSG_501 to 505): the same decisions and the same final seed list (to 1.0e-7) on
  eight of nine areas. Before exact seed generation, none of the San Gabriel areas matched. See
  [mesh-repair.md](mesh-repair.md#decision-parity-with-ras-commander).

### Stored seeds against HEC-RAS 7.0.1's tables (first pass)

"Tables exact" compares the 15 datasets by bit pattern. "Host" is the arithmetic of the program
that wrote the reference mesh. Fixtures: a local evidence folder (schema v5,
with every breakline of the file), a local evidence folder and the
corpus fixtures (a local evidence folder).

| Source | Area | Real cells | Fixture | Host / seeds | Cells exact | Tables exact |
|---|---|---|---|---|---|---|
| HEC 7.0 example | BaldEagle g01 / BaldEagleCr | 87,039 | fx5 | Ras.exe / stored | 87,039 / 87,039 | 15 / 15 |
| HEC 7.0 example | BaldEagle g02 / BaldEagleCr | 28,449 | fx5 | Ras.exe / stored | 28,449 / 28,449 | 15 / 15 |
| HEC 7.0 example | BaldEagle g03 / BaldEagleCr | 24,718 | fx5 | Ras.exe / stored | 24,718 / 24,718 | 15 / 15 |
| HEC 7.0 example | BaldEagle g06 / 193, 194, LockHaven | 974; 1,191; 1,955 | inputs-v4 | Ras.exe / stored | all | 15 / 15 each |
| HEC 7.0 example | BaldEagle g08 / BaldEagleCr | 14,206 | fx5 | Ras.exe / stored | 14,206 / 14,206 | 15 / 15 |
| HEC 7.0 example | BaldEagle g09 / BaldEagleCr | 18,066 | inputs-v4 | Ras.exe / stored | 18,066 / 18,066 | 15 / 15 |
| HEC 7.0 example | BaldEagle g10 / Upstream2D | 5,330 | fx5 | Ras.exe / stored | 5,330 / 5,330 | 15 / 15 |
| HEC 7.0 example | BaldEagle g11 / BaldEagleCr, Upper 2D Area | 3,359; 1,066 | inputs-v4 | Ras.exe / stored | all | 15 / 15 each |
| HEC 7.0 example | BaldEagle g12 / BaldEagleCr | 3,439 | fx5 | Ras.exe / stored | 3,439 / 3,439 | 15 / 15 |
| HEC 7.0 example | BaldEagle g13 / BaldEagleCr | 14,364 | fx5 | Ras.exe / stored | 14,364 / 14,364 | **15 / 15** (was 11) |
| HEC 7.0 example | Muncie g02, g04 / 2D Interior Area | 5,391 each | fx5; inputs-v4 | Ras.exe / stored | all | 15 / 15 each |
| HEC 7.0 example | Chippewa_2D g01 / Perimeter 1 | 354 | fx5 | Ras.exe / stored | 354 / 354 | 15 / 15 |
| HEC 7.0 example | Davis g02 / area2, DS Channel | 2,705; 11 | fx5 | Ras.exe / stored | all | 15 / 15 each |
| HEC 7.0 example | Weise_2D g08 / 2DArea (SI) | 2,702 | fx5 | Ras.exe / stored | 2,702 / 2,702 | **15 / 15** (was 5) |
| eBFE BLE 12070205 | San Gabriel LBSG_501 g01 | 217,472 | fx5 | Ras.exe / stored | 217,472 / 217,472 | **15 / 15** (was 0) |
| eBFE BLE 12070205 | LBSG_502 g03 | 132,364 | fx5 | Ras.exe / stored | 132,364 / 132,364 | **15 / 15** (was 1) |
| eBFE BLE 12070205 | LBSG_503 g04 | 122,457 | fx5 | Ras.exe / stored | 122,457 / 122,457 | 13 / 15 (was 0) |
| eBFE BLE 12070205 | LBSG_504 g05 | 403,801 | fx5 | Ras.exe / stored | 403,801 / 403,801 | **15 / 15** (was 0) |
| eBFE BLE 12070205 | LBSG_505 g06 | 291,423 | fx5 | Ras.exe / stored | 291,423 / 291,423 | **15 / 15** (was 0) |
| eBFE 2D build 12090301 | Cummins2D low detail (SI) | 191,810 | corpus | Ras.exe / stored | 191,810 / 191,810 | 15 / 15 |
| eBFE 2D build 12090301 | Cummins2D 200 ft / 1 m terrain (US) | 1,511,766 | see note | Ras.exe / stored | 1,511,766 / 1,511,766 (connectivity exact) | 13 / 15 (`mesh` path; see note) |
| RAS Mapper 7.0.1 (`GeomMesh.generate`) | Chippewa g01 (33), Davis area2 (2,705), Weise (1,348) | – | corpus (`*.centers.json` for Chippewa and Weise) | RAS Mapper / stored or centres | all | 15 / 15 each |

- **Cummins2D 1 m** has no fixture on disk any more (the JSON is 1.2 GB). It was checked with
  the production path: `mesh --seeds stored` from the text, and the 15 datasets of the written
  HDF against HEC-RAS's `Cummins2D.g01.hdf` (2026-11-07) by bit pattern
  (the corpus harness, `cummins_1m_stored` case). Cells Center Coordinate differs in 5 rows and
  FacePoints Coordinate in 11, by at most 1.86e-9 ft; the other 13 datasets are exact.
  - HEC-RAS's centre for those 5 cells is the text seed after its TIN-translation round trip,
    1 ulp from the parsed value. fast-mesh's round trip lands 1 ulp differently.
  - `Ras.exe`'s two text compiles in the corpus run (`cummins1m_text`, `cummins1m_text_r2`)
    equal the 2026-11-07 HDF and give the same 5 cells.
  - `main` (`db147f6`, built with `hdf5`) writes an HDF identical to the integrated build's,
    so the difference predates this branch.
  - The fixture path is still the one qualified at 15 / 15 (corpus-bench, `db147f6`).
  - Open: find which seed source or translation step the fixture path uses differently.
- **Schema-v4 San Gabriel fixtures** (without `other_breaklines`) remain at 1 / 15 (LBSG_501),
  13 / 15 (LBSG_503, LBSG_504) and 15 / 15 (LBSG_502, LBSG_505). They were 0 to 1 / 15
  before. `Ras.exe` passes every breakline of the file (line-crossings.md, rule 1), so only
  schema-v5 fixtures carry the complete input.
- **Pre-v4 fixtures** in `inputs-v3` lack structure centrelines (g01 1 / 15, g09 1 / 15). As
  before, they are reported, not required.

### End to end against HEC-RAS 7.0.1 (generated seeds, `--repair`, `mesh`) (first pass)

Method (the corpus harness):

1. Copy the geometry text and its HDF to a local folder.
2. Run `mesh <g##> --seeds generated --repair --area <area>`, writing text and HDF (replace
   mode; standalone for Cummins 1 m).
3. Compare the seeds written to the text with the seeds in the text HEC-RAS used, as values.
4. Compare the 15 datasets of the written HDF with HEC-RAS's stored HDF, by bit pattern. An
   empty `Faces Perimeter Values` counts as equal to an empty one of another shape: fast-mesh
   writes (0, 2), HEC-RAS (0, 0).

Inputs:
- the run's final geometry text;
- for the seed-generation runs, the HDF saved right after `GeomMesh.generate`, which holds the
  multi-part features;
- for Cummins low detail, `2D Face Min Length Ratio` set back to 0.05, the value
  `GeomMesh.generate` started from (it persisted 0.1).

| Area | Reference mesh written by | RAS Commander's repairs | fast-mesh's repairs | Seeds (ours / HEC's) | Seeds equal | Tables exact | Mesh time |
|---|---|---|---|---|---|---|---|
| eBFE Cummins2D 1 m | `Ras.exe` | −1 (`FacePerimeterConnectionError`), +74 midpoints | the same | 1,511,766 / 1,511,766 | to 1.0e-7 (74 midpoints) | 12 / 15 (coordinates) | 800 s |
| eBFE Cummins2D low detail (SI) | `Ras.exe` | +1910, +338, +28, +8, +2; ratio 0.05 → 0.1; −3 | the same | 191,810 / 191,810 | to 2.0e-8 (midpoints) | 12 / 15 (coordinates) | 147 s |
| sg_a: SA/2D connection | `Ras.exe` | none | none | 641 / 641 | exactly | **15 / 15** | 0.3 s |
| sg_b: connection + breakline | `Ras.exe` | none | none | 970 / 970 | exactly | **15 / 15** | 0.3 s |
| sg_c: two-part region | `Ras.exe` | +2 midpoints | the same | 1,599 / 1,599 | to 9.3e-9 | 13 / 15 (1 centre, 5 facepoints) | 0.4 s |
| sg_h: two-part region, 15 / 80 / 1 | `Ras.exe` | +6 midpoints | the same | 2,201 / 2,201 | to 1.0e-8 | 13 / 15 (2 centres, 9 facepoints) | 0.6 s |
| sg_i: two parts touching | `Ras.exe` | none | none | 1,346 / 1,346 | exactly | **15 / 15** | 0.4 s |
| sg_j: the same, 15 / 80 / 1 | `Ras.exe` | none | none | 1,767 / 1,767 | exactly | **15 / 15** | 0.5 s |
| sg_d: two-part region, 15 / 80 / 1 | RAS Mapper | +6 midpoints | the same | 2,106 / 2,106 | to 2.0e-8 | 4 / 15 (numbering¹) | 0.5 s |
| Chippewa g01 (600 ft) | RAS Mapper | none | none | 33 / 33 | exactly | **15 / 15** | 0.3 s |
| Davis g02 area2 | RAS Mapper | none | none | 2,705 / 2,705 | exactly | 6 / 15 (numbering¹) | 0.5 s |
| Weise_2D g08 (SI) | RAS Mapper | none | none | 1,348 / 1,348 | to 2.5e-7 m² | 3 / 15 (numbering¹) | 0.5 s |
| sg_e: two-part breakline | `Ras.exe` | none | none | 822 / 1,036 | no³ | 1 / 15 | 0.3 s |
| sg_f: two-part breakline, bent | RAS Mapper | none | none | 872 / 1,114 | no³ | 0 / 15 | 0.4 s |
| sg_g: two-part region, slit | `Ras.exe` | −4 (`DuplicatePoints:bad-index-removal`) | stops⁴ | – | – | – | 0.2 s |

¹ **Numbering.** `mesh` builds the mesh `Ras.exe` would compile. For up to 5500 cells that is
`Ras.exe`'s x87 numbering, while these references are RAS Mapper's own meshes, numbered in
double precision. The same seeds meshed with RAS Mapper's arithmetic are 15 / 15
(`legacy-compare --hec-host ras-mapper`; see the stored-seed table and
`inputs-v5-seedgen`).

² **Weise.** RAS Mapper's lattice and the text RAS Commander wrote hold coordinates like
`0.15000000223517`: the 0.1 m cell size reaches the point generator as a float32 (0.1 →
0.100000001490116). fast-mesh's generator uses the text's 0.1. The positions agree within
2.5e-7 m, but they are not the same doubles. This affects only cell sizes that are not exact
in float32; every other corpus spacing is.

³ **Multi-part breaklines.** The two-part breakline exists only in the geometry HDF saved after
`GeomMesh.set_breakline_parts`. The text holds one 2-point line. `mesh` warns ("the source
geometry HDF's breaklines differ from the text's") and generates from the text line, so it
produces fewer seeds. `legacy-compare` on the fixture, which carries the HDF parts,
reproduces RAS Mapper's seeds (1,036 and 1,114, in order). The same happens on the
`legacy-701-seedgen-qual` binary, so this was not introduced by the merge.

⁴ **sg_g.** RAS Mapper rejected 4 generated points as near duplicates (`DuplicatePoints` with
bad indexes), and RAS Commander removed them. fast-mesh's mesher reports the first as
`HEC TIN unavailable: Duplicate { seed: 1399 }`. `--repair` has no rule for it: it raises the
ratio to 0.25 and stops (exit 2). The seed generation itself is exact (1,665 = RAS Mapper's,
in order).


## Baseline: corpus run of 2026-11-21 (`db147f6`)

This page compares `legacy_701` meshes with meshes that HEC-RAS wrote, across every HEC-RAS 7.0
example geometry with a 2D area and across the organized eBFE models. Timing
is in [benchmarks](benchmarks.md).

Binary: `ras-commander-fast-mesh` at `db147f6` (main, PR #15), release build with `hdf5`, SHA-256
`90b0754e…f030`. Each area was meshed from its stored seeds (`legacy-compare --seeds stored`) and
from seeds that fast-mesh generated with the RAS Mapper 7.0.1 rules (`--seeds generated`).

### Summary (2026-11-21)

- **Stored seeds, 26 areas that HEC-RAS 7.0.1 compiled from text** (19 HEC example areas, 5 San
  Gabriel BLE areas, 2 Cummins eBFE builds; 11 to 1,511,766 cells):
  - **19 areas are byte-identical** in all 15 HDF datasets the comparison reads (connectivity,
    coordinates, normals, perimeter values and centres). Four of them are new in this corpus:
    BaldEagle g02 (28,449 cells), g03 (24,718), g12 (3,439) and Muncie g02 (5,391).
  - **Cummins2D at 1,511,766 cells is byte-identical (15 / 15)** from its stored seeds. Earlier
    documents only reported it cell for cell.
  - **6 areas are not exact**: the five San Gabriel BLE areas and BaldEagle g13. Every
    difference is local, at places where two enforced lines cross or run within a quarter cell
    of each other. 99.8% to 99.9% of cells are exact.
  - **Weise_2D (SI) is unchanged at 5 / 15**, the known x87 residual of the v4 documentation. Its
    RAS Mapper-generated mesh is exact (see below), so the residual is specific to `Ras.exe`.
- **Generated seeds against RAS Mapper 7.0.1's own seeds** (18 areas from RAS Commander's
  `GeomMesh.generate`): fast-mesh generates RAS Mapper's seeds in RAS Mapper's order on all 16
  areas where RAS Mapper's raw output is known. The other 2 (s2, v3c) hold extra seeds that
  RAS Commander's max-faces repair added. The 3 areas regenerated in this run (Chippewa
  33 cells, Davis area2 2,705, Weise 1,348) are byte-identical from those seeds.
- **Generated seeds on the HEC-compiled corpus** have no RAS Mapper 7.0.1 reference: the stored
  seeds there came from older RAS Mapper versions, from manual edits or from RAS Commander's
  repair tiers. These runs test whether the generated mesh is valid:
  - 15 of 26 areas give a valid mesh;
  - 10 give cells with more than 8 faces (`too_many_sides`); one of them also gives 4
    crossing faces (`face_crossing`);
  - Cummins2D at 1.5M cells stops with `DisconnectedCell`.

### Failure classes (the gap list, 2026-11-21)

Status on the integrated build: `LineCrossing` is closed except LBSG_503's one line point;
`X87SmallCoordinates` is closed (Weise 15 / 15); `TooManySides` and `FaceCrossing` are handled
by `mesh --repair` with RAS Commander's decisions; `DisconnectedCell` is HEC's
`FacePerimeterConnection` verdict, which `--repair` resolves.


| Class | Areas | Minimized description |
|---|---|---|
| `LineCrossing`: facepoints and faces differ where enforced lines cross or nearly coincide | San Gabriel LBSG_501 to 505 (stored seeds); BaldEagle g13 (stored seeds) | See [LineCrossing](#linecrossing). Differences stay within one or two cells of a crossing of two breaklines or a near-coincidence (within 0.25 × cell spacing) of two breaklines. In g13 the two lines are a breakline and an internal SA/2D connection centreline that run 4 to 5 ft apart. San Gabriel face counts differ by 4 to 11 out of 280k to 930k faces; g13's face counts are equal. |
| `X87SmallCoordinates` | Weise_2D g08 (SI flume, 0 to 16 m), `Ras.exe` compile | Known (v4). Cells exact, 5 / 15 tables. The same area meshed by RAS Mapper (64-bit, double precision) is 15 / 15. |
| `TooManySides`: a generated-seed mesh has cells with more than 8 faces; `mesh` refuses to write it | g01 (2 cells), g02 (1), g03 (20), g13 (1), LBSG_501 to 505 (3 to 20), Cummins low detail (397); RAS Mapper experiments s2 (1) and v3c (2) | fast-mesh reproduces RAS Mapper's raw seeds. RAS Mapper's own mesh from those seeds also fails validation, and RAS Commander's `GeomMesh.generate` then adds midpoint seeds (`MaxFaces:midpoints`, s2 +2, v3c +8). fast-mesh has no such repair step. |
| `FaceCrossing` | Cummins2D low detail, generated seeds (4 faces) | Seen once, together with 397 `too_many_sides` cells. Not localized further. |
| `DisconnectedCell` | Cummins2D 1,511,766 cells, generated seeds (cell 1,394,915, 2 loops) | Known (v4): one cell's clipped region falls apart. HEC-RAS's behaviour for such a cell is not implemented or qualified. |
| Generated seeds differ from stored seeds (no reference) | most HEC example areas, all eBFE areas | Not a mesher finding. The stored seeds came from older RAS Mapper versions, RAS Commander repair tiers or edits. The exception is g06 193, where fast-mesh generates all 974 shipped 6.2 seeds plus 3 more; no 7.0.1 reference exists. |

#### LineCrossing

the corpus harness matches cells by index (stored seeds keep HEC's order). It
clusters differing cells whose centres lie within 3 × spacing, and lists the enforced lines
within 2 × spacing of each cluster.

| Area | Differing cells | Clusters | At crossing / near-coincident lines | Within 1 cell of perimeter | Largest cluster |
|---|---|---|---|---|---|
| hec_be_g13 | 28 | 5 | 5 | 0 | 12 |
| sg501_g01 | 254 | 60 | 58 | 2 | 9 |
| sg502_g03 | 122 | 29 | 29 | 0 | 10 |
| sg503_g04 | 177 | 35 | 33 | 1 | 16 |
| sg504_g05 | 612 | 143 | 141 | 3 | 9 |
| sg505_g06 | 298 | 69 | 67 | 4 | 9 |

- **San Gabriel (200 ft cells, 1436 to 7733 breaklines touching the area, no structures):**
  - 94% to 100% of clusters lie where two breaklines cross, or run within 0.25 × spacing of
    each other.
  - Of the other 8 clusters (2 to 5 cells each), 6 lie within 0.3 cell of the perimeter. The
    remaining 2 sit at one breakline each (LBSG_503 `Breakline 1882`, LBSG_504 `Breakline 7930`)
    with no second line nearby.
  - The meshes keep 99.9% of real-real adjacencies. fast-mesh has 6 to 31 adjacencies that
    HEC-RAS lacks, and HEC-RAS has 6 to 20 that fast-mesh lacks.
  - The largest vertex Hausdorff distance per area is 89 to 113 ft (0.45 to 0.57 cell), always
    in one of these clusters.
- **BaldEagle g13 (250 ft cells):** topology is identical: all 30,307 faces, 15,944
  facepoints and adjacencies match. 7 facepoints sit up to 30 ft apart, and fast-mesh puts 6 more
  line points on faces (`Faces Perimeter Values` 530 vs 524).
  - All 5 clusters lie where the `LowerLevee` and `MiddleLevee` breaklines run 5.1 and 4.2 ft
    (0.02 × spacing) from the internal connections `Lower Levee` and `Middle Levee`, whose
    upstream and downstream area are both BaldEagleCr, and cross them.
  - `UpperLevee`, 30 ft from its connection, shows no difference.
  - The v4 documentation lists SA/2D connection lines as not qualified. This is the first
    corpus case that exercises them next to a breakline.

Next step for this class: cut a small synthetic geometry around one San Gabriel crossing (two
crossing breaklines in a rectangle), compile it with HEC-RAS 7.0.1 through
`GeomPreprocessor.run_geometry_preprocessor`, and compare it. That was not done in this run.

### Corpus and per-area results (2026-11-21)

**Sources.**

- **HEC examples:** `Example_Projects_7_0.zip` (SHA-256 `fac04f07…d523`), extracted with
  `RasExamples.extract_project`. The archive holds 16 geometries with 2D areas (excluding
  backups): BaldEagleCrkMulti2D g01, g02, g03, g06, g08 to g13, Muncie g02 and g04,
  Chippewa_2D g01, Weise_2D g08 and Davis g02. All 16 are covered. Application Guide examples
  23 and 24 have no 2D areas.
- **eBFE:** a local evidence folder (San Gabriel BLE, 5 projects LBSG_501 to 505, 3
  geometries each). One geometry per project was compiled: within a project the three have the
  same seed count and timestamp. The projects have no terrain on disk, so HEC-RAS wrote the mesh
  tables and reported `Cannot recompute 2D property tables - No terrain is associated`.
- **Cummins2D** (a local evidence folder): the low-detail build (fixture from the v4
  work) and the 200 ft / 1 m build. Its `Cummins2D.g01.hdf` was written by HEC-RAS 7.0.1 on
  2026-11-07. Text SHA-256 `94689079…2d53`.
- **Not used:** `12050004` contains only staging folders. `AL03150201` and every other
  `12090301` model are 1D.
- **Not covered:** No area in the corpus has a multi-part perimeter, a hole or a multi-part
  breakline. Refinement regions appear only in the synthetic Chippewa experiments.

**HEC-RAS runs.**

- Every 7.0.1 HDF was written by `GeomPreprocessor.run_geometry_preprocessor` (RAS Commander
  0.124.0, PyPI), which launches `Ras.exe -c`.
  - Runs used copies under a local evidence folder, with `Path.absolute()` paths
    and a local TEMP.
  - `RasTcu.status("7.0.1")` returned `accepted=True` before and after every run, so `accept()`
    was not called.
  - BaldEagle g02 has no plan. Its copy's plan 01 was pointed at g02 with `RasPlan.set_geom`.
- `File Version` of every output is `HEC-RAS 7.0.1 June 2026`.
- Repeat compiles of the same text gave identical mesh tables (checked for LBSG_503).
- RAS Commander's completion contract reported failure for:
  - the terrain-less San Gabriel runs (missing property tables);
  - Weise (the known 1-ulp centre check);
  - one of three g01 repeats (`GEOMETRY_PROCESS_COMPLETION_UNVERIFIED`).

  The mesh tables were complete in every case.

Columns:

- *Structures in area* counts the `Geometry/Structures` rows whose centrelines the fixture
  exporter attached to the area.
- *Tables exact* compares the 15 datasets by bit pattern, using the default `Ras.exe` host
  arithmetic.
- *Generated seeds vs stored* gives the seed counts and the number of stored seeds that
  fast-mesh reproduces within 1e-6 × spacing.

| Source | Area | Units | Real cells | Breaklines | Regions | Structures in area | Stored seeds: cells exact | Tables exact | Generated seeds vs stored | Generated mesh |
|---|---|---|---|---|---|---|---|---|---|---|
| HEC 7.0 example | BaldEagleCrkMulti2D g01 / BaldEagleCr | US | 87,039 | 1 | 0 | 3 connection | 87,039 / 87,039 | 15 / 15 | 88,268 vs 87,039 (425 matched) | too_many_sides x2 |
| HEC 7.0 example | BaldEagleCrkMulti2D g02 / BaldEagleCr | US | 28,449 | 7 | 0 | 2 connection | 28,449 / 28,449 | 15 / 15 | 28,455 vs 28,449 (27,951 matched) | too_many_sides x1 |
| HEC 7.0 example | BaldEagleCrkMulti2D g03 / BaldEagleCr | US | 24,718 | 3 | 0 | 11 connection | 24,718 / 24,718 | 15 / 15 | 18,956 vs 24,718 (729 matched) | too_many_sides x20 |
| HEC 7.0 example | BaldEagleCrkMulti2D g06 / 193 | US | 974 | 0 | 0 | 0 | 974 / 974 | 15 / 15 | 977 vs 974 (974 matched) | valid |
| HEC 7.0 example | BaldEagleCrkMulti2D g06 / 194 | US | 1,191 | 0 | 0 | 0 | 1,191 / 1,191 | 15 / 15 | 1,191 vs 1,191 (1,191 matched) | valid |
| HEC 7.0 example | BaldEagleCrkMulti2D g06 / LockHaven | US | 1,955 | 0 | 0 | 1 connection, 2 lateral | 1,955 / 1,955 | 15 / 15 | 1,949 vs 1,955 (0 matched) | valid |
| HEC 7.0 example | BaldEagleCrkMulti2D g08 / BaldEagleCr | US | 14,206 | 3 | 0 | 0 | 14,206 / 14,206 | 15 / 15 | 14,107 vs 14,206 (693 matched) | valid |
| HEC 7.0 example | BaldEagleCrkMulti2D g09 / BaldEagleCr | US | 18,066 | 4 | 0 | 1 connection | 18,066 / 18,066 | 15 / 15 | 17,915 vs 18,066 (329 matched) | valid |
| HEC 7.0 example | BaldEagleCrkMulti2D g10 / Upstream2D | US | 5,330 | 0 | 0 | 0 | 5,330 / 5,330 | 15 / 15 | 5,330 vs 5,330 (5,330 matched) | valid |
| HEC 7.0 example | BaldEagleCrkMulti2D g11 / BaldEagleCr | US | 3,359 | 3 | 0 | 0 | 3,359 / 3,359 | 15 / 15 | 3,280 vs 3,359 (3,271 matched) | valid |
| HEC 7.0 example | BaldEagleCrkMulti2D g11 / Upper 2D Area | US | 1,066 | 0 | 0 | 0 | 1,066 / 1,066 | 15 / 15 | 1,067 vs 1,066 (0 matched) | valid |
| HEC 7.0 example | BaldEagleCrkMulti2D g12 / BaldEagleCr | US | 3,439 | 0 | 0 | 0 | 3,439 / 3,439 | 15 / 15 | 3,310 vs 3,439 (3,300 matched) | valid |
| HEC 7.0 example | BaldEagleCrkMulti2D g13 / BaldEagleCr | US | 14,364 | 4 | 0 | 3 connection | 14,336 / 14,364 | 11 / 15 | 14,350 vs 14,364 (691 matched) | too_many_sides x1 |
| HEC 7.0 example | Muncie g02 / 2D Interior Area | US | 5,391 | 2 | 0 | 2 lateral | 5,391 / 5,391 | 15 / 15 | 5,352 vs 5,391 (126 matched) | valid |
| HEC 7.0 example | Muncie g04 / 2D Interior Area | US | 5,391 | 2 | 0 | 1 lateral | 5,391 / 5,391 | 15 / 15 | 5,352 vs 5,391 (126 matched) | valid |
| HEC 7.0 example | Chippewa_2D g01 / Perimeter 1 | US | 354 | 0 | 0 | 0 | 354 / 354 | 15 / 15 | 33 vs 354 (0 matched) | valid |
| HEC 7.0 example | Davis g02 / area2 | US | 2,705 | 0 | 0 | 0 | 2,705 / 2,705 | 15 / 15 | 2,705 vs 2,705 (2,705 matched) | valid |
| HEC 7.0 example | Davis g02 / DS Channel | US | 11 | 0 | 0 | 0 | 11 / 11 | 15 / 15 | 9 vs 11 (0 matched) | valid |
| HEC 7.0 example | Weise_2D g08 / 2DArea (SI) | SI | 2,702 | 0 | 0 | 0 | 2,702 / 2,702 | 5 / 15 | 2,700 vs 2,702 (2,700 matched) | valid |
| eBFE BLE 12070205 | San Gabriel LBSG_501 g01 | US | 217,472 | 1967 | 0 | 0 | 217,218 / 217,472 | 0 / 15 | 187,609 vs 217,472 (176,430 matched) | too_many_sides x4 |
| eBFE BLE 12070205 | San Gabriel LBSG_502 g03 | US | 132,364 | 1546 | 0 | 0 | 132,242 / 132,364 | 1 / 15 | 101,448 vs 132,364 (89,121 matched) | too_many_sides x3 |
| eBFE BLE 12070205 | San Gabriel LBSG_503 g04 | US | 122,457 | 1436 | 0 | 0 | 122,280 / 122,457 | 0 / 15 | 86,180 vs 122,457 (72,212 matched) | too_many_sides x8 |
| eBFE BLE 12070205 | San Gabriel LBSG_504 g05 | US | 403,801 | 7733 | 0 | 0 | 403,179 / 403,801 | 0 / 15 | 349,843 vs 403,801 (292,142 matched) | too_many_sides x20 |
| eBFE BLE 12070205 | San Gabriel LBSG_505 g06 | US | 291,423 | 3135 | 0 | 0 | 291,121 / 291,423 | 0 / 15 | 235,075 vs 291,423 (213,185 matched) | too_many_sides x9 |
| eBFE 2D build 12090301 | Cummins2D low detail (SI) | SI | 191,810 | 895 | 0 | 0 | 191,810 / 191,810 | 15 / 15 | 189,426 vs 191,810 (189,423 matched) | face_crossing x4, too_many_sides x397 |
| eBFE 2D build 12090301 | Cummins2D 200 ft / 1 m terrain | US | 1,511,766 | 899 | 0 | 0 | 1,511,766 / 1,511,766 | 15 / 15 | – | DisconnectedCell { cell: 1394915, loops: 2 } |

#### RAS Mapper 7.0.1 references (generated seeds)

These areas' stored seeds are RAS Mapper 7.0.1's own, from `GeomMesh.generate`. They are
compared with `--seeds generated --hec-host ras-mapper`. "Tables exact" meshes HEC's cell
centres (`--seeds centers`).

- **Chippewa and Weise fixtures were patched:** after `GeomMesh.generate`, the geometry HDF's
  `Cell Points` still held the old seeds (354 and 2702 points), while `Cells Center Coordinate`
  held RAS Mapper's new mesh (33 and 1348 cells). The fixtures therefore take
  `Cells Center Coordinate` as their seeds (`*.centers.json`).
- **v3a** enforces region boundaries (`--enforce-region-boundaries`), as RAS Mapper did in that
  run.

| Reference | Area | RAS Mapper seeds | fast-mesh seeds, same order | Cells exact (generated seeds) | Tables exact (HEC centres) |
|---|---|---|---|---|---|
| RAS Commander GeomMesh.generate, this run | Chippewa_2D g01 (600 ft) | 33 | 33 / 33 | 33 / 33 | 15 / 15 |
| RAS Commander GeomMesh.generate, this run | Davis g02 area2 | 2705 | 2705 / 2705 | 2705 / 2705 | 15 / 15 |
| RAS Commander GeomMesh.generate, this run | Weise_2D g08 (SI) | 1348 | 1348 / 1348 | 1348 / 1348 | 15 / 15 |
| v2 experiment (2026-11-20) | Chippewa s1_bl_h | 648 | 648 / 648 | 648 / 648 | (v4 doc: 15 / 15) |
| v2 experiment (2026-11-20) | Chippewa s2_bl_oblique | 631 | 629 / 629 | 622 / 629 | (v4 doc: 15 / 15) |
| v2 experiment (2026-11-20) | Chippewa s3_bl_bent | 1062 | 1062 / 1062 | 1062 / 1062 | (v4 doc: 15 / 15) |
| v2 experiment (2026-11-20) | Chippewa s4_bl_cross | 640 | 640 / 640 | 640 / 640 | (v4 doc: 15 / 15) |
| v2 experiment (2026-11-20) | Chippewa s5_region | 1127 | 1127 / 1127 | 1127 / 1127 | (v4 doc: 15 / 15) |
| v2 experiment (2026-11-20) | Chippewa s6_region_bl | 1201 | 1201 / 1201 | 1201 / 1201 | (v4 doc: 15 / 15) |
| v2 experiment (2026-11-20) | Chippewa s7_near_gt_far | 690 | 690 / 690 | 690 / 690 | (v4 doc: 15 / 15) |
| v2 experiment (2026-11-20) | Chippewa s8_tee_repeats | 548 | 548 / 548 | 548 / 548 | (v4 doc: 15 / 15) |
| v3 experiment | Chippewa v3a (region rings enforced) | 1201 | 1201 / 1201 | 1201 / 1201 | (v4 doc: 15 / 15) |
| v3 experiment | Chippewa v3b | 1744 | 1744 / 1744 | 1744 / 1744 | (v4 doc: 15 / 15) |
| v3 experiment | Chippewa v3c | 1589 | 1581 / 1581 | 1553 / 1581 | (v4 doc: 15 / 15) |
| v3 experiment | g11 Upper 2D Area (v3e) | 1067 | 1067 / 1067 | 1067 / 1067 | (v4 doc: 15 / 15) |

#### 6.x shipped areas

The five shipped 6.x areas (g06 193, 194 and LockHaven, g10 Upstream2D, Muncie g04) remain
15 / 15 with `--hec-host ras-mapper`, which is RAS Mapper's arithmetic. Under the default
`Ras.exe` host they are 2 to 15 / 15, as documented in v4.

### RAS Commander findings (2026-11-21)

- **`GeomMesh.generate` refuses most HEC examples** (0.124.0 and current `main`). Its pre-mesh
  containment gate requires every breakline and structure centreline to lie at least one cell
  inside the area.
  - g12 fails on its SA/2D connection, which lies on the perimeter.
  - g10 fails on six 1D bridge centrelines that have no association with the 2D area.
  - g06 LockHaven fails on 14 structures.

  The breakline part is tracked as gpt-cmdr/ras-commander#882 (open). The unassociated 1D
  structures are a separate case: the gate keeps a structure whenever its association list is
  empty. RAS Mapper timing and RAS Mapper references are therefore limited to areas without
  lines (Chippewa, Davis area2, Weise).
- **`GeomMesh.generate` leaves stale `Cell Points`** in the geometry HDF when the seed count
  changes (Chippewa 354 → 33, Weise 2702 → 1348). The new seeds are in the text, and the HDF
  mesh tables are RAS Mapper's.
- **Repeats of `GeomMesh.generate` in one process** cannot delete their run folder: RAS Mapper
  keeps the files open. The driver uses one folder per repeat.

These were not filed. Reporting them upstream needs the maintainer's decision.
