# Expanded validation corpus (2026-11-25)

This page checks the v0.1.0-rc.1 executable against 26 2D areas in 22 geometries. It covers every
2D area of the HEC-RAS 7.0 BaldEagleCrkMulti2D example project, seven organized eBFE/BLE models
(122k to 504k cells), and the earlier HEC examples and Cummins 1.5M. Each area gets four checks:
stored seeds, generated seeds, one thread against the default thread count, and `ras2025-exact`
on a derived conceptual mesh sized to HEC's cell count. Timing is on a separate page:
[benchmarks/2026-11-25-trusted.md](benchmarks/2026-11-25-trusted.md).

## Summary

- **Stored seeds, `hec701-exact`: 23 of 26 areas are byte-identical in all 15 mesh tables** to the
  HEC-RAS 7.0.1 geometry HDF and carry `Official equivalent: HEC-RAS 7.0.1`. The three exceptions:
  - **LBSG_503, 13 / 15:** the documented residual, one interior face line point
    ([line-crossings.md](line-crossings.md#open-residual-lbsg_503)). Today's HEC-RAS compile and
    the 2026-11-21 compile agree with each other in all 15 tables.
  - **LBSG_501, 13 / 15 against today's compile, 15 / 15 against the 2026-11-21 compile.** The
    two HEC-RAS 7.0.1 compiles of the same text (SHA-256 `66633447…`) on the same install
    (`Ras.exe` SHA-256 `ce2ca395…`) differ from each other in `Faces Perimeter Info` (609 rows)
    and `Faces Perimeter Values` (56 rows). Today's compile is repeatable. Three more compiles
    gave the same output: a second terrain-less copy, a full copy with the support folders, and
    the inherited preprocessing worker pool (`native_worker_threads=None`). The 2026-11-21 compile
    ran on a host at 95–100% CPU and took 155 s; today's took 44 s. The cause is open. Until it
    is found, LBSG_501's perimeter tables are not a stable reference.
  - **DMF4, refused (exit 2).** Three of its breaklines (Road 162–164) have no vertices
    (`BreakLine Polyline= 0`). HEC-RAS 7.0.1 compiles the geometry and writes them as empty
    polylines. `--profile hec701-exact` refuses the source HDF ("fewer than 2 distinct feature
    vertices"), and also refuses the text alone. Without `--profile`, fast-mesh meshes it with
    `source-hdf-features-skipped`, but only 1 / 15 tables match. HEC's mesh has one more facepoint
    and one more face, and its `Faces Perimeter Values` has 418,177 rows to fast-mesh's 420,848.
    **These are two defects to fix.** The exact profile should accept an empty breakline as HEC
    does, and the mesh should then match. See [Failures](#failures-and-items-to-investigate).
- **LWI (Louisiana Watershed Initiative), added later the same day:** 8 areas in 4 geometries have a
  HEC-RAS 7.0.1 reference. 6 of the 8 are 15 / 15 with stored seeds, including all five Bayou
  Bartholomew areas and Lower Calcasieu. Two are refused, and both are new defects:
  - Mermentau (307k cells) fails with `CellAreaTotal`.
  - Lower Red (1.05M cells) fails with `face_crossing` x2. HEC-RAS 7.0.1 meshes it, and fast-mesh
    reproduces HEC's topology when validation is overridden.

  Two Region 6 models have no reference: HEC-RAS 7.0.1 cannot mesh their stored seeds. See
  [LWI models](#lwi-louisiana-watershed-initiative-models).

  **Follow-up fixes** (#132, #133, #134, #135): Mermentau is 15 / 15; Lower Red is accepted
  and 11 / 15, where three HEC-RAS 7.0.1 compiles of the same text differ among themselves; the
  as-delivered 6.3.1, 6.4.1 and 6.5 HDFs give the same meshes as the 7.0.1 recompiles. See
  [Follow-up fixes](#follow-up-fixes).
- **Text-only input misses internal SA/2D connections.** The validation runs above use the
  HEC-written HDF as `--source-hdf`. The trusted benchmark runs fast-mesh on the text alone and
  checks the output against `Ras.exe`'s text-only compile. For DMF3 (1 internal connection with
  bridge data) and DMF2 (4) the result is 13 / 15 and 1 / 15. fast-mesh reads structure
  centerlines only from a source HDF, while HEC-RAS enforces them from the text. The run is
  still labelled `Official equivalent: HEC-RAS 7.0.1` (`equivalence_input_scope:
  geometry-text-only`), although the structure is in the supplied text. See
  [benchmarks/2026-11-25-trusted.md](benchmarks/2026-11-25-trusted.md#dmf2-and-dmf3-the-products-differ).
- **Generated seeds: no regression.** 4 areas reproduce HEC's stored mesh: BaldEagle g06 `194`,
  g10, Davis `area2` and Cummins 1.5M. Cummins' text was saved by HEC-RAS 7.00. 20 areas differ
  as expected, because their stored seeds were saved by HEC-RAS 5.03–6.70 and not by RAS Mapper
  7.0.1. No area had equal seeds with a different mesh. 12 areas needed `--repair`. Two
  areas were refused:
  - DMF4, for the input reason above.
  - DMF3, even with `--repair`: `face_crossing` x16, `non_positive_area` x4, `too_many_sides` x1.
    Its stored seeds are from HEC-RAS 6.10, so this is a generated-seed coverage gap, not a
    regression.
- **One thread equals the default thread count everywhere it ran.** That is 25 stored-seed, 24
  generated-seed and 18 `ras2025` runs. All 15 tables and the written geometry text are
  byte-identical with `FAST_MESH_THREADS=1`.
- **`ras2025-exact` on the matched-size derived conceptual mesh** ran on all 18 HEC example and
  BaldEagle areas.
  - **Cell count:** 0.999 to 1.092 times HEC's. The exception is Davis `DS Channel`, at 20 cells
    against 11.
  - **Breakline coverage:** 0.956 to 1.000, against 0.950 to 0.998 for HEC's own 7.0.1 mesh by
    the same measure.
  - **Labels:** every run is `Not official-equivalent`, as expected for a mesh derived from 7.x
    geometry. Its reasons are `derived-7x-conceptual-input`, plus `ras2025-face-straightening` in
    7 areas.
  - **`source-hdf-skipped`:** every run also reports it, even though `--source-hdf` was given.
    Check whether that is intended with explicit `--conceptual` input.
  - **Derivation failures:** deriving the conceptual mesh failed on all 7 eBFE/BLE models, before
    any resizing. Six failed with `ArcIntersection` and DMF2 with `DiscretizationCrossing`. The
    dense BLE breakline networks produce crossing arcs that the derivation does not repair
    (`fix_conceptual: false`). This is a gap in the RAS2025 derived path for production-size models.

## Inputs

[the corpus harness](../the corpus harness) lists, per geometry:

- the geometry text and HEC-RAS 7.0.1 geometry HDF, with SHA-256 of both;
- the HDF `File Version` and units;
- the text's `Program Version`;
- every 2D area with its real cell count and mean cell area;
- why the model was chosen, and its provenance.

It also lists the excluded models and the LWI slot. No model data is in the repository.

- **BaldEagleCrkMulti2D:** extracted with `RasExamples.extract_project` from
  `Example_Projects_7_0.zip`. All ten geometries with 2D areas are included (g01, g02, g03,
  g06 with 3 areas, g08, g09, g10, g11 with 2 areas, g12, g13). The shipped HDFs are HEC-RAS 6.2.0,
  so each geometry was recompiled with HEC-RAS 7.0.1 on a full copy (terrain included) by
  [`hec701_compile.py`](../the corpus harness). That script calls
  `GeomPreprocessor.run_geometry_preprocessor`. RAS Commander launches `Ras.exe`; no script here
  does. The compile left every geometry text unchanged (`geometry_unchanged_by_compile`).
- **eBFE/BLE models:** from a local evidence folder. They were copied to local disk
  and compiled terrain-less (text, plans, flows and project only), so `Ras.exe` meshed the
  stored text seeds.

  | Case | HUC8 | Real cells | Authored in | Why |
  |---|---|---|---|---|
  | LBSG_503 g04 | 12070205 | 122,457 | 6.30 | smallest organized eBFE 2D area available |
  | LBSG_501 g01 | 12070205 | 217,472 | 6.30 | 100k–300k range |
  | LBSG_505 g06 | 12070205 | 291,423 | 6.30 | 300k range |
  | LBSG_504 g05 | 12070205 | 403,801 | 6.10 | trusted-benchmark San Gabriel case |
  | DMF3 g01 | 12050004 | 440,086 | 6.10 | new; second new benchmark model (replaces DMF4) |
  | DMF2 g01 | 12050004 | 460,815 | 6.31 | new; different HUC and authoring; 460 road breaklines; benchmark model |
  | DMF4 g01 | 12050004 | 504,323 | 6.10 | new; top of the range; 1,616 breaklines, 3 empty |

  No organized eBFE area between 10k and 100k cells exists on the share; the BaldEagle
  geometries (974 to 87,039 cells) cover that range. DMF1 (981k) is above the requested range.
  The San Gabriel cases also record the 2026-11-21 HEC-RAS compile as a second reference
  (`alt_source_hdf`).
- **Existing corpus:** Muncie g02, Chippewa g01, Davis g02 (2 areas), Weise g08 (SI) and Cummins
  1.5M, read in place from the 2026-11-21 corpus.
- **Excluded:** two private production projects, Cummins as an eBFE
  pick (already covered), and AL03150201 (raw download, not organized).

### Adding LWI models

Six Louisiana Watershed Initiative geometries are in the `lwi` slot; see
[LWI models](#lwi-louisiana-watershed-initiative-models). To add another, append an entry to `LWI_CASES` in
[`build_expanded_manifest.py`](../the corpus harness) with `family: "lwi"`,
`label`, `geometry`, `source_hdf`, `provenance` and `why`, then rerun the script. Alternatively,
write the same records (with `areas` and `units_flag`, as the script produces them) to a JSON
list and pass `validate_expanded.py run ... --cases-extra <file>`. If the geometry HDF was not
written by HEC-RAS 7.0.1, compile a copy first:

```text
python -I the corpus harness <project dir> <NN> <copy dir> [--terrainless]
```

## Method

[the corpus harness](../the corpus harness) runs one `mesh --area`
call per check. `FAST_MESH_NETPOW32` points at `tools/netpow/netpow32.exe`.

1. **Stored seeds:** `--profile hec701-exact --seeds stored --hdf replace --source-hdf <7.0.1 HDF>`.
   The 15 tables of `chain.TABLES` are compared with the source HDF by bit pattern, and the
   manifest label, `official_equivalent` and `equivalence_reasons` are recorded.
2. **Generated seeds:** `--seeds generated`, repeated with `--repair` if that run is refused. The
   tables are compared with the source HDF, and the written seeds with the stored seeds.
   Mismatches are classified as follows:
   - **regression:** equal seeds but a different mesh;
   - **expected:** different seeds, in a text last saved by HEC-RAS before 7.0;
   - **investigate:** different seeds in a 7.0 text.
3. **Threads:** the stored, generated and `ras2025` runs are repeated with `FAST_MESH_THREADS=1`.
   The 15 tables and the written text must be byte-identical.
4. **`ras2025-exact`:** one `--profile ras2025-exact` run writes the derived
   `<geometry>.<area>.conceptual.json`. Every region `max_size` and arc `spacing` in it is scaled by
   `s / cell_size`. Here `s = 1.52 * sqrt(mean HEC cell area)` is the side of an equilateral
   triangle with the mean HEC cell's area, and the mean cell area is the perimeter area over the
   real cell count. The edited file is passed back with `--conceptual "<area>=<json>"`.
   - **Breakline coverage** is the share of each breakline's length inside the area that mesh faces
     trace. A face traces a breakline when both of its facepoints lie within
     `max(0.01, 0.001 s)` of it. It covers the interval between the two projections, at most 3x
     its length.
   - **Why the measure follows the line:** HEC-RAS snaps facepoints onto breaklines, and the faces
     between them chord around the line's bends. A distance buffer would therefore undercount
     HEC's own mesh (0.46 for BaldEagle g01 at 0.01 ft), while the along-line measure gives 0.998.
   - **Size limit:** areas above 600,000 cells are skipped, because the derivation run meshes at
     the default spacing first.

Reproduce:

```text
python -I the corpus harness the corpus harness
python -I the corpus harness run <ras-commander-fast-mesh.exe> the corpus harness <out>
python -I the corpus harness report <out>/results.json <report.md>
```

Raw results: [`corpus-expanded-2026-11-25.json`](corpus-expanded-2026-11-25.json).

## Per-area results

"OE" means `Official equivalent`. Wall times are in the JSON. They come from a host also running
HEC-RAS compiles, so they are not benchmarks.

Binary: `ras-commander-fast-mesh 0.1.0-rc.1 (36e8134e2a5ead3e2637bedb5569fbcf1bcd5dfc, hdf5)`. Helper: `FAST_MESH_NETPOW32` = `tools/netpow/netpow32.exe`.

| Case | Area | Real cells | Stored seeds: tables | Stored label | Generated seeds | Threads 1 = default (stored / generated / ras2025) | ras2025 cells (ratio to HEC) | ras2025 label | Breakline coverage ras2025 / HEC 7.0.1 |
|---|---|---|---|---|---|---|---|---|---|
| be_g01 | BaldEagleCr | 87,039 | 15/15 | OE: HEC-RAS 7.0.1 | expected: stored seeds saved by HEC-RAS 5.07, not RAS Mapper 7.0.1; tables 0/15; seeds 88272/87039; --repair | yes / yes / yes | 89,060 (1.023) | not OE: source-hdf-skipped, derived-7x-conceptual-input, ras2025-face-straightening | 1.0 / 0.9976 (1 lines) |
| be_g02 | BaldEagleCr | 28,449 | 15/15 | OE: HEC-RAS 7.0.1 | expected: stored seeds saved by HEC-RAS 6.00, not RAS Mapper 7.0.1; tables 0/15; seeds 28457/28449; --repair | yes / yes / yes | 29,538 (1.038) | not OE: source-hdf-skipped, derived-7x-conceptual-input, ras2025-face-straightening | 1.0 / 0.9641 (7 lines) |
| be_g03 | BaldEagleCr | 24,718 | 15/15 | OE: HEC-RAS 7.0.1 | expected: stored seeds saved by HEC-RAS 6.00, not RAS Mapper 7.0.1; tables 0/15; seeds 19008/24718; --repair | yes / yes / yes | 26,481 (1.071) | not OE: source-hdf-skipped, derived-7x-conceptual-input | 1.0 / 0.9724 (3 lines) |
| be_g06 | 193 | 974 | 15/15 | OE: HEC-RAS 7.0.1 | expected: stored seeds saved by HEC-RAS 5.07, not RAS Mapper 7.0.1; tables 0/15; seeds 977/974 | yes / yes / yes | 991 (1.017) | not OE: source-hdf-skipped, derived-7x-conceptual-input, ras2025-face-straightening | no breaklines |
| be_g06 | 194 | 1,191 | 15/15 | OE: HEC-RAS 7.0.1 | reproduces stored; tables 15/15; seeds 1191/1191 | yes / yes / yes | 1,216 (1.021) | not OE: source-hdf-skipped, derived-7x-conceptual-input | no breaklines |
| be_g06 | LockHaven | 1,955 | 15/15 | OE: HEC-RAS 7.0.1 | expected: stored seeds saved by HEC-RAS 5.07, not RAS Mapper 7.0.1; tables 0/15; seeds 1949/1955 | yes / yes / yes | 1,981 (1.013) | not OE: source-hdf-skipped, derived-7x-conceptual-input | no breaklines |
| be_g08 | BaldEagleCr | 14,206 | 15/15 | OE: HEC-RAS 7.0.1 | expected: stored seeds saved by HEC-RAS 5.03, not RAS Mapper 7.0.1; tables 0/15; seeds 14107/14206 | yes / yes / yes | 15,364 (1.082) | not OE: source-hdf-skipped, derived-7x-conceptual-input | 1.0 / 0.9857 (3 lines) |
| be_g09 | BaldEagleCr | 18,066 | 15/15 | OE: HEC-RAS 7.0.1 | expected: stored seeds saved by HEC-RAS 5.07, not RAS Mapper 7.0.1; tables 0/15; seeds 17915/18066 | yes / yes / yes | 18,169 (1.006) | not OE: source-hdf-skipped, derived-7x-conceptual-input, ras2025-face-straightening | 1.0 / 0.9824 (4 lines) |
| be_g10 | Upstream2D | 5,330 | 15/15 | OE: HEC-RAS 7.0.1 | reproduces stored; tables 15/15; seeds 5330/5330 | yes / yes / yes | 5,366 (1.007) | not OE: source-hdf-skipped, derived-7x-conceptual-input | no breaklines |
| be_g11 | BaldEagleCr | 3,359 | 15/15 | OE: HEC-RAS 7.0.1 | expected: stored seeds saved by HEC-RAS 5.03, not RAS Mapper 7.0.1; tables 0/15; seeds 3280/3359 | yes / yes / yes | 3,422 (1.019) | not OE: source-hdf-skipped, derived-7x-conceptual-input, ras2025-face-straightening | 0.9558 / 0.9804 (3 lines) |
| be_g11 | Upper 2D Area | 1,066 | 15/15 | OE: HEC-RAS 7.0.1 | expected: stored seeds saved by HEC-RAS 5.03, not RAS Mapper 7.0.1; tables 0/15; seeds 1067/1066 | yes / yes / yes | 1,065 (0.999) | not OE: source-hdf-skipped, derived-7x-conceptual-input | no breaklines |
| be_g12 | BaldEagleCr | 3,439 | 15/15 | OE: HEC-RAS 7.0.1 | expected: stored seeds saved by HEC-RAS 5.06, not RAS Mapper 7.0.1; tables 0/15; seeds 3310/3439 | yes / yes / yes | 3,470 (1.009) | not OE: source-hdf-skipped, derived-7x-conceptual-input, ras2025-face-straightening | no breaklines |
| be_g13 | BaldEagleCr | 14,364 | 15/15 | OE: HEC-RAS 7.0.1 | expected: stored seeds saved by HEC-RAS 5.07, not RAS Mapper 7.0.1; tables 0/15; seeds 14352/14364; --repair | yes / yes / yes | 15,688 (1.092) | not OE: source-hdf-skipped, derived-7x-conceptual-input, ras2025-face-straightening | 0.9972 / 0.9924 (4 lines) |
| sg503_g04 | 1207020503 | 122,457 | 13/15 (2026-11-21 HEC compile: 13/15; the two HEC compiles agree 15/15) | OE: HEC-RAS 7.0.1 | expected: stored seeds saved by HEC-RAS 6.30, not RAS Mapper 7.0.1; tables 0/15; seeds 86224/122457; --repair | yes / yes / - | derive failed (exit 2) | - | - |
| sg501_g01 | 1207020501 | 217,472 | 13/15 (2026-11-21 HEC compile: 15/15; the two HEC compiles agree 13/15) | OE: HEC-RAS 7.0.1 | expected: stored seeds saved by HEC-RAS 6.30, not RAS Mapper 7.0.1; tables 0/15; seeds 187677/217472; --repair | yes / yes / - | derive failed (exit 2) | - | - |
| sg505_g06 | 1207020505 | 291,423 | 15/15 (2026-11-21 HEC compile: 15/15; the two HEC compiles agree 15/15) | OE: HEC-RAS 7.0.1 | expected: stored seeds saved by HEC-RAS 6.30, not RAS Mapper 7.0.1; tables 0/15; seeds 235674/291423; --repair | yes / yes / - | derive failed (exit 2) | - | - |
| sg504_g05 | 1207020504 | 403,801 | 15/15 (2026-11-21 HEC compile: 15/15; the two HEC compiles agree 15/15) | OE: HEC-RAS 7.0.1 | expected: stored seeds saved by HEC-RAS 6.10, not RAS Mapper 7.0.1; tables 0/15; seeds 351077/403801; --repair | yes / yes / - | derive failed (exit 2) | - | - |
| dmf2_g01 | DMF2_Mesh | 460,815 | 15/15 | OE: HEC-RAS 7.0.1 | expected: stored seeds saved by HEC-RAS 6.31, not RAS Mapper 7.0.1; tables 0/15; seeds 461405/460815; --repair | yes / yes / - | derive failed (exit 2) | - | - |
| dmf4_g01 | DMF4_Mesh | 504,323 | exit 2 |  | refused; tables -; seeds None/None; --repair | n/a / - / - | derive failed (exit 2) | - | - |
| hec_muncie_g02 | 2D Interior Area | 5,391 | 15/15 | OE: HEC-RAS 7.0.1 | expected: stored seeds saved by HEC-RAS 5.04, not RAS Mapper 7.0.1; tables 0/15; seeds 5352/5391 | yes / yes / yes | 5,429 (1.007) | not OE: source-hdf-skipped, derived-7x-conceptual-input | 1.0 / 0.9502 (2 lines) |
| hec_chip_g01 | Perimeter 1 | 354 | 15/15 | OE: HEC-RAS 7.0.1 | expected: stored seeds saved by HEC-RAS 6.40, not RAS Mapper 7.0.1; tables 0/15; seeds 33/354 | yes / yes / yes | 356 (1.006) | not OE: source-hdf-skipped, derived-7x-conceptual-input | no breaklines |
| hec_davis_g02 | area2 | 2,705 | 15/15 | OE: HEC-RAS 7.0.1 | reproduces stored; tables 15/15; seeds 2705/2705 | yes / yes / yes | 2,749 (1.016) | not OE: source-hdf-skipped, derived-7x-conceptual-input | no breaklines |
| hec_davis_g02 | DS Channel | 11 | 15/15 | OE: HEC-RAS 7.0.1 | expected: stored seeds saved by HEC-RAS 6.70, not RAS Mapper 7.0.1; tables 1/15; seeds 9/11 | yes / yes / yes | 20 (1.818) | not OE: source-hdf-skipped, derived-7x-conceptual-input | no breaklines |
| hec_weise_g08 | 2DArea | 2,702 | 15/15 | OE: HEC-RAS 7.0.1 | expected: stored seeds saved by HEC-RAS 6.31, not RAS Mapper 7.0.1; tables 1/15; seeds 2700/2702 | yes / yes / yes | 2,720 (1.007) | not OE: source-hdf-skipped, derived-7x-conceptual-input | no breaklines |
| cummins1m_text | Cummins2D | 1,511,766 | 15/15 | OE: HEC-RAS 7.0.1 | reproduces stored; tables 15/15; seeds 1511766/1511766; --repair | yes / yes / - | skipped | real cells 1511766 > 600000 | - |
| dmf3_g01 | DMF_3 | 440,086 | 15/15 | OE: HEC-RAS 7.0.1 | refused; tables -; seeds None/None; --repair | yes / - / - | derive failed (exit 2) | - | - |

## Failures and items to investigate

- **sg503_g04 / 1207020503**: stored-seed tables or label. Detail: `{'Faces Perimeter Info': '20370 rows differ', 'Faces Perimeter Values': 'shape (12454, 2) vs (12453, 2)'}`

  ```text
  <local evidence folder> mesh <local evidence folder> --profile hec701-exact --source-hdf <local evidence folder> --area 1207020503 --hdf replace --us --out-geom <local evidence folder> --out-hdf <local evidence folder> --manifest <local evidence folder> --seeds stored
  ```

- **sg503_g04 / 1207020503**: ras2025-exact: deriving the conceptual mesh from the 7.x geometry failed. Detail: `error: area "1207020503" meshing: derived conceptual mesh: ArcIntersection { arc_a: 256, arc_b: 452 }`

  ```text
  <local evidence folder> mesh <local evidence folder> --profile ras2025-exact --source-hdf <local evidence folder> --area 1207020503 --hdf replace --us --out-geom <local evidence folder> --out-hdf <local evidence folder> --manifest <local evidence folder>
  ```

- **sg501_g01 / 1207020501**: stored-seed tables: the two HEC-RAS 7.0.1 compiles of this text disagree (13/15, {'Faces Perimeter Info': '609 rows differ', 'Faces Perimeter Values': '56 rows differ'}); fast-mesh matches the 2026-11-21 compile 15/15. Detail: `{'Faces Perimeter Info': '609 rows differ', 'Faces Perimeter Values': '56 rows differ'}`

  ```text
  <local evidence folder> mesh <local evidence folder> --profile hec701-exact --source-hdf <local evidence folder> --area 1207020501 --hdf replace --us --out-geom <local evidence folder> --out-hdf <local evidence folder> --manifest <local evidence folder> --seeds stored
  ```

- **sg501_g01 / 1207020501**: ras2025-exact: deriving the conceptual mesh from the 7.x geometry failed. Detail: `error: area "1207020501" meshing: derived conceptual mesh: ArcIntersection { arc_a: 2341, arc_b: 3199 }`

  ```text
  <local evidence folder> mesh <local evidence folder> --profile ras2025-exact --source-hdf <local evidence folder> --area 1207020501 --hdf replace --us --out-geom <local evidence folder> --out-hdf <local evidence folder> --manifest <local evidence folder>
  ```

- **sg505_g06 / 1207020505**: ras2025-exact: deriving the conceptual mesh from the 7.x geometry failed. Detail: `error: area "1207020505" meshing: derived conceptual mesh: ArcIntersection { arc_a: 5964, arc_b: 5971 }`

  ```text
  <local evidence folder> mesh <local evidence folder> --profile ras2025-exact --source-hdf <local evidence folder> --area 1207020505 --hdf replace --us --out-geom <local evidence folder> --out-hdf <local evidence folder> --manifest <local evidence folder>
  ```

- **sg504_g05 / 1207020504**: ras2025-exact: deriving the conceptual mesh from the 7.x geometry failed. Detail: `error: area "1207020504" meshing: derived conceptual mesh: ArcIntersection { arc_a: 5960, arc_b: 15419 }`

  ```text
  <local evidence folder> mesh <local evidence folder> --profile ras2025-exact --source-hdf <local evidence folder> --area 1207020504 --hdf replace --us --out-geom <local evidence folder> --out-hdf <local evidence folder> --manifest <local evidence folder>
  ```

- **dmf2_g01 / DMF2_Mesh**: ras2025-exact: deriving the conceptual mesh from the 7.x geometry failed. Detail: `error: area "DMF2_Mesh" meshing: DiscretizationCrossing { arc_a: 472, arc_b: 762 }`

  ```text
  <local evidence folder> mesh <local evidence folder> --profile ras2025-exact --source-hdf <local evidence folder> --area DMF2_Mesh --hdf replace --us --out-geom <local evidence folder> --out-hdf <local evidence folder> --manifest <local evidence folder>
  ```

- **dmf4_g01 / DMF4_Mesh**: stored-seed tables or label. Detail: `error: usage: --profile hec701-exact requires complete source geometry HDF features; skipped Geometry/2D Flow Area Break Lines/Polyline Points row 1204 (Road 162): fewer than 2 distinct feature vertices; Geometry/2D Flow Area Break Lines/Polyline Points row 1205 (Road 163): fewer than 2 distinct feature vertices; Geometry/2D Flow Area Break Lines/Polyline Points row 1206 (Road 164): fewer than 2 d`

  ```text
  <local evidence folder> mesh <local evidence folder> --profile hec701-exact --source-hdf <local evidence folder> --area DMF4_Mesh --hdf replace --us --out-geom <local evidence folder> --out-hdf <local evidence folder> --manifest <local evidence folder> --seeds stored
  ```

- **dmf4_g01 / DMF4_Mesh**: generated seeds: refused. Detail: `error: usage: --profile hec701-exact requires complete source geometry HDF features; skipped Geometry/2D Flow Area Break Lines/Polyline Points row 1204 (Road 162): fewer than 2 distinct feature vertices; Geometry/2D Flow Area Break Lines/Polyline Points row 1205 (Road 163): fewer than 2 distinct feature vertices; Geometry/2D Flow Area Break Lines/Polyline Points row 1206 (Road 164): fewer than 2 d`

  ```text
  <local evidence folder> mesh <local evidence folder> --profile hec701-exact --source-hdf <local evidence folder> --area DMF4_Mesh --hdf replace --us --out-geom <local evidence folder> --out-hdf <local evidence folder> --manifest <local evidence folder> --seeds generated --repair
  ```

- **dmf4_g01 / DMF4_Mesh**: ras2025-exact: deriving the conceptual mesh from the 7.x geometry failed. Detail: `error: usage: --profile ras2025-exact requires complete source geometry HDF features; skipped Geometry/2D Flow Area Break Lines/Polyline Points row 1204 (Road 162): fewer than 2 distinct feature vertices; Geometry/2D Flow Area Break Lines/Polyline Points row 1205 (Road 163): fewer than 2 distinct feature vertices; Geometry/2D Flow Area Break Lines/Polyline Points row 1206 (Road 164): fewer than 2 `

  ```text
  <local evidence folder> mesh <local evidence folder> --profile ras2025-exact --source-hdf <local evidence folder> --area DMF4_Mesh --hdf replace --us --out-geom <local evidence folder> --out-hdf <local evidence folder> --manifest <local evidence folder>
  ```

- **dmf3_g01 / DMF_3**: generated seeds: refused. Detail: `error: validation failed, nothing written (pass --force to write anyway): "DMF_3": face_crossing x16, non_positive_area x4, too_many_sides x1`

  ```text
  <local evidence folder> mesh <local evidence folder> --profile hec701-exact --source-hdf <local evidence folder> --area DMF_3 --hdf replace --us --out-geom <local evidence folder> --out-hdf <local evidence folder> --manifest <local evidence folder> --seeds generated --repair
  ```

- **dmf3_g01 / DMF_3**: ras2025-exact: deriving the conceptual mesh from the 7.x geometry failed. Detail: `error: area "DMF_3" meshing: derived conceptual mesh: ArcIntersection { arc_a: 428, arc_b: 975 }`

  ```text
  <local evidence folder> mesh <local evidence folder> --profile ras2025-exact --source-hdf <local evidence folder> --area DMF_3 --hdf replace --us --out-geom <local evidence folder> --out-hdf <local evidence folder> --manifest <local evidence folder>
  ```

## LWI (Louisiana Watershed Initiative) models

Added 2026-11-25 with the same binary, helper and harness as above
(`validate_expanded.py run ... --labels <lwi labels>`). Raw results:
[`corpus-expanded-lwi-2026-11-25.json`](corpus-expanded-lwi-2026-11-25.json). Wall times are in
the JSON. The host was running other builds, so they are not benchmarks.

### Selection and inputs

All models are consultant transmittals on the read-only LWI-archive USB (`L:\USB_Archive`).
Every transmittal geometry HDF in the archive was written by HEC-RAS 6.3.1 to 6.6; none is 7.x.

- **Copying:** one model at a time, only the inputs needed to compile one geometry were copied:
  the project file, the geometry text and HDF, and the plan and flow text, to
  a local evidence folder. DSS, results, restart, terrain and 1D binary files were not copied.
- **Packaged text files:** some archive folders keep their text files in a `<folder>.lwi.zip`
  package beside the loose HDFs (see `_PACKAGED.txt` there). Lower Calcasieu's text came from
  `LC_FinalSubmittal.lwi.zip`. For Mermentau, the `ME_A14E` folder has only HDFs loose, so the
  sibling `ME_BACH_011_UG` copy of the same geometry was used.
- **Compile:** each copy was compiled terrain-less with HEC-RAS 7.0.1 through
  [`hec701_compile.py`](../the corpus harness), which calls
  `GeomPreprocessor.run_geometry_preprocessor`. RAS Commander launches `Ras.exe`; no script here
  does. The terms of use were already accepted before and after the compile.
- **Compile status:** every compile reports `success: false` with "Cannot recompute 2D property
  tables - No terrain is associated with this geometry". That is expected for a terrain-less copy,
  and the eBFE compiles above report the same. The mesh tables are written, and the real cell count
  of every compiled area equals the transmittal HDF's. The compile left every geometry text unchanged.
- **Manifest:** [`expanded_cases.json`](../the corpus harness) `lwi.cases`
  records, per geometry, the archive path, region and consultant, and why it was chosen. It also
  records the SHA-256 of the geometry text, the 7.0.1 HDF and the transmittal HDF, plus the
  transmittal's `File Version` and cell counts. The table below gives the first 8 hex digits.

| Label | Region, consultant | Model (archive folder) | Transmittal HDF | 2D areas, real cells | Why | SHA-256 text / 7.0.1 HDF / transmittal HDF |
|---|---|---|---|---|---|---|
| lwi_r1_lr_g05 | 1, AtkinsRealis | Lower Red `Lower_Red.g05` (`Region 1\Lower_Red\...\RAS_6.4.1\CALIBRATED\Lower_Red`) | 6.4.1 | Lower_Red 1,047,615 | largest single LWI 2D area found; 12,212 breaklines; the >1M case | b7de7e1b / b4b3ff96 / 42bae70b |
| lwi_r2_bw_g01 | 2, Freese and Nichols | Bayou Bartholomew A14E `BW.g01` (`Region 2\Bayou Bartholomew\...\RAS 631 - A14E`) | 6.3.1 | ByBarthN 149,001; ByBarthS 172,329; ByBarthN_3 1,576; ByBarthN_2 1,221; ByBarthS_2 632 | five areas in one geometry, coupled to 1D reaches; the small end | 24f0b090 / ea486411 / 179dabfa |
| lwi_r4_lc_g01 | 4, Fenstermaker | Lower Calcasieu historical `LC_LowerCalcasieu.g01` (`Region 4\LC_FinalSubmittal\RAS_Historical`) | 6.4.1 | LCalcRi 132,178 | small single pure-2D area; 1,425 breaklines | 40d2967c / ae9821e4 / 4aa81196 |
| lwi_r5_me_g01 | 5, HDR | Mermentau design storm `Mermentau_DS.g01` (`Region 5\...\DesignStorm\ME_BACH_011_UG`) | 6.5 | Mermenta 307,151 | 300k range; 2,184 breaklines; mixed 1D/2D | a9b104c1 / 01384af4 / fb42e6ea |
| lwi_r6_wc_g04 | 6, Michael Baker | West Louisiana Coastal `WC.g04` (`Region 6\WCLC_Design_Storm_20250628\WC_RAS`) | 6.6 | WC 458,630 (transmittal) | newest transmittal (6.6); large coastal mesh | fde8eb6f / a83fef77 / 97389316 |
| lwi_r6_ec_g03 | 6, Michael Baker | East Louisiana Coastal `EC_ELouisianaCoastal.g03` (`Region 6\ELC_Design_Storm_20250628\Model\EC_RAS`) | 6.5 | EC_0101 52,900 (transmittal) | small Region 6 replacement for WC | f1f9780f / a31b9d2a / 92a70375 |

**Not selected:**

- Bayou Pierre g01: two areas of 511k and 733k, both under 1M.
- Regions 3 (WSP) and 7 (Dewberry), for example Bayou Macon at 102k and Tickfaw TI2D at 287k.
- Lower Grand: same consultant and HEC-RAS version as West Louisiana Coastal.

These are listed in `excluded`. Private production projects are not in this corpus.

### Per-area results

| Case | Area | Real cells | Stored seeds: tables | Stored label | Generated seeds | Threads 1 = default (stored / generated / ras2025) | ras2025 cells (ratio to HEC) | ras2025 label | Breakline coverage ras2025 / HEC 7.0.1 |
|---|---|---|---|---|---|---|---|---|---|
| lwi_r4_lc_g01 | LCalcRi | 132,178 | 15/15 | OE: HEC-RAS 7.0.1 | expected: stored seeds saved by HEC-RAS 6.41, not RAS Mapper 7.0.1; tables 0/15; seeds 110946/132178; --repair | yes / yes / - | derive failed (exit 2) | - | - |
| lwi_r2_bw_g01 | ByBarthN | 149,001 | 15/15 | OE: HEC-RAS 7.0.1 | expected: stored seeds saved by HEC-RAS 6.31, not RAS Mapper 7.0.1; tables 4/15; seeds 149001/149001 | yes / yes / yes | 149,801 (1.005) | not OE: source-hdf-skipped, derived-7x-conceptual-input, ras2025-face-straightening | 0.6212 / 0.6083 (184 lines) |
| lwi_r2_bw_g01 | ByBarthN_2 | 1,221 | 15/15 | OE: HEC-RAS 7.0.1 | expected: stored seeds saved by HEC-RAS 6.31, not RAS Mapper 7.0.1; tables 13/15; seeds 1221/1221 | yes / yes / - | exit 2 | - | - |
| lwi_r2_bw_g01 | ByBarthN_3 | 1,576 | 15/15 | OE: HEC-RAS 7.0.1 | expected: stored seeds saved by HEC-RAS 6.31, not RAS Mapper 7.0.1; tables 13/15; seeds 1576/1576 | yes / yes / yes | 1,600 (1.015) | not OE: source-hdf-skipped, derived-7x-conceptual-input | 0.3469 / 0.3404 (18 lines) |
| lwi_r2_bw_g01 | ByBarthS | 172,329 | 15/15 | OE: HEC-RAS 7.0.1 | expected: stored seeds saved by HEC-RAS 6.31, not RAS Mapper 7.0.1; tables 1/15; seeds 172329/172329 | yes / yes / - | derive failed (exit 2) | - | - |
| lwi_r2_bw_g01 | ByBarthS_2 | 632 | 15/15 | OE: HEC-RAS 7.0.1 | expected: stored seeds saved by HEC-RAS 6.31, not RAS Mapper 7.0.1; tables 13/15; seeds 632/632 | yes / yes / yes | 648 (1.025) | not OE: source-hdf-skipped, derived-7x-conceptual-input | 0.1847 / 0.0958 (6 lines) |
| lwi_r5_me_g01 | Mermenta | 307,151 | exit 2 |  | refused; tables -; seeds None/None; --repair | n/a / - / - | derive failed (exit 2) | - | - |
| lwi_r1_lr_g05 | Lower_Red | 1,047,615 | exit 2 |  | expected: stored seeds saved by HEC-RAS 6.41, not RAS Mapper 7.0.1; tables 0/15; seeds 4195062/1047615; --repair | n/a / yes / - | skipped | real cells 1047615 > 600000 | - |
| lwi_r6_wc_g04 | WC | 458,630 (transmittal) | blocked: no 7.0.1 reference | - | - | - | - | - | - |
| lwi_r6_ec_g03 | EC_0101 | 52,900 (transmittal) | blocked: no 7.0.1 reference | - | - | - | - | - | - |

**Summary:**

- **Stored seeds, `hec701-exact`: 6 of 8 referenced areas are 15 / 15** and labelled
  `Official equivalent: HEC-RAS 7.0.1`. These are Lower Calcasieu and all five Bayou Bartholomew
  areas, 632 to 172k cells, in a geometry with 1D reaches. Mermentau and Lower Red are refused;
  see the [defects](#new-defects-and-gaps-described-not-fixed).
- **Generated seeds: no regression.**
  - Every run that wrote a mesh is `expected`: the stored seeds were saved by HEC-RAS 6.31 or
    6.41, not by RAS Mapper 7.0.1.
  - **Bayou Bartholomew:** the generated seeds equal the stored seeds to within 1.1e-8 ft. That is
    one or two units in the last place of the state-plane coordinates. The tables still match only
    1 / 15 in ByBarthS and 4 / 15 in ByBarthN, and 13 / 15 in the three small areas, where only
    coordinates differ.
  - **Round trip:** the generated mesh is self-consistent. On ByBarthS_2, meshing fast-mesh's own
    written text with `--seeds stored` reproduces its generated HDF 15 / 15. The remaining difference
    against HEC is the last-bit seed difference. Likely cause, not verified here: in the large areas
    those last-bit shifts change how near-cocircular seeds triangulate.
  - **Lower Red:** 4,195,062 generated seeds against 1,047,615 stored, after `--repair` (3,428
    `too_many_sides`, then midpoint fixes). The text spacing is 100 ft, which over the area's
    40.2e9 ft² implies about 4.0M cells. The transmitted seeds average 38,339 ft² per cell (about
    196 ft), so they were not generated at this spacing.
  - **Lower Calcasieu:** 110,946 generated against 132,178 stored, after `--repair`.
- **One thread equals the default thread count in every run that wrote output:** 6 stored, 7
  generated and 3 `ras2025` runs.
- **`ras2025-exact`:** it ran on 3 of the 7 areas under the size limit. Lower Red, at 1.05M cells,
  is above the 600k limit.
  - **Cell count:** 1.005 to 1.025 times HEC's.
  - **Breakline coverage:** at or above HEC 7.0.1's own mesh by the same measure (0.62 / 0.61,
    0.35 / 0.34, 0.18 / 0.10). Both meshers score low on these areas. Check whether that comes from
    the measure (for example, breaklines along the area edge) before reading it as missing
    enforcement.
  - **Failures:** deriving the conceptual mesh failed in Lower Calcasieu (`ArcIntersection`) and
    ByBarthS (`DiscretizationCrossing`), the same gap as the eBFE/BLE models above. ByBarthN_2's
    matched run failed with `DiscretizationCrossing`. Mermentau cannot be derived (defect 3).

### Failures with reproduction commands

Binary a local evidence folder, inputs under
a local evidence folder. Replace `<out>` with an empty folder.

- **lwi_r5_me_g01 / Mermenta, stored seeds:** `CellAreaTotal { cell: Some(11105) }` (defect 1).

  ```text
  ras-commander-fast-mesh.exe mesh <local evidence folder> --profile hec701-exact --source-hdf <local evidence folder> --area Mermenta --hdf replace --us --seeds stored --out-geom <out>\Mermentau_DS.g01 --out-hdf <out>\Mermentau_DS.g01.hdf --manifest <out>\manifest.json
  ```

- **lwi_r5_me_g01 / Mermenta, generated seeds and ras2025 derivation:** `no positive Spacing dx`
  (gap 3). Same command with `--seeds generated --repair`, or with `--profile ras2025-exact` and no
  `--seeds`.
- **lwi_r1_lr_g05 / Lower_Red, stored seeds:** `validation failed ... "Lower_Red": face_crossing x2`
  (defect 2).

  ```text
  ras-commander-fast-mesh.exe mesh <local evidence folder> --profile hec701-exact --source-hdf <local evidence folder> --area Lower_Red --hdf replace --us --seeds stored --out-geom <out>\Lower_Red.g05 --out-hdf <out>\Lower_Red.g05.hdf --manifest <out>\manifest.json
  ```

- **lwi_r4_lc_g01 / LCalcRi, ras2025 derivation:** `ArcIntersection { arc_a: 1236, arc_b: 1583 }`.

  ```text
  ras-commander-fast-mesh.exe mesh <local evidence folder> --profile ras2025-exact --source-hdf <local evidence folder> --area LCalcRi --hdf replace --us --out-geom <out>\LC_LowerCalcasieu.g01 --out-hdf <out>\LC_LowerCalcasieu.g01.hdf --manifest <out>\manifest.json
  ```

- **lwi_r2_bw_g01 / ByBarthS, ras2025 derivation:** `DiscretizationCrossing { arc_a: 93, arc_b: 198 }`.

  ```text
  ras-commander-fast-mesh.exe mesh <local evidence folder> --profile ras2025-exact --source-hdf <local evidence folder> --area ByBarthS --hdf replace --us --out-geom <out>\BW.g01 --out-hdf <out>\BW.g01.hdf --manifest <out>\manifest.json
  ```

- **lwi_r2_bw_g01 / ByBarthN_2, ras2025 on the matched conceptual mesh:**
  `DiscretizationCrossing { arc_a: 1, arc_b: 3 }`. First run the derivation command above with
  `--area ByBarthN_2`. Scale the written `*.conceptual.json` as `validate_expanded.py` does, then
  pass it back with `--conceptual ByBarthN_2=<matched json>`.

### Follow-up fixes

Four PRs against `main` address the defects below (one each, each with a regression test). Runs on
a scratch build of the four together, `--profile hec701-exact --seeds stored --hdf replace --us`,
inputs copied from the archive to a local evidence folder, references recompiled by HEC-RAS
7.0.1 through RAS Commander (`hec701_compile.py --terrainless`):

| Case | Area | Source HDF | Tables vs HEC-RAS 7.0.1 | Label | PR |
|---|---|---|---|---|---|
| lwi_r5_me_g01 | Mermenta | as delivered (6.5) | **15/15** | OE: HEC-RAS 7.0.1 | #132, #134 |
| lwi_r5_me_g01 | Mermenta | 7.0.1 recompile | **15/15** | OE: HEC-RAS 7.0.1 | #132 |
| lwi_r1_lr_g05 | Lower_Red | as delivered (6.4.1) | 11/15 (each of 3 HEC compiles) | OE: HEC-RAS 7.0.1, `face_crossing` x2 accepted | #133, #134 |
| lwi_r1_lr_g05 | Lower_Red | 7.0.1 recompile | 11/15; identical to the 6.4.1 run | OE: HEC-RAS 7.0.1, `face_crossing` x2 accepted | #133 |
| lwi_r4_lc_g01 | LCalcRi | as delivered (6.4.1) | **15/15** | OE: HEC-RAS 7.0.1 | #134 |
| lwi_r2_bw_g01 | all 5 areas | as delivered (6.3.1) | **15/15** each | OE: HEC-RAS 7.0.1 | #134 |
| lwi_r6_wc_g04 | WC | as delivered (6.6, XYZ region points) | no reference | refused (`too_many_sides`), as HEC-RAS 7.0.1 refuses it; all 457 refinement regions read | #134 |

- **Mermentau (defect 1, #132).** At cell 11105 a Voronoi edge leaves the area, comes back in
  through a perimeter notch and leaves again. HEC-RAS 7.0.1 ends the face at its first perimeter
  crossing; fast-mesh kept both inside pieces. Under the HEC pipeline an edge with an odd number
  (3 or more) of crossings now keeps only the crossing nearest its inside end. A synthetic notch
  meshed by `Ras.exe` 7.0.1 is pinned in `tests/legacy_reentry.rs`.
- **Lower Red (defect 2, #133).** The two crossings are in HEC's own mesh: face 1876703 crosses
  faces 1876425 and 1876734 in `Lower_Red.g05.hdf`. `hec701-exact` now keeps `face_crossing` as
  a warning, listed under the manifest's `validation.accepted` with its rule
  ([profiles.md](profiles.md#validation-findings-hec-ras-701-accepts)); other profiles still
  refuse it. The 11 / 15 residual is precise (known gap L701-21, #129):
  - **HEC-RAS is not reproducible here.** Three 7.0.1 compiles of the same text agree on 13 tables
    and differ from each other in `Faces Perimeter Info` and `Values` (435,895, 435,890 and
    435,895 rows on different faces; this page's first compile had 435,894).
  - **One facepoint** (344306): HEC's position is fast-mesh's projected onto the SA/2D connection
    `ByBarbueT2_2.0RR` (to 1 ULP). That line runs parallel to breakline `ByBarbue_BL1.0(10)`,
    1.42e-5 ft away, and starts 3e-5 ft from the facepoint. Its 4 faces' normals follow.
  - **Line points at 9 facepoints where three or more breaklines meet.** At 3, HEC's compiles
    disagree and fast-mesh matches one of them; at 6, all three agree and fast-mesh differs.
- **Source HDF versions (defect 4, #134).** `HEC-RAS 6.3.1 September 2022`, `6.4.1 June 2023`
  and `6.5 February 2024` qualify: every dataset the reader uses has the 7.0.1 layout (see
  [profiles.md](profiles.md)). The 6.6 refinement-region `Polygon Points` third column is Z
  (`Column` attribute X, Y, Z; NaN or 0) and is not read.
- **No spacing (defect 3, #135).** `--seeds generated` now stops with a typed error that says
  RAS Mapper cannot generate seeds without a spacing either and points to `--seeds stored`. The
  RAS2025 derivation infers the cell size as `sqrt(area / stored seeds)` (Mermentau: 307,151 seeds)
  and records it in `derivation.approximations`. It then stops on 12 self-crossing breaklines
  (`ArcSelfIntersection`), known gap FC-18 (#128). With #127 merged as well, Fix Conceptual Mesh splits
  those arcs and the derivation meshes 933,069 cells (v0.1.0 re-qualification); FC-18 now tracks the
  unchecked comparison with RAS2025.

### New defects and gaps (as found; see Follow-up fixes)

1. **Fixed in #132. Mermentau: `hec701-exact` stored-seed meshing fails with `CellAreaTotal { cell: Some(11105) }`.**
   HEC-RAS 7.0.1 meshes the same 307,151 stored seeds, and its cell 11105 is an ordinary 6-sided
   cell of 251,933 ft². The smallest HEC cell in the area is 659 ft², and no HEC cell has a zero
   or negative area. fast-mesh's mesh of these seeds therefore departs from HEC's before the
   cell-area check.
2. **Fixed in #133; residual L701-21. Lower Red: `hec701-exact` refuses a mesh HEC-RAS 7.0.1 writes, with `face_crossing` x2.**
   - HEC-RAS 7.0.1 meshes the 1,047,615 stored seeds.
   - Without `--profile` and with `--force` (the exact profile does not accept `--force`),
     fast-mesh writes 1,047,615 cells and 2,639,530 faces, labelled
     `validation-override, mesh-validation-failed`.
   - That mesh is identical to HEC's in 11 of 15 tables. Every cell, face and facepoint index table
     matches. One `FacePoints Coordinate` row and 4 `Faces NormalUnitVector and Length` rows differ.
     `Faces Perimeter Values` has 435,897 rows to HEC's 435,894, so `Faces Perimeter Info` is
     offset from there on.
   - Two defects to fix:
     - The exact-profile validator rejects two face crossings that are in HEC-RAS 7.0.1's own
       output.
     - One facepoint and its face perimeter points differ. This resembles the LBSG_503 line-point
       residual.
3. **Fixed in #135; then FC-18. Mermentau: generated seeds and the RAS2025 derivation need a positive `Spacing dx`.**
   - The area's seeds were imported: `Storage Area Point Generation Data=0,0,0,0`, `Spacing dx` 0.
     So `--seeds generated` and the `ras2025-exact` derivation both stop with
     `no positive Spacing dx`.
   - Generated seeds do not apply here, because there is no spacing to regenerate from.
   - The derivation could instead size its regions from the mean cell, as `validate_expanded.py`
     already does for the matched run. This is a gap, not a regression.
4. **Fixed in #134. `--profile hec701-exact` rejects as-delivered LWI geometry HDFs as `--source-hdf`.**
   - For HEC-RAS 6.5 (Mermentau, East Louisiana Coastal), the error is
     `the exact profile does not support "HEC-RAS 6.5 February 2024"`. The supported list includes
     `HEC-RAS 6.4 June 2023` and `HEC-RAS 6.6 September 2024`. It has neither
     `HEC-RAS 6.4.1 June 2023` nor `HEC-RAS 6.3.1 September 2022`, the versions of the other LWI
     transmittals.
   - West Louisiana Coastal's 6.6 HDF is refused with
     `Geometry/2D Flow Area Refinement Regions/Polygon Points: shape [154987, 3], expected [n, 2]`,
     so a third column in that dataset is not read.
   - The checks above use the 7.0.1 recompiles and are unaffected. But LWI transmittals cannot be
     meshed exactly from the HDF as delivered.

Harness fix made with this addition: `validate_expanded.py run` now saves `results.json` when a
case is blocked. Before, a blocked case was recorded only if a later area ran.

### Blocked: Region 6 models HEC-RAS 7.0.1 cannot mesh

West Louisiana Coastal (`WC.g04`, HEC-RAS 6.6 text and HDF, 458,630 cells) and East Louisiana
Coastal (`EC_ELouisianaCoastal.g03`, HEC-RAS 6.5, 52,900 cells) have no HEC-RAS 7.0.1 reference.

- **HEC-RAS:** the 7.0.1 compile reports "Error generating Mesh. Please review mesh for errors."
  for each and writes the 2D area features without mesh tables. Both are Michael Baker coastal
  models.
- **fast-mesh agrees:** given only the text, it refuses the stored seeds, with `face_crossing` x9
  and `too_many_sides` x1 for WC and `too_many_sides` x3 for EC_0101. EC_0101 is also refused with
  generated seeds (`too_many_sides` x113).
- **Not completed:** a WC `--seeds generated --repair` probe was still running after 30 minutes
  and was stopped.

The refusals agree with HEC-RAS 7.0.1, so they are not fast-mesh defects. The 6.5 and 6.6 meshes in
the transmittals could be a reference only for a 6.x profile.

### Reproduce

```text
python -I the corpus harness <copy of the transmittal folder> <NN> <local evidence folder> --terrainless
python -I the corpus harness the corpus harness --lwi-only
python -I the corpus harness run <ras-commander-fast-mesh.exe> the corpus harness <out> --labels lwi_r1_lr_g05,lwi_r2_bw_g01,lwi_r4_lc_g01,lwi_r5_me_g01,lwi_r6_wc_g04,lwi_r6_ec_g03
python -I the corpus harness report <out>/results.json <report.md>
```

The copied models were deleted from a local evidence folder after the run, and those of the follow-up fixes from a local evidence folder. Rebuild them from the
archive paths in the manifest. Nothing under `L:` was modified.
