# End-to-end acceptance: `mesh` → HEC-RAS 7.0.1

Status 2026-11-21, updated after merging legacy_701 v2 (#8). This page covers:
- the `mesh` command, which writes a meshed project copy without HEC-RAS;
- its acceptance on public HEC example projects. HEC-RAS 7.0.1 was launched only through RAS Commander.

## The `mesh` command

```text
cargo build --release --features hdf5
ras-commander-fast-mesh mesh <project.g##> --out-dir <new project dir>        # mesh a project copy
ras-commander-fast-mesh mesh <project.g##> --out-geom <x.g##> [--out-hdf <x.g##.hdf>]
ras-commander-fast-mesh mesh <project.g##> --dry-run                           # mesh + validate only
    [--area <name>]... [--mode legacy_701|face_centric] [--conceptual [<area>=]<input.json>]...
    [--seeds generated|stored] [--seed-rules ras701|v6fit] [--no-enforce-breaklines]
    [--source-hdf <g##.hdf>] [--hdf auto|replace|standalone] [--si|--us] [--lock|--no-lock] [--force]
    [--overwrite] [--repair ...]
```

`--repair` (opt-in, `legacy_701`) is specified in [mesh-repair](mesh-repair.md).

Code: `src/pipeline/` (`mod.rs` meshing and manifest, `lines.rs` enforced lines, `text.rs`
geometry-text edits, `write.rs` staged writing, `fsx.rs` file handling, `cli.rs`).

### What it does

1. **Read.**
   - `legacy_701` reads the perimeter, the stored seeds, the
     `Storage Area Point Generation Data=` spacing, `2D Face Min Length Ratio=`, the breaklines
     and their spacing keys from the `.g##` text.
   - HEC-RAS 7.x stores refinement regions and lateral and inline structure centerlines only
     in the geometry HDF. Lateral-weir centerlines are often derived from the river stationing,
     so the text does not hold them. These lines are read from the source `.g##.hdf`
     (`pipeline::lines`). SA/2D connection centerlines are also in the text
     (`Connection Line=`).
   - When the source HDF's breaklines are the text's (same names, points within 1e-4), its rows
     are used, which keeps their part tables. Otherwise the text breaklines are enforced, with
     a warning. SA/2D connections follow the same rule
     ([Profiles](profiles.md) lists the cases).
   - `face_centric` reads the area's conceptual-mesh JSON as well as the text.
   - Neither mode needs HDF5 to mesh and validate, so `--dry-run` works in the default build.
     Without a readable source HDF, which includes the default build, the breaklines and SA/2D
     connections of the text are enforced, but no lateral structures, and generated seeds do not
     follow refinement regions. The manifest and stderr then carry a warning that says what
     applies to the run ([cold builds](profiles.md#cold-builds-without-a-source-geometry-hdf)).
   - The source `.g##.hdf` is also the base of replace mode and of the consistency checks
     recorded in the manifest.
2. **Mesh** each selected 2D area. By default this is every area with `Storage Area Is2D=-1`.
   - `legacy_701` uses either generated seeds (the default) or the stored text seeds
     (`--seeds stored`).
     - Generated seeds come from `legacy::seeds::generate_seeds` with RAS Mapper 7.0.1's rules.
       `--seed-rules v6fit` selects the rules fitted to HEC-RAS 6.x seeds. Seed generation sees
       the HDF breakline parts and the refinement regions.
     - The mesh is built by `legacy::generate_with_lines` with `LegacyOptions::from_settings`.
       Its enforced lines are RAS Mapper's merged polyline: every breakline part, then every
       refinement-region boundary, then every structure centerline touching the area. They are
       built with `legacy::compare::enforced_lines`, exactly as `legacy-compare` builds them.
       A feature touches the area by the reference exporter's rule.
     - Enforcement follows the [legacy_701 v2](legacy-mesher.md) rules. It is on by default for
       stored and generated seeds; `--no-enforce-breaklines` turns it off.
   - `face_centric`: `face_centric::generate` on the area's conceptual-mesh JSON. The area's
     perimeter becomes the mesh boundary, which must be one closed loop; holes and multi-part
     areas are refused as unsupported.
   - Seeds and centers are rounded to the 16-character text field before meshing, or before
     writing for `face_centric`. The text seeds, HDF `Cell Points` and `Cells Center Coordinate`
     are then identical bit for bit. The largest rounding seen is 4.9e-9 ft.
3. **Validate** with `validate::validate`. Nothing is written when any area has validator errors,
   unless `--force`.
4. **Write**, all staged:
   - **Project copy (`--out-dir`).** The whole source project folder is copied into a sibling
     staging directory, and the outputs are written there. Only after every output has been
     read back and verified is the directory renamed to the destination. The destination must
     be new, and must be outside the source folder.
   - **Explicit paths.** Each file is staged as a temporary sibling. Existing files are
     replaced only with `--overwrite`. An output that resolves to an input, a conceptual-mesh
     JSON included, is refused. Separate paths are **not published atomically as a set**; only
     the project-copy rename is a single step. `pipeline::publish` orders the publish so it can
     be undone or recovered:
     1. A journal, `.<manifest>.fm-journal-<pid>` next to the manifest, is written first. It
        lists every staged file, its destination and its backup.
     2. With `--overwrite`, existing outputs are renamed to `.<name>.fm-bak-<pid>`.
     3. The HDF, then the text, then the manifest are moved into place. Without `--overwrite`
        the move never replaces a file: it is a hard link, or where hard links are not
        available a `create_new` copy. An output that appears after the preflight check
        therefore aborts the publish instead of being overwritten.
     4. On success the backups and the journal are removed.

     On a failure, this run's placed files are removed and the backups are restored. If that
     rollback fails, the error lists each path it could not remove or restore and the backups it
     kept, and the journal stays. To recover, rename each listed backup over its destination,
     then delete the journal and any `.fm-stage-` files.
   - **Geometry HDF.** Replace mode is the default when a source `.g##.hdf` exists:
     `export::writer::replace_area_in_copy_with`, chained over the areas. Other areas and
     groups are copied unchanged, and the shared polygon row is rewritten only when the
     perimeter changed (`face_centric`). Standalone mode (`export::writer::write_standalone`)
     is used when there is no source HDF or with `--hdf standalone`. The writer verifies its
     own output by exact read-back; the pipeline then reads each area back again, including the
     root `Units System`.
   - **Units** are resolved once, before meshing (`pipeline::resolve_units`). The mesher's
     tolerances and the output HDF use the same result:
     - `--si`/`--us` is used as given, without project discovery.
     - Otherwise the owning project decides (`SI Units`/`English Units`). The owner is the
       `.prj` with the geometry's stem whose `Geom File=` lists it, as HEC-RAS names a
       project's files `<stem>.gNN`. Another project that lists the same `gNN` is not an
       owner.
     - In replace mode the output keeps the source HDF's `Units System`. A declaration that
       disagrees with it is refused.
     - A standalone write needs a declaration.
   - **Geometry text.** Only these change:
     - the area's `Storage Area 2D Points=` block, which becomes the cell centers;
     - `2D Locked=`: the authored value for `legacy_701`, `-1` for `face_centric`, or what
       `--lock` or `--no-lock` asks for ([geometry lock](profiles.md#geometry-lock));
     - for `face_centric` only, `Storage Area Surface Line=`, which becomes the mesh boundary,
       stored clockwise as HEC-RAS stores it.
     Bytes are copied 1:1 (Latin-1) and line endings are kept. The result is re-parsed: every
     other area, every breakline and every other key of the edited areas must be unchanged, and
     the new seeds must round-trip exactly. `Storage Area 2D PointsPerimeterTime=` and every
     mesh setting are left as they were.
   - The input hashes are re-checked after writing, so an input changed during the run is an
     error. This covers the text, the source HDF (hashed before its feature tables are read)
     and every conceptual-mesh JSON (the bytes that were meshed).
5. **Manifest.** `<g##>.fast-mesh.json`, schema `fast-mesh-run-manifest/v1`, records:
   - the tool version, git commit (`FAST_MESH_GIT_SHA` at build time) and HDF5 library version;
   - the command line;
   - input paths, sizes and SHA-256;
   - units: `inputs.units` is the output's unit system, as read back. `inputs.units_source` is
     `command line`, `project file`, `source geometry HDF` or `none`, and
     `inputs.declared_units` holds the declaration, if any, separately. `units` also records the
     units the mesher used;
   - per area:
     - settings with their sources and the `Attributes` values written;
     - seed statistics and the seed rules;
     - the enforced lines: part count, breakline source, and the breaklines, regions and
       structures enforced;
     - mesher options, build statistics and mesh statistics;
     - the validation summary (errors, warnings, codes, examples, metrics);
     - perimeter facts;
   - comparisons against the source HDF (perimeter agreement, `Attributes` differences);
   - the HDF mode and per-area write summary;
   - output paths, sizes and SHA-256;
   - `warnings`: standalone layer loss and enforced lines missing without a source HDF.

**Exit status:**

| Status | Meaning |
|---|---|
| 0 | Validation clean |
| 1 | Validation errors: written only with `--force`; a dry run writes nothing |
| 2 | Typed error (`PipelineError`); nothing is written |

**Windows long paths.** Rust's standard library handles them. Paths handed to the bundled HDF5
library switch to the `\\?\` verbatim form at 240 characters (`fsx::hdf_path`). HEC-RAS itself
still needs short project paths; see the RAS Commander short-path rules.

### Tests

- Unit tests cover:
  - text formatting and round trips, Latin-1 bytes, seed/perimeter block replacement and
    insertion, lock handling, tamper detection;
  - CLI parsing;
  - hashing, project copy and containment checks, input re-checks, and verbatim long paths;
  - publishing: no-replace placement, a destination that appears during the publish, rollback
    failure reporting and the journal;
  - one-to-one breakline pairing between the text and the source HDF, in any row order;
  - feature-table reads that refuse incomplete coordinate and part records;
  - `legacy_701` (generated and stored) and `face_centric` areas, and typed selection errors.
- `tests/pipeline_mesh.rs` (feature `hdf5`) covers:
  - a synthetic two-area project: a standalone project copy, then replace mode with explicit
    paths;
  - inputs unchanged, manifest hashes equal to the files, text seeds = HDF `Cell Points` =
    cell centers;
  - refusals: existing outputs, an existing project directory, a destination inside the source,
    output = input; no staging leftovers;
  - the seed-error gate;
  - a `face_centric` perimeter replacement;
  - units: the project stem, `--si`, replace mode keeping the source HDF's units and refusing
    a conflicting declaration;
  - a conceptual-mesh JSON refused as an output.
- `FAST_MESH_E2E_GEOMETRY=<g##>` adds a real-project run. The test reports the raw
  generated-seed validation result and reads successful outputs back as locked with zero errors.
  With a source `.g##.hdf`, it compares the stored-seed mesh against HEC-RAS cell by cell even
  when generated seeds fail validation.
  `FAST_MESH_E2E_EXPECT_EXACT=1` requires all of them to match within 1e-6, and fails when
  there is no source `.g##.hdf` to compare with. It passes, all
  cells exact, on:
  - Muncie.g04: 5391/5391, 3 enforced parts (2 breaklines and a lateral weir);
  - BaldEagleDamBrk.g10, Upstream2D: 5330/5330;
  - BaldEagleDamBrk.g06: 193 974/974, 194 1191/1191, LockHaven 1955/1955 (3 structures).
- `FAST_MESH_E2E_CORPUS_HDF_DIR=<corpus/hdf>` enables a BaldEagle g03 regression test
  (`hdf5` feature). It checks that raw generated seeds report `too_many_sides` and the
  stored-seed comparison still runs and matches HEC-RAS.
- `tests/pipeline_vs_compare.rs` (`FAST_MESH_REFERENCE_DIR`, default build) keeps the two paths
  from drifting. For every fixture with `.g##` text blocks:
  - the pipeline meshes the area from that text with stored seeds and the fixture's HDF
    feature rows;
  - `legacy-compare` meshes the fixture;
  - the two meshes must have the same cells, rings and faces (with each face's interior
    vertices), with coordinates within 1e-6;
  - at least one fixture must be compared, also when `FAST_MESH_PIPELINE_COMPARE_FILTER` is set.

  On the 20 v4 fixtures every mesh is identical. Facepoints differ by at most 2.3e-10 ft,
  because the pipeline reads text seeds and `legacy-compare` reads HDF seeds.
- CI (`.github/workflows/ci.yml`) runs on `windows-latest`, with and without `hdf5`:
  `fmt --check`, `clippy -D warnings`, `test`, a CLI smoke test. The env-gated real-data tests
  skip in CI.

## HEC-RAS 7.0.1 acceptance

### Driver gates

`tools/e2e_acceptance.py` saves `evidence.json` and then exits non-zero when a gate fails:

- **Run directory.** `--label` must be one plain path component, and `<root>/<label>` must be
  a direct child of `<root>` that does not overlap the source. An existing directory is
  deleted only when it carries the driver's `.fast-mesh-e2e-run` marker.
- **Preprocess.** A failed preprocess stops before the geometry HDF is read. With
  `--allow-preprocess-failed`, the run continues only if this preprocess rewrote the geometry
  HDF and every expected area has its three property tables. Read errors are recorded and fail
  the gate.
- **Kept.** Every written mesh dataset must be identical after preprocessing, compared by shape,
  dtype and bytes, and `Locked` must be as written.
- **Results.** After a run, the plan HDF's mesh must be the written mesh. Each area must have one
  finite maximum WSE per real cell, with matching center and elevation rows. Both checks pass
  before any `.npz` is saved.

`tools/test_e2e_acceptance.py` tests these gates without HEC-RAS or RAS Commander:
`python -I -m unittest discover -s tools -p "test_e2e_acceptance.py"`.

### Provenance

| Item | Value |
|---|---|
| HEC-RAS | `C:\Program Files (x86)\HEC\HEC-RAS\7.0.1\Ras.exe`, SHA-256 `ce2ca395c68c4ee17387376ea3a7152c24db483488dced4eb96a59e85fd72985` |
| RAS Commander | 0.124.0, editable install of the gpt-cmdr/ras-commander#880 clone (the same environment as the [writer acceptance](hdf-writer.md#hec-ras-701-acceptance)). No RAS Commander geometry-editing API was used: fast-mesh wrote the text itself. |
| fast-mesh | branch commit `8904e44` (before the rebase), release build with `hdf5`, executable SHA-256 `08342484115771974b55b0c3726b6d8f525883fb7b06b6c10d10154eda7116b9`; the re-check used `8abb68f` (see below). Later changes up to `8abb68f` only add warnings, stricter refusals and the publish rollback; they do not change written meshes. The legacy_701 v2 runs used `270fa84`, SHA-256 `eced8842f952cf8986160d0442cc0b010336da264f64cfec7189d4adc26add60` (see [legacy_701 v2](#re-check-after-merging-legacy_701-v2)). |
| Projects | HEC `Example_Projects_7_0.zip` (SHA-256 `fac04f07…d523`), extracted with `RasExamples.extract_project`. Muncie, BaldEagleCrkMulti2D and Weise_2D, kept outside the repo under `%LOCALAPPDATA%\CLB\fme2e\src\` |
| Driver | [`tools/e2e_acceptance.py`](../tools/e2e_acceptance.py), one case per call; [`tools/e2e_compare.py`](../tools/e2e_compare.py) for the comparison with the baseline. The driver was hardened after these runs (see [driver gates](#driver-gates)); the recorded runs used the earlier gates. |
| TCU | `RasTcu.status("7.0.1")` returned `accepted=True` before and after every run; `RasTcu.accept()` was not needed and not called. No GUI prompt occurred. |

**HEC-RAS calls.** HEC-RAS was started only by these calls:
- `GeomPreprocessor.run_geometry_preprocessor(plan, ras_object=RasPrj(7.0.1), max_wait=3600)`;
- `RasPlan.update_simulation_date`;
- `RasCmdr.compute_plan(plan, force_rerun=True)`.

`Ras.exe` was never run directly. Evidence for each case is in
`%LOCALAPPDATA%\CLB\fme2e\runs\<label>\evidence.json`.

**Each case:**
1. `mesh <src>/<g##> --out-dir runs/<label>/<project> …` writes a new project copy. The source
   is only read; the written HDF is kept as `written.hdf`.
2. Geometry preprocess. Mesh kept = all 16 mesh datasets of every written area in the
   preprocessed `.g##.hdf` are byte-identical to `written.hdf`.
3. A shortened plan run.
4. Checks: maximum water surface finite in every cell, the plan HDF mesh again identical to the
   written one, and the volume accounting.

**Baseline.** The baseline is the unmodified project copy run in the same window: HEC-RAS's own
7.0.1 mesh, rebuilt from the stored seeds.

**ΔWSE.** Meshes differ, so each cell is paired with the baseline cell whose center is nearest,
and pairs are compared where both cells are wet (max WSE > cell minimum elevation + 0.01). This
pairing is approximate when the meshes differ, especially at wet/dry edges.

### Results

**Cases** (binary `8904e44`, legacy_701 v1; the v2 re-check follows below). All `mesh` runs
used the default `legacy_701` generated seeds unless noted. "Kept"
counts the 16 mesh datasets identical after preprocessing; every kept area read back
`Attributes.Locked = 1`.

| Case | Project / plan / window | `mesh` options | Areas: cells (HEC baseline) | Kept | Plan HDF mesh = written | Max WSE finite |
|---|---|---|---|---|---|---|
| `m_legacy_stored` | Muncie g04 / p04 / 6 h | `--seeds stored` | 5391 (5391) | 16/16 | 16/16 | 5391/5391 |
| `m_legacy_gen` | Muncie g04 / p04 / 6 h | (default) | 5404 (5391) | 16/16 | 16/16 | 5404/5404 |
| `m_fc75` | Muncie g04 / p04 / 6 h | `--mode face_centric`, conceptual JSON: perimeter as one closed arc, `default_spacing` 75 ft, all triangles | 3145 (5391) | 16/16 | 16/16 | 3145/3145 |
| `m_standalone` | Muncie g04 **without** `.g04.hdf` / p04 / 6 h | (default; standalone mode) | 5404 (5391) | 16/16 | 16/16 | 5404/5404 |
| `be_legacy_gen` | BaldEagleCrkMulti2D g10 / p17 / 12 h | (default) | Upstream2D 5330 (5330) | 16/16 | 16/16 | 5330/5330 |
| `be6_legacy_gen` | BaldEagleCrkMulti2D g06 / p13 / 12 h | (default; three areas chained in one replace) | 193: 977 (974) · 194: 1191 (1191) · LockHaven: 1948 (1955) | 16/16 ×3 | 16/16 ×3 | all |
| `w_legacy_gen` | Weise_2D g08 (SI) / p01 / 0.1 h | (default) | 2700 (2702) | 16/16 | 16/16 | 2700/2700 |
| `w_standalone` | Weise_2D **without** `.g08.hdf` (SI) | (default; standalone mode) | 2700 | — | — | **failed**: "Invalid Sediment Bed Material Input" (see findings) |

Generated seeds come from the area's text settings. On g04 Muncie they are an independent mesh:
the stored seeds have an edited lattice phase, see [legacy-mesher](legacy-mesher.md). On g10
Upstream2D and g06 194 they reproduce the stored seeds exactly.

**Differences from the baseline:**

| Case | Wet pairs compared | Median \|ΔWSE\| | p95 | Max | Pairs > 0.1 | Mean ΔWSE | Volume error (baseline) |
|---|---|---|---|---|---|---|---|
| `m_legacy_stored` | 2601 | 0.0007 ft | 0.004 ft | 0.027 ft | 0 | −0.0004 ft | −0.7987 ac-ft, 0.01033 % (−0.7990, 0.01033 %) |
| `m_legacy_gen` | 2594 | 0.056 ft | 0.130 ft | 0.99 ft | 206 | +0.063 ft | −0.7978, 0.01032 % |
| `m_fc75` | 1371 | 0.032 ft | 0.62 ft | 6.06 ft | 320 | +0.027 ft | −0.7992, 0.01034 % |
| `m_standalone` | identical to `m_legacy_gen` bit for bit (cell centers, max WSE, minimum elevations) | | | | | | −0.7978, 0.01032 % |
| `be_legacy_gen` | 1271 | 0.0001 ft | 0.008 ft | 0.013 ft | 0 | +0.001 ft | −0.2168 ac-ft, 0.0018 % (−0.2844, 0.0024 %) |
| `be6_legacy_gen` | 56 (193; 194 and LockHaven stay dry in 12 h) | 0 | 0 | 0 | 0 | 0 | −0.0800 ac-ft, 7.1e-5 % (−0.0800) |
| `w_legacy_gen` | 2700 | 8.9e-8 m | 4.9e-6 m | 1.3e-4 m | 0 | ≈0 | 0 (0) |

**Timings** (shared workstation, CPU saturated by unrelated processes):
- `mesh`, including process start and the project copy: 0.24–0.49 s per project.
- Geometry preprocess: 7–88 s.

### Findings

1. **HEC-RAS 7.0.1 kept the locked fast-mesh mesh in every case where retention was checked.**
   That is every case except `w_standalone`, whose preprocessing failed on the sediment layer
   (finding 4). It covers both a copy of the source HDF and a standalone file. Every case that
   completed its plan computed with the written mesh. Locked means the text `2D Locked=-1`
   plus HDF `Attributes.Locked`, both written by `mesh`. In these runs that was the default of
   both modes; `legacy_701` now needs `--lock` for it when the text does not lock the area.
   - This holds when the text seeds, the cell count and the perimeter all differ from the
     source: Muncie 5404 vs 5391 cells, and face_centric triangles with a rewritten surface
     line.
   - `Storage Area 2D PointsPerimeterTime=` was left unchanged and did not matter.
   - The plan HDF carries the written mesh unchanged.
2. **Multi-area replace works.** Three areas were replaced in a chain in one file; all were
   kept.
3. **SI units.** Weise_2D (metres, 0.1 × 0.05 m cells) is kept and computes in replace mode.
4. **Standalone mode is lossy for layer associations.** A standalone file has no
   `Geometry` attributes for land cover, soils or sediment bed material, and no
   `Sediment Bed Material` area group. During preprocessing HEC-RAS 7.0.1 re-associated only
   the terrain.
   - On Weise this broke the sediment plan ("Invalid Sediment Bed Material Input").
   - On Muncie, which has none of those associations, standalone output computed results
     identical bit for bit to replace mode, including its 1D reach.
   - A land-cover Manning's n association would be silently lost, so the manifest and stderr
     now carry a warning for every standalone write. Replace mode is the default whenever a
     source `.g##.hdf` exists.
5. **Hydraulic differences come from the mesh, not the writer.**
   - With HEC's own seeds, max WSE agreed to ≤ 0.027 ft before enforcement (`m_legacy_stored`,
     v1). With legacy_701 v2 the mesh is HEC's own and the agreement is ≤ 0.0077 ft
     (`m_stored_v2`, [below](#re-check-after-merging-legacy_701-v2)).
   - The independent meshes (`m_legacy_gen`, `m_fc75`) differ by a few hundredths of a foot in
     the median. Larger values occur where wet/dry edges and nearest-cell pairing between
     different meshes meet.
   - These runs establish that the outputs are accepted and usable. They do not establish
     hydraulic equivalence of the meshers.
6. **The RAS Commander preprocess result reads FAILED for Weise** (sediment plan) in the
   unmodified baseline as well as in our run, while the plan computes normally. This is not
   caused by fast-mesh; it is left for a RAS Commander follow-up.

**Re-check after rebasing onto face_centric v1.** The branch was rebased onto main `b6861f5`
(face_centric v1, #6). The hardened driver then re-ran with the head binary: `8abb68f`, SHA-256
`a3086f30…03d5`.

| Case | Result |
|---|---|
| `m_legacy_gen_head` | Identical to `m_legacy_gen`: 5404 cells, kept 16/16, same max WSE. |
| `m_fc75_head` | The same conceptual JSON now gives 2643 triangles. v1's arc faces keep the 408-point perimeter: relative area change −1.5e-14, against −5.4e-5 in v0. Kept 16/16, finite. Median \|ΔWSE\| 0.014 ft, p95 0.47 ft. Volume error −0.953 ac-ft (0.0123 %). |
| `w_legacy_gen_head` | Kept 16/16, finite; run with `--allow-preprocess-failed`, all property tables present. |
| `w_baseline_strict` | Stopped at the new preprocess gate, as intended; no results extracted. |

### Re-check after merging legacy_701 v2

Main `3e1f3e9` (legacy_701 v2, #8) replaced v1's fitted mesh construction with HEC-RAS 7.0.1's
rules and made line enforcement exact. `mesh` now enforces breaklines, refinement-region
boundaries and structure centerlines by default (see [What it does](#what-it-does)). Runs used
binary `270fa84`, the same baselines `m_baseline` and `be_baseline`, the same windows and the
same RAS Commander calls. TCU status was accepted before and after every run.

| Case | `mesh` options | Cells (baseline) | Kept / plan HDF | Max WSE finite | Wet pairs | Median \|ΔWSE\| | p95 | Max | Volume error (baseline) |
|---|---|---|---|---|---|---|---|---|---|
| `m_stored_v2` | `--seeds stored` | 5391 (5391) | 16/16 / 16/16 | 5391/5391 | 2604 (wet sets equal) | 0 | 6.1e-5 ft | 0.0077 ft | −0.8000 ac-ft, 0.01035 % (−0.7990, 0.01033 %) |
| `m_gen_v2` | (default: generated, RAS Mapper 7.0.1 rules) | 5352 (5391) | 16/16 / 16/16 | 5352/5352 | 2552 | 0.044 ft | 0.22 ft | 1.40 ft | −0.7996, 0.01034 % |
| `be_gen_v2` | (default) | Upstream2D 5330 (5330) | 16/16 / 16/16 | 5330/5330 | 1271 (wet sets equal) | 0.0001 ft | 0.0077 ft | 0.013 ft | −0.2168 ac-ft, 0.0018 % (−0.2844, 0.0024 %) |

- **Muncie stored seeds now give HEC-RAS's own mesh.** The written mesh's 5391 cells match the
  mesh in the source `Muncie.g04.hdf` cell by cell (facepoint rings within 2.3e-10 ft). Its
  facepoint set is the same 5774 points. v1, before enforcement, matched 5259 cells. The v2
  enforced lines are the two breaklines and one lateral-weir centerline from the source HDF.
  Max WSE now agrees with the baseline to the f32 resolution in 95 % of wet cells, with a
  0.0077 ft maximum (v1: 0.027 ft).
- **BaldEagle g10 Upstream2D** has no enforced lines. Its generated seeds equal the stored ones,
  so the mesh again equals HEC-RAS's cell by cell. Results are unchanged from `be_legacy_gen`.
- **Numbering.** On both exact meshes the facepoint, face and ghost-cell numbering was
  fast-mesh's, not HEC's; real-cell order and centers were the same. That accounted for the
  remaining ≤ 0.013 ft differences. legacy_701 v4 writes HEC's numbering and removes them; see
  [legacy_701 v4](#re-check-with-legacy_701-v4-hec-ras-numbering).
- **Muncie generated seeds.** RAS Mapper 7.0.1's rules give 5352 cells, against 5404 for v1's
  rules. As before this is an independent mesh: Muncie's stored seeds are 6.x-era and have an
  edited lattice phase. Its differences are of the same kind as `m_legacy_gen`.
- `m_standalone`, `be6_*`, `w_*` and face_centric were not rerun. Their meshing paths are
  unchanged, apart from enforcement on g06 LockHaven's three structures. That case is covered
  by the exact env-gated test above.
- Superseded run copies were deleted after their evidence (`evidence.json`, `*.npz`,
  `written.hdf`, `cmp_*.json`) was kept.

**Not counted.** One g06 attempt was lost when the shared C: drive filled up ("Disk full"
during the baseline; "not enough space" while copying the project for the mesh run). The mesh
run's failed project copy left no staging directory behind. Both cases were rerun after space
was freed; the rows above are the reruns.

### Re-check with legacy_701 v4 (HEC-RAS numbering)

The same two exact cases were rerun with legacy_701 v4 (binary `e97eb45a…`, commit `3613c24`).
v4 writes HEC-RAS 7.0.1's facepoint, face and ghost numbering, face directions and fan starts,
and reads `.g##` numbers as `Ras.exe` does.

- Each case was compared with HEC-RAS's own unlocked baseline, dataset by dataset and by bytes.
- "Geometry" covers every dataset of the area group of the preprocessed `.g##.hdf`: the 16 mesh
  tables and HEC-RAS's property tables.
- "Plan" covers every dataset of the plan HDF's 2D time-series and summary output.

| Case | `mesh` options | Geometry identical | Plan identical | max \|ΔWSE\|, all cells and steps |
|---|---|---|---|---|
| `m4_v4b`: Muncie g04 / p04 / 6 h | `--seeds stored` | 28 / 28 | 30 / 30 | 0 |
| `b10_v4b`: BaldEagle g10 Upstream2D / p17 / 12 h | `--seeds stored` | 28 / 28 | 33 / 33 | 0 |

- In the shared `Attributes` row only `Locked` differs (1 against 0).
- RAS Commander calls, TCU status and the evidence locations are in
  [legacy-mesher.md](legacy-mesher.md#hec-ras-701-runs-v4).
- **Driver finding (`tools/e2e_acceptance.py`).** `Path.resolve()` turns a mapped network
  drive into a UNC path, and `Ras.exe` 7.0.1 does not compute a UNC project. It starts
  interactively, adds an empty `Geom 03` to the copy and waits. TEMP on a network share causes
  the same symptom.
  - The v4 runs used a scratch copy of the driver with `Path.absolute()` and a local TEMP.
  - The driver itself is unchanged here; it should stop resolving mapped drives.

## Not done / open

- **Weise standalone sediment run.** Re-associating the sediment and land-cover layers after a
  standalone write (for example through RAS Commander `RasMap`) was not tried.
- **Enforced lines without a source HDF.** Standalone runs from text alone (no `.g##.hdf`)
  enforce the text breaklines and SA/2D connection centerlines. Lateral-structure centerlines
  would need a derivation from the river stationing, which is not implemented. Refinement
  regions are stored only in the HDF. The run warns, and an `hec701-exact` run with an
  unrepresented lateral reports `text-only-structures-unrepresented`.
- **Generated seeds near structures.** RAS Mapper 7.0.1 also adds SA/2D connection centerlines
  as temporary breaklines when it generates seeds. The generator does not model this yet (see
  [legacy-mesher](legacy-mesher.md#residuals)).
- **face_centric scope.** Only one triangular region was tested. Quad and Cartesian regions,
  holes and multi-part areas are unsupported or unexercised; holes are refused.
- **Text-perimeter facepoints.** For face_centric, the text perimeter is rounded to the
  16-character field (≤ 5e-9 ft), but the mesh's perimeter facepoints keep full precision.
- **Short windows.** Runs were 6 h (Muncie), 12 h (BaldEagle) and 0.1 h (Weise). On g06, 194
  and LockHaven stay dry in 12 h.
- **Standalone projection.** Standalone files carry no `Projection` attribute.
- **Multi-part refinement regions: supported, not qualified.** Since legacy_701 v3 the
  pipeline builds regions with `settings::region_from_input`.
  - `settings::RefinementRegion` keeps every part.
  - A point is in a region when an odd number of its rings contain it, which covers disjoint
    parts and holes.
  - One lattice spans all parts, and every part is its own closed line.
  - This is unit-tested; no RAS Mapper reference exists yet.
  - Stored-seed meshes are not affected.
- **Project-copy publishing on non-Windows hosts.** The project copy is published with one
  directory rename. Windows refuses to rename onto an existing directory; POSIX `rename`
  would replace an empty directory created after the preflight check.

