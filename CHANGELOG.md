# Changelog

## Unreleased

### Features

- **`lts-cost`: what a mesh costs a local-time-stepping solver.** Reports the step limit of every
  cell, the cell updates per second of simulation and the worst cells, from a geometry HDF, a plan
  result HDF, a fixture or a face-centric input. Library: `lts_cost`, with `drop_slivers` to take
  out the seeds of sliver cells and mesh again. See [lts-mesh-cost](docs/lts-mesh-cost.md).
- **`corridor`: fine cells only where water collects.** Takes the seeds of a fine geometry where a
  coarse run holds water and the coarse seeds elsewhere, and writes geometry text to mesh from. On one
  model, 165,000 such cells gave the deep crests of a 413,000-cell mesh to 0.09 ft in the median in
  under a fifth of the time; on a second one, 141,000 cells gave those of a 293,000-cell mesh to
  0.03 ft in about a third. Library: `corridor`. See [corridor-mesh](docs/corridor-mesh.md).
- `ras-commander-fast-mesh.exe` in the Windows wheel is signed by CLB Engineering Corporation.
  `netpow32.exe` is not: the engine counts results as verified only with the helper whose SHA-256 is
  built into it, and a signature would change that hash.

### Fixes

- The face-centric size search visits only the border cells of each ring, not the whole square. The
  result is the same; its test was most of the test suite's run time.

### Dependencies

- `ras-commander-fast-hdf` 0.5.1 to 0.5.3, now the minimum. It moves `hdf5-reader` to 0.13.1 and
  `lru` from 0.16.4 to 0.19.4, which RUSTSEC-2026-0253 (possible use-after-free) does not affect.

## 0.3.0

### Changed default

- **`mesh` keeps the authored lock.** `legacy_701` runs (`hec701-exact`, `hec702-exact`) always wrote
  locked areas (`Attributes.Locked = 1`, text `2D Locked=-1`) unless `--no-lock` was given. HEC-RAS
  and `ras-preprocess build-hdf` take the lock from the geometry text, so a mesh of an unlocked area
  was refused ("mesh envelope 2D Flow Areas/Attributes differs from authored geometry attributes").
  Each area now keeps the `2D Locked=` of its text, in the text and the HDF; no key means not locked.
  - `--lock` is new and gives the old result; `--no-lock` is unchanged. They exclude each other.
  - HEC-RAS rebuilds the mesh of an unlocked area from its seeds. Pass `--lock` to make it keep the
    written mesh. A run whose mesh would come back different (`--no-enforce-breaklines`,
    `--numbering rasmapper`) warns.
  - `face_centric` runs still lock by default, because HEC-RAS cannot rebuild their mesh.
  - `--out-hdf` alone does not change the text, so it warns when the HDF's lock differs from the
    text's: because of a flag, or because `face_centric` locks by default.
  - A `2D Locked=` other than -1, 1, true, 0 or false is a settings error in both modes unless a
    flag is given, and so are lines of one area that contradict each other (the last one was taken
    before). An authored `2D Locked=0` stays in the text.
  - The manifest's `lock` is null without a flag. `areas[].locked` is the lock written, and the new
    `areas[].lock_source` says what decided it. `capabilities` lists `lock_default`.
  - Library: `MeshRequest::lock` is an `Option<bool>`; `None` is the new default.

### Fixes

- **Cold-build warnings say what applies.** Without a source HDF, every run warned that
  refinement-region boundaries are not enforced and that the mesh can differ from HEC-RAS's. HEC-RAS
  does not enforce them either when it compiles saved points; they shape generated seeds only. With
  `--seeds stored` the warning now says that the mesh does not depend on them, and with generated
  seeds how to supply them. The standalone-file warning now also covers infiltration, names the
  classification layers that the project's `.rasmap` lists, and says how to associate them. See
  [cold builds](docs/profiles.md#cold-builds-without-a-source-geometry-hdf).
- **Lines of a derived conceptual mesh.** When `mesh` derives a conceptual mesh from 7.x geometry
  (`ras2025-exact` without `--conceptual`, `rascmdr-7x`), it could lose part of a breakline or SA/2D
  connection without a message:
  - "Fix Conceptual Mesh" lost a stretch that a line draws out and back, or failed on it
    (`ArcSelfIntersection`). Where chords cross anywhere in a 2D area, the whole area is joined at 1%
    of the cell size, and a line whose two sides are closer than that (a thin wall's outline, a
    hairpin) could be lost, too. Two sides that stay within 1.5 times the fix tolerance of each other
    now become one path, also when they have different vertices. A stretch that ends less than 10% of
    the line's face length (or 5 fix tolerances) from the rest of the line is still left out, now with
    a warning. If the mesh fails with the path in it and can be made without it, it is made without
    it, and the line is reported. `--conceptual` inputs with `fix_conceptual` get the same.
  - A line beside another one, or beside the perimeter, was merged into it although the other one
    makes a detour between the line's vertices and segment midpoints. The part across the detour was
    lost. The line is now [merged in part](docs/face-centric.md#lines-merged-in-part), and this part
    is kept. A line that cannot be cut at the detour stays whole. If such a line runs 1% to 25% of a
    cell beside a perimeter that has a bay and a notch, the mesh can be refused with `face_crossing`.
    0.2.0 made a mesh there, but mostly without part of the line. Splitting the line at the bay avoids
    the error.

  Meshes that had lost such a part can now have shorter faces and smaller cells and angles there.
- **Tiny faces are reported.** A new warning (`tiny_faces`) names the lines wherever a face is shorter,
  or a cell narrower, than 1% of the cell size, also where this was so in 0.2.0. A line that stays
  whole beside another one, or the piece across a narrow detour, can now cause such faces where 0.2.0
  had none. The manifest lists all of them (`tiny_faces`). See
  [the documentation](docs/face-centric.md#lines-merged-in-part).
- **Lines are compared with the derived mesh.** Each breakline, connection and refinement region that
  the derivation uses is compared with the arcs that stand for it. With `s` its face length (or the
  cell size, if that is smaller) and `t` the fix tolerance, a part of it that has no arc within
  `max(0.10 s, 5 t)`, on top of the distance of a merge, is a validation error (`line_lost`). Three
  cases are warnings: a rule leaves the line out, whole or in part (`line_dropped`), its arcs are more
  than `max(0.03 s, 1.5 t)` away (`line_moved`), or its faces are, or are farther than its
  `line_moved` record says, because one is straight where the arc bends (`line_straightened`). This
  includes lines that are merged into another one or into the perimeter. There is one warning for each
  cause, with the number of lines and ten of them; of moved and straightened lines, the farthest ones
  for their face length. The manifest lists all of them
  (`derivation.lost_lines`, `derivation.moved_lines`, `straightened_lines`), and also the arcs that
  `fix_conceptual` removes from a supplied conceptual mesh (`removed_arcs`). See
  [the limits and what is not reported](docs/face-centric.md#supplied-lines-and-the-derived-mesh).
- **SA/2D connections follow the text**, as breaklines do. A source HDF's structure table used to
  decide, without a message. Now each connection is compared with the table. A row with the points of
  the text's line, in either vertex order, is used as it is, with all its parts (the text can hold
  only the first part). Where the two differ, the text's line is used, and a connection that is only
  in the HDF is left out, with a warning. If the HDF has no structure table, the text's lines are
  used, also with a warning. The manifest lists all differences (`connection_differences`). See
  [the rules](docs/profiles.md).
- **A record of the geometry text has to hold what it announces.** A `Connection Line=` that cannot be
  read, that holds more or fewer values than it announces, or that a second record with other points
  follows in its block, is a validation error (`line_lost`) in both modes, with and without a source
  HDF. It was ignored, or named in a warning in some cases. Where no line of the text is enforced (an
  area with a supplied conceptual mesh, or `--no-enforce-breaklines`) it is a warning. A perimeter,
  seed or breakline record with more values than it announces is refused, as one with fewer is. So is
  a second `BreakLine Polyline=` with other points in one block. The extra values, or the first line,
  were ignored. The library reports both cases as `GtextError::Truncated`; its name stays because the
  enum is public. A count that is too large, in the text or in the parts of an HDF row, and an
  exponent that is out of range no longer make the reader panic.
- A run warns once about the breaklines that have fewer than two distinct points or touch no 2D area,
  and about the SA/2D connections of the text that have fewer than two distinct points. The manifest
  lists all of them (`areas[0].lines_in_no_mesh`).
- **Deriving a conceptual mesh is faster.** "Fix Conceptual Mesh" finds the same crossings with a sweep
  instead of a grid whose cells were as long as the longest segment. A 4,000-vertex perimeter with 400
  to 2,000 segments along it takes 0.35 to 0.5 times as long as in 0.2.0 (best of 24 runs), with the
  comparison above included. The join of BLE TXB4 takes about 1 minute instead of 16, and 0.3 GB of
  memory instead of more than 10 (single runs). 2,000 identical breaklines take 1.5 times as long.

## 0.2.0

### Profiles

- **`mesh --profile hec702-exact`** (alias `legacy_702`) writes the HEC-RAS 7.0.2
  geometry HDF envelope: root `File Version "HEC-RAS 7.0.2 October 2026"`, with the
  same mesher as `hec701-exact` (unchanged). Use it for a standalone `--out-hdf`
  mesh handed to a 7.0.2 preprocessing chain; HEC-RAS 7.0.2 files also qualify as
  exact-profile sources. `--out-hdf` now works without `--out-geom`.
- `Data Date` defaults to the area's stored `PointsPerimeterTime` on stored-seed
  runs and is written back to the `.g##` when seeds or the perimeter are
  regenerated; `--data-date` overrides it and is validated as a DSS timestamp.
  Manifests record the source time, the written date and a mismatch flag.
  `--hdf replace` with HDF-only output is refused.
- Unset `f32` attribute fields (`Shift`/`Spacing dx`/`dy`) are written as .NET
  `Single.NaN` bits `0xFFC00000`, as HEC-RAS 7.0.2 writes them.
- `hec702-exact` evaluates curved ghost-cell centers with x87 extended-precision
  intermediates when the TIN host is the 32-bit in-process mesher; every other
  profile and host keeps its binary64 rule.
- The authored `2D Face Min Length Ratio` is carried as `f32`, widened to `f64` and
  clamped to `[0.05, 0.25]` once per area, and the same value reaches the
  short-face collapse and the written `Min Face Length Ratio` attribute (an
  authored `0` writes exact `0.05`).

### Fixes, tests and CI

- Linux: the `seeds701` review-counterexample test no longer depends on how the
  platform's `hypot` rounds a cancelling distance. CI now runs `cargo clippy` and
  `cargo test` on native Linux (default and `hdf` features) as well as Windows.
- `serde`, `serde_core` and `serde_derive` move from the yanked 1.0.229 to 1.0.230
  in `Cargo.lock`, with the license notices regenerated.
- Docs: validation-corpus models are named generically (public BLE areas and
  regional watershed areas) rather than by program or project name. Internal
  development notes are no longer in the repository.
- Docs: the last-bit `Math.Pow` difference between Windows and native Linux is recorded as an
  accepted limitation, with its measured effect on meshes and what has not been measured. See
  [known gap L701-18](docs/known-gaps.md#l701-18) and the README equivalence section.
- `mesh --hdf replace` and `--out-dir` work with read-only source files (#16).
  `std::fs::copy` carried a read-only `.g##.hdf` source's permissions to the
  staged copy, so HDF5 could not open the copy for writing (`hdf5: open
  ...fm-tmp`). On Windows, the run also could not rename its output onto a
  read-only file in the project copy. The staged copy and every file
  `--out-dir` copies are now made owner-writable. Sources are never changed.
  The failure was first reported for HEC-RAS 7.0.2 sources, but it came from
  the read-only attribute on those files, not the HEC-RAS version.
- Windows release builds are byte-reproducible: `/Brepro` and `/PDBALTPATH:%_PDB%`
  for every MSVC link, an LF pin for the embedded netpow pin file, and
  `scripts/reproducible_build.ps1`, which builds a commit at a fixed root with
  `SOURCE_DATE_EPOCH` and path remapping and compares the SHA-256 of clean rebuilds.
  Release notes carry its receipt. See [reproducible builds](docs/reproducible-builds.md).
- `mesh --profile rascmdr-7x` is available (`face_centric`). It reads
  [mesh tags](docs/mesh-tags.md) in 7.x breakline and refinement-region
  names and in an optional `<geometry>.fastmesh.json` sidecar (`--tags`). It
  maps channel banks to quad corridors (end arcs, segment cuts, junction
  patches), high ground and divides to constant arcs with optional thin quad
  strips, and refinement regions or the area to triangle or Cartesian regions.
  Label: "RAS2025-type mesh for HEC-RAS 7.x, not an official equivalent".
  Untagged runs match `ras2025-exact` when both use the same effective geometry features.
- Mesh tags preserve independent channels and tagged constraints, validate whole strip
  rows, and use the area X spacing for Cartesian defaults. Sidecars override malformed
  name tags and reject duplicate or unmatched feature keys.

## 0.1.1

### Threading

- **Default thread count capped at 4 (`min(4, logical CPUs)`).** When
  `FAST_MESH_THREADS` is unset, blank, negative, or non-numeric, `fast-mesh`
  now defaults to `min(4, logical CPUs)` (`par::DEFAULT_MAX_THREADS = 4`)
  instead of all logical CPUs (`src/par.rs`). Setting `FAST_MESH_THREADS` to a
  non-negative integer still overrides the default (`0` or `1` runs
  single-threaded; values above `4` use the requested count).
- Added unit tests (`src/par.rs`) and subprocess integration tests
  (`tests/par_threads.rs`) covering unset, invalid, and explicit
  `FAST_MESH_THREADS` initialization.

### Benchmarks and documentation

- Added the quiet-host
  [2026-12-03 BLE thread-scaling and peak-memory benchmark](docs/benchmarks/2026-12-03-ble-thread-scaling.md)
  comparing `fast-mesh` across `1, 2, 4, 6, 8` threads against HEC-RAS 7.0.1
  terrain-less preprocessing on five qualifying public Texas BLE areas
  (`291k–1.51M` cells) plus `BaldEagle g01` (`87k` cells) — 15/15
  byte-identical to HEC-RAS 7.0.1 and cross-thread deterministic across all 30
  `(area, thread)` pairs.
- Updated `README.md`, `docs/benchmarks.md`, and `docs/face-centric-speedups.md`
  with the `min(4, logical CPUs)` default, 4-thread efficiency guidance, seed
  mode documentation, install badges, and real-mesh logo.

## 0.1.0

Initial experimental public release. Fast-mesh is independent of HEC and has no
HEC affiliation. It is not official HEC software and is not intended for
regulatory or design use without independent review of every result.

### Mesh profiles

- `hec701-exact` (`legacy_701`) reproduces all 15 HEC-RAS 7.0.1 geometry HDF
  mesh tables byte for byte on qualified cases. Compiled geometry and in-memory
  numbering follow the HEC-RAS 7.0.1 and RAS Mapper 7.0.1 references,
  respectively.
- `hec701-exact` handles vertex-less breaklines as empty parts, enforces SA/2D
  connection centerlines from geometry text (`Connection Line=`) while flagging
  unrepresented structures with `text-only-structures-unrepresented`, accepts
  HEC-RAS 6.3.1, 6.4.1, and 6.5 source geometry HDFs and 6.6 refinement-region
  points with a declared Z column, preserves one face per TIN edge when a
  Voronoi edge re-enters through a perimeter notch, and records HEC-RAS 7.0.1
  face crossings as warnings under `validation.accepted`.
- `ras2025-exact` (`face_centric`) reproduces RAS2025 build 0.1.0.5048 mesh
  output byte for byte on qualified native controls and derives meshable
  conceptual inputs for BLE-scale 7.x geometries (splitting breaklines at
  shared interior vertices, joining near-coincident lines, and refining
  crossing chords, recorded under `derivation`).
- Imported-seed areas without positive `Spacing dx` fail `--seeds generated`
  with typed error `NoSeedSpacing`; `ras2025-exact` derivation sizes regions
  from stored seeds and records the approximation.
- `mesh --profile` selects the profile; run manifests record `profile`,
  `label`, and `official_equivalent`.
- `mesh --repair` (opt-in) ports RAS Commander's seed and perimeter repairs.

### Performance

- `hec701-exact` combines an exact filtered TIN builder, TIN reuse during
  repair, shared layout validation, and parallel meshing, HDF compression, and
  read-back.
- Controlled benchmark (single host and session, interleaved runs, warm-up
  discarded, n = 5, CPU-load gate): from stored seeds at 8 threads,
  `hec701-exact` runs 22–25× faster than HEC-RAS 7.0.1 geometry preprocessing of
  terrain-less copies launched through RAS Commander on areas of 87k to 1.5M
  cells where both write identical mesh tables (Cummins 1.5M cells: 8.1 s vs
  181 s; San Gabriel LBSG_504: 3.1 s vs 71 s). At 1 thread the ratios are
  11–14×. Output is byte-identical at 1 and 8 threads. HEC-RAS also performs
  geometry work that fast-mesh does not.
- `ras2025-exact` parallelizes independent meshing steps and HDF compression
  for a 1.5× speedup on benchmarked inputs of 1 s or longer with byte-identical
  output.

### Packaging and licensing

- **License.** MIT (`LICENSE`, William M. Katzenmeyer). `Cargo.toml` declares
  `license = "MIT"`, and Python wheels include `LICENSE`,
  `THIRD_PARTY_NOTICES.md`, and `licenses/**/*` (PEP 639).
- **Crate and wheels.** Published as `ras-commander-fast-mesh` on crates.io
  (source, README, CHANGELOG, license/notices, and helper digest only) and as
  Windows x86-64 (`win_amd64`) and Linux x86-64 (`manylinux_2_28_x86_64`)
  wheels on PyPI bundling the executable with static HDF5 (`hdf5` feature) and
  `ras-commander-fast-hdf` `0.5` (lockfile `0.5.1`).
- **Reproducible `netpow32.exe` helper (Windows).** No binary is committed.
  `tools/netpow/build_netpow32.py` builds `NetPow.cs` deterministically from
  pinned, SHA-512-verified NuGet packages (`Microsoft.Net.Compilers.Toolset`
  4.14.0 and `Microsoft.NETFramework.ReferenceAssemblies.net48` 1.0.3) and
  verifies the output against the pinned SHA-256 (`83bf5107…14a3`). The Windows
  wheel installs the helper beside the engine so default installs resolve the
  x86 `Math.Pow` band without `FAST_MESH_NETPOW32`.
- **Acceptance driver.** `tools/e2e_acceptance.py` preserves mapped drive
  letters for run directories rather than resolving them to UNC paths (closes
  known gap EXP-06).
- **Release automation.** CI, wheel builds, SBOM sanitization, GitHub Release
  creation, crates.io and PyPI publishing, and post-upload install smoke tests
  run on CLB self-hosted Windows and Linux runners.

### Qualification summary

- **Tests and lints:** `cargo test --locked --features hdf5`,
  `cargo test --locked`, `cargo fmt --check`, and
  `cargo clippy --all-targets -D warnings` pass.
- **Reference fixtures (`legacy-compare`):** 93 fixtures with mesher inputs
  pass stored- and generated-seed checks (`legacy_matches_reference_topology`).
- **RAS2025 controls:** 134 native RAS2025 projects read; facepoints match bit
  for bit on 129, with documented exceptions unchanged.
- **`mesh --repair`:** from generated seeds, the 1.5M-cell BLE area and its
  low-detail build reproduce all 15 HEC-RAS 7.0.1 tables and seeds; the nine
  BaldEagle and San Gabriel `GeomMesh.generate` areas reproduce RAS Commander's
  repair decisions and final seeds (San Gabriel 505 with
  `--repair-polygon-budget 0`; default adds the documented post-compile
  removal).
- **Expanded corpus (34 areas):**
  - Stored seeds (`hec701-exact`): 32/34 match all 15 native tables; the two
    documented residuals are LBSG_503 (13/15) and the 1.05M-cell regional-watershed area
    (11/15, L701-21).
  - Generated seeds: 4 reproduce HEC-RAS's stored mesh, 28 differ as expected
    where stored seeds were not written by RAS Mapper 7.0.1, and 2 are refused
    (imported seeds `NoSeedSpacing` and one BLE case).
  - `ras2025-exact`: meshes all 32/32 areas under the 600k-cell cap with no
    `source-hdf-skipped`.
  - Output is identical at 1 and default thread counts across all runs.

### Known limitations

- **FC-05:** short, strongly curved RAS2025 channel regions can fail to mesh on
  both quad paths.
- **EXP-05:** on non-Windows hosts, `mesh --out-dir` publishing is not
  race-free against a directory created at the destination after the preflight
  check.
- `hec701-fast`, `ras2025-fast`, and `rascmdr-7x` are outside this release.
- See [known gaps](docs/known-gaps.md) for qualification limits and remaining
  work.
