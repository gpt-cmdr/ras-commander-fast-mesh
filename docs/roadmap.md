# Research and implementation milestones

The product plan (official-equivalent, fast and RAS Commander mesher profiles) is in [product-roadmap.md](product-roadmap.md).

1. Freeze reference versions: 7.0.1 and a specific RAS2025 build. The latter is not selected yet.
2. Obtain public reference mesh exports and record provenance/hashes. Inspect real HDF datasets, types, dimensions, indexing, sentinels, orientation and lock metadata. No fixtures have been acquired yet.
3. Specify input and topology schemas; implement independent validators before production meshing.
4. Legacy prototype: deterministic seed grid, refinement precedence, paired breakline seeds, robust triangulation/Voronoi, clipping and short-face cleanup. Qualify individual controls against retained references.
5. Face-centric prototype: planar arc/node topology, intersection handling, arc discretization and constrained triangular regions; add Cartesian regions and channel quads with triangle transitions. Qualify each supported control.
6. Build and independently read back a shared 7.x mesh exporter using the observed schema. Confirm the 7.0.1 import contract; do not infer it solely from a version-6 titled manual.
7. Demonstrate standalone generation with HEC-RAS unavailable; separately qualify import and solver usability when authorized.
8. Measure bounded CPU/RAM and reproducibility on a hashed corpus before optimization and speed claims. Add optional Python integration afterward.

Open work is tracked in [known-gaps.md](known-gaps.md): every known gap of both meshers, the export pipeline, infrastructure and release, and the RAS Commander pull requests the validation relies on, each with a `known-gap` issue. The status notes below record history; the register is the current list.

Status 2026-11-22 (`legacy-701-integration`): v5, the line-crossing rules, exact seed
generation and `mesh --repair` are merged and requalified on the corpus
([corpus-results.md](corpus-results.md)).
- Stored seeds: every HEC-RAS 7.0.1 corpus area is byte-identical in all 15 datasets except
  LBSG_503 (13 / 15).
- End to end from geometry (`--seeds generated --repair`, and `--numbering rasmapper` for
  RAS Mapper references): byte-identical to HEC-RAS 7.0.1's stored mesh on all 15 areas whose
  seeds came from RAS Commander's `GeomMesh.generate`, including both eBFE Cummins2D builds.
  The seeds equal HEC-RAS's.
- Closed the same day: HEC-RAS's text read, in-memory repair seeds with centre-based text,
  RAS Mapper numbering, float32 cell sizes, multi-part breaklines from the HDF, RAS Mapper's
  near-duplicate bad indexes, and the post-compile polygon step as an option
  (`--repair-polygon-budget`).
- Open: LBSG_503's line point; `--repair` speed (657 s at 1.5M cells).

Status 2026-11-21 (legacy_701 v5): the inputs v4 refused are built as HEC-RAS 7.0.1 builds
them.
- Disconnected clipped cells: HEC's single face list, its perimeter checks replayed on its
  own TIN, and its error returned. HEC-RAS always rejects such meshes; verdict and cells
  equal RAS Mapper 7.0.1's on 383 sweep draws and three `Ras.exe` runs. eBFE Cummins2D at
  1.5 M cells from generated seeds gives HEC's error and cell.
- Holes and multi-part perimeters (`generate_with_parts`): a hole mesh equals RAS Mapper's
  bit for bit; disjoint parts give HEC's `DisconnectedGraphs`.
- Weise_2D is byte-identical (the x87 TIN frame and in-circle storage model): all 36
  reference areas match HEC-RAS in all 15 datasets.
- Fixture comparison accepts multi-part perimeters; HEC's nearest-point fallback is
  implemented from the segment primitive.
- Open: holes through `Ras.exe`, which needs keyhole-ring authoring in RAS Commander;
  two-part perimeters have no `.g##` form. See
  [legacy-mesher.md](legacy-mesher.md#residuals-v5).

Status 2026-11-21 (legacy_701 v4): `legacy_701` writes HEC-RAS 7.0.1's own numbering.
- The facepoint, face and ghost order, face directions, ring starts and facepoint fans are
  HEC's.
- Coordinates use HEC's formulas, and the x87 arithmetic of `Ras.exe`'s in-process meshing
  (up to 5500 cells) is emulated.
- On 35 reference areas every HDF connectivity and coordinate table is byte-identical to
  HEC-RAS's. Weise_2D (SI) is the exception.
- HEC-RAS 7.0.1 acceptance with locked meshes: see
  [legacy-mesher.md](legacy-mesher.md#hec-ras-701-runs-v4).
- Open: Weise's centres, disconnected clipped cells (HEC's construction documented, not
  implemented), and `Math.Pow` emulation.

Status 2026-11-21 (legacy_701 v3): milestone 4 is complete for single-part perimeters on the qualified controls; milestone 8 has started for `legacy_701`.
- HEC-RAS 7.0.1's triangulation order is emulated, so facepoint creation, magnetization, the perimeter split and the collapse selection follow HEC's order. All 29 v2 reference areas are exact from stored seeds.
- Refinement-region boundaries are not enforced mesh lines in HEC-RAS's saved-point compile; RAS Mapper's own behavior is kept as an option.
- Newly qualified with HEC-RAS 7.0.1 runs: non-default region settings, RAS Mapper's region-ring enforcement, a RAS Mapper regeneration of g11 Upper 2D Area, and Ras.exe's compile from text.
- Corpus beyond the HEC examples: eBFE-derived HUC 12090301 areas of 191,810 and 1,511,766 cells are exact.
- Milestone 8: perimeter queries are indexed and mesher time grows about linearly (28 s and 2.8 GB peak for 1.5M cells, end to end).
- Implemented but not qualified: SA/2D connection lines and the hexagon option in seed generation, and multi-part refinement regions.
- Open: multi-part breaklines (no authoring API), holes, multi-part perimeters, disconnected clipped cells. See [legacy-mesher.md](legacy-mesher.md).

Status 2026-11-21 (legacy_701 v2): milestone 4 is largely complete for single-part perimeters.
- The default pipeline follows HEC-RAS 7.0.1's construction: short faces are never built, interior facepoints come from the lowest-index cell, perimeter cells split iteratively, and facepoints are magnetized onto breaklines, refinement-region boundaries and structure centerlines. Short-face collapse runs in passes.
- RAS Mapper 7.0.1's seed generation is implemented: near/far rows, near repeats, line ends, blanking, clearing buffers and refinement regions.
- Results: 25 of 29 reference areas are exact from stored seeds. On eight `GeomMesh.generate` experiments the seeds are reproduced point for point; see [legacy-mesher.md](legacy-mesher.md).
- Open: HEC's TIN-dependent face order (the remaining 2–16 cell residuals), SA/2D lines and non-default region line settings in seed generation, the hexagon option, multi-part breaklines, holes and multi-part perimeters.

Status 2026-11-20 (later): milestone 4 has started. The `legacy_701` v0 prototype rebuilds HEC-RAS 6.2/6.3 meshes from their stored seeds and perimeter. On three of five reference areas it reproduces every cell within 2.4e-10 ft; see [legacy-mesher.md](legacy-mesher.md). Seed generation, breakline enforcement and refinement regions remain open.

Status 2026-11-20: milestone 2 is partly complete and milestone 3 has started. See [hdf-schema-inventory.md](hdf-schema-inventory.md). The shared topology model, in-memory 7.x connectivity-table derivation, validator and conformance harness exist. They agree with HEC-written tables on five distinct 6.2/6.3 meshes. Next: obtain a 7.0.1-written geometry HDF (requires authorized RAS Commander execution) and extend the corpus to breaklines, refinement regions, holes and SI units. After that, the legacy seed-grid/Voronoi prototype can be scored with `conform` and `validate`.

Original first deliverable: a schema inventory from a public exported mesh plus a minimal topology validation fixture. Open questions include exact parity scope, RAS2025 reference build, clipping/cleanup tolerances, topology healing, region size functions, quad algorithms, supported 7.x subversions, hydraulic-table ownership and third-party geometry dependency selection.

## Initial dependency review

2026-11-20: scaffold has no external Rust dependencies or Python environment changes. Local compiler: rustc/cargo 1.99.1. No dependency version upgrades or latest-compatible claims. Review official releases, licenses and robustness before selecting triangulation, predicates, clipping and HDF writing libraries. No inherited dependency pins were copied.

2026-11-20: added `serde` and `serde_json` (MIT/Apache-2.0, resolved 1.0.229 / 1.0.154) solely to read JSON reference fixtures. Geometry predicates remain hand-written f64 code; robust predicates are required before construction algorithms rely on them.

2026-11-20 (legacy_701 v0): added two geometry dependencies, both MIT OR Apache-2.0, pinned to the current crates.io releases checked that day:

- `robust` 1.2.0 (georust, released 2025-05-10): Shewchuk adaptive-precision `orient2d`. It has no dependencies. The legacy mesher uses it for every predicate (perimeter crossings, point-in-polygon, separation side tests). `src/geom.rs` validator predicates remain f64.
- `spade` 2.15.1 (released 2026-03-24; 2.13–2.15 shipped through 2025, so it is actively maintained), `default-features = false, features = ["std"]`: Delaunay triangulation with robust predicates. `bulk_load_stable` keeps vertex index equal to seed index, so the result is deterministic and seed-addressable. It also provides constrained Delaunay for later breakline work. It adds `robust`, `num-traits`, `smallvec` and `hashbrown` (MIT/Apache-2.0) to the tree.
- Considered and not adopted: `geo` (its boolean-ops clipping is broader than needed and pulls a large dependency tree), and `delaunator` (no constrained mode, f64 predicates). Voronoi construction and perimeter clipping are written in this crate (`src/legacy/`), so their tie-breaking stays under our control.

2026-11-21 (HDF writer, milestone 6): the HEC-RAS 7.x writer and reader live behind the optional `hdf5` cargo feature, so the default build gains no dependencies. See [hdf-writer.md](hdf-writer.md).

- Selected: `hdf5-metno-sys` 0.12.5 (MIT OR Apache-2.0, maintained by MET Norway as the successor to the unmaintained `hdf5`/`hdf5-sys` 0.8 line). It is used with the `static` and `zlib` features: `hdf5-metno-src` 0.10.4 builds the bundled HDF5 2.2.0 C library (HDF5 BSD-style license, `ext/hdf5/LICENSE`), and `libz-sys` builds zlib (zlib license), so no system HDF5 install is needed. Building needs a C compiler and CMake; on Windows the Visual Studio Build Tools CMake works. The first build takes about 10 minutes; the dev profile builds the C library as Release so it links the same C runtime.
- The crate talks to the C API directly through a small safe wrapper (`src/export/h5.rs`) instead of the high-level `hdf5-metno` 0.15.1 crate. HEC-RAS needs NULLTERM fixed-length strings of run-time length, packed compounds with exact offsets and the RAS Mapper chunk layout. `hdf5-metno` writes fixed strings NULLPAD with compile-time lengths and pulls in `ndarray`. All calls hold the sys crate's re-entrant `LOCK`.

2026-11-22 (pure-Rust reads): every geometry HDF read moved from the HDF5 C library to CLB's pure-Rust, read-only `ras-commander-fast-hdf` (`=0.5.0`, default features off, feature `hdf`; HDF5 decoding by `hdf5-reader` 0.12.1). The new `hdf` cargo feature carries the reader alone, with no C build; `hdf5` (the writer) implies it, and `h5.rs` keeps only writing. Old and new readers return identical values on 555 corpus and evidence HDFs and the reference fixtures, and outputs are byte-identical except timestamps: [hdf-reads.md](hdf-reads.md). Writing stays on the C library for now; the pure-Rust write path is researched in [hdf-write-path.md](hdf-write-path.md).
- Considered and not adopted: pure-Rust writers (`hdf5-pure`, `rust-hdf5`, `hdf5-writer`, `hdf5-no-c`, `hdf5-rust`). Replace mode must edit a copy of an arbitrary HEC-RAS file in place: unlink and recreate groups, rewrite a compound dataset, and keep every other object byte for byte. Those crates are young and their in-place editing and compatibility with HEC-RAS's HDF5 1.10-era reader are unproven; the reference C library carries none of that risk.
- Files are written with library-version bounds earliest..v1.8 (superblock 0), so HEC-RAS 7.0.1 reads them (verified, see hdf-writer.md).
- `serde_json` now enables `float_roundtrip`, so fixture coordinates parse bit-exactly.

2026-11-21 (Python wheel packaging, see [integration.md](integration.md#packaging-implemented-following-fast-map)): no Rust dependency was added or changed; `Cargo.lock` is unchanged. Build and CI tools reviewed against their official release notes that day:

- `maturin` 1.16.0 (released 2026-10-29, the current release; MIT OR Apache-2.0), the PEP 517 build backend, pinned in `pyproject.toml` and the wheel workflow. The [1.16.0 notes](https://github.com/PyO3/maturin/releases/tag/v1.16.0) contain no changes to `bindings = "bin"` wheels. They add a rustls update for RUSTSEC-2026-0285, Linux platform-policy updates and PEP 639 `License-File` fixes. It supersedes 1.15.0 (2026-08-24), which fast-map pins and the earlier plan named. `license-files` (PEP 639) places the notices under `.dist-info/licenses/`.
- Rust 1.100.0 (the current stable; its rustc build is dated 2026-11-09) is pinned in the wheel workflow. The local build and tests used 1.99.1. `ci.yml` keeps `stable`.
- GitHub Actions in the new workflow use the current majors: `actions/checkout` v7 (v7.0.1, 2026-07-20), `actions/setup-python` v7 (v7.1.0, 2026-10-22), `actions/cache` v6 (v6.1.0, 2026-06-26) and `actions/upload-artifact` v7 (v7.0.2, 2026-10-07). `ci.yml` keeps its v4/v5 pins; aligning it is a separate change.
- The Linux wheel is built on a CLB Slurm lane without Docker, through `maturin --zig` (`ziglang` 0.15.2) with `--compatibility manylinux_2_28`; the glibc 2.28 floor is fixed by that flag. (The first plan used the `quay.io/pypa/manylinux_2_28_x86_64` image; CLB Linux runners have no Docker.)
- Rechecked the linked crates: `hdf5-metno-sys` 0.12.5 (2026-10-26), `hdf5-metno-src` 0.10.4 (2026-08-11) and `libz-sys` 1.1.33 (2026-11-10) are each the current crates.io release. They bundle HDF5 2.2.0 and zlib 1.4.
- `scripts/dependency_notices.py` and `tools/smoke_engine_wheel.py` use only the Python standard library.


2026-11-24 (source HDF projection qualification): retain `proj-wkt` 0.13.1
and its `proj-core` and `proj-epsg-format` 0.13.1 dependencies in the locked
`hdf5` build. The default and reader-only builds omit these crates. The
parser validates the CRS definition and exposes its projected horizontal axis
unit. Mesh generation uses the original coordinates and the writer copies the
qualified WKT text.

- A basic WKT scanner can extract a linear unit and balance brackets. It
  would miss CRS errors already covered by the review regressions, including
  a missing projection conversion and an unknown projection method. The
  existing dependency tree has no CRS parser. The pure-Rust parser avoids a
  native PROJ build or system PROJ requirement.
- All three archives record the same upstream commit dated 2026-11-02. The
  repository showed activity through 2026-11-02 when checked on 2026-11-24.
  `cargo info proj-wkt` identified 0.13.1 as current, with Rust 1.85 as the
  declared minimum. This is a young 0.x dependency. The lockfile and corpus
  regression tests bound the upgrade risk. [Upstream repository](https://github.com/roteiro-gis/proj-rust)
- The crates declare MIT OR Apache-2.0. The published archives omit their
  license files, so the wheel bundles both texts from the pinned upstream
  source and the PROJ copying notice for the generated registry.
  [License provenance](../licenses/upstream/proj-rust/SOURCE.md)
- The added numeric and platform support crates are locked transitives of
  this parser. The generated inventory records the versions and packaged
  texts for both wheel platforms. The review found MIT/Apache-compatible
  declarations for the added graph, including the Apache LLVM exception on
  the optional Linux platform support. [Wheel dependency inventory](../licenses/DEPENDENCIES.md)
