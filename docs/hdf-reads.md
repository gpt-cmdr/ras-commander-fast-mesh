# Geometry HDF reads (pure Rust)

Status 2026-11-22. Every HEC-RAS geometry HDF read in fast-mesh goes through CLB's pure-Rust,
read-only HEC-RAS HDF engine, [`ras-commander-fast-hdf`](https://github.com/gpt-cmdr/ras-commander-fast-hdf)
(crates.io `=0.5.0`, default features off, feature `hdf`), which decodes HDF5 with the pure-Rust
[`hdf5-reader`](https://crates.io/crates/hdf5-reader) 0.12.1. No HDF5 C library is involved in
reading. Writing still uses the bundled HDF5 C library (`hdf5` feature); see
[hdf-writer.md](hdf-writer.md) and, for the pure-Rust write path, [hdf-write-path.md](hdf-write-path.md).

| Cargo feature | Reads | Writes | C build |
|---|---|---|---|
| (default) | none | none | no |
| `hdf` | `export::reader` (pure Rust) | none | no |
| `hdf5` | as `hdf` (implied) | `export::writer` (HDF5 C) | yes |

## What is read

All in `src/export/reader.rs`:

| Function | Reads | Used by |
|---|---|---|
| `read_area` | `Geometry/2D Flow Areas/Attributes` (compound), `Cell Info`/`Cell Points`, `Polygon Info`/`Polygon Points`, the 16 per-area mesh datasets, root `File Version`/`Units System`, area `Data Date`/`Version` (strings) and `Extents` (f64) attributes | `export --into`/`.hdf` input, `conform-hdf`, `face-centric-export --into` settings, writer read-back (`verify_area`), pipeline read-back and source-HDF checks |
| `read_shared_tables` | `Attributes` rows with every setting, each row's seeds and polygon | replace mode (`replace_*_in_copy`) |
| `read_features` | `<group>/Attributes` (compound; strings trimmed, numbers, others null) and `<kind> Info`/`Parts`/`Points` | breaklines, refinement regions and structure centerlines for `legacy_701` (`pipeline::lines`) |
| `read_projection`, `read_units_system` | root `Projection` (WKT) and `Units System` | standalone projection, units checks |
| `area_names` | `Attributes` names in row order | tools |

The engine returns stored values exactly or refuses; fast-mesh does not repair or fall back.
Numeric datasets must be stored as the element type read (i32, f32, f64) or one that widens to
it exactly (f32 to f64; i8, i16, u8, u16 to i32); anything else is refused, where the C library
would have converted it. Attributes read as numbers must be floating point. An absent attribute
reads as empty (as before); a present one the engine cannot prove (for example non-ASCII bytes in
an ASCII string) is an error, where the C reader returned an empty or lossy value. A compound
member that is a string or number but cannot be proven is an error; members of other classes
read as null, as before. None of these refusals occurs in the corpus below.

## Read equivalence (2026-11-22)

The old reader (HDF5 C through `hdf5-metno-sys`, `main` at `2bc4a6b`) and the new one were run
over the same files by `examples/hdf_read_dump.rs`, which hashes the Rust `Debug` text of
everything each function returns (floats print in shortest round-trip form, so equal text is
equal values) and records refusals. The baseline build added only `area_names` and
`read_shared_tables` (the replace-mode block of `writer.rs`, copied verbatim) so both builds
expose the same surface.

Files: every `*.g##.hdf`, `*.p##.hdf`, `out.hdf` and `*.backup.hdf` under
a local evidence folder (fixtures, evidence, runs, including `fixtures\ras2025`) and
a local evidence folder (including `corpus\hdf` and the `linecross` runs), deduplicated by
SHA-256: **555 unique files, 3.8 GB**, written by HEC-RAS 6.x/7.0.1, RAS Mapper and fast-mesh.

| Item | Identical | Both refused | Different |
|---|---|---|---|
| `area_names` | 538 | 17 (no 2D areas) | 0 |
| `read_area` | 564 areas | 3 (areas without a mesh) | 0 |
| `read_shared_tables` | 538 | 17 | 0 |
| `read_features` (3 tables per file) | 1665 | 0 | 0 |
| `read_projection` | 555 | 0 | 0 |
| `read_units_system` | 555 | 0 | 0 |

Reference fixtures: `examples/hdf_fixture_check.rs` reads each fixture's source HDF (found by
the fixture's `provenance.source_sha256`) and compares the 16 mesh tables, `cell_count`, seeds,
perimeter, polygon, `Attributes` settings, `File Version` and `Units System` with what the
fixture recorded (exported by h5py). Fixtures in `inputs-v3`, `inputs-v4`, `inputs-v5-seedgen`
and `linecross\fx5`: 86 files, 80 with their source on disk.

- 79 match value for value.
- 1 differs by design: `inputs-v5-seedgen\sg_e_bl_mp\rasmapper` records the seeds RAS Mapper
  wrote to the `.g01` text, not the file's placeholder `Cell Points` (its provenance note says
  so). Old and new readers give the same value for that file.
- 6 (`inputs-v4\ras701-experiments-v3`) have no source with the recorded hash on disk any more.

## Outputs unchanged (2026-11-22)

Release builds of `main` (`2bc4a6b`) and this change (`--features hdf5`, same toolchain) were run
side by side, and every output file was compared byte for byte. A difference is allowed only
inside a timestamp: the HEC `Data Date` (`ddMmmyyyy HH:MM:SS`) or the 4-byte seconds of an HDF5
version 1 "object modification time" message (type 0x0012).

| Suite | HDF outputs | Identical | Identical except timestamps | Different | Other outputs |
|---|---|---|---|---|---|
| the corpus harness, all 32 cases (replace and standalone) | 62 | 30 | 32 | 0 | 64 identical |
| `gencmp.py` commands, 9 cases (HDFs kept) | 9 | 0 | 9 | 0 | 9 identical |
| RAS2025 parity inputs, `face-centric-export` (fixed `--data-date`), standalone for all 117 distinct inputs plus `--into` (replace in a copy of `hec_chip_g01`) for the 6 repository inputs | 123 | 40 | 83 | 0 | n/a |

Per-case chain verdicts against HEC-RAS 7.0.1 are identical between the two builds (27 of 32 at
15/15 tables; the other five are the RAS Mapper-numbered references and `stored_sg503_g04`, as on
`main`). `face_centric_parity` (`FAST_MESH_RAS2025_DIR`), `hdf_export` with
`FAST_MESH_REFERENCE_DIR`/`FAST_MESH_GEOMETRY_HDF`, `reference_conformance` and
`pipeline_mesh::real_project_from_env` (`hec_chip_g01`, `FAST_MESH_E2E_EXPECT_EXACT=1`) pass.

The comparison scripts and outputs are kept outside the repository at
a local evidence folder (`full-old.tsv`, `full-new.tsv`, `full-compare.json`,
`fixture-check.txt`, `*-bytecmp.json`).

## Notes for fast-hdf upstream

Nothing fast-mesh reads is missing from `ras-commander-fast-hdf` 0.5.0: attributes (typed, with
raw bytes), compound tables (`simple_compound`), fixed strings, the `Projection` attribute and
numeric datasets with shape and chunk metadata are all there. Two non-blocking gaps:

1. **Non-ASCII bytes in an ASCII-declared compound string member.** `simple_compound` returns the
   whole column as `MetadataValue::Unsupported` ("non-ASCII byte in ASCII metadata; raw bytes
   retained"), but the raw member bytes are not public (`simple_compound_with_raw` is
   `pub(crate)`; `CompoundColumn` has no `raw_bytes`). HEC-RAS stores user-typed names
   (breaklines, regions, structures, areas) in ASCII-declared fields, so a Windows-1252 name
   would make a whole feature table unreadable, with no way for the caller to apply an
   explicit, recorded decoding policy. Proposal: expose each column's exact stored bytes (as
   `TypedAttribute::raw_bytes` already does for attributes), or make `simple_compound_with_raw`
   public. Not seen in the 555-file corpus; fast-mesh refuses such a table today.
2. **No path-existence query.** Testing whether `Geometry/Structures/Centerline Info` exists
   takes one `group_members` call per path component (`reader::Hdf::exists`), because the
   dataset readers report absence as an error. A `kind_of(path) -> Option<Group | Dataset>`
   (or `exists`) would make optional tables a single call.

## Running the checks

```text
cargo run --release --features hdf --example hdf_read_dump -- LIST.txt OUT.tsv [FULL_DIR]
cargo run --release --features hdf --example hdf_fixture_check -- FIXTURES.txt HDFS.txt
```

Build the same `hdf_read_dump` against another revision (for example a C-reader baseline) and
compare the two TSVs: equal SHA-256 per item means equal values.
