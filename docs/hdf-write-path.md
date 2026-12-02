# Pure-Rust geometry HDF writing: options and recommendation

Research, 2026-11-22. No code changed for writing: the writer still uses the bundled HDF5 C
library (`hdf5` feature, [hdf-writer.md](hdf-writer.md)); reads are pure Rust
([hdf-reads.md](hdf-reads.md)). The deciding test for any replacement is that HEC-RAS 7.0.1
accepts and keeps the mesh: 16/16 per-area tables preserved through geometry preprocessing and
in the plan HDF.

## What must be written, and who reads it

The writer emits exactly the subset in [hdf-writer.md](hdf-writer.md) and
[hdf-schema-inventory.md](hdf-schema-inventory.md): groups; chunked datasets with gzip level 1
and unlimited or fixed maximum dimensions (RAS Mapper's 64 KiB chunk rule); packed compound
`Attributes` tables (16-byte NULLTERM name, u8, f32, i32); fixed NULLTERM ASCII string attributes
(scalar and 1-D) and numeric attributes; and replace mode, which copies a HEC-RAS `.g##.hdf`,
unlinks and recreates one area group and the six shared tables, and keeps every other object.
The C wrapper bounds formats to `EARLIEST..V18`.

HEC-RAS 7.0.1 reads these files with two HDF5 versions (version strings in the installed DLLs,
checked 2026-11-22):

| Component | HDF5 |
|---|---|
| RAS Mapper / `RasProcess` (`HDF.PInvoke`), `bin64\hdf5.dll` | 1.10.6 |
| `x64\hdf5.dll`, used by `RasGeomPreprocess.exe` and `RasUnsteady.exe` | **1.8.11** |

So every object must be readable by HDF5 1.8.11: no superblock 3, and chunked datasets only
with a version 3 layout and a version 1 B-tree index (no Fixed Array, Extensible Array, Single
Chunk or v2 B-tree indexes, which are 1.10 features). An h5py probe of five HEC-RAS 6.2/7.0.1
geometry files found HEC's own subset to be even smaller: superblock 0, only version 1 object
headers, only symbol-table groups, hard links only, no dense attributes; i32/u8/f32/f64,
NULLTERM and SPACEPAD fixed strings, packed compounds, and 1-D bitfield attributes. Today's C
output (HDF5 2.2.0 from `hdf5-metno-src` 0.10.4, zlib 1.4 from `libz-sys`) is the same format
family because of the `EARLIEST..V18` bounds.

## Options surveyed

| Option | Writes HEC's format | Edits an existing file | Verdict |
|---|---|---|---|
| `hdf5-writer` 0.13.0 (roteiro-gis/netcdf-rust, the `hdf5-reader` author; released 2026-11-11) | No: superblock 2, version 2 object headers, compact links (1.8-readable, but not HEC's format) | No ("appending to or updating an existing file in place" is listed as not yet supported) | Standalone only, wrong format family; no in-place mode on its roadmap |
| `hdf5-pure` 0.48.0 (most mature: 61 releases, ~209k downloads) | No: superblock 2/3, version 2 headers; compressed chunked output needs 1.10 chunk indexes | Yes, but converts a symbol-table group on the edited path to the latest format | Breaks HDF5 1.8.11 readers (`RasUnsteady`) |
| `rust-hdf5` 0.7.13 | No: 1.10-era indexes | Adds datasets | No |
| `hdf5-no-c` 0.1.3 (one author, 4 months old) | Yes: superblock 0, v1 headers, symbol-table groups, v1 chunk B-trees | Append-style: re-serializes the whole metadata tree on every flush | Closest match, too young to depend on; useful as a cross-check |
| `consus-hdf5`, `hdf5-rust`, others | Partial or contiguous-only | No | Immature |
| `ras-commander-fast-hdf` | Read-only by design ("Nothing here writes HEC-RAS files"); no writer issue or roadmap item | n/a | No |
| terrio (`CLB-Engineering-Corporation/terrio`) `hecras` driver | Reads only, through `ras-commander-fast-hdf` 0.5.0 (pure Rust); its HEC-RAS output is GeoParquet. Its crate-private netCDF-4 encoder (`drivers/hdf5_write.rs`, 804 lines) writes superblock 2 / v2 headers and cannot open files | No | Reference for message encoding only |
| Purpose-built writer in fast-mesh for exactly this subset | Yes, by construction | See below | **Recommended** |

## Recommendation

Build a small earliest-format writer inside fast-mesh (for example `src/export/h5w/`) behind the
existing `Location`/`File` writer API, so `writer.rs` barely changes:

1. **Standalone writer** (≈1,400–1,600 lines plus tests; 2.5–3.5 engineer-weeks). Superblock 0;
   symbol-table groups (local heap, v1 B-tree, symbol nodes); version 1 object headers;
   dataspace, datatype (fixed-point, float, fixed string with padding/charset, packed compound),
   fill value, layout v3 (chunked with a v1 B-tree chunk index), filter pipeline (deflate, level
   1) and attribute messages. Deflate through `miniz_oxide` (`flate2` `rust_backend`), already in
   the dependency tree through the reader.
2. **Replace mode as an append-only relink** (≈600–900 lines; 1.5–2 weeks). Copy the source
   byte for byte; append the new area group, its datasets and the rewritten shared tables at end
   of file; for each group on the edited path (`/`, `Geometry`, `Geometry/2D Flow Areas`), write
   a new heap, B-tree and symbol nodes listing every entry (old entries keep their header
   addresses) and a new object header that copies the group's existing messages verbatim; then
   patch the superblock's root entry and end-of-file address. Every untouched source byte stays
   at its address (a stronger guarantee than today's C unlink-and-recreate). Refuse any source
   outside the probed subset (version 2 headers, dense attributes, superblock 2/3 on the edited
   path) instead of editing it. `hdf5-reader` 0.13 exposes the low-level superblock, object
   header, symbol-table, local-heap and B-tree parsers this needs (fast-hdf 0.5.0 pins 0.12.1).

Rejected: true in-place editing of arbitrary files (heap free lists, B-tree rebalancing, free
space reconstruction; 5–8 weeks, high corruption risk) and rewriting the whole file from a full
read (2–3 weeks, medium risk: every untouched HEC object would be re-encoded by our encoders).

**Effort: about 4–5.5 engineer-weeks** including validation and HEC-RAS runs. **Risk:
medium-low**; the main residual risk is an unseen HEC file variant, which the writer must detect
and refuse. Keep the C writer behind `hdf5` as an oracle until the gate below passes.

## Validation, and what "identical" can mean

Byte parity with today's C output is not achievable: compressed chunks come from stock zlib
level 1 today, and `miniz_oxide` (or zlib-ng-derived `zlib-rs`) emits different deflate streams;
object addresses, continuation blocks and modification-time messages also differ. Gates:

1. **Format conformance** on every output: superblock 0, version 1 headers only, symbol-table
   groups only, layout v3 with v1 B-tree, filter `deflate(1)`; parsed by `hdf5-reader`, h5py and
   HDF5 1.8-era tooling.
2. **Semantic identity with the C writer** on the chain, gencmp and RAS2025 cases: identical
   dtype encodings, shapes, maximum shapes, chunk shapes, filters, attribute names/types/bytes and
   order, and identical decompressed data; and the fast-hdf read-equivalence dump
   (`examples/hdf_read_dump.rs`) identical between C and Rust outputs.
3. **Preservation** (replace mode): every object off the edited path byte-identical at the same
   address as in the source.
4. **HEC-RAS 7.0.1 (deciding)**, through RAS Commander on copies of the example projects, locked
   areas (text `2D Locked=-1`, HDF `Locked=1`): geometry preprocessing succeeds, **16/16 mesh
   tables are kept** in the rebuilt geometry HDF and in the plan HDF, the plan computes, and
   results equal the C-written run's (identical meshes); plus one unlocked control.
