# Third-party notices

The `ras-commander-fast-mesh` executable that the Python wheel installs is built with the
`hdf5` cargo feature. It statically links the following third-party code; the license
texts ship in the wheel (`licenses/`).

## HDF5 C library

HDF5 2.2.0, bundled by the `hdf5-metno-src` 0.10.4 crate and compiled from source into the
executable. Copyright 2006 by The HDF Group; Copyright 1998-2006 by The Board of Trustees
of the University of Illinois. Distributed under the HDF5 license (BSD-3-Clause style):
[licenses/dependencies/hdf5-metno-src-0.10.4/ext__hdf5__LICENSE](licenses/dependencies/hdf5-metno-src-0.10.4/ext__hdf5__LICENSE).

## zlib

zlib 1.4, bundled by the `libz-sys` 1.1.33 crate and compiled from source into the executable
(HDF5's deflate filter). Copyright (C) 1995-2026 Jean-loup Gailly and Mark Adler. zlib license:
[licenses/dependencies/libz-sys-1.1.33/src__zlib__LICENSE](licenses/dependencies/libz-sys-1.1.33/src__zlib__LICENSE).

## Rust crates

Every Rust crate linked into the executable, with its declared license and retained
license files, is listed in [licenses/DEPENDENCIES.md](licenses/DEPENDENCIES.md). They are
MIT, Apache-2.0, Zlib, Unlicense or Unicode-3.0 licensed (most `MIT OR Apache-2.0`);
`ras-commander-fast-hdf` (the pure-Rust HDF reader every geometry HDF read goes through) is
`MIT AND ISC`, ISC covering a vendored module that this build does not compile.
`hdf5-metno-sys` publishes no license file; its repository's MIT and Apache-2.0 texts are
retained in [licenses/upstream/hdf5-rust/](licenses/upstream/hdf5-rust/). Likewise
`hdf5-reader` and `hdf5-core` (pure-Rust HDF5 decoding, used by `ras-commander-fast-hdf`):
[licenses/upstream/netcdf-rust/](licenses/upstream/netcdf-rust/).
For the `proj-wkt`, `proj-core`, and `proj-epsg-format` crates, the retained
upstream license texts and registry provenance are under
[licenses/upstream/proj-rust/](licenses/upstream/proj-rust/).

`licenses/dependencies/` and `licenses/DEPENDENCIES.md` are generated from `Cargo.lock` by
`python -I scripts/dependency_notices.py`; CI runs it with `--check`, so a dependency
change without regenerated notices fails the wheel build.
