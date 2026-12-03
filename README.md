# ras-commander-fast-mesh

[![CI](https://github.com/gpt-cmdr/ras-commander-fast-mesh/actions/workflows/ci.yml/badge.svg)](https://github.com/gpt-cmdr/ras-commander-fast-mesh/actions/workflows/ci.yml)
[![crates.io](https://img.shields.io/crates/v/ras-commander-fast-mesh.svg)](https://crates.io/crates/ras-commander-fast-mesh)
[![PyPI](https://img.shields.io/pypi/v/ras-commander-fast-mesh.svg)](https://pypi.org/project/ras-commander-fast-mesh/)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)

Standalone Rust mesh generation for HEC-RAS 7.x projects. Experimental, research-stage software: not for
regulatory or design use without independent review of every result.

## Install

Wheels are published on [PyPI](https://pypi.org/project/ras-commander-fast-mesh/) for Windows x64
(`win_amd64`, bundling the verified `netpow32.exe` helper) and Linux x86_64
(`manylinux_2_28_x86_64`). The Rust crate is published on
[crates.io](https://crates.io/crates/ras-commander-fast-mesh).

```bash
# Python wheel (standalone executable)
pip install ras-commander-fast-mesh

# With RAS Commander (opt-in experimental engine; HEC-RAS remains the default)
pip install "ras-commander[fast-mesh]"

# Rust CLI or library from crates.io
cargo install ras-commander-fast-mesh --features hdf5
cargo add ras-commander-fast-mesh
```

See the [RAS Commander Mesh Engine guide](https://rascommander.info/ras/native-engine/#mesh-engine)
and [validation guide](https://rascommander.info/ras/user-guide/fast-mesh-validation/) for
project-level qualification and approval.

Two planned modes share one topology model and one 7.x export backend:
- `legacy_701`: recreate the documented cell-centric HEC-RAS 7.0.1 meshing behavior.
- `face_centric`: recreate the documented RAS2025 conceptual/face-centric meshing behavior, targeting **7.x output only**.

Neither mode requires HEC-RAS, Python, GDAL, or RAS Commander to generate meshes. RAS2025 is an algorithm reference, not an output target. Exact mesh equivalence is a research objective, not an established capability. `legacy_701` v3 follows HEC-RAS 7.0.1's mesh construction and its triangulation order, enforcing breaklines and structure lines, and RAS Mapper 7.0.1's seed generation. From HEC-RAS's stored seeds it reproduces all 29 reference areas, 5 new HEC-RAS 7.0.1 test areas and two eBFE-derived areas (191,810 and 1,511,766 cells) exactly cell for cell. On every RAS Mapper 7.0.1-generated test area its seeds match RAS Mapper's in order. A 1.5M-cell area meshes in about 30 s. `legacy_701` v4 also numbers the mesh as HEC-RAS 7.0.1 does: faces, facepoints, ghosts, face directions and facepoint fans. It emulates the x87 arithmetic `Ras.exe` uses for areas of up to 5500 cells. On 35 reference areas every HDF connectivity and coordinate table is byte-identical to HEC-RAS's. Through HEC-RAS 7.0.1, locked `mesh` output on Muncie and BaldEagle g10 gives preprocessed geometry and plan results byte-identical to HEC-RAS's own mesh. See [legacy-mesher](docs/legacy-mesher.md) for the evidence and the open gaps. `mesh --repair` (opt-in) ports RAS Commander's seed and perimeter repairs; on the 1.5M-cell eBFE area and RAS Commander's repaired test areas it makes RAS Commander's decisions (see [mesh-repair](docs/mesh-repair.md)). A HEC-RAS 7.x geometry HDF writer (feature `hdf5`) exports 2D meshes; HEC-RAS 7.0.1 keeps an exported mesh when the area is locked (see [hdf-writer](docs/hdf-writer.md)).

See [research](docs/research.md), [architecture](docs/architecture.md), [roadmap](docs/roadmap.md), and the [HDF schema inventory](docs/hdf-schema-inventory.md).

Every known gap (residuals, unmodelled and unqualified behaviour, limits, infrastructure and RAS Commander dependencies) is registered in [known gaps](docs/known-gaps.md), one GitHub issue per gap (label `known-gap`).

On the integrated `legacy-701-integration` branch (v5, line crossings, exact seed generation and repair), every HEC-RAS 7.0.1 corpus area except one is byte-identical from its stored seeds. From geometry text, `mesh --seeds generated --repair` reproduces RAS Commander's `GeomMesh.generate` seeds and repairs, and HEC-RAS 7.0.1's mesh byte for byte, on every corpus area whose seeds came from it, including the 1.5M-cell eBFE area. Corpus qualification against HEC-RAS 7.0.1 (HEC 7.0 examples and eBFE models, 11 to 1,511,766 cells) and timing: [corpus-results](docs/corpus-results.md) and [benchmarks](docs/benchmarks.md).

Current capability: a shared topology model and an in-memory derivation of 7.x connectivity tables. It also provides an independent mesh validator and conformance checks against HEC-RAS-written reference meshes.

```text
cargo test --locked
python -I tools/export_reference_fixture.py <geometry.g##.hdf> <fixture_dir>   # read-only; needs h5py
cargo run --release -- conform  <fixture_dir>/<file>.json
cargo run --release -- validate <fixture_dir>/<file>.json
cargo run --release -- legacy-compare <fixture_dir>/<file>.json                # schema v2-v4 fixtures
cargo run --release -- legacy-compare <fixture.json> --seeds generated         # mesh from RAS Mapper 7.0.1 seed rules
cargo run --release -- legacy-compare <fixture.json> --seeds centers           # mesh from HEC's cell centres (its TIN input)
cargo run --release -- legacy-compare <fixture.json> --enforce-region-boundaries   # RAS Mapper's own line set
cargo run --release -- legacy-compare <fixture.json> --hec-host ras-mapper  # RAS Mapper's (64-bit) arithmetic; default ras-exe
cargo run --release -- settings <geometry.g##>                                  # parsed 2D mesh settings
FAST_MESH_REFERENCE_DIR=<fixture_dir> cargo test --locked                      # corpus conformance
cargo run --release --features hdf5 -- export <g##.hdf|fixture.json> --area <name> --out <file.hdf> [--into <g##.hdf>] [--locked]
```

Python packaging: `pyproject.toml` builds a maturin `bindings = "bin"` wheel that installs the
`ras-commander-fast-mesh` executable with the `hdf5` feature (plus the pinned `netpow32.exe`
helper on Windows). RAS Commander drives it as a subprocess (`--version`, `capabilities`,
`--json-errors`, `mesh`). Published wheels are on
[PyPI](https://pypi.org/project/ras-commander-fast-mesh/) and in
[GitHub Releases](https://github.com/gpt-cmdr/ras-commander-fast-mesh/releases). See
[integration](docs/integration.md) for the subprocess contract. To build a wheel locally from
source:

```text
python -I tools/netpow/build_netpow32.py           # Windows: the pinned netpow32.exe, built reproducibly
python -I scripts/stage_wheel_data.py              # wheel .data: that helper on Windows, empty elsewhere
python -m maturin build --release --out dist        # maturin 1.16.0; needs CMake and a C compiler
python -m pip install --no-index --no-deps --find-links dist ras-commander-fast-mesh
python -I tools/smoke_engine_wheel.py
```

Keep fixtures outside the repository.

## Known limitations

- **Short, strongly curved RAS2025 channel regions can fail to mesh** (`FC-05`). In a stress run,
  3 of 120 random single-region channels, 1.5 to 2.3 widths long with a meander amplitude of 1.3
  to 1.5 widths, failed on both quad paths with a folded or non-convex cell. Whether RAS2025
  meshes them is not known.
- **On Linux and other non-Windows hosts, `mesh --out-dir` publishing is not race-free**
  (`EXP-05`). The project copy is published with one directory rename. POSIX `rename` replaces an
  empty directory that another process creates at the destination after the preflight check.
  Windows refuses it.

Every other gap (parity residuals, limits, infrastructure) is in [known gaps](docs/known-gaps.md).

## License

MIT; see [LICENSE](LICENSE). Bundled third-party components are listed in
[THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md).

RAS Commander and this engine are independent open-source projects. They are not affiliated
with, endorsed by or supported by the U.S. Army Corps of Engineers Hydrologic Engineering
Center (HEC).
