# ras-commander-fast-mesh

<p align="center"><img src="assets/ras-commander-fast-mesh_logo.svg" alt="RAS Commander Fast-Mesh: Native Rust Mesh Engine" width="450"></p>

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

## Profiles and status

The equivalence profiles share one topology model and one HEC-RAS 7.x export backend:
- `hec701-exact`: reproduces the cell-centric HEC-RAS 7.0.1 mesher and geometry HDF table numbering.
- `hec702-exact` (new in 0.2.0; alias `legacy_702`): the same mesher, writing the HEC-RAS 7.0.2
  geometry HDF envelope (root `File Version "HEC-RAS 7.0.2 October 2026"`). Use it for a
  standalone `--out-hdf` mesh handed to a 7.0.2 preprocessing chain.
- `ras2025-exact`: reproduces the conceptual/face-centric RAS2025 (build 0.1.0.5048) mesher, targeting **7.x output only** (RAS2025 is an algorithm reference, not an output target).

Neither profile requires HEC-RAS, Python, GDAL, or RAS Commander to generate meshes.

The `mesh` command writes a meshed project copy whose geometry HDF and geometry text agree on
the lock. With `hec701-exact` and `hec702-exact`, each area follows the `2D Locked=` of its
geometry text, and is not locked when the text has no such line. HEC-RAS keeps the mesh of a
locked area and rebuilds an unlocked one from its seeds during preprocessing. Pass `--lock` to
lock every meshed area in both places, whatever the text says:

```bash
ras-commander-fast-mesh mesh model.g01 --profile hec701-exact --seeds stored --out-dir out_dir --lock
```

`ras2025-exact` locks by default, because HEC-RAS cannot rebuild its mesh from seeds; `--no-lock`
unlocks with any profile. See [geometry lock](docs/profiles.md#geometry-lock).

When using the low-level `export` subcommand directly (feature `hdf5`), preserve the exported
mesh by locking both places with `export --locked` (HDF `Attributes.Locked`) and `set-locked`
(text `2D Locked=-1`; see [hdf-writer](docs/hdf-writer.md)).

`rascmdr-7x` (new in 0.2.0; reads [mesh tags](docs/mesh-tags.md)) is not a HEC-equivalence
profile. It makes a RAS2025-type mesh for HEC-RAS 7.x, not an official equivalent, and its
manifests always report `official_equivalent: false`.

Released **0.1.0** qualification baseline:
- **Reference fixtures (`legacy-compare`):** 93 fixtures with mesher inputs pass stored- and
  generated-seed checks.
- **Expanded HEC-RAS 7.0.1 corpus (34 areas, 11 to 1,511,766 cells):** 32 of 34 areas match
  all 15 native geometry HDF mesh tables byte for byte from stored seeds (`hec701-exact`),
  including the 1,511,766-cell public FEMA BLE area (`8.1 s` at 8 threads; 15/15 stored-seed
  on Windows and Linux, and 15/15 generated-seed with `--repair` on Windows). Two areas remain
  below 15/15 from stored seeds (one at 13/15 and one 1.05M-cell area at 11/15). All 32 areas
  under the 600k-cell cap mesh with `ras2025-exact`.
- **RAS2025 controls:** 134 native RAS2025 projects read (129 bit-exact facepoints, 5 with
  pinned documented exceptions) and 142 face-centric parity controls (1,704 compared fields)
  match.

Verify equivalence on your own project before relying on the engine. See
[legacy-mesher](docs/legacy-mesher.md), [mesh-repair](docs/mesh-repair.md),
[corpus-results](docs/corpus-results.md), [benchmarks](docs/benchmarks.md),
[mesh cost under local time stepping](docs/lts-mesh-cost.md),
[fine cells only where water collects](docs/corridor-mesh.md),
[research](docs/research.md), [architecture](docs/architecture.md),
[roadmap](docs/roadmap.md), and the [HDF schema inventory](docs/hdf-schema-inventory.md).

Every known gap (residuals, unmodelled and unqualified behaviour, limits, infrastructure and
RAS Commander dependencies) is registered in [known gaps](docs/known-gaps.md), one GitHub
issue per gap (label `known-gap`).

## Seed modes

- **Generated seeds (`--seeds generated`):** generates cell-center seeds directly from the
  geometry text following RAS Mapper 7.0.1's rules, with optional `--repair` (porting RAS
  Commander's seed and perimeter repairs).
- **Stored seeds (`--seeds stored`):** reuses the cell centers already stored in an existing
  geometry HDF (or geometry text cell centers). On qualified inputs, stored-seed runs on
  Windows match all 15 native HEC-RAS 7.0.1 geometry HDF mesh tables byte for byte.

### Windows and Linux equivalence

HEC-RAS takes squares and square roots with .NET Framework's `Math.Pow`, which is not always
the correctly rounded result. On about 0.1-0.2% of typical arguments it differs, by exactly
1 ulp (the last bit of the number).

- **Windows** asks the installed .NET Framework runtime for those values, so it uses the same
  arithmetic as HEC-RAS. The x86 values need the bundled `netpow32.exe` helper.
- **Native Linux**, and any other host without that runtime, uses the correctly rounded value.
  When a run needed a runtime value it could not get, the manifest reports
  `official_equivalent: false` and gives the reason. The mesh can still be identical.

On Windows, stored-seed runs match all 15 mesh tables for 32 of the 34 corpus areas. On native
Linux, one of those areas (the 1,511,766-cell public BLE area) has been checked, and it also
matches all 15. The rest of the corpus has not been run on Linux, from stored or generated
seeds. A last-bit difference usually changes nothing, but it can change which cells and faces
form. Its effect on computed water surfaces has not been measured. Use Windows, on a
processor with FMA3, when you need the HEC-RAS mesh exactly. The measurements, including the
worst case, are in
[known gap L701-18](docs/known-gaps.md#l701-18).

## Threading and performance

From `0.1.1`, when `FAST_MESH_THREADS` is unset, `fast-mesh` defaults to **`min(4, logical CPUs)`**
(4 threads on hosts with 4 or more cores, fewer on smaller hosts; in `0.1.0`, unset defaulted to all
logical CPUs). Setting `FAST_MESH_THREADS` to a non-negative integer overrides the default (`0` or
`1` runs single-threaded; values above 4 use the requested count); blank, negative, or non-numeric
values fall back to the capped default. Parallel stages preserve deterministic sequential reduction
order (`src/par.rs`), and the 15 geometry HDF mesh tables were verified **byte-identical across
`1, 2, 4, 6, 8` threads** on all six benchmarked areas (HDF5 container timestamps such as `Data Date`
still vary per run).

**4 threads is typically the best balance of performance and efficiency** on hosts with 4 or more
cores (fewer on smaller hosts). This is typical rather than universal, based on the
[2026-12-03 BLE benchmark](docs/benchmarks/2026-12-03-ble-thread-scaling.md) measured on a quiet
8-core Windows host (`87k–1.51M` cells, 15/15 byte-identical):

- **4 threads deliver 84%–98% of 8-thread speed** (`19.3×–33.0×` vs HEC-RAS 7.0.1 terrain-less
  preprocessing, compared with `22.5×–36.1×` at 8 threads).
- **Parallel efficiency is 36%–44% at 4 threads** (`36.1%–44.3%`) versus **19%–26% at 8 threads**
  (`18.8%–26.3%`).
- **Triangulation and HDF5 writes are serialized** (while HDF5 chunk precompression runs in
  parallel, triangulation and the HDF5 library writes run on one thread), limiting further
  speedups beyond 4 threads while peak memory remains flat from 2 to 8 threads.

```powershell
# PowerShell: defaults to min(4, logical CPUs) when FAST_MESH_THREADS is unset
ras-commander-fast-mesh mesh model.g01 --profile hec701-exact --seeds stored --out-dir out_dir

# Override explicitly (e.g., 8 threads)
$env:FAST_MESH_THREADS = "8"
ras-commander-fast-mesh mesh model.g01 --profile hec701-exact --seeds stored --out-dir out_dir_8t
```

```bash
# Bash / Linux: defaults to min(4, logical CPUs) when FAST_MESH_THREADS is unset
ras-commander-fast-mesh mesh model.g01 --profile hec701-exact --seeds stored --out-dir out_dir

# Override explicitly (e.g., 8 threads)
FAST_MESH_THREADS=8 ras-commander-fast-mesh mesh model.g01 --profile hec701-exact --seeds stored --out-dir out_dir_8t
```

## CLI and conformance commands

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
