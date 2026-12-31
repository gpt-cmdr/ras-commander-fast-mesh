# Python integration plan: how RAS Commander would call fast-mesh

Status 2026-11-21: the engine side of the packaging exists; the RAS Commander side does not.
- `pyproject.toml` builds a maturin `bindings = "bin"` wheel that installs the
  `ras-commander-fast-mesh` executable built with the `hdf5` feature.
- `.github/workflows/wheels.yml` builds the Windows and manylinux_2_28 wheels and smoke-tests
  the installed wheel. It does not publish.
- The executable has `--version`, `capabilities` and `--json-errors`.

Nothing is published to PyPI, and RAS Commander has no fast-mesh API yet (proposal
[below](#proposal-the-ras-commander-side)). The `mesh` command
([e2e acceptance](e2e-acceptance.md)) is the integration surface.

## Recommendation

Ship fast-mesh to Python the way `ras-commander-fast-map` ships its engine:

- a **maturin wheel with `bindings = "bin"`**;
- the wheel installs the `ras-commander-fast-mesh` executable, built with the `hdf5` feature;
- RAS Commander drives it as a subprocess, with a versioned JSON contract.

PyO3 bindings are deferred (see [later](#later-an-in-process-pyo3-module)).

| | CLI in a `bindings = "bin"` wheel (recommended) | PyO3 extension module |
|---|---|---|
| HDF5 | Bundled static HDF5 2.2 lives in its own process. | Shares the process with h5py's HDF5 1.14 build. Two HDF5 runtimes in one process risk conflicts over global state, file locks and the error stack. |
| Failure isolation | A panic, abort or out-of-memory kills the child, not the notebook or MCP server. | It takes the interpreter down. |
| Long runs | Timeouts and cancellation are process control (`subprocess`, `psutil`), which RAS Commander already uses. | Needs GIL release and cooperative cancellation in Rust. |
| Contract | Command line + exit codes + `fast-mesh-run-manifest/v1` JSON. Testable without Python. | A Python ABI per version (abi3 helps), with NumPy array conversions. |
| Packaging | One executable per platform, with no Python ABI tag beyond `py3-none`. | A wheel per Python version, or abi3. |
| Precedent | `ras-commander-fast-map` (`ras2fim-batch`), `RasFim.get_engine_info()`. | None in the RAS Commander family. |

The CLI already does what an integration needs:
- It reads a project geometry and writes a **new project copy**, never modifying inputs.
- It validates the mesh and refuses to write on errors.
- It writes a manifest with hashes for audit trails.

## Packaging (implemented, following fast-map)

**`pyproject.toml`** at the repo root (abridged):

```toml
[build-system]
requires = ["maturin==1.16.0"]
build-backend = "maturin"

[project]
name = "ras-commander-fast-mesh"
dynamic = ["version"]            # Cargo SemVer is converted to PEP 440 for the wheel
requires-python = ">=3.10"
license-files = ["THIRD_PARTY_NOTICES.md", "licenses/**/*"]

[tool.maturin]
bindings = "bin"
strip = true
features = ["hdf5"]
locked = true
data = "target/wheel-data"
```

- The wheel is `ras_commander_fast_mesh-<version>-py3-none-<platform>.whl`. It contains
  the executable (under `.data/scripts/`), the notices and maturin's CycloneDX SBOM. The
  Windows wheel also contains the pinned x86 `Math.Pow` helper `netpow32.exe`, next to the
  executable under `.data/scripts/`. There is no Python module.
- `python -I scripts/stage_wheel_data.py` stages `target/wheel-data` before `maturin build`.
  maturin refuses to build without that directory. On Windows the script copies
  `target/netpow/netpow32.exe` after checking its SHA-256 against `netpow32.sha256`. That is
  the digest the engine compiles in and checks again before it uses the helper. Elsewhere
  the directory is empty.
- The helper is the repository's own `NetPow.cs`. No binary is committed:
  `tools/netpow/build_netpow32.py` compiles it reproducibly from pinned NuGet packages, each
  checked by its published SHA-512: the Roslyn compiler (`Microsoft.Net.Compilers.Toolset`)
  and the reference `mscorlib.dll` (`Microsoft.NETFramework.ReferenceAssemblies.net48`). It
  builds with `/deterministic` and fails unless the image equals the pinned SHA-256. CI and the wheel
  job build it on the Windows lane. It runs on the .NET Framework 4 runtime that Windows
  provides, and the wheel ships no .NET component.
- The notices install under `.dist-info/licenses/` (PEP 639). fast-map's `include =` puts
  them at the site-packages root instead.
- No project `license` is declared: the repository has no license yet (see below).
- **No Python helper.** fast-map ships none either. Engine discovery is a few lines of
  RAS Commander code (resolution order [below](#engine-contract)), and the executable
  describes itself (`--version`, `capabilities`). A helper module would add a Python ABI
  surface and a second place to keep in step.

**Third-party notices.** `THIRD_PARTY_NOTICES.md` covers the statically linked HDF5 2.2.0
and zlib 1.4 C libraries. `licenses/DEPENDENCIES.md` lists every Rust crate linked into the
executable, and `licenses/dependencies/` holds their license files.
- Both are generated from `Cargo.lock` by `python -I scripts/dependency_notices.py`. It
  follows normal dependencies only and skips proc macros, which are not linked.
- `hdf5-metno-sys` publishes no license file. Its repository's MIT and Apache-2.0 texts are
  retained in `licenses/upstream/hdf5-rust/`, with their source commit.
- The wheel workflow runs the script with `--check`.

**Wheel workflow** (`.github/workflows/wheels.yml`; runs on pull requests, `main` and
dispatch):
- Rust 1.100.0 and maturin 1.16.0 are pinned. maturin comes from pip, not
  `PyO3/maturin-action`, as fast-map's current CI does.
- In this public repository both jobs run on GitHub-hosted runners (`windows-latest`,
  `ubuntu-latest`).
- `linux-x86_64` uses no Docker. It builds with `maturin build --zig --compatibility
  manylinux_2_28`: zig (`ziglang` 0.15.2 from pip) links against glibc 2.28 and maturin
  checks the wheel's manylinux compliance. The bundled HDF5 C build needs CMake (from pip
  when the lane has none), and the engine needs no HEC-RAS. Only the cargo registry is
  cached: a cached `target/` would carry CMake caches that name another job's zig wrappers.
- Each job checks the notices, builds the wheel, and canonicalizes checkout-path
  identities in maturin's CycloneDX SBOM with `scripts/sanitize_wheel_sbom.py`.
  The sanitizer validates the dependency graph and updates the SBOM entry in
  `RECORD`. It rejects unknown local identities and preserves the other payloads.
- Each job installs the wheel into a fresh venv with `--no-index --no-deps` and runs
  `tools/smoke_engine_wheel.py`. The smoke test checks:
  - `--version` and `capabilities` against the installed distribution's version
    (for example engine SemVer `0.1.0-rc.2`, wheel PEP 440 version `0.1.0rc2`);
  - a `--json-errors` failure;
  - `mesh --dry-run` and `mesh --out-dir` on a synthetic two-area project, with the output
    hashes checked against the manifest.
- Sanitized wheels are uploaded as workflow artifacts (30 days). The internal
  release workflow attaches them to the tagged GitHub release.
- `FAST_MESH_GIT_SHA` is set to the commit built, so `--version`, `capabilities` and
  manifests record it.

Local build (Windows; CMake from the Visual Studio Build Tools on `PATH`):

```text
python -m pip install maturin==1.16.0
python -m maturin build --release --out dist/raw
python -I scripts/sanitize_wheel_sbom.py --input-dir dist/raw --output-dir dist
python -m pip install --no-index --no-deps --find-links dist --pre ras-commander-fast-mesh
python -I tools/smoke_engine_wheel.py [--geometry <project.g##>]
```

Verified 2026-11-21 on Windows: the installed wheel's engine ran these steps.
- `--version`, `capabilities` (HDF5 2.2.0) and `--json-errors` worked.
- The synthetic project meshed (Box 60 and Box2 25 cells, standalone).
- On a local copy of HEC's Muncie project, `mesh --out-dir` meshed g04 in replace mode
  (generated seeds, 5352 cells, 0 validation errors). The output hashes matched the
  manifest, and the source copy was left unchanged. `--dry-run --seeds stored` gave 5391
  cells, HEC-RAS's count.
- `export --mesh legacy` of the v4 Muncie g04 fixture wrote a file whose tables conform
  exactly.

**Before the first release.** The internal workflow validates `v<crate-version>`,
runs CI and the wheel builds, then attaches the sanitized wheels and `SHA256SUMS`
to a GitHub release with notes from `CHANGELOG.md`. Every job, the release job included,
runs on GitHub-hosted runners;
`.github/scripts/github_release.py` creates the release through the REST API (draft,
upload, publish). Re-run it for an existing tag
with `gh workflow run release.yml --ref <tag>`. The initial tag also depends on
the 7.0.1 speed stack (#103) landing on `main`.

Public distribution still requires maintainer decisions on:

- A project license and its metadata in the wheel.
- A separate, explicitly approved PyPI publishing switch. The internal workflow
  publishes wheel assets to this private repository only.
- A versioning policy for the CLI, `fast-mesh-run-manifest/v1`, and
  `fast-mesh-capabilities/v1` contracts.

**RAS Commander dependency.** An optional extra, `ras-commander[mesh]`, pins a compatible fast-mesh range, as `ras-commander[fim]` does for fast-map.

## Engine contract

| Item | Contract |
|---|---|
| Executable | `ras-commander-fast-mesh` (`.exe` on Windows) |
| Resolution order | `RAS_COMMANDER_FAST_MESH_EXE` → the installed wheel's script dir (`sysconfig.get_path("scripts")`) → `PATH` |
| Run | `mesh <src.g##> --out-dir <new dir> [--area …] [--profile …] [--mode legacy_701\|face_centric] [--seeds …] [--conceptual [<area>=]<input.json\|project.ras\|geometry.h5>] [--region-type triangle_paver] [--create-area] [--repair] [--force] [--lock\|--no-lock] [--hdf …]` |
| face_centric sources | Per area: a conceptual-mesh JSON (`--conceptual`), the 7.x geometry itself when no `--conceptual` names the area (fast-mesh's own mapping, `fast-mesh-derive-701/v1`), or a native RAS2025 project or geometry (`*.ras`/`*.h5`, `hdf5` feature, `fast-mesh-ras2025-project/v1`). The conceptual mesh used is written next to the manifest as `<g##>.<area>.conceptual.json` (see [face-centric](face-centric.md#meshing-hec-ras-701-projects-directly)) |
| Dry run | `mesh <src.g##> --dry-run …`: prints the manifest JSON on stdout and writes nothing |
| Exit codes | 0: validation clean (written, or dry run) · 1: validation errors (written only with `--force`; a dry run writes nothing) · 2: typed error, nothing written (message on stderr as `error: …`, or JSON with `--json-errors`; a validation failure without `--force` is one of these) |
| Result | `<new dir>/<g##>.fast-mesh.json`, schema `fast-mesh-run-manifest/v1` |
| Version | `--version` (or `-V`): `ras-commander-fast-mesh <version> (<git commit or "commit unknown">, hdf5)` |
| Capabilities | `capabilities [--json]` (always JSON), schema `fast-mesh-capabilities/v1` (below) |
| Typed errors | `--json-errors`, a global flag accepted anywhere on the command line: a failure prints one JSON line on stderr, schema `fast-mesh-error/v1` (below), exit 2 |

The manifest records `profile`, `label` and `official_equivalent` for both dry runs
and written meshes. The installed Python wheel exposes the same executable.
Written runs print the label on stdout. Dry runs include it in the JSON on stdout.
See [profiles](profiles.md) for equivalence reasons and repair provenance.

**`capabilities`** (`src/contract.rs`):
- `tool`: `name`, `version`, `git_commit` (`FAST_MESH_GIT_SHA` at build time, or null),
  `hdf5_feature` and `hdf5_library` (`"2.2.0"`, or null without `hdf5`);
- `target` (`HEC-RAS 7.x geometry (7.0.1 layout)`) and `stage` (`research`);
- `commands.mesh`:
  - `modes`: `legacy_701` (default) and `face_centric`, each with `status: prototype`;
  - `seed_sources`, `seed_rules`, `numberings` (`rasexe`, `rasmapper`), `units` and `lock`;
  - `lock_default`: the lock without `--lock` or `--no-lock`, per mode (`geometry_text` for
    `legacy_701`, `locked` for `face_centric`; see [profiles](profiles.md#geometry-lock));
  - `repair`: the repair report `schema` (`fast-mesh-repair/v1`), the `modes` it applies to
    (`legacy_701`) and its `defaults` (see [mesh-repair](mesh-repair.md));
  - `outputs`: `project_copy`, `paths` and `dry_run`, or only `dry_run` without `hdf5`;
  - `hdf_modes`: `auto`, `replace` and `standalone`; empty without `hdf5`;
  - `conceptual_input_schemas`: `face-centric-input/v0`;
  - `conceptual_sources`: `json`, `derived_from_701` and, with `hdf5`, `ras2025_project`;
  - `derived_conceptual`: the derivation `schema` (`fast-mesh-derive-701/v1`), the `mapping`
    name and `note` (fast-mesh's own mapping; RAS2025 has none), `region_types`
    (`triangle_paver`), `default_region_type`, the 7.x `features` derived and the
    `not_mesh_features` left to HEC-RAS;
  - `ras2025_project`: the reader `schema` (`fast-mesh-ras2025-project/v1`, null without
    `hdf5`), accepted `inputs`, `available` and the RAS2025 build read (`0.1.0.5048`);
  - `create_area`: `true` (`--create-area`);
- `commands.mesh.profiles` (profile name, label, availability and equivalence; see [profiles](profiles.md));
- `manifest_schemas` (`fast-mesh-run-manifest/v1`);
- `errors`: the error `schema`, the `flag` and every `code`;
- `exit_codes`.

A caller should require the manifest schema it understands and `hdf5_feature: true` before
writing. It should not compare versions to decide what the engine can do.

**`fast-mesh-error/v1`**: `{"schema", "code", "message", "area", "path", "exit_code": 2,
"tool": {"name", "version", "git_commit"}}`, on one line. `area` and `path` are null when
they do not apply. Codes:

| Code | Meaning |
|---|---|
| `usage` | Bad command line: unknown option, missing value, conflicting flags |
| `io` | A file could not be read, copied or written (`path` names it) |
| `geometry_text` | The geometry text could not be read or edited |
| `settings` / `seeds` / `mesh` | An area's mesh settings, seed generation or meshing failed (`area` names it) |
| `validation` | The validator found errors and `--force` was not given; nothing written |
| `unsupported` | Outside the supported scope, or writing without the `hdf5` feature |
| `input` | Inconsistent inputs: units, schemas, area names |
| `export` | The HDF writer failed |
| `verify` | A written output did not read back as intended |
| `rollback_incomplete` | A failed explicit-path publish could not be fully rolled back; the message names the recovery journal |
| `internal` | A bug |
| `error` | A failure in a research subcommand (`validate`, `conform`, `export`, …), which have no typed errors |

The `message` is the text that plain mode prints after `error: `. Branch on `code`, never on
`message`.

The manifest is the only result channel; stdout text is informational. RAS Commander checks:
- `schema`;
- the `outputs.*.sha256` values against the files it then opens;
- `validation_passed`.

## RAS Commander API shape

A new static class, following the repo's static-namespace and logging patterns (`@log_call`,
`ras_object=`). Proposed location: `ras_commander/geom/GeomFastMesh.py`, exported as `GeomFastMesh`.

```python
from ras_commander.geom import GeomFastMesh

info = GeomFastMesh.get_engine_info()            # capabilities; raises if not installed

result = GeomFastMesh.mesh_project(
    geom_number="04",               # or a .g## path; resolved through ras.geom_df
    dest_folder=r"D:\work\Muncie_fastmesh",  # NEW folder; fast-mesh copies the project
    areas=None,                      # default: every 2D area
    mode="legacy_701",               # or "face_centric"
    seeds="generated",               # or "stored" (legacy_701)
    conceptual=None,                 # face_centric: None derives every area from the 7.x
                                     # geometry (fast-mesh's mapping); a path or {area: path}
                                     # to a conceptual JSON, RAS2025 project (*.ras) or
                                     # geometry (*.h5) overrides it per area
    region_type=None,                # derived areas: "triangle_paver" (the only one)
    create_area=False,               # create named conceptual areas missing from the text
    lock=True,                       # --lock; False (--no-lock) lets HEC-RAS regenerate the
                                     # mesh from the seeds; None keeps the authored lock
    force=False,
    hdf_mode="auto",                 # "replace" | "standalone"
    timeout=3600,
    ras_object=ras,
)
result.project_folder    # Path to the new project copy
result.geometry_file     # Path to the meshed .g## in the copy
result.manifest          # dict (fast-mesh-run-manifest/v1)
result.areas             # DataFrame: name, mode, real_cells, faces, facepoints,
                         #            validation_errors, validation_warnings, locked

GeomFastMesh.dry_run(geom_number="04", mode="legacy_701", ras_object=ras)  # manifest only

# Then the normal RAS Commander path on the copy:
ras2 = init_ras_project(result.project_folder, "7.0.1", ras_object=RasPrj())
GeomPreprocessor.run_geometry_preprocessor("04", ras_object=ras2)
RasCmdr.compute_plan("04", ras_object=ras2)
```

**Rules for the wrapper:**
- Never pass a destination inside the source project. fast-mesh refuses one anyway.
- Never mesh in place. A mesh replaced in the source project would silently change the
  source project.
- Prefer the project-copy mode (`--out-dir`). Its publish is a single directory rename.
  Explicit output paths are published one file at a time. A failure there is rolled back;
  if the rollback fails too, a recovery journal is left (see
  [e2e-acceptance.md](e2e-acceptance.md#the-mesh-command)). The wrapper should surface that
  error unchanged.
- Read the output's unit system from `manifest["inputs"]["units"]`. Its source is in
  `units_source`, and any `--si`/`--us` or project declaration is in `declared_units`. In
  replace mode the output keeps the source HDF's units, and a conflicting declaration is
  an error.
- Build the command as an argument list (no shell), pass `--json-errors`, and set a
  timeout.
- On exit 2, parse the last stderr line as `fast-mesh-error/v1`. Raise with its `code`,
  `message`, `area` and `path`, plus the exit code and the command. On any other failure,
  raise with the raw stderr.
- Log the executable path and version at DEBUG and the summary at INFO, as the
  executable-resolution logging rules require.
- Return the manifest unchanged. Do not re-derive statistics in Python.
- For face_centric, surface `areas[].conceptual_input` (its `source`: `json`, `derived from
  HEC-RAS 7.x geometry` or `native RAS2025 project`, with the written
  `<g##>.<area>.conceptual.json` path and SHA-256). For derived areas, also surface
  `areas[].derivation.approximations`: the 7.x settings the mapping could not represent.
- A typed `unsupported` error names the RAS2025 setting or region type that is not
  implemented; raise it unchanged.
- Consider adding a mesh check to `RasCheck`: after preprocessing, the area's 16 mesh tables
  should still equal the written ones. This is the "mesh kept" check from the acceptance
  driver.

`schemas.py` gains no DataFrame columns from this. `result.areas` is a new return
DataFrame and should get a schema declaration when the API lands.

## What stays in Rust

- Geometry text and HDF writing, locking, validation and hashing. One implementation serves
  the CLI, the wheel and CI.
- Seed generation and both mesh modes.

RAS Commander's existing `GeomMesh.write_computation_points` and
`GeomStorage.set_2d_flow_area_settings(locked=True)` remain useful for edits outside fast-mesh.
The `mesh` command does not call them; it writes the same keys itself.

## Later: an in-process PyO3 module

A small module is worth adding once there is an in-memory caller, such as interactive seed
editing or a GUI preview. It would be built without the `hdf5` feature, so the HDF5 conflict
does not arise. It would expose pure functions:

```python
fast_mesh.generate_seeds(perimeter: ndarray, spacing: tuple, breaklines: list) -> ndarray
fast_mesh.legacy_mesh(seeds: ndarray, perimeter: ndarray, min_face_length_ratio: float) -> dict
fast_mesh.face_centric(conceptual: dict) -> dict          # facepoints, cells, centers, faces
fast_mesh.validate(mesh: dict) -> dict
```

This would be a second maturin target (`bindings = "pyo3"`, abi3) in a separate package, so
the engine wheel stays a plain binary.

## Proposal: the RAS Commander side

This is a proposal only. RAS Commander has not been changed.

**Dependency.** For evaluation with access to the private wheel assets, an example
optional extra is `ras-commander[mesh] = ["ras-commander-fast-mesh>=0.1.0rc1,<0.2"]`.
Keep it out of the core dependencies, as `ras-commander[fim]` is for fast-map.

**Engine hook.** Add a private module, `ras_commander/geom/_fast_mesh_engine.py`. It holds
the subprocess plumbing, so `GeomFastMesh` (API shape [above](#ras-commander-api-shape)) stays
thin. A sketch:

```python
ENV_VAR = "RAS_COMMANDER_FAST_MESH_EXE"
EXE = "ras-commander-fast-mesh.exe" if os.name == "nt" else "ras-commander-fast-mesh"
MANIFEST_SCHEMA = "fast-mesh-run-manifest/v1"

class FastMeshEngineError(RuntimeError):
    def __init__(self, code, message, *, area=None, path=None, exit_code=None, command=None):
        ...

def resolve_engine() -> Path:
    # 1. explicit override  2. this interpreter's scripts dir (the wheel)  3. PATH
    if os.environ.get(ENV_VAR):
        return Path(os.environ[ENV_VAR])
    candidate = Path(sysconfig.get_path("scripts")) / EXE
    if candidate.is_file():
        return candidate
    found = shutil.which(EXE)
    if found:
        return Path(found)
    raise FastMeshEngineError("not_installed", "pip install ras-commander[mesh]")

def run_engine(args: list[str], timeout: float) -> subprocess.CompletedProcess:
    cmd = [str(resolve_engine()), "--json-errors", *args]
    p = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout)
    if p.returncode == 2:
        last = (p.stderr.strip().splitlines() or [""])[-1]
        try:
            e = json.loads(last)
        except ValueError:
            e = {"code": "unknown", "message": p.stderr}
        raise FastMeshEngineError(e["code"], e["message"], area=e.get("area"),
                                  path=e.get("path"), exit_code=2, command=cmd)
    if p.returncode not in (0, 1):
        raise FastMeshEngineError("crash", p.stderr, exit_code=p.returncode, command=cmd)
    return p

@functools.cache
def engine_info() -> dict:
    caps = json.loads(run_engine(["capabilities"], timeout=60).stdout)
    if MANIFEST_SCHEMA not in caps["manifest_schemas"]:
        raise FastMeshEngineError("incompatible", f"engine lacks {MANIFEST_SCHEMA}")
    caps["executable"] = str(resolve_engine())   # logged at DEBUG only
    return caps
```

- `GeomFastMesh.get_engine_info()` returns `engine_info()`.
- `mesh_project()` refuses to write when `tool.hdf5_feature` is false. It resolves the
  geometry through `ras.geom_df` and builds the `mesh` arguments.
- After the run, `mesh_project()` reads `<dest>/<g##>.fast-mesh.json` and checks `schema`,
  the output hashes and `validation_passed`. Exit 1 occurs only with `force=True`; the
  result is returned with the validation errors in `result.areas`.
- `@log_call` and `get_logger(__name__)` follow the repo pattern. The executable path and
  version go to DEBUG and one summary line to INFO, per the executable-logging rules.
- Tests skip unless the engine resolves. One test runs the synthetic project from
  `tools/smoke_engine_wheel.py` through `GeomFastMesh`. A second, behind the usual real-data
  gate, meshes a `RasExamples.extract_project("Muncie")` copy, then runs
  `GeomPreprocessor`/`RasCmdr` on the result.
- Declare `result.areas` as a returned DataFrame in `schemas.py` when the API lands.

## Open items before the API lands

- The RAS Commander side ([proposal](#proposal-the-ras-commander-side)).
- The public distribution decisions [above](#packaging-implemented-following-fast-map).
- The Linux wheel is built and smoke-tested only in CI. HEC-RAS 7.0.1 acceptance is
  Windows-only.
- ~~Projection~~ (closed 2026-11-21): standalone mode writes the source's `Projection` (the
  source HDF's attribute, else the project `.rasmap`'s projection file); replace mode keeps
  the source's. See [mesh-repair](mesh-repair.md#standalone-projection).
- Repair: `mesh --repair` replaces RAS Commander's `GeomMesh.generate` repair tier for
  `legacy_701`; a `GeomFastMesh.mesh_project(repair=True)` flag maps onto it. See
  [mesh-repair](mesh-repair.md).
- RAS Commander PR gpt-cmdr/ras-commander#880 (`locked=` in `set_2d_flow_area_settings`) is
  independent of this plan. fast-mesh writes the lock key itself.
