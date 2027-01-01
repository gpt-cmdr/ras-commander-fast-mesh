# Reproducible release builds

A clean Windows release build of one commit made with `scripts/reproducible_build.ps1`
gives the same `ras-commander-fast-mesh.exe` bytes on every build, whatever the work
root or build time. Qualification evidence can therefore tie such an executable's
SHA-256 to a source commit. The executable inside the Windows wheel is built by maturin
without the script's fixed root and `SOURCE_DATE_EPOCH`, and in a release it is signed,
so it is not covered by this guarantee; it does get the linker flags below.

## Build and compare

```powershell
powershell -NoProfile -ExecutionPolicy Bypass -File scripts\reproducible_build.ps1 `
    -WorkRoot "D:\repro\a,D:\repro\second-build" -Receipt D:\repro\receipt.md -Clean
```

`scripts/reproducible_build.ps1` builds the committed tree only (`git archive`), in each
work root in turn. Every work root must be absent or empty, so each build starts from a
fresh source export, a fresh `CARGO_HOME` and an empty target directory. The script
prints and writes a receipt with the commit, toolchain, command and one SHA-256 per
build, and exits non-zero when the hashes differ. `-Clean` runs `cargo clean` after each
hash is recorded. The script never deletes a work root.

The `reproducible build` workflow runs the same script on the CLB Windows CI lane: on
release tags (through the release workflow, which adds the receipt to the release
notes), on manual request, and on pull requests that change the reproducible-build
inputs. It is not part of every pull request, because each run compiles the bundled
HDF5 C library twice.

## What made builds differ, and the fix

| Input | Effect on the image | Fix |
|---|---|---|
| PE header timestamp and the PDB GUID/age in the debug directory | Change on every link | `/Brepro` (`.cargo/config.toml`) |
| Absolute PDB path in the debug directory | Names the target directory | `/PDBALTPATH:%_PDB%` (`.cargo/config.toml`) |
| Bundled HDF5 build settings (`H5build_settings`): install prefix, compiler flags, source paths | Name the target directory and `CARGO_HOME`; a different path length also shifts later data | Build under a fixed `subst` drive (`Q:` by default) holding the source export, `CARGO_HOME` and the target directory |
| HDF5 "Configured on" date | Changes daily | `SOURCE_DATE_EPOCH` set to the commit time; CMake's `string(TIMESTAMP)` uses it |
| Panic locations in dependency crates | Name `CARGO_HOME` and the target directory | `--remap-path-prefix` for the source, `CARGO_HOME` and target paths |
| Line ending of `tools/netpow/netpow32.sha256`, compiled in with `include_str!` | A CRLF checkout or export adds one byte and changes a length constant in code | `.gitattributes`: `text eol=lf` |

`/Brepro` and `/PDBALTPATH` apply to every Windows build of this repository, including
the release wheel. Neither changes generated code. The release profile is unchanged:
`codegen-units` and `lto` keep their defaults, because the code generation was already
deterministic and changing either setting would change the executable's code.

## What must match across hosts

The same commit and these toolchain inputs give the same image:

- the Rust toolchain (`1.100.0` for releases; `rustc -vV` is in the receipt);
- the MSVC compiler and linker versions, and the CMake version and generator, which
  HDF5 also records in its build settings;
- the Windows version string, which HDF5 records as `Host system`;
- the fixed drive letter (`-Drive`), which is part of every embedded path.

The receipt records each of these, so a mismatch can be traced to its input.
