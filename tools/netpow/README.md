# x86 Math.Pow helper (`netpow32.exe`)

`netpow32.exe` is an optional helper built from [NetPow.cs](NetPow.cs), this repository's own
source. It calls the .NET Framework `Math.Pow` in a 32-bit process. The engine compiles the
helper's SHA-256 in from [netpow32.sha256](netpow32.sha256) and uses only an image with that
digest that also passes its runtime compatibility probes.

No binary is committed. [build_netpow32.py](build_netpow32.py) builds the pinned image
reproducibly on Windows:

```powershell
python -I tools/netpow/build_netpow32.py      # writes target/netpow/netpow32.exe
```

- **Compiler and reference.** Every input is a pinned NuGet package, checked against the SHA-512
  NuGet publishes for it:
  - the Roslyn C# compiler from `Microsoft.Net.Compilers.Toolset` 4.14.0;
  - `mscorlib.dll` from `Microsoft.NETFramework.ReferenceAssemblies.net48` 1.0.3 (reference
    assemblies), so the host's patched runtime copy is never read at build time.

  The packages are downloaded from api.nuget.org, with one retry on a transient failure, and
  cached under `target/netpow/`. `--nupkg-dir <dir>` uses local copies, checked the same way.
- **Build.** `/deterministic`, `/optimize+`, `/platform:x86`, no response file, the pinned
  mscorlib as the only reference, a fixed `/pathmap`, and a fixed output name. The output
  name is part of the image.
- **Check.** The script fails unless the image equals the pinned SHA-256.
- **Reproducibility.** The image (SHA-256 `83bf5107…14a3`) is the same:
  - with the NuGet compiler (4.14.0, file version 4.1400.25.26210) and with Visual Studio 2022
    Build Tools' Roslyn (4.1400.25.41206);
  - against the reference-assembly mscorlib and against the host's runtime mscorlib (a
    deterministic image records the referenced assembly's identity, not its file);
  - on a development workstation and on the CLB Windows CI lane, where the build fails on any other digest.

  The older .NET Framework `csc.exe` (14.8) is not deterministic: two builds of the same
  source differ.
- **Qualification of this image.** `legacy-compare` on the 93 reference fixtures with mesher inputs
  (stored and generated seeds) gives output identical to the previous pinned image, including
  every call answered by the helper. The netpow tests and the band sweep pass with it.

CI builds the helper on the Windows lane before `cargo test`, with `FAST_MESH_REQUIRE_NETPOW32=1`
so its tests cannot skip. The wheel job builds it, and `scripts/stage_wheel_data.py` stages it
into the Windows wheel's `.data/scripts`, so it installs next to the engine. For other
installs, copy `target/netpow/netpow32.exe` next to the engine or point `FAST_MESH_NETPOW32`
at it. The helper needs the .NET Framework 4 runtime that Windows provides; the wheel ships
no .NET component.

A change to `NetPow.cs`, the compiler version or the build flags changes the image. Update
`netpow32.sha256` in the same change, and review the source.
