"""Build the x86 Math.Pow helper `netpow32.exe` reproducibly from NetPow.cs (Windows).

    python -I tools/netpow/build_netpow32.py [--nupkg-dir <dir>] [--out <path>]

Every input is pinned:
- the compiler: Roslyn's `csc.exe` from the NuGet package `Microsoft.Net.Compilers.Toolset`;
- the only reference: `mscorlib.dll` from `Microsoft.NETFramework.ReferenceAssemblies.net48`
  (reference assemblies, so the host's patched runtime copy is never read at build time);
- each package's version and SHA-512, which is the package hash NuGet publishes.
The packages are downloaded from api.nuget.org (one retry on a transient failure) and cached
under `target/netpow/`, unless --nupkg-dir holds local copies, which are checked the same way.
The build is deterministic (`/deterministic`, a fixed `/pathmap`, no response file, a fixed
output name), and the result must equal the SHA-256 pinned in `netpow32.sha256`, which the
engine also compiles in and checks at run time. Any other result fails the build.

Output: `target/netpow/netpow32.exe` (default). The Windows wheel stages that file; tests and the
corpus tools read it from there. At run time the helper binds to the installed .NET Framework 4.
"""
from __future__ import annotations

import argparse
import hashlib
import os
import shutil
import subprocess
import sys
import tempfile
import time
import urllib.request
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
CACHE = ROOT / "target" / "netpow"
DEFAULT_OUT = CACHE / "netpow32.exe"
# (package id, version, SHA-512 as published by NuGet, member to use)
TOOLSET = ("microsoft.net.compilers.toolset", "4.14.0",
           "879184c42ddfc747e6d2a1f0f2b43acb9734ba4e9c0a202ca2b2e5f47abff559"
           "68b44becbffa16eb444da3c1ce600a6feba90da89ab8060fd391202c8100306d",
           "tasks/net472/csc.exe")
REFERENCES = ("microsoft.netframework.referenceassemblies.net48", "1.0.3",
              "5d62a0c9e35a74d71341a215bd007c06b74236b11aafa7e8fdd7b539d41167d1"
              "c5cb48dc05268cf08579abae196a6a6c4a70bc0254ec002686654ba8170e3544",
              "build/.NETFramework/v4.8/mscorlib.dll")


def pinned_sha256() -> str:
    return (HERE / "netpow32.sha256").read_text(encoding="utf-8").strip()


def sha(path: Path, algo: str) -> str:
    h = hashlib.new(algo)
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def download(url: str, dest: Path, attempts: int = 2) -> None:
    for attempt in range(1, attempts + 1):
        try:
            tmp = dest.with_suffix(".part")
            with urllib.request.urlopen(url, timeout=300) as resp, open(tmp, "wb") as out:
                shutil.copyfileobj(resp, out)
            tmp.replace(dest)
            return
        except OSError as e:  # URLError and socket errors are OSErrors
            if attempt == attempts:
                raise SystemExit(f"download of {url} failed after {attempts} attempts: {e}")
            print(f"download of {url} failed ({e}); retrying", flush=True)
            time.sleep(10)


def fetch(package: tuple[str, str, str, str], local_dir: Path | None) -> Path:
    """Extract the package (verified by SHA-512) into the cache and return the wanted member."""
    name, version, sha512, member = package
    CACHE.mkdir(parents=True, exist_ok=True)
    pkg = CACHE / f"{name}.{version}.nupkg"
    if local_dir is not None:
        shutil.copyfile(local_dir / pkg.name, pkg)
    elif not pkg.is_file() or sha(pkg, "sha512") != sha512:
        download(f"https://api.nuget.org/v3-flatcontainer/{name}/{version}/{pkg.name}", pkg)
    got = sha(pkg, "sha512")
    if got != sha512:
        raise SystemExit(f"{pkg.name}: SHA-512 {got} is not the pinned {sha512}")
    root = CACHE / f"{name}-{version}"
    stamp = root / ".sha512"
    folder = member.rsplit("/", 1)[0] + "/"
    if not (stamp.is_file() and stamp.read_text() == sha512):
        shutil.rmtree(root, ignore_errors=True)
        with zipfile.ZipFile(pkg) as z:
            for m in z.infolist():
                if m.filename.startswith(folder) and not m.is_dir():
                    z.extract(m, root)
        stamp.write_text(sha512)
    path = root / member
    if not path.is_file():
        raise SystemExit(f"{pkg.name} has no {member}")
    return path


def build(csc: Path, mscorlib: Path, out: Path) -> str:
    if os.name != "nt":
        raise SystemExit("netpow32.exe is built on Windows (the compiler runs on the .NET Framework)")
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        shutil.copyfile(HERE / "NetPow.cs", work / "NetPow.cs")
        # The output file name is part of the image (assembly and module name), so it is fixed.
        cmd = [str(csc), "/nologo", "/deterministic", "/optimize+", "/platform:x86", "/noconfig",
               "/nostdlib+", f"/reference:{mscorlib}", f"/pathmap:{work}=X:\\src", "/out:netpow32.exe",
               "NetPow.cs"]
        r = subprocess.run(cmd, cwd=work, capture_output=True, text=True)
        if r.returncode != 0:
            raise SystemExit(f"csc failed ({r.returncode}):\n{r.stdout}{r.stderr}")
        built = work / "netpow32.exe"
        digest = sha(built, "sha256")
        if digest != pinned_sha256():
            raise SystemExit(f"built netpow32.exe has SHA-256 {digest}, not the pinned {pinned_sha256()}")
        out.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(built, out)
    return digest


def main(argv: list[str]) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--nupkg-dir", type=Path, help="directory with local copies of the pinned packages")
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT)
    a = ap.parse_args(argv)
    csc = fetch(TOOLSET, a.nupkg_dir)
    mscorlib = fetch(REFERENCES, a.nupkg_dir)
    digest = build(csc, mscorlib, a.out)
    print(f"built {a.out}: SHA-256 {digest} (pinned); {TOOLSET[0]} {TOOLSET[1]}, {REFERENCES[0]} {REFERENCES[1]}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
