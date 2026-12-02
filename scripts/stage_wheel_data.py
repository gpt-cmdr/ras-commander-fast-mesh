"""Stage the wheel's `.data` directory (maturin `data = "target/wheel-data"`) before `maturin build`.

python -I scripts/stage_wheel_data.py [--platform auto|windows|other] [--out target/wheel-data]

The directory is recreated on every run. For a Windows wheel it holds `scripts/netpow32.exe`, the
pinned x86 .NET Framework `Math.Pow` helper, built from tools/netpow/NetPow.cs by
`tools/netpow/build_netpow32.py` into `target/netpow/` (no binary is committed). The wheel
installs it into the environment's scripts directory, next to the `ras-commander-fast-mesh`
executable, where the engine looks for it. The engine checks the helper's SHA-256 against the
digest compiled into it and runs its own compatibility probes before using it, so the copy is
verified here against `tools/netpow/netpow32.sha256` too. Other platforms get an empty directory:
the helper runs only on Windows.
"""
from __future__ import annotations

import argparse
import hashlib
import shutil
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
HELPER = ROOT / "target" / "netpow" / "netpow32.exe"
DIGEST = ROOT / "tools" / "netpow" / "netpow32.sha256"


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def stage(out: Path, windows: bool) -> list[Path]:
    """Recreate `out` and return the staged files."""
    out = out.resolve()
    target = (ROOT / "target").resolve()
    if out.exists():
        # Only a directory this script owns (under target/) is ever removed.
        if not out.is_relative_to(target):
            raise SystemExit(f"refusing to replace {out}: not under {target}")
        shutil.rmtree(out)
    out.mkdir(parents=True)
    staged: list[Path] = []
    if windows:
        expected = DIGEST.read_text(encoding="utf-8").strip()
        if not HELPER.is_file():
            raise SystemExit(f"{HELPER} not found: build it first with "
                             "`python -I tools/netpow/build_netpow32.py`")
        actual = sha256(HELPER)
        if actual != expected:
            raise SystemExit(f"{HELPER} SHA-256 {actual} does not match the pinned {expected}")
        scripts = out / "scripts"
        scripts.mkdir()
        dest = scripts / HELPER.name
        shutil.copyfile(HELPER, dest)
        if sha256(dest) != expected:
            raise SystemExit(f"staged copy {dest} differs from the pinned helper")
        staged.append(dest)
    return staged


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--platform", choices=("auto", "windows", "other"), default="auto")
    ap.add_argument("--out", type=Path, default=ROOT / "target" / "wheel-data")
    args = ap.parse_args(argv)
    windows = args.platform == "windows" or (args.platform == "auto" and sys.platform == "win32")
    staged = stage(args.out, windows)
    print(f"staged {args.out}: {[str(p.relative_to(args.out.resolve())) for p in staged] or 'empty'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
