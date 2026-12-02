"""Time RAS2025's own headless mesher (`ras geometry generate-mesh`) on face_centric inputs.

python -I tools/fc-profile/ras2025_time.py --ras-root <RAS2025> --projection <esri.prj>
    --work <dir> --out <out.jsonl> [--repeat 3] <input.json>...

For each input it creates one RAS2025 project and geometry (`ras project create`,
`ras project add-new`), writes the conceptual mesh with
examples/face_centric/ras2025/build_reference.py's writer, and keeps that file.
Each timed run copies the conceptual geometry back first, then times
`ras geometry generate-mesh`. `ras --version` is timed as the process start-up
baseline. Only the command-line tools run (no GUI, no Terms prompt). The cell
count is read from the generated `/Geometry/2D Flow Areas/Mesh/Cell Coordinates`
(or the count reported by the tool).
"""
import argparse
import importlib.util
import json
import shutil
import subprocess
import sys
import time
from pathlib import Path

import h5py
import psutil

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location(
    "build_reference", HERE.parents[1] / "examples/face_centric/ras2025/build_reference.py")
br = importlib.util.module_from_spec(spec)
spec.loader.exec_module(br)


def timed(cmd):
    t0 = time.perf_counter()
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, errors="replace")
    peak, cpu, threads = 0, 0.0, 0
    pp = psutil.Process(p.pid)
    while p.poll() is None:
        try:
            peak = max(peak, pp.memory_info().peak_wset)
            ct = pp.cpu_times()
            cpu = ct.user + ct.system
            threads = max(threads, pp.num_threads())
        except psutil.Error:
            pass
        time.sleep(0.02)
    out = p.communicate()[0]
    timed.cpu, timed.threads = cpu, threads  # last sample before exit (a lower bound)
    return p.returncode, time.perf_counter() - t0, peak, out


def cells_of(geom: Path):
    try:
        with h5py.File(geom, "r") as f:
            g = f["Geometry/2D Flow Areas/Mesh"]
            for k in ("Cell Coordinates", "Cells Center Coordinate"):
                if k in g:
                    return int(g[k].shape[0])
    except (OSError, KeyError):
        return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ras-root", type=Path, required=True)
    ap.add_argument("--projection", required=True)
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--repeat", type=int, default=3)
    ap.add_argument("--timeout-note", default="")
    ap.add_argument("inputs", nargs="+", type=Path)
    a = ap.parse_args()
    ras = str(a.ras_root / "ras.exe")
    a.work.mkdir(parents=True, exist_ok=True)
    with a.out.open("a") as fo:
        for k in range(a.repeat):
            rc, dt, _, out = timed([ras, "--version"])
            fo.write(json.dumps({"kind": "startup", "rep": k, "wall_s": round(dt, 3), "out": out.strip()[:80]}) + "\n")
        for inp in a.inputs:
            spec_ = json.loads(inp.read_text())
            extra_p = inp.with_suffix(".ras2025.json")
            extra = json.loads(extra_p.read_text()) if extra_p.exists() else {}
            name = inp.stem.replace(".", "_")
            case = a.work / name
            if case.exists():
                shutil.rmtree(case)
            case.mkdir(parents=True)
            proj = case / f"{name}.ras"
            br.run([ras, "project", "create", "--projection", a.projection, "--output", str(proj)], [])
            br.run([ras, "project", "add-new", "-p", str(proj), "-t", "geometry", "-n", name], [])
            geom = case / "Geometries" / f"{name}.h5"
            br.write_conceptual(spec_, geom, extra)
            conceptual = case / f"{name}.conceptual.h5"
            shutil.copyfile(geom, conceptual)
            for k in range(a.repeat):
                shutil.copyfile(conceptual, geom)
                load = psutil.cpu_percent(interval=1.0)
                rc, dt, peak, out = timed([ras, "geometry", "generate-mesh", str(geom)])
                failed = rc != 0 or "Mesh generation failed" in out
                rec = {"kind": "generate-mesh", "input": inp.stem, "rep": k, "rc": rc, "failed": failed,
                       "wall_s": round(dt, 3), "peak_wset_mb": round(peak / 2**20, 1), "cpu_before_pct": load,
                       "process_cpu_s": round(timed.cpu, 3), "max_threads": timed.threads,
                       "cells": None if failed else cells_of(geom), "tail": out[-600:]}
                fo.write(json.dumps(rec) + "\n")
                fo.flush()
                print(inp.stem, k, rc, round(dt, 2), "s", rec["cells"], "cells", rec["peak_wset_mb"], "MB", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
