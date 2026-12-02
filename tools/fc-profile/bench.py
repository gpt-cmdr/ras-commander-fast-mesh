"""Timing driver for fc-profile and the CLI on a shared workstation.

python -I tools/fc-profile/bench.py <out.jsonl> --exe <fc-profile.exe> [--cli <fast-mesh.exe>]
    [--repeat 3] [--mode generate|standalone|into|cli] [--into <src.hdf>] [--tmp <dir>]
    [--quiet-below 75] [--quiet-wait 90] [--timeout <s>] [--sample] -- <input.json>...

Each run records the wall time, the peak working set (psutil, every 20 ms),
the CPU load over 1 s before the run, how long it waited for a quieter host,
and the other processes using CPU (for example the 7.0.1 mesher profiling run
by another agent). Runs of different inputs are interleaved rep by rep.
"""
import json
import os
import subprocess
import sys
import time
from pathlib import Path

import psutil

WATCH = ("ras.exe", "rasprocess.exe", "rasunsteady.exe", "ras-commander-fast-mesh.exe", "bench_legacy.exe",
         "fc-profile.exe", "rustc.exe", "cargo.exe", "link.exe", "python.exe", "cl.exe")


def busy() -> list:
    out = []
    for p in psutil.process_iter(["name", "pid"]):
        n = (p.info["name"] or "").lower()
        if n in WATCH and p.pid != os.getpid():
            out.append(n)
    return sorted(set(out))


def wait_quiet(below: float, max_wait: float) -> tuple[float, float]:
    t0 = time.perf_counter()
    while True:
        c = psutil.cpu_percent(interval=1.0)
        if c < below or time.perf_counter() - t0 > max_wait:
            return c, round(time.perf_counter() - t0, 1)


def run_timed(cmd: list, timeout: float = 1e9) -> tuple:
    t0 = time.perf_counter()
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    peak = 0
    try:
        pp = psutil.Process(p.pid)
        while p.poll() is None:
            if time.perf_counter() - t0 > timeout:
                p.kill()
                break
            try:
                peak = max(peak, pp.memory_info().peak_wset)
                ct = pp.cpu_times()
                run_timed.cpu = ct.user + ct.system  # last poll: a lower bound
            except psutil.Error:
                pass
            time.sleep(0.02)
    except psutil.Error:
        pass
    out, err = p.communicate()
    return p.returncode, time.perf_counter() - t0, peak, out, err


run_timed.cpu = 0.0


def main(argv):
    out = Path(argv[0])
    i = argv.index("--")
    opts, inputs = argv[1:i], argv[i + 1:]

    def opt(k, d=None):
        return opts[opts.index(k) + 1] if k in opts else d

    exe, cli = opt("--exe"), opt("--cli")
    reps, mode = int(opt("--repeat", 3)), opt("--mode", "generate")
    tmp = Path(opt("--tmp", str(out.parent / "tmp")))
    tmp.mkdir(parents=True, exist_ok=True)
    below, max_wait = float(opt("--quiet-below", 75)), float(opt("--quiet-wait", 90))
    with out.open("a") as fo:
        for k in range(reps):
            for inp in inputs:
                stem = Path(inp).stem
                prefix = tmp / f"{stem}.{mode}.{k}"
                if mode == "cli":
                    cmd = [cli, "face-centric", inp]
                else:
                    cmd = [exe, inp, "--out", str(prefix)]
                    if mode in ("standalone", "into"):
                        cmd += ["--export", mode, "--hdf", str(tmp / f"{stem}.{mode}.hdf")]
                    if mode == "into":
                        cmd += ["--into", opt("--into"), "--area", opt("--area", "2D Area 1")]
                    if "--sample" in opts:
                        cmd += ["--sample"]
                load, waited = wait_quiet(below, max_wait)
                others = busy()
                rc, wall, peak, so, se = run_timed(cmd, float(opt("--timeout", 1e9)))
                rec = {"input": stem, "mode": mode, "rep": k, "rc": rc, "wall_s": round(wall, 3),
                       "peak_wset_mb": round(peak / 2**20, 1), "cpu_before_pct": load, "waited_s": waited,
                       "others": others, "process_cpu_s": round(run_timed.cpu, 3), "time": time.strftime("%Y-%m-%dT%H:%M:%S")}
                if mode == "cli":
                    rec["cells"] = sum(int(l.split()[4]) for l in so.splitlines() if l.startswith("  region "))
                elif rc == 0:
                    s = json.loads(Path(f"{prefix}.json").read_text())
                    rec.update(cells=s["cells"], harness_wall_s=round(s["wall_seconds"], 3),
                               cpu_s=round(s["main_thread_cpu_seconds"], 3),
                               stages={r["stage"]: round(r["seconds"], 4) for r in s["stages"]},
                               heap_peak_mb={r["stage"]: round(r["heap_peak_bytes"] / 2**20, 1) for r in s["stages"]},
                               stats=s["stats"], parts=len(s["export_areas"]) - 1 if s["export_areas"] else None)
                else:
                    rec["stderr"] = se[-1500:]
                fo.write(json.dumps(rec) + "\n")
                fo.flush()
                print(stem, mode, k, rc, rec["wall_s"], "s", rec.get("cells"), "cells", rec["peak_wset_mb"], "MB",
                      f"load {load}%", flush=True)


if __name__ == "__main__":
    main(sys.argv[1:])
