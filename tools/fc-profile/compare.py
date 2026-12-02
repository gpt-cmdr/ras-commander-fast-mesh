"""Before/after timing of two builds of the CLI, interleaved, on a shared host.

python -I tools/fc-profile/compare.py <out.jsonl> --base <exe> --new <exe> [--repeat 3]
    [--mode generate|export] [--single] [--tmp <dir>] [--quiet-below 90] [--quiet-wait 10]
    -- <input.json>...

For each repetition, each input runs once per build, in alternating order
(base first on even repetitions, new first on odd ones), so slow drifts of the
host's load hit both builds alike. `generate` runs `face-centric <input>`
(generate and validate); `export` runs `face-centric-export <input> --area
"2D Area 1" --out <tmp> --data-date "01JAN2000 00:00:00" --overwrite`.
`--single` adds a third run of the new build with FAST_MESH_THREADS=1, for
the serial fraction. Each record holds wall time, process CPU time (user +
system, polled every 20 ms: a lower bound), peak working set, the CPU load
over 1 s before the run, the seconds waited for a quieter host, and the heavy
processes running alongside.

summary mode: python -I tools/fc-profile/compare.py summary <out.jsonl>
"""
import json
import os
import statistics as st
import subprocess
import sys
import time
from collections import defaultdict
from pathlib import Path

import psutil

WATCH = ("ras.exe", "rasprocess.exe", "rasunsteady.exe", "ras-commander-fast-mesh.exe", "bench_legacy.exe",
         "rustc.exe", "cargo.exe", "link.exe", "cl.exe", "python.exe")


def others():
    out = set()
    for p in psutil.process_iter(["name"]):
        n = (p.info["name"] or "").lower()
        if n in WATCH and p.pid != os.getpid():
            out.add(n)
    return sorted(out)


def wait_quiet(below, max_wait):
    t0 = time.perf_counter()
    while True:
        c = psutil.cpu_percent(interval=1.0)
        if c < below or time.perf_counter() - t0 > max_wait:
            return c, round(time.perf_counter() - t0, 1)


def run(cmd, env=None):
    t0 = time.perf_counter()
    p = subprocess.Popen(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True, env=env)
    peak, cpu = 0, 0.0
    try:
        pp = psutil.Process(p.pid)
        while p.poll() is None:
            try:
                peak = max(peak, pp.memory_info().peak_wset)
                ct = pp.cpu_times()
                cpu = ct.user + ct.system
            except psutil.Error:
                pass
            time.sleep(0.02)
    except psutil.Error:
        pass
    _, err = p.communicate()
    return p.returncode, time.perf_counter() - t0, cpu, peak, err


def main(argv):
    if argv[0] == "summary":
        return summary(argv[1])
    out = Path(argv[0])
    i = argv.index("--")
    opts, inputs = argv[1:i], argv[i + 1:]

    def opt(k, d=None):
        return opts[opts.index(k) + 1] if k in opts else d

    exes = {"base": opt("--base"), "new": opt("--new")}
    reps, mode = int(opt("--repeat", 3)), opt("--mode", "generate")
    tmp = Path(opt("--tmp", str(out.parent / "tmp")))
    tmp.mkdir(parents=True, exist_ok=True)
    below, max_wait = float(opt("--quiet-below", 90)), float(opt("--quiet-wait", 10))
    single = "--single" in opts
    with out.open("a") as fo:
        for k in range(reps):
            for inp in inputs:
                order = ["base", "new"] if k % 2 == 0 else ["new", "base"]
                runs = [(b, None) for b in order]
                if single:
                    runs.append(("new_1thread", "1"))
                for label, threads in runs:
                    exe = exes["new" if label.startswith("new") else "base"]
                    env = dict(os.environ)
                    if threads:
                        env["FAST_MESH_THREADS"] = threads
                    if mode == "generate":
                        cmd = [exe, "face-centric", inp]
                    else:
                        cmd = [exe, "face-centric-export", inp, "--area", "2D Area 1", "--out",
                               str(tmp / f"{label}.hdf"), "--data-date", "01JAN2000 00:00:00", "--overwrite"]
                    load, waited = wait_quiet(below, max_wait)
                    oth = others()
                    rc, wall, cpu, peak, err = run(cmd, env)
                    rec = {"input": Path(inp).stem, "mode": mode, "build": label, "rep": k, "rc": rc,
                           "wall_s": round(wall, 3), "cpu_s": round(cpu, 3), "peak_mb": round(peak / 2**20, 1),
                           "load_before_pct": load, "waited_s": waited, "others": oth,
                           "time": time.strftime("%Y-%m-%dT%H:%M:%S")}
                    if rc != 0:
                        rec["stderr"] = err[-800:]
                    fo.write(json.dumps(rec) + "\n")
                    fo.flush()
                    print(rec["input"], mode, label, k, rc, rec["wall_s"], rec["cpu_s"], f"load {load}", flush=True)
    return 0


def summary(path):
    rows = [json.loads(l) for l in open(path)]
    g = defaultdict(list)
    for r in rows:
        if r["rc"] == 0:
            g[(r["input"], r["mode"], r["build"])].append(r)
    keys = sorted({(i, m) for i, m, _ in g})
    print("| Input | Mode | Base wall s | New wall s | Wall speed-up | Base CPU s | New CPU s | New CPU / wall | 1-thread wall s | Serial fraction | Base peak MB | New peak MB | Load before (%) | n |")
    print("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for inp, mode in keys:
        b, n, s = g.get((inp, mode, "base"), []), g.get((inp, mode, "new"), []), g.get((inp, mode, "new_1thread"), [])
        if not b or not n:
            continue
        med = lambda rs, k: st.median(r[k] for r in rs)
        bw, nw = med(b, "wall_s"), med(n, "wall_s")
        sw = med(s, "wall_s") if s else None
        # Amdahl with p = 8 threads: T8 = T1 (f + (1 - f) / 8).
        f = None
        if sw:
            f = max(0.0, min(1.0, (nw / sw - 1 / 8) / (1 - 1 / 8)))
        loads = [r["load_before_pct"] for r in b + n + s]
        print(f"| `{inp}` | {mode} | {bw:.2f} | {nw:.2f} | {bw / nw:.2f}x | {med(b, 'cpu_s'):.2f} | {med(n, 'cpu_s'):.2f} | "
              f"{med(n, 'cpu_s') / nw:.2f} | {'-' if sw is None else f'{sw:.2f}'} | {'-' if f is None else f'{f:.2f}'} | "
              f"{med(b, 'peak_mb'):.0f} | {med(n, 'peak_mb'):.0f} | {min(loads):.0f}-{max(loads):.0f} | {len(n)} |")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
