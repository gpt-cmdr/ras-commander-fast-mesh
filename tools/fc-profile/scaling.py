"""Scaling exponents per layout from summarize.py JSON: least squares of log(time) on log(cells).

python -I tools/fc-profile/scaling.py <timing_summary.json> [--min-cells 40000] [--stage generate]
"""
import json
import math
import re
import sys
from collections import defaultdict

rows = json.load(open(sys.argv[1]))
mn = int(sys.argv[sys.argv.index("--min-cells") + 1]) if "--min-cells" in sys.argv else 40000
stage = sys.argv[sys.argv.index("--stage") + 1] if "--stage" in sys.argv else None


def fit(pts):
    xs = [math.log(c) for c, _ in pts]
    ys = [math.log(t) for _, t in pts]
    n = len(pts)
    mx, my = sum(xs) / n, sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    return sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sxx if sxx else float("nan")


by = defaultdict(list)
for r in rows:
    lay = re.sub(r"_(x[\d.]+|k\d+)$", "", r["input"])
    by[lay].append(r)
out = {}
for lay, rs in sorted(by.items()):
    rs = [r for r in rs if r["cells"] and r["cells"] >= mn]
    if len(rs) < 2:
        continue
    def val(r, k):
        return r["stages_s"].get(stage) if stage else r[k]
    w = fit([(r["cells"], val(r, "wall_s")) for r in rs if val(r, "wall_s")])
    c = fit([(r["cells"], r["cpu_s"]) for r in rs if r.get("cpu_s")]) if not stage else float("nan")
    out[lay] = {"wall_exp": round(w, 2), "cpu_exp": round(c, 2), "cells": [r["cells"] for r in rs]}
    print(f"{lay:20} wall^{w:5.2f}  cpu^{c:5.2f}  over {min(r['cells'] for r in rs)}..{max(r['cells'] for r in rs)} cells ({len(rs)} sizes)")
if "--json" in sys.argv:
    json.dump(out, open(sys.argv[sys.argv.index("--json") + 1], "w"), indent=1)
