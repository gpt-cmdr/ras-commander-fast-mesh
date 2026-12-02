"""Per-input table from a bench.py JSONL (+ the fc-profile folded stacks next to it).

python -I tools/fc-profile/summarize.py <bench.jsonl> <tmp-dir> [--json <out.json>]

For each input: cells, median wall and CPU, peak working set, harness stages,
and the CPU split of `generate` into pipeline stages (from <tmp>/<stem>.*.folded).
"""
import json
import statistics
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import analyze  # noqa: E402

rows = [json.loads(l) for l in open(sys.argv[1])]
tmp = Path(sys.argv[2])
by = defaultdict(list)
for r in rows:
    if r.get("rc") == 0:
        by[(r["input"], r["mode"])].append(r)
out = []
for (inp, mode), rs in sorted(by.items(), key=lambda kv: (kv[0][0].rsplit("_", 1)[0], kv[1][0].get("cells", 0))):
    med = lambda k: statistics.median(r[k] for r in rs if k in r)
    st = defaultdict(list)
    for r in rs:
        for k, v in r.get("stages", {}).items():
            st[k].append(v)
    rec = {"input": inp, "mode": mode, "n": len(rs), "cells": rs[0].get("cells"), "wall_s": med("wall_s"),
           "cpu_s": med("cpu_s") if "cpu_s" in rs[0] else None, "peak_wset_mb": med("peak_wset_mb"),
           "stages_s": {k: statistics.median(v) for k, v in st.items()},
           "runs_wall_s": [r["wall_s"] for r in rs], "cpu_before_pct": [r["cpu_before_pct"] for r in rs]}
    folded = sorted(tmp.glob(f"{inp}.{mode}.*.folded"))
    folded = [f for f in folded if not f.name.endswith(".samples.folded")]
    if folded:
        fr = analyze.load(folded)
        tot = sum(n for _, n in fr) or 1
        split = defaultdict(int)
        for frames, n in fr:
            split[analyze.stage_of(frames)] += n
        rec["cpu_split"] = {k: round(v / tot, 4) for k, v in sorted(split.items(), key=lambda kv: -kv[1])}
    out.append(rec)
for r in out:
    sp = r.get("cpu_split", {})
    top = ", ".join(f"{k} {v*100:.0f}%" for k, v in list(sp.items())[:5])
    print(f"{r['input']:24} {r['mode']:10} n={r['n']} cells {r['cells']:>8} wall {r['wall_s']:7.2f} "
          f"cpu {r['cpu_s'] if r['cpu_s'] is not None else '-':>7} peak {r['peak_wset_mb']:7.0f} MB | {top}")
if "--json" in sys.argv:
    json.dump(out, open(sys.argv[sys.argv.index("--json") + 1], "w"), indent=1)
