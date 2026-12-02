"""Top allocation sites of a dhat-heap.json (dhat-rs), by block count and by bytes at the global peak.

python -I tools/fc-profile/dhat_top.py <dhat-heap.json> [--top 12]

Each site is the innermost frame inside ras_commander_fast_mesh (or the harness).
"""
import json
import re
import sys
from collections import Counter

d = json.load(open(sys.argv[1]))
top = int(sys.argv[sys.argv.index("--top") + 1]) if "--top" in sys.argv else 12
ftbl = d["ftbl"]


def site(fs):
    for i in fs:
        f = ftbl[i]
        if "ras_commander_fast_mesh::" in f and "alloc::" not in f.split(":")[0]:
            m = re.search(r"(ras_commander_fast_mesh::[^\s(]+)", f)
            loc = re.search(r"\(([^)]*\.rs):(\d+)", f)
            name = (m.group(1) if m else f).replace("ras_commander_fast_mesh::", "")
            return name[:110] + (f" ({loc.group(1).split(chr(92))[-1]}:{loc.group(2)})" if loc else "")
    return ftbl[fs[0]][:110] if fs else "?"


blocks, gmax, tbytes = Counter(), Counter(), Counter()
for pp in d["pps"]:
    s = site(pp["fs"])
    blocks[s] += pp["tbk"]
    tbytes[s] += pp["tb"]
    gmax[s] += pp.get("gb", 0)
TB, TK, GB = sum(tbytes.values()), sum(blocks.values()), sum(gmax.values())
print(f"total {TB / 2**20:.0f} MiB in {TK:,} blocks; at global peak {GB / 2**20:.0f} MiB")
print("\n[allocations by block count]")
for k, v in blocks.most_common(top):
    print(f"  {v / TK * 100:5.1f}%  {v:>11,}  {k}")
print("\n[bytes live at the global peak]")
for k, v in gmax.most_common(top):
    print(f"  {v / GB * 100:5.1f}%  {v / 2**20:8.1f} MiB  {k}")
