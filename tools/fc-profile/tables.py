"""Markdown tables for docs/performance-face-centric.md from the fc-profile runs.

python -I tools/fc-profile/tables.py <data-dir>

Reads <data>/timing.jsonl (+ timing/*.json for per-stage CPU), the sampled
profile pass <data>/prof/*.standalone.0.folded, export.jsonl, ours_default.jsonl,
ras2025.jsonl and ras2025_cpu.jsonl.
"""
import json
import re
import statistics as st
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import analyze  # noqa: E402

D = Path(sys.argv[1])
LAYOUT = {
    "tri_square": "all-triangle (paver)",
    "unset_arcs": "unset-arc size inference",
    "i_blank_both": "blank arcs and region (inference)",
    "cart_rotated": "Cartesian (rotated 30°)",
    "channel_quad": "quad channel + triangular floodplains",
    "floodplain_channel": "quad + Cartesian + hole + 2 floodplains",
    "nods": "floodplain_channel, no default spacing",
    "hole_square": "hole tied to the perimeter",
    "m_part_with_hole": "part with a hole (+ second part)",
    "fix_grid": "Fix Conceptual Mesh (k×k crossings)",
}
GEN_STAGES = ["discretize", "size_function_inference", "paver", "quad_patch_harmonic", "cartesian",
              "lattice_cdt_refine", "cleanup_optimizer", "cells_topology_centres", "input_arrangement",
              "fix_conceptual", "generate_other"]
SHORT = {"discretize": "disc", "size_function_inference": "size", "paver": "paver", "quad_patch_harmonic": "quad",
         "cartesian": "cart", "lattice_cdt_refine": "CDT/refine", "cleanup_optimizer": "recipe",
         "cells_topology_centres": "cells/centres", "input_arrangement": "arr", "fix_conceptual": "fix",
         "generate_other": "other"}


def lay(stem):
    return re.sub(r"_(x[\d.]+|k\d+)$", "", stem)


def med(v):
    v = [x for x in v if x is not None]
    return st.median(v) if v else None


def stage_cpu(tmpdir, stem, mode):
    out = defaultdict(list)
    for f in tmpdir.glob(f"{stem}.{mode}.*.json"):
        try:
            s = json.loads(f.read_text())
        except ValueError:  # a run that failed while writing (disk full)
            continue
        for r in s["stages"]:
            out[r["stage"]].append(r["cpu_seconds"])
    return {k: med(v) for k, v in out.items()}


def gen_split(stem):
    f = D / "prof" / f"{stem}.standalone.0.folded"
    if not f.exists():
        return None
    rows = [(fr, n) for fr, n in analyze.load([f]) if fr[0] == "generate"]
    tot = sum(n for _, n in rows)
    if tot < 2000:  # under ~0.2 CPU-s of samples: too few to split
        return None
    sp = defaultdict(int)
    for fr, n in rows:
        sp[analyze.stage_of(fr)] += n
    return {k: v / tot for k, v in sp.items()}


def fmt(x, d=2):
    return "–" if x is None else (f"{x:.{d}f}" if x < 100 else f"{x:.0f}")


rows = [json.loads(l) for l in open(D / "timing.jsonl")]
by = defaultdict(list)
for r in rows:
    if r["rc"] == 0:
        by[r["input"]].append(r)

print("## Timing table (generate + validate)\n")
print("| Layout | Input | Cells | Wall s (median) | CPU s (median) | Peak WS MB | read | generate | validate | CPU before (%) | n |")
print("|---|---|---|---|---|---|---|---|---|---|---|")
for stem in sorted(by, key=lambda s: (lay(s), by[s][0]["cells"])):
    rs = by[stem]
    sc = stage_cpu(D / "timing", stem, "generate")
    load = [round(r["cpu_before_pct"]) for r in rs]
    print(f"| {LAYOUT.get(lay(stem), lay(stem))} | `{stem}` | {rs[0]['cells']:,} | {fmt(med([r['wall_s'] for r in rs]))} | "
          f"{fmt(med([r.get('cpu_s') for r in rs]))} | {med([r['peak_wset_mb'] for r in rs]):.0f} | "
          f"{fmt(sc.get('read_parse'))} | {fmt(sc.get('generate'))} | {fmt(sc.get('validate'))} | "
          f"{min(load)}–{max(load)} | {len(rs)} |")

print("\n## Generate split (share of generate CPU, sampled pass)\n")
print("| Input | Cells | generate CPU s | " + " | ".join(SHORT[s] for s in GEN_STAGES) + " |")
print("|---|---|---|" + "---|" * len(GEN_STAGES))
for stem in sorted(by, key=lambda s: (lay(s), by[s][0]["cells"])):
    sp = gen_split(stem)
    if not sp:
        continue
    g = stage_cpu(D / "timing", stem, "generate").get("generate")
    cells = " | ".join(f"{sp.get(s, 0) * 100:.0f}%" if sp.get(s, 0) >= 0.005 else "·" for s in GEN_STAGES)
    print(f"| `{stem}` | {by[stem][0]['cells']:,} | {fmt(g)} | {cells} |")

# Export.
ex = [json.loads(l) for l in open(D / "export.jsonl")]
eb = defaultdict(list)
for r in ex:
    if r["rc"] == 0:
        eb[(r["input"], r["mode"])].append(r)
print("\n## Export (7.0.1 geometry HDF)\n")
print("| Input | Cells | Parts | Mode | Wall s | CPU s (process) | split_parts CPU s | write+verify CPU s | write+verify wall s | Peak WS MB |")
print("|---|---|---|---|---|---|---|---|---|---|")
for (stem, mode), rs in sorted(eb.items(), key=lambda kv: (kv[1][0]["cells"], kv[0][1])):
    sc = stage_cpu(D / "export", stem, mode)
    ww = med([r["stages"].get("export_write") for r in rs])
    print(f"| `{stem}` | {rs[0]['cells']:,} | {rs[0].get('parts')} | {mode} | {fmt(med([r['wall_s'] for r in rs]))} | "
          f"{fmt(med([r.get('process_cpu_s') or r.get('cpu_s') for r in rs]))} | {fmt(sc.get('split_parts'))} | "
          f"{fmt(sc.get('export_write'))} | {fmt(ww)} | {med([r['peak_wset_mb'] for r in rs]):.0f} |")

# RAS2025 comparison.
rr = [json.loads(l) for l in open(D / "ras2025.jsonl")]
startup = med([r["wall_s"] for r in rr if r["kind"] == "startup"])
rb = defaultdict(list)
for r in rr:
    if r["kind"] == "generate-mesh" and not r["failed"]:
        rb[r["input"]].append(r)
rc = {json.loads(l)["input"]: json.loads(l) for l in open(D / "ras2025_cpu.jsonl") if '"generate-mesh"' in l}
od = defaultdict(list)
for l in open(D / "ours_default.jsonl"):
    r = json.loads(l)
    if r["rc"] == 0:
        od[r["input"]].append(r)
print(f"\n## RAS2025 versus face_centric, same inputs (`Default()` recipe); RAS2025 `ras --version` start-up median {startup:.2f} s\n")
print("| Input | RAS2025 cells | ours cells | RAS2025 `generate-mesh` wall s (median of 3) | RAS2025 process CPU s (n=1) | ours wall s | ours CPU s (read+generate) | ratio of walls |")
print("|---|---|---|---|---|---|---|---|")
for stem in sorted(rb, key=lambda s: (lay(s.replace("_default", "").replace("p", ".")), rb[s][0]["cells"] or 0)):
    rs, os_ = rb[stem], od.get(stem, [])
    sc = stage_cpu(D / "ours_default", stem, "generate")
    ow = med([r["stages"]["read_parse"] + r["stages"]["generate"] for r in os_]) if os_ else None
    oc = (sc.get("read_parse") or 0) + (sc.get("generate") or 0) if sc else None
    rw = med([r["wall_s"] for r in rs])
    c = rc.get(stem)
    print(f"| `{stem}` | {rs[0]['cells']:,} | {os_[0]['cells'] if os_ else '–':,} | {fmt(rw)} | "
          f"{fmt(c['process_cpu_s']) + f' ({c[chr(109)+chr(97)+chr(120)+chr(95)+chr(116)+chr(104)+chr(114)+chr(101)+chr(97)+chr(100)+chr(115)]} threads)' if c else '–'} | "
          f"{fmt(ow)} | {fmt(oc)} | {fmt(rw / ow, 1) if ow else '–'}× |")
