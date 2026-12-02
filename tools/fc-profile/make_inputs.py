"""Write the scaled face_centric profiling inputs (timing only; no RAS2025 reference).

python -I tools/fc-profile/make_inputs.py <repo> <parity-input-root> <out-dir>

Every spacing, region size, dx and dy is divided by the factor, as in
the corpus harness; `count` arcs are kept. `nods` is floodplain_channel
without `default_spacing` (its floodplains take the lattice path). `fix_grid`
is a synthetic square crossed by k horizontal and k vertical breaklines that
meet without nodes, so `fix_conceptual` has k*k crossings to split.
"""
import copy
import json
import math
import sys
from pathlib import Path

repo, parity, out = (Path(a) for a in sys.argv[1:4])
out.mkdir(parents=True, exist_ok=True)
ex = repo / "examples" / "face_centric"

BASES = {  # name -> (source, spacing divisors)
    "tri_square": (ex / "ras2025/tri_square.json", [3.3, 7.3, 16, 33, 46]),
    "cart_rotated": (ex / "ras2025/cart_rotated.json", [3.3, 7.3, 16, 33]),
    "channel_quad": (ex / "ras2025/channel_quad.json", [1.8, 4, 8.7, 17]),
    "floodplain_channel": (ex / "floodplain_channel.json", [2.2, 5, 10, 20, 33]),
    "hole_square": (ex / "ras2025/hole_square.json", [2.9, 6.4, 14, 30]),
    "unset_arcs": (ex / "ras2025/unset_arcs.json", [2.9, 6.4, 14, 30]),
    "m_part_with_hole": (parity / "v5/m_part_with_hole.json", [3, 6.6, 15, 31]),
    "i_blank_both": (parity / "v5/i_blank_both.json", [3.4, 7.6, 17, 36]),
}


def scaled(d: dict, f: float) -> dict:
    d = copy.deepcopy(d)
    d["name"] = f"{d.get('name', '')} [spacing / {f:g}, timing only]"
    o = d.setdefault("options", {})
    if "default_spacing" in o:
        o["default_spacing"] = o["default_spacing"] / f
    o["max_points"] = 20_000_000
    for r in d.get("regions", []):
        for k in ("max_size", "spacing", "size", "dx", "dy"):
            if isinstance(r.get(k), (int, float)):
                r[k] = r[k] / f
    for a in d.get("arcs", []):
        for k in ("spacing", "size"):
            if isinstance(a.get(k), (int, float)):
                a[k] = a[k] / f
    return d


def fix_grid(k: int, spacing: float) -> dict:
    nodes = [{"id": 1, "x": 0, "y": 0}, {"id": 2, "x": 1000, "y": 0},
             {"id": 3, "x": 1000, "y": 1000}, {"id": 4, "x": 0, "y": 1000}]
    arcs = [{"id": i, "from": i, "to": i % 4 + 1} for i in range(1, 5)]
    nid, aid = 5, 5
    for j in range(k):  # interior breaklines, inset so they cross only each other
        t = 100 + 800 * (j + 0.5) / k
        for (x0, y0, x1, y1) in ((50, t, 950, t + 7), (t, 50, t + 7, 950)):
            nodes += [{"id": nid, "x": x0, "y": y0}, {"id": nid + 1, "x": x1, "y": y1}]
            arcs.append({"id": aid, "from": nid, "to": nid + 1})
            nid, aid = nid + 2, aid + 1
    return {"schema": "face-centric-input/v0",
            "name": f"Synthetic {k}x{k} crossing breaklines (fix_conceptual timing)",
            "units": "ft (synthetic)",
            "options": {"default_spacing": spacing, "growth": 0.2, "fix_conceptual": True,
                        "max_points": 20_000_000},
            "nodes": nodes, "arcs": arcs,
            "regions": [{"name": "tri", "seed": [20, 20], "type": "triangular", "max_size": spacing}]}


written = []
for name, (src, factors) in BASES.items():
    d = json.loads(src.read_text())
    for f in [1] + factors:
        p = out / f"{name}_x{f:g}.json"
        p.write_text(json.dumps(scaled(d, f) if f != 1 else d, indent=1))
        written.append(p)
fc = json.loads((ex / "floodplain_channel.json").read_text())
del fc["options"]["default_spacing"]
for f in [1, 2.2, 5, 10, 20, 33]:
    p = out / f"nods_x{f:g}.json"
    p.write_text(json.dumps(scaled(fc, f), indent=1))
    written.append(p)
for k, s in ((4, 20.0), (8, 9.0), (16, 4.0), (32, 2.0)):
    p = out / f"fix_grid_k{k}.json"
    p.write_text(json.dumps(fix_grid(k, s), indent=1))
    written.append(p)
print(len(written), "inputs in", out)
