"""Targeted quad-channel (bend) inputs for the RAS2025 along-count rule (b_* references).

python examples/face_centric/ras2025/isolation/bend.py <outdir> [--raw]
`--raw` also writes `raw_<case>` variants with the region Recipe set to "".
Quad-only regions: bank arcs (spacing 25 unless noted), straight end arcs with count 8.
"""
import json, math, sys, copy
from pathlib import Path

BANK = [[100, 447.02282], [200, 476.084521], [300, 476.084521], [400, 447.02282], [500, 400.0],
        [600, 352.97718], [700, 323.915479], [800, 323.915479], [900, 352.97718], [1000, 400.0],
        [1100, 447.02282], [1200, 476.084521], [1300, 476.084521], [1400, 447.02282], [1500, 400.0],
        [1600, 352.97718], [1700, 323.915479], [1800, 323.915479], [1900, 352.97718]]


def quad(bank_lo, bank_hi, spacing=25.0, cross=8, size=25.0, sp_hi=None, cross_e=None):
    """bank_lo: list of points from left end to right end (lower bank); bank_hi likewise (upper)."""
    p0, p1 = bank_lo[0], bank_lo[-1]
    q0, q1 = bank_hi[0], bank_hi[-1]
    nodes = [{"id": 1, "x": p0[0], "y": p0[1]}, {"id": 2, "x": p1[0], "y": p1[1]},
             {"id": 3, "x": q1[0], "y": q1[1]}, {"id": 4, "x": q0[0], "y": q0[1]}]
    arcs = [{"id": 1, "from": 1, "to": 2, "spacing": spacing, "vertices": [list(v) for v in bank_lo[1:-1]]},
            {"id": 2, "from": 2, "to": 3, "count": cross_e or cross},
            {"id": 3, "from": 4, "to": 3, "spacing": sp_hi or spacing, "vertices": [list(v) for v in bank_hi[1:-1]]},
            {"id": 4, "from": 4, "to": 1, "count": cross}]
    for a in arcs:
        if not a.get("vertices"):
            a.pop("vertices", None)
    mid = [(bank_lo[len(bank_lo) // 2][0] + bank_hi[len(bank_hi) // 2][0]) / 2,
           (bank_lo[len(bank_lo) // 2][1] + bank_hi[len(bank_hi) // 2][1]) / 2]
    if len(bank_lo) == 2 and len(bank_hi) == 2:  # straight banks: the centre
        mid = [(p0[0] + p1[0] + q0[0] + q1[0]) / 4, (p0[1] + p1[1] + q0[1] + q1[1]) / 4]
    spec = {"schema": "face-centric-input/v0", "name": "bend experiment", "units": "ft",
            "options": {"growth": 0.2}, "nodes": nodes, "arcs": arcs,
            "regions": [{"name": "channel", "seed": mid, "type": "quad", "corners": [1, 2, 3, 4]}]}
    extra = {"regions": {"0": {"ConstantSize": size, "SecondaryConstantSize": size}}}
    return spec, extra


def meander(amp=1.0, y0=0.0):
    return [[0.0, y0]] + [[x, y0 + amp * (y - 400.0)] for x, y in BANK] + [[2000.0, y0]]


def sector(r, theta_deg, n=64):
    t = math.radians(theta_deg)
    # from angle pi (left) clockwise to pi - theta; centre (0, 0); lower bank = inner radius
    return [[r * math.cos(math.pi - t * k / n), r * math.sin(math.pi - t * k / n)] for k in range(n + 1)]


CASES = {}
for w in [50, 100, 200, 400]:
    CASES[f"b_w{w}"] = quad(meander(1.0, 0.0), meander(1.0, float(w)))
for a in [0.25, 0.75, 1.5]:
    CASES[f"b_a{a}"] = quad(meander(a, 0.0), meander(a, 200.0))
CASES["b_one_meander"] = quad(meander(1.0, 0.0), [[0.0, 200.0], [2000.0, 200.0]])
CASES["b_one_straight"] = quad([[0.0, 0.0], [2000.0, 0.0]], meander(1.0, 200.0))
for th in [90, 180]:
    inner, outer = sector(400.0, th), sector(600.0, th)
    CASES[f"b_sector{th}"] = quad(inner, outer)
CASES["b_w200_sp40"] = quad(meander(1.0, 0.0), meander(1.0, 200.0), spacing=40.0)
# v5: a straight channel (the harmonic map is nearly affine) and changes of
# the count across (8 at the west end, 12 at the east end).
CASES["b_str"] = quad([[0.0, 0.0], [2000.0, 0.0]], [[0.0, 200.0], [2000.0, 200.0]])
CASES["b_str_c8x12"] = quad([[0.0, 0.0], [2000.0, 0.0]], [[0.0, 200.0], [2000.0, 200.0]], cross_e=12)
CASES["b_w200_c8x12"] = quad(meander(1.0, 0.0), meander(1.0, 200.0), cross_e=12)


def main():
    out = Path(sys.argv[1]); out.mkdir(parents=True, exist_ok=True)
    raw = "--raw" in sys.argv
    for name, (spec, extra) in CASES.items():
        for variant in [""] + (["raw_"] if raw else []):
            e = copy.deepcopy(extra)
            if variant:
                e["regions"]["0"]["Recipe"] = ""
            (out / f"{variant}{name}.json").write_text(json.dumps(spec, indent=1) + "\n")
            (out / f"{variant}{name}.ras2025.json").write_text(json.dumps(e) + "\n")
    print(len(CASES))


if __name__ == "__main__":
    main()
