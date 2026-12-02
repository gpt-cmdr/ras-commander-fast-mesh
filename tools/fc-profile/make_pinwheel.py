"""Neon's PR #102 reproducer: a 10-node, 19-arc, 10-region conceptual mesh whose
size-function CDT has a 6-triangle walk cycle (pinwheel) around the centre region.

python -I tools/fc-profile/make_pinwheel.py <out.json>

A size-function walk that starts inside the pinwheel ring cycles until it gives
up (`None`), while a walk that starts elsewhere reaches the centre triangle.
Sequential paving leaves the cursor in the ring before `T_center`, so a
parallel region must not reuse a result computed from another cursor.
"""
import json
import math
import sys
from pathlib import Path

r, r2, R, al = 100.0, 40.0, 500.0, math.radians(-20.0)
v = [[r * math.cos(2 * math.pi * k / 3), r * math.sin(2 * math.pi * k / 3)] for k in range(3)]
u = [[R * math.cos(2 * math.pi * k / 3 + al), R * math.sin(2 * math.pi * k / 3 + al)] for k in range(3)]
w = [[r2 * math.cos(2 * math.pi * k / 3), r2 * math.sin(2 * math.pi * k / 3)] for k in range(3)]
m = [0.5 * (v[0][0] + v[1][0]), 0.5 * (v[0][1] + v[1][1])]
c = [0.5 * (w[0][0] + w[1][0]), 0.5 * (w[0][1] + w[1][1])]
bend = [0.95 * m[0] + 0.05 * c[0], 0.95 * m[1] + 0.05 * c[1]]
pts = v + u + w + [bend]


def centroid(idxs):
    return [sum(pts[i][0] for i in idxs) / len(idxs), sum(pts[i][1] for i in idxs) / len(idxs)]


seed_trap0 = [0.55 * v[1][0] + 0.35 * w[1][0] + 0.10 * m[0], 0.55 * v[1][1] + 0.35 * w[1][1] + 0.10 * m[1]]
arc_specs = [
    (3, 4, 1, None), (4, 5, 1, None), (5, 3, 1, None),
    (0, 1, 1, None), (1, 2, 1, None), (2, 0, 1, None),
    (0, 3, 1, None), (1, 4, 1, None), (2, 5, 1, None),
    (1, 3, 1, None), (2, 4, 1, None), (0, 5, 1, None),
    (0, 9, 4, "floating"), (9, 6, 4, "floating"),
    (1, 7, 1, None), (2, 8, 1, None),
    (6, 7, 4, None), (7, 8, 4, None), (8, 6, 4, None),
]
doc = {
    "schema": "face-centric-input/v0",
    "name": "PR #102 review: size-function CDT walk cycle around the centre region (Neon)",
    "nodes": [{"id": i + 1, "x": pts[i][0], "y": pts[i][1]} for i in range(10)],
    "arcs": [
        {"id": i + 1, "from": a + 1, "to": b + 1, "count": cnt, **({"constrain_stretching": cs} if cs else {})}
        for i, (a, b, cnt, cs) in enumerate(arc_specs)
    ],
    "regions": [
        {"name": "pin_B0", "type": "triangular", "seed": centroid((3, 4, 1)), "max_size": 1000.0, "growth": 0.0},
        {"name": "pin_A0", "type": "triangular", "seed": centroid((1, 0, 3)), "max_size": 1000.0, "growth": 0.0},
        {"name": "pin_B1", "type": "triangular", "seed": centroid((4, 5, 2)), "max_size": 1000.0, "growth": 0.0},
        {"name": "pin_A1", "type": "triangular", "seed": centroid((2, 1, 4)), "max_size": 1000.0, "growth": 0.0},
        {"name": "pin_B2", "type": "triangular", "seed": centroid((5, 3, 0)), "max_size": 1000.0, "growth": 0.0},
        {"name": "pin_A2", "type": "triangular", "seed": centroid((0, 2, 5)), "max_size": 1000.0, "growth": 0.0},
        {"name": "trap0", "type": "triangular", "seed": seed_trap0, "max_size": 200.0, "growth": 0.0},
        {"name": "trap1", "type": "triangular", "seed": centroid((1, 2, 8, 7)), "max_size": 200.0, "growth": 0.0},
        {"name": "trap2", "type": "triangular", "seed": centroid((2, 0, 6, 8)), "max_size": 200.0, "growth": 0.0},
        {"name": "T_center", "type": "triangular", "seed": centroid((6, 7, 8)), "max_size": 40.0, "growth": 0.8},
    ],
    "options": {"growth": 0.0},
}
Path(sys.argv[1]).write_text(json.dumps(doc, indent=2) + "\n")
