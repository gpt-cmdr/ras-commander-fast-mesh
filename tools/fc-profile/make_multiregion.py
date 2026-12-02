"""Seeded random multi-region face_centric inputs (identity and thread tests).

python -I tools/fc-profile/make_multiregion.py <out-dir> [--grids 20] [--pinwheels 20] [--seed 1]

Two families, as in tests/face_centric_threads.rs:
- jittered k x k grids of triangular regions (k = 2..6) with mixed arc sizes
  (spacing, count, unset), floating arcs and both recipes;
- variants of the PR #102 review pinwheel (a 6-triangle walk cycle in the
  size function TIN), with perturbed geometry and region sizes.
"""
import json
import math
import random
import sys
from pathlib import Path


def grid(rng: random.Random, k: int) -> dict:
    cell, n = 200.0, k + 1
    jit = 0.22 * cell
    pts = []
    for j in range(n):
        for i in range(n):
            dx = rng.uniform(-jit, jit) if 0 < i < k else 0.0
            dy = rng.uniform(-jit, jit) if 0 < j < k else 0.0
            pts.append([i * cell + dx, j * cell + dy])
    arcs = []

    def add(a, b):
        arc = {"id": len(arcs) + 1, "from": a + 1, "to": b + 1}
        kind = rng.randrange(4)
        if kind == 0:
            arc["spacing"] = rng.uniform(cell / 9, cell / 3)
        elif kind == 1:
            arc["count"] = 1 + rng.randrange(6)
        if rng.randrange(3) == 0:
            arc["constrain_stretching"] = "floating"
        arcs.append(arc)

    for j in range(n):
        for i in range(k):
            add(j * n + i, j * n + i + 1)
    for j in range(k):
        for i in range(n):
            add(j * n + i, (j + 1) * n + i)
    regions = []
    for j in range(k):
        for i in range(k):
            c = [j * n + i, j * n + i + 1, (j + 1) * n + i + 1, (j + 1) * n + i]
            regions.append({
                "name": f"r{i}_{j}", "type": "triangular",
                "seed": [sum(pts[v][0] for v in c) / 4, sum(pts[v][1] for v in c) / 4],
                "max_size": rng.uniform(cell / 8, cell / 2.5), "growth": rng.uniform(0.05, 0.6),
            })
    return {
        "schema": "face-centric-input/v0",
        "name": f"random {k}x{k} multi-region grid (identity/thread test)",
        "options": {"growth": rng.uniform(0.1, 0.4), "recipe": rng.choice(["", "Default()"]),
                    "arc_rules": "ras2025"},
        "nodes": [{"id": i + 1, "x": p[0], "y": p[1]} for i, p in enumerate(pts)],
        "arcs": arcs,
        "regions": regions,
    }


def pinwheel(rng: random.Random) -> dict:
    r = 100.0 * rng.uniform(0.95, 1.05)
    r2 = 40.0 * rng.uniform(0.9, 1.1)
    big = 500.0 * rng.uniform(0.9, 1.1)
    al = math.radians(rng.uniform(-24.0, -16.0))
    ring = lambda rad, off: [[rad * math.cos(2 * math.pi * k / 3 + off), rad * math.sin(2 * math.pi * k / 3 + off)]
                             for k in range(3)]
    v, u, w = ring(r, 0.0), ring(big, al), ring(r2, 0.0)
    m = [0.5 * (v[0][0] + v[1][0]), 0.5 * (v[0][1] + v[1][1])]
    c = [0.5 * (w[0][0] + w[1][0]), 0.5 * (w[0][1] + w[1][1])]
    pts = v + u + w + [[0.95 * m[0] + 0.05 * c[0], 0.95 * m[1] + 0.05 * c[1]]]
    cen = lambda ix: [sum(pts[i][0] for i in ix) / len(ix), sum(pts[i][1] for i in ix) / len(ix)]
    trap0 = [0.55 * v[1][0] + 0.35 * w[1][0] + 0.10 * m[0], 0.55 * v[1][1] + 0.35 * w[1][1] + 0.10 * m[1]]
    spec = [(3, 4), (4, 5), (5, 3), (0, 1), (1, 2), (2, 0), (0, 3), (1, 4), (2, 5), (1, 3), (2, 4), (0, 5),
            (0, 9), (9, 6), (1, 7), (2, 8), (6, 7), (7, 8), (8, 6)]
    arcs = []
    for i, (a, b) in enumerate(spec):
        arc = {"id": i + 1, "from": a + 1, "to": b + 1, "count": 4 if i >= 12 and i not in (14, 15) else 1}
        if i in (12, 13):
            arc["constrain_stretching"] = "floating"
        arcs.append(arc)
    tri = lambda name, seed, size, g: {"name": name, "type": "triangular", "seed": seed, "max_size": size,
                                       "growth": g}
    regions = [
        tri("pin_B0", cen((3, 4, 1)), 1000.0, 0.0), tri("pin_A0", cen((1, 0, 3)), 1000.0, 0.0),
        tri("pin_B1", cen((4, 5, 2)), 1000.0, 0.0), tri("pin_A1", cen((2, 1, 4)), 1000.0, 0.0),
        tri("pin_B2", cen((5, 3, 0)), 1000.0, 0.0), tri("pin_A2", cen((0, 2, 5)), 1000.0, 0.0),
        tri("trap0", trap0, 200.0 * rng.uniform(0.9, 1.1), 0.0),
        tri("trap1", cen((1, 2, 8, 7)), 200.0 * rng.uniform(0.9, 1.1), 0.0),
        tri("trap2", cen((2, 0, 6, 8)), 200.0 * rng.uniform(0.9, 1.1), 0.0),
        tri("T_center", cen((6, 7, 8)), 40.0 * rng.uniform(0.8, 1.2), rng.uniform(0.6, 0.9)),
    ]
    return {
        "schema": "face-centric-input/v0",
        "name": "random pinwheel (identity/thread test)",
        "options": {"growth": 0.0},
        "nodes": [{"id": i + 1, "x": p[0], "y": p[1]} for i, p in enumerate(pts)],
        "arcs": arcs,
        "regions": regions,
    }


def main(argv):
    out = Path(argv[0])
    out.mkdir(parents=True, exist_ok=True)
    opt = lambda k, d: int(argv[argv.index(k) + 1]) if k in argv else d
    rng = random.Random(opt("--seed", 1))
    for i in range(opt("--grids", 20)):
        k = 2 + i % 5
        (out / f"mr_grid{k}_{i:02d}.json").write_text(json.dumps(grid(rng, k), indent=1))
    for i in range(opt("--pinwheels", 20)):
        (out / f"mr_pinwheel_{i:02d}.json").write_text(json.dumps(pinwheel(rng), indent=1))
    print("written to", out)


if __name__ == "__main__":
    main(sys.argv[1:])
