"""Structural comparison of two HEC-RAS 2D meshes (read-only).

python -I tools/compare_reference_meshes.py <a.g##.hdf> <b.g##.hdf> [area ...]  -> JSON to stdout
Matches facepoints and real cell centers by nearest coordinate (1-unit grid hash),
then compares faces as undirected facepoint pairs, face direction, and cell rings
up to rotation. Read-only on both files; requires h5py and numpy.
"""
from __future__ import annotations

import json
import sys

import h5py
import numpy as np


def load(path, area):
    with h5py.File(path, "r") as f:
        base = f["Geometry/2D Flow Areas"]
        attrs = {r["Name"].decode().strip(): r for r in base["Attributes"][()]}
        g = base[area]
        d = {k: g[k][()] for k in (
            "FacePoints Coordinate", "FacePoints Is Perimeter", "Faces FacePoint Indexes",
            "Faces Cell Indexes", "Cells Center Coordinate", "Cells FacePoint Indexes",
            "FacePoints Face and Orientation Info", "FacePoints Face and Orientation Values",
            "Faces Perimeter Info", "Faces Perimeter Values")}
        d["n_real"] = int(attrs[area]["Cell Count"])
        ci = base["Cell Info"][()]
        names = [r["Name"].decode().strip() for r in base["Attributes"][()]]
        i = names.index(area)
        s, n = ci[i]
        d["seeds"] = base["Cell Points"][()][s:s + n]
    return d


def match_points(a, b):
    """Greedy nearest match of a->b using a grid hash; returns index map and distances."""
    from collections import defaultdict
    cell = 1.0
    grid = defaultdict(list)
    for j, (x, y) in enumerate(b):
        grid[(int(np.floor(x / cell)), int(np.floor(y / cell)))].append(j)
    m = np.full(len(a), -1)
    dist = np.full(len(a), np.inf)
    for i, (x, y) in enumerate(a):
        gx, gy = int(np.floor(x / cell)), int(np.floor(y / cell))
        best, bd = -1, np.inf
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for j in grid.get((gx + dx, gy + dy), ()):
                    dd = np.hypot(b[j, 0] - x, b[j, 1] - y)
                    if dd < bd:
                        best, bd = j, dd
        m[i], dist[i] = best, bd
    return m, dist


def ring(row):
    return [int(v) for v in row if v >= 0]


def canon(r):
    k = r.index(min(r))
    return tuple(r[k:] + r[:k])


def compare(pa, pb, area):
    A, B = load(pa, area), load(pb, area)
    out = {"area": area}
    out["counts"] = {k: [int(len(A[k])), int(len(B[k]))] for k in ("FacePoints Coordinate", "Faces FacePoint Indexes", "Cells Center Coordinate")}
    out["n_real"] = [A["n_real"], B["n_real"]]
    out["seeds_identical"] = bool(A["seeds"].shape == B["seeds"].shape and np.array_equal(A["seeds"], B["seeds"]))
    out["real_centers_identical_order"] = bool(np.array_equal(A["Cells Center Coordinate"][:A["n_real"]], B["Cells Center Coordinate"][:B["n_real"]])) if A["n_real"] == B["n_real"] else False
    out["real_centers_equal_seeds"] = [bool(np.array_equal(A["Cells Center Coordinate"][:A["n_real"]], A["seeds"])), bool(np.array_equal(B["Cells Center Coordinate"][:B["n_real"]], B["seeds"]))]
    fa, fb = A["FacePoints Coordinate"], B["FacePoints Coordinate"]
    m, dist = match_points(fa, fb)
    finite = dist[np.isfinite(dist)]
    out["facepoints"] = {
        "same_index_exact": int(sum(1 for i in range(min(len(fa), len(fb))) if np.array_equal(fa[i], fb[i]))),
        "matched_within_1e-9": int((dist <= 1e-9).sum()),
        "matched_within_1e-3": int((dist <= 1e-3).sum()),
        "unmatched_gt_1e-3": int((dist > 1e-3).sum()),
        "max_matched_dist_le_1ft": float(finite[finite <= 1.0].max()) if (finite <= 1.0).any() else None,
        "identity_map": int((m == np.arange(len(fa))).sum()),
    }
    bad = np.where(dist > 1e-3)[0]
    out["facepoints"]["unmatched_examples"] = [{"a_index": int(i), "a_xy": fa[i].tolist(), "nearest_b": int(m[i]), "dist": float(dist[i])} for i in bad[:10]]
    good = dist <= 1e-6
    # Faces as undirected pairs of matched facepoints.
    fpa, fpb = A["Faces FacePoint Indexes"], B["Faces FacePoint Indexes"]
    bkey = {}
    for j, (x, y) in enumerate(fpb):
        bkey[(min(x, y), max(x, y))] = j
    same_num, same_dir, rev, missing = 0, 0, 0, 0
    perm = np.full(len(fpa), -1)
    for i, (x, y) in enumerate(fpa):
        if not (good[x] and good[y]):
            missing += 1
            continue
        X, Y = m[x], m[y]
        j = bkey.get((min(X, Y), max(X, Y)))
        if j is None:
            missing += 1
            continue
        perm[i] = j
        same_num += int(j == i)
        if fpb[j][0] == X:
            same_dir += 1
        else:
            rev += 1
    out["faces"] = {"matched": int((perm >= 0).sum()), "unmatched_in_a": missing, "same_number": same_num,
                    "same_direction": same_dir, "reversed": rev}
    # Rings of real cells mapped through facepoint matching, by center position.
    ca, cb = A["Cells Center Coordinate"][:A["n_real"]], B["Cells Center Coordinate"][:B["n_real"]]
    cm, cd = match_points(ca, cb)
    rings_same, rings_rot, rings_diff = 0, 0, 0
    diff_examples = []
    for i in range(len(ca)):
        if cd[i] > 1e-6:
            rings_diff += 1
            continue
        ra = [int(m[v]) if good[v] else -999 for v in ring(A["Cells FacePoint Indexes"][i])]
        rb = ring(B["Cells FacePoint Indexes"][cm[i]])
        if ra == rb:
            rings_same += 1
        elif -999 not in ra and len(ra) == len(rb) and canon(ra) == canon(rb):
            rings_rot += 1
        else:
            rings_diff += 1
            if len(diff_examples) < 5:
                diff_examples.append({"cell_a": i, "cell_b": int(cm[i]), "ring_a_mapped": ra, "ring_b": rb})
    out["cells"] = {"center_matched_exact": int((cd <= 1e-9).sum()), "center_same_index": int((cm == np.arange(len(ca))).sum()),
                    "rings_identical": rings_same, "rings_rotated": rings_rot, "rings_different": rings_diff, "diff_examples": diff_examples}
    out["faces_perm_identity_prefix"] = int(next((i for i in range(len(perm)) if perm[i] != i), len(perm)))
    return out


if __name__ == "__main__":
    pa, pb = sys.argv[1], sys.argv[2]
    areas = sys.argv[3:]
    if not areas:
        with h5py.File(pb, "r") as f:
            areas = [r["Name"].decode().strip() for r in f["Geometry/2D Flow Areas/Attributes"][()]]
    print(json.dumps([compare(pa, pb, a) for a in areas], indent=1, default=str))
