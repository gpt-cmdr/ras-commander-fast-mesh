"""Test the per-cell ring-edge emission face-numbering hypothesis on fixture JSON (read-only).

Hypothesis E: there is a cell visit order V (each real cell once). Visiting cell c,
HEC walks ring edges t = 0..k-1 (ring[t] -> ring[t+1]) and appends every edge not
already emitted as a new face with A=ring[t], B=ring[t+1], Cell 0 = c.
Usage: python -I tools/probe_face_numbering.py <fixture.json> [...]
V is recovered as the order of first appearance of Cell 0 in HEC's face table
(cells that own no face are appended, they cannot affect numbering).
"""
import json
import sys

import numpy as np


def test(path):
    fx = json.load(open(path))
    n = fx["cell_count"]
    fp = [tuple(r) for r in fx["faces_facepoint_indexes"]]
    fc = [tuple(r) for r in fx["faces_cell_indexes"]]
    rings = [[v for v in r if v >= 0] for r in fx["cells_facepoint_indexes"][:n]]
    visit, seen_c = [], set()
    for c0, _ in fc:
        if c0 < n and c0 not in seen_c:
            seen_c.add(c0)
            visit.append(c0)
    owners_absent = n - len(visit)
    seen, faces = set(), []
    for c in visit:
        r = rings[c]
        for t in range(len(r)):
            a, b = r[t], r[(t + 1) % len(r)]
            k = (min(a, b), max(a, b))
            if k not in seen:
                seen.add(k)
                faces.append((a, b, c))
    exact = sum(1 for i, (a, b, c) in enumerate(faces) if i < len(fp) and fp[i] == (a, b) and fc[i][0] == c)
    first_bad = next(({"i": i, "ours": faces[i], "hec": (fp[i], fc[i])} for i in range(min(len(faces), len(fp)))
                      if not (fp[i] == faces[i][:2] and fc[i][0] == faces[i][2])), None)
    # Characterise the visit order.
    v = np.array(visit)
    centers = np.array(fx["cells_center_coordinate"][:n])
    res = {"file": fx["provenance"]["source_file"], "area": fx["provenance"]["area"],
           "version": fx["provenance"]["file_version"], "faces": len(fp), "emitted": len(faces),
           "exact_faces": exact, "first_mismatch": first_bad, "cells_owning_no_face": owners_absent,
           "visit_head": visit[:24],
           "visit_is_identity": bool(np.array_equal(v, np.arange(len(v)))),
           "visit_ascending_steps_frac": float((np.diff(v) > 0).mean()) if len(v) > 1 else None,
           "visit_step_eq_1_frac": float((np.diff(v) == 1).mean()) if len(v) > 1 else None}
    # Does each cell start emission at ring index 0? (implied by exact match)
    return res


if __name__ == "__main__":
    print(json.dumps([test(p) for p in sys.argv[1:]], indent=1, default=str))
