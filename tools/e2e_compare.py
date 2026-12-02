"""Compare e2e acceptance runs with a baseline run (max WSE by nearest cell, volume accounting).

python -I tools/e2e_compare.py <runs dir> <baseline label> <label> [<label> ...] [--json out.json]

Meshes differ between runs, so each cell of a run is paired with the baseline cell whose
computational center is nearest. A pair is compared when both cells are wet (max WSE more than
0.01 above the cell's minimum elevation). Reads the `<area>.npz` files and `evidence.json`
written by e2e_acceptance.py.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np


def nearest(src: np.ndarray, dst: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Index of and distance to the nearest `dst` point for each `src` point (chunked brute force)."""
    idx = np.empty(len(src), dtype=np.int64)
    dist = np.empty(len(src))
    for s in range(0, len(src), 2048):
        d = ((src[s:s + 2048, None, :] - dst[None, :, :]) ** 2).sum(axis=2)
        idx[s:s + 2048] = d.argmin(axis=1)
        dist[s:s + 2048] = np.sqrt(d[np.arange(len(d)), idx[s:s + 2048]])
    return idx, dist


def volume(ev: dict) -> dict:
    va = ev.get("volume_accounting")
    if not va:
        return {"error": ev.get("volume_accounting_error", "missing")}
    row = va[0]
    keep = {k: v for k, v in row.items() if any(s in k.lower() for s in ("error", "vol", "start", "end", "inflow", "outflow"))}
    return keep or row


def compare(runs: Path, base: str, label: str) -> dict:
    be = json.loads((runs / base / "evidence.json").read_text(encoding="utf-8"))
    ev = json.loads((runs / label / "evidence.json").read_text(encoding="utf-8"))
    out = {"label": label, "baseline": base, "volume": volume(ev), "baseline_volume": volume(be),
           "compute_success": ev.get("compute_success"), "areas": {}}
    for npz in sorted((runs / label).glob("*.npz")):
        area = npz.stem
        bfile = runs / base / npz.name
        if not bfile.exists():
            continue
        a, b = np.load(npz), np.load(bfile)
        idx, dist = nearest(a["centers"], b["centers"])
        wet_a = a["max_ws"] > a["zmin"] + 0.01
        wet_b = b["max_ws"][idx] > b["zmin"][idx] + 0.01
        both = wet_a & wet_b & np.isfinite(a["max_ws"]) & np.isfinite(b["max_ws"][idx])
        d = a["max_ws"][both] - b["max_ws"][idx][both]
        ad = np.abs(d)
        out["areas"][area] = {
            "cells": int(len(a["max_ws"])), "baseline_cells": int(len(b["max_ws"])),
            "finite": int(np.isfinite(a["max_ws"]).sum()),
            "wet": int(wet_a.sum()), "baseline_wet": int((b["max_ws"] > b["zmin"] + 0.01).sum()),
            "pairs_compared": int(both.sum()),
            "wet_state_disagree": int((wet_a != wet_b).sum()),
            "center_pair_distance_median": float(np.median(dist)),
            "dwse_mean": float(d.mean()) if d.size else None,
            "abs_dwse_median": float(np.median(ad)) if ad.size else None,
            "abs_dwse_p95": float(np.percentile(ad, 95)) if ad.size else None,
            "abs_dwse_max": float(ad.max()) if ad.size else None,
            "pairs_over_0.1": int((ad > 0.1).sum()), "pairs_over_0.5": int((ad > 0.5).sum()),
            "max_wse": float(np.nanmax(a["max_ws"])), "baseline_max_wse": float(np.nanmax(b["max_ws"])),
        }
    return out


def main() -> None:
    args = sys.argv[1:]
    out_json = None
    if "--json" in args:
        i = args.index("--json")
        out_json = Path(args[i + 1])
        del args[i:i + 2]
    runs, base, labels = Path(args[0]), args[1], args[2:]
    res = [compare(runs, base, lab) for lab in labels]
    print(json.dumps(res, indent=1, default=str))
    if out_json:
        out_json.write_text(json.dumps(res, indent=1, default=str), encoding="utf-8")


if __name__ == "__main__":
    main()
