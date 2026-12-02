"""Build HEC-RAS 2025 (RAS2025) reference meshes from face-centric example inputs.

For every ``face-centric-input/v0`` JSON given, this script:

1. writes the same conceptual mesh (nodes, arcs, region control points and
   their metadata) into a new RAS2025 geometry file (``*.h5``) in a RAS2025
   project created with ``ras project create``;
2. runs ``ras geometry generate-mesh`` on it;
3. exports the computational mesh with ``migrate exportmesh`` to the
   HEC-RAS 6.x/7.x-importable geometry HDF (the same command the RAS2025 GUI
   "Export | HEC-RAS Mesh (Version 6)" menu runs);
4. writes ``PROVENANCE.json`` with the RAS2025 build, the mapping applied and
   SHA-256 values of every file.

The outputs are reference data and belong outside this repository. Convert
the exported HDF with ``tools/export_reference_fixture.py`` for the Rust
comparison commands. Requires h5py and numpy and an extracted RAS2025 build.

    python -I examples/face_centric/ras2025/build_reference.py \
        --ras-root <RAS2025 folder with ras.exe> --out <dir> \
        --projection <esri.prj> examples/face_centric/ras2025/*.json

RAS2025 is an algorithm reference only. Nothing here is used at runtime.

Conceptual-mesh layout (``/Geometry/Mesh Topology``, build 0.1.0.5048, read
from files RAS2025 wrote; see docs/face-centric.md):

- ``Nodes`` (n, 2) float64.
- ``Arc Connectivity`` (a, 2) int32: start and end node index.
- ``Arc Internal Points`` (k, 2) float64 with ``Start``/``Count`` int32
  attributes per arc (interior polyline vertices, start to end).
- ``Arc Attributes`` (a,) compound; see ``ARC_DTYPE``.
- ``Control Points`` (r, 2) float64: one point inside each region.
- ``Control Point Attributes`` (r,) compound; see ``CP_DTYPE``.
- Group attributes ``TopoGlobal_*`` (float32 global defaults).
"""

from __future__ import annotations

import argparse
import datetime as _dt
import hashlib
import json
import shutil
import subprocess
import sys
from pathlib import Path

import h5py
import numpy as np

ARC_DTYPE = np.dtype(
    [
        ("ConstantSize", "<f4"),
        ("Count", "<i4"),
        ("Bias", "<f4"),
        ("ConstrainStretching", "<i4"),
        ("DistanceStraightLine", "u1"),
        ("AreaWeight", "<f4"),
        ("DiscretizeMagnetism", "<f4"),
        ("FollowExactly", "u1"),
        ("SizeFunction", "<i4"),
        ("LaplaceBC", "<i4"),
        ("ArcAngleLeft", "<f4"),
        ("ArcAngleRight", "<f4"),
    ],
    align=True,
)
CP_DTYPE = np.dtype(
    [
        ("ConstantSize", "<f4"),
        ("SecondaryConstantSize", "<f4"),
        ("RotationDegrees", "<f4"),
        ("Recipe", "S64"),
        ("StretchRate", "<f4"),
        ("SizeFunction", "<i4"),
        ("PatchType", "<i4"),
        ("Multipoint", "<f4"),
        ("TINResolution", "<f4"),
        ("SizeTolerance", "<f4"),
    ]
)

# Integers RAS2025 0.1.0.5048 itself stores for each enum name (set with
# `ras geometry modify ... type = <name>` and read back). PatchType 1 is an
# unlisted value that also meshes triangles; 5 is OneD.

PATCH = {"quad": 0, "triangular": 2, "cartesian": 3, "hole": 4}
ARC_SIZE_CONSTANT, ARC_SIZE_COUNT_BIAS, ARC_SIZE_UNSET = 0, 1, 3
CONSTRAIN = {"default": 0, "constrained": 1, "floating": 2}


def sha256(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest().upper()


def write_conceptual(spec: dict, geom: Path, ras_extra: dict) -> dict:
    """Write the conceptual mesh of `spec` into the existing geometry `geom`."""
    opts = spec.get("options", {})
    node_ids = [n["id"] for n in spec["nodes"]]
    nidx = {nid: i for i, nid in enumerate(node_ids)}
    nodes = np.array([[n["x"], n["y"]] for n in spec["nodes"]], dtype="<f8")
    conn = np.array([[nidx[a["from"]], nidx[a["to"]]] for a in spec["arcs"]], dtype="<i4")
    pts, start, count = [], [], []
    arcs = np.zeros(len(spec["arcs"]), dtype=ARC_DTYPE)
    arc_defaults = ras_extra.get("arc_defaults", {})
    ras_rules = opts.get("arc_rules") == "ras2025"
    for i, a in enumerate(spec["arcs"]):
        start.append(len(pts))
        count.append(len(a.get("vertices", [])))
        pts.extend(a.get("vertices", []))
        row = {
            "ConstantSize": 0.0,
            "Count": 0,
            "Bias": float(a.get("bias", 1.0)),
            "ConstrainStretching": CONSTRAIN[a.get("constrain_stretching", "default")],
            "DistanceStraightLine": int(a.get("distance_straight_line", ras_rules)),
            "AreaWeight": float(a.get("area_weight", 0.0)),
            "DiscretizeMagnetism": float(a.get("magnetism", 0.1 if ras_rules else 0.0)),
            "FollowExactly": int(a.get("follow_exactly", True)),
            "SizeFunction": ARC_SIZE_UNSET,
            "LaplaceBC": 0,
            "ArcAngleLeft": 0.0,
            "ArcAngleRight": 0.0,
        }
        row.update(arc_defaults)
        if "count" in a:
            row["Count"] = int(a["count"])
            row["SizeFunction"] = ARC_SIZE_COUNT_BIAS
        elif "spacing" in a or opts.get("default_spacing") is not None:
            row["ConstantSize"] = float(a.get("spacing", opts.get("default_spacing")))
            row["SizeFunction"] = ARC_SIZE_CONSTANT
        row.update(ras_extra.get("arcs", {}).get(str(a["id"]), {}))
        for k, v in row.items():
            arcs[i][k] = v
    cps = np.array([r["seed"] for r in spec["regions"]], dtype="<f8")
    cpa = np.zeros(len(spec["regions"]), dtype=CP_DTYPE)
    for i, r in enumerate(spec["regions"]):
        kind = r["type"]
        size = r.get("cell_size", r.get("dx", r.get("max_size", opts.get("default_spacing"))))
        # A region without a size is NaN in RAS2025 (0 would be a size).
        blank = float("nan") if size is None and kind != "quad" else 0.0
        row = {
            "ConstantSize": float(size) if size is not None else blank,
            "SecondaryConstantSize": float(r.get("dy", size)) if size is not None else blank,
            "RotationDegrees": float(r.get("rotation_deg", 0.0)),
            "Recipe": b"Default()",
            "StretchRate": float(r.get("growth", opts.get("growth", 0.2))),
            "SizeFunction": 0,
            "PatchType": PATCH[kind],
            "Multipoint": 1.0,
            "TINResolution": 1.0,
            "SizeTolerance": 0.3,
        }
        row.update(ras_extra.get("regions", {}).get(str(i), {}))
        if isinstance(row["Recipe"], str):
            row["Recipe"] = row["Recipe"].encode()
        for k, v in row.items():
            cpa[i][k] = v
    with h5py.File(geom, "r+") as f:
        g = f.require_group("Geometry/Mesh Topology")
        for k in list(g.keys()):
            del g[k]
        g.create_dataset("Nodes", data=nodes)
        g.create_dataset("Arc Connectivity", data=conn)
        ip = g.create_dataset(
            "Arc Internal Points", data=np.array(pts, dtype="<f8").reshape(-1, 2)
        )
        ip.attrs["Start"] = np.array(start, dtype="<i4")
        ip.attrs["Count"] = np.array(count, dtype="<i4")
        g.create_dataset("Arc Attributes", data=arcs)
        g.create_dataset("Control Points", data=cps)
        g.create_dataset("Control Point Attributes", data=cpa)
    return {
        "arcs": [dict(zip(ARC_DTYPE.names, map(_py, a))) for a in arcs],
        "control_points": [dict(zip(CP_DTYPE.names, map(_py, c))) for c in cpa],
    }


def _py(v):
    if isinstance(v, (bytes, np.bytes_)):
        return v.decode()
    return v.item() if hasattr(v, "item") else v


def run(cmd: list[str], log: list) -> str:
    p = subprocess.run(cmd, capture_output=True, text=True, errors="replace")
    out = (p.stdout or "") + (p.stderr or "")
    log.append({"cmd": cmd, "returncode": p.returncode, "tail": out[-4000:]})
    if p.returncode != 0:
        raise RuntimeError(f"{cmd[0]} failed ({p.returncode}):\n{out[-4000:]}")
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--ras-root", required=True, type=Path)
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--projection", required=True)
    ap.add_argument("inputs", nargs="+", type=Path)
    a = ap.parse_args()
    ras, migrate = a.ras_root / "ras.exe", a.ras_root / "migrate.exe"
    a.out.mkdir(parents=True, exist_ok=True)
    version = run([str(ras), "--version"], []).strip().splitlines()[0]
    for inp in a.inputs:
        spec = json.loads(inp.read_text())
        extra_path = inp.with_suffix(".ras2025.json")
        extra = json.loads(extra_path.read_text()) if extra_path.exists() else {}
        name = inp.stem
        case = a.out / name
        if case.exists():
            shutil.rmtree(case)
        case.mkdir(parents=True)
        log: list = []
        proj = case / f"{name}.ras"
        run([str(ras), "project", "create", "--projection", a.projection, "--output", str(proj)], log)
        run([str(ras), "project", "add-new", "-p", str(proj), "-t", "geometry", "-n", name], log)
        geom = case / "Geometries" / f"{name}.h5"
        written = write_conceptual(spec, geom, extra)
        conceptual = case / f"{name}.conceptual.h5"
        shutil.copyfile(geom, conceptual)
        exported = case / f"{name} (Exported Mesh).hdf"
        status = "ok"
        try:
            out = run([str(ras), "geometry", "generate-mesh", str(geom)], log)
            if "Mesh generation failed" in out:
                raise RuntimeError(out[out.index("Mesh generation failed"):].splitlines()[0])
            run([str(migrate), "exportmesh", "-s", str(geom), "-d", str(exported), "-n", "2D Area 1", "-f", "--use-exact"], log)
        except RuntimeError as e:
            status = f"failed: {e}"
        files = [inp, conceptual, geom] + ([exported] if exported.exists() else []) + ([extra_path] if extra else [])
        prov = {
            "schema": "fast-mesh/ras2025-reference/v1",
            "created_utc": _dt.datetime.now(_dt.timezone.utc).isoformat(timespec="seconds"),
            "ras2025_build": version,
            "ras_root": str(a.ras_root),
            "input": inp.name,
            "status": status,
            "ras_metadata_written": written,
            "commands": log,
            "files": {f.name: {"bytes": f.stat().st_size, "sha256": sha256(f)} for f in files},
        }
        (case / "PROVENANCE.json").write_text(json.dumps(prov, indent=2))
        print(f"{name}: {status}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
