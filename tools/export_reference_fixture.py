"""Export 2D flow area connectivity and mesher inputs from a HEC-RAS geometry HDF.

Read-only on the source HDF. Fixtures belong outside this repository.

    python -I tools/export_reference_fixture.py <geometry.g##.hdf> <out_dir> [--text <geometry.g##>]

Requires h5py and numpy. Not a runtime dependency of the Rust engine.

Schema v2 adds an ``inputs`` object (the legacy mesher's inputs as HEC-RAS
stored them): the area's seed points (``Cell Info``/``Cell Points`` slice),
its perimeter (per-area ``Perimeter`` dataset and the shared ``Polygon``
tables), the ``Attributes`` row, the area group attributes and any
``2D Flow Area Break Lines`` that touch the area.

Schema v3 adds ``inputs.geometry_text`` (the raw lines of the area's
``Storage Area=`` block and of every ``BreakLine Name=`` block in the plain-text
geometry, read from ``--text`` or from the HDF's sibling ``.g##`` when present)
and ``inputs.refinement_regions`` (``2D Flow Area Refinement Regions`` rows
touching the area, when the table exists).

Schema v4 adds ``inputs.structures``: ``Geometry/Structures`` rows (attributes
and ``Centerline`` points/parts) touching the area. RAS Mapper enforces
structure centerlines and refinement-region boundaries like breaklines. The Rust side parses the mesh
settings from the raw lines; the exporter does not interpret them.

Schema v5 adds ``inputs.other_breaklines``: the file's breaklines that do not
touch the area. ``Ras.exe`` passes every breakline of the geometry to the
mesher in table order, and that order decides how HEC-RAS labels crossings of
enforced lines.

NaN in a nullable scalar attribute becomes ``null``. Non-finite coordinates in
point datasets are an error naming the area, dataset and row. All fixtures of
one HDF are built in memory first and written through temporary files, so a
failure leaves no partial fixture.
"""

from __future__ import annotations

import hashlib
import json
import math
import re
import sys
from pathlib import Path

import h5py
import numpy as np

SCHEMA = "ras-commander-fast-mesh/reference-fixture/v5"
BASE = "Geometry/2D Flow Areas"
BREAKLINES = "Geometry/2D Flow Area Break Lines"
REGIONS = "Geometry/2D Flow Area Refinement Regions"
STRUCTURES = "Geometry/Structures"
TABLES = {
    "facepoints_coordinate": "FacePoints Coordinate",
    "cells_center_coordinate": "Cells Center Coordinate",
    "cells_facepoint_indexes": "Cells FacePoint Indexes",
    "cells_face_and_orientation_info": "Cells Face and Orientation Info",
    "cells_face_and_orientation_values": "Cells Face and Orientation Values",
    "faces_facepoint_indexes": "Faces FacePoint Indexes",
    "faces_cell_indexes": "Faces Cell Indexes",
    "faces_normal_unit_vector_and_length": "Faces NormalUnitVector and Length",
    "faces_perimeter_info": "Faces Perimeter Info",
    "faces_perimeter_values": "Faces Perimeter Values",
    "facepoints_is_perimeter": "FacePoints Is Perimeter",
    "facepoints_cell_info": "FacePoints Cell Info",
    "facepoints_cell_index_values": "FacePoints Cell Index Values",
    "facepoints_face_and_orientation_info": "FacePoints Face and Orientation Info",
    "facepoints_face_and_orientation_values": "FacePoints Face and Orientation Values",
}


def _text(v) -> str:
    return v.decode(errors="replace").strip() if isinstance(v, bytes) else str(v).strip()


def _scalar(v):
    """JSON-safe scalar: bytes -> str, NaN/inf -> None, numpy -> Python."""
    if isinstance(v, (bytes, np.bytes_)):
        return _text(v)
    if isinstance(v, np.ndarray):
        return [_scalar(x) for x in v.tolist()]
    if isinstance(v, (np.integer, int)):
        return int(v)
    if isinstance(v, (np.floating, float)):
        f = float(v)
        return f if math.isfinite(f) else None
    if isinstance(v, list):
        return [_scalar(x) for x in v]
    return v


def _row_dict(row) -> dict:
    return {name: _scalar(row[name]) for name in row.dtype.names}


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


class ExportError(ValueError):
    pass


def _points(arr, area: str, dataset: str, offset: int = 0) -> list:
    """Coordinates as nested lists; non-finite values are an error."""
    a = np.asarray(arr, dtype=float)
    bad = ~np.isfinite(a)
    if bad.any():
        row = int(np.argwhere(bad)[0][0])
        raise ExportError(
            f"area {area!r}: non-finite coordinate in {dataset} row {offset + row}: {a[row].tolist()}"
        )
    return a.tolist()


def _inside(pts: np.ndarray, ring: np.ndarray) -> np.ndarray:
    """Even-odd point-in-polygon for many points (boundary unspecified)."""
    x, y = pts[:, 0][:, None], pts[:, 1][:, None]
    ax, ay = ring[:, 0][None, :], ring[:, 1][None, :]
    bx, by = np.roll(ring[:, 0], 1)[None, :], np.roll(ring[:, 1], 1)[None, :]
    straddle = (ay > y) != (by > y)
    with np.errstate(divide="ignore", invalid="ignore"):
        xc = ax + (y - ay) * (bx - ax) / (by - ay)
    return np.logical_xor.reduce(straddle & (x < xc), axis=1)


def _segments_touch(p: np.ndarray, ring: np.ndarray) -> bool:
    """True when any segment of polyline p meets the closed ring (inclusive).

    Proper crossings, vertex contacts and collinear overlaps all count, so a
    line passing exactly through perimeter vertices is selected. f64 arithmetic
    (selection heuristic only; the Rust side uses robust predicates).
    """
    if len(p) < 2:
        return False
    a, b = p[:-1], p[1:]
    c, d = ring, np.roll(ring, -1, axis=0)

    def orient(u, v, w):
        return (v[..., 0] - u[..., 0]) * (w[..., 1] - u[..., 1]) - (v[..., 1] - u[..., 1]) * (
            w[..., 0] - u[..., 0]
        )

    def on_seg(u, v, w):
        return (
            (np.minimum(u[..., 0], v[..., 0]) <= w[..., 0])
            & (w[..., 0] <= np.maximum(u[..., 0], v[..., 0]))
            & (np.minimum(u[..., 1], v[..., 1]) <= w[..., 1])
            & (w[..., 1] <= np.maximum(u[..., 1], v[..., 1]))
        )

    A, B = a[:, None, :], b[:, None, :]
    C, D = c[None, :, :], d[None, :, :]
    d1, d2 = orient(C, D, A), orient(C, D, B)
    d3, d4 = orient(A, B, C), orient(A, B, D)
    proper = (d1 * d2 < 0) & (d3 * d4 < 0)
    touch = (
        ((d1 == 0) & on_seg(C, D, A))
        | ((d2 == 0) & on_seg(C, D, B))
        | ((d3 == 0) & on_seg(A, B, C))
        | ((d4 == 0) & on_seg(A, B, D))
    )
    return bool(np.any(proper | touch))


def _part_ranges(parts, n_points: int) -> list:
    """(start, count) of each part relative to the feature's points."""
    out = []
    for start, count in parts:
        start, count = int(start), int(count)
        if start < 0 or count < 0 or start + count > n_points:
            raise ExportError(f"part ({start}, {count}) outside {n_points} points")
        out.append((start, count))
    return out or [(0, n_points)]


def _features_touching(
    f: h5py.File, group: str, perimeter: np.ndarray, area: str, closed: bool, kind=None, others=None
):
    """Rows of a polyline/polygon feature table that touch the area.

    Each part is tested on its own, so the gap between two parts is never
    treated as a segment. A feature touches when a vertex is inside the
    perimeter, a part meets the perimeter (inclusive), or (polygons) a
    perimeter vertex lies inside the part. Rows that do not touch are appended
    to ``others`` when it is a list.
    """
    g = f[group]
    kind = kind or ("Polygon" if closed else "Polyline")
    attrs = g["Attributes"][()]
    info = g[f"{kind} Info"][()]
    parts = g[f"{kind} Parts"][()] if f"{kind} Parts" in g else np.zeros((0, 2), int)
    pts = g[f"{kind} Points"][()]
    out = []
    for k, row in enumerate(attrs):
        p0, pn, part0, partn = (int(v) for v in info[k])
        line = np.asarray(pts[p0 : p0 + pn], dtype=float)
        ranges = _part_ranges(parts[part0 : part0 + partn], len(line))
        touches = False
        for start, count in ranges:
            part = line[start : start + count]
            if len(part) == 0:
                continue
            seg_pts = np.vstack([part, part[:1]]) if closed else part
            if (
                bool(np.any(_inside(part, perimeter)))
                or _segments_touch(seg_pts, perimeter)
                or (closed and len(part) >= 3 and bool(np.any(_inside(perimeter, part))))
            ):
                touches = True
                break
        if not touches and others is None:
            continue
        (out if touches else others).append(
            {
                "index": k,
                "attributes": _row_dict(row),
                "points": _points(line, area, f"{group}/{kind} Points", p0),
                "parts": [[s_, c_] for s_, c_ in ranges],
            }
        )
    return len(attrs), out


def _breaklines(f: h5py.File, perimeter: np.ndarray, area: str):
    """(rows in file, rows touching the area, the other rows)."""
    if BREAKLINES not in f:
        return 0, [], []
    others: list = []
    n, lines = _features_touching(f, BREAKLINES, perimeter, area, closed=False, others=others)
    return n, lines, others


def _structures(f: h5py.File, perimeter: np.ndarray, area: str) -> list:
    """Structure centerlines (SA/2D connections, lateral and inline structures)
    touching the area. RAS Mapper adds every structure centerline to the
    polyline its mesher enforces like a breakline."""
    if STRUCTURES not in f or "Centerline Info" not in f[STRUCTURES]:
        return []
    return _features_touching(f, STRUCTURES, perimeter, area, closed=False, kind="Centerline")[1]


def _regions(f: h5py.File, perimeter: np.ndarray, area: str) -> list:
    if REGIONS not in f or "Attributes" not in f[REGIONS]:
        return []
    return _features_touching(f, REGIONS, perimeter, area, closed=True)[1]


_TEXT_HEADERS = (
    "Storage Area=",
    "River Reach=",
    "BreakLine Name=",
    "Connection=",
    "BC Line Name=",
    "LCMann Time=",
    "LCMann Region Time=",
    "Chan Stop Cuts=",
    "Junct Name=",
    "Lateral Weir",
    "Type RM Length",
)


def _text_blocks(text_path: Path):
    """Raw lines of each ``Storage Area=`` block (by name) and each
    ``BreakLine Name=`` block. A block ends at a blank line or the next
    top-level header. Lines are kept verbatim (line ending removed)."""
    lines = text_path.read_text(encoding="utf-8", errors="replace").splitlines()
    areas = {}
    breaklines = []
    i = 0
    while i < len(lines):
        line = lines[i]
        if line.startswith("Storage Area=") or line.startswith("BreakLine Name="):
            j = i + 1
            while j < len(lines) and lines[j].strip() and not lines[j].startswith(_TEXT_HEADERS):
                j += 1
            block = lines[i:j]
            if line.startswith("Storage Area="):
                name = line.split("=", 1)[1].split(",")[0].strip()
                areas.setdefault(name, block)
            else:
                breaklines.append(block)
            i = j
        else:
            i += 1
    return areas, breaklines


def _inputs(f: h5py.File, k: int, row, g: h5py.Group, area: str, text) -> dict:
    base = f[BASE]
    cs, cn = (int(v) for v in base["Cell Info"][()][k])
    p0, pn, part0, partn = (int(v) for v in base["Polygon Info"][()][k])
    parts = base["Polygon Parts"][()][part0 : part0 + partn]
    out = {
        "attributes": _row_dict(row),
        "area_group_attributes": {key: _scalar(v) for key, v in g.attrs.items()},
        "seed_points": _points(base["Cell Points"][()][cs : cs + cn], area, "Cell Points", cs),
        "perimeter": _points(g["Perimeter"][()], area, f"{area}/Perimeter"),
        "polygon_points": _points(
            base["Polygon Points"][()][p0 : p0 + pn], area, "Polygon Points", p0
        ),
        "polygon_parts": [[int(s_), int(c_)] for s_, c_ in parts],
    }
    perimeter = np.asarray(out["perimeter"], dtype=float)
    n_lines, lines, others = _breaklines(f, perimeter, area)
    out["breaklines_in_file"] = n_lines
    out["breaklines"] = lines
    out["other_breaklines"] = others
    out["refinement_regions"] = _regions(f, perimeter, area)
    out["structures"] = _structures(f, perimeter, area)
    if text is not None:
        text_path, digest, areas, breaklines = text
        out["geometry_text"] = {
            "source_file": text_path.name,
            "source_sha256": digest,
            "area_block": areas.get(area, []),
            "breakline_blocks": breaklines,
        }
    return out


def main(argv: list[str]) -> int:
    args = argv[1:]
    text_arg = None
    if "--text" in args:
        i = args.index("--text")
        if i + 1 >= len(args):
            print(__doc__)
            return 2
        text_arg = Path(args[i + 1])
        del args[i : i + 2]
    if len(args) != 2:
        print(__doc__)
        return 2
    src, out_dir = Path(args[0]), Path(args[1])
    digest = sha256(src)
    text_path = text_arg
    if text_path is None and src.suffix.lower() == ".hdf":
        sibling = src.with_suffix("")
        text_path = sibling if sibling.is_file() else None
    text = None
    if text_path is not None:
        areas, breaklines = _text_blocks(text_path)
        text = (text_path, sha256(text_path), areas, breaklines)
    pending = []
    with h5py.File(src, "r") as f:
        attrs = f[f"{BASE}/Attributes"][()]
        for k, row in enumerate(attrs):
            area = _text(row["Name"])
            g = f[f"{BASE}/{area}"]
            fixture = {
                "schema": SCHEMA,
                "provenance": {
                    "source_file": src.name,
                    "source_sha256": digest,
                    "file_version": _text(f.attrs.get("File Version", b"")),
                    "units_system": _text(f.attrs.get("Units System", b"")),
                    "area": area,
                },
                "cell_count": int(row["Cell Count"]),
            }
            for key, name in TABLES.items():
                arr = np.asarray(g[name][()])
                fixture[key] = arr.astype(float if arr.dtype.kind == "f" else int).tolist()
            try:
                fixture["inputs"] = _inputs(f, k, row, g, area, text)
                body = json.dumps(fixture, separators=(",", ":"), allow_nan=False)
            except ValueError as e:  # ExportError, or JSON rejecting a non-finite value
                print(f"error: {src.name}: {e}", file=sys.stderr)
                return 1
            safe = re.sub(r"[^A-Za-z0-9._-]+", "_", f"{src.name}.{area}")
            pending.append((out_dir / f"{safe}.json", body))
    out_dir.mkdir(parents=True, exist_ok=True)
    for out, body in pending:
        tmp = out.with_name(out.name + ".tmp")
        tmp.write_text(body, encoding="utf-8")
        tmp.replace(out)
        print(out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
