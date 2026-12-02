"""End-to-end HEC-RAS 7.0.1 acceptance of `ras-commander-fast-mesh mesh`, through RAS Commander only.

python -I tools/e2e_acceptance.py --exe <fast-mesh.exe> --src <project dir> --geom <g##> --plan <NN>
       --root <work dir> --label <label> [--baseline] [--run-hours H] [--cores N] [-- <mesh args>]

One case per call. The source project is only read:
- `--baseline`: the project folder is copied unchanged (HEC-RAS rebuilds the mesh from its own seeds).
- otherwise:   `fast-mesh mesh <src>/<geom> --out-dir <root>/<label>/<project> <mesh args>` writes
               the meshed project copy; the written geometry HDF is kept as `written.hdf`.
HEC-RAS is launched only by RAS Commander: GeomPreprocessor.run_geometry_preprocessor and,
with --run-hours, RasPlan.update_simulation_date + RasCmdr.compute_plan. Ras.exe is never
invoked directly. Evidence goes to <root>/<label>/evidence.json and per-area max-WSE arrays
to <root>/<label>/<area>.npz (cell centers, max WSE, cell minimum elevation).

Gates (each failure saves evidence.json first, then exits non-zero):
- <label> is one plain path component; <root>/<label> is a direct child of <root> and is
  only ever deleted when it carries this driver's run marker.
- a failed preprocess stops before the geometry HDF is read, unless
  --allow-preprocess-failed and the property tables of every expected area were rewritten by
  this preprocess (the HDF changed);
- every written mesh dataset is kept bit for bit and the lock state is as written;
- after a run, the plan HDF's mesh is the written mesh, and each area has one finite maximum
  WSE per real cell, before any .npz is saved.

The pure gate functions are unit-tested by tools/test_e2e_acceptance.py (no HEC-RAS).
"""
from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import json
import shutil
import subprocess
import time
from pathlib import Path

import h5py
import numpy as np

# RAS Commander is imported in main(), so the gate functions can be tested without it.

RUN_MARKER = ".fast-mesh-e2e-run"
PROPERTY_TABLES = ("Cells Volume Elevation Info", "Faces Area Elevation Info", "Cells Minimum Elevation")
MESH = ["FacePoints Coordinate", "FacePoints Is Perimeter", "FacePoints Cell Info",
        "FacePoints Cell Index Values", "FacePoints Face and Orientation Info",
        "FacePoints Face and Orientation Values", "Faces FacePoint Indexes", "Faces Cell Indexes",
        "Faces NormalUnitVector and Length", "Faces Perimeter Info", "Faces Perimeter Values",
        "Cells Center Coordinate", "Cells FacePoint Indexes", "Cells Face and Orientation Info",
        "Cells Face and Orientation Values", "Perimeter"]


def sha(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for c in iter(lambda: f.read(1 << 20), b""):
            h.update(c)
    return h.hexdigest()


def areas_in(p: Path) -> list[str]:
    with h5py.File(p, "r") as f:
        return [r["Name"].decode().strip() for r in f["Geometry/2D Flow Areas/Attributes"][()]]


def area_tables(p: Path, area: str) -> dict:
    with h5py.File(p, "r") as f:
        g = f[f"Geometry/2D Flow Areas/{area}"]
        rows = {r["Name"].decode().strip(): r for r in f["Geometry/2D Flow Areas/Attributes"][()]}
        row = rows[area]
        out = {t: g[t][()] for t in MESH if t in g}
        out["_locked"] = int(row["Locked"]) if "Locked" in row.dtype.names else None
        out["_cell_count"] = int(row["Cell Count"])
        out["_file_version"] = f.attrs.get("File Version", b"").decode()
        return out


def compare(a: dict, b: dict) -> dict:
    """Per mesh dataset: "identical" only for the same shape, dtype and bytes (so -0.0 vs
    0.0 or a NaN payload change is a difference), otherwise what differs."""
    res = {}
    for t in MESH:
        if t not in a or t not in b:
            res[t] = "missing"
        elif a[t].shape != b[t].shape:
            res[t] = f"shape {list(a[t].shape)} vs {list(b[t].shape)}"
        elif a[t].dtype != b[t].dtype:
            res[t] = f"dtype {a[t].dtype} vs {b[t].dtype}"
        elif np.ascontiguousarray(a[t]).tobytes() == np.ascontiguousarray(b[t]).tobytes():
            res[t] = "identical"
        else:
            try:
                d = np.abs(a[t].astype(float) - b[t].astype(float))
                res[t] = f"differs: max {np.nanmax(d):.3e}" if d.size else "differs"
            except (TypeError, ValueError):
                res[t] = "differs"
    return res


def n_identical(c: dict) -> str:
    return f"{sum(v == 'identical' for v in c.values())}/{len(c)}"


def all_identical(c: dict) -> bool:
    return len(c) == len(MESH) and all(v == "identical" for v in c.values())


def check_label(label: str) -> None:
    """A label is one plain, non-empty path component."""
    if (not label or label.strip() != label or label in (".", "..")
            or any(ch in label for ch in '/\\:*?"<>|') or Path(label).name != label):
        raise SystemExit(f"--label {label!r} must be one plain path component")


def prepare_run_dir(root: Path, label: str, src: Path) -> Path:
    """Create <root>/<label> afresh. An existing directory is deleted only when it carries
    this driver's run marker; the run directory may not overlap the source project.

    The returned path is absolute but not resolved: `Path.resolve()` turns a mapped network
    drive into a UNC path, and `Ras.exe` 7.0.1 does not compute a UNC project (it starts
    interactively and waits). Resolved paths are used only for the overlap checks."""
    check_label(label)
    root_r = root.resolve()
    run = root.absolute() / label
    run_r = run.resolve()
    if run_r.parent != root_r:
        raise SystemExit(f"run directory {run_r} is not directly under {root_r}; refusing")
    src_r = src.resolve()
    if src_r == run_r or src_r in run_r.parents or run_r in src_r.parents:
        raise SystemExit(f"run directory {run_r} overlaps the source project {src_r}; refusing")
    if run.is_symlink() or (run.exists() and not run.is_dir()):
        raise SystemExit(f"{run} exists and is not a plain directory; refusing to delete it")
    if run.exists():
        if not (run / RUN_MARKER).is_file():
            raise SystemExit(f"{run} exists but is not one of this driver's runs (no {RUN_MARKER}); "
                             "refusing to delete it")
        shutil.rmtree(run)
    run.mkdir(parents=True)
    (run / RUN_MARKER).write_text("fast-mesh e2e_acceptance run directory\n", encoding="utf-8")
    return run


def property_tables(p: Path, areas: list[str]) -> dict:
    """Which property tables each area has (an area missing from the file has none)."""
    with h5py.File(p, "r") as f:
        out = {}
        for ar in areas:
            g = f.get(f"Geometry/2D Flow Areas/{ar}")
            out[ar] = [k for k in PROPERTY_TABLES if g is not None and k in g]
        return out


def tables_problems(expected: list[str], tables: dict) -> list[str]:
    """Why the property tables do not cover every expected area (empty: they do)."""
    if not expected:
        return ["no expected 2D areas"]
    return [f"{ar}: missing {[k for k in PROPERTY_TABLES if k not in tables.get(ar, [])]}"
            for ar in expected if set(tables.get(ar, [])) != set(PROPERTY_TABLES)]


def kept_problems(kept: dict, expected: list[str], locked: bool) -> list[str]:
    """Why the preprocessed geometry did not keep the written meshes (empty: it did)."""
    out = []
    for ar in expected:
        k = kept.get(ar)
        if k is None:
            out.append(f"{ar}: not compared")
        elif "error" in k:
            out.append(f"{ar}: {k['error']}")
        else:
            if not all_identical(k["detail"]):
                out.append(f"{ar}: {k['identical']} datasets identical")
            if k.get("locked_after") is None or bool(k["locked_after"]) != locked:
                out.append(f"{ar}: Locked={k.get('locked_after')}, expected {int(locked)}")
    return out


def max_ws_problems(ws: dict, counts: dict) -> list[str]:
    """Each expected area needs WSE, centers and elevations for every real cell, and every
    maximum WSE finite (empty: valid)."""
    out = []
    for ar, n in counts.items():
        d = ws.get(ar)
        if d is None:
            out.append(f"{ar}: no results")
            continue
        for k in ("max_ws", "centers", "zmin"):
            if len(d[k]) != n:
                out.append(f"{ar}: {k} has {len(d[k])} rows, {n} real cells")
        bad = int(np.size(d["max_ws"]) - np.isfinite(np.asarray(d["max_ws"], dtype=float)).sum())
        if bad:
            out.append(f"{ar}: {bad} non-finite maximum WSE values")
    return out


def max_ws_by_area(plan_hdf: Path, geom_hdf: Path, areas: list[str]) -> dict:
    """Per area: real-cell centers, max WSE (from the plan summary output) and minimum elevation."""
    out = {}
    with h5py.File(plan_hdf, "r") as f, h5py.File(geom_hdf, "r") as gf:
        base = "Results/Unsteady/Output/Output Blocks/Base Output/Summary Output/2D Flow Areas"
        for a in areas:
            n = area_tables(geom_hdf, a)["_cell_count"]
            ws = f[f"{base}/{a}/Maximum Water Surface"][()]
            ws = np.asarray(ws[0] if ws.ndim == 2 else ws, dtype=float)[:n]
            centers = gf[f"Geometry/2D Flow Areas/{a}/Cells Center Coordinate"][()][:n]
            zmin = gf[f"Geometry/2D Flow Areas/{a}/Cells Minimum Elevation"][()][:n].astype(float)
            out[a] = {"centers": centers, "max_ws": ws, "zmin": zmin}
    return out


def main() -> None:
    import ras_commander
    from ras_commander import RasCmdr, RasPlan, RasPrj, RasTcu, RasUtils, init_ras_project
    from ras_commander.geom import GeomPreprocessor
    from ras_commander.hdf import HdfResultsPlan

    ap = argparse.ArgumentParser()
    ap.add_argument("--exe", required=True, type=Path)
    ap.add_argument("--src", required=True, type=Path)
    ap.add_argument("--geom", required=True)
    ap.add_argument("--plan", required=True)
    ap.add_argument("--root", required=True, type=Path)
    ap.add_argument("--label", required=True)
    ap.add_argument("--baseline", action="store_true")
    ap.add_argument("--run-hours", type=float, default=0.0)
    ap.add_argument("--cores", type=int, default=None)
    ap.add_argument("--version", default="7.0.1")
    ap.add_argument("--allow-preprocess-failed", action="store_true",
                    help="continue when RAS Commander reports the preprocess as failed but every "
                         "area's property tables were written (seen for Weise_2D, unmodified)")
    ap.add_argument("mesh_args", nargs=argparse.REMAINDER)
    a = ap.parse_args()
    mesh_args = [x for x in a.mesh_args if x != "--"]

    run = prepare_run_dir(a.root, a.label, a.src)
    work = run / a.src.name
    gname = next(p.name for p in a.src.iterdir() if p.name.lower().endswith("." + a.geom.lower()))
    ev: dict = {"label": a.label, "args": {k: str(v) for k, v in vars(a).items()},
                "started": time.strftime("%Y-%m-%dT%H:%M:%S"),
                "ras_commander": {"version": ras_commander.__version__, "path": ras_commander.__file__},
                "fast_mesh_exe_sha256": sha(a.exe), "api_calls": [],
                "source": {"geom_text": sha(a.src / gname),
                           "geom_hdf": sha(a.src / (gname + ".hdf")) if (a.src / (gname + ".hdf")).exists() else None}}
    written_areas: list[str] = []
    expect_locked = True
    if a.baseline:
        shutil.copytree(a.src, work, ignore=RasUtils.ignore_windows_reserved)
    else:
        cmd = [str(a.exe), "mesh", str(a.src / gname), "--out-dir", str(work), *mesh_args]
        t0 = time.time()
        p = subprocess.run(cmd, capture_output=True, text=True)
        ev["mesh_cmd"] = cmd[1:]
        ev["mesh_elapsed_s"] = round(time.time() - t0, 2)
        ev["mesh_stdout"], ev["mesh_stderr"], ev["mesh_exit"] = p.stdout, p.stderr, p.returncode
        if p.returncode != 0:
            (run / "evidence.json").write_text(json.dumps(ev, indent=1, default=str), encoding="utf-8")
            raise SystemExit(f"mesh failed ({p.returncode}): {p.stderr}")
        manifest = json.loads((work / f"{gname}.fast-mesh.json").read_text(encoding="utf-8"))
        ev["manifest_summary"] = {
            "outputs": manifest["outputs"], "hdf_mode": manifest["hdf"]["mode"],
            "areas": [{k: m.get(k) for k in ("name", "mode", "mesh", "seeds", "perimeter")} | {
                "validation_errors": m["validation"]["errors"], "validation_warnings": m["validation"]["warnings"]}
                for m in manifest["areas"]]}
        written_areas = [m["name"] for m in manifest["areas"]]
        expect_locked = bool(manifest.get("lock", True))
        shutil.copy2(work / (gname + ".hdf"), run / "written.hdf")
        ev["written_hdf_sha256_matches_manifest"] = sha(run / "written.hdf") == manifest["outputs"]["geometry_hdf"]["sha256"]

    tcu = RasTcu.status(ras_version=a.version)
    ev["tcu_before"] = str(tcu)
    if not tcu.accepted:
        ev["tcu_accept"] = str(RasTcu.accept(ras_version=a.version))
        ev["api_calls"].append(f"RasTcu.accept(ras_version={a.version!r})")
    r = RasPrj()
    init_ras_project(work, a.version, ras_object=r)
    ev["api_calls"].append(f"init_ras_project(<copy>, {a.version!r}, ras_object=RasPrj())")
    ev["ras_exe"] = str(r.ras_exe_path)
    ev["ras_exe_sha256"] = sha(Path(r.ras_exe_path))
    prow = r.plan_df[r.plan_df["plan_number"] == a.plan].iloc[0]
    ghdf = work / (gname + ".hdf")
    # The plan must compute the geometry that was meshed: read its `Geom File=` line.
    plan_text = Path(prow["full_path"]).read_text(errors="replace").splitlines()
    plan_geom = next((ln.split("=", 1)[1].strip() for ln in plan_text if ln.startswith("Geom File=")), None)
    ev["plan_geom_file"] = plan_geom
    if plan_geom is None or plan_geom.lower() != a.geom.lower():
        (run / "evidence.json").write_text(json.dumps(ev, indent=1, default=str), encoding="utf-8")
        raise SystemExit(f"plan {a.plan} uses geometry {plan_geom!r}, not {a.geom!r}; refusing to run")

    def fail(stage: str) -> None:
        ev["failed_stage"] = stage
        ev["tcu_after"] = str(RasTcu.status(ras_version=a.version))
        (run / "evidence.json").write_text(json.dumps(ev, indent=1, default=str), encoding="utf-8")
        raise SystemExit(f"{stage} failed; evidence saved, results not extracted")

    # The areas this run must cover: the ones written, or for a baseline the source's own.
    expected = written_areas or (areas_in(ghdf) if ghdf.exists() else [])
    ev["expected_areas"] = expected
    if not expected:
        fail("expected 2D areas (none found)")
    before_sha = sha(ghdf) if ghdf.exists() else None
    t0 = time.time()
    res = GeomPreprocessor.run_geometry_preprocessor(a.plan, ras_object=r, max_wait=3600)
    ev["api_calls"].append(f"GeomPreprocessor.run_geometry_preprocessor({a.plan!r}, ras_object=r, max_wait=3600)")
    ev["preprocess_elapsed_s"] = round(time.time() - t0, 1)
    ev["preprocess_success"] = bool(res)
    ev["preprocess_result"] = str(res)[:3000]
    if not ev["preprocess_success"] and not a.allow_preprocess_failed:
        fail("geometry preprocess")  # before reading an HDF that may be incomplete
    try:
        areas = areas_in(ghdf)
        ev["areas_after_preprocess"] = areas
        ev["property_tables"] = property_tables(ghdf, expected)
        ev["geometry_hdf_rewritten"] = sha(ghdf) != before_sha
    except Exception as e:  # unreadable or incomplete: recorded, then the gate fails
        ev["geometry_hdf_read_error"] = repr(e)
        fail("geometry preprocess (geometry HDF unreadable)")
    problems = tables_problems(expected, ev["property_tables"])
    if not ev["preprocess_success"]:
        # RAS Commander reports FAILED for the Weise_2D sediment plan even unmodified. With
        # --allow-preprocess-failed the run continues only if this preprocess rewrote the
        # geometry HDF and every expected area has its property tables.
        if not ev["geometry_hdf_rewritten"]:
            problems.append("the geometry HDF was not rewritten by this preprocess")
        ev["preprocess_failure_overridden"] = not problems
        if problems:
            ev["property_table_problems"] = problems
            fail("geometry preprocess")
    if problems:
        ev["property_table_problems"] = problems
        fail("property tables")
    if written_areas:
        ev["kept"] = {}
        for ar in written_areas:
            try:
                after = area_tables(ghdf, ar)
                c = compare(after, area_tables(run / "written.hdf", ar))
                ev["kept"][ar] = {"identical": n_identical(c), "detail": c, "locked_after": after["_locked"]}
            except KeyError as e:
                ev["kept"][ar] = {"error": repr(e)}
        ev["kept_problems"] = kept_problems(ev["kept"], written_areas, expect_locked)
        if ev["kept_problems"]:
            fail("mesh kept check")

    if a.run_hours > 0:
        sim = str(prow["Simulation Date"]).split(",")
        start = dt.datetime.strptime(sim[0] + sim[1], "%d%b%Y%H%M")
        end = start + dt.timedelta(hours=a.run_hours)
        RasPlan.update_simulation_date(a.plan, start, end, ras_object=r)
        ev["api_calls"].append(f"RasPlan.update_simulation_date({a.plan!r}, {start}, {end}, ras_object=r)")
        t0 = time.time()
        cres = RasCmdr.compute_plan(a.plan, ras_object=r, force_rerun=True, max_runtime=10800, num_cores=a.cores)
        ev["api_calls"].append(f"RasCmdr.compute_plan({a.plan!r}, ras_object=r, force_rerun=True, max_runtime=10800, num_cores={a.cores})")
        ev["compute_elapsed_s"] = round(time.time() - t0, 1)
        ev["compute_success"] = bool(cres)
        ev["compute_result"] = str(cres)[:3000]
        if not cres:
            fail("plan computation")
        r2 = RasPrj()
        init_ras_project(work, a.version, ras_object=r2)
        php = Path(r2.plan_df[r2.plan_df["plan_number"] == a.plan].iloc[0]["HDF_Results_Path"])
        # A plan HDF copied with the project must not pass for this run's results.
        if php.stat().st_mtime < t0:
            fail("plan computation (results HDF older than this run)")
        ev["plan_hdf"] = php.name
        ev["plan_hdf_sha256"] = sha(php)
        msgs = HdfResultsPlan.get_compute_messages(php)
        ev["compute_messages_tail"] = msgs[-2500:] if msgs else msgs
        try:
            va = HdfResultsPlan.get_volume_accounting(php)
            ev["volume_accounting"] = va.to_dict(orient="records") if va is not None else None
        except Exception as e:  # report, do not hide
            ev["volume_accounting_error"] = repr(e)
        if written_areas:
            # The plan must have computed the written mesh before its WSE counts as evidence.
            ev["plan_mesh_vs_written"] = {}
            for ar in written_areas:
                try:
                    c = compare(area_tables(php, ar), area_tables(run / "written.hdf", ar))
                    ev["plan_mesh_vs_written"][ar] = {"identical": n_identical(c), "detail": c}
                except KeyError as e:
                    ev["plan_mesh_vs_written"][ar] = {"error": repr(e)}
            if not all("detail" in v and all_identical(v["detail"]) for v in ev["plan_mesh_vs_written"].values()):
                fail("plan mesh check")
        try:
            ws = max_ws_by_area(php, ghdf, expected)
            counts = {ar: area_tables(ghdf, ar)["_cell_count"] for ar in expected}
        except Exception as e:
            ev["max_ws_error"] = repr(e)
            fail("maximum WSE extraction")
        problems = max_ws_problems(ws, counts)
        if problems:
            ev["max_ws_problems"] = problems
            fail("maximum WSE check")
        ev["max_ws"] = {}
        for ar, d in ws.items():
            v = d["max_ws"]
            ev["max_ws"][ar] = {"cells": int(v.size), "finite": int(np.isfinite(v).sum()),
                                "wet": int((v > d["zmin"] + 0.01).sum()),
                                "min": float(np.nanmin(v)), "max": float(np.nanmax(v))}
        for ar, d in ws.items():
            np.savez(run / f"{ar}.npz", **d)
    ev["tcu_after"] = str(RasTcu.status(ras_version=a.version))
    ev["finished"] = time.strftime("%Y-%m-%dT%H:%M:%S")
    (run / "evidence.json").write_text(json.dumps(ev, indent=1, default=str), encoding="utf-8")
    print(json.dumps({k: ev.get(k) for k in ("label", "preprocess_success", "compute_success", "max_ws")}, default=str))
    for ar, k in (ev.get("kept") or {}).items():
        print("kept", ar, k.get("identical"), k.get("locked_after"), k.get("error", ""))
    if "plan_mesh_vs_written" in ev:
        print("plan mesh vs written", {k: v.get("identical") for k, v in ev["plan_mesh_vs_written"].items()})


if __name__ == "__main__":
    main()
