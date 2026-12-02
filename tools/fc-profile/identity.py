"""Byte-identity manifest of face_centric outputs for one build.

python -I tools/fc-profile/identity.py <exe> <out-manifest.json> --cases <cases.json>
    [--work <dir>] [--into <src.g##.hdf> --into-area <name>] [--jobs 3] [--only-small]

For every case it runs, with the given executable:

- `face-centric <input> --dump <d.json>`: SHA-256 of stdout (with the
  input path) and of the full dump;
- `face-centric-export <input> --area "2D Area 1" --out <s.hdf>
  --data-date "01JAN2000 00:00:00" --overwrite`: SHA-256 of stdout and of
  the HDF file;
- with `--into`: the same into a copy of the source geometry HDF.

Outputs are hashed and deleted at once (large dumps reach hundreds of MB).
`compare` mode diffs two manifests:

python -I tools/fc-profile/identity.py compare <a.json> <b.json>

`cases.json` is a list of {"name", "input"}; `make_cases` writes it from the
parity list (each case with its recipe) plus extra input globs:

python -I tools/fc-profile/identity.py make_cases <repo> <isolation-root> <out-dir> [<glob>...]
"""
import concurrent.futures as cf
import glob
import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path

DATE = "01JAN2000 00:00:00"


def sha(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 22), b""):
            h.update(chunk)
    return h.hexdigest()


MTIME = bytes.fromhex("120008000000000001000000")  # HDF5 v1 object header: modification time msg


def sha_hdf_masked(p: Path):
    """SHA-256 of the HDF with every object modification-time value zeroed.

    HDF5 stores each object's modification time (message 0x0012, version 1,
    4-byte seconds) in its object header, so two writes of the same mesh a
    second apart differ only there. Returns (digest, masked count)."""
    b = bytearray(p.read_bytes())
    n, i = 0, b.find(MTIME)
    while i >= 0:
        j = i + len(MTIME)
        b[j:j + 4] = b"\0\0\0\0"
        n += 1
        i = b.find(MTIME, j + 4)
    return hashlib.sha256(b).hexdigest(), n


def sha_s(s: str) -> str:
    return hashlib.sha256(s.encode("utf-8", "replace")).hexdigest()


def run(cmd):
    p = subprocess.run(cmd, capture_output=True, text=True, errors="replace")
    return p.returncode, p.stdout, p.stderr


def one(exe, case, work: Path, into, into_area):
    name, inp = case["name"], case["input"]
    w = work / name
    w.mkdir(parents=True, exist_ok=True)
    rec = {"name": name}
    d = w / "dump.json"
    rc, so, se = run([exe, "face-centric", inp, "--dump", str(d)])
    rec["gen_rc"] = rc
    rec["gen_stdout"] = sha_s(so.replace(str(d), "<dump>"))
    rec["gen_stderr"] = sha_s(se)
    if d.exists():
        rec["dump"] = sha(d)
        rec["dump_bytes"] = d.stat().st_size
        d.unlink()
    for mode, extra, area in (("standalone", [], "2D Area 1"),) + (
        (("into", ["--into", into], into_area),) if into else ()
    ):
        h = w / f"{mode}.hdf"
        rc, so, se = run([exe, "face-centric-export", inp, "--area", area, "--out", str(h),
                          "--data-date", DATE, "--overwrite", *extra])
        rec[f"{mode}_rc"] = rc
        rec[f"{mode}_stdout"] = sha_s(so.replace(str(h), "<out>"))
        rec[f"{mode}_stderr"] = sha_s(se)
        if h.exists():
            rec[f"{mode}_hdf_raw"] = sha(h)  # differs run to run (object mtimes)
            rec[f"{mode}_hdf"], rec[f"{mode}_mtimes_masked"] = sha_hdf_masked(h)
            rec[f"{mode}_bytes"] = h.stat().st_size
            h.unlink()
    try:
        w.rmdir()
    except OSError:
        pass
    return rec


def make_cases(repo: Path, iso: Path, out: Path, globs):
    out.mkdir(parents=True, exist_ok=True)
    pe = json.loads((repo / "examples/face_centric/ras2025/parity_expected.json").read_text())
    cases, seen = [], set()
    for c in pe["cases"]:
        src = c["input"]
        p = repo / src[5:] if src.startswith("repo:") else iso / src.split("isolation/", 1)[1]
        key = (str(p), c.get("recipe"))
        if key in seen:
            continue
        seen.add(key)
        if c.get("recipe") is not None:
            d = json.loads(p.read_text())
            d.setdefault("options", {})["recipe"] = c["recipe"]
            q = out / f"parity_{c['name']}.json"
            q.write_text(json.dumps(d, indent=1))
            p = q
        cases.append({"name": f"parity_{c['name']}", "input": str(p)})
    for ex in sorted((repo / "examples/face_centric").glob("*.json")):
        cases.append({"name": f"example_{ex.stem}", "input": str(ex)})
    for g in globs:
        for p in sorted(glob.glob(g)):
            if p.endswith(".ras2025.json"):
                continue
            cases.append({"name": f"scaled_{Path(p).stem}", "input": p})
    (out / "cases.json").write_text(json.dumps(cases, indent=1))
    print(len(cases), "cases ->", out / "cases.json")


def compare(a, b):
    A = {r["name"]: r for r in json.loads(Path(a).read_text())}
    B = {r["name"]: r for r in json.loads(Path(b).read_text())}
    diff, same, fields = [], 0, 0
    for k in sorted(set(A) | set(B)):
        ra, rb = A.get(k), B.get(k)
        if ra is None or rb is None:
            diff.append((k, "missing", None, None))
            continue
        for f in sorted(set(ra) | set(rb)):
            if f.endswith("_hdf_raw"):
                continue
            fields += 1
            if ra.get(f) != rb.get(f):
                diff.append((k, f, ra.get(f), rb.get(f)))
        same += 1
    print(f"{same} cases, {fields} compared fields, {len(diff)} differences")
    for d in diff[:50]:
        print("  DIFF", *d)
    return 1 if diff else 0


def main(argv):
    if argv[0] == "compare":
        return compare(argv[1], argv[2])
    if argv[0] == "make_cases":
        return make_cases(Path(argv[1]), Path(argv[2]), Path(argv[3]), argv[4:])
    exe, out = argv[0], Path(argv[1])

    def opt(k, d=None):
        return argv[argv.index(k) + 1] if k in argv else d

    cases = json.loads(Path(opt("--cases")).read_text())
    work = Path(opt("--work", str(out.parent / "work")))
    into, into_area = opt("--into"), opt("--into-area", "2D Area 1")
    jobs = int(opt("--jobs", 3))
    big = [c for c in cases if c["name"].startswith("scaled_")]
    small = [c for c in cases if not c["name"].startswith("scaled_")]
    recs = []
    with cf.ThreadPoolExecutor(jobs) as ex:
        for r in ex.map(lambda c: one(exe, c, work, into, into_area), small):
            recs.append(r)
    print(len(recs), "small cases", flush=True)
    if "--only-small" not in argv:
        for c in big:  # one at a time: large dumps and HDFs
            recs.append(one(exe, c, work, into, into_area))
            print(c["name"], recs[-1].get("dump_bytes"), recs[-1].get("gen_rc"), flush=True)
    out.write_text(json.dumps(recs, indent=1))
    print(len(recs), "cases ->", out)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
