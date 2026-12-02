"""Inputs for the RAS2025-versus-face_centric timing comparison.

python -I tools/fc-profile/make_ras2025_set.py <repo> <scaled-dir> <out-dir>

build_reference.py writes `Recipe = Default()` for every region unless a
sidecar overrides it, so each copy here sets `options.recipe = "Default()"`
to make face_centric do the same work. channel_quad's sidecar (quad
ConstantSize 25 ft) is divided by the same factor as the spacings.
"""
import json
import re
import sys
from pathlib import Path

repo, scaled, out = (Path(a) for a in sys.argv[1:4])
out.mkdir(parents=True, exist_ok=True)
pick = {
    "tri_square": ["1", "3.3", "7.3", "16"],
    "cart_rotated": ["1", "3.3", "7.3", "16"],
    "channel_quad": ["1", "1.8", "4", "8.7"],
    "hole_square": ["1", "2.9", "6.4"],
    "unset_arcs": ["1", "2.9", "6.4", "14"],
}
side = json.loads((repo / "examples/face_centric/ras2025/channel_quad.ras2025.json").read_text())
n = 0
for name, fs in pick.items():
    for f in fs:
        d = json.loads((scaled / f"{name}_x{f}.json").read_text())
        d.setdefault("options", {})["recipe"] = "Default()"
        stem = f"{name}_x{f}_default".replace(".", "p")
        (out / f"{stem}.json").write_text(json.dumps(d, indent=1))
        if name == "channel_quad":
            s = json.loads(json.dumps(side))
            for r in s["regions"].values():
                for k in ("ConstantSize", "SecondaryConstantSize"):
                    r[k] = r[k] / float(f)
            (out / f"{stem}.ras2025.json").write_text(json.dumps(s))
        n += 1
print(n, "inputs in", out)
