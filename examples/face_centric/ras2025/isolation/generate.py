"""Isolation experiments for RAS2025 parity: one control per case.

python examples/face_centric/ras2025/isolation/generate.py <outdir> [--raw] [prefix...]

Writes face-centric-input/v0 inputs (and `.ras2025.json` sidecars for RAS
metadata our schema does not carry) for:

- t_*: triangular paving placement (shape, rotation, arc direction, size);
- u_*: inherited ("Unset") arc sizes (direction, fine size, stretch, region size);
- a_*: arc controls (count, spacing, bias, ConstrainStretching, magnetism,
  straight-line distance, AreaWeight, follow-exactly on a curved arc);
- s_*: size-function stretch rate; r_*: region size;
- c_*: Cartesian size, secondary size and rotation;
- q_*: quad channels (bank spacing, cross count, region size, meander amplitude);
- rec_*: one RAS2025 recipe operation at a time.

`--raw` also writes `raw_<case>` variants with every region Recipe set to ""
(RAS2025 then skips post-processing). Feed the inputs to ../build_reference.py.
The case list and the observations made from them are in docs/face-centric.md.
"""
import copy, json, math, sys
from pathlib import Path


def square(w=1000.0, h=1000.0, arcs_extra=None, region=None, opts=None, rot_deg=0.0, order=None):
    pts = [(0, 0), (w, 0), (w, h), (0, h)]
    if rot_deg:
        c, s = math.cos(math.radians(rot_deg)), math.sin(math.radians(rot_deg))
        pts = [(x * c - y * s, x * s + y * c) for x, y in pts]
    nodes = [{"id": i + 1, "x": round(p[0], 9), "y": round(p[1], 9)} for i, p in enumerate(pts)]
    arcs = [{"id": i + 1, "from": i + 1, "to": (i + 1) % 4 + 1} for i in range(4)]
    for k, v in (arcs_extra or {}).items():
        arcs[k - 1].update(v)
    cx = sum(p[0] for p in pts) / 4
    cy = sum(p[1] for p in pts) / 4
    reg = {"name": "r", "seed": [cx, cy], "type": "triangular", "max_size": 50}
    reg.update(region or {})
    o = {"growth": 0.2}
    o.update(opts or {})
    return {"schema": "face-centric-input/v0", "name": "isolation experiment",
            "units": "ft (synthetic, local coordinates)", "options": o,
            "nodes": nodes, "arcs": arcs, "regions": [reg]}


def rev(arc):
    a = dict(arc)
    a["from"], a["to"] = arc["to"], arc["from"]
    if "vertices" in a:
        a["vertices"] = list(reversed(a["vertices"]))
    return a


CASES = {}
D = {"default_spacing": 50.0}
# --- triangular paving placement
CASES["t_sq50"] = (square(opts=D), {})
CASES["t_rect_730"] = (square(1000, 730, opts=D), {})
CASES["t_rot30"] = (square(opts=D, rot_deg=30), {})
CASES["t_size40_arc50"] = (square(opts=D, region={"max_size": 40}), {})
CASES["t_size80_arc50"] = (square(opts=D, region={"max_size": 80}), {})
s = square(opts=D); s["arcs"] = [rev(a) for a in s["arcs"]][::-1]
CASES["t_sq50_cw"] = (s, {})
s = square(opts=D); s["nodes"] = s["nodes"][2:] + s["nodes"][:2]
CASES["t_sq50_nodeorder"] = (s, {})
CASES["t_tri_shape"] = ({"schema": "face-centric-input/v0", "name": "triangle domain", "units": "ft",
                         "options": {"growth": 0.2, "default_spacing": 50.0},
                         "nodes": [{"id": 1, "x": 0, "y": 0}, {"id": 2, "x": 1000, "y": 0}, {"id": 3, "x": 300, "y": 900}],
                         "arcs": [{"id": 1, "from": 1, "to": 2}, {"id": 2, "from": 2, "to": 3}, {"id": 3, "from": 3, "to": 1}],
                         "regions": [{"name": "r", "seed": [400, 300], "type": "triangular", "max_size": 50}]}, {})
# --- arc sizes: unset inheritance
U = {}
CASES["u_base"] = (square(1000, 600, arcs_extra={1: {"spacing": 10}}), {})
s = square(1000, 600, arcs_extra={1: {"spacing": 10}}); s["arcs"][3] = rev(s["arcs"][3])
CASES["u_rev4"] = (s, {})
s = square(1000, 600, arcs_extra={1: {"spacing": 10}}); s["arcs"][1] = rev(s["arcs"][1])
CASES["u_rev2"] = (s, {})
CASES["u_fine5"] = (square(1000, 600, arcs_extra={1: {"spacing": 5}}), {})
CASES["u_fine20"] = (square(1000, 600, arcs_extra={1: {"spacing": 20}}), {})
CASES["u_stretch01"] = (square(1000, 600, arcs_extra={1: {"spacing": 10}}, region={"growth": 0.1}), {})
CASES["u_size80"] = (square(1000, 600, arcs_extra={1: {"spacing": 10}}, region={"max_size": 80}), {})
# --- arc controls (triangular region, 1000 sq, size 50)
CASES["a_count13"] = (square(opts=D, arcs_extra={1: {"count": 13}}), {})
CASES["a_spacing33"] = (square(opts=D, arcs_extra={1: {"spacing": 33}}), {})
CASES["a_bias3_count20"] = (square(opts=D, arcs_extra={1: {"count": 20, "bias": 3.0}}), {})
CASES["a_bias03_count20"] = (square(opts=D, arcs_extra={1: {"count": 20, "bias": 0.3333333}}), {})
CASES["a_bias3_spacing40"] = (square(opts=D, arcs_extra={1: {"spacing": 40, "bias": 3.0}}), {"arcs": {"1": {"Bias": 3.0}}})
CASES["a_constrained"] = (square(opts=D, arcs_extra={1: {"spacing": 33}}), {"arcs": {"1": {"ConstrainStretching": 1}}})
CASES["a_floating"] = (square(opts=D, arcs_extra={1: {"spacing": 33}}), {"arcs": {"1": {"ConstrainStretching": 2}}})
CASES["a_magnet05"] = (square(opts=D, arcs_extra={1: {"spacing": 33}}), {"arcs": {"1": {"DiscretizeMagnetism": 0.5}}})
CASES["a_magnet1"] = (square(opts=D, arcs_extra={1: {"spacing": 33}}), {"arcs": {"1": {"DiscretizeMagnetism": 1.0}}})
CASES["a_straightline"] = (square(opts=D, arcs_extra={1: {"spacing": 33}}), {"arcs": {"1": {"DistanceStraightLine": 1}}})
CASES["a_areaweight"] = (square(opts=D, arcs_extra={1: {"spacing": 33}}), {"arcs": {"1": {"AreaWeight": 1.0}}})
# curved arc: follow exactly on/off, straight-line distance
curve = [[1000 - 0.0, y] for y in []]
wav = [[1000 + 60 * math.sin(math.pi * k / 20), 1000 * k / 40] for k in range(1, 40)]
CASES["a_curve_follow"] = (square(opts=D, arcs_extra={2: {"vertices": wav}}), {})
CASES["a_curve_nofollow"] = (square(opts=D, arcs_extra={2: {"vertices": wav}}), {"arcs": {"2": {"FollowExactly": 0}}})
CASES["a_curve_straight"] = (square(opts=D, arcs_extra={2: {"vertices": wav}}), {"arcs": {"2": {"DistanceStraightLine": 1}}})
# --- v5: arc options on the curved arc (our schema fields; build_reference.py maps them)
def curved(**arc2):
    return square(opts=D, arcs_extra={2: dict({"vertices": wav}, **arc2)})
CASES["ac_straight_magnet05"] = (curved(spacing=33, distance_straight_line=True, magnetism=0.5), {})
CASES["ac_magnet1"] = (curved(spacing=33, magnetism=1.0), {})
CASES["ac_areaweight1"] = (curved(spacing=33, area_weight=1.0), {})
CASES["ac_bias3_spacing40"] = (curved(spacing=40, bias=3.0, distance_straight_line=True), {})
CASES["ac_floating33"] = (curved(spacing=33, constrain_stretching="floating"), {})
s = curved(spacing=33); s["options"]["arc_rules"] = "ras2025"
CASES["ac_ras2025_rules"] = (s, {})
# an L-shaped polyline arc (a 90-degree corner) under RAS2025's rules
s = square(opts=dict(D, arc_rules="ras2025"), arcs_extra={2: {"vertices": [[1000, 400], [1100, 400], [1100, 600], [1000, 600]], "spacing": 45}})
CASES["ac_corner_ras2025"] = (s, {})
# --- v5: size inference (blank arcs between regions, blank regions)
def split(left=None, right=None, mid=None, outer=None):
    """1000 x 1000 square split at x = 500 into a left and a right region."""
    nodes = [{"id": i + 1, "x": x, "y": y} for i, (x, y) in enumerate([(0, 0), (500, 0), (1000, 0), (1000, 1000), (500, 1000), (0, 1000)])]
    pairs = [(1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (6, 1), (2, 5)]
    arcs = [{"id": i + 1, "from": a, "to": b} for i, (a, b) in enumerate(pairs)]
    for k, v in (outer or {}).items():
        arcs[k - 1].update(v)
    arcs[6].update(mid or {})
    regs = [dict({"name": "left", "seed": [250, 500], "type": "triangular"}, **(left or {})),
            dict({"name": "right", "seed": [750, 500], "type": "triangular"}, **(right or {}))]
    return {"schema": "face-centric-input/v0", "name": "size inference", "units": "ft (synthetic, local coordinates)",
            "options": {"growth": 0.2}, "nodes": nodes, "arcs": arcs, "regions": regs}
CASES["i_two_sizes"] = (split(left={"max_size": 40}, right={"max_size": 80}), {})
CASES["i_blank_right"] = (split(left={"max_size": 40}, outer={2: {"spacing": 25}, 3: {"spacing": 60}}), {})
CASES["i_blank_both"] = (split(outer={1: {"spacing": 30}, 2: {"spacing": 30}, 3: {"spacing": 70}, 4: {"spacing": 70}, 5: {"spacing": 50}, 6: {"spacing": 50}}), {})
s = square(arcs_extra={1: {"spacing": 25}, 2: {"spacing": 50}, 3: {"spacing": 50}, 4: {"spacing": 25}}); del s["regions"][0]["max_size"]
CASES["i_blank_single"] = (s, {})
# --- v5: holes and disjoint parts (export as separate 2D areas)
def ring(x0, y0, w, h, first_id, sp=50.0):
    pts = [(x0, y0), (x0 + w, y0), (x0 + w, y0 + h), (x0, y0 + h)]
    nodes = [{"id": first_id + i, "x": x, "y": y} for i, (x, y) in enumerate(pts)]
    arcs = [{"id": first_id + i, "from": first_id + i, "to": first_id + (i + 1) % 4, "spacing": sp} for i in range(4)]
    return nodes, arcs
n1, a1 = ring(0, 0, 1000, 600, 1); n2, a2 = ring(1400, 100, 600, 500, 11, 40.0)
CASES["m_two_parts"] = ({"schema": "face-centric-input/v0", "name": "two disjoint parts", "units": "ft (synthetic, local coordinates)",
                         "options": {"growth": 0.2}, "nodes": n1 + n2, "arcs": a1 + a2,
                         "regions": [{"name": "west", "seed": [500, 300], "type": "triangular", "max_size": 50},
                                     {"name": "east", "seed": [1700, 350], "type": "triangular", "max_size": 40}]}, {})
n3, a3 = ring(400, 200, 200, 200, 21, 25.0)
CASES["m_part_with_hole"] = ({"schema": "face-centric-input/v0", "name": "a part with a hole and a second part", "units": "ft (synthetic, local coordinates)",
                              "options": {"growth": 0.2}, "nodes": n1 + n2 + n3, "arcs": a1 + a2 + a3,
                              "regions": [{"name": "west", "seed": [100, 100], "type": "triangular", "max_size": 50},
                                          {"name": "east", "seed": [1700, 350], "type": "triangular", "max_size": 40},
                                          {"name": "pond", "seed": [500, 300], "type": "hole"}]}, {})
# --- size-function stretch
CASES["s_stretch01"] = (square(opts=D, arcs_extra={1: {"spacing": 10}}, region={"growth": 0.1}), {})
CASES["s_stretch04"] = (square(opts=D, arcs_extra={1: {"spacing": 10}}, region={"growth": 0.4}), {})
CASES["s_stretch02"] = (square(opts=D, arcs_extra={1: {"spacing": 10}}, region={"growth": 0.2}), {})
# --- cartesian
def cart(dx, dy, rot, arcsp=40.0, w=1000, h=800):
    return square(w, h, opts={"default_spacing": arcsp},
                  region={"type": "cartesian", "dx": dx, "dy": dy, "rotation_deg": rot, "max_size": None})
for name, args in {"c_40_rot0": (40, 40, 0), "c_40_rot30": (40, 40, 30), "c_40x25_rot0": (40, 25, 0),
                   "c_40x25_rot30": (40, 25, 30), "c_40_rot0_arc20": (40, 40, 0, 20.0), "c_40_rot0_arc80": (40, 40, 0, 80.0)}.items():
    sp = cart(*args)
    del sp["regions"][0]["max_size"]
    CASES[name] = (sp, {})
# --- cartesian boundary band (v5): arc re-placement, holes, neighbors, shapes
for name, args in {"cb_40_rot30_arc80": (40, 40, 30, 80.0), "cb_40_rot15": (40, 40, 15),
                   "cb_40_rot45": (40, 40, 45), "cb_30x50_rot60": (30, 50, 60),
                   "cb_40_rot30_arc38": (40, 40, 30, 38.5)}.items():
    sp = cart(*args)
    del sp["regions"][0]["max_size"]
    CASES[name] = (sp, {})
# Unset arcs: RAS2025 re-places them at the grid-line crossings.
for name, args in {"cb_40_rot30_unset": (40, 40, 30), "cb_40x25_rot30_unset": (40, 25, 30),
                   "cb_40_rot15_unset": (40, 40, 15)}.items():
    sp = cart(*args)
    del sp["regions"][0]["max_size"]
    del sp["options"]["default_spacing"]
    CASES[name] = (sp, {})
sp = cart(40, 40, 30)
del sp["regions"][0]["max_size"]
sp["nodes"] += [{"id": 5, "x": 400, "y": 300}, {"id": 6, "x": 600, "y": 300},
                {"id": 7, "x": 600, "y": 500}, {"id": 8, "x": 400, "y": 500}]
sp["arcs"] += [{"id": 5, "from": 5, "to": 6}, {"id": 6, "from": 6, "to": 7},
               {"id": 7, "from": 7, "to": 8}, {"id": 8, "from": 8, "to": 5}]
sp["regions"][0]["seed"] = [200.0, 400.0]
sp["regions"].append({"name": "hole", "seed": [500.0, 400.0], "type": "hole"})
CASES["cb_40_rot30_hole"] = (sp, {})
# Cartesian (left) next to a triangular region (right): the shared arc keeps
# its own spacing.
CASES["cb_40_rot30_tri"] = ({"schema": "face-centric-input/v0", "name": "cartesian next to triangles",
                             "units": "ft (synthetic, local coordinates)",
                             "options": {"growth": 0.2, "default_spacing": 40.0},
                             "nodes": [{"id": 1, "x": 0, "y": 0}, {"id": 2, "x": 600, "y": 0},
                                       {"id": 3, "x": 1000, "y": 0}, {"id": 4, "x": 1000, "y": 800},
                                       {"id": 5, "x": 600, "y": 800}, {"id": 6, "x": 0, "y": 800}],
                             "arcs": [{"id": 1, "from": 1, "to": 2}, {"id": 2, "from": 2, "to": 3},
                                      {"id": 3, "from": 3, "to": 4}, {"id": 4, "from": 4, "to": 5},
                                      {"id": 5, "from": 5, "to": 6}, {"id": 6, "from": 6, "to": 1},
                                      {"id": 7, "from": 2, "to": 5}],
                             "regions": [{"name": "cart", "seed": [300.0, 400.0], "type": "cartesian",
                                          "dx": 40, "dy": 40, "rotation_deg": 30},
                                         {"name": "tri", "seed": [800.0, 400.0], "type": "triangular",
                                          "max_size": 40}]}, {})
# A pentagon with one curved (polyline) arc.
CASES["cb_40_rot20_curve"] = ({"schema": "face-centric-input/v0", "name": "cartesian pentagon",
                               "units": "ft (synthetic, local coordinates)",
                               "options": {"growth": 0.2, "default_spacing": 40.0},
                               "nodes": [{"id": 1, "x": 0, "y": 0}, {"id": 2, "x": 900, "y": 100},
                                         {"id": 3, "x": 1000, "y": 700}, {"id": 4, "x": 300, "y": 900},
                                         {"id": 5, "x": -100, "y": 500}],
                               "arcs": [{"id": 1, "from": 1, "to": 2}, {"id": 2, "from": 2, "to": 3},
                                        {"id": 3, "from": 3, "to": 4,
                                         "vertices": [[800, 850], [600, 870], [450, 920]]},
                                        {"id": 4, "from": 4, "to": 5}, {"id": 5, "from": 5, "to": 1}],
                               "regions": [{"name": "r", "seed": [450.0, 450.0], "type": "cartesian",
                                            "dx": 40, "dy": 40, "rotation_deg": 20}]}, {})
# Stretch rate 0 (v5): the boundary gaps are a plain triangulation of their
# rings (no paver points), which isolates the perimeter cleanup.
for name, base in {"cbs0_40_rot30_arc80": "cb_40_rot30_arc80", "cbs0_40_rot0_arc20": "c_40_rot0_arc20",
                   "cbs0_40_rot30_hole": "cb_40_rot30_hole"}.items():
    sp = json.loads(json.dumps(CASES[base][0]))
    sp["options"]["growth"] = 0.0
    CASES[name] = (sp, {})
# --- region size
CASES["r_size25"] = (square(opts={"default_spacing": 25.0}, region={"max_size": 25}), {})
CASES["r_size100"] = (square(opts={"default_spacing": 100.0}, region={"max_size": 100}), {})


BASE = json.loads((Path(__file__).resolve().parent.parent / "channel_quad.json").read_text())


def channel(amp=1.0, bank=25.0, c3=8, c7=8, size=25.0, bank_unset=False, fp=40.0, sizeq=None):
    s = copy.deepcopy(BASE)
    for a in s["arcs"]:
        if a["id"] in (9, 10):
            y0 = 400 if a["id"] == 9 else 600
            a["vertices"] = [[x, y0 + amp * (y - y0)] for x, y in a["vertices"]]
            a.pop("spacing", None)
            if not bank_unset:
                a["spacing"] = bank
        if a["id"] == 3:
            a["count"] = c3
        if a["id"] == 7:
            a["count"] = c7
    s["regions"][1]["max_size"] = fp
    s["regions"][2]["max_size"] = fp
    extra = {"regions": {"0": {"ConstantSize": size, "SecondaryConstantSize": size}}}
    if bank_unset:
        s["options"]["default_spacing"] = None
        del s["options"]["default_spacing"]
        for a in s["arcs"]:
            if a["id"] not in (9, 10, 3, 7):
                a["spacing"] = 40.0
        # Blank banks make the quad cell size matter: carry it in the input too.
        s["regions"][0]["max_size"] = size
    return s, extra


QUAD_CASES = {
    "q_str_b25_c8": channel(0.0),
    "q_str_b40_c8": channel(0.0, bank=40.0),
    "q_str_b25_c4": channel(0.0, c3=4, c7=4),
    "q_str_b25_c8_size50": channel(0.0, size=50.0),
    "q_str_b25_c8_size15": channel(0.0, size=15.0),
    "q_str_b25_c8x12": channel(0.0, c7=12),
    "q_mea_b25_c8": channel(1.0),
    "q_mea_b40_c8": channel(1.0, bank=40.0),
    "q_mea_b25_c4": channel(1.0, c3=4, c7=4),
    "q_mea_b25_c8_size50": channel(1.0, size=50.0),
    "q_half_b25_c8": channel(0.5),
    # v5 size inference: blank banks (between the quad region and the floodplains)
    "qi_str_unset": channel(0.0, bank_unset=True),
    "qi_mea_unset": channel(1.0, bank_unset=True),
    "qi_str_unset_size50": channel(0.0, bank_unset=True, size=50.0),
}



RECIPES = {"swap": "SwapEdges()", "smooth": "Smooth()", "merge0": "Merge(0)", "merge05": "Merge(0.5)",
           "split01": "Split(0.1)", "smang": "SmoothAngles()", "mergefaces": "MergeFaces()",
           "removefaces": "RemoveFaces()", "default": "Default()",
           "full": "SwapEdges(), Smooth(), Merge(0), Smooth(), Split(0.1)", "swapsmooth": "SwapEdges(), Smooth()"}
for _base in ["t_sq50", "u_base"]:
    for _k, _r in RECIPES.items():
        CASES[f"rec_{_base}_{_k}"] = (CASES[_base][0], {"regions": {"0": {"Recipe": _r}}})
for _k, _v in QUAD_CASES.items():
    CASES[_k] = _v


def main():
    out = Path(sys.argv[1]); out.mkdir(parents=True, exist_ok=True)
    raw = "--raw" in sys.argv
    only = [a for a in sys.argv[2:] if not a.startswith("--")]
    for name, (spec, extra) in CASES.items():
        if only and not any(name.startswith(o) for o in only):
            continue
        variants = [""] + (["raw_"] if raw and not name.startswith("rec_") else [])
        for variant in variants:
            e = copy.deepcopy(extra)
            if variant:
                e.setdefault("regions", {})
                for i in range(len(spec["regions"])):
                    e["regions"].setdefault(str(i), {})["Recipe"] = ""
            (out / f"{variant}{name}.json").write_text(json.dumps(spec, indent=1) + "\n")
            if e:
                (out / f"{variant}{name}.ras2025.json").write_text(json.dumps(e) + "\n")
    print(f"{len(CASES)} cases")


if __name__ == "__main__":
    main()
