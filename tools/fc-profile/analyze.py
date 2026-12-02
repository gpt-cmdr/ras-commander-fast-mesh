"""Summarize fc-profile folded stacks: pipeline-stage split, self and inclusive hot spots.

python -I tools/fc-profile/analyze.py <a.folded> [<b.folded> ...] [--json <out.json>] [--top 25]

The stage of a sample is the harness stage (read_parse, generate, validate,
split_parts, export_write). Inside `generate`, it is the outermost
face_centric frame below `generate` that matches a rule in STAGE_RULES, so a
paver call that reaches the TIN and the predicates counts as `paver`.
"""
import json
import re
import sys
from collections import Counter

STAGE_RULES = [  # (stage, regex on a demangled frame); first match from the root wins
    ("fix_conceptual", r"face_centric::fix::"),
    ("input_arrangement", r"face_centric::(input|arrangement)::"),
    ("size_function_inference", r"face_centric::(ras::infer|ras::sizefn)::|plan_inherited_sizes|SizeSources|infer_sizes|ras_size_function|SegTree|face_centric::ras_region_size"),
    ("discretize", r"face_centric::discretize::|face_centric::arc_line|face_centric::ras_disc\b"),
    ("quad_patch_harmonic", r"face_centric::ras::(quadmap|quadbank|quadpatch)::|face_centric::ras_quad_banks|face_centric::laplace::|structured::(sliding_bank_fractions|bank_march_fractions|harmonic_along_count|elliptic_quad|tfi)"),
    ("cartesian", r"face_centric::ras::(cartesian|cartesian_cleanup)::|face_centric::ras_cartesian_input|structured::cartesian_"),
    ("paver", r"face_centric::ras_pave_face|face_centric::ras_rings|face_centric::ras::(paver|tin|heap)::"),
    ("lattice_cdt_refine", r"face_centric::mesh::|structured::(lattice_points|front_apexes)|face_centric::lattice_anchor|spade::"),
    ("cleanup_optimizer", r"face_centric::(cleanup|ras::recipe)::"),
    ("cells_topology_centres", r"face_centric::(cells|curved)::|topology::MeshTopology|face_centric::quality::|table_layout::"),
]
STD = re.compile(r"^(core::|alloc::|std::|<core::|<alloc::|<std::|hashbrown::|__|0x|memcpy|memmove|memset|RtlpHeap|Rtl|Nt|ntdll|KERNEL|kernelbase|ucrtbase|_|malloc|free|realloc|HeapAlloc|HeapFree)")


def load(paths):
    rows = []
    for p in paths:
        for line in open(p, encoding="utf-8"):
            st, _, n = line.rstrip("\n").rpartition(" ")
            rows.append((st.split(";"), int(n)))
    return rows


def short(f: str) -> str:
    f = re.sub(r"ras_commander_fast_mesh::", "", f)
    return f[:140]


def stage_of(frames):
    harness = frames[0]
    if harness != "generate":
        return harness
    try:
        g = next(i for i, f in enumerate(frames) if f.endswith("face_centric::generate"))
    except StopIteration:
        return "generate_other"
    # The Default() recipe runs inside the paver call; count it as cleanup.
    if any(re.search(r"face_centric::(cleanup|ras::recipe)::", f) for f in frames[g + 1:]):
        return "cleanup_optimizer"
    for f in frames[g + 1:]:
        for name, rx in STAGE_RULES:
            if re.search(rx, f):
                return name
    return "generate_other"


def main(argv):
    top = int(argv[argv.index("--top") + 1]) if "--top" in argv else 25
    out = argv[argv.index("--json") + 1] if "--json" in argv else None
    paths = [a for a in argv if a.endswith(".folded")]
    rows = load(paths)
    total = sum(n for _, n in rows)
    stages, self_fn, self_crate, incl = Counter(), Counter(), Counter(), Counter()
    for frames, n in rows:
        stages[stage_of(frames)] += n
        self_fn[short(frames[-1])] += n
        crate = next((f for f in reversed(frames) if "ras_commander_fast_mesh" in f or "spade::" in f), frames[-1])
        self_crate[short(crate)] += n
        for f in set(frames[1:]):
            if "ras_commander_fast_mesh" in f or "spade::" in f:
                incl[short(f)] += n
    res = {"samples": total,
           "stages": {k: round(v / total, 4) for k, v in stages.most_common()},
           "self_leaf": [(k, round(v / total, 4)) for k, v in self_fn.most_common(top)],
           "self_innermost_crate_frame": [(k, round(v / total, 4)) for k, v in self_crate.most_common(top)],
           "inclusive": [(k, round(v / total, 4)) for k, v in incl.most_common(top * 2)]}
    print(f"{total} samples from {len(paths)} file(s)")
    for sec in ("stages",):
        print(f"\n[{sec}]")
        for k, v in res[sec].items():
            print(f"  {v * 100:6.1f}%  {k}")
    for sec in ("self_innermost_crate_frame", "self_leaf", "inclusive"):
        print(f"\n[{sec}]")
        for k, v in res[sec]:
            print(f"  {v * 100:6.1f}%  {k}")
    if out:
        json.dump(res, open(out, "w"), indent=1)


if __name__ == "__main__":
    main(sys.argv[1:])
