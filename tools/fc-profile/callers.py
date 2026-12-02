"""Callers (and call paths) of a function in fc-profile folded stacks.

python -I tools/fc-profile/callers.py <a.folded> <regex> [--depth 3]

Prints the share of total CPU spent in frames matching <regex> (counted once
per sample) grouped by their `depth` nearest distinct crate callers.
"""
import re
import sys
from collections import Counter

sys.path.insert(0, __import__("os").path.dirname(__file__))
import analyze  # noqa: E402

path, rx = sys.argv[1], re.compile(sys.argv[2])
depth = int(sys.argv[sys.argv.index("--depth") + 1]) if "--depth" in sys.argv else 3
rows = analyze.load([path])
tot = sum(n for _, n in rows)
c, hit = Counter(), 0
for frames, n in rows:
    idx = next((i for i, f in enumerate(frames) if rx.search(f)), None)
    if idx is None:
        continue
    hit += n
    chain = []
    for f in reversed(frames[:idx]):
        if "ras_commander_fast_mesh" in f and not re.search(r"closure|from_iter|try_fold|fold<|core::iter::|adapters::map", f):
            s = analyze.short(f)
            if not chain or chain[-1] != s:
                chain.append(s)
        if len(chain) >= depth:
            break
    c[" <- ".join(chain)] += n
print(f"{hit / tot * 100:.1f}% of CPU under /{sys.argv[2]}/")
for k, n in c.most_common(12):
    print(f"  {n / tot * 100:5.1f}%  {k}")
