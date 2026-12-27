"""Compare two value files written by chk5.py (before and after the round-5
corrections): for every number, the absolute and the relative difference.

    python chk5_compare.py before.json after.json

Fails (exit 1) if an entry is missing, added or not a finite number."""
import json
import math
import sys

a, b = (json.load(open(f)) for f in sys.argv[1:3])
bad, rows = [], []
for group in sorted(set(a) | set(b)):
    ga, gb = a.get(group, {}), b.get(group, {})
    worst = (0.0, 0.0, "", "")
    n = same = 0
    for key in sorted(set(ga) | set(gb)):
        va, vb = ga.get(key), gb.get(key)
        fa = va if isinstance(va, dict) else {"": va}
        fb = vb if isinstance(vb, dict) else {"": vb}
        for q in sorted(set(fa) | set(fb)):
            x, y = fa.get(q), fb.get(q)
            if not all(isinstance(z, (int, float)) and not isinstance(z, bool) and math.isfinite(z) for z in (x, y)):
                bad.append(f"{group} {key} {q}: {x!r} / {y!r}")
                continue
            n += 1
            same += x == y
            d = abs(x - y)
            r = d / max(abs(x), abs(y)) if d else 0.0
            if d > worst[0]:
                worst = (d, r, key, q)
    print(f"{group}: {n} numbers, {same} identical to the last bit; largest difference "
          f"{worst[0]:.3e} (relative {worst[1]:.1e}) at {worst[2]} {worst[3]}")
for x in bad:
    print("FAIL:", x)
sys.exit(1 if bad else 0)
