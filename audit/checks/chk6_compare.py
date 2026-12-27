"""Compare two value files written by chk5.py: for every number the absolute
difference, the relative difference and the difference in units of the spacing
between adjacent floating-point numbers at that value (math.ulp).

    python chk6_compare.py a.json b.json [--list]

Reports counts per group and overall; --list prints every entry that differs.
Fails (exit 1) if an entry is missing, added or not a finite number."""
import json
import math
import sys

a, b = (json.load(open(f)) for f in sys.argv[1:3])
show = "--list" in sys.argv
bad, total = [], [0, 0, 0.0, 0.0, 0.0]
for group in sorted(set(a) | set(b)):
    ga, gb = a.get(group, {}), b.get(group, {})
    n = same = 0
    worst = [0.0, 0.0, 0.0]
    rows = []
    for key in sorted(set(ga) | set(gb)):
        va, vb = ga.get(key), gb.get(key)
        fa = va if isinstance(va, dict) else {"": va}
        fb = vb if isinstance(vb, dict) else {"": vb}
        for q in sorted(set(fa) | set(fb)):
            x, y = fa.get(q), fb.get(q)
            if not all(isinstance(z, (int, float)) and not isinstance(z, bool) and math.isfinite(z)
                       for z in (x, y)):
                bad.append(f"{group} {key} {q}: {x!r} / {y!r}")
                continue
            n += 1
            if x == y:
                same += 1
                continue
            d = abs(x - y)
            r = d / max(abs(x), abs(y))
            u = d / math.ulp(max(abs(x), abs(y)))
            worst = [max(worst[0], d), max(worst[1], r), max(worst[2], u)]
            rows.append(f"   {key} {q}: {x!r} -> {y!r}  abs {d:.3e} rel {r:.1e} spacings {u:.0f}")
    print(f"{group}: {n} numbers, {n - same} differ; largest absolute {worst[0]:.5e}, "
          f"relative {worst[1]:.1e}, spacings {worst[2]:.0f}")
    if show:
        print("\n".join(rows))
    total = [total[0] + n, total[1] + n - same] + [max(t, w) for t, w in zip(total[2:], worst)]
print(f"all: {total[0]} numbers, {total[1]} differ; largest absolute {total[2]:.5e}, "
      f"relative {total[3]:.1e}, spacings {total[4]:.0f}")
for line in bad:
    print("FAIL:", line)
sys.exit(1 if bad or not total[0] else 0)
