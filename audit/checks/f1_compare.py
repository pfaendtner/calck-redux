"""Decision of the two-pass regeneration check (finding F1).

compare(baseline, [after pass 1, after pass 2], [exit status 1, exit status 2])
returns the list of failures; an empty list means the check passed.  The states
are the dictionaries printed by f1_values.py.  The check fails on anything
missing, malformed or outside its limit: an example file added, removed or
changed (byte for byte, by digest), a pass that did not exit 0, a reaction that
could not be evaluated, or dH, dG differing by more than 1e-6 kcal/mol or
ln k_f, ln k_r by more than 1e-10.  A state is malformed, and fails, if it is
not a table, carries an "error" entry (with or without values), lists a file
whose digest is not a SHA-256 value (64 hexadecimal digits, lower case, as
hashlib prints them), or holds anything but a finite number (a Boolean is not
a number) where a value belongs; an exit status must be the integer 0.

usage: python f1_compare.py baseline.json after1.json after2.json status1 status2
       (exit status 0 = pass, 1 = fail)
"""
import json
import math
import re
import sys

TEMPERATURES = ("298.15", "600.0", "1000.0")
TOLERANCE = {"dH": 1e-6, "dG": 1e-6, "lnk_f": 1e-10, "lnk_r": 1e-10}


def _number(x):
    return isinstance(x, (int, float)) and not isinstance(x, bool) and math.isfinite(x)


def _malformed(state, who):
    """Why a state printed by f1_values.py cannot be used at all (empty list: it can).
    A usable state is a table with a non-empty table of files (name -> digest, both
    text), no "error" entry, and a table of finite numbers for every temperature."""
    if not isinstance(state, dict):
        return [f"{who}: not a table of values"]
    out = []
    if "error" in state:
        out.append(f"{who}: reaction could not be evaluated ({state['error']})")
    files = state.get("files")
    if not (isinstance(files, dict) and files):
        out.append(f"{who} lists no example files")
    else:
        out += [f"{who}: example file {f!r} has no SHA-256 digest" for f, h in sorted(files.items(), key=repr)
                if not (isinstance(f, str) and f and isinstance(h, str) and re.fullmatch(r"[0-9a-f]{64}", h))]
    for T in TEMPERATURES:
        entry = state.get(T)
        for key in TOLERANCE:
            if not (isinstance(entry, dict) and _number(entry.get(key))):
                out.append(f"{who} has no finite {key} at {T} K")
    return out


def compare(baseline, after, statuses, n_passes=2):
    fails = _malformed(baseline, "baseline")
    if len(after) != n_passes or len(statuses) != n_passes:
        fails.append(f"need {n_passes} passes, got {len(after)} states and {len(statuses)} exit statuses")
    usable = not fails
    for n, state in enumerate(after, 1):
        st = statuses[n - 1] if n - 1 < len(statuses) else None
        if not (isinstance(st, int) and not isinstance(st, bool) and st == 0):
            fails.append(f"pass {n}: run_all.sh exit status {st!r}")
        bad = _malformed(state, f"pass {n}")
        fails += bad
        if bad or not usable:
            continue
        files, now = baseline["files"], state["files"]
        for f in sorted(set(files) | set(now)):
            if files.get(f) != now.get(f):
                what = "added" if f not in files else "missing" if f not in now else "changed"
                fails.append(f"pass {n}: example file {f} {what}")
        for T in TEMPERATURES:
            for key, tol in TOLERANCE.items():
                a, b = state[T][key], baseline[T][key]
                if not abs(a - b) <= tol:
                    fails.append(f"pass {n}: {key} at {T} K changed by {a - b:+.3e} (limit {tol:g})")
    return fails


def report(baseline, after):
    for n, state in enumerate(after, 1):
        print(f"## after pass {n}")
        for T in TEMPERATURES:
            a = state.get(T) if isinstance(state, dict) else None
            b = baseline.get(T) if isinstance(baseline, dict) else None
            if not (isinstance(a, dict) and isinstance(b, dict)) or not all(
                    _number(x.get(k)) for x in (a, b) for k in TOLERANCE):
                print(f"T={T}: not available")
                continue
            print(f"T={T}: " + "  ".join(f"{k} {a[k]:.9f} (delta {a[k] - b[k]:+.3e})" for k in TOLERANCE
                                         if k in a and k in b))


if __name__ == "__main__":
    b, a1, a2 = (json.load(open(f)) for f in sys.argv[1:4])
    status = [int(x) for x in sys.argv[4:6]]
    report(b, [a1, a2])
    fails = compare(b, [a1, a2], status)
    for f in fails:
        print("FAIL:", f)
    print("RESULT:", "FAIL" if fails else "PASS (example files identical; dH, dG within 1e-6 kcal/mol; "
          "ln k within 1e-10; both passes exit 0)")
    sys.exit(1 if fails else 0)
