"""Round 9 of the review: a holdout that is not built from the cases of the report.
Every line of a Gaussian Opt+Freq log is, in turn, deleted, repeated, and exchanged
with the line after it, and the file is read again.  Each damaged file must be
refused, or give the record of the intact file, or give that record marked as not
ended normally.  Anything else (another structure, energy, state, symmetry number,
frequency or normal mode, read without complaint) is listed.

    PYTHONPATH=<tree>/src python audit/checks/chk10_lines.py <tests directory> <scratch directory> [<log file> ...]

Without log files: the SYNTHETIC ethane logs of tests/fake_g16.py (ordinary and
high-precision print) and its scan log.  A file with "scan" in its name is read as
a scan, and a scan that scan_problems() does not pass (points missing, off the
grid, not ended) counts as refused: the library uses no scan without that check.
No random numbers: every line, three edits.
"""
import sys
import tempfile
from pathlib import Path

import numpy as np

sys.path.insert(0, sys.argv[1])
from hr1d.gaussian import parse_log, parse_scan, scan_problems  # noqa: E402

ROOT = Path(tempfile.mkdtemp(dir=sys.argv[2]))
KEYS = ("symbols", "coords", "energy_hartree", "charge", "mult", "sigma_ext", "frequencies", "modes", "level")
FLAGS = ("energy_ended_normally", "frequencies_ended_normally")
#: a scan (file name with "scan"): the points, and whether the scan is whole
SCAN_KEYS = ("symbols", "coords", "energy_hartree", "charge", "mult", "dihedral", "step_deg", "theta_deg")
SCAN_FLAGS = ("ended_normally", "complete", "n_failed")


def same(a, b):
    if a is None or b is None:
        return a is b
    if isinstance(a, (str, tuple)):
        return a == b
    a, b = np.asarray(a), np.asarray(b)
    return a.shape == b.shape and bool(np.all(a == b))


def run(name, lines):
    scan = "scan" in name
    read, KEYS, FLAGS = (parse_scan, SCAN_KEYS, SCAN_FLAGS) if scan else (parse_log, globals()["KEYS"], globals()["FLAGS"])
    p = ROOT / "f.log"
    p.write_text("\n".join(lines) + "\n")
    ref = read(p)
    assert not scan or not any(scan_problems(ref))
    count = dict(refused=0, same=0, unfinished=0, missing=0, other=0)
    listed = []
    for n in range(len(lines)):
        for edit in ("delete", "repeat", "exchange"):
            ln = list(lines)
            if edit == "delete":
                del ln[n]
            elif edit == "repeat":
                ln.insert(n, ln[n])
            elif n + 1 < len(ln):
                ln[n], ln[n + 1] = ln[n + 1], ln[n]
            else:
                continue
            if ln == lines:
                continue
            p.write_text("\n".join(ln) + "\n")
            try:
                r = read(p)
            except ValueError:
                count["refused"] += 1
                continue
            diff = [k for k in KEYS if not same(r[k], ref[k])]
            # a value that is no longer there (None, or no frequencies) is missing, not wrong
            gone = [k for k in diff if r[k] is None or (k in ("frequencies", "modes") and not len(r[k]))]
            if scan and any(scan_problems(r)):
                count["refused"] += 1                       # read, and refused by the check every user of a scan applies
                continue
            if not diff:
                kind = "same" if all(r[f] == ref[f] for f in FLAGS) else "unfinished"
            elif diff == gone:
                kind = "missing"
            else:
                kind = "other"
                listed.append((n + 1, edit, [k for k in diff if k not in gone], lines[n].strip()[:60]))
            count[kind] += 1
    print(f"{name}: {len(lines)} lines; damaged files refused {count['refused']}; same record {count['same']}; "
          f"same record, marked not ended normally {count['unfinished']}; a value missing, none changed "
          f"{count['missing']}; ANOTHER RECORD {count['other']}")
    for item in listed[:40]:
        print("    line %d, %s: %s differ  | %s" % item)


if len(sys.argv) > 3:
    for f in sys.argv[3:]:
        run(Path(f).name, Path(f).read_text(errors="replace").splitlines())
else:
    import test_review_round10 as T
    for fmt in ("ordinary", "high precision"):
        _, d, log = T._ethane(ROOT / fmt[:3], fmt)
        run(f"synthetic ethane, {fmt} print", log.read_text().splitlines())
    run("synthetic ethane scan", (d / "ethane_scan1.log").read_text().splitlines())
