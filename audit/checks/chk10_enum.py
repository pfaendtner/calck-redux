"""Round 9 of the review: the enumeration of Gaussian files with one, two and three
jobs of tests/test_review_round10.py (_files), run against the tree on PYTHONPATH,
against the rule "one calculation per file".  The expected outcome is worked out
from the description of the jobs: read if the file is one job, or two of which the
second continues (Geom=AllCheck) a first that ended normally and printed no
frequencies, and the last job prints a geometry; the record is then the last
job's bond length, energy, multiplicity and symmetry number (None where it prints
none).  Everything else must be refused.  SYNTHETIC files (N2, made-up numbers).

    PYTHONPATH=<tree>/src python audit/checks/chk10_enum.py <tests directory> <scratch directory>
"""
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, sys.argv[1])
import test_review_round10 as T  # noqa: E402
from hr1d.gaussian import parse_log  # noqa: E402

p = Path(tempfile.mkdtemp(dir=sys.argv[2])) / "f.log"
for n in (1, 2, 3):
    files = read = refused = outside = inside_refused = wrong = 0
    for text, jobs in T._files(n):
        files += 1
        want = jobs[-1]
        readable = bool(want["tables"]) and bool(
            n == 1 or (n == 2 and want["cont"] and jobs[0]["end"] and not jobs[0]["freq"]))
        p.write_text(text)
        try:
            rec = parse_log(p)
        except ValueError:
            refused += 1
            inside_refused += readable
            continue
        read += 1
        got = (round(T._dist(rec), 6), rec["energy_hartree"], rec["mult"], rec["sigma_ext"])
        exp = (round(want["dist"], 6), want["e"], 1 if want["state"] else None, want["sigma"] if want["freq"] else None)
        if not readable:
            outside += 1
        elif got != exp:
            wrong += 1
    print(f"{n} job(s): {files} files; read {read}, refused {refused}; read although outside the rule: {outside}; "
          f"refused although inside the rule: {inside_refused}; inside the rule with a record that is not the last job's: {wrong}")
