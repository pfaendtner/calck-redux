"""Round 8 of the review: the enumeration of multi-job Gaussian files of
tests/test_review_round9.py (_enumerated), run against the tree on PYTHONPATH, with
counts of what the reader returns.  The expected record is worked out from the
description of the jobs: the last job with frequencies (without any: the last with
a geometry or an energy); its bond length, energy, multiplicity and symmetry
number, None where it prints none; a selected job without a geometry must be
refused.  SYNTHETIC files (N2, made-up numbers).

    PYTHONPATH=<tree>/src python audit/checks/chk9_enum.py <directory of the tests> <scratch directory>
"""
import sys, tempfile
from pathlib import Path
sys.path.insert(0, sys.argv[1])
import test_review_round9 as T
from hr1d.gaussian import parse_log
p = Path(tempfile.mkdtemp(dir=sys.argv[2])) / "f.log"
for n in (2, 3):
    files = read = refused = wrong_read = wrong_refused = nogeo = 0
    kinds = {}
    for text, jobs in T._enumerated(n):
        files += 1
        if not any(s["tables"] for s in jobs):
            nogeo += 1; continue
        wf = [j for j, s in enumerate(jobs) if s["freq"]]
        mk = [j for j, s in enumerate(jobs) if s["tables"] or s["e"] is not None]
        k = wf[-1] if wf else mk[-1]; want = jobs[k]
        p.write_text(text)
        try: rec = parse_log(p)
        except ValueError:
            refused += 1; wrong_refused += bool(want["tables"]); continue
        read += 1
        got = (round(T._dist(rec), 6), rec["energy_hartree"], rec["mult"], rec["sigma_ext"])
        exp = (round(want["dist"], 6), want["e"], want["mult"] if want["state"] else None, want["sigma"] if want["freq"] else None)
        if not want["tables"]: wrong_read += 1; kinds["read a job without a geometry"] = kinds.get("read a job without a geometry", 0) + 1
        elif got != exp:
            wrong_read += 1
            for name, a, b in zip(("geometry", "energy", "multiplicity", "symmetry number"), got, exp):
                if a != b: kinds[name] = kinds.get(name, 0) + 1
    print(f"{n} jobs: {files} files, {nogeo} without any geometry (not counted); read {read}, refused {refused}; "
          f"records that are not the selected job's: {wrong_read}; readable files refused: {wrong_refused}")
    if kinds: print("    fields taken from another job (a record can have several):", dict(sorted(kinds.items())))
