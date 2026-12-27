"""Extract, from the local Psi4 output of the six re-optimised transition-state points
(qm/runs/TS*_reoptTS@*/output.dat, not in the repository), the evidence for where the one
Hessian sits in the run and what its lowest modes are.  Reads only; prints to stdout.
usage: python -B audit/checks/ts_reopt_extract.py > audit/evidence/ts_reopt_start_hessian.txt"""
import pathlib, re, sys
ROOT = pathlib.Path(__file__).resolve().parents[2]
RUNS = ["TSA_b3lyp_cbsb7_reoptTS@30", "TSA_b3lyp_cbsb7_reoptTS@60", "TSA_b3lyp_cbsb7_reoptTS@90",
        "TSB2_b3lyp_cbsb7_reoptTS@90", "TSB2_b3lyp_cbsb7_reoptTS@180", "TSB2_b3lyp_cbsb7_reoptTS@270"]
for run in RUNS:
    f = ROOT / "qm" / "runs" / run / "output.dat"
    if not f.exists():
        sys.exit(f"missing {f.relative_to(ROOT)}: these files are local only; nothing extracted")
    L = f.read_text(errors="replace").splitlines()
    hess = [i for i, l in enumerate(L) if "==> Harmonic Vibrational Analysis <==" in l]
    conv = [i for i, l in enumerate(L) if "==> Convergence Check <==" in l]
    done = [i for i, l in enumerate(L) if "Final optimized geometry and variables" in l]
    print(f"##### {run}: {len(L)} lines")
    print(f"harmonic analyses: {len(hess)} at line(s) {[i + 1 for i in hess]}")
    print(f"optimiser convergence checks: {len(conv)} at line(s) {[i + 1 for i in conv]}")
    print(f"'Final optimized geometry' at line(s) {[i + 1 for i in done]}")
    if len(hess) != 1:
        sys.exit("expected exactly one harmonic analysis")
    print("-> the Hessian", "precedes every optimisation step" if conv and hess[0] < conv[0] else "does NOT precede the steps")
    h = hess[0]
    for l in L[h:h + 60]:
        if "post-proj low-frequency mode" in l and "(V)" in l:
            print(l.rstrip())
    first = next(i for i in range(h, len(L)) if L[i].lstrip().startswith("Vibration"))
    for l in L[first:first + 12 + 40]:
        if not l.strip():
            break
        print(l.rstrip())
    for c in conv:
        for l in L[c:c + 14]:
            if re.match(r"\s+\d+\s+-?\d+\.\d+", l) or "Step    Total Energy" in l:
                print(l.rstrip()[:110])
    print()
