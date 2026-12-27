"""Round 9 of the review: the reviewer's counterexamples, rebuilt here from the
description in the report (not with the reviewer's scripts), and run against one
tree.  Run it once on the reviewed commit and once on the corrected tree; the two
outputs are in audit/evidence/round10/chk10_before.out and chk10_after.out.

    PYTHONPATH=<tree>/src python audit/checks/chk10.py <tests directory of the corrected tree> <scratch directory> [<directory with the retained Gaussian logs of C>]

Everything synthetic here is made up in the layout of Gaussian output (N2 at
HF/STO-3G: 1.10 A in the optimisation, 1.15 A in the frequency job; ethane and the
species of CCO >> C=C + O with made-up records).  The parts that need the retained
Gaussian log of C are skipped when it is not given.  No calculation is started: the
Psi4 backend is replaced by a function that records the call.
"""
import contextlib
import io
import json
import shutil
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, sys.argv[1])
import test_review_round10 as T  # noqa: E402  (builders of synthetic files only)
from test_review_round5 import LVL, _entry  # noqa: E402
from hr1d import gaussian as G  # noqa: E402
from hr1d import psi4_backend as B  # noqa: E402
from hr1d import smiles as S  # noqa: E402
from hr1d.cli import main  # noqa: E402
from hr1d.species import Species  # noqa: E402

ROOT = Path(tempfile.mkdtemp(dir=sys.argv[2]))
REAL = Path(sys.argv[3]) if len(sys.argv) > 3 else None
STARTED = []
B.run = lambda d, **k: STARTED.append(Path(d).name)
N = [0]


def clean(x):
    return str(x).replace(str(ROOT), "TMP").replace("\n", " ")[:230]


def s300(sp):
    return f"{Species.from_dict(sp).thermo(300.0)['S']:.10f}"


def show(tag, d, log, smiles=None):
    print(f"--- {tag}")
    try:
        r = G.parse_log(log)
        x = r["coords"]
        print(f"  reader  : job {r['job']} of {r['n_jobs']}; first two atoms {((x[0] - x[1]) ** 2).sum() ** 0.5:.4f} A "
              f"apart; charge {r['charge']}, multiplicity {r['mult']}; E {r['energy_hartree']}; frequency job "
              f"ended normally: {r['frequencies_ended_normally']}")
    except ValueError as e:
        print("  reader  : refused:", clean(str(e).split(".log: ")[-1]))
    for name in ("species.json", S.PROVENANCE):
        (d / name).unlink(missing_ok=True)
    try:
        sp, msgs = S.collect(d)
        if sp is None:
            print("  library : not built:", clean(" | ".join(msgs)).split(".log: ")[-1])
        else:
            prov = json.loads((d / S.PROVENANCE).read_text())
            gone = [round(f, 2) for f in prov.get("frequencies_removed", [])] if isinstance(prov, dict) else ""
            print(f"  library : {prov['status']}, S(300 K) = {s300(sp)} cal/mol/K" + (f", modes removed {gone}" if gone else ""))
    except ValueError as e:
        print("  library : refused:", clean(str(e).split(".log: ")[-1]))


def n2(tag, text):
    N[0] += 1
    S_, d, log = T.n2(ROOT / f"n{N[0]}", text)
    show(tag, d, log)


def rxn(lib, order, backend="psi4", more=()):
    STARTED.clear()
    out = io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(out):
        try:
            main(["rxn", order, "--lib", str(lib), "--backend", backend, "--method", "B3LYP", "--basis", "CBSB7",
                  "-T", "300", *more])
            code = "completed"
        except SystemExit as e:
            code = "stopped" if e.code not in (0, None) else "completed"
    text = out.getvalue()
    row = [ln.split() for ln in text.splitlines() if ln.strip().startswith("300.00")]
    return (f"{order}: {code}; calculations started {STARTED}; "
            + (f"dH(300 K) = {row[0][1]} kcal/mol (made-up records)" if row else "no result")
            + ("; said: no calculation is started for any species" if "no calculation is started for any" in text else "")
            + ("; said: taken on its build record" if "taken on its build record" in text else ""))


E = -109.1
print("=" * 20, "A1. Which geometry of the frequency job (N2; correct: 1.15 A, S(300 K) 46.0121910302)")
n2("Input 1.15, Standard 1.15, energy (control)", T.PAIR)
n2("Input 1.22, Standard 1.22, Input 1.15, energy (no energy between the two structures)",
   T.FIRST + T.fjob((("Input", 1.22), ("Standard", 1.22), ("Input", 1.15), E)))
n2("Input 1.22, Standard 1.22, energy, Input 1.15, energy (control: an energy between)",
   T.FIRST + T.fjob((("Input", 1.22), ("Standard", 1.22), -109.0, ("Input", 1.15), E)))
n2("Input 1.15 and Standard 1.22 in one evaluation (two structures)",
   T.FIRST + T.fjob((("Input", 1.15), ("Standard", 1.22), E)))

print("=" * 20, "A2. A calculation appended without a boundary")
freq = T.fjob()
cut = freq[:-len(T.END) - 1]
n2("frequency job without its termination line, then another route section, state, geometry, energy, termination",
   T.FIRST + cut + T.SP_BARE)
n2("the same with the new run marked", T.FIRST + cut + T.SP)
n2("the unfinished pair alone (control)", T.FIRST + cut)
n2("frequency job states nothing; the appended calculation states a triplet",
   T.FIRST + T.fjob(state=False)[:-len(T.END) - 1] + T.SP_BARE.replace("Multiplicity = 1", "Multiplicity = 3"))

print("=" * 20, "A3. Three jobs chained with Geom=AllCheck")
for states in ((3, 3, 1), (3, 1, 1), (3, None, 1), (1, None, 1), (1, 1, None)):
    text = ""
    for k, m in enumerate(states):
        kw = dict(state=m is not None, mult=m or 1, label="UHF" if m == 3 else "RHF")
        text += (T.job(1.15, e=E, **kw) if k == 0 else
                 T.job(1.15, e=E, first=False, route=T.CHAIN.format(T.HF).replace("Freq", "SP"), **kw) if k == 1
                 else T.fjob(**kw))
    n2(f"multiplicities {states}", text)

print("=" * 20, "A4. Rows of the normal-mode displacements exchanged")
for fmt in ("ordinary", "high precision"):
    S_, d, log = T._ethane(ROOT / f"eth_{fmt[:3]}", fmt)
    show(f"ethane, {fmt} print, intact (control)", d, log)
    ln = log.read_text().splitlines()
    a, n = T._blocks(ln, fmt != "ordinary")[0]
    T._swap(ln, a, n, *((3, 6) if fmt != "ordinary" else (1, 2)))
    log.write_text("\n".join(ln) + "\n")
    show(f"ethane, {fmt} print, rows of atoms 2 (C) and 3 (H) exchanged" + (" (x rows)" if fmt != "ordinary" else ""), d, log)

if REAL is not None and (REAL / "C_optfreq.log").exists():
    print("=" * 20, "A2 and A4 on the retained log of C (B3LYP/CBSB7, Gaussian 16)")
    d = ROOT / "C"
    shutil.copytree(REAL, d)
    log = d / "C_optfreq.log"
    intact = log.read_text(errors="replace").splitlines()
    show("intact (control)", d, log)
    ln = list(intact)
    a, n = T._blocks(ln, False)[0]
    print(f"  (rows exchanged: {ln[a].split()[:2]} and {ln[a + 1].split()[:2]}, lines {a + 1} and {a + 2})")
    T._swap(ln, a, n, 0, 1)
    log.write_text("\n".join(ln) + "\n")
    show("rows of atoms 1 (Cl) and 2 (C) of the first block exchanged", d, log)
    ends = [k for k, x in enumerate(intact) if x.startswith(" Normal termination of Gaussian")]
    geo = max(k for k, x in enumerate(intact) if "Standard orientation:" in x)
    stop = next(k for k in range(geo + 5, len(intact)) if intact[k].strip().startswith("-----"))
    more = [T.BAR, " #P UB3LYP/6-311G(2d,d,p) SP", T.BAR, next(x for x in intact if "Multiplicity =" in x),
            *intact[geo:stop + 1], [x for x in intact if "SCF Done:" in x][-1], intact[ends[-1]]]
    log.write_text("\n".join(intact[:ends[-1]] + more) + "\n")
    show("last termination line cut; route, state, geometry, energy and termination appended", d, log)
    log.write_text("\n".join(intact[:ends[-1]]) + "\n")
    show("last termination line cut, nothing appended (control)", d, log)
else:
    print("=" * 20, "(the retained log of C was not given: that part is skipped)")

print("=" * 20, "B. Long route sections")
n2("Freq=Numer on the ninth line of the route", T.fjob(route=T._long_route("Freq=Numer"), first=True))
n2("Geom=AllCheck on the ninth line; the job states a triplet after a singlet optimisation",
   T.FIRST + T.fjob(route=T._long_route("Geom=AllCheck"), mult=3, label="UHF"))

print("=" * 20, "B. A stored species without its source records, in a reaction (Psi4 records, made up)")
for gone in ("nothing (control)", "psi4_freq.json", "every record", "psi4_scan1.json"):
    lib = ROOT / ("p_" + gone.split()[0].replace(".", "_"))
    S_, dirs = T._psi4_library(lib)
    for f in sorted(dirs["ethanol"].glob("psi4_*.json")):
        if gone == "every record" or f.name == gone:
            f.unlink()
    try:
        ok = S.ensure("CCO", lib, backend="psi4", compute=False, **LVL)[0] is not None
    except ValueError:
        ok = False
    print(f"--- ethanol without: {gone}\n  lookup  : {'served' if ok else 'not served'}")
    for order in ("CCO>>C=C.O", "C=C.O>>CCO"):
        print("  rxn     :", rxn(lib, order))
lib = ROOT / "orphan"
S_, dirs = T._psi4_library(lib)
(dirs["ethanol"] / "psi4_freq.json").unlink()
(dirs["ethanol"] / "species.json").unlink()
print("--- ethanol with scans and build record but neither frequency record nor species (must stay refused)")
print("  rxn     :", rxn(lib, "CCO>>C=C.O"))

print("=" * 20, "B. What is prepared when a Gaussian output of one species cannot be read")
lib = ROOT / "g"
d = S.prepare("CCO", lib, backend="g16")
(d / f"{d.name}_optfreq.log").write_text("incomplete output")
print("  rxn     :", rxn(lib, "O.C=C>>CCO", "g16"))
print("  directories in the library afterwards:", sorted(p.name for p in lib.iterdir() if p.is_dir()))
