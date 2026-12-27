"""Round 8 of the review: the reviewer's counterexamples, rebuilt here from the
description in the report (not with the reviewer's scripts), and run against one
tree.  Run it once with PYTHONPATH on the reviewed commit and once on the corrected
tree; the two outputs are in audit/evidence/round9/chk9_before.out and
chk9_after.out.

    PYTHONPATH=<tree>/src python audit/checks/chk9.py <tree> <scratch directory>

Everything synthetic here is made up in the layout of Gaussian output (N2 at
HF/STO-3G: 1.10 A in the first job, 1.15 A in the frequency job, 2350 cm-1, energy
-109.1 hartree).  The parts that need the retained Gaussian logs of the repository
are skipped when the logs are not there.  No calculation is started: the Psi4
set-up is replaced by a trap that records the call.
"""
import contextlib
import io
import json
import shutil
import sys
import tempfile
from pathlib import Path

import numpy as np

TREE, SCRATCH = Path(sys.argv[1]).resolve(), Path(sys.argv[2])
sys.path.insert(0, str(TREE / "tests"))
import fake_g16  # noqa: E402  (only its table writer)
from hr1d import gaussian as G  # noqa: E402
from hr1d import psi4_backend as B  # noqa: E402
from hr1d import smiles as S  # noqa: E402
from hr1d.cli import main  # noqa: E402
from hr1d.species import Species  # noqa: E402

sys.modules["psi4"] = type(sys)("psi4")
CALLS = []


def _trap(*a, **k):
    CALLS.append("setup")
    raise ValueError("stopped at the set-up trap")


B._setup = _trap
ROOT = Path(tempfile.mkdtemp(dir=SCRATCH))
BAR = " " + "-" * 70
END = " Normal termination of Gaussian 16 at Tue Dec  1 14:00:00 2026."


def job(dist=1.10, tables=("Standard",), freq=False, charge=0, mult=1, sigma=2, e=-109.1,
        route=None, first=True, state=True, extra=()):
    xyz = np.array([[0, 0, -dist / 2], [0, 0, dist / 2]])
    out = [" Entering Gaussian System, Link 0=g16" if first else
           " Link1:  Proceeding to internal job step number  2.", BAR,
           " " + (route or "#P HF/STO-3G " + ("Freq" if freq else "Opt")), BAR]
    if state:
        out.append(f" Charge = {charge:2d} Multiplicity = {mult}")
    out += [fake_g16._orientation(["N", "N"], xyz, kind) for kind in tables]
    out += [" Standard basis: STO-3G (5D, 7F)",
            f" SCF Done:  E({'RHF' if mult == 1 else 'UHF'}) =  {e:.9f}     A.U. after    7 cycles"]
    if freq:
        out += [" Harmonic frequencies (cm**-1), IR intensities (KM/Mole), Raman scattering",
                "                      1", "                     SGG", " Frequencies --   2350.0000",
                "  Atom  AN      X      Y      Z  ", "     1   7     0.00   0.00   0.71",
                "     2   7     0.00   0.00  -0.71", " - Thermochemistry -",
                f" Rotational symmetry number {sigma:2d}."]
    return "\n".join(out + list(extra) + [END]) + "\n"


def quiet(fn):
    with contextlib.redirect_stderr(io.StringIO()) as err, contextlib.redirect_stdout(io.StringIO()):
        try:
            return fn(), err.getvalue()
        except (Exception, SystemExit) as e:
            return f"{type(e).__name__}: {str(e)[:150]}", err.getvalue()


def clean(text):
    return str(text).replace(str(ROOT), "TMP").replace(str(TREE), "TREE")


N = [0]


def n2_case(tag, text):
    N[0] += 1
    lib = ROOT / f"n2_{N[0]}"
    d = S.prepare("N#N", lib, name="nitrogen", backend="g16", method="HF", basis="STO-3G")
    log = d / "nitrogen_optfreq.log"
    log.write_text(text)
    print(f"--- {tag}")
    rec, _ = quiet(lambda: G.parse_log(log))
    if isinstance(rec, str):
        print("  reader    :", clean(rec))
    else:
        x = np.asarray(rec["coords"], float)
        print(f"  reader    : distance {np.linalg.norm(x[0] - x[1]):.4f} A, charge {rec['charge']}, "
              f"multiplicity {rec['mult']}, E {rec['energy_hartree']}, symmetry number {rec['sigma_ext']}")
    got, _ = quiet(lambda: S.collect(d))
    if isinstance(got, str) or got[0] is None:
        print("  library   : not built:", clean(got if isinstance(got, str) else " | ".join(got[1]))[:260])
    else:
        status = json.loads((d / S.PROVENANCE).read_text())["status"]
        print(f"  library   : {status}, S(300 K) = {Species.from_dict(got[0]).thermo(300.0)['S']:.10f} "
              f"cal/mol/K; messages {got[1]}")
    out = lib / "alone.json"
    r, _ = quiet(lambda: main(["g16", str(log), "-o", str(out)]))
    if out.exists():
        sp = json.loads(out.read_text())
        print(f"  hr1d g16  : S(300 K) = {Species.from_dict(sp).thermo(300.0)['S']:.10f}, multiplicity "
              f"{sp['multiplicity']}, symmetry number {sp['sigma_ext']}")
    else:
        print("  hr1d g16  : not written:", clean(r)[:260])


print("=" * 20, "A. Gaussian job boundaries: synthetic two-job N2 file")
print("correct S(300 K) at 1.15 A: 46.0121910302; at the 1.10 A of the first job: 45.8355215664")
a = job(1.10, e=-109.0)
n2_case("first job Standard, frequency job Standard (control)", a + job(1.15, ("Standard",), True))
n2_case("first job Standard, frequency job Input", a + job(1.15, ("Input",), True))
n2_case("first job Input, frequency job Input (control)", job(1.10, ("Input",), e=-109.0) + job(1.15, ("Input",), True))
n2_case("frequency job without a geometry", a + job(1.15, (), True))
n2_case("frequency job states charge +1, doublet", a + job(1.10, freq=True, charge=1, mult=2, e=-108.6))
n2_case("frequency job states a triplet", a + job(1.10, freq=True, mult=3, e=-108.8))
n2_case("frequency job states no charge and multiplicity", a + job(1.15, freq=True, state=False))
n2_case("third job prints symmetry number 1", a + job(1.15, freq=True)
        + job(1.12, e=-109.05, extra=[" Rotational symmetry number  1."]))
n2_case("HF job, then a B3LYP frequency job", a + job(1.10, freq=True, route="#P B3LYP/STO-3G Freq"))

print("=" * 20, "A. energy override: which job's state is compared")
main_log = ROOT / "main.log"
main_log.write_text(job(1.10, charge=1, mult=2, e=-109.0) + job(1.15, freq=True, charge=1, mult=2, e=-109.3))
for s1, s2 in ((2, 2), (2, 4), (4, 2)):
    over, out = ROOT / "over.log", ROOT / f"over{s1}{s2}.json"
    over.write_text(job(1.10, charge=1, mult=s1, e=-109.4, route="#P HF/STO-3G SP")
                    + job(1.15, charge=1, mult=s2, e=-109.5, route="#P HF/STO-3G SP"))
    r, _ = quiet(lambda: main(["g16", str(main_log), "--energy-log", str(over), "-o", str(out)]))
    print(f"  override jobs state multiplicity {s1} then {s2} (energy from the second); frequency log "
          f"is a doublet: " + (f"written, E = {json.loads(out.read_text())['energy_hartree']}"
                               if out.exists() else "refused: " + clean(r)[-150:]))

REAL = TREE / "data" / "g16" / "C"
print("=" * 20, "A. the retained two-job log data/g16/C/C_optfreq.log (private copies, edited)")
if not (REAL / "C_optfreq.log").exists():
    print("  skipped: the Gaussian log files are not in this tree")
else:
    src = (REAL / "C_optfreq.log").read_text().splitlines(True)
    assert "Multiplicity = 2" in src[112] and "Multiplicity = 2" in src[2032]
    for k, tag in enumerate(("intact", "line 2033: multiplicity 4", "line 2033: charge 1, multiplicity 1",
                             "line 2033 removed", "both geometry tables of the frequency job removed",
                             "intact again")):
        lines = list(src)
        if "multiplicity 4" in tag:
            lines[2032] = lines[2032].replace("Multiplicity = 2", "Multiplicity = 4")
        elif "charge 1" in tag:
            lines[2032] = lines[2032].replace("0 Multiplicity = 2", "1 Multiplicity = 1")
        elif "removed" in tag and "2033" in tag:
            lines[2032] = ""
        elif "geometry" in tag:
            for n in (2203, 2149):
                assert "orientation:" in lines[n] and "------" in lines[n + 18]
                del lines[n:n + 19]
        d = ROOT / f"C_{k}"
        shutil.copytree(REAL, d, ignore=shutil.ignore_patterns("*.chk", "species*.json"))
        (d / "C_optfreq.log").write_text("".join(lines))
        rec, _ = quiet(lambda: G.parse_log(d / "C_optfreq.log"))
        got, _ = quiet(lambda: S.collect(d))
        read = clean(rec)[-170:] if isinstance(rec, str) else \
            f"charge {rec['charge']}, multiplicity {rec['mult']}, E {rec['energy_hartree']}"
        if isinstance(got, str) or got[0] is None:
            built = "not built: " + clean(got if isinstance(got, str) else " | ".join(got[1]))[-170:]
        else:
            same = (d / "species.json").read_bytes() == (REAL / "species.json").read_bytes()
            built = (json.loads((d / S.PROVENANCE).read_text())["status"]
                     + ("; species.json identical to the stored one" if same else "; species.json DIFFERS"))
        print(f"  {tag}\n      reader : {read}\n      library: {built}")
    for s1, s2 in ((2, 2), (2, 4), (4, 2)):
        lines = list(src)
        for i, m in ((112, s1), (2032, s2)):
            lines[i] = lines[i].replace("Multiplicity = 2", f"Multiplicity = {m}")
        over, out = ROOT / "real_over.log", ROOT / f"real_over{s1}{s2}.json"
        over.write_text("".join(lines))
        r, _ = quiet(lambda: main(["g16", str(REAL / "C_optfreq.log"), "--energy-log", str(over), "-o", str(out)]))
        print(f"  as override, lines 113 and 2033 state multiplicity {s1} and {s2}: "
              + ("written" if out.exists() else "refused: " + clean(r)[-140:]))

print("=" * 20, "B. malformed metadata: a list as rotor label")
for backend in ("psi4", "g16"):
    lib = ROOT / ("label_" + backend)
    d = S.prepare("CCN", lib, backend=backend)
    (lib / "index.json").write_text(json.dumps({"CCN": d.name}))
    m = json.loads((d / "meta.json").read_text())
    m["rotors"][0]["label"] = []
    (d / "meta.json").write_text(json.dumps(m))
    for action, fn in (("plan", lambda: S.plan("CCN", lib, backend=backend)[-1]),
                       ("ensure", lambda: S.ensure("CCN", lib, backend=backend)),
                       ("collect", lambda: S.collect(d)), ("smiles run", lambda: main(["smiles", "run", str(d)])),
                       ("backend", lambda: B.run(d))):
        CALLS.clear()
        r, _ = quiet(fn)
        print(f"  {backend:4s} {action:10s} set-up calls {len(CALLS)}: {clean(r)[:150]}")

print("=" * 20, "B. a new Psi4 calculation in an entry without a scan step")
for tag in ("missing", "null", "30 (control)"):
    lib = ROOT / ("step_" + tag.split()[0])
    d = S.prepare("CCN", lib, backend="psi4")
    (lib / "index.json").write_text(json.dumps({"CCN": d.name}))
    m = json.loads((d / "meta.json").read_text())
    if tag == "missing":
        m.pop("step_deg")
    elif tag == "null":
        m["step_deg"] = None
    (d / "meta.json").write_text(json.dumps(m))
    for action, fn in (("plan", lambda: S.plan("CCN", lib, backend="psi4")[-1]),
                       ("ensure", lambda: S.ensure("CCN", lib, backend="psi4")),
                       ("smiles run", lambda: main(["smiles", "run", str(d)])), ("backend", lambda: B.run(d))):
        CALLS.clear()
        r, _ = quiet(fn)
        print(f"  step_deg {tag:12s} {action:10s} set-up calls {len(CALLS)}: {clean(r)[:140]}")

print("=" * 20, "B. MP2 routes: energy kind and level")
for route in ("#p opt,mp2=full/cc-pVDZ", "#p Freq UMP2(FC)/6-31G(d,p)", "#p MP2=(Full,Direct)/cc-pVDZ",
              "#P MP2/cc-pVDZ", "#P HF/STO-3G", "#p CCSD(T)/STO-3G"):
    k, _ = quiet(lambda: G.energy_kind(route, [" E2 = -0.3D+00 EUMP2 = -0.793D+02"] if "mp2" in route.lower() else []))
    print(f"  {route:32s} kind {str(k)[:40]:40s} level {G.route_level(route)}")

print("=" * 20, "B. EUMP2 markers with other spacing")
for route in ("#P MP2/cc-pVDZ", "#P HF/STO-3G"):
    for text in (" EUMP2 = -1.204D+02", " EUMP2= -1.204D+02", " EUMP2  = -1.204D+02",
                 " EUMP2 = -1.204D+02\n EUMP2= -1.205D+02"):
        ln = text.splitlines()
        r, _ = quiet(lambda: (G.energy_kind(route, ln), G._energies(ln, G.energy_kind(route, ln))))
        print(f"  {route:16s} {text!r:42s} {str(r)[:110]}")

print("=" * 20, "B. a reaction with one species that cannot be used")
B._setup = lambda *a, **k: (CALLS.append("setup"), (_ for _ in ()).throw(ValueError("set-up trap")))[1]
lib = ROOT / "reaction"
d = S.prepare("CCO", lib, backend="psi4")
(lib / "index.json").write_text(json.dumps({"CCO": d.name}))
m = json.loads((d / "meta.json").read_text())
(d / "meta.json").write_text(json.dumps({**m, "extra": "unsupported"}))
for rxn in ("CCO>>CCO", "CCO>>C=C.O"):
    CALLS.clear()
    r, err = quiet(lambda: main(["rxn", rxn, "--lib", str(lib), "--backend", "psi4"]))
    dirs = sorted(p.name for p in lib.iterdir() if p.is_dir())
    print(f"  hr1d rxn {rxn}: set-up calls {len(CALLS)}; directories in the library: {dirs}")
    for line in err.splitlines():
        if "next:" in line or "reaction:" in line:
            print("     ", clean(line)[:210])

print("=" * 20, "B. library index: a directory the index does not list")
lib = ROOT / "index"
d = S.prepare("CCN", lib, backend="psi4")
m = json.loads((d / "meta.json").read_text())
for tag, entry in (("index lists nothing", {}), ("index lists the directory under an equivalent SMILES", {"NCC": d.name}),
                   ("index lists the directory under another molecule", {"CCO": d.name})):
    (lib / "index.json").write_text(json.dumps(entry))
    r, _ = quiet(lambda: S._identity_problems(d, m)[0])
    print(f"  {tag}: {clean(r)[:170] or 'no problem'}")
print("backend set-up calls in the whole run that were not expected: see the counts above")
