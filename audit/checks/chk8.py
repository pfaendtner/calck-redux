"""Round 8: the counterexamples of the reviewer's seventh-round report, run as given.

    PYTHONPATH=<tree>/src python -B audit/checks/chk8.py [REAL_PSI4_LIBRARY]

Prints one block per finding.  Run it with the code of the candidate reviewed in
round 7 (commit 16a6443) and with the corrected code to see "before" and "after"
(audit/evidence/round8/chk8_before.txt and chk8_after.txt).  All records made here
are SYNTHETIC (made-up numbers in the layout of real records); the two blocks marked
"real" use the local Gaussian logs of data/g16 and a copy of the real Psi4 library of
27 December 2026 when they are there, and say so when they are not.  No
electronic-structure calculation is started: the Psi4 backend is replaced by a trap.
"""
import contextlib
import io
import json
import os
import re
import shutil
import sys
import tempfile
import warnings
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "tests"))
warnings.simplefilter("ignore")

import fake_g16  # noqa: E402
from test_review_round5 import LVL, _entry, _psi4_sources  # noqa: E402

from hr1d import psi4_backend as B  # noqa: E402
from hr1d import smiles as S  # noqa: E402
from hr1d.cli import main  # noqa: E402
from hr1d.species import Species  # noqa: E402

TMP = Path(tempfile.mkdtemp(prefix="chk8_", dir=os.environ.get("CHK8_TMP")))   # left in place
CALLS = []
fake = type(sys)("psi4")
fake.__version__ = "stub"
sys.modules["psi4"] = fake
B._setup = lambda *a, **k: CALLS.append("setup")


def _trap(*a, **k):
    CALLS.append("optimize")
    raise RuntimeError("stopped at the optimiser trap")


B._optimize = _trap


def clean(text):
    return re.sub(r"\s+", " ", str(text).replace(str(TMP), "TMP")).strip()


def read(p):
    return json.loads(Path(p).read_text())


def edit(p, **kw):
    Path(p).write_text(json.dumps({**read(p), **kw}))


def call(fn, *a, **k):
    """Outcome of a call as one line."""
    try:
        return fn(*a, **k)
    except (ValueError, RuntimeError) as e:
        return f"{type(e).__name__}: {clean(e)[:230]}"
    except Exception as e:                                   # a crash is a result here
        return f"CRASH {type(e).__name__}: {clean(e)[:160]}"


def cli(args, keep=("status:", "298.15", "next:", "wrote", "not used", "different settings")):
    CALLS.clear()
    out = io.StringIO()
    end = "exit 0"
    with contextlib.redirect_stderr(out), contextlib.redirect_stdout(out):
        try:
            main([str(a) for a in args])
        except SystemExit as e:
            end = "exit " + clean(e.code)[:260]
        except Exception as e:
            end = f"CRASH {type(e).__name__}: {clean(e)[:160]}"
    lines = [clean(x)[:260] for x in out.getvalue().splitlines() if any(k in x for k in keep)]
    return lines + [end, f"backend calls: {CALLS or 'none'}"]


def lookup(lib, smi, backend="psi4", **kw):
    r = call(S.ensure, smi, lib, backend=backend, compute=False, **{**LVL, **kw})
    if isinstance(r, str):
        return r
    p, msgs = r
    if p is None:
        return "not served: " + clean(" | ".join(msgs))[:260]
    prov = read(p.parent / S.PROVENANCE)
    return f"SERVED as {read(p).get('smiles')} with status {prov['status']}, E = {read(p)['energy_hartree']}"


def show(title, *lines):
    print(f"\n== {title}")
    for ln in lines:
        for x in (ln if isinstance(ln, list) else [ln]):
            print("   " + str(x))


# ---------------------------------------------------------------- A1
real = Path(sys.argv[1]) if len(sys.argv) > 1 else None
if real and (real / "C2H6O_89b394" / "psi4_freq.json").exists():
    lib = TMP / "real"
    shutil.copytree(real, lib)
    rx = ["--backend", "psi4", "--basis", "6-31G(d)", "--lib", lib, "-T", "298.15"]
    a = cli(["rxn", "CCO>>C=C.O", *rx])
    edit(lib / "C2H6O_89b394" / "meta.json", canonical_smiles="COC")
    b = cli(["rxn", "COC>>C=C.O", *rx])
    show("A1 (real Psi4 library, copy): meta.json of ethanol relabelled COC, index unchanged",
         "intact, rxn CCO>>C=C.O:", a, "relabelled, rxn COC>>C=C.O:", b,
         f"index: {read(lib / 'index.json')}; species.json says {read(lib / 'C2H6O_89b394' / 'species.json')['smiles']}")
else:
    show("A1 (real Psi4 library)", "not run: no library directory was given")

lib = TMP / "a1"
_, d = _entry(lib, smiles="CCO", name="ethanol")
(lib / "index.json").write_text(json.dumps({"CCO": "ethanol"}))
a = lookup(lib, "CCO")
edit(d / "meta.json", canonical_smiles="COC")
b = lookup(lib, "COC", allow_partial=True, accept_unverified=True)
edit(d / "meta.json", canonical_smiles="C")
c = lookup(lib, "C", allow_partial=True, accept_unverified=True)
show("A1 (synthetic ethanol records)", f"intact, asked as CCO: {a}", f"relabelled COC, asked as COC: {b}",
     f"relabelled C, asked as C: {c}")

# ---------------------------------------------------------------- A2
from hr1d.assign import build_species, torsion_vector  # noqa: E402
from hr1d.inertia import find_top, masses_of  # noqa: E402

sym = ["H", "O", "O", "H"]
xyz = np.array([[-0.22, 0.94, 0.0], [0.0, 0.0, 0.0], [1.48, 0.0, 0.0], [1.70, -0.2, 0.92]])
t = torsion_vector(sym, xyz, 1, 2, find_top((sym, xyz), 2, 1))
q, _ = np.linalg.qr(np.array([t] + list(np.eye(12))).T)
modes = (q[:, :6].T / np.sqrt(np.repeat(masses_of(sym), 3))[None, :])[[1, 0, 2, 3, 4, 5]]   # torsion second
th = np.arange(0.0, 361.0, 30.0)
scan = {"dihedral": [1, 2, 3, 4], "theta_deg": th.tolist(),
        "energy_hartree": (-150.0 + 0.001 * (1 - np.cos(np.radians(th)))).tolist()}
out = []
for second in (250.015, 250.016):
    sp = call(build_species, {"symbols": sym, "coords": xyz, "frequencies": [250.01, second, 700.0, 1200.0, 3500.0, 3600.0],
                              "modes": modes, "mult": 1, "energy_hartree": -150.0}, [scan])
    if isinstance(sp, str):
        out.append(f"input [250.01, {second}]: {sp}")
        continue
    back = Species.from_dict(json.loads(json.dumps(sp)))
    explicit = json.loads(json.dumps(sp))
    explicit["rotors"][0].pop("frequency")
    explicit["rotors"][0]["mode"] = 2
    out.append(f"input [250.01, {second}], torsion = mode 2 (squared overlap {sp['rotors'][0]['overlap2']}): written "
               f"{sp['frequencies'][:2]}, rotor names {sp['rotors'][0]['frequency']}; read back it removes mode "
               f"{back._assign()[0] + 1}; S(300 K) = {back.thermo(300.0)['S']:.10f}, with mode 2 named outright "
               f"{Species.from_dict(explicit).thermo(300.0)['S']:.10f}")
show("A2 (four-atom synthetic record, Python interface)", out)

lib = TMP / "a2"
_, d = _entry(lib, smiles="CCC", name="propane")
fr = read(d / "psi4_freq.json")
fr["frequencies"][:3] = [250.01, 250.015, 250.02]
fr["modes"][:3] = [fr["modes"][2], fr["modes"][0], fr["modes"][1]]          # torsions are modes 2 and 3
(d / "psi4_freq.json").write_text(json.dumps(fr))
import hashlib  # noqa: E402
for f in d.glob("psi4_scan*.json"):
    edit(f, freq_sha256=hashlib.sha256((d / "psi4_freq.json").read_bytes()).hexdigest())
r = call(S.collect, d)
if isinstance(r, str) or r[0] is None:
    show("A2 (two rotors, library)", clean(r)[:300])
else:
    sp = r[0]
    back = Species.from_dict(json.loads(json.dumps(sp)))
    show("A2 (two rotors, library; torsions are modes 2 and 3)",
         f"status {read(d / S.PROVENANCE)['status']}; written {sp['frequencies'][:3]}; rotors name "
         f"{[x['frequency'] for x in sp['rotors']]}; read back they remove modes {sorted(k + 1 for k in back._assign())}")

# ---------------------------------------------------------------- A3
src = ROOT / "data" / "g16" / "C"
if (src / "C_optfreq.log").exists():
    d = TMP / "a3" / "C"
    shutil.copytree(src, d, ignore=shutil.ignore_patterns("*.chk", "species*.json"))
    f = d / "C_optfreq.log"
    lines = f.read_bytes().splitlines(keepends=True)
    f.write_bytes(b"".join(lines[:2294] + [lines[2293].replace(b"-1077.09025028", b"-1077.09021028")] + lines[2294:]))
    r = call(S.collect, d)
    a = (r if isinstance(r, str) else "not built: " + clean(" | ".join(r[1]))[:250] if r[0] is None else
         f"BUILT, status {read(d / S.PROVENANCE)['status']}, E = {r[0]['energy_hartree']} (intact log: -1077.09025028)")
    cut = TMP / "a3" / "cut.log"
    cut.write_bytes(b"".join((src / "C_optfreq.log").read_bytes().splitlines(keepends=True)[:3737]))
    b = cli(["g16", src / "C_optfreq.log", "--energy-log", cut, "-o", TMP / "a3" / "o.json"])
    show("A3 (real C_optfreq.log, copy)", f"second SCF line after line 2294: {a}",
         "as --energy-log with its last termination line (3738) cut:", b)
else:
    show("A3 (real C_optfreq.log)", "not run: the Gaussian logs are not in this copy")

lib = TMP / "a3s"
_, d = _entry(lib, smiles="CC", name="ethane", backend="g16")
log = d / "ethane_optfreq.log"
ln = log.read_text().splitlines()
k = max(i for i, x in enumerate(ln) if "SCF Done" in x)
log.write_text("\n".join(ln[:k + 1] + [ln[k].replace("-79.000000000", "-78.999960000")] + ln[k + 1:]) + "\n")
r = call(S.collect, d)
show("A3 (synthetic frequency log, second SCF line after the final one)",
     r if isinstance(r, str) else "not built: " + clean(" | ".join(r[1]))[:250] if r[0] is None else
     f"BUILT, status {read(d / S.PROVENANCE)['status']}, E = {r[0]['energy_hartree']} (first line: -79.0)")

# ---------------------------------------------------------------- B: method recognition, symmetry number
from hr1d.gaussian import parse_log, parse_scan  # noqa: E402

out = []
for route, marker in (("#P Opt,CCSD(T)/STO-3G Opt=ModRedundant", " CCSD(T)= -1.503123D+02"),
                      ("#P B2GPPLYP/CBSB7 Opt=ModRedundant", None), ("#P B3LYP/CBSB7 Opt=ModRedundant", None)):
    lib = TMP / ("b1_" + re.sub(r"\W", "", route)[:12])
    _, d = _entry(lib, smiles="CC", name="ethane", backend="g16")
    f = d / "ethane_scan1.log"
    new = []
    for x in f.read_text().splitlines():
        new.append(x.replace("#P B3LYP/CBSB7 Opt=ModRedundant", route))
        if marker and "SCF Done" in x:
            new.append(marker)
    f.write_text("\n".join(new) + "\n")
    r = call(parse_scan, f)
    out.append(f"scan with route {route!r}" + (f" and a line {marker.strip()!r} after every SCF" if marker else "")
               + ": " + (r if isinstance(r, str) else f"read as {r['energy_kind']}, energy of point 4 = {r['energy_hartree'][3]:.6f}"))
show("B (which energy a route means)", out)

lib = TMP / "b2"
_, d = _entry(lib, smiles="CC", name="ethane", backend="g16")
log = d / "ethane_optfreq.log"
log.write_text("\n".join(" Rotational symmetry number 2.9." if "Rotational symmetry number" in x else x
                         for x in log.read_text().splitlines()) + "\n")
r = call(S.collect, d)
show("B (printed rotational symmetry number 2.9)",
     r if isinstance(r, str) else "not built: " + clean(" | ".join(r[1]))[:250] if r[0] is None else
     f"BUILT, status {read(d / S.PROVENANCE)['status']}, sigma_ext = {r[0]['sigma_ext']}")

# ---------------------------------------------------------------- B: stored record
lib = TMP / "b3"
_, d = _entry(lib)
lookup(lib, "CC")
edit(d / S.PROVENANCE, status="unverified", unverified=["bogus"])
a = lookup(lib, "CC")
ident = read(d / S.PROVENANCE)["identity"]
ident["charge"] = False
edit(d / S.PROVENANCE, identity=ident, status="verified", unverified=[])
b = lookup(lib, "CC")
c = f"recorded charge after the lookup: {read(d / S.PROVENANCE)['identity']['charge']!r}"
edit(d / "meta.json", rotors=[None])
e = lookup(lib, "CC")
show("B (stored record)", f"status set to unverified/'bogus', lookup without consent: {a}",
     f"recorded charge set to false, lookup: {b}; {c}", f"meta.json rotors = [null], lookup: {e}")

lib = TMP / "b4"
_, d = _entry(lib, smiles="CCC", name="propane")
edit(d / "meta.json", rotors=read(d / "meta.json")["rotors"][:1])
show("B (rotor taken out of meta.json, its scan left in the entry)", lookup(lib, "CCC"))

# ---------------------------------------------------------------- B: plan and execution
lib = TMP / "b5"
rx = ["rxn", "CCO>>C=C.O", "--backend", "psi4", "--basis", "6-31G(d)", "--lib", lib, "--plan"]
out = []
for step in ("0", "-30", "30"):
    r = cli([*rx, "--step", step], keep=("C-C", "CCO:", "next:"))
    out.append(f"--plan --step {step}: " + " / ".join(x for x in r if "CCO" in x or "exit" in x or "CRASH" in x or
                                                      ("next:" in x and "scan" in x))[:330])
out.append(f"library directory created by the plans: {lib.exists()}")
S.prepare("CCO", lib, backend="psi4", basis="6-31G(d)")
for extra in (["--plan"], []):
    r = cli(["rxn", "CCO>>CCO", "--backend", "g16", "--basis", "6-31G(d)", "--lib", lib, *extra])
    out.append(f"Gaussian request over an empty Psi4 entry{' (--plan)' if extra else ''}: " + " / ".join(r)[:330])
show("B (plan)", out)

out = []
for tag in ("sound", "HF frequency record", "scan without frequency record", "unknown field top"):
    lib = TMP / ("b6_" + tag.split()[0])
    _, d = _entry(lib, smiles="CCO", name="ethanol")
    (d / "psi4_scan2.json").unlink()
    if tag.startswith("HF"):
        edit(d / "psi4_freq.json", method="HF")
    elif tag.startswith("scan"):
        (d / "psi4_freq.json").unlink()
    elif tag.startswith("unknown"):
        edit(d / "meta.json", top=[1])
    r = cli(["smiles", "run", d], keep=())
    out.append(f"`hr1d smiles run` in an interrupted entry ({tag}): " + " / ".join(r)[:300])
lib = TMP / "b7"
d = S.prepare("CCO", lib, backend="psi4", **LVL)
edit(d / "meta.json", extra="unknown")
ran = []
keep_run, B.run = B.run, lambda *a, **k: ran.append("run")
r = call(S.ensure, "CCO", lib, backend="psi4", **LVL)
B.run = keep_run
out.append("automatic request, entry with only meta.json and an unknown field: backend "
           + ("CALLED" if ran else "not called") + "; "
           + (r if isinstance(r, str) else clean(" | ".join(r[1]))[:200]))
show("B (execution)", out)

# ---------------------------------------------------------------- N1
from hr1d.constants import KB_CM  # noqa: E402
from hr1d.thermo import harmonic_oscillator  # noqa: E402

out = []
for x in (1e308, float(np.finfo(float).max), 746.0, 755.0):
    h = call(harmonic_oscillator, x * KB_CM, 1.0, include_zpe=False)
    out.append(f"x = {x!r}, kT = 1 cm-1, without zero-point energy: "
               + (h if isinstance(h, str) else f"S = {h.S!r}, Cv = {h.Cv!r}, E = {h.E!r}, ln q = {h.lnq!r}"))
h = call(harmonic_oscillator, float(np.finfo(float).max), 5e-324)
out.append("largest frequency at the smallest temperature, with zero-point energy: "
           + (h if isinstance(h, str) else f"S = {h.S!r}, Cv = {h.Cv!r}, E = {h.E!r}, ln q = {h.lnq!r}"))
show("N1 (oscillator at the end of the number range)", out)
