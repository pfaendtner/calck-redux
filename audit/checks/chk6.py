"""Round 6: the reviewer's fifth-round counterexamples, repeated independently.

usage: python audit/checks/chk6.py [tree]

``tree`` is the source tree to test (default: this checkout); a copy of commit
8bbe6cd (version 0.3.0) gives the behaviour before the corrections.  The
Gaussian cases need the local logs in data/g16/ of this checkout (not in the
repository) and are reported as "not run" without them.  Nothing here starts an
electronic-structure calculation: the Psi4 backend is replaced by a function
that raises.  All records other than the Gaussian logs are synthetic (the
fixtures of tests/test_review_round5.py); their numbers are not results.
"""
import hashlib
import json
import math
import shutil
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parents[2]
TREE = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else HERE
sys.path[:0] = [str(TREE / "src"), str(TREE / "tests"), str(TREE / "audit" / "checks")]

import numpy as np                                    # noqa: E402
import hr1d                                           # noqa: E402
from hr1d import psi4_backend, smiles as L            # noqa: E402
from hr1d.constants import KB_CM, R_CAL               # noqa: E402
from hr1d.gaussian import parse_scan                  # noqa: E402
from hr1d.species import Rotor, Species               # noqa: E402
from hr1d.thermo import harmonic_oscillator           # noqa: E402
import test_review_round5 as T5                       # noqa: E402

assert Path(hr1d.__file__).resolve().is_relative_to(TREE), hr1d.__file__


def _blocked(*a, **k):
    raise AssertionError("an electronic-structure calculation was started")


psi4_backend.run = _blocked
TMP = Path(tempfile.mkdtemp(prefix="chk6_"))


def read(p):
    return json.loads(Path(p).read_text())


def edit(p, **kw):
    Path(p).write_text(json.dumps({**read(p), **kw}))


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def status(d):
    p = d / "species.provenance.json"
    return read(p)["status"] if p.exists() else "no record"


def show(tag, fn):
    try:
        print(f"{tag}: {fn()}")
    except Exception as e:                            # the refusal is the result
        print(f"{tag}: {type(e).__name__}: {' '.join(str(e).split())[:230]}")


def entry(tag, **kw):
    return T5._entry(TMP / tag, **kw)


def collected(d, **kw):
    sp, msgs = L.collect(d, **kw)
    return f"{'built' if sp else 'not built'}, status {status(d) if sp else '-'}; " + \
        " | ".join(" ".join(str(m).split())[:150] for m in msgs[:3])


def ensured(root, smiles="CC", **kw):
    q, msgs = L.ensure(smiles, root, **{"backend": "psi4", "compute": False, **kw})
    if q is None:
        return "not available; " + " | ".join(str(m)[:150] for m in msgs[:2])
    sp = Species.from_json(q)
    return (f"returned, status {status(q.parent)}, {len(sp.rotors)} rotor(s), removed "
            f"{sp._replaced}, S(300) {sp.thermo(300.0)['S']:.6f}; "
            + " | ".join(" ".join(str(m).split())[:150] for m in msgs[:3]))


print(f"# tree {TREE}  hr1d {hr1d.__version__}")

# ---------------------------------------------------------------- A  Gaussian scans
print("\n## A. Gaussian scan: measured angles and termination (reviewer's Sect. 3, case A)")
src = HERE / "data" / "g16" / "C"
if not (src / "C_scan1.log").exists():
    print("not run: data/g16/C/C_scan1.log is not present")
else:
    d = TMP / "gauss" / "C"
    shutil.copytree(src, d, ignore=shutil.ignore_patterns("*.chk"))
    f = d / "C_scan1.log"
    lines = f.read_bytes().splitlines(keepends=True)
    marks = [i for i, ln in enumerate(lines) if b"-- Stationary point found" in ln]
    assert len(marks) == 13
    i, j, k = marks[:3]
    cases = [("original", lines),
             ("30 deg block in place of the 60 deg block", lines[:j + 1] + lines[i + 1:j + 1] + lines[k + 1:]),
             ("cut after the last stationary point", lines[:marks[-1] + 1])]
    for label, data in cases:
        f.write_bytes(b"".join(data))
        z = parse_scan(f)
        sp, msgs = L.collect(d)
        S = Species.from_dict(sp).thermo(298.15)["S"] if sp else None
        print(f"{label}: {len(z['theta_deg'])} points, largest measured deviation "
              f"{z['max_angle_deviation_deg']:.6f} deg, normal terminations {z['normal_termination']}"
              f" -> {'status ' + status(d) if sp else 'not built'}"
              + (f", S(298.15) {S:.6f}" if sp else "; " + " | ".join(str(m)[:200] for m in msgs[-2:])))
        if label == "original":
            print("   species.json identical to data/g16/C/species.json:",
                  (d / "species.json").read_bytes() == (src / "species.json").read_bytes())
    print("largest measured deviation in the stored Gaussian scans:")
    for p in sorted((HERE / "data" / "g16").glob("*/*_scan*.log")):
        z = parse_scan(p)
        print(f"   {p.name}: {z['max_angle_deviation_deg']:.6f} deg, {len(z['theta_deg'])} points, "
              f"step {z['step_deg']:g}")

# ---------------------------------------------------------------- B  missing mode vectors
print("\n## B. Frequency record without normal modes (case B)")
S, d = entry("ref")
show("reference (modes present): collect", lambda: collected(d))
show("reference: reuse", lambda: ensured(TMP / "ref"))
S, d = entry("nomodes")
fr = read(d / "psi4_freq.json"); fr.pop("modes")
(d / "psi4_freq.json").write_text(json.dumps(fr))
edit(d / "psi4_scan1.json", freq_sha256=sha(d / "psi4_freq.json"))
show("no modes: collect", lambda: collected(d))
show("no modes: reuse", lambda: ensured(TMP / "nomodes"))
show("no modes: collect, strict=False", lambda: collected(d, strict=False))
show("no modes: reuse with allow_partial", lambda: ensured(TMP / "nomodes", allow_partial=True))

# ---------------------------------------------------------------- C  record that contradicts itself
print("\n## C. Unverified record with its reasons removed (case C)")
S, d = entry("reasons", legacy=True)
show("legacy records, accepted", lambda: ensured(TMP / "reasons", accept_unverified=True))
edit(d / "species.provenance.json", unverified=[])
show("reasons list emptied, no consent", lambda: ensured(TMP / "reasons"))

# ---------------------------------------------------------------- L  other library cases
print("\n## L. Other library cases (reviewer's table, L1-L8)")
S, d = entry("nanstep")
edit(d / "psi4_scan1.json", step_deg=float("nan"), theta_deg=[0, 10, 20],
     energy_hartree=read(d / "psi4_scan1.json")["energy_hartree"][:3])
show("L1 scan with NaN step and three points", lambda: ensured(TMP / "nanstep"))
S, d = entry("nanenergy")
edit(d / "psi4_freq.json", energy_hartree=float("nan"))
edit(d / "psi4_scan1.json", freq_sha256=sha(d / "psi4_freq.json"))
show("L5 NaN electronic energy in the frequency record", lambda: collected(d))
show("   energy written to species.json",
     lambda: read(d / "species.json")["energy_hartree"] if (d / "species.json").exists() else "no file")
S, d = entry("backend")
edit(d / "meta.json", backend="other")
show("L3 unknown backend name in meta.json", lambda: collected(d))
S, d = entry("mixed")
show("L3 verified entry", lambda: ensured(TMP / "mixed"))
(d / "ethane_optfreq.log").write_text("stub")
show("L3 a Gaussian log added afterwards: reuse", lambda: ensured(TMP / "mixed"))
S, d = entry("arrival")
keep = (d / "psi4_scan1.json").read_bytes(); (d / "psi4_scan1.json").unlink()
show("L2 scan missing: partial", lambda: ensured(TMP / "arrival", allow_partial=True))
(d / "psi4_scan1.json").write_bytes(keep)
show("L2 scan supplied afterwards: reuse", lambda: ensured(TMP / "arrival", allow_partial=True))
S, d = entry("digest")
L.collect(d)
edit(d / "species.provenance.json", sources={"psi4_freq.json": "", "psi4_scan1.json": ""})
(d / "psi4_freq.json").unlink(); (d / "psi4_scan1.json").unlink()
show("L8 empty digests, sources absent", lambda: ensured(TMP / "digest"))

# ---------------------------------------------------------------- M  mode index
print("\n## M. Explicit mode index in a file with an imaginary frequency")


def ts_file(mode):
    return Species.from_dict(dict(
        symbols=["C", "C"], coords=[[0, 0, 0], [1.5, 0, 0]], frequencies=[-400.0, 100.0, 200.0],
        rotors=[dict(axis=[1, 2], a=[0.5, -0.5], b=[0.0, 0.0], inertia=3.0, mode=mode)]))


for m in (1, 2, 3):
    show(f"frequencies [-400, 100, 200], mode={m}",
         lambda: (lambda s: f"removes {s.frequencies[s._replaced[0]]} cm-1")(ts_file(m)))

# ---------------------------------------------------------------- N  harmonic oscillator
print("\n## N. Harmonic oscillator at extreme x = h c nu / kT")
print("reference, independent of the code tested, from the expansion that converges fastest:")
print("  x < 0.05:  S/R = 1 - ln x + x^2/24 - x^4/960 + x^6/60480,  Cv/R = 1 - x^2/12 + x^4/240 - x^6/6048")
print("  x >= 0.05: S/R = sum_n e^(-n x) (x + 1/n),  Cv/R = x^2 sum_n n e^(-n x)  (summed with math.fsum)")
print("  (the closed form with 1 - e^-x formed directly loses digits at large x and is not used)")


def ho_reference(x):
    if x < 0.05:
        return (1 - math.log(x) + x ** 2 / 24 - x ** 4 / 960 + x ** 6 / 60480,
                1 - x ** 2 / 12 + x ** 4 / 240 - x ** 6 / 6048)
    e = math.exp(-x)
    terms = range(1, int(45 / x) + 2)
    return (math.fsum(e ** n * (x + 1.0 / n) for n in terms),
            x * x * math.fsum(n * e ** n for n in terms))


for x in (1e-300, 1e-200, 1e-17, 1e-12, 1e-6, 1e-3, 0.3, 1.0, 30.0, 355.0, 400.0, 499.0, 500.0, 720.0, 800.0):
    s_ref, c_ref = ho_reference(x)
    line = f"x={x:g}: reference S {R_CAL * s_ref:.12g} Cv {R_CAL * c_ref:.12g}"
    try:
        h = harmonic_oscillator(x * KB_CM * 298.15, 298.15)
        rel = [abs(a - b) / b if b else abs(a - b) for a, b in ((h.S, R_CAL * s_ref), (h.Cv, R_CAL * c_ref))]
        line += f" | hr1d S {h.S:.12g} Cv {h.Cv:.12g} | relative difference S {rel[0]:.1e} Cv {rel[1]:.1e}"
    except Exception as e:
        line += f" | hr1d {type(e).__name__}: {str(e)[:80]}"
    print(line)
for label, fn in (("frequency True", lambda: harmonic_oscillator(True, 300.0).S),
                  ("temperature True", lambda: harmonic_oscillator(100.0, True).S),
                  ("scale_S True", lambda: harmonic_oscillator(100.0, 300.0, scale_S=True).S)):
    show("Boolean " + label, fn)

# ---------------------------------------------------------------- F  gate
print("\n## F. Two-pass gate: a digest that is not a SHA-256 value")
import f1_compare                                     # noqa: E402
state = {"files": {"species_C.json": "x"},
         **{T: {"dH": 1.0, "dG": 1.0, "lnk_f": 1.0, "lnk_r": 1.0} for T in f1_compare.TEMPERATURES}}
show("files digest 'x' in all three states", lambda: f1_compare.compare(state, [state, state], [0, 0]) or "PASS")
