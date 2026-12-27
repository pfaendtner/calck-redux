"""Round 7: the reviewer's sixth-round counterexamples, repeated independently.

usage: python audit/checks/chk7.py [tree]

``tree`` is the source tree to test (default: this checkout).  A copy of the
0.4.0 candidate as the reviewer examined it (the tree of
audit/evidence/round6/end_state.txt) gives the behaviour before the corrections
of this round.  The helpers of the tests are always taken from THIS checkout, so
that the same controls run against either tree.

Every control prints what the code under test did with one damaged or unusual
input: the verdict (built and with which status, or refused and why) and, where
the reviewer gave one, the number that shows the consequence.  A control is a
probe, not a gate: an exception is printed as the outcome.

The Gaussian cases marked REAL need the local logs in data/g16/ of this checkout
(not in the repository) and print "not run" without them.  Everything else is
SYNTHETIC (fixtures of tests/test_review_round5.py and tests/fake_g16.py); those
numbers are not results.  Nothing here starts an electronic-structure
calculation: the Psi4 backend is replaced by a function that raises.
"""
import contextlib
import io
import warnings
import json
import shutil
import sys
import tempfile
from decimal import Decimal, getcontext
from pathlib import Path

HERE = Path(__file__).resolve().parents[2]
TREE = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else HERE
sys.path[:0] = [str(TREE / "src"), str(HERE / "tests")]

import numpy as np                                    # noqa: E402
import hr1d                                           # noqa: E402
from hr1d import psi4_backend, smiles as L            # noqa: E402
from hr1d.constants import KB_CM, KCAL_TO_CM, R_CAL   # noqa: E402
from hr1d.species import Rotor, Species               # noqa: E402
from hr1d.thermo import harmonic_oscillator           # noqa: E402
import test_review_round5 as T5                       # noqa: E402
import test_review_round6 as T6                       # noqa: E402

assert Path(hr1d.__file__).resolve().is_relative_to(TREE), hr1d.__file__
STARTED = []


def _blocked(*a, **k):
    STARTED.append(a)
    raise AssertionError("an electronic-structure calculation was started")


REAL_RUN = psi4_backend.run
psi4_backend.run = _blocked
TMP = Path(tempfile.mkdtemp(prefix="chk7_"))
LVL = dict(method="B3LYP", basis="CBSB7")


def read(p):
    return json.loads(Path(p).read_text())


def edit(p, **kw):
    Path(p).write_text(json.dumps({**read(p), **kw}))


def lines(p):
    return Path(p).read_text().splitlines()


def put(p, ln):
    Path(p).write_text("\n".join(ln) + "\n")


def rebind(d):
    for q in d.glob("psi4_scan*.json"):
        edit(q, freq_sha256=T5._sha(d / "psi4_freq.json"))


def S300(sp, T=300.0):
    return Species.from_dict(sp).thermo(T)["S"]


def verdict(d, T=300.0, **kw):
    """Collect <d> and say what came of it."""
    try:
        sp, msgs = L.collect(d, **kw)
    except Exception as e:                            # the outcome of the probe
        return f"raised {type(e).__name__}: {str(e)[:200]}"
    if sp is None:
        why = [m for m in msgs if "not used" in m or "cannot be verified" in m] or msgs
        return "REFUSED: " + (why[0][:330] if why else "(no message)")
    st = read(d / L.PROVENANCE)["status"]
    rot = "; ".join(f"rotor {r['label']} I={r['inertia']} replaces {r.get('frequency')}" for r in sp["rotors"])
    return f"BUILT, status {st}, S({T:g}) = {S300(sp, T):.6f} cal/mol/K" + (f" [{rot}]" if rot else "")


def lookup(root, smiles="CC", backend="psi4", **kw):
    try:
        p, msgs = L.ensure(smiles, root, **{"backend": backend, "compute": False, **LVL, **kw})
    except Exception as e:
        return f"raised {type(e).__name__}: {str(e)[:150]}"
    if p is None:
        return "NOT AVAILABLE: " + (msgs[0][:170] if msgs else "")
    sp, prov = read(p), read(p.parent / L.PROVENANCE)
    rot = "; ".join(f"I={r['inertia']}" for r in sp["rotors"])
    return (f"SERVED, status {prov['status']}, S(300) = {S300(sp):.6f} [{rot}]; "
            f"{len(msgs)} message(s)" + (": " + msgs[0][:110] if msgs else ""))


def show(tag, fn):
    try:
        out = fn()
    except Exception as e:
        out = f"raised {type(e).__name__}: {str(e)[:170]}"
    # temporary directories are named after the machine and the run: left out
    for root in (str(TMP.resolve()), str(TMP)):
        out = out.replace(root + "/", "").replace(root, "")
    print(f"  {tag:<58s} {out}")


def head(title):
    print("\n" + title)


def marks(ln):
    return [i for i, x in enumerate(ln) if "-- Stationary point found" in x]


warnings.simplefilter("ignore")      # a NaN shows in the table below; the warning names local paths
print(f"tree: {'this checkout' if TREE == HERE else TREE.name}; hr1d {hr1d.__version__}; "
      f"record schema {L.PROVENANCE_SCHEMA}")

# ---------------------------------------------------------------- 1 Gaussian scans
head("1. Gaussian scans: energy and geometry of a point (report Sect. 2)")
REAL = HERE / "data" / "g16" / "C"
if (REAL / "C_scan1.log").exists():
    d = TMP / "real" / "C"
    shutil.copytree(REAL, d, ignore=shutil.ignore_patterns("*.chk", "species*.json"))
    show("REAL C, logs as they are (S at 298.15 K)", lambda: verdict(d, 298.15))
    f = d / "C_scan1.log"
    raw = f.read_bytes().splitlines(keepends=True)
    assert b"SCF Done" in raw[11290]
    f.write_bytes(b"".join(raw[:11290] + raw[11291:]))
    for q in d.glob("species*.json"):
        q.unlink()
    show("REAL C, line 11291 (final SCF of point 4) removed", lambda: verdict(d, 298.15))
else:
    print("  REAL cases: not run (data/g16/C/C_scan1.log is not present)")


def g16(tag, **kw):
    return T6._g16_entry(TMP / tag, **kw)[1]


d = g16("g_ok")
show("synthetic ethane, as written", lambda: verdict(d))


def cut_scf(point):
    dd = g16(f"g_cut{point}")
    ln = lines(dd / "ethane_scan1.log")
    m = marks(ln)[point]
    k = max(i for i in range(m) if "SCF Done" in ln[i])
    put(dd / "ethane_scan1.log", ln[:k] + ln[k + 1:])
    return verdict(dd)


show("final SCF line of point 5 removed", lambda: cut_scf(4))


def second_scf(point):
    """A second, different SCF energy printed after the final geometry of one point."""
    dd = g16(f"g_twice{point}")
    ln = lines(dd / "ethane_scan1.log")
    m = marks(ln)[point]
    k = max(i for i in range(m) if "SCF Done" in ln[i])
    e = float(ln[k].split("=")[1].split()[0])
    extra = ln[k].replace(ln[k].split("=")[1].split()[0], f"{e - 0.01:.9f}")
    put(dd / "ethane_scan1.log", ln[:k + 1] + [extra] + ln[k + 1:])
    return verdict(dd)


show("second, different SCF line after the final geometry of point 5", lambda: second_scf(4))


def geometry(change):
    dd = g16("g_" + change.replace(" ", "_"))
    meta = read(dd / "meta.json")
    other = next(k for k in range(1, 9) if k not in set(meta["rotors"][0]["dihedral"]))
    ln = lines(dd / "ethane_scan1.log")
    geo = max(i for i in range(marks(ln)[6]) if "orientation:" in ln[i])
    row = geo + 4 + other
    p = ln[row].split()
    if change == "row removed":
        ln = ln[:row] + ln[row + 1:]
    elif change == "NaN outside dihedral":
        ln[row] = ln[row].replace(p[3], "NaN".rjust(len(p[3])), 1)
    elif change == "element changed":
        ln[row] = f" {int(p[0]):6d} {9:10d} {0:11d}     " + "".join(f"{float(v):11.6f} " for v in p[3:])
    put(dd / "ethane_scan1.log", ln)
    return verdict(dd)


for c in ("row removed", "NaN outside dihedral", "element changed"):
    show(f"point 7 geometry: {c}", lambda c=c: geometry(c))


def no_state():
    dd = g16("g_nostate")
    for n in ("ethane_optfreq.log", "ethane_scan1.log"):
        put(dd / n, [x for x in lines(dd / n) if "Multiplicity" not in x])
    return verdict(dd)


show("charge/multiplicity lines removed from both logs", no_state)
show("no termination line, text 'No Normal termination was found'",
     lambda: verdict(T6._g16_entry(TMP / "g_phrase", footer=False,
                                   extra_lines=[" No Normal termination was found in this job."])[1]))


def direct(cut):
    from hr1d.cli import main
    dd = g16("g_direct" + str(cut))
    log, out = dd / "ethane_optfreq.log", dd / "direct.json"
    if cut:
        put(log, lines(log)[:-1])
    buf = io.StringIO()
    try:
        with contextlib.redirect_stdout(buf), contextlib.redirect_stderr(buf):
            main(["g16", str(log), "--scan", str(dd / "ethane_scan1.log"), "--sigma", "3", "-o", str(out)])
    except SystemExit as e:
        return f"exit {str(e.code)[:120]!r}; species written: {out.exists()}"
    warned = "terminat" in buf.getvalue().lower()
    return f"species written: {out.exists()}; termination mentioned: {warned}"


show("`hr1d g16`, logs as written", lambda: direct(False))
show("`hr1d g16`, last termination of Opt+Freq removed", lambda: direct(True))
show("seven steps of 360/7 deg (Gaussian prints 51.4286)",
     lambda: verdict(T5._entry(TMP / "seven", backend="g16", step=360 / 7)[1]))


def undefined(backend):
    if backend == "psi4":
        dd = T5._entry(TMP / "undef_psi4")[1]
        rec = read(dd / "psi4_scan1.json")
        a, b = [k - 1 for k in rec["dihedral"][:2]]
        rec["coords"][-1][a] = list(rec["coords"][-1][b])
        (dd / "psi4_scan1.json").write_text(json.dumps(rec))
    else:
        dd = g16("undef_g16")
        a, b = read(dd / "meta.json")["rotors"][0]["dihedral"][:2]
        ln = lines(dd / "ethane_scan1.log")
        geo = max(i for i in range(marks(ln)[-1]) if "orientation:" in ln[i])
        ln[geo + 4 + a] = ln[geo + 4 + a][:34] + ln[geo + 4 + b][34:]
        put(dd / "ethane_scan1.log", ln)
    return verdict(dd)


from hr1d.inertia import dihedral                     # noqa: E402
show("dihedral() with an outer atom on its axis atom",
     lambda: repr(dihedral([[0, 0, 0], [0, 0, 0], [0, 0, 1.5], [1, 0, 2]], 0, 1, 2, 3)))
show("last point, outer atom on its axis atom (Psi4 record)", lambda: undefined("psi4"))
show("last point, outer atom on its axis atom (Gaussian log)", lambda: undefined("g16"))

# ---------------------------------------------------------------- 2 mode assignment
head("2. Mode assignment: a duplicate frequency and an equally good other one (report Sect. 3)")


def householder_tie(d, freqs3=(300.0, 300.0, 494.0)):
    """The reviewer's construction (verification/round6/boundary.py), written out
    again: an orthonormal set of modes whose first three members each have squared
    overlap 1/3 with the torsion, by a Householder reflection."""
    from hr1d.assign import torsion_vector
    from hr1d.inertia import find_top, masses_of
    meta, fr = read(d / "meta.json"), read(d / "psi4_freq.json")
    sym, xyz = meta["symbols"], np.array(fr["coords"], float)
    w = np.sqrt(masses_of(sym))[:, None]
    _, b, c, _ = [k - 1 for k in meta["rotors"][0]["dihedral"]]
    v = torsion_vector(sym, xyz, b, c, find_top((sym, xyz), c, b))
    rigid = ([(np.broadcast_to(u, xyz.shape) * w).ravel() for u in np.eye(3)]
             + [(np.cross(u, xyz) * w).ravel() for u in np.eye(3)])
    q = np.linalg.qr(np.stack([v, *rigid, *np.eye(len(v))]).T)[0]
    B = q[:, [0, *range(7, len(v))]].T
    u = np.eye(3)[0] - np.ones(3) / np.sqrt(3)
    B[:3] = (np.eye(3) - 2 * np.outer(u, u) / (u @ u)) @ B[:3]
    f = list(fr["frequencies"])
    f[:3] = freqs3
    fr.update(frequencies=f, modes=(B / np.repeat(w, 3)).tolist())
    (d / "psi4_freq.json").write_text(json.dumps(fr))
    rebind(d)
    return (B @ v)[:3] ** 2


d = T5._entry(TMP / "tie")[1]
ov = householder_tie(d)
print(f"  squared overlaps of the three modes with the torsion: {ov.round(12).tolist()} at 300, 300, 494 cm-1")
show("automatic assignment", lambda: verdict(d))
show("automatic, rotor left harmonic on request", lambda: verdict(d, strict=False))
for m in (1, 3):
    def by_hand(m=m):
        dd = T5._entry(TMP / f"tie_m{m}")[1]
        meta = read(dd / "meta.json")
        meta["rotors"][0]["mode"] = m
        (dd / "meta.json").write_text(json.dumps(meta))
        householder_tie(dd)
        return verdict(dd) + "  ||  with --accept-unverified: " + verdict(dd, accept_unverified=True)
    show(f"mode {m} given by hand", by_hand)
d = T5._entry(TMP / "tie_same")[1]
householder_tie(d, (300.0, 300.0, 300.0))
show("the same with 300, 300, 300 cm-1 (no ambiguity)", lambda: verdict(d))


def exhaustive():
    import itertools
    from hr1d.assign import OVERLAP_TIE_TOL
    try:
        from hr1d.assign import choose_modes
    except ImportError:
        return "not run: this tree has no assign.choose_modes (the decision is not a function of its own)"
    rng = np.random.default_rng(7)                    # rng-ok: random small test matrices compared with enumeration; not data
    wrong = n_open = 0
    for case in range(2000):
        n = int(rng.integers(1, 4))                   # rng-ok: test matrix size
        m = int(rng.integers(n, 7))                   # rng-ok: test matrix size
        ov = np.array([0.0, 0.1, 0.25, 1 / 3, 0.5])[rng.integers(0, 5, (n, m))]   # rng-ok: overlaps from a few levels so that ties occur
        fr = rng.choice([300.0, 300.0, 494.0, 512.5, 801.0], m)                   # rng-ok: frequencies with duplicates
        best, sets = -1.0, []
        for cols in itertools.permutations(range(m), n):
            c = sum(ov[i, k] for i, k in enumerate(cols))
            sets.append((c, tuple(sorted(fr[list(cols)]))))
            best = max(best, c)
        ref = len({s for c, s in sets if c >= best - OVERLAP_TIE_TOL}) > 1
        got = choose_modes(ov, fr, {})[2]
        wrong += got != ref
        n_open += ref
    return f"2000 random small problems against enumeration: {wrong} disagreements ({n_open} ambiguous)"


show("decision against exhaustive enumeration", exhaustive)

# ---------------------------------------------------------------- 3 library
head("3. Library: cached lookup and fresh collection (report Sect. 4)")


def fresh(d, **kw):
    f = TMP / ("fresh_" + d.parent.name + "_" + d.name)
    if f.exists():
        shutil.rmtree(f)
    shutil.copytree(d, f, ignore=shutil.ignore_patterns("species*.json"))
    return verdict(f, **kw)


root = TMP / "top"
d = T5._entry(root)[1]
show("entry as built: lookup", lambda: lookup(root))
meta = read(d / "meta.json")
meta["rotors"][0]["top"] = [2, 6]
(d / "meta.json").write_text(json.dumps(meta))
show('"top": [2, 6] added to the rotor in meta.json: lookup', lambda: lookup(root))
show("    the same records, fresh collection", lambda: fresh(d))

root = TMP / "relabel"
d = T5._entry(root)[1]
meta = read(d / "meta.json")
meta["rotors"][0]["mode"] = 1
(d / "meta.json").write_text(json.dumps(meta))
fr = read(d / "psi4_freq.json")
fr.pop("modes")
(d / "psi4_freq.json").write_text(json.dumps(fr))
rebind(d)
show("mode by hand, no normal modes: lookup without consent", lambda: lookup(root))
show("    with --accept-unverified", lambda: lookup(root, accept_unverified=True))
if (d / L.PROVENANCE).exists():
    edit(d / L.PROVENANCE, status="verified", unverified=[])
    show("    record edited to status verified, reasons emptied: lookup", lambda: lookup(root))
    show("    the same records, fresh collection", lambda: fresh(d))

root = TMP / "warning"
d = T5._entry(root)[1]
e = read(d / "psi4_scan1.json")["energy_hartree"]
e[4] -= 0.005
edit(d / "psi4_scan1.json", energy_hartree=e)


def warned():
    p, msgs = L.ensure("CC", root, backend="psi4", compute=False, **LVL)
    return f"{sum('BELOW' in m for m in msgs)} lower-conformer warning(s) in {len(msgs)} message(s)"


show("scan with a lower conformer: lookup", warned)
if (d / L.PROVENANCE).exists():
    edit(d / L.PROVENANCE, warnings=[])
    show("    warning deleted from the record: lookup", warned)

# ---------------------------------------------------------------- 4 types
head("4. Types, completeness and requests (report Sect. 5)")


def record(change):
    dd = T5._entry(TMP / ("rec_" + change.split()[0] + change.split()[-1]))[1]
    fr = read(dd / "psi4_freq.json")
    if change == "sigma_ext 2.9":
        fr["sigma_ext"] = 2.9
    elif change == "one frequency of 18":
        fr["frequencies"], fr["modes"] = fr["frequencies"][:1], fr["modes"][:1]
    elif change == "text coordinate":
        fr["coords"][0][0] = str(fr["coords"][0][0])
    (dd / "psi4_freq.json").write_text(json.dumps(fr))
    sc = read(dd / "psi4_scan1.json")
    if change == "text coordinate":
        sc["coords"][0] = fr["coords"]
    sc["freq_sha256"] = T5._sha(dd / "psi4_freq.json")
    (dd / "psi4_scan1.json").write_text(json.dumps(sc))
    return verdict(dd)


show("synthetic ethane (Psi4 records), as written", lambda: verdict(T5._entry(TMP / "rec_ok")[1]))
for c in ("sigma_ext 2.9", "one frequency of 18", "text coordinate"):
    show(f"frequency record: {c}", lambda c=c: record(c))


def true_coordinate():
    from hr1d.assign import build_species
    x = [[True, 1.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 1.5], [1.0, 0.0, 2.0]]
    sp = build_species(dict(symbols=["H", "O", "O", "H"], coords=x, modes=None, mult=1, energy_hartree=-151.0,
                            frequencies=[400.0, 900.0, 1300.0, 1400.0, 3600.0, 3700.0]))
    return f"built; first atom at {sp['coords'][0]}"


show("build_species with True as a coordinate", true_coordinate)


def boolean_inertia():
    th = np.arange(0.0, 361.0, 30.0)
    r = Rotor(axis=(1, 2), sigma=3, scan=(th, 1.5 * (1 - np.cos(3 * np.radians(th)))), inertia=True)
    xyz = [[0.0, 0.0, 0.765], [0.0, 0.0, -0.765], [1.02, 0.0, 1.16], [-0.51, 0.883, 1.16],
           [-0.51, -0.883, 1.16], [-1.02, 0.0, -1.16], [0.51, -0.883, -1.16], [0.51, 0.883, -1.16]]
    return f"q(300) = {r.prepare(['C', 'C'] + ['H'] * 6, xyz).thermo(300.0).q:.6f}"


show("Rotor(..., inertia=True).prepare(...).thermo(300)", boolean_inertia)
root = TMP / "nanstep"
T5._entry(root)
show("stored entry (30 deg); lookup asking for step NaN", lambda: lookup(root, step=float("nan")))
root = TMP / "atuo"
d = T5._entry(root)[1]


def scaled(scale):
    sp, msgs = L.collect(d, scale=scale)
    return f"built with scale factors {sp['scale'] or 'none'}"


show('collect with scale "auto" (B3LYP/CBSB7)', lambda: scaled("auto"))
show('collect with scale "atuo"', lambda: scaled("atuo"))


def run_in_g16():
    from hr1d.cli import main
    dd = L.prepare("CC", TMP / "runlib", backend="g16", **LVL)
    seen = []
    psi4_backend.run = lambda *a, **k: seen.append(a)
    try:
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
            main(["smiles", "run", str(dd)])
    except SystemExit as e:
        return f"exit {str(e.code)[:110]!r}; backend called: {bool(seen)}"
    finally:
        psi4_backend.run = _blocked
    return f"backend called: {bool(seen)}"


show("`hr1d smiles run` in an entry prepared for Gaussian", run_in_g16)

# ---------------------------------------------------------------- 5 oscillator
head("5. Harmonic oscillator at its limits (report Sect. 5; kT = 1 cm-1, no zero-point energy)")
getcontext().prec = 420


def exact(x):
    x = Decimal(x)
    e = (-x).exp()
    return ((x * e / (1 - e)) - (1 - e).ln(), x * x * e / (1 - e) ** 2, x * e / (1 - e), -(1 - e).ln())


T = 1.0 / KB_CM
kT = KB_CM * T
print("  x          quantity  returned                 420-digit reference      ")
for x in ("1e-312", "50", "710", "746", "1e155"):
    try:
        h = harmonic_oscillator(float(x), T, include_zpe=False)
        if float(x) < 1e6:
            s, c, e, lnq = exact(Decimal(float(x) / kT))
            ref = (float(Decimal(R_CAL) * s), float(Decimal(R_CAL) * c),
                   float(e * Decimal(kT) / Decimal(KCAL_TO_CM)), float(lnq))
        else:
            ref = (0.0, 0.0, 0.0, 0.0)                # far below the smallest float
        for name, got, want in zip(("S", "Cv", "E_thermal", "ln q"), (h.S, h.Cv, h.E, h.lnq), ref):
            flag = "" if (got == want or (want and abs(got - want) <= max(5e-13 * abs(want), 2e-323))) else "   <-- differs"
            print(f"  {x:<10s} {name:<9s} {got!r:<24s} {want!r:<24s}{flag}")
    except Exception as err:
        print(f"  {x:<10s} raised {type(err).__name__}: {err}")

print(f"\nelectronic-structure calculations started by this script: {len(STARTED)}")
