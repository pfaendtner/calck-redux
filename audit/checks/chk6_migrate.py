"""Round 6: what the same input does in different versions (for the migration note).

usage: python audit/checks/chk6_migrate.py <tree>

Run on a copy of commit 41b1f09 (0.2.0, the public release before the review
corrections), of 8bbe6cd (0.3.0) and on this checkout.  Every case prints its
result or the error it raises.  Library records are synthetic (the fixtures of
this checkout's tests); no calculation is started.
"""
import json
import sys
import tempfile
import warnings
from pathlib import Path

HERE = Path(__file__).resolve().parents[2]
TREE = Path(sys.argv[1]).resolve()
sys.path[:0] = [str(TREE / "src"), str(HERE / "tests")]
warnings.simplefilter("ignore")

import numpy as np                                    # noqa: E402
import hr1d                                           # noqa: E402
from hr1d import FourierPotential, fit_fourier        # noqa: E402
from hr1d.reaction import Reaction                    # noqa: E402
from hr1d.species import Rotor, Species               # noqa: E402
from hr1d.thermo import harmonic_oscillator           # noqa: E402

assert Path(hr1d.__file__).resolve().is_relative_to(TREE), hr1d.__file__
print(f"# tree {TREE.name}  hr1d {hr1d.__version__}")


def probe(tag, fn):
    try:
        v = fn()
        print(f"{tag}: {v:.6f}" if isinstance(v, float) else f"{tag}: {v}")
    except Exception as e:
        print(f"{tag}: {type(e).__name__}: {' '.join(str(e).split())[:150]}")


def atom(**kw):
    return Species.from_dict(dict(symbols=["He"], coords=[[0, 0, 0]], frequencies=[], **kw))


def two(freqs, rotors):
    return Species.from_dict(dict(symbols=["C", "C"], coords=[[0, 0, 0], [1.5, 0, 0]],
                                  frequencies=freqs, rotors=rotors))


def rot(**kw):
    return dict(axis=[1, 2], a=[0.2, -0.2], b=[0.0, 0.0], inertia=5.0, **kw)


a = atom(energy=0.0)
print("\n## species and reaction input")
probe("1 reaction, one species without electronic energy: dG", lambda: Reaction([a], [atom()]).thermo(300)["dG"])
probe("2 'pressure': 200000 in a species file is read as", lambda: getattr(atom(pressure=200000), "pressure", "not an attribute"))
probe("2 reaction between species of 1 and 2 bar: dG", lambda: Reaction([a], [atom(pressure=200000, energy=0.0)]).thermo(300)["dG"])
probe("3 harmonic_oscillator(scale_zpe=0): E", lambda: harmonic_oscillator(100, 300, scale_zpe=0.0).E)
probe("3 Reaction(imaginary_frequency=0), tunnelling off: dG", lambda: Reaction([a], [a], imaginary_frequency=0.0).thermo(300)["dG"])
probe("4 Fourier fit, 60 deg grid, 3 cosine/sine pairs", lambda: "fitted, a = " + str(np.round(fit_fourier(np.arange(0, 361, 60), np.zeros(7), 3).a, 6).tolist()))
probe("5 rotor frequency 2.0, list [1.0] (unmatched): S", lambda: two([1.0], [rot(frequency=2.0)]).thermo(300)["S"])
probe("5 two rotors with frequency 1.0, list [1.0] (one mode used twice): S", lambda: two([1.0], [rot(frequency=1.0), rot(frequency=1.0)]).thermo(300)["S"])
probe("5 rotor frequency 1.049, list [1.0] (approximate): S", lambda: two([1.0], [rot(frequency=1.049)]).thermo(300)["S"])
probe("5 rotor frequency 1.0, list [1.0] (exact, for comparison): S", lambda: two([1.0], [rot(frequency=1.0)]).thermo(300)["S"])
probe("5 no rotor frequency (additive rotor): S", lambda: two([1.0], [rot()]).thermo(300)["S"])
probe("5 rotor frequency 100.02, list [100.0, 100.04] (two modes equally near): S",
      lambda: two([100.0, 100.04], [rot(frequency=100.02)]).thermo(300)["S"])
t = np.arange(0, 361, 30)
for unit, fac in (("kcal/mol", 1.0), ("kJ/mol", 4.184)):
    probe(f"6 coefficients in {unit}, barrier 0.2 kcal/mol, free_rotor_below=0.25: q(298.15)",
          lambda: Rotor(axis=(1, 2), potential=FourierPotential.cosine(0.1 * fac, 1, unit), inertia=5.0,
                        free_rotor_below=0.25).prepare(None, None, 301).thermo(298.15).q)
    probe(f"6 scan arrays with 'unit': '{unit}', barrier 0.1 kcal/mol: q(298.15)",
          lambda: two([], [dict(axis=[1, 2], theta_deg=t.tolist(), unit=unit, inertia=5, free_rotor_below=0.25,
                                energy=(0.05 * fac * (1 - np.cos(np.radians(t)))).tolist())]).rotors[0].thermo(298.15).q)
probe("8 frequencies [-400, 100, 200], rotor 'mode': 2 removes (cm-1)",
      lambda: (lambda s: s.frequencies[s._replaced[0]])(two([-400.0, 100.0, 200.0], [rot(mode=2)])))
probe("9 harmonic_oscillator(True, 300): S", lambda: harmonic_oscillator(True, 300.0).S)
probe("9 harmonic_oscillator(100, True): S", lambda: harmonic_oscillator(100.0, True).S)
probe("9 Reaction(path_degeneracy=True)", lambda: Reaction([a], [a], path_degeneracy=True).path_degeneracy)

print("\n## library (hr1d smiles / hr1d rxn), synthetic records")
try:
    import test_review_round5 as T5
    import test_review_round6 as T6
    from hr1d import psi4_backend, smiles as L

    def blocked(*a, **k):
        raise AssertionError("an electronic-structure calculation was started")
    psi4_backend.run = blocked
    TMP = Path(tempfile.mkdtemp(prefix="chk6m_"))

    def look(root, backend="psi4", **kw):
        try:
            q, msgs = L.ensure("CC", root, backend=backend, **{**T5.LVL, **kw})
        except TypeError:           # keyword not known to this version
            q, msgs = L.ensure("CC", root, backend=backend, **T5.LVL)
        p = Path(q).parent / "species.provenance.json" if q else None
        st = json.loads(p.read_text()).get("status", "no status") if p and p.exists() else "no record"
        if q is None:
            return "not available: " + " | ".join(" ".join(str(m).split())[:110] for m in msgs[:2])
        sp = Species.from_json(q)
        return f"returned ({st}), {len(sp.rotors)} rotor(s), S(300) {sp.thermo(300.0)['S']:.6f}, {len(msgs)} message(s)"

    def entry(tag, **kw):
        return T5._entry(TMP / tag, **kw)[1]

    d = entry("plain")
    probe("L1 complete Psi4 records: first lookup", lambda: look(TMP / "plain"))
    probe("L1 second lookup", lambda: look(TMP / "plain"))
    d = entry("legacy", legacy=True)
    probe("L2 Psi4 records that do not name their level (as 0.2.0 wrote them)", lambda: look(TMP / "legacy"))
    probe("L2 the same with accept_unverified", lambda: look(TMP / "legacy", accept_unverified=True))
    d = entry("bare")
    L.collect(d)
    for f in ("species.provenance.json", "psi4_freq.json", "psi4_scan1.json"):
        (d / f).unlink(missing_ok=True)
    probe("L3 species.json alone (no record, no source records)", lambda: look(TMP / "bare"))
    d = entry("nomodes")
    fr = json.loads((d / "psi4_freq.json").read_text()); fr.pop("modes")
    (d / "psi4_freq.json").write_text(json.dumps(fr)); T6._rebind(d)
    probe("L4 frequency record without normal modes", lambda: look(TMP / "nomodes"))
    probe("L4 the same with allow_partial", lambda: look(TMP / "nomodes", allow_partial=True))
    d = entry("noscan")
    (d / "psi4_scan1.json").unlink()
    probe("L5 rotor scan missing", lambda: look(TMP / "noscan"))
    probe("L5 the same with allow_partial, first lookup", lambda: look(TMP / "noscan", allow_partial=True))
    probe("L5 second lookup without allow_partial", lambda: look(TMP / "noscan"))
    S6, d = T6._g16_entry(TMP / "g16ok")
    probe("L6 Gaussian scan on the requested grid", lambda: look(TMP / "g16ok", backend="g16"))
    S6, d = T6._g16_entry(TMP / "g16dup", angles=[0.0, 30.0, 30.0] + T6.GRID[3:])
    probe("L6 Gaussian scan with the 30 deg geometry repeated at 60 deg", lambda: look(TMP / "g16dup", backend="g16"))
    S6, d = T6._g16_entry(TMP / "g16cut", footer=False)
    probe("L6 Gaussian scan without normal termination", lambda: look(TMP / "g16cut", backend="g16"))
except Exception as e:
    print(f"library cases not run on this tree: {type(e).__name__}: {str(e)[:160]}")
