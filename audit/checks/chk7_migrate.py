"""Round 7: further cases for the migration table (supplements chk6_migrate.py).

usage: python audit/checks/chk7_migrate.py <tree>

Run on copies of commit 41b1f09 (0.2.0), of 8bbe6cd (0.3.0), of the 0.4.0
candidate the reviewer examined in its sixth round, and on this checkout.
Every case prints its result or the error it raises.  The cases are the ones
the reviewer's sixth round asked to be added or corrected; the wording of the
table in audit/response_round6.md follows this output.  Library records are
synthetic (the fixtures of this checkout's tests); no calculation is started.
"""
import json
import re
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
from hr1d import FourierPotential                     # noqa: E402
from hr1d.species import Rotor, Species               # noqa: E402
from hr1d.thermo import harmonic_oscillator           # noqa: E402

assert Path(hr1d.__file__).resolve().is_relative_to(TREE), hr1d.__file__
print(f"# hr1d {hr1d.__version__}")


def probe(tag, fn):
    try:
        v = fn()
        out = f"{tag}: {v:.6f}" if isinstance(v, float) else f"{tag}: {v}"
    except Exception as e:
        out = f"{tag}: {type(e).__name__}: {' '.join(str(e).split())[:260]}"
    print(re.sub(r"/\S*chk7m_\w+", "<tmp>", out))       # temporary directory names are not part of the result


def two(freqs, rotors=(), **kw):
    return Species.from_dict(dict(symbols=["C", "C"], coords=[[0, 0, 0], [1.5, 0, 0]],
                                  frequencies=freqs, rotors=list(rotors), **kw))


def rot(**kw):
    return dict(axis=[1, 2], a=[0.2, -0.2], b=[0.0, 0.0], inertia=5.0, **kw)


def used(s):
    """The frequencies that enter the vibrational sum, as far as this version exposes them."""
    return [float(x) for x in np.asarray(s.frequencies, float)]


print("\n## entries of a species frequency list (Species.from_dict)")
for name, val in (("text 'abc'", "abc"), ("+inf", float("inf")), ("zero", 0.0), ("NaN", float("nan")),
                  ("True", True)):
    probe(f"A frequencies [100.0, {name}]: list kept, S(300)",
          lambda: (lambda s: f"{used(s)}, S {s.thermo(300)['S']:.6f}")(two([100.0, val])))
print("\n## the oscillator function (hr1d.thermo.harmonic_oscillator), a separate interface")
probe("B harmonic_oscillator(True, 300): S", lambda: harmonic_oscillator(True, 300.0).S)
probe("B harmonic_oscillator(100, 300, include_zpe=1): E", lambda: harmonic_oscillator(100.0, 300.0, include_zpe=1).E)
probe("B harmonic_oscillator(100, 300, include_zpe=True): E", lambda: harmonic_oscillator(100.0, 300.0, include_zpe=True).E)
probe("B harmonic_oscillator(100, 300, include_zpe=False): ln q (repr)",
      lambda: repr(float(harmonic_oscillator(100.0, 300.0, include_zpe=False).lnq)))

print("\n## rotor frequency that is not in the list")
ho = lambda nu: harmonic_oscillator(nu, 300.0).S                                    # noqa: E731
s_all = lambda f: two(f).thermo(300)["S"]                                           # noqa: E731
for req, lst in ((100.02, [100.0, 200.0]), (100.02, [100.0, 100.04]), (150.0, [100.0, 200.0])):
    def case(req=req, lst=lst):
        s = two(lst, [rot(frequency=req)]).thermo(300)["S"]
        base = s_all(lst) + two([], [rot()]).thermo(300)["S"] - two([]).thermo(300)["S"]
        d = base - s
        hits = [f"listed {x}" for x in lst if abs(d - ho(x)) < 5e-7]
        if abs(d - ho(req)) < 5e-7:
            hits.append(f"requested {req}")
        return f"S {s:.6f}; the oscillator entropy removed equals that of: {', '.join(hits) or 'none of them'}"
    probe(f"C rotor frequency {req}, list {lst}", case)

print("\n## a rotor changed in Python after its levels were computed")


def mutate():
    r = Rotor(axis=(1, 2), potential=FourierPotential.cosine(1.0, 3), inertia=5.0)
    r.prepare(None, None, 301)
    q1 = r.thermo(300.0).q
    r.inertia = 10.0
    q2 = r.thermo(300.0).q
    f = Rotor(axis=(1, 2), potential=FourierPotential.cosine(1.0, 3), inertia=10.0).prepare(None, None, 301)
    return f"q(I=5) {q1:.6f}; after setting I=10 on the same object {q2:.6f}; a new rotor with I=10 {f.thermo(300.0).q:.6f}"


probe("D", mutate)
probe("D Rotor(inertia=True): q(300)",
      lambda: Rotor(axis=(1, 2), potential=FourierPotential.cosine(1.0, 3), inertia=True).prepare(None, None, 301).thermo(300.0).q)

print("\n## Species values")
probe("E sigma_ext 2.9: stored value and S(300)", lambda: (lambda s: f"{s.sigma_ext!r}, S {s.thermo(300)['S']:.6f}")(two([100.0], sigma_ext=2.9)))
probe("E sigma_ext 2: stored value and S(300)", lambda: (lambda s: f"{s.sigma_ext!r}, S {s.thermo(300)['S']:.6f}")(two([100.0], sigma_ext=2)))
probe("E coordinate given as the text '1.5'", lambda: "accepted, x = " + repr(float(Species.from_dict(dict(
    symbols=["C", "C"], coords=[[0, 0, 0], ["1.5", 0, 0]], frequencies=[100.0])).coords[1][0])))
probe("E coordinate given as True", lambda: "accepted, x = " + repr(float(Species.from_dict(dict(
    symbols=["C", "C"], coords=[[0, 0, 0], [True, 0, 0]], frequencies=[100.0])).coords[1][0])))

print("\n## library (hr1d smiles / hr1d rxn), synthetic records")
try:
    import test_review_round5 as T5
    import test_review_round6 as T6
    from hr1d import psi4_backend, smiles as L

    calls = []
    real_run = psi4_backend.run

    class NoPsi4:
        """Stands in for the psi4 module: any use of it is reported, nothing is computed."""
        def __getattr__(self, name):
            raise RuntimeError("Psi4 would be called here (psi4." + name + ")")
    psi4_backend.run = lambda *a, **k: calls.append(a) or (_ for _ in ()).throw(RuntimeError("a calculation would start here"))
    TMP = Path(tempfile.mkdtemp(prefix="chk7m_"))

    def look(root, backend="psi4", **kw):
        try:
            q, msgs = L.ensure("CC", root, backend=backend, **{**T5.LVL, **kw})
        except TypeError as e:
            if "unexpected keyword" not in str(e):
                raise
            q, msgs = L.ensure("CC", root, backend=backend, **T5.LVL)
        if q is None:
            return "not available: " + " | ".join(" ".join(str(m).split())[:200] for m in msgs[:2])
        p = Path(q).parent / "species.provenance.json"
        st = json.loads(p.read_text()).get("status", "no status") if p.exists() else "no record"
        sp = Species.from_json(q)
        return f"returned ({st}), S(300) {sp.thermo(300.0)['S']:.6f}, {len(msgs)} message(s)"

    def meta(d, fn):
        m = json.loads((d / "meta.json").read_text()); fn(m)
        (d / "meta.json").write_text(json.dumps(m, indent=1))

    d = T5._entry(TMP / "top")[1]
    probe("F complete entry, first lookup", lambda: look(TMP / "top"))
    meta(d, lambda m: m["rotors"][0].update(top=[2, 6]))
    probe("F then 'top': [2, 6] added to the rotor in meta.json, lookup", lambda: look(TMP / "top"))
    d = T5._entry(TMP / "field")[1]
    meta(d, lambda m: m.update(comment_of_mine="x"))
    probe("F an unknown field in meta.json", lambda: look(TMP / "field"))
    d = T5._entry(TMP / "sig")[1]
    meta(d, lambda m: m.update(sigma_ext=2.9))
    probe("F 'sigma_ext': 2.9 in meta.json", lambda: look(TMP / "sig"))
    d = T5._entry(TMP / "scale")[1]
    probe("F scale='atuo' (a misspelling) in Python", lambda: look(TMP / "scale", scale="atuo"))
    d = T5._entry(TMP / "half")[1]
    (d / "psi4_scan1.json").unlink()
    n0 = len(calls)
    probe("G Psi4 entry with its frequency record and no scan (an interrupted run), compute allowed",
          lambda: look(TMP / "half", compute=True))
    print(f"G   calls of the Psi4 backend during that lookup: {len(calls) - n0}")
    S6, d = T6._g16_entry(TMP / "g16")
    sys.modules["psi4"] = NoPsi4()
    probe("H the Psi4 backend's own run() on a Gaussian entry (psi4 replaced by a stand-in)", lambda: real_run(d) or "returned")
except Exception as e:
    print(f"library cases not run on this tree: {type(e).__name__}: {str(e)[:200]}")
