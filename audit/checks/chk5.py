"""Round 5: this work's own versions of the reviewer's fourth-round numerical
counterexamples, and a dump of the stored example's numbers.

Run from the root of a tree, with that tree's src on PYTHONPATH:

    python -B audit/checks/chk5.py [values.json]

The script runs on the tree before the round-5 corrections and on the tree after
them; "refused: ..." is printed where a call raises.  With a file name, the
thermodynamic functions of the four example species (eight temperatures, with and
without hindered rotors), the reaction quantities (three temperatures) and the
reduced moments of structure C are also written there, at full precision, for
chk5_compare.py.  No random numbers; no electronic structure.
"""
import json
import sys
import warnings
from pathlib import Path

import numpy as np

from hr1d import FourierPotential, fgh_levels, hindered_rotor, reduced_moment
from hr1d.constants import KB_CM, R_CAL
from hr1d.reaction import Reaction
from hr1d.species import Rotor, Species

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "reproduce"))


def show(label, fn):
    try:
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            out = fn()
        print(f"{label}: {out}" + "".join(f"\n      warning: {x.message}" for x in w))
    except Exception as e:                      # the point is to show what is refused
        print(f"{label}: refused: {type(e).__name__}: {str(e)[:150]}")


print("A. rotor levels 0, 100, ..., 11900 cm-1 at 298.15 K, shifted by n kT; S in cal/mol/K")
lev, T = np.arange(0.0, 12000.0, 100.0), 298.15
p = np.exp(-lev / (KB_CM * T)); p /= p.sum()
print(f"   reference, -R sum p ln p: {-R_CAL * (p * np.log(p)).sum():.6f}")
for n in (0, 600, 700, 744, 745, 746, 5000):
    show(f"   shift {n:5d} kT  S, Cv", lambda n=n: "%.6f %.6f" % (
        hindered_rotor(lev + n * KB_CM * T, T).S, hindered_rotor(lev + n * KB_CM * T, T).Cv))

print("B. one rotor asking for 1.0 cm-1; modes 0.96875 and 1.03125 (each 0.03125 away); S(300 K)")
pot = FourierPotential([1.0, -1.0], [0.0, 0.0])


def sp(freqs, f, **kw):
    return Species(symbols=["H", "H"], coords=[[0, 0, 0], [0, 0, 0.74]], frequencies=list(freqs),
                   rotors=[Rotor(axis=(1, 2), potential=pot, inertia=3.0, frequency=f, top=[2], **kw)])


for fr in ([0.96875, 1.03125], [1.03125, 0.96875], [99.96875, 100.03125], [100.03125, 99.96875]):
    show(f"   list {fr}, frequency only", lambda fr=fr: "%.6f" % sp(fr, sum(fr) / 2).thermo(300.0)["S"])
print(f"   expected difference between the two choices, R ln(1.03125/0.96875) = "
      f"{R_CAL * np.log(1.03125 / 0.96875):.6f} (classical limit)")
if "mode" in Rotor.__dataclass_fields__:
    for fr in ([0.96875, 1.03125], [1.03125, 0.96875]):
        for val in (0.96875, 1.03125):
            show(f"   list {fr}, mode naming {val}",
                 lambda fr=fr, val=val: "%.6f" % sp(fr, None, mode=fr.index(val) + 1).thermo(300.0)["S"])

print("C. frequency list [1, 100] reversed in place after the species was built; rotor replaces 100")
s = sp([1.0, 100.0], 100.0)
print(f"   before reversal S = {s.thermo(300.0)['S']:.6f}")
s.frequencies.reverse()
show("   after reversal  S", lambda: "%.6f" % s.thermo(300.0)["S"])

print("D. I(2,2) with the named top heavier by dm (u); candidates differ")
sym = ["C", "C", "H", "H", "H", "H"]
xyz = np.array([[0, 0, 0], [1.5, 0, 0], [-0.5, 1.0, 0], [-0.5, -0.4, 0.3], [2.0, 0.2, 1.3], [2.0, -1.1, -0.2]], float)
for dm in (0.0, 1e-8, -1e-8, 1e-3):
    m = np.array([12.0, 12.0 + dm, 1.0, 1.0, 1.0, 1.0])
    show(f"   dm = {dm:+.0e}  returned", lambda m=m: "%.6f" % reduced_moment(sym, xyz, (0, 1), [1, 4, 5], 2, masses=m))

print("E. envelope of the stored HF/3-21G scans, intact and damaged; (forward gap, reverse gap) kcal/mol")
from common import load_scan          # noqa: E402
from scan_merge import lower_envelope  # noqa: E402
th, v, _ = load_scan("C_hf_321g_r43_s30")
thr, vr, _ = load_scan("C_hf_321g_r43_s30rev")
keep = np.arange(len(th)) != 4
show("   intact", lambda: "%+.6f %+.6f" % lower_envelope(th, v, thr, vr)[2])
show("   reverse energies one short", lambda: "%+.6f %+.6f" % lower_envelope(th, v, thr, vr[:-1])[2])
show("   the same interior angle missing in both", lambda: "%+.6f %+.6f" % lower_envelope(
    th[keep], v[keep], thr[keep[::-1]] if False else thr[np.arange(len(thr)) != len(thr) - 5], vr[np.arange(len(thr)) != len(thr) - 5])[2])
show("   one forward angle displaced by 0.4 deg", lambda: "%+.6f %+.6f" % lower_envelope(
    th + np.where(np.arange(len(th)) == 5, 0.4, 0.0), v, thr, vr)[2])

print("F. V = (V0/2)(1 - cos n theta), I = 5 amu A^2, sigma = 1, 298.15 K: hindered-rotor q")
for n in (1, 3):
    for v0 in (0.1, 0.2):
        q = hindered_rotor(fgh_levels(FourierPotential.cosine(v0, n), 5.0), 298.15, 1).q
        print(f"   n = {n}, V0 = {v0} kcal/mol: q = {q:.9f}")

if len(sys.argv) > 1:
    D = ROOT / "examples" / "data"
    out = {"species": {}, "reaction": {}, "inertia": {}}
    for name in ("species_C", "species_TSB", "species_chloroethyl", "species_vinyl_chloride"):
        s = Species.from_json(D / f"{name}.json")
        for T in (200.0, 298.15, 400.0, 600.0, 800.0, 1000.0, 1200.0, 1500.0):
            for hind in (True, False):
                out["species"][f"{name} {T} {'1DHR' if hind else 'RRHO'}"] = s.thermo(T, hind)
    rx = Reaction.from_json(D / "reaction_B.json")
    for T in (298.15, 600.0, 1000.0):
        k = rx.kinetics(T)
        out["reaction"][str(T)] = {**{a: b for a, b in rx.thermo(T).items()
                                      if isinstance(b, float) and a != "p0_bar"},   # (added in round 5)
                                   **{f"{side}_{a}": b for side in ("forward", "reverse")
                                      for a, b in k[side].items() if isinstance(b, float)}}
    lines = (D / "C.xyz").read_text().split("\n")[2:]
    sy = [ln.split()[0] for ln in lines if ln.strip()]
    xy = np.array([[float(x) for x in ln.split()[1:4]] for ln in lines if ln.strip()])
    from hr1d.inertia import find_top
    for i, j in ((4, 3), (2, 3), (4, 5)):
        top = find_top((sy, xy), j - 1, i - 1)
        for n in (1, 2, 3, "2-two-axis"):
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                out["inertia"][f"{i}-{j} I(2,{n})"] = reduced_moment(sy, xy, (i - 1, j - 1), top, n)
    Path(sys.argv[1]).write_text(json.dumps(out, indent=1))
    print(f"values written: {sum(len(x) for x in out.values())} entries")
