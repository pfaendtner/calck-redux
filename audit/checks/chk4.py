"""Round 3: this work's own test of numbers in the reviewer's third reply
(independent_audit/round3_reply.md) that the corrected text relies on.
Reads data/ and reproduce/paper_values.py.  Writes nothing.
usage: python -B audit/checks/chk4.py"""
import json, pathlib, sys
import numpy as np
ROOT = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src")); sys.path.insert(0, str(ROOT / "reproduce"))
from hr1d import fgh_levels, free_rotor, hindered_rotor
from hr1d.fourier import FourierPotential
from hr1d.species import Rotor
from hr1d.thermo import harmonic_oscillator
from hr1d.constants import KB_CM, KCAL_TO_CM, R_CAL
import paper_values as pv
HK = 627.5094740631
T = 298.15

print("=== A (F8). Free-rotor switch, threshold 0.25, I = 5 amu A^2, sigma 1, 298.15 K, V = (V0/2)(1 - cos 3 theta)")
print("    'as audited' applies the rule of commit 41b1f09 (raw barrier number / (R T in kcal/mol)) to the same levels")
conv = {"kcal/mol": 1.0, "kJ/mol": 4.184, "cm-1": KCAL_TO_CM}
for v0 in (0.1, 0.2):
    lev = fgh_levels(FourierPotential.cosine(v0, 3), 5.0)
    qh, qf = hindered_rotor(lev, T).q, free_rotor(5.0, T).q
    print(f"  barrier {v0} kcal/mol: V/RT = {v0 / (R_CAL * T / 1000):.6f}; free q = {qf:.6f}, hindered q = {qh:.6f}; "
          f"correct branch: {'free' if v0 / (R_CAL * T / 1000) < 0.25 else 'hindered'}")
    for unit, f in conv.items():
        old = qf if (v0 * f) / (R_CAL * T / 1000) < 0.25 else qh
        pot = FourierPotential.cosine(v0 * f, 3); pot.unit = unit
        r = Rotor(axis=(1, 2), potential=pot, inertia=5.0, free_rotor_below=0.25).prepare(None, None)
        print(f"    potential given in {unit:8s}: as audited q = {old:.6f}; now q = {r.thermo(T).q:.6f}")

print("\n=== B (F4). 2-3 rotor, SI 30-degree coefficients: q referred to the ground level / q referred to the zero of energy")
a, b = pv.SI_FOURIER["2-3"][30]
pot = FourierPotential(np.array(a) * HK, np.array(b) * HK)
g = np.radians(np.linspace(0, 360, 720001)); vmin = float(pot(g).min())
print(f"  fitted minimum of the potential: {vmin:+.8f} kcal/mol relative to V(0)")
for I in (14.1, 4.0):
    e0 = fgh_levels(pot, I).min()                      # cm^-1 above V(0) = 0
    print(f"  I = {I}: lowest level {e0:.4f} cm^-1 above V(0); factor exp(E0/kT) = {np.exp(e0 / (KB_CM * T)):.6f} "
          f"from V(0), {np.exp((e0 - vmin * KCAL_TO_CM) / (KB_CM * T)):.6f} from the fitted minimum")

print("\n=== C (F3). Table 2, 4-3 harmonic column: printed entropies against exactly 88.2 cm^-1 (scale 1.0015)")
prS = [p[0] for p in pv.TABLE2["4-3"]["HO"]]
calc = [harmonic_oscillator(88.2, t, scale_S=1.0015).S for t in pv.T_TABLE2]
print("  T:", list(pv.T_TABLE2)); print("  printed:", prS); print("  88.2  :", [round(x, 5) for x in calc])
print(f"  round to the printed value: {sum(round(x, 2) == p for x, p in zip(calc, prS))} of 5; "
      f"within 0.01: {sum(abs(x - p) <= 0.01 for x, p in zip(calc, prS))} of 5")

print("\n=== D (F9). What subtracting the requested instead of the matched frequency left behind")
d = harmonic_oscillator(1.0, T).S - harmonic_oscillator(1.049, T).S
print(f"  a 1.000 cm^-1 mode replaced under the name 1.049: S(1.000) - S(1.049) = {d:+.6f} cal/mol K "
      f"(R ln 1.049 = {R_CAL * np.log(1.049):.6f})")

print("\n=== E (F9). End minus start of the two HF/3-21G scans of the 4-3 rotor, kcal/mol")
for name in ("C_hf_321g_r43_s30", "C_hf_321g_r43_s30rev"):
    e = np.array([p["energy_hartree"] for p in json.load(open(ROOT / "data" / "scans" / f"{name}.json"))["points"]])
    v = (e - e[0]) * HK
    print(f"  {name}: {v[-1] - v[0]:+.6f}  ({100 * abs(v[-1] - v[0]) / (v.max() - v.min()):.0f} % of the scan's range)")
