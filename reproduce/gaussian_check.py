"""Cross-check with Gaussian 16: structure C and reaction B recomputed with
Gaussian 16 (Rev. A.03) at UB3LYP/CBSB7 and read with hr1d's Gaussian reader,
against this work's Psi4 results and the paper.

Reads data/g16/<species>/species.json (written by `hr1d smiles collect` from
the Gaussian log files).  Writes results/tables/gaussian_check.md.
"""
from common import *
from paper_values import (LOW_FREQS_C, SI_FOURIER, SI_V0_HARTREE, TABLE2, T_TABLE2, I23_STATIONARY)
from hr1d import fit_fourier, fgh_levels, hindered_rotor
from hr1d.fourier import FourierPotential
from hr1d.reaction import Reaction

G = ROOT / "data" / "g16"
P = ROOT / "examples" / "data"
g, p = load_json("data/g16/C/species.json"), load_json("examples/data/species_C.json")
LVL = "UB3LYP/CBSB7"
L = ["# Cross-check with Gaussian 16", "",
     f"Structure C (CH3-CHCl-CH2-C·HCl) and the species of reaction B, {LVL}. 'Gaussian 16' is Gaussian 16",
     "Rev. A.03 run for this check and read with `hr1d`'s Gaussian log reader; 'Psi4' is this work's",
     "density-fitted Psi4 1.11 calculation; 'paper' is Pfaendtner, Yu & Broadbelt (2007), Gaussian 03.", "",
     f"## 1. Optimised structure C, {LVL}", "",
     "| Quantity | Gaussian 16 | Psi4 | Paper |", "|---|---|---|---|",
     f"| Electronic energy, hartree | {g['energy_hartree']:.5f} | {p['energy_hartree']:.5f} | {SI_V0_HARTREE:.5f} |"]
fg, fp = sorted(g["frequencies"]), sorted(p["frequencies"])
for k in range(3):
    L.append(f"| Harmonic frequency {k + 1}, cm⁻¹ | {fg[k]:.1f} | {fp[k]:.1f} | {LOW_FREQS_C[k]:.1f} |")
rg, rp = {r["label"]: r for r in g["rotors"]}, {r["label"]: r for r in p["rotors"]}
for lab in ("4-3", "2-3"):
    L.append(f"| Reduced moment I(2,3) of rotor {lab}, amu Å² | {rg[lab]['inertia']:.2f} | {rp[lab]['inertia']:.2f} | {I23_STATIONARY[lab]} |")
L.append(f"| Largest difference over all {len(fg)} frequencies, cm⁻¹ | {np.abs(np.array(fg) - np.array(fp)).max():.1f} (Gaussian 16 − Psi4) | | |")

L += ["", f"## 2. Rotor potentials of structure C, 30° relaxed scans, {LVL}", "",
      "Energies in kcal/mol relative to the optimised structure. Differences between the fitted Fourier",
      "curves are the largest over a 1° grid.", "",
      "| Rotor | Highest point, Gaussian 16 | Highest point, Psi4 | Highest point, paper (SI coefficients) | Largest difference, Gaussian 16 − Psi4 | Largest difference, Gaussian 16 − paper |",
      "|---|---|---|---|---|---|"]
th = np.radians(np.arange(360))
pot = {}
for lab in ("4-3", "2-3", "4-5"):
    pot[lab, "g"] = fit_fourier(np.array(rg[lab]["theta_deg"]), np.array(rg[lab]["energy"]))
    pot[lab, "p"] = fit_fourier(np.array(rp[lab]["theta_deg"]), np.array(rp[lab]["energy"]))
    vg, vp = pot[lab, "g"](th), pot[lab, "p"](th)
    if lab in SI_FOURIER:
        a, b = SI_FOURIER[lab][30]
        vs = FourierPotential(np.array(a) * HARTREE_KCAL, np.array(b) * HARTREE_KCAL)(th)
        L.append(f"| {lab} | {vg.max():.2f} | {vp.max():.2f} | {vs.max():.2f} | {np.abs(vg - vp).max():.2f} | {np.abs(vg - vs).max():.2f} |")
    else:
        L.append(f"| {lab} | {vg.max():.2f} | {vp.max():.2f} | not printed | {np.abs(vg - vp).max():.2f} | |")

L += ["", f"## 3. Table 2 (30° scans) from the Gaussian 16 scans, {LVL}", "",
      "Hindered-rotor S and Cv in cal/mol K, E in kcal/mol (including zero-point energy), each with the reduced",
      "moment of its own optimised structure. 'Paper' is the printed 30° entry of Table 2.", "",
      "| Rotor | T/K | S, Gaussian 16 | S, Psi4 | S, paper | E, Gaussian 16 | E, Psi4 | E, paper | Cv, Gaussian 16 | Cv, Psi4 | Cv, paper |",
      "|---|---|---|---|---|---|---|---|---|---|---|"]
dmax = 0.0
for lab in ("4-3", "2-3"):
    lg = fgh_levels(pot[lab, "g"], rg[lab]["inertia"])
    lp = fgh_levels(pot[lab, "p"], rp[lab]["inertia"])
    for T, (s, e, cv) in zip(T_TABLE2, TABLE2[lab][30]):
        a, b = hindered_rotor(lg, T, 1), hindered_rotor(lp, T, 1)
        dmax = max(dmax, abs(a.S - b.S))
        L.append(f"| {lab} | {T} | {a.S:.2f} | {b.S:.2f} | {s:.2f} | {a.E:.2f} | {b.E:.2f} | {e:.2f} | {a.Cv:.2f} | {b.Cv:.2f} | {cv:.2f} |")
L += ["", f"Largest Gaussian 16 − Psi4 difference in rotor entropy: {dmax:.3f} cal/mol K.", ""]

L += [f"## 4. Reaction B, CH3C·HCl + CH2=CHCl → C, {LVL}, 1-D hindered rotors, 1 bar", "",
      "Gaussian 16: reactants built from SMILES alone (`hr1d smiles prepare`), product from this work's",
      "structure C. Psi4: this work's hand-built structures. ΔH and ΔG in kcal/mol, ΔS in cal/mol K.", "",
      "| T/K | ΔH, Gaussian 16 | ΔH, Psi4 | ΔS, Gaussian 16 | ΔS, Psi4 | ΔG, Gaussian 16 | ΔG, Psi4 |", "|---|---|---|---|---|---|---|"]
Ts = [298.15, 600.0, 1000.0]
import tempfile
def rxn(r, pr):
    with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False) as f:
        json.dump({"label": "B", "reactants": [str(x) for x in r], "products": [str(x) for x in pr]}, f)
    return [Reaction.from_json(f.name).thermo(T) for T in Ts]
res = {"g": rxn([G / "chloroethyl" / "species.json", G / "vinyl_chloride" / "species.json"], [G / "C" / "species.json"]),
       "p": rxn([P / "species_chloroethyl.json", P / "species_vinyl_chloride.json"], [P / "species_C.json"])}
for i, T in enumerate(Ts):
    a, b = res["g"][i], res["p"][i]
    L.append(f"| {T:g} | {a['dH']:.2f} | {b['dH']:.2f} | {a['dS']:.2f} | {b['dS']:.2f} | {a['dG']:.2f} | {b['dG']:.2f} |")
write_table("gaussian_check.md", "\n".join(L) + "\n")
