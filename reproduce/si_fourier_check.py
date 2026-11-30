"""Use the Fourier coefficients printed in the paper's Supplementary Information
to separate 'different potential' from 'different thermodynamics' in the
comparison with Table 2 and Table 3.

Writes results/tables/si_fourier_check.md.
"""
import csv
from common import *
from paper_values import (SI_FOURIER, TABLE2, TABLE3, T_TABLE2, I23_STATIONARY)
from hr1d import fgh_levels, hindered_rotor
from hr1d.fourier import FourierPotential

HK = 627.5095
ours = {}
for r in csv.DictReader(open(TAB / "fourier_coefficients_stepsize.csv")):
    ours.setdefault((r["rotor"], int(r["step_deg"])), []).append((float(r["a_k_kcal"]), float(r["b_k_kcal"])))

L = ["# Check against the Fourier coefficients in the paper's Supplementary Information", "",
     "## 1. Potentials: paper's coefficients against this work's", "",
     "Energies in kcal/mol. The 'largest difference in V' is over a 1° grid of the two fitted curves.", "",
     "| Rotor | Step size, paper | Step size, this work | Highest point, paper | Highest point, this work | Lowest point, paper | Lowest point, this work | Largest difference in V |",
     "|---|---|---|---|---|---|---|---|"]
th = np.radians(np.arange(360))
pots = {}
for rot, steps in SI_FOURIER.items():
    for step, (a, b) in steps.items():
        pp = FourierPotential(np.array(a) * HK, np.array(b) * HK)
        pots[rot, step] = pp
        mine_step = step if (rot, step) in ours else 5
        ab = np.array(ours[rot, mine_step])
        pm = FourierPotential(ab[:, 0], ab[:, 1])
        vp, vm = pp(th), pm(th)
        L.append(f"| {rot} | {step}° | {mine_step}° | {vp.max():.2f} | {vm.max():.2f} | {vp.min():.2f} | {vm.min():.2f} | {np.abs(vp - vm).max():.2f} |")

L += ["", "## 2. Table 2 recomputed from the paper's own coefficients", "",
      "Hindered-rotor S (cal/mol K), E (kcal/mol), Cv (cal/mol K) from this work's solver, the paper's",
      "30° coefficients and the paper's reduced moment. 'Printed' is Table 2 of the paper.", "",
      "| Rotor | T/K | S, recomputed | S, printed | Difference | E, recomputed | E, printed | Cv, recomputed | Cv, printed |",
      "|---|---|---|---|---|---|---|---|---|"]
for rot in SI_FOURIER:
    lev = fgh_levels(pots[rot, 30], I23_STATIONARY[rot])
    for T, (s, e, cv) in zip(T_TABLE2, TABLE2[rot][30]):
        m = hindered_rotor(lev, T, 1)
        L.append(f"| {rot} | {T} | {m.S:.2f} | {s:.2f} | {s - m.S:+.2f} | {m.E:.2f} | {e:.2f} | {m.Cv:.2f} | {cv:.2f} |")

L += ["", "## 3. Table 3 recomputed from the paper's own coefficients (2–3 rotor, 298.15 K)", "",
      "| Reduced moment, amu Å² | q, recomputed | q, printed | Ratio | S, recomputed | S, printed | Difference |", "|---|---|---|---|---|---|---|"]
for I, (q, s) in TABLE3.items():
    m = hindered_rotor(fgh_levels(pots["2-3", 30], I), 298.15, 1)
    L.append(f"| {I} | {m.q:.2f} | {q:.2f} | {q / m.q:.3f} | {m.S:.2f} | {s:.2f} | {s - m.S:+.2f} |")

L += ["", "## 4. What reduced moment would reproduce the printed entropies", "",
      "Reduced moment that minimises the squared S error over the five temperatures of Table 2,",
      "using the paper's 30° coefficients.", "",
      "| Rotor | Reduced moment stated in the paper | Best-fit reduced moment | RMS S error at stated | RMS S error at best fit | Largest E error at best fit | Largest Cv error at best fit |",
      "|---|---|---|---|---|---|---|"]
for rot in SI_FOURIER:
    def err(I):
        lev = fgh_levels(pots[rot, 30], I, n_grid=601)   # smaller grid than the default keeps the search fast
        ms = [hindered_rotor(lev, T, 1) for T in T_TABLE2]
        p = TABLE2[rot][30]
        return (np.sqrt(np.mean([(m.S - x[0]) ** 2 for m, x in zip(ms, p)])),
                max(abs(m.E - x[1]) for m, x in zip(ms, p)), max(abs(m.Cv - x[2]) for m, x in zip(ms, p)))
    grid = np.arange(8, 70, 0.1)
    best = min(grid, key=lambda I: err(I)[0])
    e0, eb = err(I23_STATIONARY[rot]), err(best)
    L.append(f"| {rot} | {I23_STATIONARY[rot]} | {best:.1f} | {e0[0]:.3f} | {eb[0]:.3f} | {eb[1]:.3f} | {eb[2]:.3f} |")
write_table("si_fourier_check.md", "\n".join(L) + "\n")
print("\n".join(L))
