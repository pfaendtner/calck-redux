"""Sect. 2.1.2 claim: 1000 FGH grid points give converged thermodynamic
properties with negligible cost.  Uses this work's 30-degree B3LYP/CBSB7
potentials for the 4-3, 2-3 and 4-5 rotors of structure C."""
import time
import numpy as np
from common import ROOT, load_scan, write_table
from hr1d.fourier import fit_fourier
from hr1d.solver import fgh_levels, planewave_levels
from hr1d.thermo import hindered_rotor

CASES = {"4-3": ("r43", 30.99, 1), "2-3": ("r23", 14.07, 1), "4-5": ("r45", 3.10, 3)}
GRIDS = [51, 101, 201, 501, 1001, 2001]
md = ["| rotor | grid points | max abs dS vs plane-wave reference, 100-1500 K (cal/mol K) | "
      "max abs dE (kcal/mol) | solve time (s) |", "|---|---|---|---|---|"]
Ts = [100, 200, 298.15, 500, 1000, 1500]
for lab, (key, I, sig) in CASES.items():
    th, e, _ = load_scan(f"C_b3lyp_cbsb7_{key}_s30")
    pot = fit_fourier(th - th[0], e)
    ref = planewave_levels(pot, I, m_max=400)
    R = [hindered_rotor(ref, T, sig) for T in Ts]
    for n in GRIDS:
        t0 = time.perf_counter()
        lev = fgh_levels(pot, I, n_grid=n)
        dt = time.perf_counter() - t0
        try:
            H = [hindered_rotor(lev, T, sig) for T in Ts]
            dS = max(abs(h.S - r.S) for h, r in zip(H, R))
            dE = max(abs(h.E - r.E) for h, r in zip(H, R))
            md.append(f"| {lab} | {n} | {dS:.1e} | {dE:.1e} | {dt:.3f} |")
        except Exception as exc:          # level sum not converged at high T
            md.append(f"| {lab} | {n} | not converged ({type(exc).__name__}) | — | {dt:.3f} |")
write_table("grid_convergence.md", "\n".join(md) + "\n")
