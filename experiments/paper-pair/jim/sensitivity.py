"""Cervinka et al., J. Chem. Eng. Data 62, 445 (2017): Sect. 3.1 and 3.2.

Sensitivity of the internal-rotation contributions Cp_ir and S_ir to the
reduced moment of inertia Ir and the barrier Vb (their Figs. 2-6), and the
convergence of the Fourier-grid solution with matrix size (Sect. 3.2).
No electronic structure is needed: three-fold cosine potential,
V = Vb/2 (1 - cos 3 phi), symmetry number 3, T = 300 K, as in the paper.
"""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from hr1d.fourier import FourierPotential
from hr1d.solver import fgh_levels, planewave_levels
from hr1d.thermo import hindered_rotor

OUT = Path(__file__).parent / "results"
KGM2 = 1.0 / (1.66053906660e-27 * 1e-20)     # kg m^2 -> amu A^2
J = 4.184                                     # cal -> J


def cs(I_kgm2, Vb_kJ, T=300.0, n_grid=None):
    """(Cp_ir, S_ir) in J/mol/K."""
    pot = FourierPotential.cosine(Vb_kJ, 3, unit="kJ/mol")
    I = I_kgm2 * KGM2
    lev = planewave_levels(pot, I, m_max=600) if n_grid is None else fgh_levels(pot, I, n_grid=n_grid)
    t = hindered_rotor(lev, T, 3)
    return t.Cv * J, t.S * J


md = ["# Sensitivity analysis (paper Sect. 3.1) — this work\n"]
fig, ax = plt.subplots(2, 2, figsize=(9, 7))

# ---- Figs. 2, 3: vary Ir at fixed Vb ------------------------------------
I0, Is = 1.0e-46, np.logspace(-47, -45, 41)
md += ["## Deviations (%) when Ir is wrong by a factor f, Ir0 = 1e-46 kg m2, 300 K (Figs. 2, 3)\n",
       "| Vb (kJ/mol) | σC f=0.5 | σC f=2 | σS f=0.5 | σS f=2 | σS f=0.92 | σS f=1.08 | Ir error giving abs(σS) = 3 % |",
       "|---|---|---|---|---|---|---|---|"]
for Vb in (1, 8, 12, 16, 20, 30):
    c0, s0 = cs(I0, Vb)
    dev = np.array([cs(I, Vb) for I in Is])
    ax[0, 0].semilogx(Is, 100 * (dev[:, 0] - c0) / c0, label=f"{Vb}")
    ax[0, 1].semilogx(Is, 100 * (dev[:, 1] - s0) / s0, label=f"{Vb}")
    d = lambda f: [100 * (x - y) / y for x, y in zip(cs(I0 * f, Vb), (c0, s0))]
    fs = np.linspace(1.0, 1.5, 251)
    sS = np.array([d(f)[1] for f in fs])
    f3 = fs[np.argmax(sS >= 3.0)] if (sS >= 3).any() else np.nan
    md.append(f"| {Vb} | {d(0.5)[0]:.1f} | {d(2)[0]:.1f} | {d(0.5)[1]:.1f} | {d(2)[1]:.1f} | "
              f"{d(0.92)[1]:.1f} | {d(1.08)[1]:.1f} | +{100 * (f3 - 1):.0f} % |")
ax[0, 0].set(xlabel="Ir (kg m²)", ylabel="σC (%)", title="Fig. 2: Cp_ir vs Ir"); ax[0, 0].legend(title="Vb kJ/mol", fontsize=7)
ax[0, 1].set(xlabel="Ir (kg m²)", ylabel="σS (%)", title="Fig. 3: S_ir vs Ir")

# ---- Figs. 4, 5: vary Vb at fixed Ir ---------------------------------------
V0, Vs = 12.0, np.linspace(1, 30, 59)
md += ["\n## Deviations (%) when Vb is wrong, Vb0 = 12 kJ/mol, 300 K (Figs. 4, 5)\n",
       "| Ir (kg m2) | σC Vb=6 | σC Vb=24 | σS Vb=6 | σS Vb=24 | σC −15 % | σC +15 % | σS −15 % | σS +15 % |",
       "|---|---|---|---|---|---|---|---|---|"]
for I in (1e-47, 2e-47, 5e-47, 1e-46, 5e-46):
    c0, s0 = cs(I, V0)
    dev = np.array([cs(I, V) for V in Vs])
    ax[1, 0].plot(Vs, 100 * (dev[:, 0] - c0) / c0, label=f"{I:.0e}")
    ax[1, 1].plot(Vs, 100 * (dev[:, 1] - s0) / s0, label=f"{I:.0e}")
    d = lambda V: [100 * (x - y) / y for x, y in zip(cs(I, V), (c0, s0))]
    md.append(f"| {I:.0e} | {d(6)[0]:.1f} | {d(24)[0]:.1f} | {d(6)[1]:.1f} | {d(24)[1]:.1f} | "
              f"{d(0.85 * V0)[0]:.1f} | {d(1.15 * V0)[0]:.1f} | {d(0.85 * V0)[1]:.1f} | {d(1.15 * V0)[1]:.1f} |")
ax[1, 0].set(xlabel="Vb (kJ/mol)", ylabel="σC (%)", title="Fig. 4: Cp_ir vs Vb"); ax[1, 0].legend(title="Ir kg m²", fontsize=7)
ax[1, 1].set(xlabel="Vb (kJ/mol)", ylabel="σS (%)", title="Fig. 5: S_ir vs Vb")
fig.tight_layout(); fig.savefig(OUT / "figs2-5_sensitivity.png", dpi=150)

# ---- Fig. 6 and the Cp maximum ------------------------------------------------
md += ["\n## Barrier at which Cp_ir is largest (Fig. 6 and text)\n",
       "| Ir (kg m2) | T (K) | Vb at maximum Cp_ir (kJ/mol) | Cp_ir max (J/mol/K) |", "|---|---|---|---|"]
Vfine = np.linspace(0.5, 40, 159)
for I in (2e-47, 5e-47, 1e-46):
    for T in (300.0, 500.0):
        c = np.array([cs(I, V, T)[0] for V in Vfine])
        md.append(f"| {I:.0e} | {T:.0f} | {Vfine[c.argmax()]:.1f} | {c.max():.2f} |")
fig, a = plt.subplots(figsize=(5, 3.6))
Ts = np.linspace(50, 1000, 96)
for Vb in (2, 5, 12, 20, 30):
    a.plot(Ts, [cs(5e-47, Vb, T)[0] for T in Ts], label=f"{Vb} kJ/mol")
a.set(xlabel="T (K)", ylabel="Cp_ir (J/mol/K)", title="Fig. 6: Ir = 5e-47 kg m²"); a.legend(fontsize=7)
fig.tight_layout(); fig.savefig(OUT / "fig6_cp_vs_T.png", dpi=150)

# ---- Sect. 3.2: convergence with Hamiltonian size ------------------------------
md += ["\n## Convergence with Fourier-grid size (Sect. 3.2); methyl rotor, Vb = 16 kJ/mol, Ir = 5.2e-47 kg m2\n",
       "Reference: plane-wave (free-rotor basis) solution, 1201 functions. Largest absolute "
       "difference over 100–1000 K.\n",
       "| HN | max dCp (J/mol/K) this work | paper (vs HN = 10001) | max dS (J/mol/K) this work | paper |",
       "|---|---|---|---|---|"]
Tc = np.arange(100, 1001, 50.0)
ref = np.array([cs(5.2e-47, 16, T) for T in Tc])
paper = {201: (0.03, 0.07), 501: (0.01, 0.03), 1001: (0.005, 0.015)}
for n in (51, 101, 201, 501, 1001):
    try:
        v = np.array([cs(5.2e-47, 16, T, n_grid=n) for T in Tc])
        dc, ds = np.abs(v - ref).max(0)
        p = paper.get(n, ("—", "—"))
        md.append(f"| {n} | {dc:.1e} | {p[0]} | {ds:.1e} | {p[1]} |")
    except ValueError as e:
        md.append(f"| {n} | level sum not converged at the highest T | | | |")
(OUT / "sensitivity.md").write_text("\n".join(md) + "\n")
print("\n".join(md))
