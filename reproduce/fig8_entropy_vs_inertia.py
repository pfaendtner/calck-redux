"""Fig. 8: hindered-rotor entropy vs reduced moment of inertia (298.15 K,
three-fold cosine potential, sigma = 3) for V/RT = 1.6, 4.4 and 10.

Pure model calculation - no electronic structure involved."""
from common import *
from hr1d import FourierPotential, fgh_levels, hindered_rotor
from hr1d.constants import R_CAL

T = 298.15
I = np.logspace(-1, 1, 41)
curves = {}
for vrt in (1.6, 4.4, 10.0):
    pot = FourierPotential.cosine(vrt * R_CAL * T / 1000, 3)
    curves[vrt] = np.array([hindered_rotor(fgh_levels(pot, i), T, 3).S for i in I])

def S(vrt, i):
    pot = FourierPotential.cosine(vrt * R_CAL * T / 1000, 3)
    return hindered_rotor(fgh_levels(pot, i), T, 3).S

lines = ["# Fig. 8 data: S_hr (cal/mol/K) at 298.15 K, sigma=3, V=(V0/2)(1-cos 3theta)",
         "I_red_amuA2,S_VRT1.6,S_VRT4.4,S_VRT10"]
lines += [f"{i:.4f},{curves[1.6][k]:.4f},{curves[4.4][k]:.4f},{curves[10.0][k]:.4f}"
          for k, i in enumerate(I)]
lines += ["# checks against statements in Sect. 5.4 of the paper:",
          f"# S(3.0)-S(0.65), V/RT=1.6: {S(1.6,3.0)-S(1.6,.65):.2f}  (paper quotes East & Radom: 1.5)",
          f"# S(3.0)-S(0.65), V/RT=4.4: {S(4.4,3.0)-S(4.4,.65):.2f}",
          f"# S(5.65)-S(0.65), V/RT=1.6: {S(1.6,5.65)-S(1.6,.65):.2f}  (paper: 2.07)",
          f"# S(5.65)-S(0.65), V/RT=4.4: {S(4.4,5.65)-S(4.4,.65):.2f}"]
write_table("fig8_entropy_vs_inertia.csv", "\n".join(lines) + "\n")

plt = mpl()
fig, ax = plt.subplots(figsize=(4.2, 3.4))
for vrt, ls in ((1.6, "-"), (4.4, ":"), (10.0, "--")):
    ax.semilogx(I, curves[vrt], ls, color="k", label=f"V/RT = {vrt:g}")
ax.set(xlabel=r"Reduced moment of inertia (amu $\AA^2$)",
       ylabel="Entropy of hindered rotor (cal/mol K)", xlim=(0.1, 10), ylim=(0, 7))
ax.legend(frameon=False)
fig.savefig(FIG / "fig8_entropy_vs_inertia.png")
