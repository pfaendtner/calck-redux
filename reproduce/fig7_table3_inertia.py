"""Fig. 7 (reduced moment of inertia along each relaxed scan, I(2,1..3)) and
Table 3 (sensitivity of q and S of the 2-3 rotor to I_red at 298.15 K)."""
from common import *
sys.path.insert(0, str(ROOT / "qm"))
from rotors import ROTORS
from hr1d import fit_fourier, fgh_levels, hindered_rotor, reduced_moment
from hr1d.inertia import find_top
from paper_values import TABLE3, I23_STATIONARY, I23_RANGE

LEVEL = "C_b3lyp_cbsb7"
plt = mpl()
fig, axes = plt.subplots(1, 3, figsize=(11, 3.3))
mk = {"r45": "o", "r43": "s", "r23": "D"}
rows = ["rotor,theta_deg,I21,I22,I23"]
summary = ["| rotor | I(2,1) at 0° | I(2,2) at 0° | I(2,3) at 0° | I(2,3) range over scan | paper I(2,3) at 0° | paper range |",
           "|---|---|---|---|---|---|---|"]
I_eq = {}
for key, rot in ROTORS.items():
    th, v, rec = load_scan(f"{LEVEL}_{key}_s30")
    sym = rec["symbols"]
    b, c = rot["dihedral"][1] - 1, rot["dihedral"][2] - 1
    top = [t - 1 for t in rec["top_1based"]]
    I = np.array([[reduced_moment(sym, p["coords"], (b, c), top, n) for n in (1, 2, 3)]
                  for p in rec["points"]])
    I_eq[key] = I[0]
    for t, r in zip(th, I):
        rows.append(f"{rot['label']},{t:g},{r[0]:.3f},{r[1]:.3f},{r[2]:.3f}")
    for n, ax in enumerate(axes):
        ax.plot(th, I[:, n], mk[key] + "--", color="k", ms=4, mfc="none", lw=0.7, label=f"\"{rot['label']}\"")
    pr = I23_RANGE.get(rot["label"]); ps = I23_STATIONARY.get(rot["label"])
    summary.append(f"| {rot['label']} | {I[0,0]:.1f} | {I[0,1]:.1f} | {I[0,2]:.1f} | "
                   f"{I[:,2].min():.1f}–{I[:,2].max():.1f} | {ps or '—'} | "
                   + (f"{pr[0]}–{pr[1]}" if pr else "—") + " |")
for n, ax in enumerate(axes):
    ax.set(xlabel=r"$\theta$ (degrees)", ylabel=r"Reduced moment of inertia (amu $\AA^2$)",
           title=f"I(2,{n+1})", xlim=(0, 360), xticks=range(0, 361, 60), ylim=(0, None))
axes[0].legend(frameon=False)
fig.tight_layout(); fig.savefig(FIG / "fig7_inertia_vs_angle.png")
(TAB / "fig7_inertia_vs_angle.csv").write_text("\n".join(rows) + "\n")

# ---- Table 3 -------------------------------------------------------------
th, v, rec = load_scan(f"{LEVEL}_r23_s30")
pot = fit_fourier(th, v)
T = 298.15
ieq = float(I_eq["r23"][2])
md = ["## Fig. 7 summary\n", *summary, "",
      "## Table 3: 2-3 rotor at 298.15 K as a function of I_red (30° potential, this work)\n",
      "| I_red | q_hr | S | paper q_hr | paper S |", "|---|---|---|---|---|"]
vals = {}
for I in (4, 10, 14.1, ieq, 20, 21):
    t = hindered_rotor(fgh_levels(pot, I), T)
    vals[I] = t
    p = TABLE3.get(I)
    tag = " (this work's stationary-point I(2,3))" if I == ieq else ""
    md.append(f"| {I:.4g}{tag} | {t.q:.2f} | {t.S:.2f} | " + (f"{p[0]:.2f} | {p[1]:.2f} |" if p else "— | — |"))
md += ["", "Relative change with respect to I = 14.1 (paper: q −47 % … +22 %, S −20 % … +6 %):",
       f"q: {100*(vals[4].q/vals[14.1].q-1):+.0f} % … {100*(vals[21].q/vals[14.1].q-1):+.0f} %;  "
       f"S: {100*(vals[4].S/vals[14.1].S-1):+.0f} % … {100*(vals[21].S/vals[14.1].S-1):+.0f} %",
       f"S(20) − S(4) = {vals[20].S - vals[4].S:.2f} cal/mol K (paper: 1.6);  "
       f"S(20) − S(14.1) = {vals[20].S - vals[14.1].S:.2f} (paper: 0.39)"]
write_table("fig7_table3_inertia.md", "\n".join(md) + "\n")
