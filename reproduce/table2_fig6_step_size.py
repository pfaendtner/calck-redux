"""Table 2 and Fig. 6: sensitivity of the 4-3 and 2-3 rotors of structure C
to the scan step size (B3LYP/CBSB7)."""
from common import *
sys.path.insert(0, str(ROOT / "qm"))
from rotors import ROTORS
from hr1d import fit_fourier, fgh_levels, hindered_rotor, reduced_moment
from hr1d.inertia import find_top
from paper_values import TABLE2, T_TABLE2, I23_STATIONARY

LEVEL = "C_b3lyp_cbsb7"
steps_wanted = [1, 5, 15, 30, 40]
plt = mpl()
fig, axes = plt.subplots(1, 2, figsize=(8.4, 3.4))
style = {1: ("-", None, 2.0), 5: ("-", None, 1.6), 15: ("-", "o", 0.8),
         30: ("--", "D", 0.8), 40: (":", "s", 0.8)}
md, coef = [], ["rotor,step_deg,n_points,k,a_k_kcal,b_k_kcal"]
for ax, key in zip(axes, ("r43", "r23")):
    rot = ROTORS[key]
    avail = [s for s in steps_wanted if (ROOT / "data" / "scans" / f"{LEVEL}_{key}_s{s}.json").exists()]
    th0, _, rec0 = load_scan(f"{LEVEL}_{key}_s{avail[-1]}")
    sym, xyz0 = rec0["symbols"], rec0["points"][0]["coords"]
    b, c = rot["dihedral"][1] - 1, rot["dihedral"][2] - 1
    I_eq = reduced_moment(sym, xyz0, (b, c), find_top((sym, xyz0), c, b), 3)
    I_paper = I23_STATIONARY[rot["label"]]
    grid = np.linspace(0, 360, 721)
    res = {}
    for s in avail:
        th, v, rec = load_scan(f"{LEVEL}_{key}_s{s}")
        done = len(th) == int(round(360 / s)) + 1
        pot = fit_fourier(th, v)
        for k in range(pot.n_terms):
            coef.append(f"{rot['label']},{s},{len(th)},{k+1},{pot.a[k]:.6f},{pot.b[k]:.6f}")
        rms = float(np.sqrt(np.mean((pot(np.radians(th)) - v) ** 2)))
        res[s] = dict(pot=pot, rms=rms, complete=done, vmax=v.max(),
                      own=[hindered_rotor(fgh_levels(pot, I_eq), T, rot["sigma"]) for T in T_TABLE2],
                      pap=[hindered_rotor(fgh_levels(pot, I_paper), T, rot["sigma"]) for T in T_TABLE2])
        ls, mk, lw = style[s]
        if mk:
            ax.plot(th, v, mk, ms=4, mfc="none", color="k")
            ax.plot(grid, pot(np.radians(grid)), ls, color="k", lw=lw, label=f"{s}° scan + fit")
        else:
            ax.plot(th, v, ls, color="0.6", lw=lw, label=f"{s}° scan (data)")
    ax.set(xlabel=r"$\theta$ (degrees)", ylabel="Energy relative to 0° (kcal/mol)",
           xlim=(0, 360), xticks=range(0, 361, 60), title=f"\"{rot['label']}\" rotation")
    ax.legend(frameon=False, fontsize=7)

    md.append(f"## Rotation about the {rot['label']} bond\n")
    md.append(f"I(2,3) at the stationary point: this work {I_eq:.2f} amu Å² (paper {I_paper}).  "
              + "; ".join(f"{s}°: max V = {r['vmax']:.2f} kcal/mol, {r['pot'].n_terms} pairs, fit RMS {r['rms']:.3f}"
                          + ("" if r["complete"] else " (INCOMPLETE SCAN)") for s, r in res.items()) + "\n")
    for which, title in (("own", f"this work, own I = {I_eq:.2f}"),
                         ("pap", f"this work, paper's I = {I_paper}")):
        md.append(f"**{title}** — S, Cv in cal/mol K; E in kcal/mol (incl. ZPE)\n")
        md.append("| T/K | " + " | ".join(f"S {s}° | Cv {s}° | E {s}°" for s in res) + " | paper 30° (S, E, Cv as printed order S,·,·) |")
        md.append("|" + "---|" * (2 + 3 * len(res)))
        for i, T in enumerate(T_TABLE2):
            p = TABLE2[rot["label"]][30][i]
            md.append(f"| {T} | " + " | ".join(
                f"{r[which][i].S:.2f} | {r[which][i].Cv:.2f} | {r[which][i].E:.2f}" for r in res.values())
                + f" | {p[0]:.2f}, {p[1]:.2f}, {p[2]:.2f} |")
        md.append("")
    ss = list(res)
    spread = max(abs(res[s]["own"][i].S - res[ss[0]]["own"][i].S) for s in ss for i in range(5))
    md.append(f"Largest entropy difference between any step size and the finest scan: {spread:.3f} cal/mol K\n")
fig.tight_layout()
fig.savefig(FIG / "fig6_step_size.png")
write_table("table2_step_size.md", "\n".join(md))
(TAB / "fourier_coefficients_stepsize.csv").write_text("\n".join(coef) + "\n")
