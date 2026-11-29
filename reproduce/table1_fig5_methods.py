"""Table 1 and Fig. 5: hindrance potentials of the 4-3 (backbone) and 4-5
(methyl) rotors of structure C at HF, MP2, B3LYP x 3-21G, 6-31G(d), CBSB7,
and q_hr, S of the backbone rotor at 200 and 1000 K."""
from common import *
sys.path.insert(0, str(ROOT / "qm"))
from rotors import ROTORS
from hr1d import fit_fourier, fgh_levels, hindered_rotor, reduced_moment
from paper_values import TABLE1, I23_STATIONARY

METHODS = [("hf", "HF"), ("mp2", "MP2"), ("b3lyp", "B3LYP")]
BASES = [("321g", "3-21G", "s", "-"), ("631gd", "6-31G(d)", "^", ":"), ("cbsb7", "CBSB7", "o", "--")]
plt = mpl()
fig, axes = plt.subplots(1, 3, figsize=(11, 3.4), sharey=True)
grid = np.linspace(0, 360, 721)
md = ["| method | basis | min. shifts? | barrier 4-3 | barrier 4-5 | I(2,3) | q(200) | S(200) | q(1000) | S(1000) "
      "| paper q(200) | S(200) | q(1000) | S(1000) | S(200), I=I_B3LYP/CBSB7 |",
      "|" + "---|" * 15]
I_ref = None
rows, closure, merged = {}, {}, {}
for ax, (m, M) in zip(axes, METHODS):
    for b, B, mk, ls in BASES:
        name = f"C_{m}_{b}"
        try:
            th, v, rec = load_scan(f"{name}_r43_s30")
            th5, v5, _ = load_scan(f"{name}_r45_s30")
        except FileNotFoundError:
            continue
        closure[(M, B)] = v[-1] - v[0]
        raw_pot = fit_fourier(th, v)
        try:
            # A scan that does not return to its starting energy has slipped into another
            # well of a second coordinate.  Where a scan in the opposite direction exists,
            # use the lower of the two energies at each angle (the relaxed potential).
            thr, vr, _ = load_scan(f"{name}_r43_s30rev")
            lo = {round(t % 360): e for t, e in zip(th, v)}
            for t, e in zip(thr, vr):
                k = round(t % 360)
                lo[k] = min(lo.get(k, e), e)
            th = np.array(sorted(lo) + [360.0]); v = np.array([lo[k] for k in sorted(lo)] + [lo[0]])
            merged[(M, B)] = raw_pot
        except FileNotFoundError:
            pass
        pot = fit_fourier(th, v)
        ax.plot(th, v, mk, color="k", ms=4)
        ax.plot(grid, pot(np.radians(grid)), ls, color="k", lw=0.8, label=B)
        ax.plot(th5, v5, mk, color="k", ms=4, mfc="none")
        rot = ROTORS["r43"]
        top = [t - 1 for t in rec["top_1based"]]
        I = reduced_moment(rec["symbols"], rec["points"][0]["coords"],
                           (rot["dihedral"][1] - 1, rot["dihedral"][2] - 1), top, 3)
        rows[(M, B)] = (pot, I, v, v5)
    ax.set(title=M, xlabel=r"$\theta$ (degrees)", xlim=(0, 360), xticks=range(0, 361, 60))
    ax.legend(frameon=False, fontsize=7)
axes[0].set_ylabel("Energy relative to 0° (kcal/mol)")
fig.tight_layout(); fig.savefig(FIG / "fig5_methods.png")
I_ref = rows[("B3LYP", "CBSB7")][1] if ("B3LYP", "CBSB7") in rows else None
for (M, B), (pot, I, v, v5) in rows.items():
    t2, t10 = (hindered_rotor(fgh_levels(pot, I), T) for T in (200, 1000))
    p = TABLE1[(M, B)]
    sref = hindered_rotor(fgh_levels(pot, I_ref), 200).S if I_ref else float("nan")
    md.append(f"| {M} | {B} | {'yes: min V = %.2f' % v.min() if v.min() < -0.02 else 'no'} | {v.max():.2f} | {v5.max():.2f} | {I:.1f} | "
              f"{t2.q:.2f} | {t2.S:.2f} | {t10.q:.2f} | {t10.S:.2f} | "
              f"{p[200][0]:.2f} | {p[200][1]:.2f} | {p[1000][0]:.2f} | {p[1000][1]:.2f} | {sref:.2f} |")
for (M, B), rp in merged.items():
    I = rows[(M, B)][1]
    t2, t10 = (hindered_rotor(fgh_levels(rp, I), T) for T in (200, 1000))
    md.append(f"| {M} | {B}, forward scan only | – | – | – | {I:.1f} | {t2.q:.2f} | {t2.S:.2f} | {t10.q:.2f} | {t10.S:.2f} | | | | | |")
for (M, B), c in closure.items():
    if abs(c) > 0.02:
        md.append(f"\n{M}/{B}: the forward 30° scan of the 4-3 rotor ends {c:.2f} kcal/mol above its start "
                  "(hysteresis in a second coordinate)."
                  + (" The main row uses the lower envelope of the forward and reverse scans; the extra row uses the forward scan as it stands."
                     if (M, B) in merged else ""))
write_table("table1_methods.md", "\n".join(md) + "\n")
