"""Fig. 4: hindrance potentials in transition states, 'frozen TS' vs saddle
point re-optimised at every angle."""
from common import *
plt = mpl()
fig, axes = plt.subplots(1, 2, figsize=(8.4, 3.4))
md = ["| Transition state | Angles re-optimised | Largest difference, frozen vs re-optimised (kcal/mol) | Highest point, frozen (kcal/mol) | Highest point, re-optimised (kcal/mol) | CPU core-hours per angle, frozen | CPU core-hours per angle, re-optimised | Cost ratio |",
      "|---|---|---|---|---|---|---|---|"]
NAME = {"B2": "B (addition), lowest rotamer", "A": "A (1,3-H shift)"}
for ax, (w, title) in zip(axes, (("B2", "(a) addition TS (lowest rotamer), rotation about 4–3"),
                                 ("A", "(b) 1,3-H-shift TS, methyl about 1–5"))):
    try:
        thf, vf, rf = load_scan(f"TS{w}_b3lyp_cbsb7_frozenTS_s30")
    except FileNotFoundError:
        continue
    ax.plot(thf, vf, "o--", color="k", mfc="none", ms=5, lw=0.8, label="TS atoms frozen")
    pts = ROOT / "data" / "scans" / f"TS{w}_b3lyp_cbsb7_reoptTS_points.json"
    if pts.exists():
        # saddle point re-optimised with the dihedral frozen, at selected angles only
        rp = json.loads(pts.read_text())["points"]
        e0 = rf["start_energy_hartree"]
        th = np.array(sorted(float(k) for k in rp))
        vr = np.array([(rp[str(int(t))]["energy_hartree"] - e0) * 627.5095 for t in th])
        vfa = np.array([vf[np.argmin(np.abs(thf - t))] for t in th])
        ax.plot(th, vr, "D", color="C3", mfc="none", ms=7, label="saddle re-optimised")
        fro = [p for p in rf["points"] if p["theta_deg"] in th]
        cf = np.mean([p.get("cpu_s", 0) for p in fro]); cr = np.mean([rp[str(int(t))]["cpu_s"] for t in th])
        md.append(f"| {NAME[w]} | {len(th)} of {len(vf) - 1} | {np.abs(vfa - vr).max():.3f} | {vf.max():.2f} | {vr.max():.2f} | {cf / 3600:.2f} | {cr / 3600:.2f} | {cr / cf:.1f} |")
    else:
        md.append(f"| {NAME[w]} | 0 of {len(vf) - 1} | (not computed) | {vf.max():.2f} | – | – | – | – |")
    ax.set(title=title, xlabel=r"$\theta$ (degrees)", ylabel="Energy relative to 0° (kcal/mol)",
           xlim=(0, 360), xticks=range(0, 361, 60))
    ax.set_ylim(top=ax.get_ylim()[1] + 0.22 * np.ptp(ax.get_ylim()))
    ax.legend(frameon=False, fontsize=7, loc="upper right")
fig.tight_layout(); fig.savefig(FIG / "fig4_frozen_ts.png")
write_table("fig4_frozen_ts.md", "\n".join(md) + "\n")
