"""Fig. 4: hindrance potentials in transition states, 'frozen TS' vs saddle
point re-optimised at every angle."""
from common import *
plt = mpl()
fig, axes = plt.subplots(1, 2, figsize=(8.4, 3.4))
md = ["| TS | points | max |ΔV| frozen vs re-optimised (kcal/mol) | barrier frozen | barrier re-opt | gradient evals frozen | re-opt | wall-time ratio |",
      "|---|---|---|---|---|---|---|---|"]
for ax, (w, title) in zip(axes, (("B", "(a) addition TS, rotation about 4–3"),
                                 ("A", "(b) 1,3-H-shift TS, methyl about 1–5"))):
    try:
        thf, vf, rf = load_scan(f"TS{w}_b3lyp_cbsb7_frozenTS_s30")
    except FileNotFoundError:
        continue
    ax.plot(thf, vf, "o--", color="k", mfc="none", ms=5, lw=0.8, label="TS atoms frozen")
    try:
        thr, vr, rr = load_scan(f"TS{w}_b3lyp_cbsb7_reoptTS_s30")
        ax.plot(thr, vr, "D:", color="k", mfc="none", ms=5, lw=0.8, label="saddle re-optimised")
        n = min(len(vf), len(vr))
        cost = lambda r: (sum(p["n_opt_steps"] for p in r["points"]), sum(p["wall_s"] for p in r["points"]))
        (gf, wf), (gr, wr) = cost(rf), cost(rr)
        md.append(f"| {w} | {n} | {np.abs(vf[:n]-vr[:n]).max():.3f} | {vf.max():.2f} | {vr.max():.2f} | {gf} | {gr} | {wr/max(wf,1):.1f} |")
    except FileNotFoundError:
        md.append(f"| {w} | {len(vf)} | (re-optimised scan not available) | {vf.max():.2f} | — | — | — | — |")
    ax.set(title=title, xlabel=r"$\theta$ (degrees)", ylabel="Energy relative to 0° (kcal/mol)",
           xlim=(0, 360), xticks=range(0, 361, 60))
    ax.legend(frameon=False, fontsize=7)
fig.tight_layout(); fig.savefig(FIG / "fig4_frozen_ts.png")
write_table("fig4_frozen_ts.md", "\n".join(md) + "\n")
