"""S(298.15 K, 1 bar) from the data of entropy_qm.py.

Models: HO  = all modes harmonic;  FR = torsions as free rotors;
        HR  = torsions as 1-D hindered rotors, I(2,3), scanned MP2 potential.
Frequencies: MP2(fc)/6-31G(d) unscaled, and HF/6-31G(d) scaled by 0.8929.
Experimental values: typed from memory of standard tables (J/mol/K, 1 bar);
PROVISIONAL until checked against a source.
"""
import json, sys
from pathlib import Path
import numpy as np
from scipy.optimize import linear_sum_assignment
HERE = Path(__file__).resolve().parent
from hr1d.fourier import fit_fourier
from hr1d.inertia import find_top, masses_of, reduced_moment, rotate_top
from hr1d.species import Rotor, Species
from hr1d.thermo import free_rotor, harmonic_oscillator, hindered_rotor
from hr1d.solver import solve_levels

J, KJ = 4.184, 2625.499639
EXP = {"water": 188.8, "ammonia": 192.8, "methane": 186.3, "ethene": 219.3, "formaldehyde": 218.8,
       "chloromethane": 234.6, "fluoromethane": 222.9, "ethane": 229.2, "methanol": 239.9,
       "methylamine": 242.9, "methanethiol": 255.2, "acetaldehyde": 263.8, "propene": 266.6,
       "chloroethane": 275.8, "hydrogenperoxide": 232.9, "propane": 270.3, "dimethylether": 267.3,
       "acetone": 295.3, "ethanol": 281.6}


def torsion_overlaps(sym, xyz, freqs, modes, b, c):
    xyz = np.asarray(xyz); m = masses_of(sym)
    top = find_top((sym, xyz), c, b)
    v = ((rotate_top(xyz, (b, c), top, 1e-3) - xyz) * np.sqrt(m)[:, None]).ravel()
    com = (m[:, None] * xyz).sum(0) / m.sum(); basis = []
    for k in range(3):
        t = np.zeros((len(sym), 3)); t[:, k] = 1; basis.append((t * np.sqrt(m)[:, None]).ravel())
        e = np.zeros(3); e[k] = 1; basis.append((np.cross(e, xyz - com) * np.sqrt(m)[:, None]).ravel())
    q, _ = np.linalg.qr(np.array(basis).T); v -= q @ (q.T @ v); v /= np.linalg.norm(v)
    mw = np.asarray(modes)[-len(freqs):] * np.repeat(np.sqrt(m), 3)[None, :]
    mw /= np.linalg.norm(mw, axis=1)[:, None]
    return (mw @ v) ** 2


rows, out = [], {}
for name in EXP:
    f = HERE / "data" / f"{name}.json"
    if not f.exists():
        continue
    d = json.loads(f.read_text())
    if "mp2_freq" not in d or any(f"scan{k+1}" not in d for k in range(len(d["rotors"]))):
        continue
    sym = d["symbols"]
    res = {}
    for lev, scale in (("mp2", 1.0), ("hf", 0.8929)):
        xyz = np.array(d[f"{lev}_min"]["coords"]); fr = np.array(d[f"{lev}_freq"]["frequencies_cm"])
        modes = d[f"{lev}_freq"]["normal_modes_cart"]
        assert (fr > 0).all(), (name, lev, fr[:3])
        sc = {"scale_S": scale, "scale_E": scale, "scale_Cv": scale, "scale_zpe": scale}
        base = Species(sym, xyz, list(fr), sigma_ext=d["sigma_ext"], scale=sc)
        S_ho = base.thermo(298.15, hindered=False)["S"]
        rot, ov = [], []
        for k, (dih, r) in enumerate(zip(d["dihedrals_1based"], d["rotors"])):
            b, c = dih[1] - 1, dih[2] - 1
            ov.append(torsion_overlaps(sym, xyz, fr, modes, b, c))
            th = np.array(d[f"scan{k+1}"]["theta"]); e = np.array(d[f"scan{k+1}"]["energy_hartree"])
            e = (e - e.min()) * KJ / J      # kcal/mol; reference = lowest scan point
            if r["span"] == 120:            # one period of a three-fold rotor -> full circle
                th = np.concatenate([th[:-1], th[:-1] + 120, th + 240]); e = np.concatenate([e[:-1], e[:-1], e])
            top = find_top((sym, xyz), c, b)
            I = reduced_moment(sym, xyz, (b, c), top, 3)
            rot.append((r["sigma"], I, th, e, b, c))
        dS_hr = dS_fr = 0.0; info = []
        if rot:
            _, cols = linear_sum_assignment(-np.array(ov))
            for (sig, I, th, e, b, c), col in zip(rot, cols):
                pot = fit_fourier(th, e)
                lev_ = solve_levels(pot, I)
                ho = harmonic_oscillator(fr[col], 298.15, **sc).S
                dS_hr += hindered_rotor(lev_, 298.15, sig).S - ho
                dS_fr += free_rotor(I, 298.15, sig).S - ho
                info.append((round(float(fr[col]), 1), round(I, 3), round(float(e.max()) * J, 2)))
        res[lev] = (S_ho * J, (S_ho + dS_fr) * J, (S_ho + dS_hr) * J, info)
    out[name] = res
    m, h = res["mp2"], res["hf"]
    rows.append(f"| {name} | {EXP[name]:.1f} | {m[0]:.1f} | {m[1]:.1f} | {m[2]:.1f} | {h[0]:.1f} | {h[2]:.1f} | "
                f"{m[2] - EXP[name]:+.1f} | {'; '.join(f'{a} cm-1, I={b}, V={c} kJ/mol' for a, b, c in m[3])} |")
hdr = ["| molecule | exp (from memory) | MP2 HO | MP2 FR | MP2 HR | HF(0.8929) HO | HF(0.8929) HR | MP2 HR − exp | rotors: replaced mode, I(2,3) amu Å², barrier |",
       "|---|---|---|---|---|---|---|---|---|"]
names = list(out)
def stats(i, lev="mp2", only=None):
    dv = np.array([out[n][lev][i] - EXP[n] for n in names if only is None or (len(out[n]['mp2'][3]) > 0) == only])
    return f"MAD {np.abs(dv).mean():.2f}, mean {dv.mean():+.2f}, max |dev| {np.abs(dv).max():.2f} (n={len(dv)})"
txt = "\n".join(hdr + rows) + "\n\nS in J/mol/K at 298.15 K, 1 bar.\n\n" + "\n".join([
    f"- rigid molecules, MP2 HO vs exp: {stats(0, only=False)}",
    f"- rotor molecules, MP2 HO vs exp: {stats(0, only=True)}",
    f"- rotor molecules, MP2 FR vs exp: {stats(1, only=True)}",
    f"- rotor molecules, MP2 HR vs exp: {stats(2, only=True)}",
    f"- rotor molecules, HF(0.8929) HR vs exp: {stats(2, 'hf', only=True)}",
    f"- all molecules, MP2 HR vs exp: {stats(2)}"]) + "\n"
(HERE / "entropy_results.md").write_text(txt); print(txt)
