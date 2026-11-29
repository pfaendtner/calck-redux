"""Like-for-like comparison with East & Radom, J. Chem. Phys. 106, 6655 (1997).

Their models (Sect. V), rebuilt from data generated in this repository:
  E1 : MP2(fc)/6-31G(d) geometry for rotation; HF/6-31G(d) frequencies x 0.8929,
       all modes harmonic (free rotor with I(2,1) if the MP2/6-31G(d) barrier
       is below 1.4 RT = 3.5 kJ/mol).
  E2 : as E1, but every torsion is a hindered rotor in a single cosine
       potential whose barrier is MP2/6-311+G(2df,p)//MP2/6-31G(d), with
       Pitzer's reduced moment I(3,1) (I(4,1) for two-top molecules is
       approximated here by I(3,1)).  They interpolate the Pitzer tables;
       here the same model is solved numerically (hr1d).
1 atm, 298.15 K, J/mol/K.  PAPER holds numbers transcribed from the paper's
Tables V, VII, XI, XIV and XVIII; they are used only in the comparison columns.
"""
import json, sys
from pathlib import Path
import numpy as np
from scipy.optimize import linear_sum_assignment
from hr1d.fourier import FourierPotential
from hr1d.inertia import find_top, masses_of, reduced_moment, rotate_top
from hr1d.solver import solve_levels
from hr1d.species import Species, principal_moments
from hr1d.thermo import free_rotor, harmonic_oscillator, hindered_rotor

HERE = Path(__file__).resolve().parent
J, KJ, SCALE, T = 4.184, 2625.499639, 0.8929, 298.15
ATM = 101325.0
# name: (E1, E2, E3 or None, literature or None)   [Table XVIII; E1=E2=E3 for rigid molecules]
PAPER_S = {
    "carbonmonoxide": (197.83,) * 3 + (197.54,), "nitrogen": (191.95,) * 3 + (191.50,),
    "ammonia": (192.37,) * 3 + (192.66,), "water": (188.85,) * 3 + (188.72,),
    "hydrogensulfide": (205.52,) * 3 + (205.65,), "carbondioxide": (213.93,) * 3 + (213.69,),
    "carbonylsulfide": (232.15,) * 3 + (231.58,), "carbondisulfide": (237.92,) * 3 + (237.87,),
    "hydrogenfluoride": (173.79,) * 3 + (173.67,), "hydrogencyanide": (201.31,) * 3 + (201.72,),
    "hydrogenchloride": (186.54,) * 3 + (186.79,), "carbonmonosulfide": (210.49,) * 3 + (210.44,),
    "phosphine": (209.98,) * 3 + (210.13,), "formaldehyde": (218.72,) * 3 + (218.76,),
    "ethene": (219.14,) * 3 + (219.22,), "hydrogen": (130.14,) * 3 + (130.57,),
    "formicacid": (248.75,) * 3 + (248.88,), "methane": (185.94,) * 3 + (186.14,),
    "methanol": (238.26, 239.94, 239.94, 239.70), "methylamine": (240.59, 242.22, 242.22, None),
    "methanethiol": (253.78, 255.11, 255.11, None), "methylformate": (284.32, 286.10, 286.10, 285.17),
    "ethylcyanide": (285.72, 285.97, 285.97, None), "acetaldehyde": (263.92, 264.01, 264.01, 263.84),
    "propene": (265.95, 266.82, 266.82, None),
    "dimethylether": (265.84, 267.31, 267.58, 267.23), "dimethylamine": (272.68, 273.77, 273.79, None),
    "dimethylsulfide": (284.60, 286.37, 286.33, None), "acetone": (298.11, 297.08, 295.92, 297.51),
    "isobutene": (292.16, 293.85, 293.37, None),
}
# Table XI components (trans, rot, vib, total)
PAPER_XI = {"carbonmonoxide": (150.303, 47.523, 0.003, 197.829), "nitrogen": (150.308, 41.637, 0.001, 191.945),
            "ammonia": (144.101, 47.938, 0.335, 192.374), "water": (144.802, 44.022, 0.028, 188.852),
            "carbondioxide": (155.939, 54.974, 3.013, 213.927), "carbonylsulfide": (159.803, 66.065, 6.280, 232.148),
            "carbondisulfide": (162.749, 65.408, 9.767, 237.924), "hydrogencyanide": (149.857, 49.677, 1.779, 201.313),
            "ethene": (150.319, 66.404, 2.414, 219.137), "hydrogen": (117.489, 12.651, 0.000, 130.140),
            "methane": (143.350, 42.342, 0.395, 186.087)}
# Table V barriers (MP2/6-31G(d), MP2/6-311+G(2df,p)); Table VII I(2,1), I(3,1); Table XIV S(HO), S(hind), S(free)
PAPER_ROT = {
    "methanol": (6.21, 4.45, 0.6790, 0.6402, 5.666, 7.345, 8.358),
    "methylamine": (10.72, 8.57, 1.1675, 1.1360, 5.833, 7.467, 10.742),
    "methanethiol": (6.19, 5.27, 1.1424, 1.1172, 7.777, 9.107, 10.673),
    "methylformate": (4.55, 5.28, None, None, 11.209, 12.987, 14.792),
    "ethylcyanide": (13.88, 13.41, 3.0767, 2.8661, 8.403, 8.646, 14.590),
    "acetaldehyde": (4.13, 4.69, 2.7012, 2.2023, 11.974, 12.056, 13.495),
    "propene": (8.18, 8.44, None, None, 9.381, 10.254, 13.801),
    "dimethylether": (12.12, 11.13, 2.9082, 2.6094, None, None, None),
    "dimethylamine": (15.35, 13.67, None, None, None, None, None),
    "dimethylsulfide": (8.86, 8.98, None, None, None, None, None),
    "acetone": (3.17, 2.61, 2.9989, 2.9965, None, None, None),
    "isobutene": (9.47, 9.25, None, None, None, None, None),
}
# Table XVII columns A (HO), B (hindered, independent), C (free): sum over both rotors
PAPER_XVII = {"dimethylether": (16.897, 18.365, 28.266), "dimethylamine": (15.330, 16.420, 28.423),
              "dimethylsulfide": (19.728, 21.500, 29.307), "acetone": (33.439, 28.529, 29.545),
              "isobutene": (19.705, 21.399, 29.508)}


def pitzer_I31(sym, xyz, b, c, top):
    """Pitzer's reduced moment for a symmetric top on a rigid frame:
    I = I_top (1 - I_top sum_i lambda_i^2 / I_i), axis = the bond."""
    xyz = np.asarray(xyz); m = masses_of(sym)
    u = xyz[c] - xyz[b]; u /= np.linalg.norm(u)
    r = xyz[top] - xyz[c]
    perp = r - np.outer(r @ u, u)
    I_top = float((m[top] * (perp ** 2).sum(1)).sum())
    com = (m[:, None] * xyz).sum(0) / m.sum(); q = xyz - com
    tens = np.einsum("i,ij,ij->", m, q, q) * np.eye(3) - np.einsum("i,ij,ik->jk", m, q, q)
    w, v = np.linalg.eigh(tens)
    lam = v.T @ u
    return I_top * (1 - I_top * (lam ** 2 / w).sum()), I_top


def overlaps(sym, xyz, freqs, modes, b, c):
    xyz = np.asarray(xyz); m = masses_of(sym); top = find_top((sym, xyz), c, b)
    v = ((rotate_top(xyz, (b, c), top, 1e-3) - xyz) * np.sqrt(m)[:, None]).ravel()
    com = (m[:, None] * xyz).sum(0) / m.sum(); basis = []
    for k in range(3):
        t = np.zeros((len(sym), 3)); t[:, k] = 1; basis.append((t * np.sqrt(m)[:, None]).ravel())
        e = np.zeros(3); e[k] = 1; basis.append((np.cross(e, xyz - com) * np.sqrt(m)[:, None]).ravel())
    q, _ = np.linalg.qr(np.array(basis).T); v -= q @ (q.T @ v); v /= np.linalg.norm(v)
    mw = np.asarray(modes)[-len(freqs):] * np.repeat(np.sqrt(m), 3)[None, :]
    mw /= np.linalg.norm(mw, axis=1)[:, None]
    return (mw @ v) ** 2


t_rig, t_rot, t_xi, t_bar = [], [], [], []
dev = {"rigid_E1_paper": [], "rigid_E1_lit": [], "rot_E1_paper": [], "rot_E2_paper": [], "rot_E2_lit": []}
for name, (pE1, pE2, pE3, lit) in PAPER_S.items():
    f = HERE / "data" / f"{name}.json"
    if not f.exists():
        continue
    d = json.loads(f.read_text())
    if "hf_freq" not in d or "mp2_min" not in d or (d["rotors"] and "sp_big" not in d):
        continue
    sym, xyz = d["symbols"], np.array(d["mp2_min"]["coords"])
    fr = np.array(d["hf_freq"]["frequencies_cm"])
    sc = {"scale_S": SCALE, "scale_E": SCALE, "scale_Cv": SCALE, "scale_zpe": SCALE}
    sp = Species(sym, xyz, list(fr), sigma_ext=d["sigma_ext"], scale=sc, pressure=ATM)
    St, Sr = sp._translation(T)[1] * J, sp._rotation(T)[1] * J
    Sv_modes = np.array([harmonic_oscillator(v, T, **sc).S for v in fr]) * J
    S_ho = St + Sr + Sv_modes.sum()
    if name in PAPER_XI:
        p = PAPER_XI[name]
        t_xi.append(f"| {name} | {St:.3f} | {p[0]:.3f} | {Sr:.3f} | {p[1]:.3f} | {Sv_modes.sum():.3f} | {p[2]:.3f} | {S_ho:.3f} | {p[3]:.3f} |")
    if not d["rotors"]:
        t_rig.append(f"| {name} | {S_ho:.2f} | {pE1:.2f} | {S_ho - pE1:+.2f} | {lit:.2f} | {S_ho - lit:+.2f} |")
        dev["rigid_E1_paper"].append(S_ho - pE1); dev["rigid_E1_lit"].append(S_ho - lit)
        continue
    # torsions: modes assigned at the HF geometry, moments at the MP2 geometry
    hxyz = np.array(d["hf_min"]["coords"])
    ov = [overlaps(sym, hxyz, fr, d["hf_freq"]["normal_modes_cart"], dh[1] - 1, dh[2] - 1) for dh in d["dihedrals_1based"]]
    _, cols = linear_sum_assignment(-np.array(ov))
    S_e1, S_e2, sums = S_ho, S_ho, np.zeros(3)
    pr = PAPER_ROT[name]
    for k, (dh, r, col) in enumerate(zip(d["dihedrals_1based"], d["rotors"], cols)):
        b, c = dh[1] - 1, dh[2] - 1
        top = find_top((sym, xyz), c, b)
        I21 = reduced_moment(sym, xyz, (b, c), top, 1)
        I31, I11 = pitzer_I31(sym, xyz, b, c, top)
        es = np.array(d[f"scan{k + 1}"]["energy_hartree"])
        V_small = (es.max() - es[0]) * KJ
        V_big = (d["sp_big"][f"top{k + 1}"] - d["sp_big"]["min"]) * KJ
        s_ho = Sv_modes[col]
        lev = solve_levels(FourierPotential.cosine(V_big, 3, unit="kJ/mol"), I31)
        s_hr = hindered_rotor(lev, T, r["sigma"]).S * J
        s_fr = free_rotor(I31, T, r["sigma"]).S * J
        sums += (s_ho, s_hr, s_fr)
        S_e2 += s_hr - s_ho
        if V_small < 3.5:
            S_e1 += free_rotor(I21, T, r["sigma"]).S * J - s_ho
        if k == 0:
            f2 = lambda x, n=3: "—" if x is None else f"{x:.{n}f}"
            t_bar.append(f"| {name} | {V_small:.2f} | {pr[0]:.2f} | {V_big:.2f} | {pr[1]:.2f} | {I21:.4f} | {f2(pr[2], 4)} | "
                         f"{I31:.4f} | {f2(pr[3], 4)} | {fr[col] * SCALE:.0f} |")
    if len(d["rotors"]) == 1:
        p3 = pr[4:7]
    else:
        p3 = PAPER_XVII[name]
    t_rot.append(f"| {name} | {sums[0]:.2f} | {p3[0]:.2f} | {sums[1]:.2f} | {p3[1]:.2f} | {sums[2]:.2f} | {p3[2]:.2f} | "
                 f"{S_e1:.2f} | {pE1:.2f} | {S_e2:.2f} | {pE2:.2f} | {'—' if lit is None else f'{lit:.2f}'} |")
    dev["rot_E1_paper"].append(S_e1 - pE1); dev["rot_E2_paper"].append(S_e2 - pE2)
    if lit is not None:
        dev["rot_E2_lit"].append(S_e2 - lit)

st = lambda v: (f"mean abs {np.abs(v).mean():.2f}, max abs {np.abs(v).max():.2f}, mean {np.mean(v):+.2f} (n={len(v)})" if len(v) else "no data")
txt = "\n".join([
    "# Comparison with East & Radom (1997) — this work vs the paper's tables\n",
    "All entropies in J/mol/K at 298.15 K and 1 atm.\n",
    "## Molecules without internal rotation (their Table XVIII; E1 = E2 = E3)\n",
    "| molecule | this work | paper | diff | literature (as quoted in the paper) | this work − lit |", "|---|---|---|---|---|---|", *t_rig,
    f"\nthis work − paper: {st(dev['rigid_E1_paper'])}  ", f"this work − literature: {st(dev['rigid_E1_lit'])} (paper reports mean abs 0.21, max 0.57)\n",
    "## Entropy components (their Table XI)\n",
    "| molecule | S trans | paper | S rot | paper | S vib | paper | total | paper |", "|---|---|---|---|---|---|---|---|---|", *t_xi,
    "\n## Torsional barriers and reduced moments (their Tables V and VII; first rotor of each molecule)\n",
    "| molecule | V MP2/6-31G(d) (kJ/mol) | paper | V MP2/6-311+G(2df,p) | paper | I(2,1) (amu Å²) | paper | I(3,1) | paper | scaled HF torsion (cm⁻¹) |",
    "|---|---|---|---|---|---|---|---|---|---|", *t_bar,
    "\n## Internal-rotation entropy by model, and total entropies (their Tables XIV, XVII, XVIII)\n",
    "For two-rotor molecules the first six columns are sums over both rotors (their Table XVII, columns A, B, C).\n",
    "| molecule | S(HO) | paper | S(hindered) | paper | S(free) | paper | E1 total | paper | E2 total | paper | literature |",
    "|---|---|---|---|---|---|---|---|---|---|---|---|", *t_rot,
    f"\nE1, this work − paper: {st(dev['rot_E1_paper'])}  ", f"E2, this work − paper: {st(dev['rot_E2_paper'])}  ",
    f"E2, this work − literature: {st(dev['rot_E2_lit'])}"]) + "\n"
(HERE / "comparison_with_paper.md").write_text(txt)
print(txt)
