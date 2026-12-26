import json, sys, csv
import numpy as np
import pathlib
ROOT = str(pathlib.Path(__file__).resolve().parents[2])
sys.path.insert(0, ROOT + "/src"); sys.path.insert(0, ROOT + "/reproduce")
from hr1d import fit_fourier, fgh_levels, hindered_rotor
from hr1d.fourier import FourierPotential
from hr1d.inertia import find_top, masses_of, reduced_moment, _moment_about_axis
from hr1d.thermo import harmonic_oscillator
from hr1d.constants import R_CAL, KB_CM
import paper_values as pv
HK = 627.5094740631

print("=== A. inertia conventions at the minimum (data/structures/C_b3lyp_cbsb7.json)")
st = json.load(open(ROOT + "/data/structures/C_b3lyp_cbsb7.json"))
sym, xyz = st["symbols"], np.array(st["coords"])
AVG = {"H": 1.00794, "C": 12.0107, "Cl": 35.453}
def own_axes(m, xyz, i, j, top):
    left = np.zeros(len(m), bool); left[list(top)] = True; right = ~left
    bond = xyz[j] - xyz[i]
    cl = (m[left, None] * xyz[left]).sum(0) / m[left].sum()
    cr = (m[right, None] * xyz[right]).sum(0) / m[right].sum()
    il = _moment_about_axis(m[left], xyz[left], cl, bond)
    ir = _moment_about_axis(m[right], xyz[right], cr, bond)
    return il * ir / (il + ir), il, ir
for lab, (b, c) in {"4-3": (3, 2), "2-3": (2, 1), "4-5": (3, 4)}.items():
    top = find_top((sym, xyz), c, b)
    for mname, m in (("isotopic", masses_of(sym)), ("average", np.array([AVG[s] for s in sym]))):
        v = [reduced_moment(sym, xyz, (b, c), top, n, masses=m) for n in (1, 2, 3)]
        o = own_axes(m, xyz, b, c, top)
        print(f"{lab} {mname:9s} I(2,1)={v[0]:.3f} I(2,2)hr1d={v[1]:.3f} I(2,3)={v[2]:.3f}  parallel axes through each top's own COM={o[0]:.3f} (tops {o[1]:.2f}, {o[2]:.2f}) top atoms={sorted(t+1 for t in top)}")

print("\n=== B. Table 2 4-3 and 2-3 from SI coefficients at several I (printed order S,E,Cv)")
def pot(rot, step):
    a, b = pv.SI_FOURIER[rot][step]
    return FourierPotential(np.array(a) * HK, np.array(b) * HK)
for rot, Is in (("4-3", (31.1, 47.754, 48.008, 48.1)), ("2-3", (14.1, 19.934, 20.02))):
    for I in Is:
        worst = [0, 0, 0]; npass = 0; ntot = 0; rows = []
        for step in (1, 15, 30, 40):
            lev = fgh_levels(pot(rot, step), I)
            for T, (s, e, cv) in zip(pv.T_TABLE2, pv.TABLE2[rot][step]):
                m = hindered_rotor(lev, T, 1)
                d = (m.S - s, m.E - e, m.Cv - cv)
                worst = [max(w, abs(x)) for w, x in zip(worst, d)]
                ok = all(round(x, 2) == y for x, y in ((m.S, s), (m.E, e), (m.Cv, cv)))
                ok1 = all(abs(x) <= 0.0150001 for x in d)
                npass += ok1; ntot += 1
                if step == 30: rows.append(f"{T}: S {m.S:.4f}/{s} E {m.E:.4f}/{e} Cv {m.Cv:.4f}/{cv}")
        print(f"{rot} I={I}: max|dS|={worst[0]:.4f} max|dE|={worst[1]:.4f} max|dCv|={worst[2]:.4f}; triples with all three within 0.015: {npass}/{ntot}")
        if I in (31.1, 48.008, 14.1): print("    30deg:", " | ".join(rows))

print("\n=== C. Table 3: I implied separately by printed q and printed S (SI 30deg 2-3 potential, 298.15 K)")
p23 = pot("2-3", 30)
grid = np.arange(2.0, 45.0, 0.05)
tab = [(I, hindered_rotor(fgh_levels(p23, I, n_grid=601), 298.15, 1)) for I in grid]
qs = np.array([m.q for _, m in tab]); ss = np.array([m.S for _, m in tab]); es = np.array([m.E for _, m in tab])
for I, (q, s) in pv.TABLE3.items():
    m = hindered_rotor(fgh_levels(p23, I), 298.15, 1)
    Iq = np.interp(q, qs, grid); Is_ = np.interp(s, ss, grid)
    Eimp = 298.15 * (s - R_CAL * np.log(q)) / 1000
    print(f"I={I}: calc q={m.q:.4f} S={m.S:.4f} E={m.E:.4f} | printed q={q} S={s} -> E implied by printed pair={Eimp:.4f} | I matching q={Iq:.2f} (x{Iq/I:.3f}), I matching S={Is_:.2f} (x{Is_/I:.3f})")
# cross-table bound (Codex): Table 2 2-3 30deg (S,E) at 200 and 400 with S(298)=6.19
(s2, e2, _), (s4, e4, _) = pv.TABLE2["2-3"][30][0], pv.TABLE2["2-3"][30][1]
print(f"bounds on E(298.15) from Table 2 with S298=6.19: >= {e2 + 0.2*(6.19-s2):.3f} (from 200 K), >= {e4 - 0.4*(s4-6.19):.3f} (from 400 K); with worst-case rounding: {e4-0.005 - 0.4*(s4+0.005-6.185):.3f}")
# zero-of-energy test: ratio printed/calc q vs I
print("ratio printed q / calc q:", [round(q / hindered_rotor(fgh_levels(p23, I), 298.15, 1).q, 4) for I, (q, s) in pv.TABLE3.items()])
lev = fgh_levels(p23, 14.1); print("ground level above V(0), cm-1, I=14.1:", lev.min(), " I=4:", fgh_levels(p23, 4).min(), "; exp(E0/kT):", np.exp(lev.min()/(KB_CM*298.15)), np.exp(fgh_levels(p23, 4).min()/(KB_CM*298.15)))

print("\n=== D. HO 'Cv' column: correct Cv x exp(2x) against printed, by frequency")
for rot, nus in (("4-3", (84.4, 88.2)), ("2-3", (48.6, 46.7, 46.731))):
    pr = [t[1] for t in pv.TABLE2[rot]["HO"]]
    prS = [t[0] for t in pv.TABLE2[rot]["HO"]]
    for nu in nus:
        for sc_name, sc in (("scaled 0.9989", 0.9989), ("unscaled", 1.0)):
            out = []; n = 0
            for T, p in zip(pv.T_TABLE2, pr):
                x = nu * sc / (KB_CM * T)
                cv = R_CAL * x**2 * np.exp(x) / np.expm1(x)**2
                v = cv * np.exp(2 * x) if False else cv * np.exp(x)**2
                out.append(f"{v:.3f}/{p}"); n += (round(v, 2) == p)
            Sv = [harmonic_oscillator(nu, T, scale_S=1.0015).S for T in pv.T_TABLE2]
            nS = sum(round(a, 2) == b for a, b in zip(Sv, prS))
            print(f"{rot} nu={nu} {sc_name}: {n}/5 round to print: {' '.join(out)} ; S(1.0015) rounds {nS}/5: {' '.join(f'{a:.3f}/{b}' for a,b in zip(Sv,prS))}")
print("all printed HO Cv > R?", all(t[1] > R_CAL for r in ("4-3", "2-3") for t in pv.TABLE2[r]["HO"]), "R=", R_CAL)

print("\n=== F. SI potential vs this work's, 0.25 deg grid")
ours = {}
for r in csv.DictReader(open(ROOT + "/results/tables/fourier_coefficients_stepsize.csv")):
    ours.setdefault((r["rotor"], int(r["step_deg"])), []).append((float(r["a_k_kcal"]), float(r["b_k_kcal"])))
th = np.radians(np.arange(0, 360, 0.25))
for rot in ("4-3", "2-3"):
    for step in (1, 15, 30, 40):
        ms = step if (rot, step) in ours else 5
        ab = np.array(ours[rot, ms]); d = pot(rot, step)(th) - FourierPotential(ab[:, 0], ab[:, 1])(th)
        print(f"{rot} SI {step} vs ours {ms}: max|dV|={np.abs(d).max():.5f} at {np.degrees(th[np.abs(d).argmax()]):.2f} deg")

print("\n=== G. 40-degree fit against the 5-degree scan points (this work's data)")
def scan(name):
    d = json.load(open(f"{ROOT}/data/scans/{name}.json")); t = np.array([p["theta_deg"] for p in d["points"]]); e = np.array([p["energy_hartree"] for p in d["points"]])
    return t - t[0], (e - e[0]) * HK
for r in ("r43", "r23"):
    t5, e5 = scan(f"C_b3lyp_cbsb7_{r}_s5")
    for s in (15, 30, 40):
        t, e = scan(f"C_b3lyp_cbsb7_{r}_s{s}"); f = fit_fourier(t, e)
        d = f(np.radians(t5)) - e5; k = np.abs(d).argmax()
        print(f"{r} {s}deg fit minus 5deg scan points: max {d[k]:+.4f} kcal/mol at {t5[k]:.0f} deg; rms {np.sqrt((d**2).mean()):.4f}; npoints5={len(t5)}")

print("\n=== H. fit_fourier and a non-closing scan")
t, e = scan("C_b3lyp_cbsb7_r23_s30"); f0 = fit_fourier(t, e); e2 = e.copy(); e2[-1] += 2.0; f1 = fit_fourier(t, e2)
print("last angle", t[-1], "coeff change with +2 kcal at 360:", np.abs(f0.a - f1.a).max(), np.abs(f0.b - f1.b).max())
try:
    f = fit_fourier(np.arange(0, 361, 60.0), np.array([0, 1, 2, 3, 2, 1, 0.0]), n_pairs=3); print("60deg, 3 pairs accepted:", f.a, f.b)
except Exception as ex: print("rejected:", ex)
