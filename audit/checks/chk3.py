"""Round 2: tests of the numerical claims in the reviewer's second reply
(independent_audit/round2_reply.md), made with this repository's code and data.
Reads data/, results/tables/, examples/data/, resources/, reproduce/paper_values.py.
Writes nothing.  usage: python -B audit/checks/chk3.py"""
import csv, json, pathlib, sys, warnings
import numpy as np
from scipy.optimize import brentq
ROOT = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src")); sys.path.insert(0, str(ROOT / "reproduce"))
from hr1d import fit_fourier, fgh_levels, hindered_rotor
from hr1d.fourier import FourierPotential
from hr1d.thermo import harmonic_oscillator
from hr1d.constants import R_CAL, KB_CM
import paper_values as pv
HK = 627.5094740631
STEPS = (1, 15, 30, 40)


def si(rot, step):
    a, b = pv.SI_FOURIER[rot][step]
    return FourierPotential(np.array(a) * HK, np.array(b) * HK)


def scan(name):
    d = json.load(open(ROOT / "data" / "scans" / f"{name}.json"))
    t = np.array([p["theta_deg"] for p in d["points"]]); e = np.array([p["energy_hartree"] for p in d["points"]])
    return t - t[0], (e - e[0]) * HK


print("=== A (F2). Table 2 from the SI coefficients: 4 steps x 5 temperatures = 20 triples per row")
print("rotor I | max|dS| max|dE| max|dCv| | cells that round to print S/E/Cv | triples exact | triples within .015 | E cells matched by truncation")
for rot, Is in (("4-3", (31.1, 47.754, 48.0, 48.008)), ("2-3", (14.1, 20.02))):
    for I in Is:
        w = [0.0] * 3; hit = [0] * 3; exact = tol = trunc = 0; emin = 9.0
        for step in STEPS:
            lev = fgh_levels(si(rot, step), I)
            for T, pr in zip(pv.T_TABLE2, pv.TABLE2[rot][step]):
                m = hindered_rotor(lev, T, 1); c = (m.S, m.E, m.Cv)
                d = [x - y for x, y in zip(c, pr)]
                w = [max(a, abs(x)) for a, x in zip(w, d)]
                r = [round(x, 2) == y for x, y in zip(c, pr)]
                hit = [h + k for h, k in zip(hit, r)]
                exact += all(r); tol += all(abs(x) <= 0.015 for x in d)
                trunc += (np.floor(m.E * 100 + 1e-9) / 100 == pr[1]); emin = min(emin, d[1])
        print(f"{rot} {I:7} | {w[0]:.6f} {w[1]:.6f} {w[2]:.6f} | {hit[0]}/{hit[1]}/{hit[2]} | {exact}/20 | {tol}/20 | {trunc}/20 (smallest E residual {emin:+.6f})")
for I in (31.1, 48.0):
    m = hindered_rotor(fgh_levels(si("4-3", 30), I), 200, 1)
    print(f"SI 30 deg 4-3, I={I}, 200 K: S={m.S:.5f} Cv={m.Cv:.5f}")
t, e = scan("C_b3lyp_cbsb7_r43_s30"); own = fit_fourier(t, e)
for I in (31.1,):
    m = hindered_rotor(fgh_levels(own, I), 200, 1)
    print(f"this work 30 deg 4-3 scan, I={I}, 200 K: S={m.S:.5f}   (Table 1 prints 4.32; Table 2 prints 4.74)")
print("this work 30 deg scans against printed Table 2 (S,E,Cv max abs error):")
for rot, r, I in (("4-3", "r43", 31.1), ("2-3", "r23", 14.1)):
    t, e = scan(f"C_b3lyp_cbsb7_{r}_s30"); lev = fgh_levels(fit_fourier(t, e), I); w = [0.0] * 3
    for T, pr in zip(pv.T_TABLE2, pv.TABLE2[rot][30]):
        m = hindered_rotor(lev, T, 1); w = [max(a, abs(x - y)) for a, x, y in zip(w, (m.S, m.E, m.Cv), pr)]
    print(f"  {rot} I={I}: {w[0]:.5f} {w[1]:.5f} {w[2]:.5f}")

print("\n=== B (F3). Harmonic column: frequency from the printed entropies alone, then the anomalous Cv")
def ho_S(nu, T): return harmonic_oscillator(nu, T, scale_S=1.0015).S
def ho_anom(nu, T):
    x = 0.9989 * nu / (KB_CM * T); return R_CAL * x**2 * np.exp(x) / np.expm1(x)**2 * np.exp(2 * x)
for rot, lo, hi in (("2-3", 30, 70), ("4-3", 60, 120)):
    prS = [p[0] for p in pv.TABLE2[rot]["HO"]]; prC = [p[1] for p in pv.TABLE2[rot]["HO"]]
    inv = [brentq(lambda nu: ho_S(nu, T) - s, lo, hi) for T, s in zip(pv.T_TABLE2, prS)]
    nu = float(np.mean(inv))
    # S falls with nu, anomalous Cv rises with nu... find admissible intervals by rounding
    def interval(f, targets, sign):
        a = max(brentq(lambda v: f(v, T) - (p + sign * 0.005), lo, hi) for T, p in zip(pv.T_TABLE2, targets))
        b = min(brentq(lambda v: f(v, T) - (p - sign * 0.005), lo, hi) for T, p in zip(pv.T_TABLE2, targets))
        return a, b
    iS = interval(ho_S, prS, +1); iC = interval(ho_anom, prC, -1)
    nS = sum(round(ho_S(nu, T), 2) == s for T, s in zip(pv.T_TABLE2, prS))
    nC = sum(round(ho_anom(nu, T), 2) == c for T, c in zip(pv.T_TABLE2, prC))
    loo = max(abs(ho_anom(np.mean(inv[:k] + inv[k + 1:]), pv.T_TABLE2[k]) - prC[k]) for k in range(5))
    print(f"{rot}: nu from each S: {' '.join(f'{v:.4f}' for v in inv)}; mean {nu:.7f}; at the mean S rounds {nS}/5, anomalous Cv rounds {nC}/5")
    print(f"     nu allowed by S rounding [{iS[0]:.6f}, {iS[1]:.6f}]; by anomalous-Cv rounding [{iC[0]:.6f}, {iC[1]:.6f}]; leave-one-out max error {loo:.6f}")

print("\n=== C (F4, Q3). Table 3 (2-3 rotor, SI 30 deg coefficients, 298.15 K)")
p23 = si("2-3", 30); T0 = 298.15
def qS(I):
    m = hindered_rotor(fgh_levels(p23, I), T0, 1); return m.q, m.S, m.E
fq, fS = [], []
print("listed I | I from q (factor) | I from S (factor) | E implied by printed q,S | q printed/calc")
for I, (q, s) in pv.TABLE3.items():
    iq = [brentq(lambda v: qS(v)[0] - x, 1.0, 80.0) for x in (q - 0.005, q, q + 0.005)]
    iS = [brentq(lambda v: qS(v)[1] - x, 1.0, 80.0) for x in (s - 0.005, s, s + 0.005)]
    fq.append((iq[0] / I, iq[2] / I)); fS.append((iS[0] / I, iS[2] / I))
    print(f"{I:5} | {iq[1]:.5f} ({iq[1] / I:.5f}) | {iS[1]:.5f} ({iS[1] / I:.5f}) | {T0 * (s - R_CAL * np.log(q)) / 1000:.5f} | {q / qS(I)[0]:.5f}")
print(f"factor interval common to all rows, from q: [{max(a for a, _ in fq):.6f}, {min(b for _, b in fq):.6f}]")
print(f"                                    from S: [{max(a for a, _ in fS):.6f}, {min(b for _, b in fS):.6f}]  (empty if lower > upper)")
print("row-by-row S-factor intervals:", " ".join(f"{I}:[{a:.6f},{b:.6f}]" for I, (a, b) in zip(pv.TABLE3, fS)))
q, s = pv.TABLE3[14.1]
lo = T0 * ((s - 0.005) - R_CAL * np.log(q + 0.005)) / 1000; hi = T0 * ((s + 0.005) - R_CAL * np.log(q - 0.005)) / 1000
print(f"E(298.15) from the printed 14.1 row with rounding: [{lo:.6f}, {hi:.6f}]")
for step in STEPS:
    (s2, e2, _), (s4, e4, _) = pv.TABLE2["2-3"][step][0], pv.TABLE2["2-3"][step][1]
    print(f"  Table 2, 2-3, {step} deg, 400 K row: E(298.15) >= E400 - 0.4 (S400 - S298), worst-case rounding: {e4 - 0.005 - 0.4 * (s4 + 0.005 - 6.185):.6f}")
t, e = scan("C_b3lyp_cbsb7_r23_s30"); own = fit_fourier(t, e)
ra = [q / hindered_rotor(fgh_levels(own, I), T0, 1).q for I, (q, s) in pv.TABLE3.items()]
rs = [q / qS(I)[0] for I, (q, s) in pv.TABLE3.items()]
print(f"printed q / calculated q: this work's 30 deg scan {min(ra):.5f}-{max(ra):.5f}; SI 30 deg {min(rs):.5f}-{max(rs):.5f}")
print(f"Table 3 printed S(20)-S(14.1) = {pv.TABLE3[20][1] - pv.TABLE3[14.1][1]:.2f}; S(21)-S(14.1) = {pv.TABLE3[21][1] - pv.TABLE3[14.1][1]:.2f}")
for I in (14.1, 4):
    lev = fgh_levels(p23, I); print(f"ground level above V(0), I={I}: {lev.min():.4f} cm-1; exp(E0/kT) = {np.exp(lev.min() / (KB_CM * T0)):.6f}")
g = np.radians(np.arange(-20, 20, 0.001)); print(f"minimum of the SI 30 deg fit near 0: {p23(g).min():.8f} kcal/mol at {np.degrees(g[p23(g).argmin()]):.3f} deg")

print("\n=== D (F5). Table 1 (results/tables/table1_methods.md) against the printed table, without HF/3-21G")
rows = []
for line in open(ROOT / "results" / "tables" / "table1_methods.md"):
    c = [x.strip() for x in line.split("|")]
    if len(c) > 15 and c[1] in ("HF", "MP2", "B3LYP") and "forward" not in c[2]:
        rows.append((c[1], c[2], [float(x) for x in c[7:15]]))
ex = [(m, b, v) for m, b, v in rows if (m, b) != ("HF", "3-21G")]
print(f"rows read: {len(rows)}; compared: {len(ex)}")
dS2 = [abs(v[1] - v[5]) for *_, v in ex]; dS10 = [abs(v[3] - v[7]) for *_, v in ex]
dq2 = [abs(v[0] / v[4] - 1) for *_, v in ex]; dq10 = [abs(v[2] / v[6] - 1) for *_, v in ex]
print(f"(table rounded to two decimals) max|dS| 200 K {max(dS2):.2f}, 1000 K {max(dS10):.2f}; max rel |dq| 200 K {max(dq2):.2%}, 1000 K {max(dq10):.2%}")
print("rows with |dS| <= 0.08 at both temperatures:", sum(a <= 0.0800001 and b <= 0.0800001 for a, b in zip(dS2, dS10)), "of", len(ex),
      "; <= 0.10 at both and rel dq <= 4% at both:", sum(a <= 0.1000001 and b <= 0.1000001 and c <= 0.04 and d <= 0.04 for a, b, c, d in zip(dS2, dS10, dq2, dq10)))
for (m, b, v), a, c in zip(ex, dS2, dS10): print(f"   {m:5s} {b:9s} dS200 {v[1] - v[5]:+.2f} dS1000 {v[3] - v[7]:+.2f}  q200 {v[0]}/{v[4]} q1000 {v[2]}/{v[6]}")

print("\n=== E (F7). Step size: SI 1 deg fit against this work's actual 5 deg scan points; thermodynamics against the 5 deg fit")
for rot, r, I in (("4-3", "r43", 31.1), ("2-3", "r23", 14.1)):
    t5, e5 = scan(f"C_b3lyp_cbsb7_{r}_s5"); d = si(rot, 1)(np.radians(t5)) - e5; k = np.abs(d).argmax()
    print(f"{rot}: SI 1 deg fit minus 5 deg scan points: max {d[k]:+.5f} kcal/mol at {t5[k]:.0f} deg")
    ref = fgh_levels(fit_fourier(t5, e5), I); w_all = [0.0] * 3
    for s in (15, 30, 40):
        t, e = scan(f"C_b3lyp_cbsb7_{r}_s{s}"); lev = fgh_levels(fit_fourier(t, e), I); w = [0.0] * 3
        for T in pv.T_TABLE2:
            a, b = hindered_rotor(lev, T, 1), hindered_rotor(ref, T, 1)
            w = [max(x, abs(y)) for x, y in zip(w, (a.S - b.S, a.E - b.E, a.Cv - b.Cv))]
        w_all = [max(x, y) for x, y in zip(w_all, w)]
        print(f"   {s} deg vs 5 deg, I={I}, 200-1000 K: max|dS| {w[0]:.5f} max|dE| {w[1]:.5f} max|dCv| {w[2]:.5f}")
    print(f"   all three steps: {w_all[0]:.5f} {w_all[1]:.5f} {w_all[2]:.5f}")

print("\n=== F (F8). Reaction example: reported Ea against the slope of ln k (five-point derivative)")
from hr1d.reaction import Reaction
rx = Reaction.from_json(ROOT / "examples" / "data" / "reaction_B.json")
for T in (298.15, 600.0, 1000.0):
    out = []
    for side in ("forward", "reverse"):
        est = []
        for h in (1.0, 0.5, 0.25):
            f = lambda x: rx.kinetics(x)[side]["lnk"]
            est.append((-f(T + 2 * h) + 8 * f(T + h) - 8 * f(T - h) + f(T - 2 * h)) / (12 * h))
        ea = rx.kinetics(T)[side]["Ea"]; sl = R_CAL * T * T * est[-1] / 1000
        out.append(f"{side}: Ea {ea:.6f}, slope {sl:.6f}, Ea - slope {ea - sl:+.9f} (h-spread {abs(est[-1] - est[0]) * R_CAL * T * T / 1000:.1e})")
    print(f"T={T}: " + "; ".join(out))

print("\n=== G (F10). Compute ledger (resources/compute_ledger.jsonl)")
led = [json.loads(l) for l in open(ROOT / "resources" / "compute_ledger.jsonl") if l.strip()]
keys = sorted({k for r in led for k in r}); print("rows:", len(led), "; keys:", keys)
pair = [json.loads(l) for l in open(ROOT / "experiments" / "paper-pair" / "claude" / "compute_ledger.jsonl") if l.strip()]
cpu = sum(r["cpu_s"] for r in led) / 3600; cpup = sum(r["cpu_s"] for r in pair) / 3600
print(f"paper-pair ledger rows: {len(pair)}; both: {len(led) + len(pair)} rows; CPU core-hours {cpu:.3f} + {cpup:.3f} = {cpu + cpup:.3f}")
for job in ("TSA_b3lyp_cbsb7_freq", "TSB2_b3lyp_cbsb7_freq"):
    print("  ", job, [r["cpu_s"] for r in led if r["job"] == job])

print("\n=== H (F5). Table 1 unrounded (own scan, own I(2,3) per level), without HF/3-21G")
sys.path.insert(0, str(ROOT / "qm"))
from rotors import ROTORS
from hr1d import reduced_moment
res = []
for m, M in (("hf", "HF"), ("mp2", "MP2"), ("b3lyp", "B3LYP")):
    for b, B in (("321g", "3-21G"), ("631gd", "6-31G(d)"), ("cbsb7", "CBSB7")):
        if (M, B) == ("HF", "3-21G"): continue
        d = json.load(open(ROOT / "data" / "scans" / f"C_{m}_{b}_r43_s30.json"))
        t, e = scan(f"C_{m}_{b}_r43_s30"); rot = ROTORS["r43"]
        I = reduced_moment(d["symbols"], d["points"][0]["coords"], (rot["dihedral"][1] - 1, rot["dihedral"][2] - 1), [x - 1 for x in d["top_1based"]], 3)
        lev = fgh_levels(fit_fourier(t, e), I); p = pv.TABLE1[(M, B)]
        a, c = hindered_rotor(lev, 200, 1), hindered_rotor(lev, 1000, 1)
        res.append((M, B, a.S - p[200][1], c.S - p[1000][1], a.q / p[200][0] - 1, c.q / p[1000][0] - 1))
        print(f"   {M:5s} {B:9s} dS200 {res[-1][2]:+.5f} dS1000 {res[-1][3]:+.5f} dq200 {res[-1][4]:+.3%} dq1000 {res[-1][5]:+.3%}")
print(f"max|dS| 200 K {max(abs(r[2]) for r in res):.5f}, 1000 K {max(abs(r[3]) for r in res):.5f}; max rel |dq| {max(abs(r[4]) for r in res):.3%}, {max(abs(r[5]) for r in res):.3%}")
print("levels with |dS| <= 0.08 at both temperatures:", sum(abs(r[2]) <= 0.08 and abs(r[3]) <= 0.08 for r in res), "of 8; <= 0.10 and |dq| <= 4% at both:",
      sum(abs(r[2]) <= 0.10 and abs(r[3]) <= 0.10 and abs(r[4]) <= 0.04 and abs(r[5]) <= 0.04 for r in res))

print("\n=== I (Q4). Fig. 7: largest change of I(2,3) of the 2-3 rotor between neighbouring 30 deg points (this work)")
f7 = [r for r in csv.DictReader(open(ROOT / "results" / "tables" / "fig7_inertia_vs_angle.csv")) if r["rotor"] == "2-3"]
th7 = np.array([float(r["theta_deg"]) for r in f7]); i23 = np.array([float(r["I23"]) for r in f7])
k = np.abs(np.diff(i23)).argmax()
print(f"points {len(th7)}; max at {th7[i23.argmax()]:.0f} deg ({i23.max():.3f}), min at {th7[i23.argmin()]:.0f} deg ({i23.min():.3f}); largest 30 deg change {abs(np.diff(i23))[k]:.3f} between {th7[k]:.0f} and {th7[k + 1]:.0f} deg")

print("\n=== J (F11). 2017 barriers: this work against the repository's transcription of Table S1, all 100 cells")
import importlib.util
spec = importlib.util.spec_from_file_location("cmp17", ROOT / "experiments" / "paper-pair" / "jim" / "compare_with_paper.py")
c17 = importlib.util.module_from_spec(spec); spec.loader.exec_module(c17)
allc, kept = [], {k: [] for k, _ in c17.COLS}
for name, (label, top, tag, exp, vals) in c17.PAPER.items():
    rec = c17.load(name)
    if rec is None or tag not in rec.get("saddles", {}):
        print("   missing:", name); continue
    if (name, None) in c17.EXCLUDE:      # a second conformer of a rotor already in the list
        print("   whole entry left out:", name, "-", c17.EXCLUDE[(name, None)]); continue
    for (k, _), p in zip(c17.COLS, vals):
        if k in rec["saddles"][tag]:
            d = rec["saddles"][tag][k] - p; allc.append(d)
            if not ((name, None) in c17.EXCLUDE or (name, k) in c17.EXCLUDE): kept[k].append(d)
a = np.abs(np.array(allc))
print(f"cells {len(a)}; |d| <= 0.10: {(a <= 0.10).sum()}; |d| < 0.15: {(a < 0.15).sum()}; mean abs over all cells {a.mean():.6f} kJ/mol; "
      f"mean abs per column over kept cells: {' '.join(f'{np.abs(v).mean():.3f}' for v in kept.values())} (n = {[len(v) for v in kept.values()]})")
