"""Build the species and reaction files for the worked reaction example:

    CH3C.HCl + CH2=CHCl -> [TS B] -> CH3-CHCl-CH2-C.HCl   (structure C)

Outputs in examples/data/: species_chloroethyl.json, species_vinyl_chloride.json,
species_TSB.json, reaction_B.json (species_C.json comes from build_examples.py).

Hindered rotors are included wherever a scan exists in data/scans; all other
modes, including unscanned torsions, stay harmonic.  Each rotor replaces the
real normal mode that overlaps most with rigid rotation about its bond.
"""
import json
import sys
import numpy as np
from scipy.optimize import linear_sum_assignment
from common import ROOT, load_json
from hr1d.constants import HARTREE_KCAL
from hr1d.inertia import find_top, masses_of, reduced_moment, rotate_top
from hr1d.species import SCOTT_RADOM_B3LYP_CBSB7

EX = ROOT / "examples" / "data"


def torsion_vector(sym, xyz, i, j, top):
    m = masses_of(sym)
    v = ((rotate_top(xyz, (i, j), top, 1e-3) - xyz) * np.sqrt(m)[:, None]).ravel()
    com = (m[:, None] * xyz).sum(0) / m.sum()
    basis = []
    for a in range(3):
        t = np.zeros((len(sym), 3)); t[:, a] = 1
        basis.append((t * np.sqrt(m)[:, None]).ravel())
        e = np.zeros(3); e[a] = 1
        basis.append((np.cross(e, xyz - com) * np.sqrt(m)[:, None]).ravel())
    q, _ = np.linalg.qr(np.array(basis).T)
    v -= q @ (q.T @ v)
    return v / np.linalg.norm(v)


def species(tag, label, mult, scans=()):
    """scans: (scan file stem, rotor label, symmetry number)."""
    st = load_json(f"data/structures/{tag}.json")
    fr = load_json(f"data/freqs/{tag}.json")
    sym, xyz = fr["symbols"], np.array(fr["coords"])
    freqs = np.array(fr["frequencies_cm"])
    modes = np.array(fr["normal_modes_cart"])[-len(freqs):]
    m3 = np.repeat(masses_of(sym), 3)
    mw = modes * np.sqrt(m3)[None, :]
    mw /= np.linalg.norm(mw, axis=1)[:, None]
    real = np.where(freqs > 0)[0]
    rot, ov = [], []
    for stem, rlabel, sigma in scans:
        p = ROOT / "data" / "scans" / f"{stem}.json"
        if not p.exists():
            print(f"  {tag}: no scan {stem}; rotor '{rlabel}' stays harmonic")
            continue
        rec = json.loads(p.read_text())
        b, c = rec["axis_1based"][0] - 1, rec["axis_1based"][1] - 1
        top = [t - 1 for t in rec["top_1based"]]
        e = np.array([q["energy_hartree"] for q in rec["points"]])
        th = np.array([q["theta_deg"] for q in rec["points"]])
        ov.append((mw[real] @ torsion_vector(sym, xyz, b, c, top)) ** 2)
        rot.append({"label": rlabel, "axis": [b + 1, c + 1], "sigma": sigma,
                    "inertia": round(reduced_moment(sym, xyz, (b, c), top, 3), 3),
                    "theta_deg": th.round(1).tolist(),
                    "energy": ((e - e[0]) * HARTREE_KCAL).round(5).tolist()})
    if rot:
        _, cols = linear_sum_assignment(-np.array(ov))
        for r, o, k in zip(rot, ov, cols):
            r["frequency"] = round(float(freqs[real][k]), 2)
            print(f"  {tag}: rotor {r['label']} replaces {r['frequency']} cm-1 (overlap^2 {o[k]:.2f}), "
                  f"I = {r['inertia']}, barrier {max(r['energy']) - min(r['energy']):.2f} kcal/mol")
    d = {"label": label, "symbols": sym, "coords": xyz.round(6).tolist(),
         "frequencies": freqs.round(2).tolist(), "multiplicity": mult, "sigma_ext": 1,
         "energy_hartree": st["energy_hartree"], "scale": SCOTT_RADOM_B3LYP_CBSB7, "rotors": rot}
    return d, freqs


def main():
    lvl = "b3lyp_cbsb7"
    out = {}
    out["chloroethyl"], _ = species(f"chloroethyl_{lvl}", "CH3C.HCl radical, UB3LYP/CBSB7", 2,
                                    [(f"chloroethyl_{lvl}_rMe_s30", "methyl", 3)])
    out["vinyl_chloride"], _ = species(f"vinyl_chloride_{lvl}", "CH2=CHCl, B3LYP/CBSB7", 1)
    # structure C: add the electronic energy to the file written by build_examples.py
    c = json.loads((EX / "species_C.json").read_text())
    c["energy_hartree"] = load_json(f"data/structures/C_{lvl}.json")["energy_hartree"]
    (EX / "species_C.json").write_text(json.dumps(c, indent=1))
    for k, d in out.items():
        (EX / f"species_{k}.json").write_text(json.dumps(d, indent=1))
    if not (ROOT / "data" / "freqs" / f"TSB_{lvl}.json").exists():
        print("TS B not available yet: reaction file not written")
        return
    # TSB2 is the lower rotamer of the saddle point (0.52 kcal/mol below the first one
    # located, TSB); use it when present.
    tsb = "TSB2" if (ROOT / "data" / "freqs" / f"TSB2_{lvl}.json").exists() else "TSB"
    ts, f = species(f"{tsb}_{lvl}", "TS B: CH3C.HCl + CH2=CHCl addition, UB3LYP/CBSB7", 2,
                    [(f"{tsb}_{lvl}_frozenTS_s30", "forming bond 4-3 (frozen-TS scan)", 1)])
    imag = f[f < 0]
    if len(imag) != 1:
        sys.exit(f"TS B has {len(imag)} imaginary modes: {imag}")
    (EX / "species_TSB.json").write_text(json.dumps(ts, indent=1))
    rxn = {"label": "B: CH3C.HCl + CH2=CHCl -> CH3-CHCl-CH2-C.HCl, UB3LYP/CBSB7 (this work)",
           "reactants": ["species_chloroethyl.json", "species_vinyl_chloride.json"],
           "products": ["species_C.json"], "ts": "species_TSB.json",
           "imaginary_frequency": round(float(abs(imag[0])), 1), "path_degeneracy": 1}
    (EX / "reaction_B.json").write_text(json.dumps(rxn, indent=1))
    print("wrote reaction_B.json; imaginary frequency", rxn["imaginary_frequency"])


if __name__ == "__main__":
    main()
