"""Barriers to internal rotation for a subset of Cervinka et al. (2017).

usage: python experiments/paper-pair/jim/barriers.py MOLECULE [--threads 1]
       python experiments/paper-pair/jim/barriers.py --list

For one rotor:
  1. RDKit 3-D structure (ETKDG, seed 1, MMFF) -> B3LYP/6-31G(d) minimum.
  2. Relaxed scan about the rotor bond, 15 degree steps.  If a lower minimum
     appears it is re-optimised and becomes the reference.
  3. Every distinct maximum of the scan is refined to a first-order saddle
     point (Hessian at the scan point, geomeTRIC TS search), followed by
     frequencies at the minimum and the saddle points (level I, for ZPVE).
  4. Minimum and saddle points are re-optimised at the other levels.
Everything is cached in data/<molecule>.json next to this script, so the
script can be re-run after an interruption.
"""
import argparse
import json
import os
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / "qm"))
sys.path.insert(0, str(ROOT / "src"))
import driver  # noqa: E402
from hr1d.inertia import connectivity, dihedral, find_top, masses_of, rotate_top  # noqa: E402

KJ = 2625.499639          # hartree -> kJ/mol
CM_TO_KJ = 0.01196266     # cm^-1 -> kJ/mol
LEVELS = {
    "I": ("b3lyp", "6-31G*"),
    "IV": ("b3lyp", "6-311+G**"),
    "ID": ("b3lyp-d3zero", "6-31G*"),
    "VD": ("b3lyp-d3zero", "6-311+G(2df,p)"),
}
# name: (atom-mapped SMILES, the bond is between map numbers 1 and 2; scan span in degrees)
MOLECULES = {
    "ethane": ("[CH3:1][CH3:2]", 120),
    "propane": ("C[CH2:1][CH3:2]", 120),
    "ethanol_CH3": ("O[CH2:1][CH3:2]", 120),
    # trans (anti) hydroxyl: H-O-C-C preset to 180 degrees (H on map 4, then maps 4-1-2)
    "ethanol_CH3_trans": ("[OH:4][CH2:1][CH3:2]", 120, ((4, 1, 2), 180.0)),
    "fluoroethane": ("F[CH2:1][CH3:2]", 120),
    "chloroethane": ("Cl[CH2:1][CH3:2]", 120),
    "trifluoroethane": ("FC(F)(F)[C:1][CH3:2]".replace("FC(F)(F)[C:1]", "F[C:1](F)(F)"), 120),
    "methanol": ("[OH:1][CH3:2]", 120),
    "methylamine": ("[NH2:1][CH3:2]", 120),
    "dimethylether": ("C[O:1][CH3:2]", 120),
    "propene": ("C=[CH:1][CH3:2]", 120),
    "acetaldehyde": ("O=[CH:1][CH3:2]", 120),
    "acetone": ("CC(=O)[CH3:2]".replace("CC(=O)", "C[C:1](=O)"), 120),
    "aceticacid": ("O[C:1](=O)[CH3:2]", 120),
    "ethanol_OH": ("C[CH2:1][OH:2]", 360),
    "butane": ("C[CH2:1][CH2:2]C", 360),
    # diagnostic: the methyl top of butane (not a rotor listed in the paper)
    "butane_CH3": ("CC[CH2:1][CH3:2]", 120),
    "dichloroethane": ("Cl[CH2:1][CH2:2]Cl", 360),
    "hydrazine": ("[NH2:1][NH2:2]", 360),
    "butadiene": ("C=[CH:1][CH:2]=C", 360),
    "glyoxal": ("O=[CH:1][CH:2]=O", 360),
    "acrolein": ("C=[CH:1][CH:2]=O", 360),
}
STEP = 15.0


def build(smiles, preset=None):
    from rdkit import Chem
    from rdkit.Chem import AllChem, rdMolTransforms
    m = Chem.AddHs(Chem.MolFromSmiles(smiles))
    AllChem.EmbedMolecule(m, randomSeed=1)
    AllChem.MMFFOptimizeMolecule(m)
    if preset:   # set the dihedral H-x-y-z (x, y, z by map number) after the force-field step
        by_map = {a.GetAtomMapNum(): a.GetIdx() for a in m.GetAtoms() if a.GetAtomMapNum()}
        x, y, z = [by_map[k] for k in preset[0]]
        h = min(n.GetIdx() for n in m.GetAtomWithIdx(x).GetNeighbors() if n.GetSymbol() == "H")
        rdMolTransforms.SetDihedralDeg(m.GetConformer(), h, x, y, z, preset[1])
    sym = [a.GetSymbol() for a in m.GetAtoms()]
    xyz = m.GetConformer().GetPositions().tolist()
    idx = {a.GetAtomMapNum(): a.GetIdx() for a in m.GetAtoms() if a.GetAtomMapNum()}
    b, c = idx[1], idx[2]
    a = min(n.GetIdx() for n in m.GetAtomWithIdx(b).GetNeighbors() if n.GetIdx() != c)
    d = min(n.GetIdx() for n in m.GetAtomWithIdx(c).GetNeighbors() if n.GetIdx() != b)
    return sym, xyz, [a + 1, b + 1, c + 1, d + 1]


def torsion_mode(sym, xyz, freqs, modes, b, c):
    """Index of the normal mode with the largest overlap with rotation about b-c."""
    xyz = np.asarray(xyz)
    m = masses_of(sym)
    top = find_top((sym, xyz), c, b)
    v = ((rotate_top(xyz, (b, c), top, 1e-3) - xyz) * np.sqrt(m)[:, None]).ravel()
    com = (m[:, None] * xyz).sum(0) / m.sum()
    basis = []
    for k in range(3):
        t = np.zeros((len(sym), 3)); t[:, k] = 1
        basis.append((t * np.sqrt(m)[:, None]).ravel())
        e = np.zeros(3); e[k] = 1
        basis.append((np.cross(e, xyz - com) * np.sqrt(m)[:, None]).ravel())
    q, _ = np.linalg.qr(np.array(basis).T)
    v -= q @ (q.T @ v)
    v /= np.linalg.norm(v)
    mw = np.asarray(modes)[-len(freqs):] * np.repeat(np.sqrt(m), 3)[None, :]
    mw /= np.linalg.norm(mw, axis=1)[:, None]
    ov = (mw @ v) ** 2
    return int(ov.argmax()), float(ov.max())


def maxima(theta, e):
    """Indices of local maxima of a periodic scan (last point = first point)."""
    e = np.asarray(e[:-1]) if abs(theta[-1] - theta[0] - 360) < 1e-6 else np.asarray(e)
    n, out = len(e), []
    periodic = len(e) != len(theta)
    for i in range(n):
        if periodic:
            lo, hi = e[(i - 1) % n], e[(i + 1) % n]
        else:   # partial scan (methyl, one period): interior points only
            if i in (0, n - 1):
                continue
            lo, hi = e[i - 1], e[i + 1]
        if e[i] > lo and e[i] >= hi:
            out.append(i)
    return out


def run(name, threads):
    smiles, span, *preset = MOLECULES[name]
    out = HERE / "data" / f"{name}.json"
    out.parent.mkdir(exist_ok=True)
    rec = json.loads(out.read_text()) if out.exists() else {"name": name, "smiles": smiles}

    def save():
        out.write_text(json.dumps(rec, indent=1))

    def step(key, fn):
        if key not in rec:
            rec[key] = fn()
            save()
        return rec[key]

    sym, xyz0, dih = build(smiles, preset[0] if preset else None)
    rec.update(symbols=sym, dihedral_1based=dih)
    a, b, c, d = [i - 1 for i in dih]
    mI, bI = LEVELS["I"]
    kw = dict(threads=threads, memory=os.environ.get("HR1D_MEMORY", "2 GB"))

    mn = step("min_I", lambda: driver.optimize(f"J_{name}_min_I", sym, xyz0, 0, 1, mI, bI, **kw))
    start = dict(mn, charge=0, mult=1)
    sc = driver.scan(f"J_{name}_I_s15", start, dih, STEP, n_steps=int(round(span / STEP)),
                     method=mI, basis=bI, **kw)
    th = [p["theta_deg"] for p in sc["points"]]
    e = [p["energy_hartree"] for p in sc["points"]]
    # lower minimum found during the scan?  re-optimise it and use it as reference
    k = int(np.argmin(e))
    if (e[k] - mn["energy_hartree"]) * KJ < -0.05:
        mn = step("min_I_lower", lambda: driver.optimize(
            f"J_{name}_min_I_lower", sym, sc["points"][k]["coords"], 0, 1, mI, bI, **kw))
        rec["note_lower_minimum"] = f"scan point at {th[k]} deg re-optimised as the reference"
    rec["scan_theta"], rec["scan_kJ"] = th, [(x - mn["energy_hartree"]) * KJ for x in e]
    save()

    fmin = step("freq_min_I", lambda: driver.frequencies(
        f"J_{name}_min_I_freq", sym, mn["coords"], 0, 1, mI, bI, **kw))
    tmode, ov = torsion_mode(sym, mn["coords"], fmin["frequencies_cm"],
                             fmin["normal_modes_cart"], b, c)
    rec["torsion_mode_cm"], rec["torsion_overlap2"] = fmin["frequencies_cm"][tmode], ov
    zpe_min = 0.5 * (sum(fmin["frequencies_cm"]) - fmin["frequencies_cm"][tmode]) * CM_TO_KJ

    # saddle points: one per distinct scan maximum (distinct = energies differ by > 0.3 kJ/mol)
    tops, seen = [], []
    for i in maxima(th, e):
        ek = (e[i] - mn["energy_hartree"]) * KJ
        if all(abs(ek - s) > 0.3 for s in seen):
            seen.append(ek); tops.append(i)
    rec["saddles"] = rec.get("saddles", {})
    for i in tops:
        tag = f"ts{int(round(th[i]))}"
        s = rec["saddles"].setdefault(tag, {"scan_theta": th[i]})
        g = sc["points"][i]["coords"]
        if "hess_guess" not in s:
            s["hess_guess"] = driver.frequencies(f"J_{name}_{tag}_guess_I", sym, g, 0, 1, mI, bI, **kw)["hessian_file"]
            save()
        if "I" not in s:
            s["I"] = driver.optimize(f"J_{name}_{tag}_I", sym, g, 0, 1, mI, bI, ts=True,
                                     hessian_file=ROOT / s["hess_guess"], **kw)
            save()
        if "freq_I" not in s:
            f = driver.frequencies(f"J_{name}_{tag}_I_freq", sym, s["I"]["coords"], 0, 1, mI, bI, **kw)
            s["freq_I"] = {"frequencies_cm": f["frequencies_cm"], "hessian_file": f["hessian_file"]}
            save()
        fr = np.array(s["freq_I"]["frequencies_cm"])
        s["n_imag"] = int((fr < 0).sum())
        s["dihedral_deg"] = dihedral(s["I"]["coords"], a, b, c, d)
        s["Vb_I_n"] = (s["I"]["energy_hartree"] - mn["energy_hartree"]) * KJ
        s["Vb_I_z"] = s["Vb_I_n"] + 0.5 * fr[fr > 0].sum() * CM_TO_KJ - zpe_min
        save()

    for lev in ("ID", "IV", "VD"):
        m, bs = LEVELS[lev]
        mk = step(f"min_{lev}", lambda: driver.optimize(
            f"J_{name}_min_{lev}", sym, mn["coords"], 0, 1, m, bs, **kw))
        for tag, s in rec["saddles"].items():
            if lev not in s:
                s[lev] = driver.optimize(f"J_{name}_{tag}_{lev}", sym, s["I"]["coords"], 0, 1, m, bs,
                                         ts=True, hessian_file=ROOT / s["freq_I"]["hessian_file"], **kw)
            s[f"Vb_{lev}_n"] = (s[lev]["energy_hartree"] - mk["energy_hartree"]) * KJ
            s[f"dihedral_{lev}"] = dihedral(s[lev]["coords"], a, b, c, d)
            save()
    print(name, {t: {k: round(v, 2) for k, v in s.items() if k.startswith("Vb")}
                 for t, s in rec["saddles"].items()}, flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("molecule", nargs="?")
    ap.add_argument("--list", action="store_true")
    ap.add_argument("--threads", type=int, default=1)
    a = ap.parse_args()
    if a.list:
        print("\n".join(MOLECULES))
    else:
        run(a.molecule, a.threads)
