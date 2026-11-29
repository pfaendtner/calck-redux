"""Electronic structure for Claude's paper pick (East & Radom 1997).  Kept sealed in
.sealed/work/ until the reveal on 2026-11-29; only paths were changed on moving it here.

usage: python experiments/paper-pair/claude/entropy_qm.py MOLECULE     (or --list)

Per molecule: HF/6-31G(d) optimisation + frequencies; MP2(fc)/6-31G(d)
optimisation + frequencies; MP2(fc)/6-31G(d) relaxed scan (30 degree steps)
of every internal rotor.  Results cached in data/<molecule>.json next to this script.
"""
import argparse, json, os, sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
os.environ["HR1D_LEDGER"] = str(HERE / "compute_ledger.jsonl")
sys.path.insert(0, str(ROOT / "qm")); sys.path.insert(0, str(ROOT / "src"))
import driver  # noqa: E402

# name: (SMILES; rotor k is the bond between map numbers 2k-1 and 2k,
#        external symmetry number, [(rotor sigma, scan span in degrees), ...])
MOLECULES = {
    # rigid molecules (controls)
    "water": ("O", 2, []), "ammonia": ("N", 3, []), "methane": ("C", 12, []),
    "ethene": ("C=C", 4, []), "formaldehyde": ("C=O", 2, []),
    "chloromethane": ("CCl", 3, []), "fluoromethane": ("CF", 3, []),
    # one rotor
    "ethane": ("[CH3:1][CH3:2]", 6, [(3, 120)]),
    "methanol": ("[OH:1][CH3:2]", 1, [(3, 120)]),
    "methylamine": ("[NH2:1][CH3:2]", 1, [(3, 120)]),
    "methanethiol": ("[SH:1][CH3:2]", 1, [(3, 120)]),
    "acetaldehyde": ("O=[CH:1][CH3:2]", 1, [(3, 120)]),
    "propene": ("C=[CH:1][CH3:2]", 1, [(3, 120)]),
    "chloroethane": ("Cl[CH2:1][CH3:2]", 1, [(3, 120)]),
    "hydrogenperoxide": ("[OH:1][OH:2]", 2, [(1, 360)]),
    # two rotors
    "propane": ("[CH3:2][CH2:1][CH3:3]".replace("[CH2:1]", "[CH2:1]"), 2, [(3, 120), (3, 120)]),
    "dimethylether": ("[CH3:2][O:1][CH3:3]", 2, [(3, 120), (3, 120)]),
    "acetone": ("[CH3:2][C:1](=O)[CH3:3]", 2, [(3, 120), (3, 120)]),
    "ethanol": ("[CH3:2][CH2:1][OH:3]", 1, [(3, 120), (1, 360)]),
    # added after reading the paper (2026-11-29) to match its test set
    "carbonmonoxide": ("[C-]#[O+]", 1, []), "nitrogen": ("N#N", 2, []),
    "hydrogensulfide": ("S", 2, []), "carbondioxide": ("O=C=O", 2, []),
    "carbonylsulfide": ("O=C=S", 1, []), "carbondisulfide": ("S=C=S", 2, []),
    "hydrogenfluoride": ("F", 1, []), "hydrogencyanide": ("C#N", 1, []),
    "hydrogenchloride": ("Cl", 1, []), "carbonmonosulfide": ("[C-]#[S+]", 1, []),
    "phosphine": ("P", 3, []), "hydrogen": ("[H][H]", 2, []), "formicacid": ("OC=O", 1, []),
    "ethylcyanide": ("N#C[CH2:1][CH3:2]", 1, [(3, 120)]),
    "methylformate": ("O=C[O:1][CH3:2]", 1, [(3, 120)]),
    "dimethylamine": ("[CH3:2][NH:1][CH3:3]", 1, [(3, 120), (3, 120)]),
    "dimethylsulfide": ("[CH3:2][S:1][CH3:3]", 2, [(3, 120), (3, 120)]),
    "isobutene": ("[CH3:2][C:1](=C)[CH3:3]", 2, [(3, 120), (3, 120)]),
}
# for the two-rotor molecules rotor 1 is bond (1,2) and rotor 2 is bond (1,3)
PAIRS = {1: [(1, 2)], 2: [(1, 2), (1, 3)]}


def build(smiles, nrot):
    from rdkit import Chem
    from rdkit.Chem import AllChem
    m = Chem.AddHs(Chem.MolFromSmiles(smiles))
    AllChem.EmbedMolecule(m, randomSeed=1)
    AllChem.MMFFOptimizeMolecule(m)
    sym = [a.GetSymbol() for a in m.GetAtoms()]
    xyz = m.GetConformer().GetPositions().tolist()
    idx = {a.GetAtomMapNum(): a.GetIdx() for a in m.GetAtoms() if a.GetAtomMapNum()}
    dihs = []
    for p, q in PAIRS.get(nrot, []):
        b, c = idx[p], idx[q]
        a = min(n.GetIdx() for n in m.GetAtomWithIdx(b).GetNeighbors() if n.GetIdx() != c)
        d = min(n.GetIdx() for n in m.GetAtomWithIdx(c).GetNeighbors() if n.GetIdx() != b)
        dihs.append([a + 1, b + 1, c + 1, d + 1])
    return sym, xyz, dihs


def run(name, threads=1):
    smiles, sig_ext, rot = MOLECULES[name]
    out = HERE / "data" / f"{name}.json"
    out.parent.mkdir(exist_ok=True)
    rec = json.loads(out.read_text()) if out.exists() else {}
    sym, xyz, dihs = build(smiles, len(rot))
    rec.update(name=name, smiles=smiles, sigma_ext=sig_ext, symbols=sym, dihedrals_1based=dihs,
               rotors=[{"sigma": s, "span": sp} for s, sp in rot])

    def step(key, fn):
        if key not in rec:
            rec[key] = fn()
            out.write_text(json.dumps(rec, indent=1))
        return rec[key]
    kw = dict(threads=threads, memory="2 GB")
    hf = step("hf_min", lambda: driver.optimize(f"K_{name}_hf", sym, xyz, 0, 1, "hf", "6-31G*", **kw))
    step("hf_freq", lambda: driver.frequencies(f"K_{name}_hf_freq", sym, hf["coords"], 0, 1, "hf", "6-31G*", **kw))
    mp = step("mp2_min", lambda: driver.optimize(f"K_{name}_mp2", sym, hf["coords"], 0, 1, "mp2", "6-31G*", **kw))
    step("mp2_freq", lambda: driver.frequencies(f"K_{name}_mp2_freq", sym, mp["coords"], 0, 1, "mp2", "6-31G*", **kw))
    for k, (dih, (s, span)) in enumerate(zip(dihs, rot)):
        sc = driver.scan(f"K_{name}_mp2_r{k + 1}_s30", dict(mp, charge=0, mult=1), dih, 30.0,
                         n_steps=span // 30, method="mp2", basis="6-31G*", **kw)
        rec[f"scan{k + 1}"] = {"theta": [p["theta_deg"] for p in sc["points"]],
                               "energy_hartree": [p["energy_hartree"] for p in sc["points"]]}
        out.write_text(json.dumps(rec, indent=1))
    # barrier at MP2(fc)/6-311+G(2df,p)//MP2/6-31G(d): single points at the minimum
    # and at the highest point of each scan (the 60 degree point for methyl tops)
    if rot and "sp_big" not in rec:
        import psi4
        import numpy as np
        def sp(tag, coords):
            driver._setup(psi4, ROOT / "qm" / "runs" / f"K_{name}_sp" / "output.dat", "mp2",
                          "6-311+G(2df,p)", 1, threads, "3 GB", None)
            mol = driver._molecule(psi4, sym, coords, 0, 1, "6-311+G(2df,p)")
            with driver.Timer() as tm:
                e = psi4.energy("mp2", molecule=mol)
            psi4.core.clean()
            driver._ledger({"job": f"K_{name}_sp_{tag}", "kind": "energy", "method": "mp2",
                            "basis": "6-311+G(2df,p)", "natom": len(sym), "wall_s": round(tm.wall, 2),
                            "cpu_s": round(tm.cpu, 2), "threads": threads})
            return float(e)
        big = {"min": sp("min", mp["coords"])}
        for k in range(len(rot)):
            scn = json.loads((ROOT / "data" / "scans" / f"K_{name}_mp2_r{k + 1}_s30.json").read_text())
            es = [p["energy_hartree"] for p in scn["points"]]
            i = int(np.argmax(es))
            big[f"top{k + 1}"] = sp(f"top{k + 1}", scn["points"][i]["coords"])
            big[f"top{k + 1}_theta"] = scn["points"][i]["theta_deg"]
        rec["sp_big"] = big
        out.write_text(json.dumps(rec, indent=1))
    print(name, "done", flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("molecule", nargs="?"); ap.add_argument("--list", action="store_true")
    a = ap.parse_args()
    print("\n".join(MOLECULES)) if a.list else run(a.molecule)
