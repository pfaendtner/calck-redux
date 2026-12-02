"""Gaussian inputs for structure C starting from this work's Psi4 geometry,
with the same three dihedrals as the Psi4 scans, laid out as an hr1d library
entry (data/g16/C) so that `hr1d smiles collect data/g16/C` builds the species file.

usage: python qm/g16_structure_C.py [--nproc 8]
"""
import argparse, json, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from rotors import ROTORS
from hr1d.gaussian import optfreq_input, scan_input

ROOT = Path(__file__).resolve().parents[1]
ap = argparse.ArgumentParser(); ap.add_argument("--nproc", type=int, default=8)
a = ap.parse_args()
fr = json.loads((ROOT / "data/freqs/C_b3lyp_cbsb7.json").read_text())
d = ROOT / "data" / "g16" / "C"
d.mkdir(parents=True, exist_ok=True)
rot = [{"dihedral": list(r["dihedral"]), "sigma": r["sigma"], "label": r["label"]} for r in ROTORS.values()]
meta = {"name": "C", "smiles": "CC(Cl)C[CH]Cl", "canonical_smiles": "CC(Cl)C[CH]Cl", "formula": "C4H7Cl2",
        "symbols": fr["symbols"], "coords": fr["coords"], "charge": 0, "mult": 2, "rotors": rot,
        "method": "B3LYP", "basis": "CBSB7", "step_deg": 30.0, "backend": "g16",
        "note": "starting geometry: UB3LYP/CBSB7 optimum from Psi4 (data/freqs/C_b3lyp_cbsb7.json)"}
(d / "meta.json").write_text(json.dumps(meta, indent=1))
kw = dict(charge=0, mult=2, nproc=a.nproc, mem="8GB", title="structure C of Pfaendtner, Yu & Broadbelt 2007")
(d / "C_optfreq.gjf").write_text(optfreq_input("C", fr["symbols"], fr["coords"], **kw))
for k, r in enumerate(rot, 1):
    (d / f"C_scan{k}.gjf").write_text(scan_input("C", f"scan{k}", r["dihedral"], **kw))
print("wrote", d)
