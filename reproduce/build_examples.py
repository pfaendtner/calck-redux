"""Export scan data to CSV and build the species file used in examples/.

Outputs
  examples/data/C_rotor_{43,23,45}.csv   angle (deg), relative energy (kcal/mol)
  examples/data/C.xyz                    optimised geometry of structure C
  examples/data/species_C.json           input for `hr1d species`
  results/tables/rotor_mode_assignment.md

Each rotor is matched to the harmonic mode it replaces by projecting the
mass-weighted normal modes onto a rigid counter-rotation of the two halves
about the bond (overlap^2 is reported).
"""
import json
import numpy as np
from common import ROOT, load_scan, load_json, write_table
from hr1d.inertia import find_top, masses_of, reduced_moment, rotate_top
from hr1d.species import SCOTT_RADOM_B3LYP_CBSB7

import sys
sys.path.insert(0, str(ROOT / "qm"))
from rotors import ROTORS

EX = ROOT / "examples" / "data"
EX.mkdir(parents=True, exist_ok=True)
fr = load_json("data/freqs/C_b3lyp_cbsb7.json")
sym, xyz = fr["symbols"], np.array(fr["coords"])
freqs = np.array(fr["frequencies_cm"])
modes = np.array(fr["normal_modes_cart"])[-len(freqs):]   # rows = modes; rot/trans rows dropped
m = masses_of(sym)
m3 = np.repeat(m, 3)


def torsion_vector(i, j, top):
    """Mass-weighted, unit-norm internal-rotation displacement with overall
    translation and rotation projected out."""
    d = 1.0e-3
    dx = (rotate_top(xyz, (i, j), top, d) - xyz)
    v = (dx * np.sqrt(m)[:, None]).ravel()
    # project out translations and rotations (mass-weighted)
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


rows = ["| rotor | matched mode (cm⁻¹) | overlap² | largest single overlap (cm⁻¹, overlap²) | paper |",
        "|---|---|---|---|---|"]
paper = {"r43": 88.2, "r23": 48.6, "r45": None}
rot_json = []
mw = modes * np.sqrt(m3)[None, :]
mw /= np.linalg.norm(mw, axis=1)[:, None]
from scipy.optimize import linear_sum_assignment
info, OV = {}, []
for key, r in ROTORS.items():
    th, e, rec = load_scan(f"C_b3lyp_cbsb7_{key}_s30")
    np.savetxt(EX / f"C_rotor_{key[1:]}.csv", np.c_[th - th[0], e], fmt="%.1f,%.5f",
               header="angle_deg,energy_kcal_mol  (UB3LYP/CBSB7 relaxed scan, this work)")
    b, c = r["dihedral"][1] - 1, r["dihedral"][2] - 1
    top = find_top((sym, xyz), c, b)
    OV.append((mw @ torsion_vector(b, c, top)) ** 2)
    info[key] = (r, b, c, top, th, e)
# one mode per rotor: maximise the summed overlap (coupled torsions share modes)
_, cols = linear_sum_assignment(-np.array(OV))
for (key, (r, b, c, top, th, e)), ov, k in zip(info.items(), OV, cols):
    k1 = int(np.argmax(ov))
    rows.append(f"| {r['label']} | {freqs[k]:.1f} | {ov[k]:.2f} | {freqs[k1]:.1f}, {ov[k1]:.2f} | "
                f"{paper[key] if paper[key] else '—'} |")
    rot_json.append({"label": r["label"], "axis": [b + 1, c + 1], "sigma": r["sigma"],
                     "frequency": round(float(freqs[k]), 2),
                     "inertia": round(reduced_moment(sym, xyz, (b, c), top, 3), 3),
                     "theta_deg": (th - th[0]).round(1).tolist(), "energy": e.round(5).tolist()})

with open(EX / "C.xyz", "w") as fh:
    fh.write(f"{len(sym)}\nstructure C, CH3-CHCl-CH2-CHCl radical, UB3LYP/CBSB7 (Psi4), this work\n")
    for s, p in zip(sym, xyz):
        fh.write(f"{s:2s} {p[0]:12.6f} {p[1]:12.6f} {p[2]:12.6f}\n")
species = {"label": "C: CH3-CHCl-CH2-CHCl radical, UB3LYP/CBSB7", "symbols": sym,
           "coords": xyz.round(6).tolist(), "frequencies": freqs.round(2).tolist(),
           "multiplicity": 2, "sigma_ext": 1, "scale": SCOTT_RADOM_B3LYP_CBSB7,
           "rotors": rot_json,
           # electronic energy: needed by `hr1d reaction` and by gaussian_check.py
           "energy_hartree": load_json("data/structures/C_b3lyp_cbsb7.json")["energy_hartree"]}
(EX / "species_C.json").write_text(json.dumps(species, indent=1))
write_table("rotor_mode_assignment.md", "\n".join(rows) + "\n")
