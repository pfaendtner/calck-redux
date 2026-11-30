"""Re-optimise a transition state with one dihedral frozen ("re-optimised TS"
points of Fig. 4).  geomeTRIC cannot combine a saddle-point search with
constraints, so this one job type uses Psi4's native optimiser (optking):
RS-I-RFO with the dihedral frozen and a full Hessian computed at the start.

usage: python qm/reopt_ts_point.py A 60 [--method b3lyp --basis cbsb7 --threads 4]
Starts from the corresponding point of the frozen-TS scan; the result is
stored in data/scans/TS<A|B>_<method>_<basis>_reoptTS_points.json.
"""
import argparse, json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import driver
from driver import ROOT
from hr1d.inertia import dihedral

ap = argparse.ArgumentParser()
ap.add_argument("which", help="A, B or B2 (scan file prefix TS<which>)")
ap.add_argument("angle", type=float)
ap.add_argument("--method", default="b3lyp")
ap.add_argument("--basis", default="cbsb7")
ap.add_argument("--threads", type=int, default=4)
a = ap.parse_args()

import psi4
fro = driver.load(ROOT / "data" / "scans" / f"TS{a.which}_b3lyp_cbsb7_frozenTS_s30.json")
pt = min(fro["points"], key=lambda p: abs(p["theta_deg"] - a.angle))
dih = fro["dihedral_atoms_1based"]
tag = f"TS{a.which}_{a.method}_{a.basis}"
name = f"{tag}_reoptTS@{a.angle:g}"
outdir = ROOT / "qm" / "runs" / name
driver._setup(psi4, outdir / "output.dat", a.method, a.basis, fro["mult"], a.threads, "6 GB",
              {"soscf": True})
psi4.set_options({"opt_type": "ts", "full_hess_every": 0, "geom_maxiter": 60,
                  "frozen_dihedral": " ".join(str(i) for i in dih), "g_convergence": "gau"})
mol = driver._molecule(psi4, fro["symbols"], pt["coords"], fro["charge"], fro["mult"], a.basis)
with driver.Timer() as tm:
    e, wfn = psi4.optimize(a.method, molecule=mol, return_wfn=True)
xyz = driver._coords(mol)
psi4.core.clean()
out = ROOT / "data" / "scans" / f"{tag}_reoptTS_points.json"
rec = json.loads(out.read_text()) if out.exists() else {"name": out.stem, "dihedral_atoms_1based": dih, "points": {}}
rec["points"][f"{a.angle:g}"] = {
    "theta_deg": a.angle, "energy_hartree": float(e), "coords": xyz.tolist(),
    "dihedral_deg": dihedral(xyz, *[i - 1 for i in dih]),
    "start_dihedral_deg": dihedral(np.array(pt["coords"]), *[i - 1 for i in dih]),
    "wall_s": tm.wall, "cpu_s": tm.cpu, "threads": a.threads}
out.write_text(json.dumps(rec, indent=1))
driver._ledger({"job": name, "kind": "ts-opt-constrained", "method": a.method, "basis": a.basis,
                "natom": len(fro["symbols"]), "wall_s": round(tm.wall, 2), "cpu_s": round(tm.cpu, 2),
                "threads": a.threads})
print(name, "E =", e, "wall", round(tm.wall), "s", flush=True)
