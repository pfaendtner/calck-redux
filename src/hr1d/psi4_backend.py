"""Local backend: run the optimisation, frequencies and relaxed scans of one
library entry with Psi4 (density-fitted) and geomeTRIC, instead of Gaussian.

Writes psi4_freq.json and psi4_scan<k>.json next to meta.json; these are read
by hr1d.smiles.collect().  A scan record holds the energy and the geometry of
every point.  Restartable: finished pieces are skipped.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np

from .constants import BOHR
from .inertia import find_top, rotate_top

# The CBSB7 basis of the CBS-QB3 method: 6-311G(2d,d,p).
BASIS_BLOCKS = {"cbsb7": "assign 6-311G**\nassign cl 6-311G(2d)\nassign s 6-311G(2d)\n"
                         "assign p 6-311G(2d)\nassign si 6-311G(2d)\nassign al 6-311G(2d)\n"}


def _setup(psi4, d, meta, threads, memory):
    psi4.core.set_output_file(str(d / "psi4_output.dat"), True)
    psi4.set_num_threads(threads)
    psi4.set_memory(memory)
    psi4.core.clean_options()
    dft = meta["method"].lower() not in ("hf", "scf", "mp2")
    opts = {"reference": ("uks" if dft else "uhf") if meta["mult"] > 1 else ("rks" if dft else "rhf"),
            "scf_type": "df", "e_convergence": 1e-8, "d_convergence": 1e-7, "maxiter": 200}
    if meta["mult"] > 1:
        opts["soscf"] = True
    if meta["basis"].lower() not in BASIS_BLOCKS:
        opts["basis"] = meta["basis"]
    if meta["method"].lower() == "mp2":
        opts.update({"mp2_type": "df", "freeze_core": True})
    psi4.set_options(opts)


def _mol(psi4, meta, coords):
    lines = [f"{meta['charge']} {meta['mult']}"]
    lines += [f"{s} {x:.10f} {y:.10f} {z:.10f}" for s, (x, y, z) in zip(meta["symbols"], coords)]
    lines += ["symmetry c1", "no_reorient", "no_com", "units angstrom"]
    mol = psi4.geometry("\n".join(lines))
    b = meta["basis"].lower()
    if b in BASIS_BLOCKS:
        present = {s.lower() for s in meta["symbols"]}
        block = "\n".join(ln for ln in BASIS_BLOCKS[b].splitlines()
                          if len(ln.split()) == 2 or ln.split()[1] in present)
        psi4.basis_helper(block, name=b)
    return mol


def _optimize(psi4, meta, coords, frozen_dihedral=None):
    okw = {"convergence_set": "GAU", "coordsys": "tric"}
    if frozen_dihedral:
        okw["constraints"] = {"freeze": [{"type": "dihedral",
                                          "indices": [i - 1 for i in frozen_dihedral]}]}
    mol = _mol(psi4, meta, coords)
    e = psi4.optimize(meta["method"], molecule=mol, engine="geometric", optimizer_keywords=okw)
    xyz = np.array(mol.geometry().to_array()) * BOHR
    psi4.core.clean()
    return float(e), xyz


def run(d, threads: int = 4, memory: str = "4 GB", log=print):
    d = Path(d)
    # checked before Psi4 is loaded or set up: what a collection of this entry would
    # refuse (meta.json, the identity of the molecule, records already there) is a
    # reason not to compute in it
    from .smiles import run_problems
    bad = run_problems(d)
    if bad:
        raise ValueError(f"no Psi4 calculation is started in {d}: " + "; ".join(bad))
    meta = json.loads((d / "meta.json").read_text())
    # this backend works only in its own entries
    if meta.get("backend") != "psi4":
        raise ValueError(
            f"{d} is not a Psi4 entry (meta.json names the backend {meta.get('backend')!r}"
            + ("; it was prepared for Gaussian" if meta.get("backend") == "g16" else
               "; if it is one, written by hand or by an early version, add \"backend\": \"psi4\" "
               "to meta.json" if meta.get("backend") is None else "")
            + "). No Psi4 calculation is started in it: records of two programs are not mixed. "
            "Prepare a Psi4 entry in another library directory: "
            "hr1d smiles prepare SMILES --backend psi4 --lib OTHER_DIRECTORY")
    logs = sorted(p.name for p in d.glob("*.log"))
    if logs:
        raise ValueError(f"{d} holds Gaussian output ({', '.join(logs[:3])}); no Psi4 calculation "
                         "is started in it")
    import psi4
    fp = d / "psi4_freq.json"
    if fp.exists():
        freq = json.loads(fp.read_text())
    else:
        _setup(psi4, d, meta, threads, memory)
        log(f"{meta['name']}: optimising ({meta['method']}/{meta['basis']}, Psi4)")
        if len(meta["symbols"]) > 1:
            e, xyz = _optimize(psi4, meta, meta["coords"])
        else:                                   # an atom: energy only
            xyz = np.array(meta["coords"], float)
            e = psi4.energy(meta["method"], molecule=_mol(psi4, meta, xyz))
            psi4.core.clean()
        if len(meta["symbols"]) > 1:
            log(f"{meta['name']}: frequencies")
            mol = _mol(psi4, meta, xyz)
            e, wfn = psi4.frequency(meta["method"], molecule=mol, return_wfn=True)
            freqs = np.array(wfn.frequencies().to_array()).tolist()
            # rows = modes; Psi4 lists translations/rotations first: keep the vibrations
            modes = np.asarray(wfn.frequency_analysis["x"].data).T[-len(freqs):].tolist()
            psi4.core.clean()
        else:
            freqs, modes = [], []
        freq = {"symbols": meta["symbols"], "coords": xyz.tolist(), "energy_hartree": float(e),
                "frequencies": freqs, "modes": modes, "mult": meta["mult"], "program": "Psi4 " + psi4.__version__,
                "method": meta["method"], "basis": meta["basis"], "charge": meta["charge"]}
        fp.write_text(json.dumps(freq))
    for k, r in enumerate(meta["rotors"], 1):
        sp = d / f"psi4_scan{k}.json"
        if sp.exists():
            continue
        # a scan still to be made: its step was checked before anything was set up
        # (run_problems); an entry without rotors, or with every scan there, needs none
        step = float(meta["step_deg"])
        _setup(psi4, d, meta, threads, memory)
        a, b, c, _ = [i - 1 for i in r["dihedral"]]
        top = find_top((meta["symbols"], freq["coords"]), c, b)
        xyz, th, en = np.array(freq["coords"]), [0.0], [freq["energy_hartree"]]
        geoms = [xyz.tolist()]                  # the geometry of every point, the first
        for n in range(1, int(round(360 / step)) + 1):          # being the minimum itself
            e, xyz = _optimize(psi4, meta, rotate_top(xyz, (b, c), top, step), r["dihedral"])
            th.append(n * step); en.append(e); geoms.append(np.asarray(xyz, float).tolist())
            log(f"{meta['name']}: rotor {r['label']} {n * step:5.0f} deg  "
                f"{(e - en[0]) * 627.5095:7.3f} kcal/mol")
        # the scan names the calculation it belongs to and holds its geometries, so that
        # it can be checked later: the angles in theta_deg are labels, and the library
        # measures the dihedral in "coords" (Angstrom) against them
        sp.write_text(json.dumps({
            "theta_deg": th, "energy_hartree": en, "coords": geoms, "dihedral": list(r["dihedral"]),
            "step_deg": step, "method": meta["method"], "basis": meta["basis"],
            "charge": meta["charge"], "mult": meta["mult"],
            "freq_sha256": hashlib.sha256(fp.read_bytes()).hexdigest()}))
