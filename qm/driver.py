"""Psi4 driver for the electronic-structure steps of the 1-DHR workflow.

Everything the reproduction needs from electronic structure goes through this
file so that every number has one code path and one ledger entry:

    optimize   full (or constrained / saddle-point) geometry optimisation
    scan       relaxed 1-D torsional scan (constrained optimisation per angle)
    freq       harmonic frequencies

Results are written as JSON under data/, raw Psi4 output under qm/runs/, and
one line per job is appended to resources/compute_ledger.jsonl.

Run inside the ``hr1d`` conda environment:  python qm/driver.py --help
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import platform
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from hr1d.constants import HARTREE_KCAL  # noqa: E402
from hr1d.inertia import dihedral, find_top, rotate_top  # noqa: E402

LEDGER = Path(os.environ.get("HR1D_LEDGER", ROOT / "resources" / "compute_ledger.jsonl"))

# CBSB7 = 6-311G(2d,d,p): 2d on second-row atoms, d on first-row atoms, p on H.
BASIS_BLOCKS = {
    "cbsb7": "assign 6-311G**\nassign cl 6-311G(2d)\n",
    "6-31g(d)": "assign 6-31G*\n",
    "3-21g": "assign 3-21G\n",
}
# Any other basis is passed to Psi4 by its library name (e.g. "6-311+G(2df,p)").


def _setup(psi4, outfile: Path, method: str, basis: str, mult: int,
           threads: int, memory: str, extra: dict | None):
    outfile.parent.mkdir(parents=True, exist_ok=True)
    psi4.core.set_output_file(str(outfile), True)   # append
    psi4.set_num_threads(threads)
    psi4.set_memory(memory)
    psi4.core.clean_options()
    opts = {
        "reference": "uhf" if mult > 1 else "rhf",
        "scf_type": "df",
        "guess": "sad",
        "e_convergence": 1e-8,
        "d_convergence": 1e-7,
        "maxiter": 200,
        "geom_maxiter": 150,
    }
    if method.lower().startswith("b3lyp"):      # also b3lyp-d3zero etc.
        opts["reference"] = "uks" if mult > 1 else "rks"
    if basis.lower() not in BASIS_BLOCKS:
        opts["basis"] = basis
    if method.lower() == "mp2":
        opts["mp2_type"] = "df"
        opts["freeze_core"] = True
    if extra:
        opts.update(extra)
    psi4.set_options(opts)


def _molecule(psi4, symbols, coords, charge, mult, basis):
    lines = [f"{charge} {mult}"]
    lines += [f"{s} {x:.10f} {y:.10f} {z:.10f}" for s, (x, y, z) in zip(symbols, coords)]
    lines += ["symmetry c1", "no_reorient", "no_com", "units angstrom"]
    mol = psi4.geometry("\n".join(lines))
    if basis.lower() in BASIS_BLOCKS:
        psi4.basis_helper(BASIS_BLOCKS[basis.lower()],
                          name=basis.lower().replace("(", "_").replace(")", "_").replace("-", ""))
    return mol


def _coords(mol):
    from hr1d.constants import BOHR
    return np.array(mol.geometry().to_array()) * BOHR


def _ledger(entry: dict):
    LEDGER.parent.mkdir(exist_ok=True)
    entry.setdefault("host", platform.processor() or platform.machine())
    entry.setdefault("timestamp", time.strftime("%Y-%m-%dT%H:%M:%S"))
    with open(LEDGER, "a") as fh:
        fh.write(json.dumps(entry) + "\n")


class Timer:
    def __enter__(self):
        self.w0 = time.time()
        t = os.times()
        self.c0 = t.user + t.system + t.children_user + t.children_system
        return self

    def __exit__(self, *a):
        t = os.times()
        self.wall = time.time() - self.w0
        self.cpu = t.user + t.system + t.children_user + t.children_system - self.c0


def optimize(name, symbols, coords, charge=0, mult=1, method="b3lyp",
             basis="cbsb7", frozen_dihedrals=(), frozen_distances=(),
             frozen_bends=(), ts=False, threads=4, memory="4 GB",
             full_hess_every=None, extra=None, outdir=None, ledger_tag=None,
             optimizer_keywords=None, hessian_file=None):
    """Optimise a geometry; atom indices in constraints are 1-based (Psi4)."""
    import psi4
    outdir = Path(outdir or ROOT / "qm" / "runs" / name)
    _setup(psi4, outdir / "output.dat", method, basis, mult, threads, memory, extra)
    # geomeTRIC (TRIC internal coordinates) with Gaussian-default convergence
    # criteria; Psi4's native optking proved erratic for these floppy radicals.
    freeze = ([{"type": "dihedral", "indices": [i - 1 for i in d]} for d in frozen_dihedrals]
              + [{"type": "distance", "indices": [i - 1 for i in d]} for d in frozen_distances]
              + [{"type": "angle", "indices": [i - 1 for i in d]} for d in frozen_bends])
    okw = {"convergence_set": "GAU", "coordsys": "tric"}
    if freeze:
        okw["constraints"] = {"freeze": freeze}
    if ts:
        # the Psi4 wrapper cannot compute Hessians itself: supply one from frequencies()
        if hessian_file is None:
            raise ValueError("TS optimisation needs hessian_file (see frequencies())")
        okw.update({"transition": True, "hessian": f"file:{hessian_file}", "frequency": False})
    if optimizer_keywords:
        okw.update(optimizer_keywords)
    mol = _molecule(psi4, symbols, coords, charge, mult, basis)
    logf = outdir / "output.dat"
    off = logf.stat().st_size if logf.exists() else 0
    with Timer() as tm:
        energy, wfn = psi4.optimize(method, molecule=mol, return_wfn=True,
                                    engine="geometric", optimizer_keywords=okw)
    psi4.core.flush_outfile()
    with open(logf) as fh:
        fh.seek(off)
        nsteps = fh.read().count("Total Energy =")
    hist = {"energy": [0.0] * nsteps}
    xyz = _coords(mol)
    nbf = wfn.basisset().nbf()
    psi4.core.clean()
    res = {"name": name, "method": method, "basis": basis, "charge": charge,
           "mult": mult, "energy_hartree": float(energy), "symbols": list(symbols),
           "coords": xyz.tolist(), "n_opt_steps": len(hist["energy"]),
           "wall_s": tm.wall, "cpu_s": tm.cpu, "threads": threads, "nbf": nbf,
           "ts": bool(ts)}
    _ledger({"job": ledger_tag or name, "kind": "ts-opt" if ts else "opt",
             "method": method, "basis": basis, "nbf": nbf, "natom": len(symbols),
             "n_opt_steps": res["n_opt_steps"], "wall_s": round(tm.wall, 2),
             "cpu_s": round(tm.cpu, 2), "threads": threads})
    return res


def frequencies(name, symbols, coords, charge=0, mult=1, method="b3lyp",
                basis="cbsb7", threads=4, memory="4 GB", extra=None):
    import psi4
    outdir = ROOT / "qm" / "runs" / name
    _setup(psi4, outdir / "output.dat", method, basis, mult, threads, memory, extra)
    mol = _molecule(psi4, symbols, coords, charge, mult, basis)
    with Timer() as tm:
        e, wfn = psi4.frequency(method, molecule=mol, return_wfn=True)
    freqs = np.array(wfn.frequencies().to_array())
    modes = wfn.frequency_analysis["x"].data  # Cartesian displacements (unweighted)
    hfile = ROOT / "data" / "hessians" / f"{name}.txt"
    hfile.parent.mkdir(parents=True, exist_ok=True)
    np.savetxt(hfile, np.array(wfn.hessian().to_array()))   # Eh/bohr^2, Cartesian
    psi4.core.clean()
    _ledger({"job": name, "kind": "freq", "method": method, "basis": basis,
             "natom": len(symbols), "wall_s": round(tm.wall, 2),
             "cpu_s": round(tm.cpu, 2), "threads": threads})
    return {"name": name, "method": method, "basis": basis,
            "energy_hartree": float(e), "symbols": list(symbols),
            "coords": np.asarray(coords).tolist(), "frequencies_cm": freqs.tolist(),
            "normal_modes_cart": np.asarray(modes).T.tolist(),
            "hessian_file": str(hfile.relative_to(ROOT)), "charge": charge, "mult": mult,
            "wall_s": tm.wall, "cpu_s": tm.cpu}


def scan(name, start: dict, dihedral_atoms, step_deg, n_steps=None,
         method=None, basis=None, frozen_distances=(), frozen_bends=(),
         extra_frozen_dihedrals=(), ts=False, threads=4, memory="4 GB",
         extra=None, top=None, hessian_file=None, accept_unknown_legacy=False):
    """Relaxed scan of dihedral ``dihedral_atoms`` (1-based a-b-c-d).

    Starts from the optimised structure ``start`` (theta = 0), rotates the top
    on the ``c`` side rigidly by ``step_deg`` and re-optimises with the
    dihedral frozen, for a full 360 degrees (``n_steps`` None) or for
    ``n_steps`` steps.  Restartable: completed points in
    data/scans/<name>.json are skipped, provided

    * the file records the same scan as the one now asked for (level,
      molecule, dihedral, step, top, constraints, optimiser options, supplied
      Hessian and starting structure; each list of constraints compares as a
      sorted list, so the order of the constraints is free but a constraint
      given twice is not the same as given once, and the atom order inside
      one constraint is kept), and
    * every stored point is sound: its angle, a finite energy, finite
      coordinates for every atom, and, when the file has ``relative_kcal``,
      relative energies that follow from the point energies.  That list is
      derived data: a file without it is not refused, and the record returned
      carries the list rebuilt from the point energies (the file itself is
      rewritten only when a point is added).

    A file written before the optimiser options and the Hessian were recorded
    does not say what they were.  It is returned as it is when it is complete;
    points are added to it only with ``accept_unknown_legacy`` (the record is
    then marked ``legacy_settings_unknown``).
    """
    out = ROOT / "data" / "scans" / f"{name}.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    method = method or start["method"]
    basis = basis or start["basis"]
    symbols = start["symbols"]
    a, b, c, d = [i - 1 for i in dihedral_atoms]
    if top is None:
        top = find_top((symbols, start["coords"]), c, b)
    if not (_real(step_deg) and step_deg):
        raise ValueError(f"step_deg must be finite and non-zero, got {step_deg}")
    # a negative step scans in the opposite direction; the count is positive either way
    if n_steps is None:                 # only None means "a whole turn" (0 is an error)
        whole = 360 / abs(step_deg)
        if abs(whole - round(whole)) > 1e-9:
            raise ValueError(f"360 deg is not a whole number of steps of {step_deg} deg; "
                             "give n_steps")
        n_steps = int(round(whole))
    elif not (_real(n_steps) and float(n_steps).is_integer() and n_steps >= 1):
        raise ValueError(f"n_steps must be a positive whole number, got {n_steps!r}")
    n_steps = int(n_steps)
    if n_steps * abs(step_deg) > 360 + 1e-6:
        raise ValueError(f"n_steps = {n_steps} with a step of {step_deg} deg is not within one turn")
    hsha = None if hessian_file is None else hashlib.sha256(Path(hessian_file).read_bytes()).hexdigest()
    # what identifies the scan, as written to and compared with the file
    want = {"method": method, "basis": basis, "symbols": list(symbols),
            "dihedral_atoms_1based": list(dihedral_atoms), "step_deg": step_deg,
            "charge": start["charge"], "mult": start["mult"], "ts": bool(ts),
            "top_1based": sorted(int(i) + 1 for i in top),
            "frozen_distances": [list(x) for x in frozen_distances],
            "frozen_bends": [list(x) for x in frozen_bends],
            "extra_frozen_dihedrals": [list(x) for x in extra_frozen_dihedrals],
            "extra": dict(extra) if extra else {}, "hessian_sha256": hsha}
    if out.exists():
        rec = json.loads(out.read_text())
        if not isinstance(rec, dict):
            raise ValueError(f"{out} is not a scan record")
        # resuming: the stored scan must be the one now requested.  Settings the file
        # does not record at all (files older than the setting) are unknown, not equal.
        unknown = [k for k in LEGACY_UNRECORDED if k not in rec]
        diff = {k: (rec.get(k), v) for k, v in want.items()
                if k not in unknown and _norm(k, rec.get(k)) != _norm(k, v)}
        if diff:
            raise ValueError(f"{out} exists but was made with different settings "
                             f"(stored, requested): {diff}. Use another name or move the file.")
        pts = rec.get("points")
        if not (isinstance(pts, list) and pts):
            raise ValueError(f"{out} holds no points; move the file to start this scan again.")
        # ... every point must be sound, and the points the unbroken prefix 0, step, 2 step, ...
        for k, p in enumerate(pts):
            if not isinstance(p, dict):
                raise ValueError(f"{out}: stored point {k} is not a record")
            th, en = p.get("theta_deg"), p.get("energy_hartree")
            if not (_real(th) and abs(th - k * step_deg) <= 1e-6):
                raise ValueError(f"{out}: stored point {k} is at {th} deg, expected "
                                 f"{k * step_deg} deg; the file is not a prefix of this scan.")
            if not _real(en):
                raise ValueError(f"{out}: stored point {k} has no finite energy ({en!r})")
            try:
                xyz = np.asarray(p.get("coords"), float)
            except (TypeError, ValueError):
                xyz = np.empty(0)
            if xyz.shape != (len(symbols), 3) or not np.all(np.isfinite(xyz)):
                raise ValueError(f"{out}: stored point {k} does not hold finite coordinates "
                                 f"for {len(symbols)} atoms")
        if "relative_kcal" in rec:
            rel = rec["relative_kcal"]
            e0 = pts[0]["energy_hartree"]
            if not (isinstance(rel, list) and len(rel) == len(pts) and all(_real(x) for x in rel)
                    and max(abs(x - (p["energy_hartree"] - e0) * HARTREE_KCAL)
                            for x, p in zip(rel, pts)) <= 1e-6):
                raise ValueError(f"{out}: the stored relative energies do not follow from the "
                                 "point energies; the file has been altered or is damaged.")
        else:       # derived data that the file does not hold: rebuilt, never invented
            e0 = pts[0]["energy_hartree"]
            rec["relative_kcal"] = [(p["energy_hartree"] - e0) * HARTREE_KCAL for p in pts]
        if len(pts) > n_steps + 1:
            raise ValueError(f"{out} holds more points ({len(pts)}) than this scan asks for "
                             f"({n_steps + 1}); use another name or ask for the stored length.")
        # ... and it must have started from the structure now given
        dx = np.abs(np.asarray(pts[0]["coords"], float) - np.asarray(start["coords"], float)).max()
        de = abs(pts[0]["energy_hartree"] - start["energy_hartree"])
        if not (dx <= 1e-6 and de <= 1e-8):
            raise ValueError(f"{out} was made from a different start structure (largest coordinate "
                             f"difference {dx:.2e} A, energy difference {de:.2e} hartree).")
        if unknown and len(pts) < n_steps + 1:
            if not accept_unknown_legacy:
                raise ValueError(
                    f"{out} does not record {' or '.join(LEGACY_UNRECORDED[k] for k in unknown)} "
                    "(it was written before they were stored), so it cannot be shown that new points "
                    "would be computed as the stored ones were. Pass accept_unknown_legacy=True to "
                    "continue it all the same, or use another name.")
            rec["legacy_settings_unknown"] = True
            for k in unknown:
                rec[k] = want[k]
    else:
        rec = {"name": name, "method": method, "basis": basis,
               "charge": start["charge"], "mult": start["mult"],
               "symbols": symbols, "dihedral_atoms_1based": list(dihedral_atoms),
               "axis_1based": [b + 1, c + 1], "top_1based": [i + 1 for i in top],
               "step_deg": step_deg, "ts": bool(ts),
               "frozen_distances": [list(x) for x in frozen_distances],
               "frozen_bends": [list(x) for x in frozen_bends],
               "extra_frozen_dihedrals": [list(x) for x in extra_frozen_dihedrals],
               "extra": dict(extra) if extra else {}, "hessian_sha256": hsha,
               "start_energy_hartree": start["energy_hartree"],
               "start_dihedral_deg": dihedral(start["coords"], a, b, c, d),
               "points": [{"theta_deg": 0.0, "energy_hartree": start["energy_hartree"],
                           "coords": start["coords"], "n_opt_steps": 0, "wall_s": 0.0}]}
    done = len(rec["points"])
    coords = np.array(rec["points"][-1]["coords"])
    for k in range(done, n_steps + 1):
        coords = rotate_top(coords, (b, c), top, step_deg)
        res = optimize(f"{name}", symbols, coords, start["charge"], start["mult"],
                       method, basis,
                       frozen_dihedrals=[dihedral_atoms, *extra_frozen_dihedrals],
                       frozen_distances=frozen_distances, frozen_bends=frozen_bends,
                       ts=ts, threads=threads, memory=memory, extra=extra,
                       hessian_file=hessian_file,
                       ledger_tag=f"{name}@{k * step_deg:g}")
        coords = np.array(res["coords"])
        rec["points"].append({
            "theta_deg": k * step_deg, "energy_hartree": res["energy_hartree"],
            "coords": res["coords"], "n_opt_steps": res["n_opt_steps"],
            "wall_s": res["wall_s"], "cpu_s": res["cpu_s"],
            "dihedral_deg": dihedral(coords, a, b, c, d)})
        e0 = rec["points"][0]["energy_hartree"]
        rec["relative_kcal"] = [(p["energy_hartree"] - e0) * HARTREE_KCAL for p in rec["points"]]
        out.write_text(json.dumps(rec, indent=1))
        print(f"{name} theta={k * step_deg:7.2f} dE={rec['relative_kcal'][-1]:8.4f} "
              f"kcal/mol steps={res['n_opt_steps']} wall={res['wall_s']:.1f}s", flush=True)
    return rec


#: Settings that scan files written before round 5 of the review do not record.
LEGACY_UNRECORDED = {"extra": "the optimiser options", "hessian_sha256": "the supplied Hessian"}


def _real(x) -> bool:
    """A finite real number (not a Boolean, not text)."""
    return (isinstance(x, (int, float, np.integer, np.floating)) and not isinstance(x, bool)
            and bool(np.isfinite(x)))


def _norm(key, value):
    """Form in which a stored and a requested scan setting are compared."""
    if key in ("method", "basis"):          # Psi4 names are case-insensitive
        return str(value).lower()
    if key == "top_1based":
        return sorted(value) if value is not None else None
    if key in ("frozen_distances", "frozen_bends", "extra_frozen_dihedrals"):
        # independent constraints: their order carries no meaning, the atom order
        # inside each one does
        return sorted([list(x) for x in value], key=repr) if value is not None else None
    if key == "extra":
        return value or {}
    return value


def load(path):
    return json.loads(Path(path).read_text())


def save(res, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(res, indent=1))


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = p.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("scan", help="relaxed dihedral scan from an optimised structure")
    s.add_argument("name")
    s.add_argument("start", help="JSON written by optimize")
    s.add_argument("--dihedral", type=int, nargs=4, required=True, help="1-based a b c d")
    s.add_argument("--step", type=float, required=True)
    s.add_argument("--method")
    s.add_argument("--basis")
    s.add_argument("--freeze-distance", type=int, nargs=2, action="append", default=[])
    s.add_argument("--freeze-bend", type=int, nargs=3, action="append", default=[])
    s.add_argument("--freeze-dihedral", type=int, nargs=4, action="append", default=[])
    s.add_argument("--ts", action="store_true")
    s.add_argument("--hessian", help="Cartesian Hessian file (required with --ts)")
    s.add_argument("--threads", type=int, default=4)
    o = sub.add_parser("opt", help="optimise the geometry in a JSON/xyz record")
    o.add_argument("name")
    o.add_argument("start")
    o.add_argument("--method", default="b3lyp")
    o.add_argument("--basis", default="cbsb7")
    o.add_argument("--ts", action="store_true")
    o.add_argument("--hessian")
    o.add_argument("--freeze-distance", type=int, nargs=2, action="append", default=[])
    o.add_argument("--threads", type=int, default=4)
    o.add_argument("--out")
    f = sub.add_parser("freq", help="harmonic frequencies")
    f.add_argument("name")
    f.add_argument("start")
    f.add_argument("--method", default="b3lyp")
    f.add_argument("--basis", default="cbsb7")
    f.add_argument("--threads", type=int, default=4)
    f.add_argument("--out")
    a = p.parse_args(argv)
    st = load(a.start)
    if a.cmd == "scan":
        scan(a.name, st, a.dihedral, a.step, method=a.method, basis=a.basis,
             frozen_distances=a.freeze_distance, frozen_bends=a.freeze_bend,
             extra_frozen_dihedrals=a.freeze_dihedral, ts=a.ts, threads=a.threads,
             hessian_file=a.hessian)
    elif a.cmd == "opt":
        r = optimize(a.name, st["symbols"], st["coords"], st.get("charge", 0),
                     st.get("mult", 1), a.method, a.basis, ts=a.ts, threads=a.threads,
                     frozen_distances=a.freeze_distance, hessian_file=a.hessian)
        save(r, a.out or ROOT / "data" / "structures" / f"{a.name}.json")
    elif a.cmd == "freq":
        r = frequencies(a.name, st["symbols"], st["coords"], st.get("charge", 0),
                        st.get("mult", 1), st.get("method", a.method), st.get("basis", a.basis),
                        threads=a.threads)
        save(r, a.out or ROOT / "data" / "freqs" / f"{a.name}.json")


if __name__ == "__main__":
    main()
