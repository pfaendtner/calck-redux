"""From a SMILES string to thermochemistry.

A *library* is a directory with one sub-directory per species:

    <lib>/<name>/meta.json            SMILES, charge, multiplicity, rotors, level of theory
    <lib>/<name>/<name>_optfreq.gjf   Gaussian inputs (backend "g16"), run by you
    <lib>/<name>/<name>_scan1.gjf ...
    <lib>/<name>/run_g16.sh           batch script
    <lib>/<name>/species.json         the result, read by `hr1d species` / `hr1d reaction`

Steps:  prepare()  SMILES -> 3-D structure, rotors, input files
        collect()  log files -> species.json
        run_psi4() does both ends locally with Psi4 instead of Gaussian

RDKit is needed for prepare(); collect() needs only the files.
"""
from __future__ import annotations

import hashlib
import json
import re
from pathlib import Path

import numpy as np

from .assign import build_species
from .species import SCOTT_RADOM_B3LYP_CBSB7

SLURM = """#!/bin/bash
#SBATCH --job-name={name}
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task={nproc}
#SBATCH --time={hours}:00:00
#SBATCH --output={name}.%j.out
{extra}
# Written by hr1d.  Edit the module line for your cluster.
{module}
export GAUSS_SCRDIR=${{GAUSS_SCRDIR:-${{TMPDIR:-/tmp}}}}
cd "${{SLURM_SUBMIT_DIR:-$(dirname "$0")}}"
{body}
"""
LSF = """#!/bin/bash
#BSUB -J {name}
#BSUB -n {nproc}
#BSUB -R "span[hosts=1]"
#BSUB -W {hours}:00
#BSUB -o {name}.%J.out
{extra}
# Written by hr1d.  Edit the module line for your cluster.
{module}
{body}
"""
BODY = """{exe} < {name}_optfreq.gjf > {name}_optfreq.log || exit 1
for f in {name}_scan*.gjf; do
    [ -e "$f" ] || continue
    {exe} < "$f" > "${{f%.gjf}}.log"
done"""


def _rdkit():
    try:
        from rdkit import Chem
        from rdkit.Chem import AllChem, rdMolDescriptors
    except ImportError as e:      # pragma: no cover
        raise SystemExit("this command needs RDKit (conda install -c conda-forge rdkit)") from e
    return Chem, AllChem, rdMolDescriptors


def default_name(smiles: str) -> str:
    Chem, _, rd = _rdkit()
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"cannot parse SMILES {smiles!r}")
    can = Chem.MolToSmiles(mol)
    return f"{rd.CalcMolFormula(mol).replace('+', 'p').replace('-', 'm')}_{hashlib.sha1(can.encode()).hexdigest()[:6]}"


def from_smiles(smiles: str, n_conformers: int = 30, seed: int = 7) -> dict:
    """3-D structure (lowest MMFF/UFF conformer), charge, multiplicity and
    rotor definitions for a SMILES string.  Atom order: heavy atoms as in the
    SMILES, then hydrogens."""
    Chem, AllChem, rd = _rdkit()
    mol0 = Chem.MolFromSmiles(smiles)
    if mol0 is None:
        raise ValueError(f"cannot parse SMILES {smiles!r}")
    mol = Chem.AddHs(mol0)
    ids = list(AllChem.EmbedMultipleConfs(mol, n_conformers, randomSeed=seed))
    if not ids:
        raise ValueError(f"could not build a 3-D structure for {smiles!r}")
    if AllChem.MMFFHasAllMoleculeParams(mol):
        res = AllChem.MMFFOptimizeMoleculeConfs(mol, maxIters=2000)
    else:
        res = AllChem.UFFOptimizeMoleculeConfs(mol, maxIters=2000)
    best = ids[int(np.argmin([e for _, e in res]))]
    xyz = mol.GetConformer(best).GetPositions()
    sym = [a.GetSymbol() for a in mol.GetAtoms()]
    n_rad = sum(a.GetNumRadicalElectrons() for a in mol.GetAtoms())
    rank = list(Chem.CanonicalRankAtoms(mol, breakTies=False))
    rotors = []
    for bond in mol.GetBonds():
        i, j = bond.GetBeginAtom(), bond.GetEndAtom()
        if (bond.GetBondType() != Chem.BondType.SINGLE or bond.IsInRing()
                or i.GetDegree() < 2 or j.GetDegree() < 2):
            continue
        # no rotor about a bond to a linear (sp) centre such as -C#N or -C#CH
        if any(a.GetHybridization() == Chem.HybridizationType.SP for a in (i, j)):
            continue

        def pick(a, other):
            nb = [n for n in a.GetNeighbors() if n.GetIdx() != other.GetIdx()]
            return sorted(nb, key=lambda n: (-n.GetAtomicNum(), n.GetIdx()))[0].GetIdx()

        def local_sigma(a, other):
            nb = [n.GetIdx() for n in a.GetNeighbors() if n.GetIdx() != other.GetIdx()]
            return len(nb) if len(nb) >= 2 and len({rank[k] for k in nb}) == 1 else 1

        rotors.append({"dihedral": [pick(i, j) + 1, i.GetIdx() + 1, j.GetIdx() + 1, pick(j, i) + 1],
                       # periodicity of the torsional potential: ethane 3, toluene 6
                       "sigma": int(np.lcm(local_sigma(i, j), local_sigma(j, i))),
                       "label": f"{i.GetSymbol()}{i.GetIdx() + 1}-{j.GetSymbol()}{j.GetIdx() + 1}"})
    return {"smiles": smiles, "canonical_smiles": Chem.MolToSmiles(mol0),
            "formula": rd.CalcMolFormula(mol0), "symbols": sym, "coords": xyz.tolist(),
            "charge": Chem.GetFormalCharge(mol0), "mult": n_rad + 1, "rotors": rotors}


def prepare(smiles: str, lib, name: str | None = None, method="B3LYP", basis="CBSB7",
            step=30.0, nproc=8, mem="8GB", hours=24, scheduler="slurm",
            module="module load gaussian", exe="g16", sbatch_extra="",
            backend="g16", skip_rotors=()) -> Path:
    """Create <lib>/<name>/ with meta.json and (backend g16) Gaussian inputs."""
    from .gaussian import optfreq_input, scan_input
    meta = from_smiles(smiles)
    name = name or default_name(smiles)
    d = Path(lib) / name
    d.mkdir(parents=True, exist_ok=True)
    meta["rotors"] = [r for k, r in enumerate(meta["rotors"], 1) if k not in set(skip_rotors)]
    meta.update({"name": name, "method": method, "basis": basis, "step_deg": step, "backend": backend})
    (d / "meta.json").write_text(json.dumps(meta, indent=1))
    if backend == "g16":
        kw = dict(charge=meta["charge"], mult=meta["mult"], method=method, basis=basis,
                  nproc=nproc, mem=mem, title=f"{name} ({meta['canonical_smiles']})")
        (d / f"{name}_optfreq.gjf").write_text(optfreq_input(name, meta["symbols"], meta["coords"], **kw))
        for k, r in enumerate(meta["rotors"], 1):
            (d / f"{name}_scan{k}.gjf").write_text(scan_input(name, f"scan{k}", r["dihedral"], step=step, **kw))
        tmpl = SLURM if scheduler == "slurm" else LSF
        (d / "run_g16.sh").write_text(tmpl.format(name=name, nproc=nproc, hours=hours, module=module,
                                                  extra=sbatch_extra, body=BODY.format(exe=exe, name=name)))
    return d


def _scale_for(meta, scale):
    if scale == "none":
        return {}
    if scale == "b3lyp-cbsb7" or (scale == "auto" and meta.get("method", "").lower() == "b3lyp"
                                  and meta.get("basis", "").lower() == "cbsb7"):
        return dict(SCOTT_RADOM_B3LYP_CBSB7)
    return {}


def collect(d, scale="auto", strict=True) -> tuple[dict | None, list[str]]:
    """Build <d>/species.json from the outputs present.  Returns (species
    dict or None, messages).  With ``strict`` a missing or failed scan is an
    error; otherwise that rotor stays a harmonic oscillator."""
    d = Path(d)
    meta = json.loads((d / "meta.json").read_text())
    name, msgs = meta["name"], []
    if (d / "psi4_freq.json").exists():
        freq = json.loads((d / "psi4_freq.json").read_text())
        scans_raw = [json.loads(p.read_text()) if p.exists() else None
                     for p in (d / f"psi4_scan{k}.json" for k in range(1, len(meta["rotors"]) + 1))]
    else:
        from .gaussian import parse_log, parse_scan
        log = d / f"{name}_optfreq.log"
        if not log.exists():
            return None, [f"{log} not found: run the Gaussian jobs in {d} first (run_g16.sh)"]
        freq = parse_log(log)
        if freq["error_termination"] or freq["normal_termination"] < 2 or len(freq["frequencies"]) == 0:
            return None, [f"{log}: optimisation/frequency job did not finish normally"]
        scans_raw = []
        for k in range(1, len(meta["rotors"]) + 1):
            p = d / f"{name}_scan{k}.log"
            try:
                s = parse_scan(p) if p.exists() else None
            except ValueError as e:
                msgs.append(str(e)); s = None
            if s and not s["complete"]:
                msgs.append(f"{p.name}: {len(s['theta_deg'])} of {s['n_steps_requested'] + 1} scan "
                            f"points converged; scan not used")
                s = None
            scans_raw.append(s)
    if list(freq["symbols"]) != list(meta["symbols"]):
        return None, ["atom order in the output differs from meta.json"]
    scans = []
    for r, s in zip(meta["rotors"], scans_raw):
        if s is None:
            msgs.append(f"rotor {r['label']}: no usable scan" + ("" if strict else "; left harmonic"))
            if strict:
                return None, msgs
            continue
        scans.append({**r, "theta_deg": s["theta_deg"], "energy_hartree": s["energy_hartree"]})
    freq = dict(freq, mult=meta["mult"])
    sp = build_species(freq, scans, label=f"{meta['canonical_smiles']} ({meta['method']}/{meta['basis']})",
                       scale=_scale_for(meta, scale), messages=msgs)
    sp["smiles"] = meta["canonical_smiles"]
    (d / "species.json").write_text(json.dumps(sp, indent=1))
    return sp, msgs


def ensure(smiles: str, lib, backend="g16", scale="auto", threads=4, **prep) -> tuple[Path | None, list[str]]:
    """species.json for a SMILES, doing whatever can be done now.  Returns
    (path or None, messages); None means jobs still have to be run."""
    lib = Path(lib)
    index = json.loads((lib / "index.json").read_text()) if (lib / "index.json").exists() else {}
    Chem, _, _ = _rdkit()
    can = Chem.MolToSmiles(Chem.MolFromSmiles(smiles))
    d = lib / index[can] if can in index and (lib / index[can] / "meta.json").exists() else None
    if d is None:                       # an entry made by hand with `smiles prepare --name ...`
        for mp in sorted(lib.glob("*/meta.json")):
            if json.loads(mp.read_text()).get("canonical_smiles") == can:
                d = mp.parent
                break
    if d is None:
        d = prepare(smiles, lib, backend=backend, **prep)
        index[can] = d.name
        (lib / "index.json").write_text(json.dumps(index, indent=1))
    if (d / "species.json").exists():
        return d / "species.json", []
    if backend == "psi4" and not (d / "psi4_freq.json").exists():
        from .psi4_backend import run
        run(d, threads=threads)
    sp, msgs = collect(d, scale=scale)
    if sp is None:
        return None, msgs + [f"{can}: inputs are in {d}"]
    return d / "species.json", msgs


def parse_reaction(text: str) -> tuple[list[str], list[str]]:
    """'A.B>>C' or 'A + B -> C' (SMILES) to (reactants, products)."""
    m = re.split(r"\s*(?:>>|->|=>)\s*", text.strip())
    if len(m) != 2:
        raise ValueError("write the reaction as 'A.B>>C' or 'A + B -> C' with SMILES")

    def side(s):
        return [x for x in re.split(r"\s+\+\s+|\.", s.strip()) if x]

    return side(m[0]), side(m[1])


def check_balance(reactants, products):
    Chem, _, _ = _rdkit()

    def count(smis):
        c, q = {}, 0
        for s in smis:
            mol = Chem.AddHs(Chem.MolFromSmiles(s))
            q += Chem.GetFormalCharge(mol)
            for a in mol.GetAtoms():
                c[a.GetSymbol()] = c.get(a.GetSymbol(), 0) + 1
        return c, q

    a, b = count(reactants), count(products)
    if a != b:
        raise ValueError(f"reaction is not balanced: {a[0]} charge {a[1]} -> {b[0]} charge {b[1]}")
