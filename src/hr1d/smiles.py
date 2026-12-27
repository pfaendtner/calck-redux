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


#: Written next to species.json by collect(): what the species was built from.
PROVENANCE = "species.provenance.json"
PROVENANCE_SCHEMA = 2
#: verified   : every source record is present and agrees with meta.json in everything
#:              it states (molecule, state, level, scanned dihedral, grid)
#: partial    : as verified, but one or more rotors have no scan and stay harmonic
#:              (built with strict=False / --allow-missing)
#: unverified : nothing contradicts meta.json, but a record does not state its level or
#:              what it belongs to (written by an earlier version, or a route that
#:              cannot be read); built only with accept_unverified / --accept-unverified
STATUSES = ("verified", "partial", "unverified")


def _results(d: Path) -> list[str]:
    """Names of the result files in an entry (anything computed or built)."""
    if not d.is_dir():
        return []
    return sorted(p.name for p in d.iterdir()
                  if p.name in ("species.json", PROVENANCE) or p.suffix == ".log"
                  or p.name.startswith("psi4_"))


def prepare(smiles: str, lib, name: str | None = None, method="B3LYP", basis="CBSB7",
            step=30.0, nproc=8, mem="8GB", hours=24, scheduler="slurm",
            module="module load gaussian", exe="g16", sbatch_extra="",
            backend="g16", skip_rotors=()) -> Path:
    """Create <lib>/<name>/ with meta.json and (backend g16) Gaussian inputs.

    A directory that already holds results is never prepared again for anything
    else: not with other settings, and not when its meta.json is missing."""
    from .gaussian import optfreq_input, scan_input
    name = name or default_name(smiles)
    d = Path(lib) / name
    results = _results(d)
    if results and not (d / "meta.json").exists():
        raise ValueError(
            f"{d} holds results ({', '.join(results[:4])}{', ...' if len(results) > 4 else ''}) "
            "but no meta.json, so what they were computed for is not recorded. It is not "
            "prepared again. Use another --name or --lib, or move that directory away.")
    meta = from_smiles(smiles)
    d.mkdir(parents=True, exist_ok=True)
    meta["rotors"] = [r for k, r in enumerate(meta["rotors"], 1) if k not in set(skip_rotors)]
    meta.update({"name": name, "method": method, "basis": basis, "step_deg": step, "backend": backend})
    if (d / "meta.json").exists():
        old = json.loads((d / "meta.json").read_text())
        if results and _identity(old) != _identity(meta):
            diff = {k: (v, _identity(meta)[k]) for k, v in _identity(old).items()
                    if v != _identity(meta)[k]}
            raise ValueError(
                f"{d} already holds results ({', '.join(results[:4])}{', ...' if len(results) > 4 else ''}) "
                f"for an entry prepared with different settings (stored, requested): {diff}. "
                "Use another --name or --lib, or move that directory away.")
        if results:
            return d            # same entry, results present: leave every file as it is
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


def _identity(meta: dict) -> dict:
    """What makes a library entry the entry it is: molecule, state, model, scan step
    and rotor choice.  Method and basis compare without regard to case."""
    return {"canonical_smiles": meta.get("canonical_smiles"),
            "symbols": list(meta.get("symbols") or []),
            "charge": meta.get("charge"), "mult": meta.get("mult"),
            "method": str(meta.get("method", "")).lower(), "basis": str(meta.get("basis", "")).lower(),
            "backend": meta.get("backend"),
            "step_deg": None if meta.get("step_deg") is None else float(meta["step_deg"]),
            "rotors": [[list(r["dihedral"]), int(r.get("sigma", 1))] for r in meta.get("rotors") or []]}


def _sha256(path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def _backend_of(d: Path, meta: dict) -> str:
    b = meta.get("backend")
    if b in ("g16", "psi4"):
        return b
    return "psi4" if (d / "psi4_freq.json").exists() else "g16"    # meta.json without the field


def _expected_sources(d: Path, meta: dict, skip=()) -> list[Path]:
    """The source records an entry's species.json is built from: the frequency record
    and one scan per rotor (rotor labels in ``skip`` left out), of the entry's backend."""
    rot = [(k, r) for k, r in enumerate(meta.get("rotors") or [], 1) if r.get("label") not in set(skip)]
    if _backend_of(d, meta) == "psi4":
        return [d / "psi4_freq.json"] + [d / f"psi4_scan{k}.json" for k, _ in rot]
    name = meta["name"]
    return [d / f"{name}_optfreq.log"] + [d / f"{name}_scan{k}.log" for k, _ in rot]


def _source_files(d: Path, meta: dict) -> list[Path]:
    """The expected source records that are present."""
    return [p for p in _expected_sources(d, meta) if p.exists()]


def _route_level(route: str):
    """(method, basis) in lower case from a Gaussian route line, or None if no
    method/basis token can be read.  Parentheses are kept, so 6-31G(d,p) stays whole."""
    toks, cur, depth = [], "", 0
    for ch in route + " ":
        if ch == "(":
            depth += 1
        elif ch == ")":
            depth = max(0, depth - 1)
        if depth == 0 and (ch.isspace() or ch == ","):
            if cur:
                toks.append(cur)
            cur = ""
        else:
            cur += ch
    for tok in toks:
        tok = tok.lstrip("#")
        parts = tok.split("/")
        if len(parts) >= 2 and parts[0] and parts[1] and "=" not in parts[0] and "(" not in parts[0]:
            return parts[0].lower(), parts[1].lower()
    return None


def _same_dihedral(a, b) -> bool:
    a, b = [int(x) for x in a], [int(x) for x in b]
    return a == b or a == b[::-1]


def _examine(d: Path, meta: dict) -> dict:
    """Read the source records of an entry and compare what they state with meta.json.

    Returns  freq    : the frequency record (None if absent or unusable)
             scans   : one scan (or None) per rotor of meta.json
             refuse  : contradictions; the entry must not be used
             unknown : things a record does not state, so that it cannot be verified
             notes   : why a scan is not usable
    """
    out = {"freq": None, "scans": [], "refuse": [], "unknown": [], "notes": []}
    refuse, unknown = out["refuse"], out["unknown"]
    name, backend = meta["name"], _backend_of(d, meta)
    want_level = (str(meta.get("method", "")).lower(), str(meta.get("basis", "")).lower())
    step = None if meta.get("step_deg") is None else float(meta["step_deg"])
    psi4_files = sorted(p.name for p in d.glob("psi4_*.json"))
    g16_files = sorted(p.name for p in d.glob("*.log") if re.fullmatch(
        re.escape(name) + r"_(optfreq|scan\d+)\.log", p.name))
    if backend == "g16" and psi4_files:
        refuse.append(f"{d.name} holds Psi4 records ({', '.join(psi4_files[:3])}) although meta.json "
                      "names the Gaussian backend: records of two programs are not mixed")
    if backend == "psi4" and g16_files:
        refuse.append(f"{d.name} holds Gaussian records ({', '.join(g16_files[:3])}) although meta.json "
                      "names the Psi4 backend: records of two programs are not mixed")
    if refuse:
        return out

    def state(where, charge, mult):
        for key, got in (("charge", charge), ("mult", mult)):
            if got is None:
                unknown.append(f"{where} does not state its {key}")
            elif got != meta[key]:
                refuse.append(f"{where}: {key} is {got}, meta.json says {meta[key]}")

    def level(where, got):
        if got is None or got[0] is None or got[1] is None:
            if got is not None:
                for key, g, w in zip(("method", "basis"), got, want_level):
                    if g is not None and str(g).lower() != w:
                        refuse.append(f"{where}: {key} is {g}, meta.json says {meta[key]}")
            unknown.append(f"{where} does not state its level of theory")
            return
        got = (str(got[0]).lower(), str(got[1]).lower())
        if got != want_level:
            refuse.append(f"{where} was computed at {got[0]}/{got[1]}, but meta.json says "
                          f"{want_level[0]}/{want_level[1]}")

    def grid(where, rotor, dih, theta, s_step, n_req=None):
        if dih is None:
            unknown.append(f"{where} does not state the dihedral it scanned")
        elif not _same_dihedral(dih, rotor["dihedral"]):
            refuse.append(f"{where} scanned dihedral {list(dih)}, meta.json names "
                          f"{list(rotor['dihedral'])} for rotor {rotor.get('label', '')}")
        th = np.asarray(theta, float)
        if s_step is None and len(th) > 1:
            s_step = float(th[1] - th[0])
        if step is not None and s_step is not None and abs(s_step - step) > 1e-6:
            refuse.append(f"{where} was scanned in steps of {s_step:g} deg, meta.json says {step:g} deg")
        elif s_step is not None:
            n = len(th) - 1 if n_req is None else n_req
            if (not np.all(np.isfinite(th)) or abs(n * abs(s_step) - 360.0) > 1e-6
                    or np.abs(th - s_step * np.arange(len(th))).max() > 1e-6):
                refuse.append(f"{where} does not cover one full turn in equal steps of {s_step:g} deg")

    if backend == "psi4":
        fp = d / "psi4_freq.json"
        if not fp.exists():
            out["notes"].append(f"{fp} not found: the Psi4 calculation has not been run "
                                f"(hr1d smiles run {d})")
            return out
        freq = json.loads(fp.read_text())
        level(fp.name, (freq.get("method"), freq.get("basis")))
        state(fp.name, freq.get("charge"), freq.get("mult"))
        fsha = _sha256(fp)
        for k, r in enumerate(meta["rotors"], 1):
            p = d / f"psi4_scan{k}.json"
            if not p.exists():
                out["scans"].append(None)
                continue
            s = json.loads(p.read_text())
            th, en = s.get("theta_deg"), s.get("energy_hartree")
            if not (isinstance(th, list) and isinstance(en, list) and len(th) == len(en) > 1
                    and np.all(np.isfinite(np.asarray(en, float)))):
                refuse.append(f"{p.name}: angles and energies are not two finite lists of one length")
                out["scans"].append(None)
                continue
            if abs(en[0] - freq["energy_hartree"]) > 1e-9:
                refuse.append(f"{p.name} does not start from the structure in {fp.name} (first energy "
                              f"{en[0]:.9f}, frequency record {freq['energy_hartree']:.9f} hartree)")
            if "freq_sha256" in s and s["freq_sha256"] != fsha:
                refuse.append(f"{p.name} was made from another {fp.name} than the one now present")
            if all(key in s for key in ("method", "basis", "charge", "mult", "dihedral", "step_deg",
                                        "freq_sha256")):
                level(p.name, (s["method"], s["basis"]))
                state(p.name, s["charge"], s["mult"])
            else:
                for key in ("method", "basis", "charge", "mult"):
                    if key in s and str(s[key]).lower() != str(meta[key]).lower():
                        refuse.append(f"{p.name}: {key} is {s[key]}, meta.json says {meta[key]}")
                unknown.append(f"{p.name} does not name the calculation it belongs to")
            grid(p.name, r, s.get("dihedral", r["dihedral"]) if "dihedral" in s else r["dihedral"],
                 th, s.get("step_deg"))
            out["scans"].append(s)
    else:
        from .gaussian import parse_log, parse_scan
        log = d / f"{name}_optfreq.log"
        if not log.exists():
            out["notes"].append(f"{log} not found: run the Gaussian jobs in {d} first (run_g16.sh)")
            return out
        freq = parse_log(log)
        if freq["error_termination"] or freq["normal_termination"] < 2 or len(freq["frequencies"]) == 0:
            out["notes"].append(f"{log}: optimisation/frequency job did not finish normally")
            return out
        level(log.name, _route_level(freq.get("route", "")))
        state(log.name, freq.get("charge"), freq.get("mult"))
        for k, r in enumerate(meta["rotors"], 1):
            p = d / f"{name}_scan{k}.log"
            try:
                s = parse_scan(p) if p.exists() else None
            except ValueError as e:
                out["notes"].append(str(e)); s = None
            if s and not s["complete"]:
                out["notes"].append(f"{p.name}: {len(s['theta_deg'])} of {s['n_steps_requested'] + 1} scan "
                                    f"points converged; scan not used")
                s = None
            if s:
                level(p.name, _route_level(s.get("route", "")))
                state(p.name, s.get("charge"), s.get("mult"))
                grid(p.name, r, s["dihedral"], s["theta_deg"], float(s["step_deg"]), s["n_steps_requested"])
                if list(s.get("symbols") or meta["symbols"]) != list(meta["symbols"]):
                    refuse.append(f"{p.name}: atom order differs from meta.json")
            out["scans"].append(s)
    if list(freq["symbols"]) != list(meta["symbols"]):
        refuse.append("atom order in the frequency record differs from meta.json")
    out["freq"] = freq
    return out


def _read_provenance(d: Path):
    """(record, None) or (None, why it cannot be used)."""
    pf = d / PROVENANCE
    if not pf.exists():
        return None, "it has no provenance record"
    try:
        prov = json.loads(pf.read_text())
    except ValueError:
        return None, "its provenance record cannot be read"
    if not isinstance(prov, dict):
        return None, "its provenance record is not a record"
    if prov.get("schema") != PROVENANCE_SCHEMA:
        return None, "its provenance record was written by an earlier version"
    ok = (prov.get("status") in STATUSES and isinstance(prov.get("identity"), dict)
          and isinstance(prov.get("sources"), dict) and isinstance(prov.get("species_sha256"), str)
          and isinstance(prov.get("rotors_harmonic"), list) and isinstance(prov.get("unverified"), list)
          and "scale_request" in prov
          and all(isinstance(k, str) and isinstance(v, str) for k, v in prov["sources"].items()))
    return (prov, None) if ok else (None, "its provenance record is incomplete")


def _stale(d: Path, meta: dict, scale):
    """(why <d>/species.json cannot be taken as it is, or None; notes; record).

    The file must carry a complete provenance record that names this entry, this
    scale request, the species file itself and every source record the species was
    built from.  Source records that are present must be the ones recorded.  If
    they are absent (a species passed on without its outputs) the complete record
    stands for them, and a note says so."""
    prov, why = _read_provenance(d)
    if prov is None:
        return why, [], None
    if prov["identity"] != _identity(meta):
        return "meta.json has changed since it was built", [], prov
    if prov["scale_request"] != scale:
        return f"it was built with scale={prov['scale_request']!r}, and {scale!r} is asked for", [], prov
    if prov["species_sha256"] != _sha256(d / "species.json"):
        return "species.json has changed since it was built", [], prov
    expected = _expected_sources(d, meta, skip=prov["rotors_harmonic"])
    if set(prov["sources"]) != {p.name for p in expected}:
        return "its provenance record does not list the source records of this entry", [], prov
    changed = sorted(p.name for p in expected if p.exists() and prov["sources"][p.name] != _sha256(p))
    if changed:
        return f"source records have changed since it was built ({', '.join(changed)})", [], prov
    absent = sorted(p.name for p in expected if not p.exists())
    notes = [f"{d.name}: source records not present ({', '.join(absent)}); the species is taken "
             "on its build record"] if absent else []
    return None, notes, prov


def _scale_for(meta, scale):
    if scale == "none":
        return {}
    if scale == "b3lyp-cbsb7" or (scale == "auto" and meta.get("method", "").lower() == "b3lyp"
                                  and meta.get("basis", "").lower() == "cbsb7"):
        return dict(SCOTT_RADOM_B3LYP_CBSB7)
    return {}


def _status_notes(d: Path, prov: dict) -> list[str]:
    """What has to be said every time a species that is not fully verified is used."""
    out = []
    if prov["rotors_harmonic"]:
        out.append(f"{d.name}: incomplete: rotor(s) {', '.join(prov['rotors_harmonic'])} have no scan "
                   "and are treated as harmonic oscillators")
    if prov["unverified"]:
        out.append(f"{d.name}: used although not verified: " + "; ".join(prov["unverified"]))
    return out


def _collect(d, scale="auto", strict=True, accept_unverified=False):
    """collect() with the reason for a refusal: (species or None, messages, reason),
    reason in None, "refused", "no-frequencies", "missing", "unverified"."""
    d = Path(d)
    meta = json.loads((d / "meta.json").read_text())
    ex = _examine(d, meta)
    msgs = list(ex["notes"])
    if ex["refuse"]:
        return None, msgs + [m + ": the entry is not used" for m in ex["refuse"]], "refused"
    if ex["freq"] is None:
        return None, msgs, "no-frequencies"
    scans, harmonic = [], []
    for r, s in zip(meta["rotors"], ex["scans"]):
        if s is None:
            msgs.append(f"rotor {r['label']}: no usable scan" + ("" if strict else "; left harmonic"))
            harmonic.append(r["label"])
            continue
        scans.append({**r, "theta_deg": s["theta_deg"], "energy_hartree": s["energy_hartree"]})
    if harmonic and strict:
        return None, msgs, "missing"
    if ex["unknown"] and not accept_unverified:
        return None, msgs + [
            f"{d.name} cannot be verified: " + "; ".join(ex["unknown"]) + ". It is not used. If you "
            "know what these records are, pass accept_unverified=True (--accept-unverified): the "
            "species is then built and marked as not verified."], "unverified"
    freq = dict(ex["freq"], mult=meta["mult"])
    sp = build_species(freq, scans, label=f"{meta['canonical_smiles']} ({meta['method']}/{meta['basis']})",
                       scale=_scale_for(meta, scale), messages=msgs)
    sp["smiles"] = meta["canonical_smiles"]
    text = json.dumps(sp, indent=1)
    target = d / "species.json"
    if target.exists() and target.read_text() != text:
        # keep a species file that this function did not write (edited, or of unknown origin)
        old, _ = _read_provenance(d)
        if old is None or old["species_sha256"] != _sha256(target):
            keep = d / f"species.replaced-{_sha256(target)[:12]}.json"
            keep.write_bytes(target.read_bytes())
            msgs.append(f"{d.name}: the species.json that was there differs from the one built now "
                        f"and is not one this program recorded; it is kept as {keep.name}")
    target.write_text(text)
    status = "unverified" if ex["unknown"] else "partial" if harmonic else "verified"
    prov = {"schema": PROVENANCE_SCHEMA, "status": status,
            "identity": _identity(meta), "scale_request": scale, "scale": sp.get("scale", {}),
            "strict": bool(strict), "rotors_harmonic": harmonic, "unverified": list(ex["unknown"]),
            "sources": {p.name: _sha256(p) for p in _expected_sources(d, meta, skip=harmonic)},
            "species_sha256": _sha256(target)}
    (d / PROVENANCE).write_text(json.dumps(prov, indent=1))
    if ex["unknown"]:
        msgs += _status_notes(d, prov)[-1:]
    return sp, msgs, None


def collect(d, scale="auto", strict=True, accept_unverified=False) -> tuple[dict | None, list[str]]:
    """Build <d>/species.json from the outputs present.  Returns (species dict or
    None, messages).

    The source records are first compared with meta.json: backend, level of theory,
    charge, multiplicity, atom order, and for every scan the dihedral, the step and
    full coverage of one turn.  A contradiction is a refusal.  A record that does not
    state what it is (older Psi4 records, an unreadable route) makes the entry
    unverifiable: refused unless ``accept_unverified``, and then marked.  With
    ``strict`` a missing or failed scan is an error; otherwise that rotor stays a
    harmonic oscillator and the species is marked partial.  The status is written to
    species.provenance.json.  A species.json this program did not write is kept under
    another name before it is replaced."""
    sp, msgs, _ = _collect(d, scale, strict, accept_unverified)
    return sp, msgs


def _rotor_classes(smiles: str, meta: dict | None = None, skip=()):
    """Rotors as chemical identities, independent of atom numbering: for each rotor the
    pair of symmetry classes of its two bond atoms.  For a SMILES (``meta`` None): the
    rotors from_smiles() finds, those numbered in ``skip`` left out.  For a stored
    entry: its rotors, with its atoms mapped onto the SMILES by connectivity.  Returns
    None if the stored structure does not map onto the SMILES."""
    Chem, _, _ = _rdkit()
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    rank = list(Chem.CanonicalRankAtoms(mol, breakTies=False))
    if meta is None:
        bonds = [(r["dihedral"][1] - 1, r["dihedral"][2] - 1)
                 for k, r in enumerate(from_smiles(smiles)["rotors"], 1) if k not in set(skip)]
        return sorted(tuple(sorted((rank[i], rank[j]))) for i, j in bonds)
    from .inertia import connectivity
    adj = connectivity(meta["symbols"], meta["coords"])

    def plain(symbols, bonds):          # element and connectivity only: no bond orders
        m = Chem.RWMol()
        for s in symbols:
            a = Chem.Atom(s)
            a.SetNoImplicit(True)
            m.AddAtom(a)
        for i, j in bonds:
            m.AddBond(int(i), int(j), Chem.BondType.SINGLE)
        m.UpdatePropertyCache(strict=False)
        Chem.FastFindRings(m)
        return m
    stored = plain(meta["symbols"], {(i, j) for i, nb in enumerate(adj) for j in nb if i < j})
    asked = plain([a.GetSymbol() for a in mol.GetAtoms()],
                  {(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in mol.GetBonds()})
    if (stored.GetNumAtoms(), stored.GetNumBonds()) != (asked.GetNumAtoms(), asked.GetNumBonds()):
        return None
    match = stored.GetSubstructMatch(asked)       # match[k]: stored atom for SMILES atom k
    if len(match) != asked.GetNumAtoms():
        return None
    back = {st: k for k, st in enumerate(match)}
    return sorted(tuple(sorted((rank[back[r["dihedral"][1] - 1]], rank[back[r["dihedral"][2] - 1]])))
                  for r in meta.get("rotors") or [])


def ensure(smiles: str, lib, backend="g16", scale="auto", threads=4, allow_partial=False,
           accept_unverified=False, compute=True, **prep) -> tuple[Path | None, list[str]]:
    """species.json for a SMILES, doing whatever can be done now.  Returns (path or
    None, messages); None means the species is not available (jobs still to be run,
    or records that contradict the entry: the messages say which).

    A stored species is reused only against its provenance record, and according to
    its status: verified as it is; partial only with ``allow_partial``; unverified only
    with ``accept_unverified`` (both with a message every time).  Otherwise it is
    rebuilt from the source records, which are compared with the request first.
    Recovery never starts an electronic-structure calculation: the Psi4 backend runs
    only for an entry that holds no results at all, and not with ``compute=False``."""
    lib = Path(lib)
    index = json.loads((lib / "index.json").read_text()) if (lib / "index.json").exists() else {}
    Chem, _, _ = _rdkit()
    can = Chem.MolToSmiles(Chem.MolFromSmiles(smiles))
    d = None
    if can in index:
        dd = lib / index[can]
        if (dd / "meta.json").exists():
            d = dd
        elif _results(dd):
            raise ValueError(
                f"{dd} holds results ({', '.join(_results(dd)[:4])}) but no meta.json, so what they "
                "were computed for is not recorded. It is not used and not prepared again. Use "
                "another --lib, or move that directory away.")
    if d is None:                       # an entry made by hand with `smiles prepare --name ...`
        for mp in sorted(lib.glob("*/meta.json")):
            if json.loads(mp.read_text()).get("canonical_smiles") == can:
                d = mp.parent
                break
    if d is None:
        d = prepare(smiles, lib, backend=backend, **prep)
        index[can] = d.name
        (lib / "index.json").write_text(json.dumps(index, indent=1))
    # the library entry must be this molecule, made with the settings now asked for
    meta = json.loads((d / "meta.json").read_text())
    if meta.get("canonical_smiles") != can:
        raise ValueError(f"{d} holds {meta.get('canonical_smiles')}, not {can}: "
                         "index.json points at the wrong entry.")
    asked = {"backend": backend, **{k: prep[k] for k in ("method", "basis") if k in prep}}
    diff = {k: (meta.get(k), v) for k, v in asked.items()
            if str(meta.get(k)).lower() != str(v).lower()}
    if "step" in prep and (meta.get("step_deg") is None
                           or abs(float(meta["step_deg"]) - float(prep["step"])) > 1e-9):
        diff["step_deg"] = (meta.get("step_deg"), prep["step"])
    if "skip_rotors" in prep:
        # compared as chemical rotors, so that an entry numbered differently from RDKit
        # (one prepared by hand) is not refused for its numbering
        want = _rotor_classes(smiles, skip=prep["skip_rotors"])
        have = _rotor_classes(smiles, meta)
        if have is None:
            raise ValueError(
                f"{d}: the stored structure does not map onto {can} atom by atom, so the rotor "
                "selection asked for cannot be compared with the entry's. Leave skip_rotors out to "
                "take the entry's own rotors, or use another --lib.")
        if want != have:
            diff["rotors"] = ([r.get("label") for r in meta.get("rotors") or []],
                              f"{len(want)} rotor(s) after skip_rotors={list(prep['skip_rotors'])}")
    if diff:
        raise ValueError(f"{d} holds {can} computed with different settings (stored, requested): "
                         f"{diff}. Use another --lib, or remove that entry.")
    rebuilt_because = None
    if (d / "species.json").exists():
        why, notes, prov = _stale(d, meta, scale)
        if why is None:
            if prov["unverified"] and not accept_unverified:
                raise ValueError(
                    f"{d / 'species.json'} is marked unverified ({'; '.join(prov['unverified'])}). "
                    "It is used only with accept_unverified=True (--accept-unverified).")
            if prov["rotors_harmonic"] and not allow_partial:
                raise ValueError(
                    f"{d / 'species.json'} is incomplete: rotor(s) {', '.join(prov['rotors_harmonic'])} "
                    "have no scan and were left harmonic. It is used only with allow_partial=True "
                    "(--allow-missing); otherwise supply the missing scans and collect again.")
            return d / "species.json", notes + _status_notes(d, prov)
        if not _source_files(d, meta):
            raise ValueError(
                f"{d / 'species.json'} cannot be verified ({why}) and the source records it "
                "would be rebuilt from are not there. It is not used. Put the output files "
                f"back and run `hr1d smiles collect {d}`, or use another --lib.")
        rebuilt_because = why
    if _backend_of(d, meta) == "psi4" and not (d / "psi4_freq.json").exists():
        left = _results(d)
        if left:
            raise ValueError(
                f"{d} holds {', '.join(left[:4])} but no psi4_freq.json: the entry is incomplete in a "
                "way a run does not leave behind, and no calculation is started to repair it. Move "
                "that directory away (or use another --lib) to compute the species again.")
        if not compute:
            return None, [f"{can}: not computed (compute=False); inputs are in {d}"]
        from . import psi4_backend
        psi4_backend.run(d, threads=threads)
    sp, msgs, reason = _collect(d, scale=scale, strict=not allow_partial,
                                accept_unverified=accept_unverified)
    if reason == "unverified":
        raise ValueError(msgs[-1])
    if sp is None:
        return None, msgs + [f"{can}: inputs are in {d}"]
    if rebuilt_because:
        msgs.insert(0, f"{d.name}: species.json rebuilt from the source records ({rebuilt_because})")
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
