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

from .checks import is_whole, n_vibrations, numbers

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


def _chem():
    """RDKit's Chem module, or None if RDKit is not installed (a collection of records
    can still be made; the comparison of the structures with the SMILES then cannot)."""
    try:
        from rdkit import Chem
    except ImportError:      # pragma: no cover
        return None
    return Chem


def _canonical(Chem, smiles):
    """Canonical SMILES, or None if the text is not a SMILES."""
    if not (isinstance(smiles, str) and smiles):
        return None
    mol = Chem.MolFromSmiles(smiles)
    return None if mol is None else Chem.MolToSmiles(mol)


def _plain_graph(Chem, symbols, bonds):
    """A molecule of elements and connections only: no bond orders, no charges."""
    m = Chem.RWMol()
    for sym in symbols:
        a = Chem.Atom(sym)
        a.SetNoImplicit(True)
        m.AddAtom(a)
    for i, j in bonds:
        m.AddBond(int(i), int(j), Chem.BondType.SINGLE)
    m.UpdatePropertyCache(strict=False)
    Chem.FastFindRings(m)
    return m


def _graph_match(Chem, smiles: str, symbols, coords, scale: float = 1.3):
    """How the atoms of a structure map onto the atoms of a SMILES (with hydrogens),
    by element and connectivity: a tuple with, for every SMILES atom, the atom of the
    structure; None if the structure is not that molecule.  The bonds of the structure
    are those of hr1d.inertia.connectivity (distance below ``scale`` times the sum of
    the covalent radii; 1.3 is the criterion that decides the rotating groups).  With
    every hydrogen an atom of its own, elements and bonds fix the constitution; bond
    orders, stereochemistry and isotopes are not compared."""
    from .inertia import connectivity
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    try:
        adj = connectivity(symbols, coords, scale)
        stored = _plain_graph(Chem, symbols, {(i, j) for i, nb in enumerate(adj) for j in nb if i < j})
    except (KeyError, RuntimeError):
        return None                                  # an element without a radius, or not an element
    asked = _plain_graph(Chem, [a.GetSymbol() for a in mol.GetAtoms()],
                         {(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in mol.GetBonds()})
    if (stored.GetNumAtoms(), stored.GetNumBonds()) != (asked.GetNumAtoms(), asked.GetNumBonds()):
        return None
    match = stored.GetSubstructMatch(asked)
    return tuple(match) if len(match) == asked.GetNumAtoms() else None


NOT_THE_MOLECULE = ("its atoms are not bonded as the SMILES says (bonds are taken from the "
                    "interatomic distances: below 1.3 times the sum of the covalent radii)")
#: Other bond criteria tried when the usual one (1.3) does not give the bonds of the
#: SMILES.  A distance criterion can misjudge a close contact that is no bond (the
#: bridgeheads of a small bicyclic molecule) or a long bond.  If one of these gives
#: the molecule, the structure does not contradict the SMILES; its identity is then
#: not established, which is said, and is not the same as a contradiction.
OTHER_BOND_SCALES = (1.2, 1.4)
#: A scan point has left the molecule if a bond of the frequency structure is longer
#: than BROKEN times the sum of the covalent radii, or two atoms not bonded there are
#: closer than FORMED times that sum.  (Bonded means below 1.3 times the sum, so a
#: contact that only crosses 1.3 during a scan is neither.)
BROKEN, FORMED = 1.5, 1.15


def _molecule_problem(Chem, smiles, symbols, coords):
    """None if the structure is the molecule of the SMILES by the usual bond
    criterion; otherwise ("refuse", why) if it is not by any criterion tried, or
    ("unknown", why) if it is by another one."""
    if _graph_match(Chem, smiles, symbols, coords) is not None:
        return None
    for scale in OTHER_BOND_SCALES:
        if _graph_match(Chem, smiles, symbols, coords, scale) is not None:
            return "unknown", (
                f"whether the structure is the molecule {smiles} is not established: the bonds "
                "found from the interatomic distances with the usual criterion (1.3 times the sum "
                f"of the covalent radii) are not those of the SMILES, those found with {scale:g} are")
    return "refuse", f"the structure is not the molecule {smiles}: {NOT_THE_MOLECULE}"


def _formula(counts) -> str:
    return "".join(f"{k}{v if v > 1 else ''}" for k, v in sorted(counts.items()))


def _identity_problems(d: Path, meta: dict):
    """Is the entry the molecule it names?  Returns (contradictions, what cannot be
    established, notes).  ``meta`` has passed _meta_problems.

    Compared: the SMILES in meta.json with the index of the library, where there is
    one (index.json next to the entry's directory: every name it records for this
    directory); the atoms listed with the atoms of the SMILES; the charge with its
    formal charge; and the bonds of the starting structure with its bonds, in any atom
    order.  The structures of the records are compared in _examine.  Not compared, and
    said in a note when the SMILES names them: stereochemistry and isotopes.  The
    multiplicity is not compared (a SMILES does not fix the spin state)."""
    from collections import Counter
    refuse, unknown, notes = [], [], []
    smi = meta["canonical_smiles"]
    Chem = _chem()
    if Chem is None:
        return refuse, ["the structures could not be compared with the SMILES (RDKit is not "
                        "installed), so that the entry is the molecule it names is not checked"], notes
    mol = Chem.MolFromSmiles(smi)
    if mol is None:
        return [f"meta.json: canonical_smiles {smi!r} cannot be read as a SMILES"], unknown, notes
    can = Chem.MolToSmiles(mol)
    idx = Path(d).parent / "index.json"
    if idx.exists():
        try:
            index = json.loads(idx.read_text())
        except ValueError:
            index = None
        if not isinstance(index, dict):
            refuse.append(f"{idx.name} of the library cannot be read")
        else:
            for key, name in index.items():
                if name == Path(d).name and _canonical(Chem, key) != can:
                    refuse.append(f"index.json of the library records {Path(d).name} as {key}, "
                                  f"meta.json says {smi}")
    molh = Chem.AddHs(mol)
    want = Counter(a.GetSymbol() for a in molh.GetAtoms())
    have = Counter(meta["symbols"])
    if want != have:
        refuse.append(f"meta.json: the atoms listed ({_formula(have)}) are not those of {smi} "
                      f"({_formula(want)})")
    if Chem.GetFormalCharge(mol) != meta["charge"]:
        refuse.append(f"meta.json: charge is {meta['charge']}, the SMILES {smi} has formal charge "
                      f"{Chem.GetFormalCharge(mol)}")
    if want == have:
        bad = _molecule_problem(Chem, smi, meta["symbols"], meta["coords"])
        if bad:
            (refuse if bad[0] == "refuse" else unknown).append("meta.json: " + bad[1])
    if (any(b.GetStereo() != Chem.BondStereo.STEREONONE for b in mol.GetBonds())
            or any(a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED for a in mol.GetAtoms())):
        notes.append(f"{smi} names a stereoisomer; the structures are compared with it by atoms, "
                     "charge and bonds only, so that they have this configuration is not checked. "
                     "Stereoisomers can differ in structure, energy and frequencies: the numbers "
                     "are those of the isomer that was computed")
    if any(a.GetIsotope() for a in mol.GetAtoms()):
        notes.append(f"{smi} names isotopes; hr1d uses the mass of the most abundant isotope of "
                     "every element")
    return refuse, unknown, notes


def _bond_problems(where, symbols, geoms, ref) -> list[str]:
    """Scan points whose bonds are not those of the frequency structure ``ref``."""
    from .inertia import connectivity
    bonded = connectivity(symbols, ref)
    for k, g in enumerate(geoms, 1):
        far, near = connectivity(symbols, g, BROKEN), connectivity(symbols, g, FORMED)
        for i in range(len(symbols)):
            lost, new = bonded[i] - far[i], near[i] - bonded[i]
            if lost or new:
                j = min(lost or new)
                return [f"{where}: at point {k} the bonds are not those of the frequency structure "
                        f"(atoms {i + 1} and {j + 1} are {'no longer' if lost else 'now'} bonded, by "
                        "their distance): the scan left the molecule"]
    return []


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
#: 3 since the sixth round of the review: schema 2 (version 0.3.0) called an entry
#: verified without the checks listed below, so its records are not taken over.
PROVENANCE_SCHEMA = 3
#: What a status states.  Each is a statement about the entry *as built*; none can
#: show that the calculation behind a record was itself right.
#:
#: verified   : all of the following held when the species was built
#:              - meta.json is well formed and names a known backend
#:              - the entry is the molecule its SMILES names, as far as this can be
#:                compared: the index of the library, where there is one, records
#:                the directory under that SMILES; the atoms and the charge are those
#:                of the SMILES; the starting structure and the structure of the
#:                frequency record have its bonds (found from interatomic distances,
#:                in any atom order); no scan point has other bonds than the
#:                frequency structure.  Stereochemistry, isotopes and the spin state
#:                are not compared
#:              - only records of that backend are in the entry, and no scan record
#:                without a rotor in meta.json
#:              - the frequency record and one scan per rotor are present and hold
#:                finite numbers of the right shape
#:              - every record states its level, charge and multiplicity, and they
#:                are those of meta.json; atom order is that of meta.json
#:              - every scan is of the dihedral named in meta.json, in the step of
#:                meta.json, over one full turn; a Gaussian scan finished normally
#:                and its measured dihedrals are on the requested grid; a Psi4 scan
#:                names (by digest) the frequency record present and starts at its
#:                energy
#:              - every rotor replaces exactly one harmonic mode, and the normal
#:                modes single that mode out
#: partial    : as verified, except that the rotors listed in ``rotors_harmonic``
#:              are not hindered rotors in the species: they have no usable scan,
#:              or no mode could be assigned to them (``harmonic_reasons``).  Their
#:              torsions remain harmonic oscillators; nothing is counted twice.
#:              Built only with strict=False / --allow-missing.
#: unverified : nothing contradicts meta.json, but something the status "verified"
#:              requires is not stated by the records and rests on the user's word
#:              (``unverified`` lists what): a record that does not name its level or
#:              the calculation it belongs to, a meta.json that does not name its
#:              backend, a replaced mode given by hand, a structure whose bonds are
#:              those of the SMILES only by another distance criterion than the usual
#:              one (or no RDKit to compare them at all).  Built only with
#:              accept_unverified / --accept-unverified.  An unverified entry may
#:              also have rotors left harmonic.
#:
#: The status follows from the lists: unverified if ``unverified`` is not empty,
#: else partial if ``rotors_harmonic`` is not empty, else verified.  A record in
#: which they disagree is not used.
STATUSES = ("verified", "partial", "unverified")
BACKENDS = ("g16", "psi4")
#: Frequency-scaling requests.  auto: the Scott-Radom factors if the entry is
#: B3LYP/CBSB7, else none.  Any other word is refused (it used to mean "none").
SCALES = ("auto", "none", "b3lyp-cbsb7")
#: The fields of meta.json.  Those in META_USED decide what is computed or built;
#: those in META_NOTES are kept and never used.  Any other field is refused: a field
#: this program does not know cannot have the effect its author expects.
META_USED = ("name", "canonical_smiles", "symbols", "coords", "charge", "mult", "method", "basis",
             "step_deg", "backend", "rotors")
META_NOTES = ("smiles", "formula", "note")
#: The fields of a rotor in meta.json.  The rotating group ("top") and the reduced
#: moment are not among them: the library finds the group from the connectivity of
#: the structure and computes I(2,3) from it.
ROTOR_KEYS = ("dihedral", "sigma", "label", "mode")
#: Scan steps (degrees): at least 1 (20 times the angle tolerance of the scan check)
#: and at most 120 (three points per turn), and a whole number of them in 360.
STEP_RANGE = (1.0, 120.0)


def _step_problem(step):
    """Why a scan step cannot be used, or None."""
    if not (_num(step) and STEP_RANGE[0] <= step <= STEP_RANGE[1]
            and abs(360.0 / step - round(360.0 / step)) <= 1e-9):
        return (f"the scan step must be a number of degrees from {STEP_RANGE[0]:g} to "
                f"{STEP_RANGE[1]:g} that divides 360, got {step!r}")
    return None


def _check_scale(scale):
    if not (isinstance(scale, str) and scale in SCALES):
        raise ValueError(f"unknown frequency scale request {scale!r}; use one of {', '.join(SCALES)}")


def _num(x) -> bool:
    """A finite real number (a Boolean or text is not one)."""
    return isinstance(x, (int, float)) and not isinstance(x, bool) and bool(np.isfinite(x))


def _int(x) -> bool:
    return isinstance(x, int) and not isinstance(x, bool)


def _hex64(x) -> bool:
    return isinstance(x, str) and re.fullmatch(r"[0-9a-f]{64}", x) is not None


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
    # the request is checked before anything is looked up or written
    if backend not in BACKENDS:
        raise ValueError(f"unknown backend {backend!r}; known backends: {', '.join(BACKENDS)}")
    why = _step_problem(step)
    if why:
        raise ValueError(why)
    for key, v in (("method", method), ("basis", basis)):
        if not (isinstance(v, str) and v.strip()):
            raise ValueError(f"{key} must be a name, got {v!r}")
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
        try:
            old = json.loads((d / "meta.json").read_text())
        except ValueError:
            old = None
        if results and _meta_problems(old):
            raise ValueError(
                f"{d} already holds results ({', '.join(results[:4])}{', ...' if len(results) > 4 else ''}) "
                "and a meta.json that cannot be used (" + "; ".join(_meta_problems(old)) + "). It is "
                "not prepared again. Use another --name or --lib, or move that directory away.")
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
            "rotors": [[list(r["dihedral"]), int(r.get("sigma", 1))]
                       + ([{"mode": r["mode"]}] if "mode" in r else [])
                       for r in meta.get("rotors") or []]}


def _sha256(path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def _backend_of(d: Path, meta: dict) -> str:
    """The backend of an entry.  A name that is not known is an error; a meta.json
    without the field (written by hand, or very old) is read by the records present,
    and the entry cannot then be verified (see _examine)."""
    b = meta.get("backend")
    if b in BACKENDS:
        return b
    if b is not None:
        raise ValueError(f"meta.json names the backend {b!r}; known backends: {', '.join(BACKENDS)}")
    return "psi4" if (d / "psi4_freq.json").exists() else "g16"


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


def _foreign_records(d: Path, meta: dict) -> list[str]:
    """Records of the other program in an entry: a reason not to use it."""
    name, backend = meta.get("name", d.name), _backend_of(d, meta)
    psi4_files = sorted(p.name for p in d.glob("psi4_*.json"))
    g16_files = sorted(p.name for p in d.glob("*.log") if re.fullmatch(
        re.escape(str(name)) + r"_(optfreq|scan\d+)\.log", p.name))
    if backend == "g16" and psi4_files:
        return [f"{d.name} holds Psi4 records ({', '.join(psi4_files[:3])}) although meta.json "
                "names the Gaussian backend: records of two programs are not mixed"]
    if backend == "psi4" and g16_files:
        return [f"{d.name} holds Gaussian records ({', '.join(g16_files[:3])}) although meta.json "
                "names the Psi4 backend: records of two programs are not mixed"]
    return []


def _stray_scans(d: Path, meta: dict) -> list[str]:
    """Scan records in an entry for which meta.json names no rotor: a reason not to
    use it.  A rotor taken out of meta.json after it was scanned would otherwise turn
    into a harmonic oscillator without a word; a rotor left out on purpose at
    preparation has no scan."""
    name, n = meta.get("name", Path(d).name), len(meta.get("rotors") or [])
    pat = (r"psi4_scan(\d+)\.json" if _backend_of(d, meta) == "psi4"
           else re.escape(str(name)) + r"_scan(\d+)\.log")
    stray = sorted(q.name for q in Path(d).iterdir()
                   if re.fullmatch(pat, q.name) and not 1 <= int(re.fullmatch(pat, q.name).group(1)) <= n)
    if stray:
        return [f"{Path(d).name} holds scan record(s) for which meta.json names no rotor "
                f"({', '.join(stray[:4])}): a rotor was taken out of meta.json after it was scanned, "
                "or the files belong to another entry. To treat that torsion as a harmonic "
                "oscillator on purpose, move the files away"]
    return []


def _meta_problems(meta) -> list[str]:
    """Why a meta.json cannot be used (empty list: it can)."""
    if not isinstance(meta, dict):
        return ["meta.json is not a record"]
    out = []
    other = sorted(k for k in meta if k not in META_USED + META_NOTES)
    if other:
        out.append("meta.json has field(s) this program does not use (" + ", ".join(map(repr, other))
                   + "): they would have no effect. Remove them (free text can go in \"note\")")
    sym = meta.get("symbols")
    if not (isinstance(meta.get("name"), str) and meta["name"]):
        out.append("meta.json has no name")
    if not (isinstance(sym, list) and sym and all(isinstance(x, str) and x for x in sym)):
        out.append("meta.json has no list of atoms")
        sym = []
    if numbers(meta.get("coords"), (len(sym), 3)) is None:
        out.append("meta.json does not hold three finite numbers as coordinates for every atom")
    if not _int(meta.get("charge")):
        out.append(f"meta.json: charge must be a whole number, got {meta.get('charge')!r}")
    if not (_int(meta.get("mult")) and meta["mult"] >= 1):
        out.append(f"meta.json: mult must be a whole number >= 1, got {meta.get('mult')!r}")
    for key in ("method", "basis", "canonical_smiles"):
        if not (isinstance(meta.get(key), str) and meta[key]):
            out.append(f"meta.json does not name its {key}")
    b = meta.get("backend")
    if b is not None and b not in BACKENDS:
        out.append(f"meta.json names the backend {b!r}; known backends: {', '.join(BACKENDS)}")
    step = meta.get("step_deg")
    if step is not None and _step_problem(step):
        out.append("meta.json: step_deg: " + _step_problem(step))
    rot = meta.get("rotors")
    if not isinstance(rot, list):
        return out + ["meta.json has no list of rotors"]
    labels = []
    for k, r in enumerate(rot, 1):
        dih = r.get("dihedral") if isinstance(r, dict) else None
        if not (isinstance(dih, list) and len(dih) == 4 and all(_int(x) for x in dih)
                and len(set(dih)) == 4 and all(1 <= x <= len(sym) for x in dih)):
            out.append(f"meta.json: rotor {k} does not name a dihedral of four different atoms")
            continue
        other = sorted(key for key in r if key not in ROTOR_KEYS)
        if other:
            out.append(
                f"meta.json: rotor {k} has field(s) the library does not support ("
                + ", ".join(map(repr, other)) + "). The rotating group (top) and the reduced moment "
                "are found from the structure and are not taken from meta.json; a rotor with a "
                "hand-made top belongs in a species file of your own (see the README)")
        if not (isinstance(r.get("label"), str) and r["label"]):
            out.append(f"meta.json: rotor {k} has no label (a label is a text that is not "
                       f"empty; got {r.get('label')!r})")
        else:
            labels.append(r["label"])          # only texts are compared: a list cannot be
        if not (_int(r.get("sigma", 1)) and r.get("sigma", 1) >= 1):
            out.append(f"meta.json: rotor {k}: sigma must be a whole number >= 1")
        if "mode" in r and not (_int(r["mode"]) and r["mode"] >= 1):
            out.append(f"meta.json: rotor {k}: mode must be a whole number >= 1 (position among "
                       f"the real frequencies), got {r['mode']!r}")
    if len(set(labels)) != len(labels):
        out.append("meta.json: two rotors have the same label")
    return out


from .gaussian import route_level as _route_level  # noqa: E402  (kept under its earlier name)


def _same_dihedral(a, b) -> bool:
    a, b = [int(x) for x in a], [int(x) for x in b]
    return a == b or a == b[::-1]


#: Largest difference, in degrees, between the dihedral measured in the stored
#: geometry of a Psi4 scan point and the angle of its label.  The backend turns the
#: top by the step and freezes the dihedral (geomeTRIC), and the record holds the
#: coordinates at full precision.  In the one real scan on record the largest
#: deviation is far below this (audit/evidence/round6/psi4_real_run.txt); the limit
#: is the one used for Gaussian scans, 200 times smaller than a 10 degree step.
PSI4_SCAN_ANGLE_TOL_DEG = 0.05
#: The first point of a Psi4 scan is the structure of the frequency record itself.
PSI4_FIRST_POINT_TOL_ANG = 1e-6


def _psi4_angle_problems(where, coords, theta, dih, start) -> list[str]:
    """Contradictions between the stored geometries of a Psi4 scan and its labels.
    Fails closed: anything that is not one finite geometry per point is a problem."""
    start = np.asarray(start, float)
    g = numbers(coords, (len(theta),) + start.shape)
    if g is None:
        return [f"{where} does not hold one geometry of finite numbers for every scan point"]
    if not np.abs(g[0] - start).max() <= PSI4_FIRST_POINT_TOL_ANG:
        return [f"{where}: the geometry of the first point is not the structure of the "
                "frequency record"]
    from .inertia import dihedral
    ang = [dihedral(x, *[a - 1 for a in dih]) for x in g]
    if not np.all(np.isfinite(ang)):
        k = next(i + 1 for i, a in enumerate(ang) if not np.isfinite(a))
        return [f"{where}: the dihedral is not defined at point {k} (two of its atoms coincide, or "
                "an outer atom lies on the axis), so the angle of the point cannot be measured"]
    dev = [((a - ang[0] - float(t) + 180) % 360) - 180 for a, t in zip(ang, theta)]
    if not (np.all(np.isfinite(dev)) and np.abs(dev).max() <= PSI4_SCAN_ANGLE_TOL_DEG):
        k = int(np.argmax(np.abs(dev)))
        return [f"{where}: the measured dihedral is not on the grid of its labels: point {k + 1} "
                f"is {((ang[k] - ang[0]) % 360):.6f} deg from the first, its label says "
                f"{float(theta[k]) % 360:.6f} deg (largest deviation {np.abs(dev).max():.6f} deg, "
                f"limit {PSI4_SCAN_ANGLE_TOL_DEG:g})"]
    return []


def _examine(d: Path, meta: dict) -> dict:
    """Read the source records of an entry and compare what they state with meta.json.

    Returns  freq    : the frequency record (None if absent or unusable)
             scans   : one scan (or None) per rotor of meta.json
             refuse  : contradictions; the entry must not be used
             unknown : things a record does not state, so that it cannot be verified
             notes   : why a scan is not usable
             warnings: what is to be said whenever the entry is used (identity that
                       is not compared: a stereoisomer, isotopes)

    Every comparison is written so that a value that is missing, mistyped or not
    finite fails it: "no difference found" is accepted only between two numbers.
    """
    out = {"freq": None, "scans": [], "refuse": [], "unknown": [], "notes": [], "warnings": []}
    refuse, unknown = out["refuse"], out["unknown"]
    refuse += _meta_problems(meta)
    if refuse:
        return out
    name, backend = meta["name"], _backend_of(d, meta)
    if meta.get("backend") is None:
        unknown.append("meta.json does not name its backend")
    want_level = (str(meta.get("method", "")).lower(), str(meta.get("basis", "")).lower())
    step = None if meta.get("step_deg") is None else float(meta["step_deg"])
    refuse += _foreign_records(d, meta) or _stray_scans(d, meta)
    if refuse:
        return out
    # is the entry the molecule it names?  (the structures of the records: below)
    bad, open_, out["warnings"] = _identity_problems(d, meta)
    refuse += bad
    unknown += open_
    if refuse:
        return out
    Chem = None if open_ else _chem()
    smi = meta["canonical_smiles"]

    def molecule(where, coords):
        bad = None if Chem is None else _molecule_problem(Chem, smi, meta["symbols"], coords)
        if bad:
            (refuse if bad[0] == "refuse" else unknown).append(f"{where}: {bad[1]}")

    def state(where, charge, mult):
        for key, got in (("charge", charge), ("mult", mult)):
            if got is None:
                unknown.append(f"{where} does not state its {key}")
            elif not (_int(got) and got == meta[key]):
                refuse.append(f"{where}: {key} is {got!r}, meta.json says {meta[key]}")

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
        elif not (isinstance(dih, list) and len(dih) == 4 and all(_int(x) for x in dih)
                  and _same_dihedral(dih, rotor["dihedral"])):
            refuse.append(f"{where} scanned dihedral {dih!r}, meta.json names "
                          f"{list(rotor['dihedral'])} for rotor {rotor.get('label', '')}")
        if not (len(theta) > 1 and all(_num(t) for t in theta)):
            refuse.append(f"{where}: the scan angles are not finite numbers")
            return
        th = np.asarray(theta, float)
        if s_step is None:
            s_step = float(th[1] - th[0])
        if not (_num(s_step) and s_step != 0):
            refuse.append(f"{where}: the scan step is not a finite, non-zero number ({s_step!r})")
            return
        if step is not None and not abs(s_step - step) <= 1e-6:
            refuse.append(f"{where} was scanned in steps of {s_step:g} deg, meta.json says {step:g} deg")
            return
        n = len(th) - 1 if n_req is None else n_req
        if not (abs(n * abs(s_step) - 360.0) <= 1e-6
                and np.abs(th - s_step * np.arange(len(th))).max() <= 1e-6):
            refuse.append(f"{where} does not cover one full turn in equal steps of {s_step:g} deg")

    def shape(where, rec):
        """The numbers a species is built from: finite, and of the right shape."""
        bad = []
        if list(rec.get("symbols") or []) != list(meta["symbols"]):
            bad.append("atom order in the frequency record differs from meta.json")
        xyz = numbers(rec.get("coords"), (len(meta["symbols"]), 3))
        if xyz is None:
            bad.append(f"{where} does not hold three finite numbers as coordinates for every atom")
        if not _num(rec.get("energy_hartree")):
            bad.append(f"{where}: the electronic energy is not a finite number "
                       f"({rec.get('energy_hartree')!r})")
        fr = rec.get("frequencies")
        fr = fr.tolist() if isinstance(fr, np.ndarray) else fr
        if not (isinstance(fr, list) and all(_num(f) and f != 0 for f in fr)):
            bad.append(f"{where}: the frequencies are not finite, non-zero numbers")
        elif xyz is not None:
            # the complete set of normal vibrations: a species built from fewer has an
            # incomplete vibrational partition function
            want = n_vibrations(xyz)
            if len(fr) != want:
                bad.append(f"{where} holds {len(fr)} frequencies; a molecule of "
                           f"{len(meta['symbols'])} atoms with this structure has {want} normal "
                           "vibrations (the library needs the complete set)")
            md = rec.get("modes")
            if md is not None and not (isinstance(md, (list, np.ndarray)) and len(md) == 0 and not fr) \
                    and numbers(md, (len(fr), 3 * len(meta["symbols"]))) is None:
                bad.append(f"{where}: the normal modes are not finite numbers of shape "
                           f"({len(fr)}, {3 * len(meta['symbols'])}), one row for every frequency")
        sig = rec.get("sigma_ext")
        if sig is not None and not (is_whole(sig) and sig >= 1):
            bad.append(f"{where}: the external symmetry number must be a whole number >= 1, "
                       f"got {sig!r}")
        return bad

    if backend == "psi4":
        fp = d / "psi4_freq.json"
        if not fp.exists():
            out["notes"].append(f"{fp} not found: the Psi4 calculation has not been run "
                                f"(hr1d smiles run {d})")
            return out
        try:
            freq = json.loads(fp.read_text())
        except ValueError:
            freq = None
        if not isinstance(freq, dict):
            refuse.append(f"{fp.name} cannot be read as a record")
            return out
        refuse += shape(fp.name, freq)
        if refuse:
            return out
        molecule(fp.name, freq["coords"])
        if refuse:
            return out
        level(fp.name, (freq.get("method"), freq.get("basis")))
        state(fp.name, freq.get("charge"), freq.get("mult"))
        fsha = _sha256(fp)
        for k, r in enumerate(meta["rotors"], 1):
            p = d / f"psi4_scan{k}.json"
            if not p.exists():
                out["scans"].append(None)
                continue
            try:
                s = json.loads(p.read_text())
            except ValueError:
                s = None
            if not isinstance(s, dict):
                refuse.append(f"{p.name} cannot be read as a record")
                out["scans"].append(None)
                continue
            th, en = s.get("theta_deg"), s.get("energy_hartree")
            if not (isinstance(th, list) and isinstance(en, list) and len(th) == len(en) > 1
                    and all(_num(x) for x in en) and all(_num(x) for x in th)):
                refuse.append(f"{p.name}: angles and energies are not two lists of finite numbers "
                              "of one length")
                out["scans"].append(None)
                continue
            if not abs(en[0] - freq["energy_hartree"]) <= 1e-9:
                refuse.append(f"{p.name} does not start from the structure in {fp.name} (first energy "
                              f"{en[0]:.9f}, frequency record {freq['energy_hartree']:.9f} hartree)")
            if "freq_sha256" in s and not (_hex64(s["freq_sha256"]) and s["freq_sha256"] == fsha):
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
            grid(p.name, r, s["dihedral"] if "dihedral" in s else list(r["dihedral"]),
                 th, s.get("step_deg"))
            # where the geometries are: the labels in theta_deg do not show it
            if "coords" not in s:
                unknown.append(f"{p.name} holds no geometries, so the angles of its points "
                               "rest on their labels and cannot be measured")
            else:
                bad = _psi4_angle_problems(p.name, s["coords"], th, r["dihedral"], freq["coords"])
                refuse += bad or _bond_problems(p.name, meta["symbols"], s["coords"], freq["coords"])
            out["scans"].append(s)
    else:
        from .gaussian import parse_log, parse_scan, scan_problems
        log = d / f"{name}_optfreq.log"
        if not log.exists():
            out["notes"].append(f"{log} not found: run the Gaussian jobs in {d} first (run_g16.sh)")
            return out
        try:
            freq = parse_log(log)
        except ValueError as e:
            refuse.append(str(e))
            return out
        if (freq["error_termination"] or freq["normal_termination"] < 2 or len(freq["frequencies"]) == 0
                or not freq["frequencies_ended_normally"]):
            out["notes"].append(f"{log}: optimisation/frequency job did not finish normally (two "
                                "normal termination lines of Gaussian are expected, the second "
                                "after the frequencies)")
            return out
        refuse += shape(log.name, freq)
        if refuse:
            return out
        molecule(log.name, freq["coords"])
        if refuse:
            return out
        # the level, the state and the structure are those of the job the reader
        # reads (the frequency job), never of the optimisation in front of it
        if freq.get("level") is None and freq.get("level_open"):
            unknown.append(f"{log.name}: the level of theory of the frequency job is not "
                           f"established ({freq['level_open']})")
        else:
            level(log.name, freq.get("level"))
        state(log.name, freq.get("charge"), freq.get("mult"))
        for k, r in enumerate(meta["rotors"], 1):
            p = d / f"{name}_scan{k}.log"
            s = None
            if p.exists():
                try:
                    s = parse_scan(p)
                except ValueError as e:
                    # a file that is there but cannot be read as the scan it should be
                    refuse.append(str(e))
            if s:
                # the geometries are compared with the request before anything else:
                # the angles of the potential are generated from the request
                damaged, unfinished = scan_problems(s)
                refuse += damaged
                if unfinished and not damaged:
                    out["notes"] += [m + "; scan not used" for m in unfinished]
                if damaged or unfinished:
                    s = None
            if s:
                level(p.name, _route_level(s.get("route", "")))
                state(p.name, s.get("charge"), s.get("mult"))
                grid(p.name, r, s["dihedral"], s["theta_deg"], float(s["step_deg"]), s["n_steps_requested"])
                if list(s.get("symbols") or []) != list(meta["symbols"]):
                    refuse.append(f"{p.name}: atom order differs from meta.json")
                else:
                    refuse += _bond_problems(p.name, meta["symbols"], s["coords"], freq["coords"])
                if not all(_num(e) for e in s["energy_hartree"]):
                    refuse.append(f"{p.name}: the scan energies are not finite numbers")
            out["scans"].append(s)
    out["freq"] = freq
    return out


RECORD_KEYS = ("schema", "status", "identity", "scale_request", "scale", "strict", "rotors_harmonic",
               "harmonic_reasons", "unverified", "warnings", "sources", "species_sha256")


def _written(x) -> str:
    """A record as it is written: two records are the same if this text is.  (Compared
    as Python values, False equals 0 and 1.0 equals 1; a record holding false for a
    charge is not the record this program writes.)"""
    return json.dumps(x, sort_keys=True)


def _status_of(unverified, harmonic) -> str:
    return "unverified" if unverified else "partial" if harmonic else "verified"


def _record_problem(prov, meta: dict | None = None):
    """Why a provenance record cannot be used, or None.  A record is used only if it
    is complete, well formed and consistent with itself (and with ``meta``)."""
    if not isinstance(prov, dict):
        return "its provenance record is not a record"
    if prov.get("schema") != PROVENANCE_SCHEMA:
        return "its provenance record was written by an earlier version"
    if any(k not in prov for k in RECORD_KEYS):
        return "its provenance record is incomplete"

    def texts(x):
        return isinstance(x, list) and all(isinstance(t, str) and t for t in x)

    ok = (prov["status"] in STATUSES and isinstance(prov["identity"], dict)
          and isinstance(prov["scale_request"], str) and isinstance(prov["scale"], dict)
          and isinstance(prov["strict"], bool)
          and texts(prov["rotors_harmonic"]) and texts(prov["harmonic_reasons"])
          and texts(prov["unverified"]) and texts(prov["warnings"])
          and isinstance(prov["sources"], dict) and prov["sources"]
          and all(isinstance(k, str) and k and _hex64(v) for k, v in prov["sources"].items())
          and _hex64(prov["species_sha256"]))
    if not ok:
        return "its provenance record is malformed"
    if (prov["status"] != _status_of(prov["unverified"], prov["rotors_harmonic"])
            or len(prov["harmonic_reasons"]) != len(prov["rotors_harmonic"])
            or len(set(prov["rotors_harmonic"])) != len(prov["rotors_harmonic"])
            or (prov["strict"] and prov["rotors_harmonic"])):
        return "its provenance record contradicts itself (status, reasons and rotors left harmonic)"
    if prov["scale_request"] not in SCALES:
        return f"its provenance record names a scale request that is not known ({prov['scale_request']!r})"
    if meta is not None:
        labels = [r.get("label") for r in meta.get("rotors") or []]
        if not set(prov["rotors_harmonic"]) <= set(labels):
            return "its provenance record names rotors that are not in meta.json"
        if _written(prov["scale"]) != _written(_scale_for(meta, prov["scale_request"])):
            return "its provenance record gives scale factors that do not follow from its scale request"
    return None


def _read_provenance(d: Path, meta: dict | None = None):
    """(record, None) or (None, why it cannot be used)."""
    pf = d / PROVENANCE
    if not pf.exists():
        return None, "it has no provenance record"
    try:
        prov = json.loads(pf.read_text())
    except ValueError:
        return None, "its provenance record cannot be read"
    why = _record_problem(prov, meta)
    return (None, why) if why else (prov, None)


def _species_problem(sp, meta: dict, prov: dict):
    """Why a species file is not the species its record describes, or None: the rotors
    it holds are those of meta.json less the ones left harmonic, every one of them
    replaces a mode, and the scale factors are those of the record."""
    if not isinstance(sp, dict) or not isinstance(sp.get("rotors"), list):
        return "species.json is not a species"
    if sp.get("symbols") != list(meta["symbols"]) or sp.get("smiles") != meta["canonical_smiles"]:
        return "species.json does not hold the atoms and the SMILES of meta.json"
    xyz = numbers(sp.get("coords"), (len(meta["symbols"]), 3))
    Chem = _chem()
    if xyz is None:
        return "species.json does not hold three finite numbers as coordinates for every atom"
    if Chem is not None and _canonical(Chem, meta["canonical_smiles"]) is not None:
        bad = _molecule_problem(Chem, meta["canonical_smiles"], meta["symbols"], xyz)
        if bad and bad[0] == "refuse":
            return "species.json: " + bad[1]
    want = [r.get("label") for r in meta.get("rotors") or [] if r.get("label") not in prov["rotors_harmonic"]]
    have = [r.get("label") if isinstance(r, dict) else None for r in sp["rotors"]]
    if have != want:
        return ("species.json does not hold the rotors its record describes "
                f"(holds {have}, record: {want})")
    if not all(_num(r.get("frequency")) and r["frequency"] > 0 for r in sp["rotors"]):
        return "species.json holds a rotor that replaces no harmonic mode"
    if _written(sp.get("scale", {})) != _written(prov["scale"]):
        return "species.json does not carry the scale factors of its record"
    if not _num(sp.get("energy_hartree")):
        return "species.json holds no finite electronic energy"
    return None


def _stale(d: Path, meta: dict, scale):
    """(why <d>/species.json cannot be taken as it is, or None; notes; record).

    The file must carry a complete, self-consistent provenance record that names this
    entry, this scale request, the species file itself and the source records it was
    built from, and the species must be the one the record describes.  Source records
    that are present must be the ones recorded, and every one that is present must be
    recorded (a scan supplied after the build makes the species out of date).  If
    they are absent (a species passed on without its outputs) the record stands for
    them, and a note says so."""
    prov, why = _read_provenance(d, meta)
    if prov is None:
        return why, [], None
    if _written(prov["identity"]) != _written(_identity(meta)):
        return ("its provenance record does not describe the entry as meta.json does (one of "
                "them has changed since it was built)"), [], prov
    if prov["scale_request"] != scale:
        return f"it was built with scale={prov['scale_request']!r}, and {scale!r} is asked for", [], prov
    if prov["species_sha256"] != _sha256(d / "species.json"):
        return "species.json has changed since it was built", [], prov
    try:
        sp = json.loads((d / "species.json").read_text())
    except ValueError:
        sp = None
    why = _species_problem(sp, meta, prov)
    if why:
        return why, [], prov
    every = _expected_sources(d, meta)
    needed = {p.name for p in _expected_sources(d, meta, skip=prov["rotors_harmonic"])}
    if not (needed <= set(prov["sources"]) <= {p.name for p in every}):
        return "its provenance record does not list the source records of this entry", [], prov
    new = sorted(p.name for p in every if p.exists() and p.name not in prov["sources"])
    if new:
        return f"source records have been added since it was built ({', '.join(new)})", [], prov
    changed = sorted(p.name for p in every if p.exists() and prov["sources"][p.name] != _sha256(p))
    if changed:
        return f"source records have changed since it was built ({', '.join(changed)})", [], prov
    absent = sorted(n for n in prov["sources"] if not (d / n).exists())
    notes = [f"{d.name}: source records not present ({', '.join(absent)}); the species is taken "
             "on its build record"] if absent else []
    return None, notes, prov


def _scale_for(meta, scale):
    _check_scale(scale)
    if scale == "none":
        return {}
    if scale == "b3lyp-cbsb7" or (scale == "auto" and str(meta.get("method", "")).lower() == "b3lyp"
                                  and str(meta.get("basis", "")).lower() == "cbsb7"):
        return dict(SCOTT_RADOM_B3LYP_CBSB7)
    return {}


def _status_notes(d: Path, prov: dict) -> list[str]:
    """What has to be said every time a species that is not fully verified is used."""
    out = []
    if prov["rotors_harmonic"]:
        out.append(f"{d.name}: incomplete: " + "; ".join(
            f"rotor {lab} is treated as a harmonic oscillator ({why})"
            for lab, why in zip(prov["rotors_harmonic"], prov["harmonic_reasons"])))
    if prov["unverified"]:
        out.append(f"{d.name}: used although not verified: " + "; ".join(prov["unverified"]))
    return out


def _build(d, scale="auto", strict=True, accept_unverified=False):
    """What the records in <d> give, without writing anything: (species or None,
    messages, reason, text of species.json, provenance record); reason in None,
    "refused", "no-frequencies", "missing", "unverified".

    This one routine is the verdict on an entry.  A collection writes its result; a
    lookup of a stored species whose source records are present compares its result
    with what is stored.  Both therefore give the same species, mode choices, scale
    factors, warnings, status and reasons, and need the same permissions.  Only the
    fields of meta.json listed in META_USED and ROTOR_KEYS reach the species."""
    d = Path(d)
    _check_scale(scale)
    try:
        meta = json.loads((d / "meta.json").read_text())
    except ValueError:
        return None, [f"{d / 'meta.json'} cannot be read: the entry is not used"], "refused", None, None

    def refused(msgs, why):
        return None, msgs + [m + ": the entry is not used" for m in why], "refused", None, None

    ex = _examine(d, meta)
    msgs = list(ex["notes"])
    if ex["refuse"]:
        return refused(msgs, ex["refuse"])
    if ex["freq"] is None:
        return None, msgs, "no-frequencies", None, None
    unknown = list(ex["unknown"])
    harmonic, reasons = [], []
    for r, s in zip(meta["rotors"], ex["scans"]):
        if s is None:
            msgs.append(f"rotor {r['label']}: no usable scan" + ("" if strict else "; left harmonic"))
            harmonic.append(r["label"])
            reasons.append("no usable scan")
    if harmonic and strict:
        return None, msgs, "missing", None, None
    # an explicit list of what the builder is given: nothing else in a record or in
    # meta.json can reach the species
    freq = {key: ex["freq"].get(key) for key in ("symbols", "coords", "frequencies", "modes",
                                                 "energy_hartree", "sigma_ext")}
    freq["mult"] = meta["mult"]
    label = f"{meta['canonical_smiles']} ({meta['method']}/{meta['basis']})"
    while True:
        # every rotor of the species must replace exactly one harmonic mode; a rotor
        # for which no mode can be named is taken out (left harmonic) or stops the build
        scans = [{"dihedral": list(r["dihedral"]), "label": r["label"], "sigma": r.get("sigma", 1),
                  **({"mode": r["mode"]} if "mode" in r else {}),
                  "theta_deg": list(s["theta_deg"]), "energy_hartree": list(s["energy_hartree"])}
                 for r, s in zip(meta["rotors"], ex["scans"]) if r["label"] not in harmonic]
        warn, rep = list(ex["warnings"]), {}
        try:
            sp = build_species(freq, scans, label=label, scale=_scale_for(meta, scale),
                               messages=warn, report=rep)
        except ValueError as e:
            return refused(msgs, [str(e)])
        open_ = [(s["label"], how) for s, how in zip(scans, rep["assignment"]) if how in ("none", "open")]
        if not open_:
            break
        why = {"none": "no mode could be assigned: the frequency record holds no normal modes",
               "open": "no mode could be assigned: the normal modes fit two modes equally well"}
        for lab, how in open_:
            msgs.append(f"rotor {lab}: {why[how]}" + (
                ". Give the mode it replaces as \"mode\" in meta.json (1-based position among the "
                "real frequencies), or collect with strict=False (--allow-missing) to leave the rotor "
                "harmonic" if strict else "; left harmonic"))
            harmonic.append(lab)
            reasons.append(why[how])
        if strict:
            return None, msgs, "missing", None, None
    for s, r, how in zip(scans, sp["rotors"], rep["assignment"]):
        if how == "explicit":
            unknown.append(f"rotor {s['label']}: the mode it replaces (mode {r['mode']}, "
                           f"{r['frequency']} cm-1) is given by hand in meta.json and is not "
                           "confirmed by normal modes")
    if unknown and not accept_unverified:
        return None, msgs + [
            f"{d.name} cannot be verified: " + "; ".join(unknown) + ". It is not used. If you "
            "know what these records are, pass accept_unverified=True (--accept-unverified): the "
            "species is then built and marked as not verified."], "unverified", None, None
    msgs += warn
    sp["smiles"] = meta["canonical_smiles"]
    text = json.dumps(sp, indent=1)
    order = [r["label"] for r in meta["rotors"]]
    pairs = sorted(zip(harmonic, reasons), key=lambda x: order.index(x[0]))
    prov = {"schema": PROVENANCE_SCHEMA, "status": _status_of(unknown, harmonic),
            "identity": _identity(meta), "scale_request": scale, "scale": sp.get("scale", {}),
            "strict": bool(strict), "rotors_harmonic": [p[0] for p in pairs],
            "harmonic_reasons": [p[1] for p in pairs], "unverified": unknown, "warnings": warn,
            "sources": {p.name: _sha256(p) for p in _expected_sources(d, meta) if p.exists()},
            "species_sha256": hashlib.sha256(text.encode()).hexdigest()}
    # the species and its record are checked against the rules a later lookup applies,
    # and the species is built once, before anything is written
    why = _record_problem(prov, meta) or _species_problem(json.loads(text), meta, prov)
    if why is None:
        try:
            from .species import Species
            built = Species.from_dict(json.loads(text))
            if any(k is None for k in built._replaced):
                why = "a rotor of the species replaces no harmonic mode"
        except ValueError as e:
            why = f"the species cannot be built from these records ({e})"
    if why:
        return refused(msgs, [why])
    msgs += _status_notes(d, prov)
    return sp, msgs, None, text, prov


def _collect(d, scale="auto", strict=True, accept_unverified=False):
    """collect() with the reason for a refusal: (species or None, messages, reason).
    Builds with _build() and writes species.json and its record."""
    d = Path(d)
    sp, msgs, reason, text, prov = _build(d, scale, strict, accept_unverified)
    if sp is None:
        return None, msgs, reason
    target = d / "species.json"
    if target.exists() and target.read_text() != text:
        # keep a species file that this function did not write (edited, or of unknown origin)
        try:
            old = json.loads((d / PROVENANCE).read_text()).get("species_sha256")
        except (OSError, ValueError, AttributeError):
            old = None
        if old != _sha256(target):
            keep = d / f"species.replaced-{_sha256(target)[:12]}.json"
            keep.write_bytes(target.read_bytes())
            msgs.append(f"{d.name}: the species.json that was there differs from the one built now "
                        f"and is not one this program recorded; it is kept as {keep.name}")
    target.write_text(text)
    (d / PROVENANCE).write_text(json.dumps(prov, indent=1))
    return sp, msgs, None


def collect(d, scale="auto", strict=True, accept_unverified=False) -> tuple[dict | None, list[str]]:
    """Build <d>/species.json from the outputs present.  Returns (species dict or
    None, messages).

    meta.json and the source records are checked first (see STATUSES for the list):
    backend, level of theory, charge, multiplicity, atom order, finite numbers of the
    right shape, and for every scan the dihedral, the step and one full turn; for a
    Gaussian scan also normal completion and the dihedral measured in every geometry.
    A contradiction is a refusal.  A record that does not state what it is (older Psi4
    records, an unreadable route), or a replaced mode given by hand, makes the entry
    unverifiable: refused unless ``accept_unverified``, and then marked.  With
    ``strict`` a rotor without a usable scan, or without a mode it can be shown to
    replace, is an error; otherwise that rotor stays a harmonic oscillator and the
    species is marked partial.  The status, its reasons and the warnings of the build
    are written to species.provenance.json and repeated on every later lookup.  A
    species.json this program did not write is kept under another name before it is
    replaced."""
    sp, msgs, _ = _collect(d, scale, strict, accept_unverified)
    return sp, msgs


CHECKED = ("the structures have the atoms, the charge and the bonds of the SMILES; the records name "
           "the level of theory, charge, multiplicity, atoms, dihedrals and scan "
           "grid of the entry; every number is finite; the frequency record holds the complete set "
           "of vibrations; every scan geometry is on its grid and every scan energy belongs to its "
           "final geometry; each hindered rotor replaces one harmonic mode that the normal modes "
           "single out")
NOT_CHECKED = ("not checked, and yours to judge: that the calculations are right for your purpose "
               "(conformer, convergence, method and basis), stereochemistry, spin state and "
               "isotopes, the rotor symmetry numbers, and whether a "
               "one-dimensional rotor is a fair model of each torsion")


def status_text(prov: dict) -> str:
    """What a status means, for a person.  The word in the record ("verified") is a
    token for programs; it says that the checks of the records passed, not that the
    chemistry is right."""
    if prov["status"] == "verified":
        return f"record checks passed (status: verified). Checked: {CHECKED}. {NOT_CHECKED[0].upper()}{NOT_CHECKED[1:]}."
    if prov["status"] == "partial":
        return ("record checks passed for what is there, but the species is incomplete (status: "
                "partial): rotor(s) " + ", ".join(prov["rotors_harmonic"]) + " are harmonic "
                f"oscillators, not hindered rotors. {NOT_CHECKED[0].upper()}{NOT_CHECKED[1:]}.")
    return ("record checks NOT passed (status: unverified): used on your word. Not stated by the "
            "records: " + "; ".join(prov["unverified"]) + ".")


def _find(lib: Path, can: str):
    """The directory of the entry for a canonical SMILES, or None.  Reads only."""
    lib = Path(lib)
    index = {}
    if (lib / "index.json").exists():
        try:
            index = json.loads((lib / "index.json").read_text())
        except ValueError:
            index = None
        if not isinstance(index, dict):
            raise ValueError(f"{lib / 'index.json'} cannot be read as the index of a library")
    if isinstance(index.get(can), str):
        dd = lib / index[can]
        if (dd / "meta.json").exists():
            return dd
        if _results(dd):
            raise ValueError(
                f"{dd} holds results ({', '.join(_results(dd)[:4])}) but no meta.json, so what they "
                "were computed for is not recorded. It is not used and not prepared again. Use "
                "another --lib, or move that directory away.")
    Chem = _chem()
    for mp in sorted(lib.glob("*/meta.json")):       # an entry made with `smiles prepare --name`
        try:
            named = json.loads(mp.read_text())
        except ValueError:
            continue
        named = named.get("canonical_smiles") if isinstance(named, dict) else None
        if named == can or (Chem is not None and _canonical(Chem, named) == can):
            return mp.parent
    return None


def _locate(smiles: str, lib, backend, scale, prep):
    """The checks of a request that write nothing and start nothing, shared by plan()
    and ensure(): (canonical SMILES, directory or None, meta or None, reasons).

    A request that cannot be met as it is put raises ValueError: an unknown backend
    or scale, a scan step that cannot be used, a SMILES that cannot be read, an entry
    that holds another molecule or was made with other settings.  ``reasons`` is not
    empty if the entry itself cannot be used (meta.json unreadable or malformed, or
    not the molecule it names): nothing is then built from it and nothing is started
    in it."""
    lib = Path(lib)
    _check_scale(scale)
    if backend not in BACKENDS:
        raise ValueError(f"unknown backend {backend!r}; known backends: {', '.join(BACKENDS)}")
    if "step" in prep and _step_problem(prep["step"]):
        raise ValueError(_step_problem(prep["step"]))
    Chem, _, _ = _rdkit()
    can = _canonical(Chem, smiles)
    if can is None:
        raise ValueError(f"cannot parse SMILES {smiles!r}")
    d = _find(lib, can)
    if d is None:
        return can, None, None, []
    try:
        meta = json.loads((d / "meta.json").read_text())
    except ValueError:
        return can, d, None, [f"{d / 'meta.json'} cannot be read"]
    stop = _meta_problems(meta)
    if stop:
        return can, d, meta, stop
    # the library entry must be this molecule, made with the settings now asked for
    if _canonical(Chem, meta["canonical_smiles"]) != can:
        raise ValueError(f"{d} holds {meta.get('canonical_smiles')}, not {can}: "
                         "index.json points at the wrong entry.")
    asked = {"backend": backend, **{k: prep[k] for k in ("method", "basis") if k in prep}}
    diff = {k: (meta.get(k), v) for k, v in asked.items()
            if str(meta.get(k)).lower() != str(v).lower()}
    if "step" in prep and (meta.get("step_deg") is None
                           or abs(float(meta["step_deg"]) - float(prep["step"])) > 1e-9):
        diff["step_deg"] = (meta.get("step_deg"), prep["step"])
    stop = _identity_problems(d, meta)[0]
    if "skip_rotors" in prep and not stop:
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
    return can, d, meta, stop


def run_problems(d) -> list[str]:
    """Why no Psi4 calculation may be started or continued in the entry <d> (empty
    list: nothing stands in the way).  These are the refusals a collection of the
    entry would give, found before anything is set up: a meta.json that cannot be
    used, an entry that is not the molecule it names, records of another program,
    records that contradict meta.json or each other, and results without the
    frequency record they would belong to."""
    d = Path(d)
    try:
        meta = json.loads((d / "meta.json").read_text())
    except (OSError, ValueError):
        return [f"{d / 'meta.json'} cannot be read"]
    bad = _meta_problems(meta)
    if bad or meta.get("backend") != "psi4":
        return bad
    bad = list(_examine(d, meta)["refuse"])
    left = [n for n in _results(d) if n != "psi4_output.dat"]
    if not bad and not (d / "psi4_freq.json").exists() and left:
        bad.append(f"{d} holds {', '.join(left[:4])} but no psi4_freq.json: the entry is incomplete "
                   "in a way a run does not leave behind")
    # a scan that is still to be made needs its step before anything is set up (the
    # backend reaches the step only after the frequencies).  Records that are complete
    # are read with the step they hold: that needs no declared step and starts nothing.
    todo = [r for k, r in enumerate(meta["rotors"], 1) if not (d / f"psi4_scan{k}.json").exists()]
    if not bad and todo and (meta.get("step_deg") is None or _step_problem(meta["step_deg"])):
        bad.append(
            f"meta.json declares no scan step (step_deg) and {len(todo)} scan(s) are still to be "
            f"made (rotor {', '.join(str(r.get('label')) for r in todo)}): the step is not guessed "
            "and not taken from another scan. Add \"step_deg\" to meta.json (30 is the default "
            "of `hr1d smiles prepare`)")
    return bad


def _stands_on_record(d: Path, meta: dict, scale):
    """(a stored species of the entry <d> is served without a build, why not).

    The first is True where ensure() returns the stored species on its build record:
    the record is whole and describes this entry and this species file (_stale), and
    recorded source records are absent, all of them, or some of them with those
    still present unchanged and readable.  Whether the species may then be *used*
    (its status against the consent given) is ensure()'s decision and is not judged
    here.  The second is what a collection would refuse in the records still
    present; the first is then False."""
    if not (d / "species.json").exists() or _foreign_records(d, meta):
        return False, []
    why, notes, prov = _stale(d, meta, scale)
    if why is not None or not notes:
        return False, []
    if not _source_files(d, meta):
        return True, []
    ex = _examine(d, meta)
    if ex["refuse"]:
        return False, list(ex["refuse"])
    return set(ex["unknown"]) <= set(prov["unverified"]), []


def reaction_problems(smiles_list, lib, backend="g16", scale="auto", **prep) -> list[str]:
    """Why nothing should be prepared or started for a set of species that are needed
    together (the species of one reaction): one line for every species whose library
    entry cannot be used as it is (empty list: nothing stands in the way).

    ensure() and plan() judge one species.  A reaction needs all of its species, so
    `hr1d rxn` asks this first and prepares and starts nothing for any of them when
    one cannot be used: a calculation for the others would be work for a reaction
    that cannot be evaluated.  Three questions are kept apart:

      may a stored species be reused?   As a lookup decides it (_stands_on_record):
          a species whose source records were removed stands on its build record,
          and the checks for starting a calculation are not applied to it.
      may a calculation be started or continued?   run_problems(), for a Psi4 entry
          in which something is still to be computed or collected.
      do the records contradict the entry?   What a collection of the entry would
          refuse outright (_examine), for the records of either program that are
          present, and what _locate() reports.

    Not judged here: whether a species needs consent (--accept-unverified,
    --allow-missing).  That is known only when the species is built, so the command
    can still stop at such a species after it has started another.  A species that
    only waits for its calculation, for Gaussian jobs, or for `hr1d smiles run` is
    not a reason.  A request that _locate() refuses with an error (another molecule,
    other settings) raises ValueError here as it does there.  Writes nothing and
    starts nothing."""
    out = []
    for smi in dict.fromkeys(smiles_list):
        can, d, meta, stop = _locate(smi, lib, backend, scale, prep)
        if d is not None and not stop and meta is not None:
            reused, stop = _stands_on_record(d, meta, scale)
            if reused or stop:
                pass
            elif _backend_of(d, meta) == "psi4":
                stop = run_problems(d)
                if not stop and not (d / "psi4_freq.json").exists() and _results(d):
                    stop = [f"{d} holds results but no psi4_freq.json"]
            elif _source_files(d, meta):
                stop = list(_examine(d, meta)["refuse"])
        if stop:
            out.append(f"{can} ({d}): " + "; ".join(stop))
    return out


def scale_text(method, basis, scale) -> str:
    """The frequency scaling a request leads to, in words."""
    _check_scale(scale)
    f = _scale_for({"method": method, "basis": basis}, scale)
    if not f:
        why = {"none": "asked for", "auto": f"--scale auto scales only B3LYP/CBSB7, and this is "
               f"{method}/{basis}"}.get(scale, "")
        return f"no frequency scaling ({why})"
    return ("Scott-Radom factors for B3LYP/CBSB7: " + ", ".join(
        f"{k.replace('scale_', '')} {v}" for k, v in f.items())
        + (f" (asked for by name; the level is {method}/{basis})"
           if (str(method).lower(), str(basis).lower()) != ("b3lyp", "cbsb7") else ""))


def plan(smiles: str, lib, backend="g16", compute=True, skip_rotors=(), scale="auto",
         **prep) -> list[str]:
    """What ensure() would do for this SMILES, as lines of text.  Writes nothing and
    starts nothing.  The request is judged by the checks ensure() applies (_locate):
    what ensure() would refuse with an error is refused here with the same error, and
    an entry it would not use is reported as not used."""
    can, d, meta, stop = _locate(smiles, lib, backend, scale, prep)
    if d is not None and stop:
        return [f"{can}: entry {d}",
                "  next: nothing is built and nothing is started: the entry is not used ("
                + "; ".join(stop) + ")"]
    if d is None:
        meta = from_smiles(smiles)
        rot = [r for k, r in enumerate(meta["rotors"], 1) if k not in set(skip_rotors)]
        left = [r["label"] for k, r in enumerate(meta["rotors"], 1) if k in set(skip_rotors)]
        where = f"no entry in {lib} yet"
        n = int(round(360.0 / float(prep.get("step", 30.0))))
        if backend == "psi4":
            todo = ("a Psi4 calculation will start now, on this machine: optimisation, frequencies"
                    + (f" and {len(rot)} relaxed scan(s) of {n} optimisations each" if rot else "")
                    if compute else "nothing is computed (compute=False)")
        else:
            todo = ("Gaussian input files and a batch script will be written; no calculation is "
                    "started. Run them yourself, then repeat the command")
    else:
        rot, left = list(meta["rotors"]), []
        where = f"entry {d}"
        res = _results(d)
        if (d / "species.json").exists():
            todo = ("a species is stored: it is checked against its records and reused, or rebuilt "
                    "from them; no calculation is started")
        elif _backend_of(d, meta) == "psi4" and not res and compute and run_problems(d):
            todo = ("nothing is started: " + "; ".join(run_problems(d)))
        elif _backend_of(d, meta) == "psi4" and not res:
            n = int(round(360.0 / float(meta["step_deg"]))) if meta.get("step_deg") else None
            todo = ("a Psi4 calculation will start now, on this machine: optimisation, frequencies"
                    + (f" and {len(rot)} relaxed scan(s)" + (f" of {n} optimisations each" if n else "")
                       if rot else "")
                    if compute else "nothing is computed (compute=False)")
        elif _backend_of(d, meta) == "psi4" and not (d / "psi4_freq.json").exists():
            todo = (f"results are present ({', '.join(res[:3])}) but no psi4_freq.json: the entry is "
                    "not used and no calculation is started")
        elif _backend_of(d, meta) == "psi4":
            todo = (f"results are present ({', '.join(res[:3])}): they are checked and collected; no "
                    f"calculation is started. An interrupted run is resumed with `hr1d smiles run {d}`")
        else:
            todo = ("the Gaussian output files present are read; no calculation is started"
                    if res else "the Gaussian inputs are there and have not been run; no "
                    "calculation is started")
    out = [f"{can}: {meta.get('formula') or ''} charge {meta['charge']}, multiplicity {meta['mult']}, "
           f"{len(meta['symbols'])} atoms; {where}"]
    if d is None:
        out.append("  structure: the lowest of up to 30 force-field conformers (RDKit); it is the "
                   "starting point of the optimisation, not a conformer search at the level of theory")
    if not rot:
        out.append("  rotors: none found (no single bond outside a ring with two or more "
                   "neighbours at each end)" if d is None else "  rotors: none in this entry")
    for r in rot:
        a, b, c, e = r["dihedral"]
        out.append(f"  rotor {r['label']}: scanned dihedral {a}-{b}-{c}-{e} (atom numbers), about bond "
                   f"{b}-{c}, symmetry number {r.get('sigma', 1)}"
                   + (f", replaces mode {r['mode']} (given by hand)" if "mode" in r else ""))
    if left:
        out.append("  left out on request (they stay harmonic oscillators): " + ", ".join(left))
    out.append("  next: " + todo)
    return out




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
    match = _graph_match(Chem, smiles, meta["symbols"], meta["coords"])   # stored atom for SMILES atom k
    if match is None:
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
    # the request and the entry are checked before anything is written or started
    can, d, meta, stop = _locate(smiles, lib, backend, scale, prep)
    if d is None:
        d = prepare(smiles, lib, backend=backend, **prep)
        index = json.loads((lib / "index.json").read_text()) if (lib / "index.json").exists() else {}
        index[can] = d.name
        (lib / "index.json").write_text(json.dumps(index, indent=1))
        meta = json.loads((d / "meta.json").read_text())
    elif stop:
        return None, [m + ": the entry is not used" for m in stop] + [f"{can}: inputs are in {d}"]
    rebuilt_because = None
    if (d / "species.json").exists():
        # what a fresh collection would refuse is not served from an earlier build
        stop = _foreign_records(d, meta)
        why, notes, prov = (None, [], None) if stop else _stale(d, meta, scale)
        stored = prov
        if stop:
            return None, [m + ": the entry is not used" for m in stop] + [f"{can}: inputs are in {d}"]

        def permit(prov=None):
            prov = prov or stored
            if prov["status"] == "unverified" and not accept_unverified:
                raise ValueError(
                    f"{d / 'species.json'} is marked unverified ({'; '.join(prov['unverified'])}). "
                    "It is used only with accept_unverified=True (--accept-unverified).")
            if prov["rotors_harmonic"] and not allow_partial:
                raise ValueError(
                    f"{d / 'species.json'} is incomplete: rotor(s) {', '.join(prov['rotors_harmonic'])} "
                    "were left harmonic (" + "; ".join(sorted(set(prov["harmonic_reasons"]))) + "). It "
                    "is used only with allow_partial=True (--allow-missing); otherwise supply what "
                    "is missing and collect again.")

        present = _source_files(d, meta)
        if not present:
            # a species passed on without its outputs: it stands on its build record
            if why is not None:
                raise ValueError(
                    f"{d / 'species.json'} cannot be verified ({why}) and the source records it "
                    "would be rebuilt from are not there. It is not used. Put the output files "
                    f"back and run `hr1d smiles collect {d}`, or use another --lib.")
            permit()
            return d / "species.json", notes + list(prov["warnings"]) + _status_notes(d, prov)
        if why is None and notes:
            # some of the recorded sources are gone: those present are the recorded ones
            # (compared by _stale) and are read again; for the others the record stands
            ex = _examine(d, meta)
            if ex["refuse"]:
                return None, ([m + ": the entry is not used" for m in ex["refuse"]]
                              + [f"{can}: inputs are in {d}"])
            if set(ex["unknown"]) <= set(prov["unverified"]):
                permit()
                return d / "species.json", notes + list(prov["warnings"]) + _status_notes(d, prov)
            why = "its provenance record does not state what the source records leave open"
        elif why is None:
            # every recorded source is present: the entry is built again from them
            # (nothing is written) and the stored species is used only if it is,
            # to the byte, what they give now, with the same record.  What the records
            # give decides whether consent is needed, not what the stored record says:
            # the build is made with every permission first, and the permissions asked
            # for are then held against its result.
            sp, msgs, reason, text, new = _build(d, scale, strict=False, accept_unverified=True)
            if reason == "refused":
                return None, msgs + [f"{can}: inputs are in {d}"]
            if sp is not None:
                # "strict" records the option of the build, not a property of the species
                def same(a, b):
                    return _written({k: v for k, v in a.items() if k != "strict"}) == \
                           _written({k: v for k, v in b.items() if k != "strict"})
                if (text == (d / "species.json").read_text()
                        and same(new, json.loads((d / PROVENANCE).read_text()))):
                    permit(new)
                    return d / "species.json", msgs
                why = "it is not what its source records give now, or its record is not theirs"
            else:
                why = "its source records no longer give it under the options asked for"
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
        stop = run_problems(d)
        if stop:
            return None, ([m + ": no calculation is started and the entry is not used" for m in stop]
                          + [f"{can}: inputs are in {d}"])
        from . import psi4_backend
        psi4_backend.run(d, threads=threads)
    sp, msgs, reason = _collect(d, scale=scale, strict=not allow_partial,
                                accept_unverified=accept_unverified)
    if reason == "unverified":
        raise ValueError(msgs[-1])
    if sp is None:
        if _backend_of(d, meta) == "psi4" and reason == "missing":
            gone = [p.name for p in _expected_sources(d, meta)[1:] if not p.exists()]
            if gone:
                msgs.append(
                    f"{can}: the Psi4 calculation in {d} is not complete ({', '.join(gone)} missing: "
                    "interrupted?). This command starts no calculation in an entry that already "
                    f"holds results. Resume it with `hr1d smiles run {d}` (finished pieces are "
                    "kept), then repeat this command")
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
