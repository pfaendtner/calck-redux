"""Controls written for the reviewer's fourth-round findings (see AUDIT.md).

Written before the corrections.  Each test has negative controls (input that
must be refused or reported) and positive controls (legitimate input that
must keep working).  No quantum chemistry is run: the library tests use
made-up source records in a temporary directory (their numbers have no
scientific meaning), scan continuation uses a stub in place of the optimiser,
and the Psi4 backend is replaced by a function that fails if it is called.
"""
import hashlib
import json
import shutil
import sys
import warnings
from pathlib import Path

import numpy as np
import pytest

from hr1d import FourierPotential, hindered_rotor, reduced_moment
from hr1d.constants import KB_CM, KCAL_TO_CM
from hr1d.species import Rotor, Species

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).parent))


# ---------------------------------------------------------------- helpers
def _sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def _modes(meta):
    """Made-up frequencies and an orthonormal set of mass-weighted mode vectors whose
    first members are the torsions of the entry's rotors.  (Until round 6 the vectors
    were single-atom displacements, some of them repeated at different frequencies;
    real normal modes are orthogonal, and the library now refuses an assignment that
    such repeated vectors leave open.)"""
    from hr1d.assign import torsion_vector
    from hr1d.inertia import find_top, masses_of
    sym, xyz = meta["symbols"], np.array(meta["coords"], float)
    nvib = 3 * len(sym) - 6
    cols = []
    for r in meta["rotors"]:
        a, b, c, _ = [i - 1 for i in r["dihedral"]]
        cols.append(torsion_vector(sym, xyz, b, c, find_top((sym, xyz), c, b)))
    q, _ = np.linalg.qr(np.array(cols + list(np.eye(3 * len(sym)))).T)
    modes = q[:, :nvib].T / np.sqrt(np.repeat(masses_of(sym), 3))[None, :]
    return [300.0 + 97.0 * k for k in range(nvib)], modes


def _psi4_sources(d, legacy=False):
    """Psi4-format source records for the entry in <d>, with made-up numbers.
    ``legacy``: as written before the records named their own calculation."""
    meta = json.loads((d / "meta.json").read_text())
    freqs, modes = _modes(meta)
    freq = {"symbols": meta["symbols"], "coords": meta["coords"], "energy_hartree": -79.0,
            "frequencies": freqs, "modes": modes.tolist(), "mult": meta["mult"], "program": "stub"}
    if not legacy:
        freq.update(method=meta["method"], basis=meta["basis"], charge=meta["charge"])
    (d / "psi4_freq.json").write_text(json.dumps(freq))
    th = np.arange(0.0, 360.0 + 1e-9, float(meta["step_deg"]))
    from hr1d.inertia import find_top, rotate_top
    for k, r in enumerate(meta["rotors"], 1):
        e = -79.0 + 1.5 * (1 - np.cos(3 * np.radians(th))) / 627.5095
        rec = {"theta_deg": th.tolist(), "energy_hartree": e.tolist()}
        if not legacy:
            # the geometry of every point, as the backend stores it since version 0.4.0
            _, b, c, _ = [i - 1 for i in r["dihedral"]]
            xyz = np.array(meta["coords"], float)
            top = find_top((meta["symbols"], xyz), c, b)
            rec["coords"] = [rotate_top(xyz, (b, c), top, t).tolist() for t in th]
            rec.update(dihedral=r["dihedral"], step_deg=meta["step_deg"], method=meta["method"],
                       basis=meta["basis"], charge=meta["charge"], mult=meta["mult"],
                       freq_sha256=_sha(d / "psi4_freq.json"))
        (d / f"psi4_scan{k}.json").write_text(json.dumps(rec))


def _g16_sources(d, step=None):
    """Gaussian-layout logs (tests/fake_g16.py) for the entry in <d>; route B3LYP/CBSB7."""
    import fake_g16
    from hr1d.inertia import find_top, rotate_top
    meta = json.loads((d / "meta.json").read_text())
    step = step or float(meta["step_deg"])
    sym, xyz = meta["symbols"], np.array(meta["coords"], float)
    freqs, modes = _modes(meta)
    fake_g16.freq_log(d / f"{meta['name']}_optfreq.log", sym, xyz, -79.0, freqs, modes,
                      charge=meta["charge"], mult=meta["mult"])
    for k, r in enumerate(meta["rotors"], 1):
        a, b, c, _ = [i - 1 for i in r["dihedral"]]
        top = find_top((sym, xyz), c, b)
        n = int(round(360 / step))
        geoms = [rotate_top(xyz, (b, c), top, j * step) for j in range(n + 1)]
        e = [-79.0 + 1.5 * (1 - np.cos(3 * np.radians(j * step))) / 627.5095 for j in range(n + 1)]
        fake_g16.scan_log(d / f"{meta['name']}_scan{k}.log", sym, r["dihedral"], step, geoms, e,
                          charge=meta["charge"], mult=meta["mult"])


def _entry(tmp_path, smiles="CC", name="ethane", backend="psi4", legacy=False, **kw):
    from hr1d import smiles as S
    kw = {"method": "B3LYP", "basis": "CBSB7", **kw}
    d = S.prepare(smiles, tmp_path, name=name, backend=backend, **kw)
    (_psi4_sources(d, legacy) if backend == "psi4" else _g16_sources(d))
    return S, d


def _no_backend(monkeypatch):
    """Any attempt to start an electronic-structure calculation fails the test."""
    import hr1d.psi4_backend as B

    def boom(*a, **k):
        raise AssertionError("an electronic-structure calculation was started")
    monkeypatch.setattr(B, "run", boom)


LVL = dict(method="B3LYP", basis="CBSB7")


# ---------------------------------------------------------------- library: positive controls
@pytest.mark.parametrize("backend", ["psi4", "g16"])
def test_library_verified_entry_is_built_recorded_and_reused(tmp_path, monkeypatch, backend):
    pytest.importorskip("rdkit")
    _no_backend(monkeypatch)
    S, d = _entry(tmp_path, backend=backend)
    p, msgs = S.ensure("CC", tmp_path, backend=backend, step=30.0, skip_rotors=(), **LVL)
    assert p == d / "species.json" and len(json.loads(p.read_text())["rotors"]) == 1
    prov = json.loads((d / S.PROVENANCE).read_text())
    assert prov["status"] == "verified"
    assert set(prov["sources"]) == {q.name for q in S._source_files(d, json.loads((d / "meta.json").read_text()))}
    assert len(prov["sources"]) == 2
    h = _sha(p)
    monkeypatch.setattr(S, "collect", lambda *a, **k: (_ for _ in ()).throw(AssertionError("rebuilt")))
    p2, msgs2 = S.ensure("C-C", tmp_path, backend=backend, **LVL)     # same molecule, written differently
    # (round 6: the warnings of the build are repeated on every lookup; before, a reuse
    # returned no message at all)
    assert p2 == p and _sha(p2) == h and msgs2 == prov["warnings"]


# ---------------------------------------------------------------- library: the source records are checked
@pytest.mark.parametrize("backend", ["psi4", "g16"])
def test_library_rebuild_checks_the_scan_grid_actually_in_the_records(tmp_path, monkeypatch, backend):
    """The reviewer's first counterexample: the metadata and the request are changed
    to 60 degrees while the records hold a 30-degree scan."""
    pytest.importorskip("rdkit")
    _no_backend(monkeypatch)
    S, d = _entry(tmp_path, backend=backend)
    p, _ = S.ensure("CC", tmp_path, backend=backend, **LVL)
    before = {q.name: _sha(q) for q in (p, d / S.PROVENANCE)}
    meta = json.loads((d / "meta.json").read_text())
    meta["step_deg"] = 60.0
    (d / "meta.json").write_text(json.dumps(meta))
    p2, msgs = S.ensure("CC", tmp_path, backend=backend, step=60.0, **LVL)
    assert p2 is None, "a species was returned for a 60-degree request from 30-degree records"
    assert any("30" in m and "60" in m for m in msgs)
    assert not any("rebuilt" in m for m in msgs)                # nothing announced that did not happen
    assert {q.name: _sha(q) for q in (p, d / S.PROVENANCE)} == before


def test_library_scanned_dihedral_must_be_the_rotor_named_in_the_metadata(tmp_path, monkeypatch):
    pytest.importorskip("rdkit")
    _no_backend(monkeypatch)
    for backend in ("psi4", "g16"):
        S, d = _entry(tmp_path / backend, backend=backend)
        meta = json.loads((d / "meta.json").read_text())
        a, b, c, e = meta["rotors"][0]["dihedral"]
        other = next(k for k in range(1, 9) if k not in (a, b, c, e) and meta["symbols"][k - 1] == "H"
                     and abs(np.linalg.norm(np.subtract(meta["coords"][k - 1], meta["coords"][b - 1])) - 1.09) < 0.1)
        meta["rotors"][0]["dihedral"] = [other, b, c, e]          # same bond, another reference atom
        (d / "meta.json").write_text(json.dumps(meta))
        sp, msgs = S.collect(d)
        assert sp is None and any("dihedral" in m for m in msgs)
        meta["rotors"][0]["dihedral"] = [e, c, b, a]              # the same dihedral, written backwards
        (d / "meta.json").write_text(json.dumps(meta))
        if backend == "psi4":
            _psi4_sources(d)
        sp, msgs = S.collect(d)
        assert sp is not None


def test_library_partial_collection_is_not_reused_silently(tmp_path, monkeypatch):
    pytest.importorskip("rdkit")
    _no_backend(monkeypatch)
    S, d = _entry(tmp_path)
    (d / "psi4_scan1.json").unlink()
    sp, msgs = S.collect(d)                                       # strict: refused
    assert sp is None and not (d / "species.json").exists()
    sp, msgs = S.collect(d, strict=False)                         # explicit consent
    assert sp is not None and sp["rotors"] == [] and any("harmonic" in m for m in msgs)
    prov = json.loads((d / S.PROVENANCE).read_text())
    assert prov["status"] == "partial" and prov["rotors_harmonic"] == [json.loads((d / "meta.json").read_text())["rotors"][0]["label"]]
    with pytest.raises(ValueError, match="incomplete|missing"):   # ordinary use: not served, nothing computed
        S.ensure("CC", tmp_path, backend="psi4", **LVL)
    for _ in range(2):                                            # the consent has to be repeated; so is the warning
        p, msgs = S.ensure("CC", tmp_path, backend="psi4", allow_partial=True, **LVL)
        assert p == d / "species.json" and any("harmonic" in m for m in msgs)


def test_library_does_not_mix_backends(tmp_path, monkeypatch):
    pytest.importorskip("rdkit")
    _no_backend(monkeypatch)
    S, d = _entry(tmp_path, backend="g16")
    for f in d.glob("*.log"):
        f.unlink()
    _psi4_sources(d)                                              # Psi4 records in a Gaussian entry
    p, msgs = S.ensure("CC", tmp_path, backend="g16", **LVL)
    assert p is None and any("Psi4" in m for m in msgs)
    _g16_sources(d)                                               # both kinds present: still not used
    p, msgs = S.ensure("CC", tmp_path, backend="g16", **LVL)
    assert p is None and any("Psi4" in m for m in msgs)
    for f in d.glob("psi4_*.json"):
        f.unlink()
    p, msgs = S.ensure("CC", tmp_path, backend="g16", **LVL)
    assert p == d / "species.json"


@pytest.mark.parametrize("field, value", [("mult", 3), ("charge", 1), ("method", "HF"), ("basis", "3-21G")])
def test_library_state_and_level_in_the_records_must_agree_with_the_metadata(tmp_path, monkeypatch, field, value):
    pytest.importorskip("rdkit")
    _no_backend(monkeypatch)
    S, d = _entry(tmp_path)
    for name in ("psi4_freq.json", "psi4_scan1.json"):            # in the frequency record, then in a scan
        S2, d2 = _entry(tmp_path / name / field)
        rec = json.loads((d2 / name).read_text())
        rec[field] = value
        (d2 / name).write_text(json.dumps(rec))
        if name == "psi4_freq.json":                              # keep the scan bound to the edited file
            sc = json.loads((d2 / "psi4_scan1.json").read_text())
            sc["freq_sha256"] = _sha(d2 / name)
            (d2 / "psi4_scan1.json").write_text(json.dumps(sc))
        p, msgs = S.ensure("CC", tmp_path / name / field, backend="psi4", accept_unverified=True, **LVL)
        assert p is None and any(field in m or str(value).lower() in m.lower() for m in msgs), (name, msgs)
        assert not (d2 / "species.json").exists()


def test_library_psi4_scan_is_bound_to_its_frequency_calculation(tmp_path, monkeypatch):
    pytest.importorskip("rdkit")
    _no_backend(monkeypatch)
    S, d = _entry(tmp_path)
    fr = json.loads((d / "psi4_freq.json").read_text())
    fr["energy_hartree"] = -79.5                                  # another calculation under the same name
    (d / "psi4_freq.json").write_text(json.dumps(fr))
    p, msgs = S.ensure("CC", tmp_path, backend="psi4", **LVL)
    assert p is None and any("psi4_scan1.json" in m for m in msgs)


def test_library_records_that_do_not_name_their_level_need_explicit_acceptance(tmp_path, monkeypatch):
    """Records written before they named their own calculation, or with the level
    removed: unknown evidence.  Not verified, not served by default, and marked."""
    pytest.importorskip("rdkit")
    _no_backend(monkeypatch)
    for case in ("legacy", "no basis", "no scan identity"):
        S, d = _entry(tmp_path / case.replace(" ", "_"), legacy=(case == "legacy"))
        if case == "no basis":
            fr = json.loads((d / "psi4_freq.json").read_text()); del fr["basis"]
            (d / "psi4_freq.json").write_text(json.dumps(fr))
            sc = json.loads((d / "psi4_scan1.json").read_text()); sc["freq_sha256"] = _sha(d / "psi4_freq.json")
            (d / "psi4_scan1.json").write_text(json.dumps(sc))
        if case == "no scan identity":
            sc = json.loads((d / "psi4_scan1.json").read_text())
            (d / "psi4_scan1.json").write_text(json.dumps({k: sc[k] for k in ("theta_deg", "energy_hartree")}))
        lib = d.parent
        with pytest.raises(ValueError, match="cannot be verified|unverified"):
            S.ensure("CC", lib, backend="psi4", **LVL)
        assert not (d / "species.json").exists()
        for _ in range(2):                                        # accepted explicitly: marked, and the warning stays
            p, msgs = S.ensure("CC", lib, backend="psi4", accept_unverified=True, **LVL)
            assert p == d / "species.json" and any("not verified" in m or "unverified" in m for m in msgs)
            assert json.loads((d / S.PROVENANCE).read_text())["status"] == "unverified"
        with pytest.raises(ValueError, match="cannot be verified|unverified"):   # and never upgraded
            S.ensure("CC", lib, backend="psi4", **LVL)


def test_library_metadata_missing_with_results_present_is_not_prepared_again(tmp_path, monkeypatch):
    pytest.importorskip("rdkit")
    _no_backend(monkeypatch)
    S, d = _entry(tmp_path)
    S.ensure("CC", tmp_path, backend="psi4", **LVL)
    (d / "meta.json").unlink()
    with pytest.raises(ValueError, match="holds results"):
        S.prepare("CC", tmp_path, name="ethane", backend="psi4", step=60.0, **LVL)
    (tmp_path / "index.json").write_text(json.dumps({"CC": "ethane"}))
    with pytest.raises(ValueError, match="holds results"):
        S.ensure("CC", tmp_path, backend="psi4", step=60.0, **LVL)
    assert not (d / "meta.json").exists()


def test_library_provenance_record_is_validated(tmp_path, monkeypatch):
    pytest.importorskip("rdkit")
    _no_backend(monkeypatch)
    S, d = _entry(tmp_path)
    p, _ = S.ensure("CC", tmp_path, backend="psi4", **LVL)
    good = (d / S.PROVENANCE).read_text()
    # malformed records, sources present: rebuilt from the sources, no crash
    for bad in ("[]", "{}", "null", json.dumps({**json.loads(good), "sources": {}}),
                json.dumps({k: v for k, v in json.loads(good).items() if k != "status"})):
        (d / S.PROVENANCE).write_text(bad)
        p, msgs = S.ensure("CC", tmp_path, backend="psi4", **LVL)
        assert p is not None and any("rebuilt" in m for m in msgs), bad
        assert json.loads((d / S.PROVENANCE).read_text())["status"] == "verified"
    # sources gone: a complete record still stands for the species (portable artifact) ...
    for f in d.glob("psi4_*.json"):
        f.unlink()
    p, msgs = S.ensure("CC", tmp_path, backend="psi4", **LVL)
    assert p is not None and any("not present" in m for m in msgs)
    # ... an emptied or malformed one does not
    for bad in ("[]", json.dumps({**json.loads(good), "sources": {}})):
        (d / S.PROVENANCE).write_text(bad)
        with pytest.raises(ValueError, match="cannot be verified"):
            S.ensure("CC", tmp_path, backend="psi4", **LVL)


def test_library_recovery_never_starts_a_calculation(tmp_path, monkeypatch):
    pytest.importorskip("rdkit")
    import hr1d.psi4_backend as B
    S, d = _entry(tmp_path)
    calls = []
    monkeypatch.setattr(B, "run", lambda *a, **k: calls.append(a))
    (d / "psi4_freq.json").unlink()                               # a scan left over, nothing else
    with pytest.raises(ValueError, match="no calculation"):
        S.ensure("CC", tmp_path, backend="psi4", **LVL)
    assert calls == []
    # a new entry may compute; compute=False only prepares
    p, msgs = S.ensure("CO", tmp_path, backend="psi4", compute=False, **LVL)
    assert p is None and calls == []
    S.ensure("CO", tmp_path, backend="psi4", **LVL)
    assert len(calls) == 1


def test_library_edited_species_is_kept_when_it_is_replaced(tmp_path, monkeypatch):
    pytest.importorskip("rdkit")
    _no_backend(monkeypatch)
    S, d = _entry(tmp_path)
    p, _ = S.ensure("CC", tmp_path, backend="psi4", **LVL)
    original = p.read_bytes()
    sp = json.loads(original); sp["sigma_ext"] = 99
    p.write_text(json.dumps(sp, indent=1))
    edited = p.read_bytes()
    p2, msgs = S.ensure("CC", tmp_path, backend="psi4", **LVL)
    assert p2.read_bytes() == original
    kept = [q for q in d.iterdir() if q.name.startswith("species.replaced")]
    assert len(kept) == 1 and kept[0].read_bytes() == edited
    assert any(kept[0].name in m for m in msgs)


def test_library_rotor_selection_is_compared_chemically_not_by_atom_number(tmp_path, monkeypatch):
    """An entry whose atoms are numbered differently from RDKit's (made by hand, as
    data/g16/C is) holds all rotors; asking for all of them must not be refused."""
    pytest.importorskip("rdkit")
    _no_backend(monkeypatch)
    from hr1d import smiles as S
    d = S.prepare("CCO", tmp_path, name="ethanol", backend="psi4", **LVL)
    meta = json.loads((d / "meta.json").read_text())
    n = len(meta["symbols"])
    perm = list(range(n))[::-1]                                   # new position k holds old atom perm[k]
    new_of = {old + 1: k + 1 for k, old in enumerate(perm)}
    meta["symbols"] = [meta["symbols"][i] for i in perm]
    meta["coords"] = [meta["coords"][i] for i in perm]
    for r in meta["rotors"]:
        r["dihedral"] = [new_of[a] for a in r["dihedral"]]
    (d / "meta.json").write_text(json.dumps(meta))
    _psi4_sources(d)
    assert len(meta["rotors"]) == 2
    for smi in ("CCO", "OCC"):
        p, _ = S.ensure(smi, tmp_path, backend="psi4", skip_rotors=(), **LVL)
        assert p == d / "species.json"
    for smi, skip in (("CCO", (1,)), ("OCC", (2,)), ("CCO", (1, 2))):
        with pytest.raises(ValueError, match="different settings"):
            S.ensure(smi, tmp_path, backend="psi4", skip_rotors=skip, **LVL)


def test_gaussian_route_level_keeps_parentheses_and_commas():
    from hr1d.smiles import _route_level
    assert _route_level("#P B3LYP/6-31G(d,p) Opt Freq") == ("b3lyp", "6-31g(d,p)")
    assert _route_level("# opt=(calcfc,ts,noeigentest) freq ub3lyp/6-31+g(d,p) scf=(tight,xqc)") == ("ub3lyp", "6-31+g(d,p)")
    assert _route_level("#p hf/3-21g,opt") == ("hf", "3-21g")
    assert _route_level("#P B3LYP/CBSB7 Opt=ModRedundant Geom=Check Guess=Read") == ("b3lyp", "cbsb7")
    assert _route_level("# opt freq") is None
    assert _route_level("# opt freq iop(3/76=1000007400)") is None


def test_library_real_gaussian_entries(tmp_path, monkeypatch):
    """The three entries of data/g16 (logs are local only): rebuilt byte for byte,
    refused when the metadata is altered, and all rotors may be asked for."""
    pytest.importorskip("rdkit")
    src = ROOT / "data" / "g16"
    if not (src / "C" / "C_optfreq.log").exists():
        pytest.skip("Gaussian log files are not in the repository")
    _no_backend(monkeypatch)
    from hr1d import smiles as S
    for name in ("C", "chloroethyl", "vinyl_chloride"):
        (tmp_path / name).mkdir()
        for f in (src / name).iterdir():
            if f.suffix in (".log", ".json"):
                shutil.copy(f, tmp_path / name / f.name)
        meta = json.loads((src / name / "meta.json").read_text())
        stored = (src / name / "species.json").read_bytes()
        p, msgs = S.ensure(meta["smiles"], tmp_path, backend="g16", step=30.0, skip_rotors=(), **LVL)
        assert p is not None and p.read_bytes() == stored, (name, msgs)
        assert json.loads((tmp_path / name / S.PROVENANCE).read_text())["status"] == "verified"
    meta = json.loads((tmp_path / "C" / "meta.json").read_text())
    meta["step_deg"] = 60.0
    (tmp_path / "C" / "meta.json").write_text(json.dumps(meta))
    p, msgs = S.ensure(meta["smiles"], tmp_path, backend="g16", step=60.0, **LVL)
    assert p is None and any("30" in m and "60" in m for m in msgs)


# ---------------------------------------------------------------- scan restart
def _scan_setup(tmp_path, monkeypatch):
    sys.path.insert(0, str(ROOT / "qm"))
    import driver
    calls = []

    def stub(name, symbols, coords, charge, mult, method, basis, **kw):
        """Stands in for the optimiser: returns the coordinates it was given."""
        calls.append(kw.get("ledger_tag"))
        return {"coords": np.asarray(coords).tolist(), "energy_hartree": -1.0 - 1e-4 * len(calls),
                "n_opt_steps": 1, "wall_s": 0.0, "cpu_s": 0.0}
    monkeypatch.setattr(driver, "ROOT", tmp_path)
    monkeypatch.setattr(driver, "optimize", stub)
    start = dict(symbols=["H", "O", "O", "H"], charge=0, mult=1, method="B3LYP", basis="CBSB7",
                 energy_hartree=-1.0,
                 coords=[[0.9, 0.3, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 1.45], [-0.5, 0.8, 1.75]])
    return driver, start, calls, tmp_path / "data" / "scans" / "x.json"


def _edit(path, fn):
    rec = json.loads(path.read_text())
    fn(rec)
    path.write_text(json.dumps(rec).replace("NaN", "NaN"))
    return path.read_bytes()


def test_scan_restart_checks_every_stored_point(tmp_path, monkeypatch):
    driver, start, calls, out = _scan_setup(tmp_path, monkeypatch)
    args = ("x", start, [1, 2, 3, 4], 30.0)
    driver.scan(*args, n_steps=3, top=[3])
    good = out.read_bytes()
    damage = {
        "NaN in the last coordinate": lambda r: r["points"][-1]["coords"][3].__setitem__(2, float("nan")),
        "NaN in the last energy": lambda r: r["points"][-1].__setitem__("energy_hartree", float("nan")),
        "infinite energy in the middle": lambda r: r["points"][1].__setitem__("energy_hartree", float("inf")),
        "an atom missing": lambda r: r["points"][2]["coords"].pop(),
        "a coordinate missing": lambda r: r["points"][2]["coords"][0].pop(),
        "energy as text": lambda r: r["points"][1].__setitem__("energy_hartree", "-1.0"),
        "no coordinates": lambda r: r["points"][-1].pop("coords"),
        "relative energies replaced": lambda r: r.__setitem__("relative_kcal", [42.0] * len(r["points"])),
        "relative energies too short": lambda r: r["relative_kcal"].pop(),
    }
    for what, fn in damage.items():
        out.write_bytes(good)
        bad = _edit(out, fn)
        calls.clear()
        for n in (3, 5):                                          # complete, and to be continued
            with pytest.raises(ValueError):
                driver.scan(*args, n_steps=n, top=[3])
            assert calls == [] and out.read_bytes() == bad, what
    out.write_bytes(good)                                         # the undamaged file continues
    rec = driver.scan(*args, n_steps=5, top=[3])
    assert calls == ["x@120", "x@150"] and len(rec["points"]) == 6
    assert rec["relative_kcal"] == pytest.approx(
        [(p["energy_hartree"] + 1.0) * 627.5094740631 for p in rec["points"]], abs=1e-6)


def test_scan_step_count_must_be_a_positive_whole_number(tmp_path, monkeypatch):
    driver, start, calls, out = _scan_setup(tmp_path, monkeypatch)
    for bad in (0, -3, 2.5, True, float("nan"), "3"):
        with pytest.raises(ValueError, match="n_steps"):
            driver.scan("x", start, [1, 2, 3, 4], 30.0, n_steps=bad, top=[3])
        assert calls == [] and not out.exists()
    with pytest.raises(ValueError, match="whole number of steps|n_steps"):
        driver.scan("x", start, [1, 2, 3, 4], 7.0, top=[3])       # 360/7 is not whole: say how many
    assert calls == []
    rec = driver.scan("x", start, [1, 2, 3, 4], 120.0, top=[3])   # None = a whole turn
    assert len(rec["points"]) == 4 and len(calls) == 3
    rec = driver.scan("y", start, [1, 2, 3, 4], -30.0, n_steps=2.0, top=[3])
    assert [p["theta_deg"] for p in rec["points"]] == [0.0, -30.0, -60.0]


def test_scan_restart_ignores_the_order_of_independent_constraints(tmp_path, monkeypatch):
    driver, start, calls, out = _scan_setup(tmp_path, monkeypatch)
    args = ("x", start, [1, 2, 3, 4], 30.0)
    kw = dict(n_steps=2, top=[3])
    driver.scan(*args, frozen_distances=[[1, 2, 0.95], [3, 4, 0.97]],
                extra_frozen_dihedrals=[[1, 2, 3, 4], [4, 3, 2, 1]], **kw)
    calls.clear()
    driver.scan(*args, frozen_distances=[[3, 4, 0.97], [1, 2, 0.95]],
                extra_frozen_dihedrals=[[4, 3, 2, 1], [1, 2, 3, 4]], **kw)     # same set, other order
    assert calls == []
    with pytest.raises(ValueError, match="different settings"):                # a different set
        driver.scan(*args, frozen_distances=[[3, 4, 0.97], [1, 2, 0.96]],
                    extra_frozen_dihedrals=[[4, 3, 2, 1], [1, 2, 3, 4]], **kw)
    with pytest.raises(ValueError, match="different settings"):                # atom order inside a dihedral is kept
        driver.scan(*args, frozen_distances=[[1, 2, 0.95], [3, 4, 0.97]],
                    extra_frozen_dihedrals=[[1, 2, 3, 4], [1, 3, 2, 4]], **kw)


def test_scan_restart_with_unknown_legacy_settings_needs_acknowledgement(tmp_path, monkeypatch):
    """Files written before optimiser options and the Hessian were recorded: complete
    ones are returned as they are; continuing one is a decision the caller states."""
    driver, start, calls, out = _scan_setup(tmp_path, monkeypatch)
    args = ("x", start, [1, 2, 3, 4], 30.0)
    driver.scan(*args, n_steps=3, top=[3])
    legacy = _edit(out, lambda r: [r.pop(k, None) for k in ("extra", "hessian_sha256")])
    calls.clear()
    rec = driver.scan(*args, n_steps=3, top=[3])                  # complete: nothing is computed
    assert calls == [] and len(rec["points"]) == 4 and out.read_bytes() == legacy
    with pytest.raises(ValueError, match="does not record"):
        driver.scan(*args, n_steps=5, top=[3])
    assert calls == [] and out.read_bytes() == legacy
    rec = driver.scan(*args, n_steps=5, top=[3], accept_unknown_legacy=True)
    assert calls == ["x@120", "x@150"] and rec["legacy_settings_unknown"] is True


def test_scan_restart_compares_the_supplied_hessian(tmp_path, monkeypatch):
    driver, start, calls, out = _scan_setup(tmp_path, monkeypatch)
    args = ("x", start, [1, 2, 3, 4], 30.0)
    h1, h2 = tmp_path / "h1.txt", tmp_path / "h2.txt"
    h1.write_text("1 0\n0 1\n"); h2.write_text("2 0\n0 2\n")
    rec = driver.scan(*args, n_steps=2, top=[3], ts=True, hessian_file=str(h1))
    assert rec["hessian_sha256"] == _sha(h1)
    calls.clear()
    for other in (str(h2), None):
        with pytest.raises(ValueError, match="different settings"):
            driver.scan(*args, n_steps=4, top=[3], ts=True, hessian_file=other)
    assert calls == []
    driver.scan(*args, n_steps=4, top=[3], ts=True, hessian_file=str(h1))
    assert calls == ["x@90", "x@120"]
    rec = driver.scan("y", start, [1, 2, 3, 4], 30.0, n_steps=1, top=[3])
    assert rec["hessian_sha256"] is None                          # explicit absence
    with pytest.raises(ValueError, match="different settings"):
        driver.scan("y", start, [1, 2, 3, 4], 30.0, n_steps=2, top=[3], hessian_file=str(h1))


# ---------------------------------------------------------------- mode assignment
def _species(freqs, rotor_freqs, modes=None):
    pot = FourierPotential([1.0, -1.0], [0.0, 0.0])
    rot = [Rotor(axis=(1, 2), potential=pot, inertia=3.0, frequency=f, top=[2], sigma=1,
                 **({"mode": modes[k]} if modes else {})) for k, f in enumerate(rotor_freqs)]
    return Species(symbols=["H", "H"], coords=[[0, 0, 0], [0, 0, 0.74]], frequencies=list(freqs), rotors=rot)


def test_equally_good_assignments_that_remove_different_oscillators_are_refused():
    """The reviewer's counterexample: 1.0 is exactly 0.03125 from both modes."""
    for pair in ([0.96875, 1.03125], [99.96875, 100.03125]):
        req = sum(pair) / 2
        for freqs in (pair + [900.0], pair[::-1] + [900.0], [900.0] + pair):
            with pytest.raises(ValueError, match="mode"):
                _species(freqs, [req])
        # naming the mode settles it, in either order of the list
        lo = [_species(f, [req], modes=[f.index(pair[0]) + 1]).thermo(300.0)["S"]
              for f in (pair + [900.0], pair[::-1] + [900.0])]
        hi = [_species(f, [req], modes=[f.index(pair[1]) + 1]).thermo(300.0)["S"]
              for f in (pair + [900.0], pair[::-1] + [900.0])]
        assert lo[0] == pytest.approx(lo[1], abs=1e-12) and hi[0] == pytest.approx(hi[1], abs=1e-12)
        assert abs(lo[0] - hi[0]) > 1e-4
    # two requests that can only be paired one way, although each alone would be ambiguous
    a = _species([100.0, 100.04, 900.0], [100.02, 100.02]).thermo(300.0)["S"]
    b = _species([900.0, 100.04, 100.0], [100.02, 100.02]).thermo(300.0)["S"]
    assert a == pytest.approx(b, abs=1e-12)
    with pytest.raises(ValueError, match="mode"):                 # three ways to place two rotors
        _species([100.0, 100.04, 100.08], [100.02, 100.06])


def test_identical_copies_of_a_frequency_are_not_an_ambiguity():
    s1 = _species([300.0, 300.0, 900.0], [300.0]).thermo(300.0)["S"]
    s2 = _species([900.0, 300.0, 300.0], [300.0]).thermo(300.0)["S"]
    assert s1 == pytest.approx(s2, abs=1e-12)
    _species([300.0, 300.0, 900.0], [300.0, 300.0])               # two requests, two copies
    _species([300.0, 300.0], [300.02])                            # either copy: the same oscillator
    with pytest.raises(ValueError, match="frequency list"):
        _species([300.0, 900.0], [300.0, 300.0])


def test_explicit_mode_index_is_checked():
    assert _species([100.0, 200.0], [None], modes=[2])._replaced == [1]
    for bad in (0, 3, -1, 1.5, True, "1"):
        with pytest.raises(ValueError, match="mode"):
            _species([100.0, 200.0], [None], modes=[bad])
    with pytest.raises(ValueError, match="mode"):                  # one oscillator, two rotors
        _species([100.0, 200.0], [None, None], modes=[1, 1])
    with pytest.raises(ValueError, match="mode"):                  # index and frequency disagree
        _species([100.0, 200.0], [100.0], modes=[2])
    sp = Species.from_dict({"symbols": ["H", "H"], "coords": [[0, 0, 0], [0, 0, 0.74]],
                            "frequencies": [100.0, 200.0],
                            "rotors": [{"axis": [1, 2], "top": [2], "a": [1.0, -1.0], "inertia": 3.0, "mode": 2}]})
    assert sp._replaced == [1]


def test_assignment_follows_changes_made_after_construction():
    sp = _species([1.0, 100.0], [100.0])
    s0 = sp.thermo(300.0)["S"]
    sp.frequencies.reverse()                                      # the reviewer's in-place reversal
    assert sp.thermo(300.0)["S"] == pytest.approx(s0, abs=1e-12)
    assert sp.thermo(300.0)["S"] == pytest.approx(_species([100.0, 1.0], [100.0]).thermo(300.0)["S"], abs=1e-12)
    sp.rotors[0].frequency = 1.0                                  # now the other oscillator is replaced
    assert sp.thermo(300.0)["S"] == pytest.approx(_species([100.0, 1.0], [1.0]).thermo(300.0)["S"], abs=1e-12)
    sp.frequencies[0] = float("nan")                              # and the list is checked again
    with pytest.raises(ValueError):
        sp.thermo(300.0)
    sp.frequencies[0] = 100.0
    sp.rotors[0].frequency = 55.0
    with pytest.raises(ValueError, match="frequency list"):
        sp.thermo(300.0)


def test_rotor_keeps_its_positional_arguments():
    """Rotor(axis, sigma, potential, scan, top, frequency, inertia, ...) as before the
    scan unit was added."""
    import inspect
    pot = FourierPotential([1.0, -1.0], [0.0, 0.0])
    r = Rotor((1, 2), 1, pot, None, None, 100.0, 5.0)
    assert (r.top, r.frequency, r.inertia, r.scan_unit) == (None, 100.0, 5.0, "kcal/mol")
    r.prepare(["H", "H"], [[0, 0, 0], [0, 0, 0.74]])
    assert r.thermo(300.0).q > 0
    names = list(inspect.signature(Rotor).parameters)
    assert names[:10] == ["axis", "sigma", "potential", "scan", "top", "frequency", "inertia",
                          "n_inertia", "label", "free_rotor_below"]
    assert not [n for n in names if n.startswith("_")]
    r = Rotor((1, 2), scan=([0, 120, 240, 360], [0, 4.184, 4.184, 0]), scan_unit="kJ/mol", inertia=5.0)
    assert r.scan_unit == "kJ/mol"


# ---------------------------------------------------------------- input guards
def test_frequencies_in_a_species_file_are_checked_before_any_is_left_out():
    d = dict(symbols=["H", "H"], coords=[[0, 0, 0], [0, 0, 0.74]])
    for bad in (float("nan"), float("inf"), float("-inf"), 0.0, "4400", None, True):
        with pytest.raises(ValueError, match="frequenc"):
            Species.from_dict({**d, "frequencies": [bad]})
    ts = Species.from_dict({**d, "frequencies": [-406.16, 4400.0]})       # the finite imaginary mode of a TS
    assert ts.frequencies == [4400.0]
    with pytest.raises(ValueError, match="frequenc"):
        Species(symbols=d["symbols"], coords=d["coords"], frequencies=[-406.16, 4400.0])


def test_single_mode_functions_refuse_invalid_input():
    from hr1d.reaction import wigner
    from hr1d.thermo import free_rotor, harmonic_oscillator
    for bad in (float("nan"), float("inf"), 0.0, -100.0):
        with pytest.raises(ValueError):
            harmonic_oscillator(bad, 300.0)
        with pytest.raises(ValueError):
            harmonic_oscillator(1000.0, bad)
        with pytest.raises(ValueError):
            harmonic_oscillator(1000.0, 300.0, scale_S=bad)
        with pytest.raises(ValueError):
            wigner(-500.0, bad)
    for bad in (float("nan"), float("inf"), 0.0):
        with pytest.raises(ValueError):
            wigner(bad, 300.0)
    assert wigner(-500.0, 300.0) == pytest.approx(wigner(500.0, 300.0)) and wigner(500.0, 300.0) > 1
    h = harmonic_oscillator(1000.0, 300.0)
    assert h.q > 0 and np.isfinite([h.S, h.Cv, h.E]).all()
    assert harmonic_oscillator(3000.0, 2.0).lnq == pytest.approx(-0.5 * 3000.0 / (KB_CM * 2.0), rel=1e-12)
    assert np.isfinite(free_rotor(5.0, 300.0).lnq)


def test_reaction_refuses_an_invalid_tunnelling_frequency():
    from hr1d.reaction import Reaction
    he = Species(symbols=["He"], coords=[[0, 0, 0]], frequencies=[], energy=0.0)
    for bad in (float("nan"), float("inf"), 0.0, None, "500"):
        with pytest.raises(ValueError, match="imaginary_frequency"):
            Reaction([he], [he], ts=he, tunneling="wigner", imaginary_frequency=bad).kinetics(300.0)
    with pytest.raises(ValueError, match="imaginary_frequency"):
        Reaction([he], [he], ts=he, imaginary_frequency=float("nan"))
    k = Reaction([he], [he], ts=he, tunneling="wigner", imaginary_frequency=-500.0).kinetics(300.0)
    assert k["kappa"] > 1 and np.isfinite(k["forward"]["lnk"])


# ---------------------------------------------------------------- numerical stability
def test_rotor_thermodynamics_do_not_depend_on_the_energy_zero():
    """The reviewer's ladder: S rose from 3.454 to 4.842 cal/mol K at a shift of
    745 kT, just before the complete underflow that was refused."""
    T = 300.0
    kT = KB_CM * T
    lev = kT * np.linspace(0.0, 40.0, 400) ** 1.3
    ref = hindered_rotor(lev, T, 3)
    for shift in (0.0, 10.0, 700.0, 740.0, 745.0, 746.0, 800.0, 5.0e4, -800.0):
        t = hindered_rotor(lev + shift * kT, T, 3)
        assert t.S == pytest.approx(ref.S, rel=1e-10, abs=1e-9), shift
        assert t.Cv == pytest.approx(ref.Cv, rel=1e-8), shift
        assert t.E - shift * kT / KCAL_TO_CM == pytest.approx(ref.E, rel=1e-9, abs=1e-9 * max(1.0, abs(shift))), shift
        assert t.lnq == pytest.approx(ref.lnq - shift, rel=1e-12, abs=1e-9), shift
    assert hindered_rotor(lev, T, 3).q == pytest.approx(np.exp(ref.lnq), rel=1e-12)


def test_species_totals_use_the_logarithm_where_q_itself_underflows():
    sp = Species(symbols=["H", "H"], coords=[[0, 0, 0], [0, 0, 0.74]], frequencies=[4400.0])
    lo = sp.thermo(2.0)                                           # exp(-zpe/kT) = exp(-1583) is 0.0
    assert np.isfinite([lo["lnq"], lo["S"], lo["G"]]).all()
    hot = sp.thermo(300.0)
    assert hot["lnq"] == pytest.approx(
        Species(symbols=["H", "H"], coords=[[0, 0, 0], [0, 0, 0.74]], frequencies=[]).thermo(300.0)["lnq"]
        - 0.5 * 4400.0 / (KB_CM * 300.0) - np.log1p(-np.exp(-4400.0 / (KB_CM * 300.0))), rel=1e-13)


# ---------------------------------------------------------------- I(2,2) near a tie
def test_common_axis_warning_names_the_value_that_is_returned():
    sym = ["C", "C", "H", "H", "H", "H"]
    xyz = np.array([[0, 0, 0], [1.5, 0, 0], [-0.5, 1.0, 0], [-0.5, -0.4, 0.3], [2.0, 0.2, 1.3], [2.0, -1.1, -0.2]], float)
    top = [1, 4, 5]
    for dm in (0.0, 1e-8, -1e-8, 1e-3, -1e-3):
        m = np.array([12.0, 12.0 + dm, 1.0, 1.0, 1.0, 1.0])
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            val = reduced_moment(sym, xyz, (0, 1), top, 2, masses=m)
        heavier_named = dm > 0
        if abs(dm) <= 1e-8:                                       # a tie within rounding: reported
            assert len(w) == 1, dm
            msg = str(w[0].message)
            returned = float(msg.split("returned")[0].split()[-2].strip("(,;:"))
            assert returned == pytest.approx(val, abs=5e-5), (dm, msg)
        else:                                                     # a real difference: the paper's rule, silently
            assert not w, dm
    # exact tie: the axis through the named top, as before
    m = np.array([12.0, 12.0, 1.0, 1.0, 1.0, 1.0])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        a = reduced_moment(sym, xyz, (0, 1), top, 2, masses=m)
        b = reduced_moment(sym, xyz, (1, 0), [0, 2, 3], 2, masses=m)
    assert abs(a - b) > 1e-3                                      # the two candidates differ here


# ---------------------------------------------------------------- Kp label
def test_kp_is_labelled_dimensionless_with_its_standard_pressure(tmp_path, capsys):
    from hr1d.reaction import Reaction
    d = dict(symbols=["He"], coords=[[0, 0, 0]], frequencies=[], energy=0.0)
    for p0, text in ((1.0e5, "1 bar"), (2.0e5, "2 bar"), (101325.0, "1.01325 bar")):
        sp = Species.from_dict({**d, "pressure": p0})
        th = Reaction([sp, sp], [sp]).thermo(298.15)
        assert "dimensionless" in th["Kp_unit"] and text in th["Kp_unit"] and "^" not in th["Kp_unit"]
        assert th["p0_bar"] == pytest.approx(p0 / 1e5)
    import hr1d.reaction as R
    assert "bar^dn" not in (R.Reaction.thermo.__doc__ or "") and "bar^dn" not in R.__doc__


# ---------------------------------------------------------------- HF/3-21G envelope
def _merge():
    sys.path.insert(0, str(ROOT / "reproduce"))
    import scan_merge
    return scan_merge


def test_envelope_requires_the_complete_expected_grid_in_both_scans():
    M = _merge()
    th = np.arange(0.0, 361.0, 30.0)
    v = 2.0 * (1 - np.cos(np.radians(th)))
    vr = v[::-1] + 0.1
    th_o, v_o, gaps = M.lower_envelope(th, v, -th, vr)
    assert len(th_o) == 13 and gaps == (pytest.approx(0.0, abs=1e-12), pytest.approx(0.0, abs=1e-12))
    keep = np.ones(13, bool); keep[4] = False                     # the same interior angle missing in both
    cases = {
        "same interior angle missing in both": (th[keep], v[keep], -th[keep], vr[keep]),
        "angle displaced by 0.4 degrees": (th + np.where(np.arange(13) == 5, 0.4, 0.0), v, -th, vr),
        "reverse energies one short": (th, v, -th, vr[:-1]),
        "forward energies one short": (th, v[:-1], -th, vr),
        "reverse scan runs forward": (th, v, th, vr),
        "duplicate interior angle": (np.r_[th[:5], th[4], th[5:]], np.r_[v[:5], v[4], v[5:]], -th, vr),
        "two-dimensional input": (th.reshape(1, -1), v.reshape(1, -1), -th, vr),
        "not a whole turn": (th[:-1], v[:-1], -th[:-1], vr[:-1]),
    }
    for what, args in cases.items():
        with pytest.raises(ValueError):
            M.lower_envelope(*args)
            pytest.fail(what)


def test_published_envelope_needs_its_reverse_scan():
    M = _merge()

    def missing(name):
        raise FileNotFoundError(name)
    with pytest.raises(FileNotFoundError, match="C_hf_321g_r43_s30rev"):
        M.reverse_scan("C_hf_321g_r43_s30", missing)             # the published HF/3-21G row needs it
    assert M.reverse_scan("C_b3lyp_cbsb7_r43_s30", missing) is None      # no reverse scan was made: forward only
    assert M.reverse_scan("C_hf_321g_r43_s30", lambda n: (n, 1, 2)) == ("C_hf_321g_r43_s30rev", 1, 2)
    sys.path.insert(0, str(ROOT / "reproduce"))
    from common import load_scan
    th, v, _ = load_scan("C_hf_321g_r43_s30")
    thr, vr, _ = M.reverse_scan("C_hf_321g_r43_s30", load_scan)
    _, _, gaps = M.lower_envelope(th, v, thr, vr)
    assert gaps == (pytest.approx(1.963794, abs=5e-7), pytest.approx(1.963802, abs=5e-7))
    with pytest.raises(ValueError):                               # the same open data under another name
        M.raw_forward_fit("C_other", th, v)
    src = (ROOT / "reproduce" / "table1_fig5_methods.py").read_text()
    assert "reverse_scan(" in src and "except FileNotFoundError:\n            pass" not in src


# ---------------------------------------------------------------- two-pass gate
def test_gate_refuses_malformed_states():
    sys.path.insert(0, str(ROOT / "audit" / "checks"))
    import f1_compare as G
    vals = {"dH": -18.6, "dG": -6.9, "lnk_f": -45.2, "lnk_r": -12.4}
    # (round 6: the gate accepts only SHA-256 digests, so the fixture uses 64-digit ones)
    good = {"files": {"a.json": "1" * 64, "b.json": "2" * 64}, **{T: dict(vals) for T in G.TEMPERATURES}}
    assert G.compare(good, [good, good], [0, 0]) == []

    def variant(fn):
        s = json.loads(json.dumps(good)); fn(s); return s
    bad_states = {
        "values and an error together": variant(lambda s: s.__setitem__("error", "x")),
        "file with a null digest": variant(lambda s: s["files"].__setitem__("c.json", None)),
        "known file with a null digest": variant(lambda s: s["files"].__setitem__("a.json", None)),
        "Boolean measurement": variant(lambda s: s["298.15"].__setitem__("dH", True)),
        "digest not a string": variant(lambda s: s["files"].__setitem__("a.json", 11)),
        "files not a table": variant(lambda s: s.__setitem__("files", ["a.json"])),
        "state not a table": ["x"],
        "temperature entry not a table": variant(lambda s: s.__setitem__("600.0", [1, 2])),
    }
    for what, bad in bad_states.items():
        for trio in ((bad, [bad, bad]), (good, [bad, good]), (good, [good, bad]), (bad, [good, good])):
            assert G.compare(trio[0], trio[1], [0, 0]), (what, "accepted")
    for st in ([0, True], [False, 0], ["0", 0], [0.0, 0], [None, 0]):
        assert G.compare(good, [good, good], st), st
    assert "any change" not in G.__doc__ and "1e-6" in G.__doc__
