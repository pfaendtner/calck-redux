"""Controls written for the reviewer's third-round findings (see AUDIT.md).

Each test has negative controls (input that must be refused or flagged) and
positive controls (legitimate input that must keep working).  No quantum
chemistry is run anywhere: scan continuation uses a stub in place of the
optimiser, and the library tests use made-up source records in a temporary
directory (their numbers have no scientific meaning).
"""
import hashlib
import json
import sys
import warnings
from pathlib import Path

import numpy as np
import pytest

from hr1d import FourierPotential, hindered_rotor, reduced_moment
from hr1d.constants import KCAL_TO_CM
from hr1d.species import SCOTT_RADOM_B3LYP_CBSB7, Rotor, Species

ROOT = Path(__file__).resolve().parents[1]


# ---------------------------------------------------------------- helpers
def _ethane_like():
    xyz = [[0, 0, 0], [1.53, 0, 0], [-0.4, 1.0, 0], [-0.4, -0.5, 0.87],
           [-0.4, -0.5, -0.87], [1.93, -1.0, 0], [1.93, 0.5, 0.87], [1.93, 0.5, -0.87]]
    return ["C", "C", "H", "H", "H", "H", "H", "H"], xyz


def _sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def _fake_sources(d, level=True):
    """Psi4-format source records for the entry in <d>, with made-up numbers."""
    from hr1d.inertia import find_top, rotate_top
    meta = json.loads((d / "meta.json").read_text())
    sym, xyz = meta["symbols"], np.array(meta["coords"], float)
    nvib = 3 * len(sym) - 6
    modes = np.zeros((nvib, len(sym), 3))
    for k in range(nvib):                       # arbitrary unit displacements
        modes[k, k % len(sym), k % 3] = 1.0
    for n, r in enumerate(meta["rotors"]):      # ... and the torsion itself for each rotor
        a, b, c, _ = [i - 1 for i in r["dihedral"]]
        top = find_top((sym, xyz), c, b)
        dx = rotate_top(xyz, (b, c), top, 1.0) - xyz
        modes[n] = dx / np.linalg.norm(dx)
    freq = {"symbols": sym, "coords": xyz.tolist(), "energy_hartree": -79.0,
            "frequencies": [300.0 + 97.0 * k for k in range(nvib)],
            "modes": modes.reshape(nvib, -1).tolist(),
            "mult": meta["mult"], "program": "stub"}
    if level:
        freq.update(method=meta["method"], basis=meta["basis"], charge=meta["charge"])
    (d / "psi4_freq.json").write_text(json.dumps(freq))
    th = np.arange(0.0, 360.0 + 1e-9, float(meta["step_deg"]))
    for k, r in enumerate(meta["rotors"], 1):
        e = -79.0 + 1.5 * (1 - np.cos(3 * np.radians(th))) / 627.5095
        rec = {"theta_deg": th.tolist(), "energy_hartree": e.tolist()}
        if level:       # as the backend writes them since round 5: the scan names its calculation
            # ... and since version 0.4.0 it holds the geometry of every point
            _, b, c, _ = [i - 1 for i in r["dihedral"]]
            top = find_top((sym, xyz), c, b)
            rec["coords"] = [rotate_top(xyz, (b, c), top, t).tolist() for t in th]
            rec.update(dihedral=r["dihedral"], step_deg=meta["step_deg"], method=meta["method"],
                       basis=meta["basis"], charge=meta["charge"], mult=meta["mult"],
                       freq_sha256=_sha(d / "psi4_freq.json"))
        (d / f"psi4_scan{k}.json").write_text(json.dumps(rec))


def _rebind(d):
    """After a test rewrites the frequency record: bind the scans to the new file, as a
    rerun would (since round 5 a scan names the frequency record it started from)."""
    for q in d.glob("psi4_scan*.json"):
        rec = json.loads(q.read_text())
        rec["freq_sha256"] = _sha(d / "psi4_freq.json")
        q.write_text(json.dumps(rec))


def _library(tmp_path, **kw):
    from hr1d import smiles as S
    kw = {"method": "B3LYP", "basis": "CBSB7", "backend": "psi4", **kw}
    d = S.prepare("CC", tmp_path, name="ethane", **kw)
    _fake_sources(d)
    return S, d


# ---------------------------------------------------------------- library
def test_library_repeat_use_returns_the_same_artifact_without_rebuilding(tmp_path, monkeypatch):
    pytest.importorskip("rdkit")
    S, d = _library(tmp_path)
    p, _ = S.ensure("CC", tmp_path, backend="psi4", method="B3LYP", basis="CBSB7")
    assert p == d / "species.json"
    h = _sha(p)
    sp = json.loads(p.read_text())
    assert sp["scale"] == SCOTT_RADOM_B3LYP_CBSB7 and len(sp["rotors"]) == 1

    def boom(*a, **k):
        raise AssertionError("collect() called for an unchanged, verified entry")
    monkeypatch.setattr(S, "collect", boom)
    for kw in (dict(method="B3LYP", basis="CBSB7"), dict(method="b3lyp", basis="cbsb7"),
               dict(method="B3LYP", basis="CBSB7", step=30.0)):
        p2, _ = S.ensure("CC", tmp_path, backend="psi4", **kw)
        assert p2 == p and _sha(p2) == h


def test_library_same_name_prepared_at_another_level_does_not_return_the_old_species(tmp_path):
    """The reviewer's counterexample: results exist at one level, the same name is
    prepared again at another, and the old species must not come back."""
    pytest.importorskip("rdkit")
    S, d = _library(tmp_path)
    p, _ = S.ensure("CC", tmp_path, backend="psi4", method="B3LYP", basis="CBSB7")
    h = _sha(p)
    # 1. preparing over an entry that already holds results is refused, nothing is overwritten
    with pytest.raises(ValueError, match="already holds"):
        S.prepare("CC", tmp_path, name="ethane", method="HF", basis="3-21G", backend="psi4")
    assert json.loads((d / "meta.json").read_text())["method"] == "B3LYP" and _sha(p) == h
    # 2. if meta.json is changed anyway, the stored species is not returned for the new level
    meta = json.loads((d / "meta.json").read_text())
    (d / "meta.json").write_text(json.dumps({**meta, "method": "HF", "basis": "3-21G"}))
    try:
        p2, msgs = S.ensure("CC", tmp_path, backend="psi4", method="HF", basis="3-21G")
    except ValueError as e:
        assert "B3LYP" in str(e) or "b3lyp" in str(e)
    else:
        assert p2 is None and any("b3lyp" in m.lower() for m in msgs)
    # positive: an entry with no results yet may be prepared again with other settings
    e2 = S.prepare("CCC", tmp_path, name="propane", method="B3LYP", basis="CBSB7", backend="psi4")
    S.prepare("CCC", tmp_path, name="propane", method="HF", basis="3-21G", backend="psi4")
    assert json.loads((e2 / "meta.json").read_text())["method"] == "HF"


def test_library_changed_scale_step_or_rotors_is_not_served_from_the_old_species(tmp_path):
    pytest.importorskip("rdkit")
    S, d = _library(tmp_path)
    kw = dict(backend="psi4", method="B3LYP", basis="CBSB7")
    p, _ = S.ensure("CC", tmp_path, **kw)
    assert json.loads(p.read_text())["scale"] == SCOTT_RADOM_B3LYP_CBSB7
    # scale: rebuilt from the source records with the scale now asked for, both ways
    p, msgs = S.ensure("CC", tmp_path, scale="none", **kw)
    assert json.loads(p.read_text())["scale"] == {} and any("rebuilt" in m for m in msgs)
    p, msgs = S.ensure("CC", tmp_path, scale="auto", **kw)
    assert json.loads(p.read_text())["scale"] == SCOTT_RADOM_B3LYP_CBSB7
    # scan step and rotor choice are part of what the entry is
    with pytest.raises(ValueError, match="different settings"):
        S.ensure("CC", tmp_path, step=60.0, **kw)
    with pytest.raises(ValueError, match="different settings"):
        S.ensure("CC", tmp_path, skip_rotors=(1,), **kw)
    p2, _ = S.ensure("CC", tmp_path, skip_rotors=(), **kw)          # the stored choice: fine
    assert p2 == p


def test_library_refuses_what_it_cannot_verify(tmp_path):
    pytest.importorskip("rdkit")
    S, d = _library(tmp_path)
    kw = dict(backend="psi4", method="B3LYP", basis="CBSB7")
    p, _ = S.ensure("CC", tmp_path, **kw)
    good = p.read_text()
    prov = next(q for q in d.iterdir() if "provenance" in q.name)
    # a species file changed after it was built is rebuilt from the source records
    p.write_text(good.replace("-79.0", "-80.0"))
    p2, msgs = S.ensure("CC", tmp_path, **kw)
    assert p2.read_text() == good and any("rebuilt" in m for m in msgs)
    # a source record changed after the species was built: rebuilt as well
    fr = json.loads((d / "psi4_freq.json").read_text())
    (d / "psi4_freq.json").write_text(json.dumps({**fr, "frequencies": fr["frequencies"][:-1] + [2222.0]}))
    _rebind(d)
    p3, msgs = S.ensure("CC", tmp_path, **kw)
    assert 2222.0 in json.loads(p3.read_text())["frequencies"] and any("rebuilt" in m for m in msgs)
    # no provenance record but the source records are there (an entry from an older version): rebuilt
    prov.unlink()
    p4, msgs = S.ensure("CC", tmp_path, **kw)
    assert p4 == p and prov.exists()
    # neither a provenance record nor source records: refused, not returned
    prov.unlink()
    for q in d.glob("psi4_*.json"):
        q.unlink()
    with pytest.raises(ValueError, match="cannot be verified"):
        S.ensure("CC", tmp_path, **kw)
    # an index that points at another molecule's entry
    S2, d2 = _library(tmp_path / "lib2")
    (tmp_path / "lib2" / "index.json").write_text(json.dumps({"CCC": "ethane"}))
    with pytest.raises(ValueError, match="holds CC, not CCC"):
        S2.ensure("CCC", tmp_path / "lib2", **kw)


def test_library_collect_checks_the_level_recorded_in_the_source_records(tmp_path):
    pytest.importorskip("rdkit")
    S, d = _library(tmp_path)
    fr = json.loads((d / "psi4_freq.json").read_text())
    (d / "psi4_freq.json").write_text(json.dumps({**fr, "method": "hf", "basis": "3-21g"}))
    sp, msgs = S.collect(d)
    assert sp is None and any("hf/3-21g" in m.lower() for m in msgs)
    assert not (d / "species.json").exists()
    (d / "psi4_freq.json").write_text(json.dumps({**fr, "method": "b3lyp", "basis": "cbsb7"}))
    _rebind(d)
    sp, _ = S.collect(d)                                   # case-only difference: accepted
    assert sp is not None
    from hr1d.smiles import _route_level
    assert _route_level("#P B3LYP/CBSB7 Opt Freq") == ("b3lyp", "cbsb7")
    assert _route_level("# opt=(ts,calcfc) freq hf/3-21g scf=tight") == ("hf", "3-21g")
    assert _route_level("# opt freq") is None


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
    return driver, start, calls


def test_scan_continuation_runs_only_the_missing_points(tmp_path, monkeypatch):
    driver, start, calls = _scan_setup(tmp_path, monkeypatch)
    kw = dict(frozen_distances=[[1, 2, 0.95]], extra_frozen_dihedrals=[], top=[3])
    rec = driver.scan("x", start, [1, 2, 3, 4], 30.0, n_steps=3, **kw)
    assert [p["theta_deg"] for p in rec["points"]] == [0.0, 30.0, 60.0, 90.0] and len(calls) == 3
    calls.clear()
    rec = driver.scan("x", start, [1, 2, 3, 4], 30.0, n_steps=5, **kw)       # continuation
    assert calls == ["x@120", "x@150"] and len(rec["points"]) == 6
    calls.clear()
    rec = driver.scan("x", start, [1, 2, 3, 4], 30.0, n_steps=5, **kw)       # complete: nothing to run
    assert calls == [] and len(rec["points"]) == 6
    # the same method and basis written in another case are the same scan
    rec = driver.scan("x", dict(start, method="b3lyp", basis="cbsb7"), [1, 2, 3, 4], 30.0, n_steps=5, **kw)
    assert calls == [] and len(rec["points"]) == 6
    # a reverse scan continues as well
    driver.scan("r", start, [1, 2, 3, 4], -30.0, n_steps=2, top=[3])
    calls.clear()
    rec = driver.scan("r", start, [1, 2, 3, 4], -30.0, n_steps=4, top=[3])
    assert calls == ["r@-90", "r@-120"] and rec["points"][-1]["theta_deg"] == -120.0


def test_scan_continuation_refuses_changed_constraints_top_or_start(tmp_path, monkeypatch):
    driver, start, calls = _scan_setup(tmp_path, monkeypatch)
    kw = dict(frozen_distances=[[1, 2, 0.95]], extra_frozen_dihedrals=[], top=[3])
    driver.scan("x", start, [1, 2, 3, 4], 30.0, n_steps=3, **kw)
    before = (tmp_path / "data" / "scans" / "x.json").read_text()
    calls.clear()
    moved = [[x + 0.03 for x in r] for r in start["coords"]]
    for change in (dict(frozen_distances=[[1, 2, 0.99]]), dict(frozen_distances=[]),
                   dict(extra_frozen_dihedrals=[[2, 1, 3, 4]]), dict(frozen_bends=[[1, 2, 3, 100.0]]),
                   dict(top=[0, 1]), dict(ts=True), dict(extra={"opt_coordinates": "cartesian"})):
        with pytest.raises(ValueError, match="different settings"):
            driver.scan("x", start, [1, 2, 3, 4], 30.0, n_steps=5, **{**kw, **change})
    for other in (dict(start, coords=moved), dict(start, energy_hartree=start["energy_hartree"] + 0.01)):
        with pytest.raises(ValueError, match="different start"):
            driver.scan("x", other, [1, 2, 3, 4], 30.0, n_steps=5, **kw)
    # fewer steps asked for than are stored: refused, not answered with the longer record
    with pytest.raises(ValueError, match="more points"):
        driver.scan("x", start, [1, 2, 3, 4], 30.0, n_steps=2, **kw)
    assert calls == [] and (tmp_path / "data" / "scans" / "x.json").read_text() == before
    # damaged records
    rec = json.loads(before)
    for bad, msg in ((dict(rec, points=[]), "no points"),
                     (dict(rec, points=rec["points"][:2] + [dict(rec["points"][2], theta_deg=float("nan"))]),
                      "not a prefix")):
        (tmp_path / "data" / "scans" / "x.json").write_text(json.dumps(bad))
        with pytest.raises(ValueError, match=msg):
            driver.scan("x", start, [1, 2, 3, 4], 30.0, n_steps=5, **kw)
    assert calls == []
    for bad in (float("nan"), float("inf")):
        with pytest.raises(ValueError):
            driver.scan("y", start, [1, 2, 3, 4], bad)
    with pytest.raises(ValueError):
        driver.scan("y", start, [1, 2, 3, 4], 30.0, n_steps=500)


def test_stored_scans_still_pass_the_restart_checks(tmp_path, monkeypatch):
    """Positive control on real records: every stored scan with full metadata is accepted
    as complete, with no optimiser call."""
    driver, _, calls = _scan_setup(tmp_path, monkeypatch)
    (tmp_path / "data" / "scans").mkdir(parents=True)
    n = 0
    for f in sorted((ROOT / "data" / "scans").glob("*.json")):
        src = json.loads(f.read_text())
        if not isinstance(src, dict) or "method" not in src:
            continue
        (tmp_path / "data" / "scans" / f.name).write_text(json.dumps(src))
        start = dict(symbols=src["symbols"], coords=src["points"][0]["coords"], charge=src["charge"],
                     mult=src["mult"], method=src["method"], basis=src["basis"],
                     energy_hartree=src["points"][0]["energy_hartree"])
        rec = driver.scan(f.stem, start, src["dihedral_atoms_1based"], src["step_deg"],
                          n_steps=len(src["points"]) - 1, ts=src["ts"],
                          frozen_distances=src["frozen_distances"], frozen_bends=src["frozen_bends"],
                          extra_frozen_dihedrals=src["extra_frozen_dihedrals"],
                          top=[i - 1 for i in src["top_1based"]])
        assert len(rec["points"]) == len(src["points"])
        n += 1
    assert n == 76 and calls == []


# ---------------------------------------------------------------- replaced modes
def _two_rotor_species(freqs, requests, **kw):
    sym, xyz = _ethane_like()
    pot = FourierPotential.cosine(2.9, 3)
    rot = [Rotor(axis=(1, 2), sigma=3, potential=pot, frequency=f, inertia=3.0) for f in requests]
    return Species(symbols=sym, coords=xyz, frequencies=list(freqs), rotors=rot, **kw)


def test_replaced_modes_are_matched_one_to_one_whatever_the_order():
    base = [100.0, 100.06, 500.0, 900.0]
    a = _two_rotor_species(base, [100.03, 100.0]).thermo(298.15)
    b = _two_rotor_species(base, [100.0, 100.03]).thermo(298.15)
    c = _two_rotor_species(list(reversed(base)), [100.03, 100.0]).thermo(298.15)
    for k in ("S", "Cv", "E", "lnq"):
        assert a[k] == pytest.approx(b[k], abs=1e-12) and a[k] == pytest.approx(c[k], abs=1e-12)
    # both low modes are gone: what is left is the rotors plus the 500 and 900 modes
    ref = _two_rotor_species([500.0, 900.0], [None, None]).thermo(298.15)
    assert a["S"] == pytest.approx(ref["S"], abs=1e-12)
    # duplicates: two rotors replace two equal modes, in either order of the list
    d = _two_rotor_species([300.0, 300.0, 900.0], [300.0, 300.0]).thermo(298.15)
    assert d["S"] == pytest.approx(_two_rotor_species([900.0], [None, None]).thermo(298.15)["S"], abs=1e-12)
    # the tolerance is 0.05 cm^-1 inclusive, not a matter of binary rounding
    _two_rotor_species([300.0, 900.0], [300.05, None])
    _two_rotor_species([300.05, 900.0], [300.0, None])
    with pytest.raises(ValueError, match="not in"):
        _two_rotor_species([300.0, 900.0], [300.06, None])
    # absent, and the same mode asked for twice
    with pytest.raises(ValueError, match="not in"):
        _two_rotor_species([300.0, 900.0], [400.0, None])
    with pytest.raises(ValueError, match="not in"):
        _two_rotor_species([300.0, 900.0], [300.0, 300.0])
    for bad in (0.0, -5.0, float("nan"), float("inf")):
        with pytest.raises(ValueError, match="positive and finite"):
            _two_rotor_species([0.04, 300.0, 900.0], [bad, None])


def test_the_matched_oscillator_is_what_is_removed():
    """A 1 cm^-1 mode replaced under the name 1.049 must leave nothing of itself behind."""
    exact = _two_rotor_species([1.0, 900.0], [1.0, None]).thermo(298.15)
    near = _two_rotor_species([1.0, 900.0], [1.049, None]).thermo(298.15)
    for k in ("S", "Cv", "E", "lnq"):
        assert near[k] == pytest.approx(exact[k], abs=1e-12)
    scaled = _two_rotor_species([1.0, 900.0], [1.049, None], scale=SCOTT_RADOM_B3LYP_CBSB7).thermo(298.15)
    exact_s = _two_rotor_species([1.0, 900.0], [1.0, None], scale=SCOTT_RADOM_B3LYP_CBSB7).thermo(298.15)
    assert scaled["S"] == pytest.approx(exact_s["S"], abs=1e-12)


# ---------------------------------------------------------------- scan arrays and units
def test_scan_arrays_carry_their_energy_unit():
    sym, xyz = _ethane_like()
    th = np.arange(0.0, 361.0, 30.0)
    v = 0.05 * (1 - np.cos(3 * np.radians(th)))            # kcal/mol, barrier 0.1
    base = dict(symbols=sym, coords=xyz, frequencies=[300.0, 900.0])

    def q(unit, factor, below=0.0, declare=True):
        r = {"axis": [1, 2], "sigma": 3, "theta_deg": th.tolist(), "energy": (v * factor).tolist(),
             "frequency": 300.0, "inertia": 5.0, "free_rotor_below": below}
        if declare:
            r["unit"] = unit
        sp = Species.from_dict({**base, "rotors": [r]})
        assert sp.rotors[0].potential.unit == unit
        return sp.rotors[0].thermo(298.15).q
    for below in (0.0, 0.25, 0.10):                       # hindered; free; hindered again
        ref = q("kcal/mol", 1.0, below)
        assert q("kJ/mol", 4.184, below) == pytest.approx(ref, rel=1e-10)
        assert q("cm-1", KCAL_TO_CM, below) == pytest.approx(ref, rel=1e-10)
    assert q("kcal/mol", 1.0, declare=False) == pytest.approx(q("kcal/mol", 1.0))   # default unit
    assert q("kcal/mol", 1.0, 0.25) != pytest.approx(q("kcal/mol", 1.0, 0.10), rel=1e-3)
    with pytest.raises(ValueError, match="unit"):
        q("eV", 1.0)
    # the coefficient form is unchanged
    a, b = [0.0, 0.0, 0.05], [0.0, 0.0, 0.0]
    c1 = Species.from_dict({**base, "rotors": [{"axis": [1, 2], "a": a, "b": b, "inertia": 5.0}]})
    c2 = Species.from_dict({**base, "rotors": [{"axis": [1, 2], "a": [x * 4.184 for x in a], "b": b,
                                                "unit": "kJ/mol", "inertia": 5.0}]})
    assert c1.rotors[0].thermo(298.15).q == pytest.approx(c2.rotors[0].thermo(298.15).q, rel=1e-10)


# ---------------------------------------------------------------- balance output
def _reaction_file(tmp_path, **extra):
    src = ROOT / "examples" / "data"
    d = json.loads((src / "reaction_B.json").read_text())
    for k in ("reactants", "products"):
        d[k] = [str(src / x) if isinstance(x, str) else x for x in d[k]]
    if isinstance(d.get("ts"), str):
        d["ts"] = str(src / d["ts"])
    d.update(extra)
    p = tmp_path / "rx.json"
    p.write_text(json.dumps(d))
    return p


def _run_cli(argv, capsys):
    from hr1d import cli
    old = sys.argv
    sys.argv = ["hr1d", *map(str, argv)]
    try:
        cli.main()
    finally:
        sys.argv = old
    return capsys.readouterr().out


def test_cli_prints_the_balance_residual_with_its_sign(tmp_path, capsys):
    for lf, lr in ((1, 2), (3, 1)):
        out = _run_cli(["reaction", _reaction_file(tmp_path, path_degeneracy=lf, path_degeneracy_reverse=lr),
                        "-T", 298.15, 600, 1000], capsys)
        want = f"{np.log(lf / lr):+.6f}"
        line = next(ln for ln in out.splitlines() if "ln(k_f/k_r) - ln(Kc)" in ln)
        assert want in line, line
        assert f"ln(L_f/L_r) = {want}" in out
    out = _run_cli(["reaction", _reaction_file(tmp_path), "-T", 298.15, 600, 1000], capsys)
    assert "path degeneracies differ" not in out
    # the stored example prints as before where nothing was wrong
    assert "1.3433e+04" in out and "-18.634" in out and "-6.985" in out


# ---------------------------------------------------------------- standard pressure
def test_standard_pressure_is_read_validated_and_labelled():
    from hr1d.reaction import Reaction
    d = dict(symbols=["He"], coords=[[0, 0, 0]], frequencies=[], energy=0.0)
    one, two = Species.from_dict(d), Species.from_dict({**d, "pressure": 2.0e5})
    assert one.pressure == 1.0e5 and two.pressure == 2.0e5
    assert one.thermo(298.15)["S"] - two.thermo(298.15)["S"] == pytest.approx(1.987204 * np.log(2), abs=1e-5)
    with pytest.raises(ValueError, match="standard pressure"):
        Reaction([one, one], [two])
    for bad in (0.0, -1.0, float("inf"), float("nan")):
        with pytest.raises(ValueError, match="pressure"):
            Species.from_dict({**d, "pressure": bad})
        with pytest.raises(ValueError, match="pressure"):
            Species(symbols=["He"], coords=[[0, 0, 0]], frequencies=[], pressure=bad)
    t1 = Reaction([one, one], [one]).thermo(298.15)
    t2 = Reaction([two, two], [two]).thermo(298.15)
    # (round 5: Kp is labelled dimensionless with its standard pressure; it was "bar^-1")
    assert "1 bar" in t1["Kp_unit"]
    assert "2 bar" in t2["Kp_unit"]                       # the value is for a standard pressure of 2 bar
    assert t2["Kp"] == pytest.approx(2 * t1["Kp"], rel=1e-12) and t2["Kc"] == pytest.approx(t1["Kc"], rel=1e-12)


# ---------------------------------------------------------------- finite-value guards
def test_non_finite_or_out_of_range_input_is_refused_at_every_entry_point(tmp_path, capsys):
    from hr1d.reaction import Reaction
    sym, xyz = _ethane_like()
    base = dict(symbols=sym, coords=xyz, frequencies=[300.0, 900.0])
    for bad in (float("nan"), float("inf"), 0, -1, 0.5):
        with pytest.raises(ValueError, match="sigma_ext"):
            Species(**base, sigma_ext=bad)
    sp = Species(**base, sigma_ext=6, energy=0.0)
    for bad in (0.0, -10.0, float("nan"), float("inf")):
        with pytest.raises(ValueError, match="temperature"):
            sp.thermo(bad)
        with pytest.raises(ValueError, match="temperature"):
            Species(symbols=["He"], coords=[[0, 0, 0]], frequencies=[]).thermo(bad)
    for bad in ([300.0, float("nan")], [300.0, float("inf")]):
        with pytest.raises(ValueError, match="frequenc"):
            Species(**{**base, "frequencies": bad})
    for bad in (2, 3.0, 0, float("nan")):                  # multiplicity 2 and 3.0 are fine
        if bad in (2, 3.0):
            Species(**base, multiplicity=bad)
        else:
            with pytest.raises(ValueError, match="multiplicity"):
                Species(**base, multiplicity=bad)
    with pytest.raises(ValueError, match="path_degeneracy"):
        Reaction([sp], [sp], path_degeneracy=None)
    Reaction([sp], [sp], path_degeneracy=2.0, path_degeneracy_reverse=None)      # documented fallback
    # --absolute with an energy that is not a number
    p = tmp_path / "s.json"
    p.write_text(json.dumps({**base, "energy": float("nan")}))
    with pytest.raises(SystemExit):
        _run_cli(["species", p, "--absolute", "-T", 298.15], capsys)
    p.write_text(json.dumps({**base, "energy": 0.0}))
    assert "0.000 kcal/mol" in _run_cli(["species", p, "--absolute", "-T", 298.15], capsys)


def test_rotor_levels_far_above_the_energy_zero_do_not_give_minus_infinity():
    """Round 4 refused these levels; since round 5 they are evaluated relative to the
    lowest level, so S and Cv are those of the unshifted levels (the reviewer's request)."""
    lv = np.array([10.0, 60.0, 150.0, 900.0, 4000.0, 9000.0])
    ok = hindered_rotor(lv, 298.15)
    assert np.isfinite(ok.S) and np.isfinite(ok.q)
    far = hindered_rotor(lv + 2.0e5, 298.15)
    assert far.S == pytest.approx(ok.S, rel=1e-12) and far.Cv == pytest.approx(ok.Cv, rel=1e-10)
    assert np.isfinite(far.lnq) and far.lnq == pytest.approx(ok.lnq - 2.0e5 / (0.6950348004 * 298.15), rel=1e-9)


def test_changing_a_prepared_rotor_does_not_leave_stale_levels():
    sym, xyz = _ethane_like()
    pot = FourierPotential.cosine(2.9, 3)

    def build(inertia, p=pot):
        return Species(symbols=sym, coords=xyz, frequencies=[300.0, 900.0],
                       rotors=[Rotor(axis=(1, 2), sigma=3, potential=p, frequency=300.0, inertia=inertia)])
    sp = build(3.0)
    q0 = sp.rotors[0].thermo(298.15).q
    sp.rotors[0].inertia = 6.0
    assert sp.rotors[0].thermo(298.15).q == pytest.approx(build(6.0).rotors[0].thermo(298.15).q, rel=1e-12)
    assert sp.rotors[0].thermo(298.15).q != pytest.approx(q0, rel=1e-3)
    sp.rotors[0].potential = FourierPotential.cosine(1.0, 3)
    want = build(6.0, FourierPotential.cosine(1.0, 3)).rotors[0].thermo(298.15).q
    assert sp.rotors[0].thermo(298.15).q == pytest.approx(want, rel=1e-12)


def test_common_axis_moment_reports_a_tie_between_equal_mass_tops():
    """I(2,2) uses the lighter top's axis; with equal masses the choice is arbitrary."""
    sym = ["C", "C", "H", "H", "H", "H"]
    xyz = [[0, 0, 0], [1.5, 0, 0], [-0.5, 1.0, 0], [-0.5, -1.0, 0.2], [2.0, 0.3, 0.9], [2.1, 0.2, -1.4]]
    with pytest.warns(UserWarning, match="equal mass"):
        a = reduced_moment(sym, xyz, (0, 1), [0, 2, 3], 2)
    with pytest.warns(UserWarning, match="equal mass") as w:
        b = reduced_moment(sym, xyz, (0, 1), [1, 4, 5], 2)
    assert f"{b:.4f}" in str(w[0].message) and f"{a:.4f}" in str(w[0].message)   # both are reported
    assert a != pytest.approx(b, rel=1e-6)                 # the convention is not decided here
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        s, x = _ethane_like()
        reduced_moment(s, x, (0, 1), [0, 2, 3, 4], 2)      # symmetric: both axes coincide, no tie to report
        for n in (1, 3, "2-two-axis"):
            reduced_moment(sym, xyz, (0, 1), [0, 2, 3], n)


def test_cli_does_not_call_the_two_axis_value_I22(capsys):
    out = _run_cli(["inertia", ROOT / "examples" / "data" / "C.xyz", "--axis", 4, 3, "--two-axis"], capsys)
    assert "I(2,2) = 75.2102" in out and "47.7539" in out
    line = next(ln for ln in out.splitlines() if "47.7539" in ln)
    assert "I(2,2)" not in line and "two-axis estimate" in line and "Fig. 7b" in line
    out = _run_cli(["inertia", ROOT / "examples" / "data" / "C.xyz", "--axis", 4, 3], capsys)
    assert "two-axis" not in out


# ---------------------------------------------------------------- the HF/3-21G exception
def test_only_the_named_scan_may_skip_the_closure_check():
    sys.path.insert(0, str(ROOT / "reproduce"))
    from scan_merge import KNOWN_OPEN_SCANS, lower_envelope, raw_forward_fit
    assert KNOWN_OPEN_SCANS == {"C_hf_321g_r43_s30"}
    th = np.arange(0.0, 361.0, 30.0)
    v = 1.0 - np.cos(np.radians(th)); v[-1] += 1.0          # ends 1.0 above its start
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        kept = raw_forward_fit("C_hf_321g_r43_s30", th, v)  # the named record: kept as it stands
    assert len(kept.a) > 1
    with pytest.raises(ValueError, match="does not close"):
        raw_forward_fit("C_mp2_321g_r43_s30", th, v)        # a damaged second level stops
    raw_forward_fit("C_mp2_321g_r43_s30", th, 1.0 - np.cos(np.radians(th)))
    # merging: both gaps are reported; the two scans must cover the same complete set of angles
    thr = -th
    vr = 1.0 - np.cos(np.radians(th)); vr[-1] -= 0.5
    t, e, gaps = lower_envelope(th, v, thr, vr)
    assert gaps == pytest.approx((1.0, -0.5)) and t[0] == 0.0 and t[-1] == 360.0 and e[-1] == e[0]
    with pytest.raises(ValueError, match="same angles"):
        lower_envelope(th, v, thr[:-2], vr[:-2])
    with pytest.raises(ValueError, match="same angles"):
        lower_envelope(th[:7], v[:7], thr[:7], vr[:7])
    with pytest.raises(ValueError, match="finite"):
        lower_envelope(th, np.where(th == 90, np.nan, v), thr, vr)


def test_stored_hf_321g_scans_are_the_only_ones_that_do_not_close():
    sys.path.insert(0, str(ROOT / "reproduce"))
    from scan_merge import KNOWN_OPEN_SCANS
    from hr1d.constants import HARTREE_KCAL
    open_ = {}
    for f in sorted((ROOT / "data" / "scans").glob("C_*_r43_s30.json")):
        e = np.array([p["energy_hartree"] for p in json.loads(f.read_text())["points"]])
        v = (e - e[0]) * HARTREE_KCAL
        if abs(v[-1] - v[0]) > 0.02 * (v.max() - v.min()):
            open_[f.stem] = v[-1] - v[0]
    assert set(open_) == KNOWN_OPEN_SCANS
    assert open_["C_hf_321g_r43_s30"] == pytest.approx(1.9638, abs=1e-4)


# ---------------------------------------------------------------- the two-pass regression gate
def test_two_pass_gate_fails_on_any_difference_error_or_missing_piece():
    sys.path.insert(0, str(ROOT / "audit" / "checks"))
    from f1_compare import compare
    T = ("298.15", "600.0", "1000.0")
    # (round 6: the gate accepts only SHA-256 digests, so the fixture uses 64-digit ones)
    good = {"files": {"a.json": "1" * 64, "b.json": "2" * 64},
            **{t: {"dH": -18.6, "dG": -6.9, "lnk_f": 9.5, "lnk_r": -12.4} for t in T}}
    cp = lambda **kw: {**json.loads(json.dumps(good)), **kw}
    assert compare(good, [cp(), cp()], [0, 0]) == []
    cases = {
        "file changed": ([cp(files={"a.json": "1" * 64, "b.json": "f" * 64}), cp()], [0, 0]),
        "file missing": ([cp(files={"a.json": "1" * 64}), cp()], [0, 0]),
        "file added": ([cp(), cp(files={**good["files"], "c.json": "3" * 64})], [0, 0]),
        "run failed": ([cp(), cp()], [0, 1]),
        "status missing": ([cp(), cp()], [0]),
        "second pass missing": ([cp()], [0]),
        "reaction error": ([cp(), {"files": good["files"], "error": "KeyError: 'energy_hartree'"}], [0, 0]),
        "temperature missing": ([cp(), {k: v for k, v in good.items() if k != "600.0"}], [0, 0]),
    }
    for key in ("dH", "dG", "lnk_f", "lnk_r"):
        bad = cp(); bad["1000.0"][key] += 2e-6
        cases[f"{key} moved"] = ([cp(), bad], [0, 0])
        nan = cp(); nan["298.15"][key] = float("nan")
        cases[f"{key} not a number"] = ([nan, cp()], [0, 0])
        gone = cp(); del gone["298.15"][key]
        cases[f"{key} missing"] = ([gone, cp()], [0, 0])
    for name, (after, status) in cases.items():
        assert compare(good, after, status), name
    assert compare({}, [{}, {}], [0, 0])                    # nothing to compare is a failure
    assert compare({"files": {}}, [{"files": {}}, {"files": {}}], [0, 0])
    small = cp(); small["600.0"]["dG"] += 5e-7              # inside the 1e-6 kcal/mol tolerance
    assert compare(good, [small, cp()], [0, 0]) == []
