"""Regression tests for the findings of the fifth round of the independent review
(audit/response_round5.md).  Each test states the invariant it protects; the
counterexamples are the reviewer's, repeated here with synthetic records, plus
other ways the same invariant could be broken.

All electronic-structure records used here are SYNTHETIC (made-up numbers in the
layout of the real records), except in the test that needs the local Gaussian
logs and is skipped without them.  No test starts a calculation.
"""
import hashlib
import json
import math
import shutil
import sys
from pathlib import Path

import numpy as np
import pytest

from hr1d.constants import KB_CM, R_CAL
from hr1d.species import Species

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tests"))
sys.path.insert(0, str(ROOT / "audit" / "checks"))

from test_review_round5 import (LVL, _entry, _modes, _no_backend, _psi4_sources,  # noqa: E402
                                _scan_setup, _sha)

pytest.importorskip("rdkit")


# ---------------------------------------------------------------- helpers
def _read(p):
    return json.loads(Path(p).read_text())


def _edit(p, **kw):
    Path(p).write_text(json.dumps({**_read(p), **kw}))


def _status(d):
    from hr1d import smiles as S
    return _read(d / S.PROVENANCE)["status"]


def _rebind(d):
    for q in d.glob("psi4_scan*.json"):
        _edit(q, freq_sha256=_sha(d / "psi4_freq.json"))


def _g16_entry(tmp_path, angles=None, start=0.0, footer=True, extra_lines=(), step=30.0):
    """A Gaussian-layout entry for ethane whose scan geometries sit at the measured
    displacements ``angles`` (degrees from the first point; default: the requested
    grid), the first point turned by ``start`` from the prepared structure."""
    import fake_g16
    from hr1d import smiles as S
    from hr1d.inertia import find_top, rotate_top
    d = S.prepare("CC", tmp_path, name="ethane", backend="g16", step=step, **LVL)
    meta = _read(d / "meta.json")
    sym, xyz = meta["symbols"], np.array(meta["coords"], float)
    freqs, modes = _modes(meta)
    fake_g16.freq_log(d / "ethane_optfreq.log", sym, xyz, -79.0, freqs, modes)
    r = meta["rotors"][0]
    a, b, c, _ = [i - 1 for i in r["dihedral"]]
    top = find_top((sym, xyz), c, b)
    n = int(round(360 / step))
    if angles is None:
        angles = [k * step for k in range(n + 1)]
    geoms = [rotate_top(xyz, (b, c), top, start + t) for t in angles]
    e = [-79.0 + 1.5 * (1 - np.cos(3 * np.radians(t))) / 627.5095 for t in angles]
    log = d / "ethane_scan1.log"
    fake_g16.scan_log(log, sym, r["dihedral"], step, geoms, e)
    text = log.read_text().splitlines()
    # scan_log writes n = len(geoms) - 1 in the request line: restore the requested count
    text = [ln if not ln.startswith(" D ") else
            f" D {r['dihedral'][0]:7d} {r['dihedral'][1]:7d} {r['dihedral'][2]:7d} "
            f"{r['dihedral'][3]:7d} S {n:3d} {step:.4f}" for ln in text]
    if not footer:
        text = [ln for ln in text if "Normal termination" not in ln]
    log.write_text("\n".join(text + list(extra_lines)) + "\n")
    return S, d


GRID = [30.0 * k for k in range(13)]


# ---------------------------------------------------------------- Gaussian scans
def test_gaussian_scan_on_the_requested_grid_is_verified(tmp_path, monkeypatch):
    """Positive controls: the requested grid, a scan that crosses +-180 degrees, and
    deviations of the size that six printed decimals can produce."""
    _no_backend(monkeypatch)
    for tag, kw in (("plain", {}), ("wrap", dict(start=170.0)),
                    ("small", dict(angles=[t + (0.004 if k % 2 else -0.004) for k, t in enumerate(GRID)]))):
        S, d = _g16_entry(tmp_path / tag, **kw)
        sp, msgs = S.collect(d)
        assert sp is not None and _status(d) == "verified", (tag, msgs)
        assert len(sp["rotors"]) == 1 and sp["rotors"][0]["frequency"] == 300.0


@pytest.mark.parametrize("tag,angles", [
    ("duplicate block", [0.0, 30.0, 30.0] + GRID[3:]),             # the reviewer's case A
    ("opposite direction", [-t for t in GRID]),
    ("one point off by 5 deg", GRID[:6] + [185.0] + GRID[7:]),
    ("constant offset after a point", GRID[:4] + [t + 1.0 for t in GRID[4:]]),
    ("half the step", [15.0 * k for k in range(13)]),
])
def test_gaussian_scan_whose_geometries_are_not_on_the_requested_grid_is_refused(tmp_path, monkeypatch,
                                                                              tag, angles):
    """The angles used for the potential are generated from the request, so the
    geometries must be shown to sit there: 13 points, the right step in the request
    line and a normal ending are not enough."""
    _no_backend(monkeypatch)
    S, d = _g16_entry(tmp_path, angles=angles)
    for kw in ({}, dict(strict=False), dict(accept_unverified=True)):
        sp, msgs = S.collect(d, **kw)
        assert sp is None and any("measured" in m for m in msgs), (tag, kw, msgs)
    assert not (d / "species.json").exists()
    with pytest.raises(ValueError):                 # and no way around it on a lookup
        p, msgs = S.ensure("CC", tmp_path, backend="g16", allow_partial=True, accept_unverified=True,
                           **LVL)
        if p is None:
            raise ValueError("not available")


def test_gaussian_scan_that_did_not_finish_is_not_used(tmp_path, monkeypatch):
    """A scan is complete only if every point converged and the job then ended
    normally.  An unfinished scan is missing evidence: an error under strict
    collection, a rotor left harmonic (and marked) otherwise."""
    _no_backend(monkeypatch)
    cases = {
        "no normal termination": dict(footer=False),
        "error termination": dict(footer=False, extra_lines=[" Error termination via Lnk1e in l103.exe"]),
        "a point that did not converge": dict(extra_lines=[" Optimization stopped.",
                                                           "    -- Number of steps exceeded,  NStep= 100"]),
        "too few points": dict(angles=GRID[:9]),
    }
    for tag, kw in cases.items():
        S, d = _g16_entry(tmp_path / tag.replace(" ", "_"), **kw)
        sp, msgs = S.collect(d)
        assert sp is None, (tag, msgs)
        sp, msgs = S.collect(d, strict=False)
        assert sp is not None and sp["rotors"] == [] and _status(d) == "partial", (tag, msgs)
    # more stationary points than the request asks for is not a scan of this request
    S, d = _g16_entry(tmp_path / "extra", angles=GRID + [390.0])
    assert S.collect(d)[0] is None and S.collect(d, strict=False)[0] is None


def test_gaussian_normal_termination_must_follow_the_last_point(tmp_path, monkeypatch):
    """A 'Normal termination' line from an earlier link or job step does not show that
    the scan itself finished."""
    _no_backend(monkeypatch)
    S, d = _g16_entry(tmp_path, footer=False)
    log = d / "ethane_scan1.log"
    lines = log.read_text().splitlines()
    first = next(i for i, ln in enumerate(lines) if "Stationary point found" in ln)
    lines.insert(first + 1, " Normal termination of Gaussian 16 at Mon Dec  1 11:00:00 2026.")
    log.write_text("\n".join(lines) + "\n")
    assert S.collect(d)[0] is None


def test_gaussian_point_without_its_own_geometry_is_refused(tmp_path, monkeypatch):
    """Every stationary point must come with a geometry and an energy printed after
    the previous one: a marker alone would repeat the previous point."""
    _no_backend(monkeypatch)
    from hr1d.gaussian import parse_scan
    S, d = _g16_entry(tmp_path)
    log = d / "ethane_scan1.log"
    lines = log.read_text().splitlines()
    marks = [i for i, ln in enumerate(lines) if "Stationary point found" in ln]
    del lines[marks[4] + 1:marks[5]]                # point 5 keeps only its marker
    log.write_text("\n".join(lines) + "\n")
    with pytest.raises(ValueError, match="geometry"):
        parse_scan(log)
    assert S.collect(d)[0] is None and S.collect(d, strict=False)[0] is None


def test_g16_command_refuses_a_damaged_scan(tmp_path, monkeypatch, capsys):
    from hr1d.cli import main
    S, d = _g16_entry(tmp_path, angles=[0.0, 30.0, 30.0] + GRID[3:])
    out = tmp_path / "x.json"
    with pytest.raises(SystemExit) as e:
        main(["g16", str(d / "ethane_optfreq.log"), "--scan", str(d / "ethane_scan1.log"),
              "-o", str(out)])
    assert e.value.code not in (0, None) and not out.exists()


def test_real_gaussian_scan_with_a_duplicated_block_or_cut_short(tmp_path, monkeypatch):
    """The reviewer's experiment on the local log of species C (skipped without it)."""
    src = ROOT / "data" / "g16" / "C"
    if not (src / "C_scan1.log").exists():
        pytest.skip("Gaussian log files are not in the repository")
    _no_backend(monkeypatch)
    from hr1d import smiles as S
    from hr1d.gaussian import SCAN_ANGLE_TOL_DEG, parse_scan
    d = tmp_path / "C"
    shutil.copytree(src, d, ignore=shutil.ignore_patterns("*.chk"))
    for p in sorted((ROOT / "data" / "g16").glob("*/*_scan*.log")):
        assert parse_scan(p)["max_angle_deviation_deg"] < SCAN_ANGLE_TOL_DEG / 100, p.name
    f = d / "C_scan1.log"
    lines = f.read_bytes().splitlines(keepends=True)
    marks = [i for i, ln in enumerate(lines) if b"-- Stationary point found" in ln]
    i, j, k = marks[:3]
    sp, msgs = S.collect(d)
    assert sp is not None and _status(d) == "verified"
    assert (d / "species.json").read_bytes() == (src / "species.json").read_bytes()
    f.write_bytes(b"".join(lines[:j + 1] + lines[i + 1:j + 1] + lines[k + 1:]))
    assert len(parse_scan(f)["theta_deg"]) == 13
    sp, msgs = S.collect(d)
    assert sp is None and any("measured" in m for m in msgs), msgs
    f.write_bytes(b"".join(lines[:marks[-1] + 1]))
    sp, msgs = S.collect(d)
    assert sp is None and any("normal" in m.lower() for m in msgs), msgs


# ---------------------------------------------------------------- mode assignment
def _no_modes(d):
    fr = _read(d / "psi4_freq.json")
    fr.pop("modes")
    (d / "psi4_freq.json").write_text(json.dumps(fr))
    _rebind(d)


def test_library_rotor_without_a_replaced_mode_is_never_added_to_the_oscillators(tmp_path, monkeypatch):
    """Invariant: in a library species every hindered rotor replaces exactly one
    oscillator.  Without normal modes that cannot be shown, so the species is not
    built; on request the rotor is left harmonic instead, and that stays visible."""
    _no_backend(monkeypatch)
    S, d = _entry(tmp_path)
    harmonic = Species.from_dict({**S.collect(d)[0], "rotors": []}).thermo(300.0)["S"]
    _no_modes(d)
    sp, msgs = S.collect(d)
    assert sp is None and any("normal modes" in m for m in msgs), msgs
    with pytest.raises(ValueError):
        p, msgs = S.ensure("CC", tmp_path, backend="psi4", compute=False, **LVL)
        if p is None:
            raise ValueError(msgs)
    for _ in range(2):                              # fresh build, then reuse: same answer and message
        p, msgs = S.ensure("CC", tmp_path, backend="psi4", compute=False, allow_partial=True, **LVL)
        z = Species.from_json(p)
        assert _status(d) == "partial" and z.rotors == []
        assert z.thermo(300.0)["S"] == pytest.approx(harmonic, abs=1e-12)
        assert any("C1-C2" in m and "harmonic" in m for m in msgs), msgs
    with pytest.raises(ValueError, match="incomplete"):
        S.ensure("CC", tmp_path, backend="psi4", compute=False, **LVL)


def test_library_mode_given_by_hand_is_used_checked_and_stays_marked(tmp_path, monkeypatch):
    _no_backend(monkeypatch)
    # no normal modes: the assignment rests on the user's word -> unverified, on request only
    S, d = _entry(tmp_path / "a")
    _no_modes(d)
    meta = _read(d / "meta.json")
    meta["rotors"][0]["mode"] = 1
    (d / "meta.json").write_text(json.dumps(meta))
    assert S.collect(d)[0] is None
    for _ in range(2):
        p, msgs = S.ensure("CC", tmp_path / "a", backend="psi4", compute=False,
                           accept_unverified=True, **LVL)
        z = Species.from_json(p)
        assert _status(d) == "unverified" and z._replaced == [0]
        assert any("by hand" in m for m in msgs), msgs
    with pytest.raises(ValueError, match="unverified"):
        S.ensure("CC", tmp_path / "a", backend="psi4", compute=False, **LVL)
    # normal modes present and in agreement: nothing to mark
    S, d = _entry(tmp_path / "b")
    meta = _read(d / "meta.json")
    meta["rotors"][0]["mode"] = 1
    (d / "meta.json").write_text(json.dumps(meta))
    assert S.collect(d)[0] is not None and _status(d) == "verified"
    # ... and in contradiction: refused whatever is passed
    meta["rotors"][0]["mode"] = 2
    (d / "meta.json").write_text(json.dumps(meta))
    sp, msgs = S.collect(d, strict=False, accept_unverified=True)
    assert sp is None and any("mode" in m for m in msgs), msgs
    for bad in (0, 99, True, 1.5, "1"):
        meta["rotors"][0]["mode"] = bad
        (d / "meta.json").write_text(json.dumps(meta))
        assert S.collect(d, strict=False, accept_unverified=True)[0] is None, bad


def test_library_assignment_that_the_normal_modes_leave_open_is_refused(tmp_path, monkeypatch):
    """Two modes of different frequency that match the torsion equally well: the
    modes do not say which oscillator to remove."""
    _no_backend(monkeypatch)
    S, d = _entry(tmp_path)
    fr = _read(d / "psi4_freq.json")
    mixed = (np.array(fr["modes"][0]) + np.array(fr["modes"][1])) / np.sqrt(2)
    fr["modes"][0] = fr["modes"][1] = mixed.tolist()
    (d / "psi4_freq.json").write_text(json.dumps(fr))
    _rebind(d)
    sp, msgs = S.collect(d)
    assert sp is None and any("equally" in m for m in msgs), msgs
    meta = _read(d / "meta.json")
    meta["rotors"][0]["mode"] = 2
    (d / "meta.json").write_text(json.dumps(meta))
    assert S.collect(d)[0] is None                              # the choice is the user's ...
    sp, msgs = S.collect(d, accept_unverified=True)             # ... and is marked as such
    assert sp is not None and _status(d) == "unverified" and Species.from_dict(sp)._replaced == [1]


def test_library_mode_vectors_of_the_wrong_shape_are_a_refusal_not_a_crash(tmp_path, monkeypatch):
    _no_backend(monkeypatch)
    S, d = _entry(tmp_path)
    fr = _read(d / "psi4_freq.json")
    fr["modes"] = fr["modes"][:-1]
    (d / "psi4_freq.json").write_text(json.dumps(fr))
    _rebind(d)
    sp, msgs = S.collect(d, strict=False, accept_unverified=True)
    assert sp is None and any("modes" in m for m in msgs), msgs


def test_library_warnings_of_the_build_are_repeated_on_every_lookup(tmp_path, monkeypatch):
    """A warning that concerns the numbers (here: the scan finds a lower conformer) is
    part of the species, not of the first call only."""
    _no_backend(monkeypatch)
    S, d = _entry(tmp_path)
    e = _read(d / "psi4_scan1.json")["energy_hartree"]
    e[4] -= 0.005
    _edit(d / "psi4_scan1.json", energy_hartree=e)
    first = S.ensure("CC", tmp_path, backend="psi4", compute=False, **LVL)[1]
    again = S.ensure("CC", tmp_path, backend="psi4", compute=False, **LVL)[1]
    assert any("BELOW" in m for m in first) and any("BELOW" in m for m in again)
    assert _read(d / S.PROVENANCE)["warnings"] == again


# ---------------------------------------------------------------- provenance record
def _built(tmp_path, **kw):
    S, d = _entry(tmp_path, **kw)
    return S, d, d / S.PROVENANCE


def _lookup(S, root, **kw):
    return S.ensure("CC", root, **{"backend": "psi4", "compute": False, **LVL, **kw})


def test_library_record_that_contradicts_itself_gives_no_way_past_consent(tmp_path, monkeypatch):
    """The reviewer's case C, and its relatives: the status must follow from the
    reasons recorded, in both directions."""
    _no_backend(monkeypatch)
    S, d, p = _built(tmp_path / "c", legacy=True)
    assert _lookup(S, tmp_path / "c", accept_unverified=True)[0] is not None
    _edit(p, unverified=[])                         # status unverified, no reasons
    with pytest.raises(ValueError, match="verified"):
        _lookup(S, tmp_path / "c")
    S, d, p = _built(tmp_path / "s", legacy=True)
    _lookup(S, tmp_path / "s", accept_unverified=True)
    _edit(p, status="verified", unverified=[])      # relabelled outright: rebuilt, consent again
    with pytest.raises(ValueError, match="verified"):
        _lookup(S, tmp_path / "s")
    S, d, p = _built(tmp_path / "h")
    (d / "psi4_scan1.json").unlink()
    _lookup(S, tmp_path / "h", allow_partial=True)
    _edit(p, status="verified", rotors_harmonic=[], harmonic_reasons=[])
    assert _lookup(S, tmp_path / "h")[0] is None    # rebuilt from the records: scan missing


@pytest.mark.parametrize("change", [
    dict(sources={"psi4_freq.json": "", "psi4_scan1.json": ""}),
    dict(sources={"psi4_freq.json": "abc", "psi4_scan1.json": "xyz"}),
    dict(sources={"psi4_freq.json": "G" * 64, "psi4_scan1.json": "0" * 64}),
    dict(sources={}),
    dict(species_sha256=""),
    dict(status="fine"),
    dict(unverified=[""]),
    dict(unverified="none"),
    dict(scale={"scale_S": 2.0}),
    dict(strict="yes"),
    dict(schema=2),
])
def test_library_source_free_entry_needs_a_well_formed_record(tmp_path, monkeypatch, change):
    """A species passed on without its outputs stands on its record alone, so the
    record has to be complete and well formed (digests are 64 hexadecimal digits)."""
    _no_backend(monkeypatch)
    S, d, p = _built(tmp_path)
    assert _lookup(S, tmp_path)[0] is not None
    (d / "psi4_freq.json").unlink()
    (d / "psi4_scan1.json").unlink()
    path, msgs = _lookup(S, tmp_path)               # control: the intact record is accepted, with a note
    assert path is not None and any("not present" in m for m in msgs)
    _edit(p, **change)
    with pytest.raises(ValueError, match="cannot be verified"):
        _lookup(S, tmp_path)


def test_library_species_file_must_be_the_species_the_record_describes(tmp_path, monkeypatch):
    """Status, rotors left harmonic and the species file are one statement: a record
    that says 'all rotors hindered' with a species that has none is refused."""
    _no_backend(monkeypatch)
    S, d, p = _built(tmp_path)
    _lookup(S, tmp_path)
    sp = _read(d / "species.json")
    sp["rotors"] = []
    (d / "species.json").write_text(json.dumps(sp, indent=1))
    _edit(p, species_sha256=_sha(d / "species.json"))
    (d / "psi4_freq.json").unlink()
    (d / "psi4_scan1.json").unlink()
    with pytest.raises(ValueError, match="cannot be verified"):
        _lookup(S, tmp_path)


@pytest.mark.parametrize("tag", ["scan step NaN", "scan step inf", "energy NaN", "energy text",
                                 "energy missing", "angle NaN", "frequency NaN", "coords NaN",
                                 "charge true", "meta step NaN", "meta step zero", "scan energy bool"])
def test_library_non_finite_or_mistyped_values_in_the_records_are_refused(tmp_path, monkeypatch, tag):
    """Every number a species is built from is checked to be a finite number first:
    a comparison with NaN is never true, so 'no difference found' proves nothing."""
    _no_backend(monkeypatch)
    S, d = _entry(tmp_path)
    f, s, m = d / "psi4_freq.json", d / "psi4_scan1.json", d / "meta.json"
    scan = _read(s)
    if tag == "scan step NaN":          # the reviewer's L1 case: three points, 0, 10, 20 deg
        _edit(s, step_deg=float("nan"), theta_deg=[0, 10, 20], energy_hartree=scan["energy_hartree"][:3])
    elif tag == "scan step inf":
        _edit(s, step_deg=float("inf"))
    elif tag == "energy NaN":           # the reviewer's L5 case
        _edit(f, energy_hartree=float("nan"))
    elif tag == "energy text":
        _edit(f, energy_hartree="-79.0")
    elif tag == "energy missing":
        rec = _read(f); rec.pop("energy_hartree"); f.write_text(json.dumps(rec))
    elif tag == "angle NaN":
        _edit(s, theta_deg=[float("nan")] + scan["theta_deg"][1:])
    elif tag == "frequency NaN":
        _edit(f, frequencies=[float("nan")] + _read(f)["frequencies"][1:])
    elif tag == "coords NaN":
        c = _read(f)["coords"]; c[0][0] = float("nan"); _edit(f, coords=c)
    elif tag == "charge true":
        _edit(f, charge=False)
    elif tag == "meta step NaN":
        _edit(m, step_deg=float("nan")); _edit(s, step_deg=float("nan"))
    elif tag == "meta step zero":
        _edit(m, step_deg=0.0)
    elif tag == "scan energy bool":
        _edit(s, energy_hartree=[True] + scan["energy_hartree"][1:])
    _rebind(d)
    for kw in ({}, dict(strict=False, accept_unverified=True)):
        sp, msgs = S.collect(d, **kw)
        assert sp is None, (tag, kw, msgs)
    assert not (d / "species.json").exists()


def test_library_backend_name_must_be_one_that_is_known(tmp_path, monkeypatch):
    _no_backend(monkeypatch)
    S, d = _entry(tmp_path)
    _edit(d / "meta.json", backend="other")
    sp, msgs = S.collect(d, strict=False, accept_unverified=True)
    assert sp is None and any("backend" in m for m in msgs), msgs
    # a meta.json without the field does not say what its records are: not verified
    meta = _read(d / "meta.json"); meta.pop("backend")
    (d / "meta.json").write_text(json.dumps(meta))
    assert S.collect(d)[0] is None
    assert S.collect(d, accept_unverified=True)[0] is not None and _status(d) == "unverified"


def test_library_lookup_applies_the_same_rules_as_a_fresh_collection(tmp_path, monkeypatch):
    """What would be refused on collection is not served from an earlier build."""
    _no_backend(monkeypatch)
    S, d, p = _built(tmp_path / "mixed")
    assert _lookup(S, tmp_path / "mixed")[0] is not None
    (d / "ethane_optfreq.log").write_text("stub")       # records of another program appear
    path, msgs = _lookup(S, tmp_path / "mixed")
    assert path is None and any("two programs" in m for m in msgs), msgs
    # a scan that was missing is supplied: the partial species is not served any longer
    S, d, p = _built(tmp_path / "arrival")
    keep = (d / "psi4_scan1.json").read_bytes()
    (d / "psi4_scan1.json").unlink()
    path, msgs = _lookup(S, tmp_path / "arrival", allow_partial=True)
    assert _status(d) == "partial" and _read(path)["rotors"] == []
    (d / "psi4_scan1.json").write_bytes(keep)
    for kw in (dict(allow_partial=True), {}):
        path, msgs = _lookup(S, tmp_path / "arrival", **kw)
        assert _status(d) == "verified" and len(_read(path)["rotors"]) == 1, msgs


def test_library_record_of_the_previous_schema_is_rebuilt_or_refused(tmp_path, monkeypatch):
    """Schema 2 (version 0.3.0) called an entry verified on fewer checks, so its
    records are not taken over: rebuilt from the source records, refused without."""
    _no_backend(monkeypatch)
    S, d, p = _built(tmp_path)
    _lookup(S, tmp_path)
    assert S.PROVENANCE_SCHEMA == 3
    old = {k: v for k, v in _read(p).items() if k not in ("harmonic_reasons", "warnings")}
    p.write_text(json.dumps({**old, "schema": 2}))
    path, msgs = _lookup(S, tmp_path)
    assert path is not None and any("rebuilt" in m for m in msgs) and _read(p)["schema"] == 3
    p.write_text(json.dumps({**old, "schema": 2}))
    (d / "psi4_freq.json").unlink()
    (d / "psi4_scan1.json").unlink()
    with pytest.raises(ValueError, match="earlier version"):
        _lookup(S, tmp_path)


def test_library_legacy_psi4_records_still_need_explicit_acceptance(tmp_path, monkeypatch):
    """Unchanged policy (control): refused, built on request, marked on every use."""
    _no_backend(monkeypatch)
    S, d = _entry(tmp_path, legacy=True)
    with pytest.raises(ValueError):
        _lookup(S, tmp_path)
    for _ in range(2):
        path, msgs = _lookup(S, tmp_path, accept_unverified=True)
        assert path is not None and _status(d) == "unverified"
        assert any("not verified" in m for m in msgs)
    with pytest.raises(ValueError):
        _lookup(S, tmp_path)


def test_library_psi4_and_gaussian_entries_still_build_verified(tmp_path, monkeypatch):
    """Valid input that the stricter checks must not turn away (control)."""
    _no_backend(monkeypatch)
    for backend in ("psi4", "g16"):
        S, d = _entry(tmp_path / backend, backend=backend)
        path, msgs = S.ensure("CC", tmp_path / backend, backend=backend, compute=False, **LVL)
        assert path is not None and _status(d) == "verified", msgs
        z = Species.from_json(path)
        assert z._replaced == [0] and len(z.rotors) == 1
        prov = _read(d / S.PROVENANCE)
        assert all(len(h) == 64 for h in prov["sources"].values())
    S, d = _entry(tmp_path / "propane", smiles="CCC", name="propane")
    path, msgs = S.ensure("CCC", tmp_path / "propane", backend="psi4", compute=False, **LVL)
    z = Species.from_json(path)
    assert path is not None and len(z.rotors) == 2 and sorted(z._replaced) == [0, 1]


# ---------------------------------------------------------------- scan restart
def test_scan_restart_rebuilds_missing_relative_energies_from_the_points(tmp_path, monkeypatch):
    """relative_kcal is derived from the point energies.  It is checked when the file
    has it and rebuilt when it has not, so the record returned always carries it."""
    driver, start, calls, out = _scan_setup(tmp_path, monkeypatch)
    full = driver.scan("x", start, [1, 2, 3, 4], 60.0)
    calls.clear()
    rec = _read(out)
    rec.pop("relative_kcal")
    out.write_text(json.dumps(rec))
    before = out.read_bytes()
    got = driver.scan("x", start, [1, 2, 3, 4], 60.0)
    assert calls == [] and out.read_bytes() == before           # nothing computed, file untouched
    assert got["relative_kcal"] == pytest.approx(full["relative_kcal"], abs=1e-12)
    rec["relative_kcal"] = [42.0] * len(rec["points"])          # present and wrong: still refused
    out.write_text(json.dumps(rec))
    with pytest.raises(ValueError, match="relative energies"):
        driver.scan("x", start, [1, 2, 3, 4], 60.0)


def test_scan_restart_counts_a_repeated_constraint(tmp_path, monkeypatch):
    """Constraints compare as sorted lists: the order is free, a repetition is not."""
    driver, start, calls, out = _scan_setup(tmp_path, monkeypatch)
    kw = dict(frozen_distances=[[1, 2], [3, 4]])
    driver.scan("x", start, [1, 2, 3, 4], 60.0, n_steps=2, **kw)
    driver.scan("x", start, [1, 2, 3, 4], 60.0, n_steps=2, frozen_distances=[[3, 4], [1, 2]])
    with pytest.raises(ValueError, match="different settings"):
        driver.scan("x", start, [1, 2, 3, 4], 60.0, n_steps=2, frozen_distances=[[1, 2], [3, 4], [3, 4]])
    doc = " ".join(driver.scan.__doc__.split())
    assert "sorted list" in doc and "as sets" not in doc


# ---------------------------------------------------------------- harmonic oscillator
def _ho_reference(x):
    """S/R and Cv/R of a harmonic oscillator at x = h c nu / kT, each from the
    expansion that converges fastest there (independent of the code under test):
    small x: Bernoulli series; large x: series in e^-x."""
    if x < 0.05:
        return (1 - math.log(x) + x ** 2 / 24 - x ** 4 / 960 + x ** 6 / 60480,
                1 - x ** 2 / 12 + x ** 4 / 240 - x ** 6 / 6048)
    e = math.exp(-x)
    terms = range(1, int(45 / x) + 2)               # e^-(n x) < 1e-19 beyond
    s = math.fsum(e ** n * (x + 1.0 / n) for n in terms)
    c = x * x * math.fsum(n * e ** n for n in terms)
    return s, c


@pytest.mark.parametrize("x", [1e-300, 1e-200, 1e-100, 1e-17, 1e-12, 1e-8, 1e-4, 1e-2, 0.04, 0.3,
                               math.log(2) - 1e-9, math.log(2) + 1e-9, 1.0, 5.0, 30.0, 299.9, 300.1,
                               355.0, 400.0, 499.0, 500.0, 650.0, 699.9, 700.1, 708.0])
def test_harmonic_oscillator_over_the_floating_point_range(x):
    """The reviewer's cases (x = 1e-17: S infinite; x = 400: Cv zero) and the range
    around every point where the expression changes."""
    from hr1d.thermo import harmonic_oscillator
    T = 298.15
    h = harmonic_oscillator(x * KB_CM * T, T)
    s_ref, c_ref = _ho_reference(x)
    assert math.isfinite(h.S) and math.isfinite(h.Cv)
    assert h.S == pytest.approx(R_CAL * s_ref, rel=2e-12, abs=1e-300)
    assert h.Cv == pytest.approx(R_CAL * c_ref, rel=2e-12, abs=1e-300)


def test_harmonic_oscillator_is_monotonic_across_its_switch_points():
    from hr1d.thermo import harmonic_oscillator
    T = 298.15
    for x0 in (math.log(2), 300.0, 700.0):
        xs = x0 * (1 + np.linspace(-1e-9, 1e-9, 41))
        S = [harmonic_oscillator(x * KB_CM * T, T).S for x in xs]
        Cv = [harmonic_oscillator(x * KB_CM * T, T).Cv for x in xs]
        assert all(a >= b for a, b in zip(S, S[1:])), x0
        assert all(a >= b for a, b in zip(Cv, Cv[1:])), x0


def test_harmonic_oscillator_ordinary_range_is_unchanged():
    """For x >= ln 2 and below the overflow guards the expressions are the ones used
    before, operation for operation; below ln 2 only the logarithm is taken another
    way, and the result agrees to a few units in the last place."""
    from hr1d.thermo import harmonic_oscillator
    T = 298.15
    worst = 0.0
    for nu in np.linspace(20.0, 4000.0, 400):
        for scale in (1.0, 1.0015):
            x = nu * scale / (KB_CM * T)
            old_S = R_CAL * (x / np.expm1(x) - np.log1p(-np.exp(-x)))
            xc = nu / (KB_CM * T)
            old_Cv = R_CAL * xc ** 2 * np.exp(xc) / np.expm1(xc) ** 2
            h = harmonic_oscillator(nu, T, scale_S=scale)
            assert h.Cv == old_Cv
            if x >= math.log(2):
                assert h.S == old_S
            else:
                worst = max(worst, abs(h.S - old_S) / old_S)
    assert 0 < worst < 5e-16


@pytest.mark.parametrize("call", [
    lambda t: t.harmonic_oscillator(True, 300.0),
    lambda t: t.harmonic_oscillator(100.0, True),
    lambda t: t.harmonic_oscillator(100.0, 300.0, scale_S=True),
    lambda t: t.harmonic_oscillator(100.0, 300.0, scale_zpe=np.True_),
    lambda t: t.harmonic_oscillator("100", 300.0),
    lambda t: t.free_rotor(True, 300.0),
    lambda t: t.free_rotor(3.0, True),
    lambda t: t.free_rotor(3.0, 300.0, sigma=True),
    lambda t: t.hindered_rotor([0.0, 100.0, 5000.0], True),
    lambda t: t.hindered_rotor([0.0, 100.0, 5000.0], 300.0, sigma=True),
])
def test_a_boolean_is_not_a_frequency_temperature_symmetry_or_scale_factor(call):
    from hr1d import thermo
    with pytest.raises(ValueError):
        call(thermo)


def test_a_boolean_is_not_a_temperature_or_degeneracy_in_a_reaction():
    from hr1d.reaction import Reaction, wigner
    a = Species.from_dict(dict(symbols=["He"], coords=[[0, 0, 0]], frequencies=[], energy=0.0))
    with pytest.raises(ValueError):
        wigner(-500.0, True)
    with pytest.raises(ValueError):
        Reaction([a], [a], path_degeneracy=True)
    with pytest.raises(ValueError):
        Reaction([a], [a]).thermo(True)
    assert Reaction([a], [a], path_degeneracy=2).path_degeneracy == 2     # control


# ---------------------------------------------------------------- gate, mode index
def test_gate_requires_sha256_digests():
    import f1_compare
    good = {"files": {"a.json": "0" * 63 + "f"},
            **{T: {"dH": 1.0, "dG": 1.0, "lnk_f": 1.0, "lnk_r": 1.0} for T in f1_compare.TEMPERATURES}}
    assert f1_compare.compare(good, [good, good], [0, 0]) == []
    for digest in ("x", "0" * 63, "0" * 65, "G" * 64, " " + "0" * 63, "0" * 63 + "F"):
        bad = {**good, "files": {"a.json": digest}}
        assert f1_compare.compare(bad, [bad, bad], [0, 0]), digest
        assert f1_compare.compare(good, [bad, good], [0, 0]), digest


def test_mode_counts_real_frequencies_only_and_the_message_says_so():
    def ts(mode):
        return Species.from_dict(dict(
            symbols=["C", "C"], coords=[[0, 0, 0], [1.5, 0, 0]], frequencies=[-400.0, 100.0, 200.0],
            rotors=[dict(axis=[1, 2], a=[0.5, -0.5], b=[0.0, 0.0], inertia=3.0, mode=mode)]))
    for mode, nu in ((1, 100.0), (2, 200.0)):
        s = ts(mode)
        assert s.frequencies[s._replaced[0]] == nu
    with pytest.raises(ValueError, match="real"):
        ts(3)
