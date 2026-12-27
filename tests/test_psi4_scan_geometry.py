"""The scanned angle of a Psi4 scan is measured, as it is for a Gaussian scan.

Written after the fifth round of the independent review (audit/response_round5.md,
Sect. 12): Psi4 is the route intended for most users, and until now its scan
records held energies and angle labels only, so "verified" said less for a Psi4
entry than for a Gaussian one.  The backend now stores the geometry of every scan
point, and the library measures the dihedral in each.

All records here are SYNTHETIC (made-up numbers in the layout of the real
records).  No test starts a calculation; the one test of the backend replaces
the optimiser by a function that turns the top rigidly.
"""
import json
import sys
import types
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tests"))

from test_review_round5 import LVL, _entry, _no_backend  # noqa: E402

pytest.importorskip("rdkit")

GRID = [30.0 * k for k in range(13)]


def _read(p):
    return json.loads(Path(p).read_text())


def _status(d):
    from hr1d import smiles as S
    return _read(d / S.PROVENANCE)["status"]


def _geoms(d, angles=GRID, first=None):
    """Write into psi4_scan1.json the geometries of a scan whose points sit at the
    measured displacements ``angles`` from the structure of the frequency record
    (``first``: another structure for the first point).  None removes them."""
    from hr1d.inertia import find_top, rotate_top
    meta, rec = _read(d / "meta.json"), _read(d / "psi4_scan1.json")
    xyz = np.array(_read(d / "psi4_freq.json")["coords"], float)
    a, b, c, _ = [i - 1 for i in meta["rotors"][0]["dihedral"]]
    top = find_top((meta["symbols"], xyz), c, b)
    rec.pop("coords", None)
    if angles is not None:
        g = [rotate_top(xyz, (b, c), top, t).tolist() for t in angles]
        if first is not None:
            g[0] = first
        rec["coords"] = g
    (d / "psi4_scan1.json").write_text(json.dumps(rec))
    return xyz


def _lookup(S, root, **kw):
    return S.ensure("CC", root, **{"backend": "psi4", "compute": False, **LVL, **kw})


def test_psi4_scan_with_geometries_on_the_grid_is_verified(tmp_path, monkeypatch):
    """Positive controls: the grid, and deviations far below the tolerance."""
    _no_backend(monkeypatch)
    from hr1d.smiles import PSI4_SCAN_ANGLE_TOL_DEG
    small = [GRID[0]] + [t + (0.2 if k % 2 else -0.2) * PSI4_SCAN_ANGLE_TOL_DEG
                         for k, t in enumerate(GRID)][1:]
    for tag, angles in (("plain", GRID), ("small", small)):
        S, d = _entry(tmp_path / tag)
        _geoms(d, angles)
        sp, msgs = S.collect(d)
        assert sp is not None and _status(d) == "verified", (tag, msgs)


def test_psi4_scan_without_geometries_is_not_verified(tmp_path, monkeypatch):
    """Records written before the geometries were stored: the angles rest on their
    labels, so the entry needs explicit acceptance and stays marked."""
    _no_backend(monkeypatch)
    S, d = _entry(tmp_path)
    _geoms(d, None)
    with pytest.raises(ValueError):
        _lookup(S, tmp_path)
    for _ in range(2):
        path, msgs = _lookup(S, tmp_path, accept_unverified=True)
        assert path is not None and _status(d) == "unverified"
        assert any("geometr" in m for m in msgs), msgs
    with pytest.raises(ValueError):
        _lookup(S, tmp_path)


@pytest.mark.parametrize("tag,angles", [
    ("point repeated", [0.0, 30.0, 30.0] + GRID[3:]),
    ("opposite direction", [-t for t in GRID]),
    ("one point off by 5 deg", GRID[:6] + [185.0] + GRID[7:]),
    ("half the step", [15.0 * k for k in range(13)]),
])
def test_psi4_scan_whose_geometries_are_not_on_the_grid_is_refused(tmp_path, monkeypatch, tag, angles):
    """The same invariant as for Gaussian: the labels alone do not show where the
    geometries are.  No option overrides a contradiction."""
    _no_backend(monkeypatch)
    S, d = _entry(tmp_path)
    _geoms(d, angles)
    for kw in ({}, dict(strict=False), dict(accept_unverified=True)):
        sp, msgs = S.collect(d, **kw)
        assert sp is None and any("measured" in m for m in msgs), (tag, kw, msgs)
    assert not (d / "species.json").exists()


@pytest.mark.parametrize("tag", ["too few", "wrong shape", "NaN", "text", "not a list",
                                 "other first structure"])
def test_psi4_scan_geometries_must_be_complete_finite_and_start_at_the_minimum(tmp_path, monkeypatch, tag):
    """Fails closed: geometries that are missing for a point, mistyped or not finite,
    or a first point that is not the structure of the frequency record."""
    _no_backend(monkeypatch)
    S, d = _entry(tmp_path)
    xyz = _geoms(d)
    rec = _read(d / "psi4_scan1.json")
    g = rec["coords"]
    if tag == "too few":
        g = g[:-1]
    elif tag == "wrong shape":
        g[3] = g[3][:-1]
    elif tag == "NaN":
        g[3][0][0] = float("nan")
    elif tag == "text":
        g[3][0][0] = "x"
    elif tag == "not a list":
        g = "coords"
    else:
        g[0] = (xyz + 0.01).tolist()
    rec["coords"] = g
    (d / "psi4_scan1.json").write_text(json.dumps(rec))
    for kw in ({}, dict(strict=False), dict(accept_unverified=True)):
        sp, msgs = S.collect(d, **kw)
        assert sp is None, (tag, kw, msgs)
    assert not (d / "species.json").exists()


def test_psi4_backend_stores_the_geometry_of_every_scan_point(tmp_path, monkeypatch):
    """The backend with its optimiser replaced by a rigid turn: the record it writes
    holds one geometry per point, the first being the structure of the frequency
    record, and the library then verifies the entry."""
    import hr1d.psi4_backend as B
    from hr1d import smiles as S
    S_, d = _entry(tmp_path)
    (d / "psi4_scan1.json").unlink()
    fake = types.ModuleType("psi4")
    fake.__version__ = "stub"
    monkeypatch.setitem(sys.modules, "psi4", fake)
    monkeypatch.setattr(B, "_setup", lambda *a, **k: None)
    e0 = _read(d / "psi4_freq.json")["energy_hartree"]
    calls = []

    def optimize(psi4, meta, coords, frozen_dihedral=None):
        calls.append(frozen_dihedral)
        return e0 + 1e-4 * (len(calls) % 3), np.array(coords, float)
    monkeypatch.setattr(B, "_optimize", optimize)
    B.run(d, log=lambda *a: None)
    rec = _read(d / "psi4_scan1.json")
    assert len(calls) == 12 and len(rec["coords"]) == len(rec["theta_deg"]) == 13
    assert np.allclose(rec["coords"][0], _read(d / "psi4_freq.json")["coords"], atol=1e-12)
    sp, msgs = S.collect(d)
    assert sp is not None and _status(d) == "verified", msgs
