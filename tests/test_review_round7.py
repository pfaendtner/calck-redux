"""Regression tests for the findings of the sixth round of the independent review
(audit/response_round6.md).  Each test names the rule it protects.

All electronic-structure records used here are SYNTHETIC (made-up numbers in the
layout of the real records), except in the tests that need the local Gaussian logs
and are skipped without them.  No test starts a calculation.
"""
import itertools
import json
import shutil
import sys
from decimal import Decimal, getcontext
from pathlib import Path

import numpy as np
import pytest

from hr1d.constants import KB_CM, KCAL_TO_CM, R_CAL
from hr1d.species import Rotor, Species

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tests"))

from test_review_round5 import LVL, _entry, _modes, _no_backend, _sha  # noqa: E402
from test_review_round6 import GRID, _g16_entry  # noqa: E402

pytest.importorskip("rdkit")

LOGS = ROOT / "data" / "g16" / "C" / "C_scan1.log"
needs_logs = pytest.mark.skipif(not LOGS.exists(), reason="Gaussian log files are not in the repository")


# ---------------------------------------------------------------- helpers
def _read(p):
    return json.loads(Path(p).read_text())


def _edit(p, **kw):
    Path(p).write_text(json.dumps({**_read(p), **kw}))


def _prov(d):
    from hr1d import smiles as S
    return _read(d / S.PROVENANCE)


def _rebind(d):
    for q in d.glob("psi4_scan*.json"):
        _edit(q, freq_sha256=_sha(d / "psi4_freq.json"))


def _lookup(S, root, smiles="CC", backend="psi4", **kw):
    return S.ensure(smiles, root, **{"backend": backend, "compute": False, **LVL, **kw})


def _lines(p):
    return Path(p).read_text().splitlines()


def _put(p, lines):
    Path(p).write_text("\n".join(lines) + "\n")


def _marks(lines):
    return [i for i, ln in enumerate(lines) if "-- Stationary point found" in ln]


def _refused(S, d, word=None):
    """Not built under any option, and nothing written."""
    for kw in ({}, dict(strict=False), dict(accept_unverified=True),
               dict(strict=False, accept_unverified=True)):
        sp, msgs = S.collect(d, **kw)
        assert sp is None, (kw, msgs)
        if word:
            assert any(word in m for m in msgs), (kw, msgs)
    assert not (d / "species.json").exists()


# ================================================================ Gaussian scans
def test_gaussian_point_energy_belongs_to_its_final_geometry(tmp_path, monkeypatch):
    """Rule: the energy of a scan point is the one evaluated at its final geometry.
    The reviewer removed the last SCF line of one point; the reader then took the
    energy of an earlier iteration and the entry was still marked verified."""
    _no_backend(monkeypatch)
    S, d = _g16_entry(tmp_path / "ok")
    good = S.collect(d)[0]
    assert good is not None
    S, d = _g16_entry(tmp_path / "cut")
    log = d / "ethane_scan1.log"
    ln = _lines(log)
    m = _marks(ln)[4]
    last_scf = max(i for i in range(m) if "SCF Done" in ln[i])
    _put(log, ln[:last_scf] + ln[last_scf + 1:])
    _refused(S, d, "energy")


def test_gaussian_scan_with_several_iterations_per_point_takes_the_last(tmp_path, monkeypatch):
    """Positive control: intermediate geometries and energies of an optimisation are
    passed over; the converged pair is used.  (The synthetic writer puts one
    intermediate iteration before each point; here two more are added.)"""
    _no_backend(monkeypatch)
    S, d = _g16_entry(tmp_path)
    log = d / "ethane_scan1.log"
    ln = _lines(log)
    first_geo = next(i for i, x in enumerate(ln) if "orientation:" in x)
    scf = next(i for i in range(first_geo, len(ln)) if "SCF Done" in ln[i])
    block = ln[first_geo:scf] + [" SCF Done:  E(UB3LYP) =  -70.000000000     A.U. after    9 cycles"]
    m = _marks(ln)[5]
    start = max(i for i in range(m) if "SCF Done" in ln[i])          # before the final iteration
    start = max(i for i in range(start) if "orientation:" in ln[i])
    _put(log, ln[:start] + block + block + ln[start:])
    sp, msgs = S.collect(d)
    assert sp is not None and _prov(d)["status"] == "verified", msgs
    assert max(sp["rotors"][0]["energy"]) < 5.0                        # -70 hartree was not used


def _as_mp2(log, drop=None):
    """Turn a synthetic DFT scan log into the layout of an MP2 scan: every SCF line
    is followed by an EUMP2 line.  ``drop``: number of the point whose final EUMP2
    line is left out."""
    ln = _lines(log)
    out, marks = [], _marks(ln)
    final = {max(i for i in range(m) if "SCF Done" in ln[i]) for m in marks}
    skip = sorted(final)[drop] if drop is not None else None
    for i, x in enumerate(ln):
        x = x.replace("B3LYP/CBSB7", "MP2/CBSB7").replace("E(UB3LYP)", "E(UHF)")
        out.append(x)
        if "SCF Done" in x and i != skip:
            e = float(x.split("=")[1].split()[0])
            out.append(f" E2 =    -0.3000000000D+00 EUMP2 =    {e - 0.3:.11E}".replace("E-", "D-").replace("E+", "D+"))
    _put(log, out)


def test_gaussian_mp2_scan_uses_the_correlated_energy_of_the_final_geometry(tmp_path, monkeypatch):
    """SCF and correlated energies: in an MP2 scan the EUMP2 value of the final
    iteration is the energy of the point; if it is missing the SCF value of the same
    iteration is not taken in its place."""
    _no_backend(monkeypatch)
    from hr1d.gaussian import parse_scan
    S, d = _g16_entry(tmp_path / "ok")
    _as_mp2(d / "ethane_scan1.log")
    s = parse_scan(d / "ethane_scan1.log")
    assert s["energy_hartree"][0] == pytest.approx(-79.3, abs=1e-8)
    S, d = _g16_entry(tmp_path / "cut")
    _as_mp2(d / "ethane_scan1.log", drop=3)
    with pytest.raises(ValueError, match="energy"):
        parse_scan(d / "ethane_scan1.log")


@pytest.mark.parametrize("tag", ["row removed", "NaN outside the dihedral", "another element",
                                 "two atoms exchanged"])
def test_gaussian_every_scan_geometry_is_complete_finite_and_of_the_same_atoms(tmp_path, monkeypatch, tag):
    """Rule: atom count, identity, order and finite coordinates are checked at every
    point, not only at the first."""
    _no_backend(monkeypatch)
    S, d = _g16_entry(tmp_path)
    meta = _read(d / "meta.json")
    dih = set(meta["rotors"][0]["dihedral"])
    other = next(k for k in range(1, len(meta["symbols"]) + 1) if k not in dih)
    log = d / "ethane_scan1.log"
    ln = _lines(log)
    m = _marks(ln)[6]
    geo = max(i for i in range(m) if "orientation:" in ln[i])
    row = geo + 5 + (other - 1)
    p = ln[row].split()
    if tag == "row removed":
        ln = ln[:row] + ln[row + 1:]
    elif tag == "NaN outside the dihedral":
        ln[row] = ln[row].replace(p[3], "NaN".rjust(len(p[3])), 1)
    elif tag == "another element":
        ln[row] = f" {int(p[0]):6d} {9:10d} {0:11d}     " + "".join(f"{float(v):11.6f} " for v in p[3:])
    else:
        a, b = geo + 5, geo + 5 + len(meta["symbols"]) - 1          # a carbon and a hydrogen
        pa, pb = ln[a].split(), ln[b].split()
        ln[a] = f" {int(pa[0]):6d} {int(pb[1]):10d} {0:11d}     " + "".join(f"{float(v):11.6f} " for v in pa[3:])
        ln[b] = f" {int(pb[0]):6d} {int(pa[1]):10d} {0:11d}     " + "".join(f"{float(v):11.6f} " for v in pb[3:])
    _put(log, ln)
    _refused(S, d)


def test_gaussian_missing_charge_and_multiplicity_are_not_assumed(tmp_path, monkeypatch):
    """Rule: a log that does not state its charge and multiplicity is not read as a
    neutral singlet.  The library entry cannot be verified; the reader returns None."""
    _no_backend(monkeypatch)
    from hr1d.gaussian import parse_log, parse_scan
    S, d = _g16_entry(tmp_path)
    for name in ("ethane_optfreq.log", "ethane_scan1.log"):
        _put(d / name, [x for x in _lines(d / name) if "Multiplicity" not in x])
    assert parse_log(d / "ethane_optfreq.log")["mult"] is None
    assert parse_scan(d / "ethane_scan1.log")["charge"] is None
    sp, msgs = S.collect(d)
    assert sp is None and any("charge" in m or "mult" in m for m in msgs), msgs
    sp, msgs = S.collect(d, accept_unverified=True)
    assert sp is not None and _prov(d)["status"] == "unverified"


def test_gaussian_termination_is_a_termination_line_not_a_phrase(tmp_path, monkeypatch):
    """Rule: only Gaussian's own termination line counts.  The reviewer's text "No
    Normal termination was found" satisfied the earlier substring test."""
    _no_backend(monkeypatch)
    S, d = _g16_entry(tmp_path, footer=False, extra_lines=[" No Normal termination was found in this job."])
    sp, msgs = S.collect(d)
    assert sp is None and any("normal termination" in m.lower() for m in msgs), msgs
    S, d = _g16_entry(tmp_path / "err")
    log = d / "ethane_scan1.log"
    _put(log, _lines(log)[:-1] + [" Error termination via Lnk1e in /g16/l502.exe at Mon Dec  1 12:00:00 2026."])
    sp, msgs = S.collect(d)
    assert sp is None


def test_gaussian_frequency_job_must_end_normally_also_for_the_g16_command(tmp_path, monkeypatch, capsys):
    """Rule: the frequency job itself must have ended normally.  With the last
    termination line removed, the termination of the optimisation before it still
    stood, and `hr1d g16` wrote a species without a warning."""
    _no_backend(monkeypatch)
    from hr1d.cli import main
    S, d = _g16_entry(tmp_path)
    log = d / "ethane_optfreq.log"
    out = d / "direct.json"
    main(["g16", str(log), "--scan", str(d / "ethane_scan1.log"), "--sigma", "3", "-o", str(out)])
    assert out.exists()                                   # positive control
    out.unlink()
    _put(log, _lines(log)[:-1])
    with pytest.raises(SystemExit) as e:
        main(["g16", str(log), "--scan", str(d / "ethane_scan1.log"), "-o", str(out)])
    assert e.value.code not in (0, None) and not out.exists()
    sp, msgs = S.collect(d)
    assert sp is None and not (d / "species.json").exists()


def test_scan_with_an_undefined_dihedral_is_refused_for_both_programs(tmp_path, monkeypatch):
    """Rule: a dihedral is measured only where it is defined.  With an outer atom on
    the pivot the earlier code returned 0 degrees, which at the last point (360) passed."""
    _no_backend(monkeypatch)
    S, d = _entry(tmp_path / "psi4")
    rec = _read(d / "psi4_scan1.json")
    a, b, c, e = [k - 1 for k in rec["dihedral"]]
    rec["coords"][-1][a] = list(rec["coords"][-1][b])
    (d / "psi4_scan1.json").write_text(json.dumps(rec))
    _refused(S, d, "defined")
    S, d = _g16_entry(tmp_path / "g16")
    meta = _read(d / "meta.json")
    a, b = meta["rotors"][0]["dihedral"][:2]
    log = d / "ethane_scan1.log"
    ln = _lines(log)
    geo = max(i for i in range(_marks(ln)[-1]) if "orientation:" in ln[i])
    ln[geo + 4 + a] = ln[geo + 4 + a][:34] + ln[geo + 4 + b][34:]
    _put(log, ln)
    _refused(S, d, "defined")
    from hr1d.inertia import dihedral
    x = [[1.0, 1.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 1.5], [1.0, 0.0, 2.0]]
    assert dihedral(x, 0, 1, 2, 3) == pytest.approx(-45.0)
    for bad in ([[0.0, 0.0, 0.0]] + x[1:],               # outer atom on its axis atom
                [[0.0, 0.0, -1.0]] + x[1:],              # outer atom on the axis
                x[:3] + [[0.0, 0.0, 3.0]],               # the other arm on the axis
                [x[0], x[1], x[1], x[3]],                # the axis atoms coincide
                [[float("nan"), 0.0, 0.0]] + x[1:]):
        assert np.isnan(dihedral(bad, 0, 1, 2, 3))


def test_seven_equal_steps_are_written_and_read_consistently(tmp_path, monkeypatch):
    """Rule: a grid the preparation writes is a grid the reader accepts.  360/7 is
    printed by Gaussian with four decimals (51.4286), seven of which are 360.0002."""
    _no_backend(monkeypatch)
    for backend in ("g16", "psi4"):
        S, d = _entry(tmp_path / backend, backend=backend, step=360.0 / 7)
        sp, msgs = S.collect(d)
        assert sp is not None and _prov(d)["status"] == "verified", (backend, msgs)
        assert len(sp["rotors"][0]["theta_deg"]) == 8
        assert sp["rotors"][0]["theta_deg"][-1] == pytest.approx(360.0, abs=1e-3)


@pytest.mark.parametrize("step", [float("nan"), float("inf"), 0.0, -30.0, 50.0, 0.01, True, "30"])
def test_a_scan_step_that_cannot_be_used_is_refused_before_anything_is_prepared(tmp_path, step):
    """Rule: an invalid request is rejected before files are written or work starts:
    the step must be a positive number that divides 360 and is far above the angle
    tolerance."""
    from hr1d import smiles as S
    with pytest.raises(ValueError, match="step"):
        S.prepare("CC", tmp_path, backend="g16", step=step, **LVL)
    assert not any(tmp_path.iterdir())
    with pytest.raises(ValueError, match="step"):
        S.ensure("CC", tmp_path, backend="psi4", compute=False, step=step, **LVL)


def test_a_nan_step_does_not_pass_as_the_step_of_a_stored_entry(tmp_path, monkeypatch):
    _no_backend(monkeypatch)
    S, d = _entry(tmp_path)
    assert _lookup(S, tmp_path)[0] is not None
    with pytest.raises(ValueError):
        _lookup(S, tmp_path, step=float("nan"))


def test_unsupported_energy_type_is_refused(tmp_path, monkeypatch):
    """Only SCF (HF, DFT) and MP2 energies are read.  A route with another
    correlated method is refused: the reader would return the wrong energy."""
    from hr1d.gaussian import parse_log
    S, d = _g16_entry(tmp_path)
    log = d / "ethane_optfreq.log"
    _put(log, [x.replace("B3LYP/CBSB7", "CCSD(T)/CBSB7") for x in _lines(log)])
    with pytest.raises(ValueError, match="energy"):
        parse_log(log)


@needs_logs
def test_real_gaussian_log_with_one_final_energy_line_removed(tmp_path, monkeypatch):
    """The reviewer's case on the real log: only the final SCF line of the fourth
    point removed (line 11291 of C_scan1.log)."""
    _no_backend(monkeypatch)
    from hr1d import smiles as S
    src = ROOT / "data" / "g16" / "C"
    d = tmp_path / "C"
    shutil.copytree(src, d, ignore=shutil.ignore_patterns("*.chk"))
    sp, msgs = S.collect(d)
    assert sp is not None and (d / "species.json").read_bytes() == (src / "species.json").read_bytes()
    f = d / "C_scan1.log"
    lines = f.read_bytes().splitlines(keepends=True)
    assert b"SCF Done" in lines[11290]
    f.write_bytes(b"".join(lines[:11290] + lines[11291:]))
    (d / "species.json").unlink()
    (d / S.PROVENANCE).unlink()
    _refused(S, d, "energy")


# ================================================================ mode assignment
def _tied_modes(d, freqs3=(300.0, 300.0, 494.0), tilt=0.0):
    """Normal modes for the entry in <d> in which three orthonormal modes share the
    torsion of rotor 1: squared overlaps 1/3 + tilt, 1/3 + tilt and 1/3 - 2 tilt, at
    the frequencies given; translations and rotations are projected out.  With a
    tilt far inside the tie tolerance the first two are preferred by an amount that
    does not count, which is what makes the earlier test for a second optimum find
    only the other copy (with exactly equal overlaps, which of the three an
    assignment routine returns is decided by rounding)."""
    from hr1d.assign import torsion_vector
    from hr1d.inertia import find_top, masses_of
    meta, fr = _read(d / "meta.json"), _read(d / "psi4_freq.json")
    sym, xyz = meta["symbols"], np.array(fr["coords"], float)
    w = np.sqrt(np.repeat(masses_of(sym), 3))
    _, b, c, _ = [k - 1 for k in meta["rotors"][0]["dihedral"]]
    v = torsion_vector(sym, xyz, b, c, find_top((sym, xyz), c, b))
    m = masses_of(sym)
    com = (m[:, None] * xyz).sum(0) / m.sum()
    rigid = []
    for a in range(3):
        t = np.zeros_like(xyz); t[:, a] = 1
        rigid.append(t.ravel() * w)
        e = np.zeros(3); e[a] = 1
        rigid.append(np.cross(e, xyz - com).ravel() * w)
    q, _ = np.linalg.qr(np.array([v, *rigid, *np.eye(len(v))]).T)
    B = q[:, [0, *range(7, len(v))]].T
    B[0] *= np.sign(B[0] @ v)
    # an orthogonal 3x3 matrix whose first column is the square roots of the overlaps
    a = 1 / 3 + tilt
    c = np.sqrt([a, a, 1 - 2 * a])
    R, _ = np.linalg.qr(np.array([c, [1.0, -1, 0], [1, 1, -2]]).T)
    R *= np.sign(R[0, 0])
    B[:3] = R @ B[:3]
    ov = (B @ v) ** 2
    assert np.allclose(ov[:3], [a, a, 1 - 2 * a], atol=1e-13) and np.abs(ov[3:]).max() < 1e-20
    assert np.abs(B @ np.array(rigid).T).max() < 1e-12 and np.allclose(B @ B.T, np.eye(len(B)))
    f = list(fr["frequencies"])
    f[:3] = list(freqs3)
    fr.update(frequencies=f, modes=(B / w).tolist())
    (d / "psi4_freq.json").write_text(json.dumps(fr))
    _rebind(d)


def test_duplicate_frequency_does_not_hide_an_equally_good_different_one(tmp_path, monkeypatch):
    """The reviewer's case: squared overlaps of 1/3 at 300, 300 and 494 cm-1.  The
    two copies of 300 are interchangeable, 494 is not, and the earlier test for a
    second optimum found only the other copy of 300."""
    _no_backend(monkeypatch)
    from hr1d.assign import OVERLAP_TIE_TOL
    tilt = OVERLAP_TIE_TOL / 5                 # the overlaps differ by 3/5 of the tolerance
    for t in (tilt, 0.0, -tilt):
        S, d = _entry(tmp_path / f"t{t:+.0e}")
        _tied_modes(d, tilt=t)
        sp, msgs = S.collect(d)
        assert sp is None and any("equally" in m for m in msgs), (t, msgs)
    sp, msgs = S.collect(d, strict=False)
    assert sp is not None and sp["rotors"] == [] and _prov(d)["status"] == "partial"
    # outside the tolerance the larger overlap decides, and the entry is verified
    S, d = _entry(tmp_path / "clear")
    _tied_modes(d, tilt=OVERLAP_TIE_TOL)       # 300 ahead of 494 by three tolerances
    sp, msgs = S.collect(d)
    assert sp is not None and sp["rotors"][0]["frequency"] == 300.0 and _prov(d)["status"] == "verified"
    seen = {}
    for mode in (1, 3):
        S2, d2 = _entry(tmp_path / f"m{mode}")
        meta = _read(d2 / "meta.json")
        meta["rotors"][0]["mode"] = mode
        (d2 / "meta.json").write_text(json.dumps(meta))
        _tied_modes(d2, tilt=tilt)
        assert S2.collect(d2)[0] is None                          # by hand: needs consent
        sp, msgs = S2.collect(d2, accept_unverified=True)
        assert sp is not None and _prov(d2)["status"] == "unverified", msgs
        seen[mode] = sp["rotors"][0]["frequency"]
    assert seen == {1: 300.0, 3: 494.0}


def test_interchangeable_copies_alone_are_not_an_ambiguity(tmp_path, monkeypatch):
    """Positive control: three modes of one frequency share the torsion equally.
    Whichever is removed, the same oscillator goes: verified."""
    _no_backend(monkeypatch)
    S, d = _entry(tmp_path)
    _tied_modes(d, (300.0, 300.0, 300.0))
    sp, msgs = S.collect(d)
    assert sp is not None and _prov(d)["status"] == "verified", msgs
    assert sp["rotors"][0]["frequency"] == 300.0


def _reference(ov, fr, forced, tol):
    """Exhaustive reference: the multisets of frequencies removed by every assignment
    whose summed overlap is within ``tol`` of the best one."""
    n, m = ov.shape
    best, sets = -np.inf, []
    for cols in itertools.permutations(range(m), n):
        if any(cols[i] != k for i, k in forced.items()):
            continue
        c = sum(ov[i, k] for i, k in enumerate(cols))
        sets.append((c, tuple(sorted(round(float(fr[k]), 2) for k in cols))))
        best = max(best, c)
    return best, {s for c, s in sets if c >= best - tol}


def test_ambiguity_decision_agrees_with_an_exhaustive_reference():
    """The decision "do equally good assignments remove different multisets of
    frequencies" compared with enumeration, for duplicate and distinct frequencies,
    several rotors, forced choices, and rows and columns in other orders."""
    from hr1d.assign import OVERLAP_TIE_TOL, choose_modes
    rng = np.random.default_rng(20261227)        # rng-ok: random small test matrices for an exhaustive comparison; not data
    levels = np.array([0.0, 0.1, 0.25, 1 / 3, 0.5])
    n_open = n_cases = 0
    for case in range(400):
        n = int(rng.integers(1, 4))                          # rng-ok: test matrix size
        m = int(rng.integers(n, 7))                          # rng-ok: test matrix size
        ov = levels[rng.integers(0, len(levels), (n, m))]    # rng-ok: overlaps drawn from a few levels so that ties occur
        fr = rng.choice([300.0, 300.0, 494.0, 512.5, 801.0], m)   # rng-ok: frequencies with duplicates
        forced = {}
        if n > 1 and case % 3 == 0:
            forced = {0: int(rng.integers(0, m))}            # rng-ok: a forced choice
        best, sets = _reference(ov, fr, forced, OVERLAP_TIE_TOL)
        cols, cost, open_ = choose_modes(ov, fr, forced)
        assert cost == pytest.approx(best, abs=1e-12)
        assert tuple(sorted(round(float(fr[k]), 2) for k in cols)) in sets
        assert open_ == (len(sets) > 1), (case, ov, fr, forced, sets)
        # the decision does not depend on the order of rotors or modes
        pr, pc = rng.permutation(n), rng.permutation(m)      # rng-ok: permutation for an invariance check
        f2 = {int(np.where(pr == i)[0][0]): int(np.where(pc == k)[0][0]) for i, k in forced.items()}
        assert choose_modes(ov[pr][:, pc], fr[pc], f2)[2] == open_
        n_cases += 1
        n_open += open_
    assert 40 < n_open < n_cases - 40                        # both verdicts are exercised


def test_ambiguity_tolerance_is_applied_on_both_sides():
    from hr1d.assign import OVERLAP_TIE_TOL, choose_modes
    fr = np.array([300.0, 494.0])
    for gap, want in ((0.5 * OVERLAP_TIE_TOL, True), (2.0 * OVERLAP_TIE_TOL, False), (0.0, True)):
        ov = np.array([[0.5, 0.5 - gap]])
        assert choose_modes(ov, fr, {})[2] is want, gap
    # a forced choice settles an open assignment; one that costs overlap is seen in the cost
    ov = np.array([[1 / 3, 1 / 3, 1 / 3]])
    f3 = np.array([300.0, 300.0, 494.0])
    assert choose_modes(ov, f3, {})[2] is True
    assert choose_modes(ov, f3, {0: 2})[2] is False and choose_modes(ov, f3, {0: 2})[0][0] == 2


def test_ambiguity_decision_stays_cheap_for_many_degenerate_modes():
    """Cost: one assignment problem per frequency group in use, not an enumeration."""
    import time
    from hr1d.assign import choose_modes
    n, m = 12, 90
    ov = np.full((n, m), 1.0 / m)
    fr = np.array([100.0 + (k % 3) for k in range(m)])
    t = time.perf_counter()
    assert choose_modes(ov, fr, {})[2] is True
    assert time.perf_counter() - t < 5.0


def test_additive_rotor_is_still_available_in_python():
    """Kept on purpose: a Rotor without frequency or mode is added to the oscillators."""
    th = np.arange(0.0, 361.0, 30.0)
    v = 1.5 * (1 - np.cos(3 * np.radians(th)))
    sp = Species(label="x", symbols=["C", "C", "H", "H", "H", "H", "H", "H"],
                 coords=_ETHANE, frequencies=[300.0, 800.0], rotors=[Rotor(axis=(1, 2), sigma=3, scan=(th, v))])
    assert sp._replaced == [None] and sp.thermo(300.0)["S"] > 0


_ETHANE = [[0.0, 0.0, 0.765], [0.0, 0.0, -0.765], [1.02, 0.0, 1.16], [-0.51, 0.883, 1.16],
           [-0.51, -0.883, 1.16], [-1.02, 0.0, -1.16], [0.51, -0.883, -1.16], [0.51, 0.883, -1.16]]


# ================================================================ library: lookup and collection
def _fresh(S, d, tmp, **kw):
    """A fresh collection from the same records in another directory."""
    f = tmp / ("fresh_" + d.name)
    if f.exists():
        shutil.rmtree(f)
    shutil.copytree(d, f, ignore=shutil.ignore_patterns("species*.json"))
    try:
        sp, msgs = S.collect(f, **kw)
    except ValueError as e:
        return "raise", str(e), None
    text = (f / "species.json").read_text() if sp is not None else None
    prov = _read(f / S.PROVENANCE) if sp is not None else None
    return text, msgs, prov


def test_rotating_group_given_in_metadata_is_refused(tmp_path, monkeypatch):
    """The reviewer's stale-top case.  The library finds the rotating group from the
    connectivity; a "top" in meta.json is not a supported field.  Before, a cached
    lookup ignored it (I = 1.5862) and a fresh collection used it (I = 0.7715), both
    marked verified."""
    _no_backend(monkeypatch)
    S, d = _entry(tmp_path)
    assert _lookup(S, tmp_path)[0] is not None
    inertia = _read(d / "species.json")["rotors"][0]["inertia"]
    meta = _read(d / "meta.json")
    meta["rotors"][0]["top"] = [2, 6]
    (d / "meta.json").write_text(json.dumps(meta))
    p, msgs = _lookup(S, tmp_path, allow_partial=True, accept_unverified=True)
    assert p is None and any("top" in m for m in msgs), msgs
    text, msgs2, _ = _fresh(S, d, tmp_path)
    assert text is None and any("top" in m for m in msgs2)
    assert _read(d / "species.json")["rotors"][0]["inertia"] == inertia      # nothing rewritten


def _explicit_entry(tmp_path):
    S, d = _entry(tmp_path)
    meta = _read(d / "meta.json")
    meta["rotors"][0]["mode"] = 1
    (d / "meta.json").write_text(json.dumps(meta))
    fr = _read(d / "psi4_freq.json")
    fr.pop("modes")
    (d / "psi4_freq.json").write_text(json.dumps(fr))
    _rebind(d)
    return S, d


def test_record_relabelled_as_verified_does_not_remove_the_need_for_consent(tmp_path, monkeypatch):
    """The reviewer's record-only damage: status set to verified and the reasons
    emptied, in an entry whose mode is given by hand without normal modes.  The
    source records still show it; a lookup re-derives the verdict from them."""
    _no_backend(monkeypatch)
    S, d = _explicit_entry(tmp_path)
    assert _lookup(S, tmp_path, accept_unverified=True)[0] is not None
    prov = _prov(d)
    assert prov["status"] == "unverified"
    _edit(d / S.PROVENANCE, status="verified", unverified=[])
    with pytest.raises(ValueError, match="by hand"):
        _lookup(S, tmp_path)
    p, msgs = _lookup(S, tmp_path, accept_unverified=True)
    assert p is not None and _prov(d)["status"] == "unverified"
    assert any("by hand" in m for m in msgs)


def test_removed_warning_comes_back_on_lookup(tmp_path, monkeypatch):
    """The reviewer's second record-only case: the saved lower-conformer warning
    deleted from the record.  With the sources present it is derived again."""
    _no_backend(monkeypatch)
    S, d = _entry(tmp_path)
    e = _read(d / "psi4_scan1.json")["energy_hartree"]
    e[4] -= 0.005
    _edit(d / "psi4_scan1.json", energy_hartree=e)
    first = _lookup(S, tmp_path)[1]
    assert any("BELOW" in m for m in first)
    _edit(d / S.PROVENANCE, warnings=[])
    again = _lookup(S, tmp_path)[1]
    assert any("BELOW" in m and "3.14" in m for m in again), again     # 0.005 hartree
    assert any("BELOW" in m for m in _prov(d)["warnings"])


CASES = ["psi4 verified", "g16 verified", "two rotors", "lower conformer", "partial", "legacy", "by hand"]


def _case(tag, tmp):
    """(S, directory, smiles, backend, options a user must pass)"""
    if tag == "psi4 verified":
        S, d = _entry(tmp); return S, d, "CC", "psi4", {}
    if tag == "g16 verified":
        S, d = _entry(tmp, backend="g16"); return S, d, "CC", "g16", {}
    if tag == "two rotors":
        S, d = _entry(tmp, smiles="CCC", name="propane"); return S, d, "CCC", "psi4", {}
    if tag == "lower conformer":
        S, d = _entry(tmp)
        e = _read(d / "psi4_scan1.json")["energy_hartree"]; e[4] -= 0.005
        _edit(d / "psi4_scan1.json", energy_hartree=e)
        return S, d, "CC", "psi4", {}
    if tag == "partial":
        S, d = _entry(tmp, smiles="CCC", name="propane")
        (d / "psi4_scan2.json").unlink()
        return S, d, "CCC", "psi4", dict(allow_partial=True)
    if tag == "legacy":
        S, d = _entry(tmp, legacy=True); return S, d, "CC", "psi4", dict(accept_unverified=True)
    S, d = _explicit_entry(tmp)
    return S, d, "CC", "psi4", dict(accept_unverified=True)


@pytest.mark.parametrize("tag", CASES)
def test_cached_lookup_equals_fresh_collection(tmp_path, monkeypatch, tag):
    """Rule: from the same available records a cached lookup and a fresh collection
    give the same species, mode choices, scale factors, warnings, status and reasons,
    and need the same permissions.  A cache hit writes nothing."""
    _no_backend(monkeypatch)
    S, d, smi, backend, need = _case(tag, tmp_path / "lib")
    ckw = dict(strict=not need.get("allow_partial", False),
               accept_unverified=need.get("accept_unverified", False))
    # without the permission: both refuse
    if need:
        with pytest.raises(ValueError):
            p, msgs = _lookup(S, tmp_path / "lib", smi, backend)
            if p is None:
                raise ValueError("not available")
        assert _fresh(S, d, tmp_path)[0] in (None, "raise")
    p, first = _lookup(S, tmp_path / "lib", smi, backend, **need)
    assert p is not None
    writes = []
    real = Path.write_text

    def spy(self, *a, **k):
        writes.append(self.name)
        return real(self, *a, **k)
    monkeypatch.setattr(Path, "write_text", spy)
    p, cached = _lookup(S, tmp_path / "lib", smi, backend, **need)
    monkeypatch.setattr(Path, "write_text", real)
    assert p is not None and writes == [], writes                     # a cache hit
    text, fresh, prov = _fresh(S, d, tmp_path, **ckw)
    assert text == (d / "species.json").read_text()
    mine = _prov(d)
    for key in ("status", "identity", "scale_request", "scale", "rotors_harmonic", "harmonic_reasons",
                "unverified", "warnings", "sources", "species_sha256"):
        assert mine[key] == prov[key], key
    name = lambda ms: sorted(m.replace("fresh_" + d.name, d.name) for m in ms)       # noqa: E731
    assert name(cached) == name(fresh), (cached, fresh)
    # without the permission the cached species is refused as well
    if need:
        with pytest.raises(ValueError):
            _lookup(S, tmp_path / "lib", smi, backend)


def test_a_changed_label_or_sigma_in_metadata_is_not_served_from_the_cache(tmp_path, monkeypatch):
    """Every metadata field that reaches the species is part of what a lookup compares."""
    _no_backend(monkeypatch)
    S, d = _entry(tmp_path)
    assert _lookup(S, tmp_path)[0] is not None
    meta = _read(d / "meta.json")
    meta["rotors"][0]["label"] = "renamed"
    (d / "meta.json").write_text(json.dumps(meta))
    p, msgs = _lookup(S, tmp_path)
    assert p is not None and _read(p)["rotors"][0]["label"] == "renamed"
    assert any("rebuilt" in m for m in msgs)


def test_unknown_metadata_field_of_a_rotor_is_refused(tmp_path, monkeypatch):
    _no_backend(monkeypatch)
    S, d = _entry(tmp_path)
    meta = _read(d / "meta.json")
    meta["rotors"][0]["inertia"] = 9.9
    (d / "meta.json").write_text(json.dumps(meta))
    _refused(S, d, "inertia")


@pytest.mark.parametrize("scale", ["atuo", "", None, True, "B3LYP-CBSB7"])
def test_unknown_scale_request_is_refused(tmp_path, monkeypatch, scale):
    """Before, a misspelt scale request silently meant "no scaling"."""
    _no_backend(monkeypatch)
    S, d = _entry(tmp_path)
    with pytest.raises(ValueError, match="scale"):
        S.collect(d, scale=scale)
    with pytest.raises(ValueError, match="scale"):
        _lookup(S, tmp_path, scale=scale)
    assert not (d / "species.json").exists()


def test_source_free_and_partly_available_records(tmp_path, monkeypatch):
    """With all sources gone the species stands on its record, and the message says
    what was not derived again.  With some gone, those present are still compared."""
    _no_backend(monkeypatch)
    S, d = _entry(tmp_path / "a", smiles="CCC", name="propane")
    assert _lookup(S, tmp_path / "a", "CCC")[0] is not None
    (d / "psi4_scan2.json").unlink()                                   # one source gone
    p, msgs = _lookup(S, tmp_path / "a", "CCC")
    assert p is not None and any("not present" in m and "build record" in m for m in msgs), msgs
    e = _read(d / "psi4_scan1.json")
    e["energy_hartree"][3] += 1e-4                                     # a present one changed
    (d / "psi4_scan1.json").write_text(json.dumps(e))
    with pytest.raises(ValueError):
        p, msgs = _lookup(S, tmp_path / "a", "CCC")
        if p is None:
            raise ValueError("not available")
    S, d = _entry(tmp_path / "b")
    assert _lookup(S, tmp_path / "b")[0] is not None
    for q in list(d.glob("psi4_*.json")):
        q.unlink()
    p, msgs = _lookup(S, tmp_path / "b")
    assert p is not None and any("not present" in m for m in msgs)


# ================================================================ types and completeness
@pytest.mark.parametrize("tag", ["text coordinate", "text frequency", "Boolean energy",
                                 "text scan energy", "text scan coordinate", "text in meta coordinates"])
def test_numbers_in_records_must_be_numbers_before_any_conversion(tmp_path, monkeypatch, tag):
    """Rule: a value is checked as written in the record.  float("1.5") and
    float(True) succeed, so a check after conversion lets text and Booleans through."""
    _no_backend(monkeypatch)
    S, d = _entry(tmp_path)
    fr, sc, meta = _read(d / "psi4_freq.json"), _read(d / "psi4_scan1.json"), _read(d / "meta.json")
    if tag == "text coordinate":
        fr["coords"][0][0] = str(fr["coords"][0][0])
    elif tag == "text frequency":
        fr["frequencies"][2] = str(fr["frequencies"][2])
    elif tag == "Boolean energy":
        fr["energy_hartree"] = True
    elif tag == "text scan energy":
        sc["energy_hartree"][2] = str(sc["energy_hartree"][2])
    elif tag == "text scan coordinate":
        sc["coords"][2][5][1] = str(sc["coords"][2][5][1])
    else:
        meta["coords"][0][0] = str(meta["coords"][0][0])
    (d / "psi4_freq.json").write_text(json.dumps(fr))
    sc["freq_sha256"] = _sha(d / "psi4_freq.json")
    if tag == "text coordinate":
        sc["coords"][0] = fr["coords"]
    (d / "psi4_scan1.json").write_text(json.dumps(sc))
    (d / "meta.json").write_text(json.dumps(meta))
    _refused(S, d)


def test_true_is_not_the_coordinate_one(tmp_path):
    """A Boolean in place of a coordinate whose value is 1: after conversion the two
    cannot be told apart, so only a check before the conversion sees it."""
    from hr1d import smiles as S
    from hr1d.assign import build_species
    from hr1d.inertia import rotate_top
    x = [[1.0, 1.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 1.5], [1.0, 0.0, 2.0]]
    theta = [30.0 * k for k in range(13)]
    g = [rotate_top(x, (1, 2), [3], t).tolist() for t in theta]
    assert S._psi4_angle_problems("scan", g, theta, [1, 2, 3, 4], x) == []          # positive control
    g[5][0][0] = True
    assert S._psi4_angle_problems("scan", g, theta, [1, 2, 3, 4], x)
    freq = dict(symbols=["H", "O", "O", "H"], coords=x, frequencies=[400.0, 900.0, 1300.0, 1400.0, 3600.0, 3700.0],
                modes=None, mult=1, energy_hartree=-151.0)
    assert build_species(freq)["coords"][0] == [1.0, 1.0, 0.0]                      # positive control
    for bad in (True, "1.0"):
        y = [list(r) for r in x]
        y[0][0] = bad
        with pytest.raises(ValueError, match="coordinates"):
            build_species({**freq, "coords": y})
        with pytest.raises(ValueError, match="coordinates"):
            Species(symbols=freq["symbols"], coords=y, frequencies=freq["frequencies"])
    with pytest.raises(ValueError, match="frequencies"):
        build_species({**freq, "frequencies": [True] + freq["frequencies"][1:]})


@pytest.mark.parametrize("value", [2.9, 2.0, True, "2", 0, -1, float("nan")])
def test_external_symmetry_number_must_be_a_whole_number(tmp_path, monkeypatch, value):
    """The reviewer's case: 2.9 in a record gave a warning naming 2.9 and a species
    with 2 (S changed by 2.18 cal/mol/K), marked verified."""
    _no_backend(monkeypatch)
    from hr1d.assign import build_species
    S, d = _entry(tmp_path)
    fr = _read(d / "psi4_freq.json")
    with pytest.raises(ValueError, match="symmetry"):
        build_species({**fr, "mult": 1}, [], sigma_ext=value)
    fr["sigma_ext"] = value
    (d / "psi4_freq.json").write_text(json.dumps(fr))
    _rebind(d)
    _refused(S, d, "symmetry")


def test_incomplete_vibrational_record_is_refused(tmp_path, monkeypatch):
    """The reviewer's case: one frequency and its one mode kept out of 18.  A
    library entry needs the complete set, 3N - 6 (3N - 5 for a linear molecule,
    none for an atom)."""
    _no_backend(monkeypatch)
    S, d = _entry(tmp_path)
    fr = _read(d / "psi4_freq.json")
    fr["frequencies"], fr["modes"] = fr["frequencies"][:1], fr["modes"][:1]
    (d / "psi4_freq.json").write_text(json.dumps(fr))
    _rebind(d)
    _refused(S, d, "frequencies")


def _bare(S, tmp, smiles, name, coords, freqs):
    """A Psi4 entry without rotors, with the frequencies given."""
    d = S.prepare(smiles, tmp, name=name, backend="psi4", **LVL)
    meta = _read(d / "meta.json")
    assert meta["rotors"] == [] and len(meta["symbols"]) == len(coords)
    n = 3 * len(coords)
    modes = np.eye(n)[:len(freqs)].tolist()
    (d / "psi4_freq.json").write_text(json.dumps({
        "symbols": meta["symbols"], "coords": coords, "energy_hartree": -1.0, "frequencies": freqs,
        "modes": modes, "mult": meta["mult"], "program": "stub", "method": meta["method"],
        "basis": meta["basis"], "charge": meta["charge"]}))
    return d


def test_atoms_and_linear_molecules_have_their_own_counts(tmp_path, monkeypatch):
    """Legitimate input the completeness rule must not turn away: an atom (no
    vibrations), a diatomic (1) and a linear triatomic (3N - 5 = 4)."""
    _no_backend(monkeypatch)
    from hr1d import smiles as S
    for smiles, name, coords, freqs in (
            ("[He]", "he", [[0.0, 0.0, 0.0]], []),
            ("[H][H]", "h2", [[0.0, 0.0, 0.0], [0.0, 0.0, 0.74]], [4400.0]),
            # (atom order of the SMILES: O, C, O.  Until round 8 the carbon was written at
            # an end, which is C-O-O; the comparison of structure and SMILES refused it)
            ("O=C=O", "co2", [[0.0, 0.0, -1.16], [0.0, 0.0, 0.0], [0.0, 0.0, 1.16]], [667.0, 667.0, 1333.0, 2349.0])):
        d = _bare(S, tmp_path, smiles, name, coords, freqs)
        sp, msgs = S.collect(d)
        assert sp is not None and _prov(d)["status"] == "verified", (name, msgs)
    d = _bare(S, tmp_path / "x", "O=C=O", "co2", [[0.0, 0.0, -1.16], [0.0, 0.0, 0.0], [0.0, 0.0, 1.16]],
              [667.0, 1333.0, 2349.0])                       # 3N - 6 for a linear molecule: one is missing
    sp, msgs = S.collect(d)
    assert sp is None and any("normal vibrations" in m for m in msgs), msgs
    d = _bare(S, tmp_path / "y", "O=C=O", "co2", [[0.0, 0.0, 0.0], [0.0, 0.0, 1.16], [0.0, 0.0, -1.16]],
              [667.0, 667.0, 1333.0, 2349.0])                # C-O-O: not the molecule named
    sp, msgs = S.collect(d)
    assert sp is None and any("not the molecule" in m for m in msgs), msgs


@pytest.mark.parametrize("value", [True, False, "5.0", float("nan"), 0.0, -1.0])
def test_reduced_moment_of_a_rotor_must_be_a_positive_number(value):
    """The reviewer's case: Rotor(inertia=True) was computed as 1 amu A^2."""
    th = np.arange(0.0, 361.0, 30.0)
    r = Rotor(axis=(1, 2), sigma=3, scan=(th, 1.5 * (1 - np.cos(3 * np.radians(th)))), inertia=value)
    with pytest.raises(ValueError, match="inertia"):
        r.prepare(["C", "C", "H", "H", "H", "H", "H", "H"], _ETHANE).thermo(300.0)


# ================================================================ harmonic oscillator
getcontext().prec = 420          # 1 - e^-x needs some 325 digits at x = 745, and at x = 1e-312


def _exact(x):
    """S/R, Cv/R, E_thermal/kT (no zero-point energy) and ln q (no zero-point energy)
    of a harmonic oscillator, with 420-digit decimal arithmetic."""
    x = Decimal(x)
    e = (-x).exp()
    one = Decimal(1)
    return ((x * e / (one - e)) - (one - e).ln(), x * x * e / (one - e) ** 2, x * e / (one - e), -(one - e).ln())


@pytest.mark.parametrize("x", ["1e-312", "1e-300", "1e-17", "1e-8", "0.01", "0.5", "0.6931", "0.6932", "1", "30",
                               "299.9", "300.1", "600", "699.9", "700.1", "709", "710", "730", "745", "746"])
def test_harmonic_oscillator_against_high_precision_arithmetic(x):
    """S, Cv, thermal E and ln q against decimal arithmetic, with kT = 1 cm-1, down to
    the smallest numbers a float can hold: where the exact value is representable the
    function returns it to rounding, and a subnormal result is right to its own
    coarser spacing."""
    from hr1d.thermo import harmonic_oscillator
    T = 1.0 / KB_CM
    kT = KB_CM * T                       # the float the function forms; 1 to rounding
    # the reference is evaluated at the x the function works with, frequency / kT as
    # a float, so that it tests the formulas and not the rounding of that quotient
    s, c, e, lnq = _exact(Decimal(float(x) / kT))
    e = e * Decimal(kT)
    h = harmonic_oscillator(float(x), T, include_zpe=False)

    def close(got, want, unit):
        want = float(Decimal(unit) * want)
        assert np.isfinite(got)
        assert got == pytest.approx(want, rel=5e-13, abs=5e-324 * 4), (x, got, want)

    close(h.S, s, R_CAL)
    close(h.Cv, c, R_CAL)
    close(h.E, e, 1.0 / KCAL_TO_CM)
    close(h.lnq, lnq, 1.0)


@pytest.mark.parametrize("x", [800.0, 1e4, 1e155, 1e300])
def test_harmonic_oscillator_beyond_representability_returns_the_limit(x):
    """Where the exact value is below the smallest float the limit 0 is returned, and
    nothing is NaN or infinite (Cv was NaN at x = 1e155)."""
    from hr1d.thermo import harmonic_oscillator
    for zpe in (False, True):
        h = harmonic_oscillator(x, 1.0 / KB_CM, include_zpe=zpe)
        assert h.S == 0.0 and h.Cv == 0.0
        assert all(np.isfinite(v) for v in (h.S, h.Cv, h.E, h.lnq)), (x, zpe, h)
    assert harmonic_oscillator(x, 1.0 / KB_CM, include_zpe=False).E == 0.0


def test_harmonic_oscillator_ln_q_where_q_itself_cannot_be_held():
    from hr1d.thermo import harmonic_oscillator
    T = 1.0 / KB_CM
    h = harmonic_oscillator(1e-312, T)
    assert h.lnq == pytest.approx(718.40655, abs=1e-5)                 # q = 1/x overflows
    h = harmonic_oscillator(50.0, T, include_zpe=False)                # q rounds to 1
    assert h.lnq == pytest.approx(float(_exact("50")[3]), rel=1e-12) and h.lnq > 0


# ================================================================ commands
def test_smiles_run_does_not_start_psi4_in_a_gaussian_entry(tmp_path, monkeypatch, capsys):
    """Rule: `hr1d smiles run` belongs to Psi4 entries.  In a Gaussian entry it would
    write Psi4 records beside the Gaussian inputs."""
    import hr1d.psi4_backend as B
    from hr1d import smiles as S
    from hr1d.cli import main
    d = S.prepare("CC", tmp_path, backend="g16", **LVL)
    called = []
    monkeypatch.setattr(B, "run", lambda *a, **k: called.append(a))
    with pytest.raises(SystemExit) as e:
        main(["smiles", "run", str(d)])
    assert e.value.code not in (0, None) and called == []
    assert not list(d.glob("psi4_*"))


def test_backend_refuses_a_gaussian_entry_itself(tmp_path, monkeypatch):
    import hr1d.psi4_backend as B
    from hr1d import smiles as S
    d = S.prepare("CC", tmp_path, backend="g16", **LVL)
    monkeypatch.setitem(sys.modules, "psi4", type(sys)("psi4"))
    with pytest.raises(ValueError, match="Gaussian"):
        B.run(d)


def test_rxn_says_what_it_will_do_before_it_starts_a_calculation(tmp_path, monkeypatch, capsys):
    """Rule: the effective settings, the rotors and whether a calculation starts are
    shown before a backend is called."""
    import hr1d.psi4_backend as B
    from hr1d.cli import main
    seen = {}

    def run(d, **k):
        seen["out"] = capsys.readouterr()
        raise RuntimeError("stop here")
    monkeypatch.setattr(B, "run", run)
    with pytest.raises(RuntimeError):
        main(["rxn", "CC>>C=C.[H][H]", "--backend", "psi4", "--basis", "6-31G(d)", "--lib", str(tmp_path)])
    text = seen["out"].out + seen["out"].err
    for word in ("psi4", "B3LYP", "6-31G(d)", "30", "no frequency scaling", "C1-C2", "will start"):
        assert word in text, (word, text)


def test_psi4_interruption_and_resume(tmp_path, monkeypatch):
    """A run stopped in the second scan leaves the frequency record and the first
    scan.  Repeating the lookup starts nothing and says how to resume; `smiles run`
    computes only what is missing."""
    import hr1d.psi4_backend as B
    from hr1d import smiles as S
    d = S.prepare("CCC", tmp_path, name="propane", backend="psi4", **LVL)
    S2, d0 = _entry(tmp_path / "donor", smiles="CCC", name="propane")
    shutil.copy(d0 / "psi4_freq.json", d / "psi4_freq.json")
    fake = type(sys)("psi4")
    fake.__version__ = "stub"
    monkeypatch.setitem(sys.modules, "psi4", fake)
    monkeypatch.setattr(B, "_setup", lambda *a, **k: None)
    e0 = _read(d / "psi4_freq.json")["energy_hartree"]
    calls = []

    def optimize(psi4, meta, coords, frozen_dihedral=None):
        calls.append(tuple(frozen_dihedral))
        if len(calls) == 17:
            raise KeyboardInterrupt
        return e0 + 1e-4 * (len(calls) % 3 == 1), np.array(coords, float)
    monkeypatch.setattr(B, "_optimize", optimize)
    with pytest.raises(KeyboardInterrupt):
        B.run(d, log=lambda *a: None)
    assert (d / "psi4_scan1.json").exists() and not (d / "psi4_scan2.json").exists()
    real_run = B.run
    monkeypatch.setattr(B, "run", lambda *a, **k: (_ for _ in ()).throw(AssertionError("started")))
    p, msgs = S.ensure("CCC", tmp_path, backend="psi4", **LVL)
    assert p is None and any("smiles run" in m for m in msgs), msgs
    monkeypatch.setattr(B, "run", real_run)
    calls.clear()
    monkeypatch.setattr(B, "_optimize", lambda psi4, meta, coords, frozen_dihedral=None:
                        (calls.append(1), (e0, np.array(coords, float)))[1])
    B.run(d, log=lambda *a: None)
    assert len(calls) == 12                                            # the second scan only
    p, msgs = S.ensure("CCC", tmp_path, backend="psi4", compute=False, **LVL)
    assert p is not None and _prov(d)["status"] == "verified"


def test_status_is_shown_as_record_checks_passed(tmp_path, monkeypatch, capsys):
    """What a user sees for the machine token "verified" is "record checks passed",
    with what was checked."""
    _no_backend(monkeypatch)
    from hr1d.cli import main
    S, d = _entry(tmp_path)
    main(["smiles", "collect", str(d)])
    out = capsys.readouterr()
    assert "record checks passed" in (out.out + out.err)
    assert _prov(d)["status"] == "verified"                            # the token is kept
