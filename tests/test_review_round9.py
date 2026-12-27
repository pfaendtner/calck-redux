"""Regression tests for the findings of the eighth round of the independent review
(audit/response_round8.md).  Each test names the rule it protects.

The main finding: a Gaussian log may hold several jobs, and the reader took the
energy and the normal modes from the frequency job but the coordinates, the charge
and multiplicity and the rotational symmetry number from other jobs of the file.
The rule now: one job of the file is selected (the last one that printed
frequencies; without frequencies, the last one that printed a geometry or an
energy), and every part of the record is read inside that job.

All electronic-structure records used here are SYNTHETIC (made-up numbers in the
layout of Gaussian output), except in the tests that need the local Gaussian logs
and are skipped without them.  No test starts a calculation.

Changed in the ninth round (audit/response_round9.md, Sect. 5): the reader no longer
selects a job in a file with several calculations; it reads one job, or the pair
Gaussian writes for "Opt Freq", and refuses the rest.  The tests below that fed two
runs appended to one file now feed that pair (fq(): the frequency job as the
continuation of the optimisation), with their assertions unchanged; the tests whose
subject was the selection among independent jobs now assert the refusal.  Each such
test says so in its docstring ("round 9").
"""
import copy
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pytest

from hr1d.species import Species

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tests"))

import fake_g16  # noqa: E402
from test_review_round5 import LVL, _entry, _no_backend, _sha  # noqa: E402
from test_review_round7 import _edit, _lines, _prov, _put, _read  # noqa: E402
from test_review_round8 import EVERY, _ask, _g16, _index, _never, _trap  # noqa: E402

pytest.importorskip("rdkit")

REAL = ROOT / "data" / "g16" / "C"
needs_logs = pytest.mark.skipif(not (REAL / "C_optfreq.log").exists(),
                                reason="Gaussian log files are not in the repository")

BAR = " " + "-" * 70
END = " Normal termination of Gaussian 16 at Tue Dec  1 14:00:00 2026."
ERR = " Error termination via Lnk1e in /g16/l502.exe at Tue Dec  1 14:00:00 2026."
CHAIN = "#P Geom=AllCheck Guess=TCheck SCRF=Check GenChk {} Freq"
#: S(300 K) of the reviewer's N2 example at 1.15 A (cal/mol/K), and at 1.10 A
S_115, S_110 = 46.0121910302, 45.8355215664
N2_KW = dict(method="HF", basis="STO-3G")


def _along(dist, axis=2):
    xyz = np.zeros((2, 3))
    xyz[0, axis], xyz[1, axis] = -dist / 2, dist / 2
    return xyz


def job(dist=1.10, tables=("Input", "Standard"), freq=False, charge=0, mult=1, sigma=2, e=-109.1,
        route=None, level="HF/STO-3G", first=True, state=True, end=END, label="RHF",
        basis_line="STO-3G (5D, 7F)", coords=None, extra=(), mp2=None, nfreq=1):
    """One job of a Gaussian log for N2, in the layout of Gaussian output.
    ``tables``: the orientation tables printed, in order; ``coords``: {kind: xyz} to
    print different frames.  SYNTHETIC."""
    out = [" Entering Gaussian System, Link 0=g16"] if first else \
          [" Link1:  Proceeding to internal job step number  2."]
    route = route or f"#P {level} " + ("Freq" if freq else "Opt")
    out += [BAR, " " + route, BAR]
    if state:
        out.append(f" Charge = {charge:2d} Multiplicity = {mult}")
    for kind in tables:
        xyz = (coords or {}).get(kind, _along(dist))
        out.append(fake_g16._orientation(["N", "N"], xyz, kind))
    if basis_line:
        out.append(" Standard basis: " + basis_line)
    if e is not None:
        out.append(f" SCF Done:  E({label}) =  {e:.9f}     A.U. after    7 cycles")
    if mp2 is not None:
        out.append(mp2)
    if freq:
        out += [" Harmonic frequencies (cm**-1), IR intensities (KM/Mole), Raman scattering",
                " activities (A**4/AMU), depolarization ratios for plane and unpolarized",
                " incident light, reduced masses (AMU), force constants (mDyne/A),",
                " and normal coordinates:"]
        for _ in range(nfreq):
            out += ["                      1", "                     SGG",
                    " Frequencies --   2350.0000", " Red. masses --     14.0031",
                    "  Atom  AN      X      Y      Z  ",
                    "     1   7     0.00   0.00   0.71", "     2   7     0.00   0.00  -0.71"]
        out += ["", " -------------------", " - Thermochemistry -", " -------------------",
                " Temperature   298.150 Kelvin.  Pressure   1.00000 Atm."]
        if sigma is not None:
            out.append(f" Rotational symmetry number {sigma:2d}.")
    out += list(extra)
    if end:
        out.append(end)
    return "\n".join(out) + "\n"


def fq(*a, level="HF/STO-3G", **kw):
    """The frequency job of the pair Gaussian writes for "Opt Freq": a job step that
    continues the optimisation (Geom=AllCheck).  SYNTHETIC."""
    kw = {"freq": True, "first": False, "route": CHAIN.format(level), **kw}
    return job(*a, level=level, **kw)


def _one_calc(text, tmp):
    """The file is refused as more than one calculation."""
    from hr1d.gaussian import parse_log
    p = Path(tmp) / "several.log"
    p.write_text(text)
    with pytest.raises(ValueError, match="one calculation per file"):
        parse_log(p)


def n2(tmp, text, **kw):
    """A Gaussian library entry for N2 (HF/STO-3G) holding this frequency log."""
    from hr1d import smiles as S
    d = S.prepare("N#N", tmp, name="nitrogen", backend="g16", **{**N2_KW, **kw})
    log = d / "nitrogen_optfreq.log"
    log.write_text(text)
    return S, d, log


def _s300(sp):
    return Species.from_dict(sp).thermo(300.0)["S"]


def _standalone(log, tmp, *more):
    """`hr1d g16 LOG`: (species, None) or (None, message)."""
    from hr1d.cli import main
    out = Path(tmp) / "standalone.json"
    if out.exists():
        out.unlink()
    try:
        main(["g16", str(log), "-o", str(out), *more])
    except SystemExit as e:
        assert e.code not in (0, None) and not out.exists()
        return None, str(e.code)
    return _read(out), None


def _dist(rec):
    x = np.asarray(rec["coords"], float)
    return float(np.linalg.norm(x[0] - x[1]))


OPT = dict(dist=1.10, e=-109.0)


# ================================================================ A: the geometry is that of the selected job
@pytest.mark.parametrize("first,second", [
    (("Standard",), ("Standard",)),
    (("Standard",), ("Input",)),                 # the reviewer's case: 1.10 A was read
    (("Input",), ("Input",)),
    (("Input",), ("Standard",)),
    (("Input", "Standard"), ("Input",)),
    (("Input", "Standard"), ("Input", "Standard")),
    (("Standard",), ("Z-Matrix",)),
    (("Z-Matrix", "Standard"), ("Z-Matrix", "Standard")),
    ((), ("Input", "Standard")),
])
def test_coordinates_are_those_of_the_frequency_job(tmp_path, monkeypatch, capsys, first, second):
    """Two normally terminated jobs at one level: 1.10 A, then the frequency job at
    1.15 A.  Whatever orientation tables the two jobs print, the structure is the one
    of the frequency job: reader, fresh collection, cached lookup and `hr1d g16`.
    (Round 9: the two jobs are the Opt+Freq pair; two runs appended are refused.)"""
    _no_backend(monkeypatch)
    from hr1d.gaussian import parse_log
    _one_calc(job(tables=first, **OPT) + job(1.15, tables=second, freq=True), tmp_path)
    text = job(tables=first, **OPT) + fq(1.15, tables=second)
    S, d, log = n2(tmp_path, text)
    rec = parse_log(log)
    assert abs(_dist(rec) - 1.15) < 1e-9
    assert (rec["charge"], rec["mult"], rec["energy_hartree"], rec["sigma_ext"]) == (0, 1, -109.1, 2)
    sp, msgs = S.collect(d)
    assert sp is not None, msgs
    assert _prov(d)["status"] == "verified"
    assert abs(_s300(sp) - S_115) < 1e-8
    h = _sha(d / "species.json")
    _index(tmp_path, **{"N#N": "nitrogen"})
    p, _ = S.ensure("N#N", tmp_path, backend="g16", **N2_KW)
    assert p == d / "species.json" and _sha(p) == h
    alone, why = _standalone(log, tmp_path)
    assert alone is not None, why
    assert abs(_s300(alone) - S_115) < 1e-8
    assert abs(_s300(sp) - S_110) > 0.1                 # and not the value of the earlier structure


def test_the_wrong_structure_gives_the_wrong_entropy():
    """The size of the error the mixed record made: 2 R ln(1.10/1.15)."""
    from hr1d.constants import R_CAL
    assert abs((S_110 - S_115) - 2 * R_CAL * np.log(1.10 / 1.15)) < 1e-8


@pytest.mark.parametrize("first", [("Standard",), ("Input", "Standard"), ()])
def test_frequency_job_without_a_geometry_is_refused(tmp_path, monkeypatch, first):
    """The reviewer's case: the frequency job prints no geometry; the geometry of the
    job before it was taken.  Now nothing is substituted: the file is refused."""
    _no_backend(monkeypatch)
    from hr1d.gaussian import parse_log
    S, d, log = n2(tmp_path, job(tables=first, **OPT) + fq(1.15, tables=()))
    with pytest.raises(ValueError, match="geometry"):
        parse_log(log)
    _never(S, d, tmp_path, "geometry")
    assert _ask(S, tmp_path, "N#N", "g16", **N2_KW, **EVERY)[0] is None
    assert _standalone(log, tmp_path)[0] is None


def test_geometry_printed_only_after_the_frequencies_is_not_taken(tmp_path, monkeypatch):
    """A geometry that the job prints after its frequency section (a later step of
    the same job) is not the structure the frequencies belong to."""
    from hr1d.gaussian import parse_log
    late = fake_g16._orientation(["N", "N"], _along(1.30), "Standard")
    S, d, log = n2(tmp_path, job(**OPT) + fq(1.15, tables=(), extra=[late]))
    with pytest.raises(ValueError, match="geometry"):
        parse_log(log)


def test_stored_species_is_not_served_after_the_log_lost_its_geometry(tmp_path, monkeypatch):
    """Fresh and cached agree: an entry built from an intact log is refused at the
    next lookup when the frequency job of the log no longer holds its geometry."""
    _no_backend(monkeypatch)
    S, d, log = n2(tmp_path, job(**OPT) + fq(1.15))
    _index(tmp_path, **{"N#N": "nitrogen"})
    assert S.ensure("N#N", tmp_path, backend="g16", **N2_KW)[0] is not None
    log.write_text(job(**OPT) + fq(1.15, tables=()))
    assert _ask(S, tmp_path, "N#N", "g16", **N2_KW, **EVERY)[0] is None
    log.write_text(job(**OPT) + fq(1.15, tables=("Input",)))                   # sound again
    assert _ask(S, tmp_path, "N#N", "g16", **N2_KW)[0] is not None


def test_a_later_job_does_not_replace_the_frequency_structure(tmp_path, monkeypatch):
    """A job after the frequency job (same level, another bond length, another
    energy): nothing of it reaches the record.  (Round 9: because the file is
    refused.  Before, the frequency job was read and a note named the job passed
    over.)"""
    _no_backend(monkeypatch)
    for text in (job(**OPT) + job(1.15, freq=True) + job(1.30, e=-108.0),
                 job(**OPT) + fq(1.15) + job(1.30, e=-108.0)):
        S, d, log = n2(tmp_path, text)
        _one_calc(text, tmp_path)
        _never(S, d, tmp_path, "one calculation per file")
    log.write_text(job(**OPT) + fq(1.15))
    sp, msgs = S.collect(d)
    assert sp is not None and abs(_s300(sp) - S_115) < 1e-8, msgs


# ================================================================ A: frame of the coordinates
def test_coordinates_are_in_the_frame_of_the_normal_modes(tmp_path):
    """Gaussian prints the normal modes in the standard orientation when it prints
    one.  The geometry returned is the standard orientation of the evaluation the
    frequencies belong to; with only an input orientation (NoSymm) it is that one.
    (Round 9: the tables of one evaluation are read in the order Gaussian prints
    them, input then standard.  An input orientation after a standard orientation
    opens a new evaluation, so that the order "Standard, Input", which was read as
    one evaluation before, now returns the input orientation, the later structure.)"""
    from hr1d.gaussian import parse_log
    frames = {"Input": _along(1.15, axis=0), "Standard": _along(1.15, axis=2)}
    p = tmp_path / "f.log"
    p.write_text(job(**OPT) + fq(1.15, tables=("Input", "Standard"), coords=frames))
    rec = parse_log(p)
    assert np.allclose(rec["coords"], frames["Standard"], atol=1e-9)
    # the mode moves the atoms along the bond, as a stretch must
    bond = rec["coords"][1] - rec["coords"][0]
    mode = np.asarray(rec["modes"][0]).reshape(2, 3)
    assert abs(abs(mode[0] @ bond) / (np.linalg.norm(mode[0]) * np.linalg.norm(bond)) - 1) < 1e-9
    for tables in (("Input",), ("Standard", "Input")):
        p.write_text(job(**OPT) + fq(1.15, tables=tables, coords=frames))
        assert np.allclose(parse_log(p)["coords"], frames["Input"], atol=1e-9)


def test_standard_orientation_of_an_earlier_step_is_not_preferred(tmp_path):
    """Within one job: an optimisation step with a standard orientation, then a last
    step that prints an input orientation only.  The earlier standard table belongs
    to another structure."""
    from hr1d.gaussian import parse_log
    step1 = fake_g16._orientation(["N", "N"], _along(1.05), "Standard")
    step1 += "\n SCF Done:  E(RHF) =  -108.900000000     A.U. after    7 cycles"
    text = job(1.15, tables=("Input",), freq=True, route="#P HF/STO-3G Opt Freq")
    text = text.replace(" Charge =  0 Multiplicity = 1\n", " Charge =  0 Multiplicity = 1\n" + step1 + "\n")
    p = tmp_path / "f.log"
    p.write_text(text)
    rec = parse_log(p)
    assert abs(_dist(rec) - 1.15) < 1e-9 and rec["energy_hartree"] == -109.1


def _eckart(rec):
    """Largest |sum_i m_i r_i x d_i| over the modes, relative to the size of the terms:
    zero for a vibration expressed in the frame of the coordinates."""
    from hr1d.inertia import masses_of
    m = masses_of(rec["symbols"])
    x = np.asarray(rec["coords"], float)
    x = x - (m[:, None] * x).sum(0) / m.sum()
    worst = 0.0
    for mode in np.asarray(rec["modes"], float):
        dsp = mode.reshape(-1, 3)
        terms = m[:, None] * np.cross(x, dsp)
        worst = max(worst, float(np.linalg.norm(terms.sum(0)) / np.linalg.norm(terms, axis=1).sum()))
    return worst


@needs_logs
@pytest.mark.parametrize("name", ["C", "chloroethyl", "vinyl_chloride"])
def test_real_logs_modes_and_coordinates_share_a_frame(name):
    """The three retained logs: the vibrations carry no angular momentum about the
    centre of mass of the coordinates returned (to the two decimals of the printed
    modes), and they would with the input orientation of the same job."""
    from hr1d.gaussian import _orientations, parse_log
    log = ROOT / "data" / "g16" / name / f"{name}_optfreq.log"
    rec = parse_log(log)
    right = _eckart(rec)
    lines = log.read_text(errors="replace").splitlines()
    geos, _ = _orientations(lines, log)
    fline = max(n for n, ln in enumerate(lines) if "Harmonic frequencies (cm**-1)" in ln)
    inp = [g for g in geos if g[0] < fline and g[1] == "Input"][-1]
    wrong = _eckart({**rec, "coords": inp[3]})
    # measured (audit/evidence/round9): 0.04-0.08 in the frame returned, 0.63-0.74 in
    # the input orientation
    assert right < 0.1, right
    assert wrong > 0.5 and wrong > 5 * right, (right, wrong)


# ================================================================ A: charge and multiplicity
@pytest.mark.parametrize("charge,mult,e", [(1, 2, -108.6), (0, 3, -108.8)])
def test_state_is_that_of_the_frequency_job(tmp_path, monkeypatch, charge, mult, e):
    """The reviewer's case: a neutral singlet job, then a frequency job that states
    another charge or multiplicity.  The record carried the state of the first job
    and the entry was verified as the neutral singlet.  (Round 9: the file is
    refused, as two calculations or, written as the Opt+Freq pair, as a
    contradiction.  Before, the second job was read with its own state, which the
    entry then contradicted, and `hr1d g16` returned it.)"""
    _no_backend(monkeypatch)
    from hr1d.gaussian import parse_log
    text = job(**OPT) + job(1.10, freq=True, charge=charge, mult=mult, e=e, label="UHF")
    S, d, log = n2(tmp_path, text)
    _one_calc(text, tmp_path)
    _never(S, d, tmp_path, "one calculation per file")
    assert _ask(S, tmp_path, "N#N", "g16", **N2_KW, **EVERY)[0] is None
    assert _standalone(log, tmp_path)[0] is None
    log.write_text(job(**OPT) + fq(1.10, charge=charge, mult=mult, e=e, label="UHF"))
    with pytest.raises(ValueError, match="contradicts itself"):
        parse_log(log)
    _never(S, d, tmp_path, "contradicts itself")
    # a single job in that state is read as it stands
    log.write_text(job(1.10, freq=True, charge=charge, mult=mult, e=e, label="UHF"))
    rec = parse_log(log)
    assert (rec["charge"], rec["mult"], rec["energy_hartree"]) == (charge, mult, e)
    alone, why = _standalone(log, tmp_path)               # no entry to contradict: the job's own state
    assert alone is not None and alone["multiplicity"] == mult, why


def test_state_missing_in_the_frequency_job_is_not_inherited(tmp_path, monkeypatch):
    """Missing, not contradictory: the frequency job states no charge and
    multiplicity.  Those of an earlier job are not taken for it; the library needs
    consent (as for any record that does not state them) and `hr1d g16` refuses."""
    _no_backend(monkeypatch)
    from hr1d.gaussian import parse_log
    S, d, log = n2(tmp_path, job(**OPT) + fq(1.15, state=False))
    rec = parse_log(log)
    assert rec["charge"] is None and rec["mult"] is None
    assert S.collect(d)[0] is None
    sp, msgs = S.collect(d, accept_unverified=True)
    assert sp is not None and _prov(d)["status"] == "unverified", msgs
    assert any("does not state its charge" in u for u in _prov(d)["unverified"])
    alone, why = _standalone(log, tmp_path)
    assert alone is None and "charge and multiplicity" in why


def test_two_different_states_inside_one_job_are_refused(tmp_path):
    from hr1d.gaussian import parse_log
    p = tmp_path / "f.log"
    p.write_text(job(**OPT) + fq(1.15, extra=[" Charge =  0 Multiplicity = 3"]))
    with pytest.raises(ValueError, match="[Cc]harge|multiplicit"):
        parse_log(p)
    p.write_text(job(**OPT) + fq(1.15, extra=[" Charge =  0 Multiplicity = 1"]))
    assert parse_log(p)["mult"] == 1                       # the same statement twice is no conflict


@pytest.mark.parametrize("head,cont", [((0, 2), (0, 4)), ((0, 4), (0, 2)), ((0, 1), (1, 2)), ((1, 2), (0, 1))])
def test_continuation_job_that_contradicts_the_state_it_continues_is_refused(tmp_path, head, cont):
    """A Geom=AllCheck job takes charge and multiplicity from the checkpoint file of
    the job before it.  Printing other values than that job is a contradiction
    inside the file, in either direction."""
    from hr1d.gaussian import parse_log
    p = tmp_path / "f.log"
    p.write_text(job(charge=head[0], mult=head[1], route="#P HF/STO-3G Opt Freq", label="UHF", **OPT)
                 + job(1.10, freq=True, first=False, charge=cont[0], mult=cont[1], label="UHF",
                       route=CHAIN.format("UHF/STO-3G")))
    with pytest.raises(ValueError, match="charge|multiplicit"):
        parse_log(p)


# ================================================================ A: rotational symmetry number
def test_symmetry_number_is_that_of_the_frequency_job(tmp_path, monkeypatch):
    """The reviewer's case: a third job prints another rotational symmetry number;
    the last one in the file was taken.  (Round 9: a file with a third job is
    refused; the other number is now printed by the optimisation of the pair.)"""
    _no_backend(monkeypatch)
    from hr1d.gaussian import parse_log
    third = job(1.12, e=-109.05, extra=[" Rotational symmetry number  1."])
    _one_calc(job(**OPT) + job(1.15, freq=True, sigma=2) + third, tmp_path)
    _one_calc(job(**OPT) + fq(1.15, sigma=2) + third, tmp_path)
    S, d, log = n2(tmp_path, job(extra=[" Rotational symmetry number  1."], **OPT) + fq(1.15, sigma=2))
    assert parse_log(log)["sigma_ext"] == 2
    sp, msgs = S.collect(d)
    assert sp is not None and sp["sigma_ext"] == 2 and abs(_s300(sp) - S_115) < 1e-8, msgs
    alone, _ = _standalone(log, tmp_path)
    assert alone["sigma_ext"] == 2


def test_symmetry_number_of_another_job_is_not_inherited(tmp_path):
    from hr1d.gaussian import parse_log
    p = tmp_path / "f.log"
    first = job(extra=[" Rotational symmetry number  1."], **OPT)
    p.write_text(first + fq(1.15, sigma=None))
    assert parse_log(p)["sigma_ext"] is None
    p.write_text(first + fq(1.15, sigma=2, extra=[" Rotational symmetry number  1."]))
    with pytest.raises(ValueError, match="symmetry number"):
        parse_log(p)                                         # two different values in the selected job
    p.write_text(first + fq(1.15, sigma=2, extra=[" Rotational symmetry number  2."]))
    assert parse_log(p)["sigma_ext"] == 2


# ================================================================ A: level of theory of the selected job
def test_jobs_at_different_levels_in_one_file_are_refused(tmp_path, monkeypatch):
    """The reviewer's probe: HF, then a B3LYP frequency job, accepted under the first
    route.  A file that holds jobs at different levels is not read."""
    _no_backend(monkeypatch)
    from hr1d.gaussian import parse_log
    text = job(**OPT) + job(1.10, freq=True, level="B3LYP/STO-3G", label="RB3LYP")
    S, d, log = n2(tmp_path, text)
    with pytest.raises(ValueError, match="level"):
        parse_log(log)
    _never(S, d, tmp_path, "level")
    assert _standalone(log, tmp_path)[0] is None
    for other, printed in (("HF/6-31G(d)", "6-31G(d) (6D, 7F)"), ("MP2/STO-3G", "STO-3G (5D, 7F)"),
                           ("HF/6-31G(d)", None)):
        log.write_text(job(**OPT) + job(1.10, freq=True, level=other, basis_line=printed,
                                        mp2=" E2 = -0.3D+00 EUMP2 = -0.1093D+03" if "MP2" in other else None))
        with pytest.raises(ValueError, match="level"):
            parse_log(log)


def test_other_method_in_the_route_is_another_level_whatever_is_printed(tmp_path):
    """The reviewer's file exactly: both jobs print E(RHF) and the routes say HF and
    B3LYP.  A method named differently is a different level; equal prints do not
    make the two one (they bridge two names of one basis set, nothing else)."""
    from hr1d.gaussian import parse_log
    p = tmp_path / "f.log"
    _one_calc(job(**OPT) + job(1.10, freq=True, level="B3LYP/STO-3G", label="RHF"), tmp_path)   # (round 9)
    p.write_text(job(**OPT) + fq(1.10, level="B3LYP/STO-3G", label="RHF"))
    with pytest.raises(ValueError, match="level"):
        parse_log(p)
    p.write_text(job(route="#P HF/STO-3G Opt Freq", **OPT)
                 + job(1.10, freq=True, first=False, route=CHAIN.format("RB3LYP/STO-3G")))
    with pytest.raises(ValueError, match="level"):
        parse_log(p)


@pytest.mark.parametrize("head,cont,same", [
    ("MP2/STO-3G", "RMP2(FC)/STO-3G", True), ("MP2=Full/STO-3G", "RMP2(Full)/STO-3G", True),
    ("MP2/STO-3G", "RMP2(Full)/STO-3G", False), ("HF/STO-3G", "RHF/STO-3G", True),
    ("B3LYP/STO-3G", "UB3LYP/STO-3G", True)])
def test_method_names_gaussian_writes_for_a_continuation(tmp_path, head, cont, same):
    """The route of a continuation is written by Gaussian: R, U or RO in front of the
    method, FC spelled out for MP2.  These name the method of the job continued;
    frozen core and full do not name the same calculation, and then the level is not
    established (nothing is assumed)."""
    from hr1d.gaussian import parse_log
    mp2 = " E2 = -0.2D+00 EUMP2 = -0.1091D+03" if "MP2" in head else None
    label = "RHF" if "B3LYP" not in head else "RB3LYP"
    p = tmp_path / "f.log"
    p.write_text(job(route=f"#P {head} Opt Freq", label=label, mp2=mp2, basis_line=None, **OPT)
                 + job(1.15, freq=True, first=False, route=CHAIN.format(cont), label=label, mp2=mp2,
                       basis_line=None))
    rec = parse_log(p)
    want = tuple(head.lower().split("/"))
    assert rec["level"] == (want if same else None)
    assert (rec["level_open"] is None) is same


def test_separate_jobs_named_differently_that_print_one_level_are_read(tmp_path):
    """Not a contradiction: CBSB7 is a name for 6-311G(2d,d,p).  Two jobs whose routes
    name the basis differently but which print the same method and basis are at one
    level.  (Round 9: two separate jobs are refused as two calculations.  As the
    Opt+Freq pair they are read, and the level of the record is the name in the
    route of the optimisation, as Gaussian's own continuation is read.)"""
    from hr1d.gaussian import parse_log
    kw = dict(label="RB3LYP", basis_line="6-311G(2d,d,p) (5D, 7F)")
    p = tmp_path / "f.log"
    _one_calc(job(level="B3LYP/CBSB7", **kw, **OPT) + job(1.15, freq=True, level="B3LYP/6-311G(2d,d,p)", **kw),
              tmp_path)
    p.write_text(job(level="B3LYP/CBSB7", **kw, **OPT) + fq(1.15, level="B3LYP/6-311G(2d,d,p)", **kw))
    rec = parse_log(p)
    assert rec["level"] == ("b3lyp", "cbsb7") and abs(_dist(rec) - 1.15) < 1e-9


def test_level_is_read_from_the_job_not_from_the_first_route(tmp_path, monkeypatch):
    """An entry at B3LYP whose file is HF throughout is refused by its level, and a
    frequency job that names its own level is compared by that name."""
    _no_backend(monkeypatch)
    S, d, log = n2(tmp_path, job(**OPT) + fq(1.15), method="B3LYP")
    _never(S, d, tmp_path, "computed at hf/sto-3g")


def test_linked_frequency_job_takes_the_level_name_of_the_job_it_continues(tmp_path, monkeypatch):
    """Legitimate Gaussian convention: "Opt Freq" writes the frequency job with an
    expanded route (URHF..., the basis of a compound keyword spelled out).  The level
    is the one named by the job it continues, when both print the same method and
    basis."""
    _no_backend(monkeypatch)
    from hr1d.gaussian import parse_log, route_level
    head = job(route="#P B3LYP/CBSB7 Opt Freq", label="RB3LYP", basis_line="6-311G(2d,d,p) (5D, 7F)", **OPT)
    cont = job(1.15, freq=True, first=False, label="RB3LYP", basis_line="6-311G(2d,d,p) (5D, 7F)",
               route=CHAIN.format("RB3LYP/6-311G(2d,d,p)"))
    S, d, log = n2(tmp_path, head + cont, method="B3LYP", basis="CBSB7")
    rec = parse_log(log)
    assert route_level(rec["route"]) == ("b3lyp", "cbsb7") and abs(_dist(rec) - 1.15) < 1e-9
    sp, msgs = S.collect(d)
    assert sp is not None and _prov(d)["status"] == "verified", msgs
    assert not any("job" in m for m in msgs), msgs          # one chain: nothing to say


@pytest.mark.parametrize("what", ["basis", "method"])
def test_linked_frequency_job_that_prints_another_level_is_refused(tmp_path, what):
    from hr1d.gaussian import parse_log
    head = job(route="#P B3LYP/CBSB7 Opt Freq", label="RB3LYP", basis_line="6-311G(2d,d,p) (5D, 7F)", **OPT)
    kw = dict(label="RB3LYP", basis_line="6-31G(d) (6D, 7F)") if what == "basis" else \
        dict(label="RHF", basis_line="6-311G(2d,d,p) (5D, 7F)")
    cont = job(1.15, freq=True, first=False, route=CHAIN.format("RB3LYP/6-311G(2d,d,p)"), **kw)
    p = tmp_path / "f.log"
    p.write_text(head + cont)
    with pytest.raises(ValueError, match="level"):
        parse_log(p)


def test_linked_frequency_job_whose_level_cannot_be_compared_needs_consent(tmp_path, monkeypatch):
    """Missing evidence: the two jobs are named differently and do not print the basis
    they used.  The level of the frequency job is then not established: the library
    asks for consent and does not call the entry verified."""
    _no_backend(monkeypatch)
    head = job(route="#P B3LYP/CBSB7 Opt Freq", label="RB3LYP", basis_line=None, **OPT)
    cont = job(1.15, freq=True, first=False, label="RB3LYP", basis_line=None,
               route=CHAIN.format("RB3LYP/6-311G(2d,d,p)"))
    S, d, log = n2(tmp_path, head + cont, method="B3LYP", basis="CBSB7")
    assert S.collect(d)[0] is None
    sp, msgs = S.collect(d, accept_unverified=True)
    assert sp is not None and _prov(d)["status"] == "unverified", msgs
    assert any("level" in u for u in _prov(d)["unverified"])


def test_earlier_job_of_another_molecule_is_refused(tmp_path):
    from hr1d.gaussian import parse_log
    other = job(**OPT).replace("     7     ", "     8     ")
    assert other != job(**OPT)
    p = tmp_path / "f.log"
    p.write_text(other + job(1.15, freq=True))
    with pytest.raises(ValueError, match="atoms"):
        parse_log(p)


def test_route_that_cannot_be_placed_anywhere_in_the_file_is_refused(tmp_path):
    """Every job of the file must be one the reader can place: a coupled-cluster job
    before or after the frequency job is not passed over."""
    from hr1d.gaussian import parse_log
    p = tmp_path / "f.log"
    for text in (job(level="CCSD(T)/STO-3G", **OPT) + job(1.15, freq=True),
                 job(**OPT) + job(1.15, freq=True) + job(level="CCSD(T)/STO-3G", **OPT)):
        p.write_text(text)
        with pytest.raises(ValueError):
            parse_log(p)


# ================================================================ A: which job, and how it ended
def test_last_frequency_job_is_the_one_read_and_must_have_ended(tmp_path, monkeypatch):
    """Several frequency jobs at one level.  (Round 9: refused.  Before, the last one
    was the record.)  A frequency job that did not end is read as unfinished, and
    nothing is taken in its place."""
    _no_backend(monkeypatch)
    from hr1d.gaussian import parse_log
    two = job(**OPT) + job(1.12, freq=True, e=-109.05) + job(1.15, freq=True)
    S, d, log = n2(tmp_path, two)
    _one_calc(two, tmp_path)
    _one_calc(job(1.12, freq=True, e=-109.05) + fq(1.15), tmp_path)
    _never(S, d, tmp_path, "one calculation per file")
    for end in (None, ERR):
        _one_calc(job(**OPT) + job(1.12, freq=True, e=-109.05) + job(1.15, freq=True, end=end), tmp_path)
        log.write_text(job(**OPT) + fq(1.15, end=end))
        rec = parse_log(log)
        assert not rec["frequencies_ended_normally"] and abs(_dist(rec) - 1.15) < 1e-9
        _never(S, d, tmp_path)
        assert _standalone(log, tmp_path)[0] is None


def test_a_new_run_in_the_same_file_starts_a_new_job(tmp_path):
    """Two runs appended to one file, the first cut off without a termination line:
    the second run is a job of its own and does not inherit from the first.  (Round
    9: and the file, holding two calculations, is refused.  Before, the second run
    was read.)"""
    _one_calc(job(end=None, **OPT) + job(1.15, tables=("Input",), freq=True, state=False), tmp_path)
    _one_calc(job(end=None, **OPT) + job(1.15, tables=(), freq=True), tmp_path)


def test_frequency_section_is_read_inside_its_job(tmp_path):
    """The frequency section of the selected job ends with the job: frequency lines
    of a later stretch of the file are not appended to it."""
    from hr1d.gaussian import parse_log
    p = tmp_path / "f.log"
    stray = "\n".join([" Entering Gaussian System, Link 0=g16", " Frequencies --   9999.0000",
                       "  Atom  AN      X      Y      Z  ", "     1   7     0.00   0.00   0.71",
                       "     2   7     0.00   0.00  -0.71"]) + "\n"
    text = job(**OPT) + fq(1.15)
    p.write_text(text.replace(" - Thermochemistry -\n", "") + stray)
    rec = parse_log(p)
    assert list(rec["frequencies"]) == [2350.0]


@pytest.mark.parametrize("route", ["#P HF/STO-3G Freq=Numer", "#P HF/STO-3G Opt Freq=(Numerical,Step=10)",
                                   "#p hf/sto-3g freq=numer", "#P HF/STO-3G Freq(Numer)",
                                   "#P HF/STO-3G Freq=(Raman,Numerical)"])
def test_numerical_frequencies_are_refused(tmp_path, route):
    """A job that differentiates numerically prints displaced structures and their
    energies before its frequencies: the last geometry before them is not the
    structure.  Not supported, and said."""
    from hr1d.gaussian import parse_log
    p = tmp_path / "f.log"
    p.write_text(job(1.15, freq=True, route=route))
    with pytest.raises(ValueError, match="numerical"):
        parse_log(p)
    p.write_text(job(1.15, freq=True, route="#P HF/STO-3G Opt Freq"))
    assert parse_log(p)["energy_hartree"] == -109.1


@pytest.mark.parametrize("spelling", ["Geom=AllCheck", "geom=(allcheck)", "Geom(AllCheck)", "Geom=(AllCheck,NewDefinition)"])
def test_continuation_is_recognised_in_the_spellings_of_the_option(tmp_path, spelling):
    """A continuation that contradicts the job before it is refused however the
    option is written; "Geom=Check" reads only the geometry and is a job of its own
    (round 9: and the file is then two calculations, and refused; before, the second
    job was read)."""
    from hr1d.gaussian import parse_log
    p = tmp_path / "f.log"
    two = lambda opt: job(**OPT) + job(1.15, freq=True, first=False, mult=3, label="UHF",
                                       route=f"#P {opt} Guess=Read HF/STO-3G Freq")
    p.write_text(two(spelling))
    with pytest.raises(ValueError, match="contradicts itself"):
        parse_log(p)
    _one_calc(two("Geom=Check"), tmp_path)


def test_job_step_line_starts_a_job_even_without_a_termination_line(tmp_path):
    from hr1d.gaussian import parse_log
    p = tmp_path / "f.log"
    # (round 9: the two jobs are found as before; the file is refused as two
    # calculations, where the second job was refused for its missing geometry)
    p.write_text(job(end=None, **OPT) + job(1.15, tables=(), freq=True, first=False))
    with pytest.raises(ValueError, match="one calculation per file"):
        parse_log(p)


@pytest.mark.parametrize("extra,ok", [
    ([], True),
    ([" SCF Done:  E(RHF) =  -109.100000000     A.U. after    1 cycles"], False),     # repeated
    ([" SCF Done:  E(RHF) =  -109.200000000     A.U. after    1 cycles"], False),     # two values
])
def test_energy_lines_of_the_frequency_job_are_counted_inside_it(tmp_path, extra, ok):
    """Repeated and missing energies, with the energy of the optimisation in front:
    only the lines of the frequency job, after its last geometry, count.  (Round 9:
    the third job that stood behind the pair is gone; such a file is refused.)"""
    from hr1d.gaussian import parse_log
    p = tmp_path / "f.log"
    text = job(**OPT) + fq(1.15)
    if extra:
        text = text.replace(" Harmonic frequencies", extra[0] + "\n Harmonic frequencies")
    _one_calc(text + job(1.2, e=-108.5), tmp_path)
    p.write_text(text)
    if ok:
        assert parse_log(p)["energy_hartree"] == -109.1
    else:
        with pytest.raises(ValueError, match="energ"):
            parse_log(p)
    p.write_text(job(**OPT) + fq(1.15, e=None))
    assert parse_log(p)["energy_hartree"] is None           # missing: not taken from a neighbour


# ================================================================ A: MP2 records
def _mp2job(dist, val, **kw):
    return job(dist, level="MP2/STO-3G", e=-108.9, mp2=f" E2 =    -0.2000000000D+00 EUMP2 =    {val}", **kw)


def test_supported_mp2_record_is_bound_to_its_job(tmp_path, monkeypatch):
    _no_backend(monkeypatch)
    from hr1d.gaussian import parse_log
    text = _mp2job(1.10, "-0.10910000000D+03") + _mp2job(1.15, "-0.10915000000D+03", freq=True, first=False,
                                                       route=CHAIN.format("MP2/STO-3G"))
    S, d, log = n2(tmp_path, text, method="MP2")
    rec = parse_log(log)
    assert rec["energy_kind"] == "mp2" and rec["energy_hartree"] == -109.15
    assert abs(_dist(rec) - 1.15) < 1e-9
    sp, msgs = S.collect(d)
    assert sp is not None and _prov(d)["status"] == "verified", msgs


# ================================================================ A: energy override
def _radical(d, mult, e=-109.3, **kw):
    return job(d, charge=1, mult=mult, e=e, label="UHF", **kw)


def _rpair(**kw):
    """A cation doublet as the Opt+Freq pair."""
    return _radical(1.10, 2, -109.0) + _radical(1.15, 2, freq=True, first=False, route=CHAIN.format("HF/STO-3G"), **kw)


@pytest.mark.parametrize("states,ok", [((2, 2), True), ((2, 4), False), ((4, 2), True)])
def test_override_is_compared_by_the_state_of_the_job_that_gives_the_energy(tmp_path, states, ok):
    """The reviewer's case in both directions: the state compared with the frequency
    log (a doublet) is that of the job the energy is read from.  (Round 9: an
    override file with two separate jobs is refused whatever they state; the energy
    job is now a file of its own, and its state decides.)"""
    main_log = tmp_path / "main.log"
    main_log.write_text(_rpair())
    over = tmp_path / "over.log"
    over.write_text(_radical(1.10, states[0], -109.4, route="#P HF/STO-3G SP")
                    + _radical(1.15, states[1], -109.5, route="#P HF/STO-3G SP"))
    sp, why = _standalone(main_log, tmp_path, "--energy-log", str(over))
    assert sp is None and "one calculation per file" in why
    over.write_text(_radical(1.15, states[1], -109.5, route="#P HF/STO-3G SP"))
    sp, why = _standalone(main_log, tmp_path, "--energy-log", str(over))
    if ok:
        assert sp is not None and sp["energy_hartree"] == -109.5 and sp["multiplicity"] == 2, why
    else:
        assert sp is None and "multiplicity" in why


def test_override_file_whose_energy_job_states_nothing_is_refused(tmp_path):
    main_log = tmp_path / "main.log"
    main_log.write_text(_rpair())
    over = tmp_path / "over.log"                            # (round 9: one job; two are refused)
    over.write_text(_radical(1.15, 2, -109.5, route="#P HF/STO-3G SP", state=False))
    sp, why = _standalone(main_log, tmp_path, "--energy-log", str(over))
    assert sp is None and "charge and multiplicity" in why


def test_override_geometry_note_uses_the_geometry_of_the_energy_job(tmp_path, capsys):
    """The note on another geometry is about the structure the energy was computed
    for.  (Round 9: the override file is one job; before, it held two and the second
    was the one compared.)"""
    from hr1d.cli import main
    main_log = tmp_path / "main.log"
    main_log.write_text(_rpair())
    over, out = tmp_path / "over.log", tmp_path / "o.json"
    for d2, said in ((1.30, True), (1.15, False)):
        over.write_text(_radical(d2, 2, -109.5, route="#P HF/STO-3G SP", tables=("Input",)))
        capsys.readouterr()
        main(["g16", str(main_log), "--energy-log", str(over), "-o", str(out)])
        assert ("another geometry" in capsys.readouterr().err) is said


@needs_logs
@pytest.mark.parametrize("states,ok", [((2, 2), True), ((2, 4), False), ((4, 2), False)])
def test_real_log_as_override_with_edited_states(tmp_path, states, ok):
    """The reviewer's edit of the retained log, used as the override: lines 113 and
    2033 hold the two statements.  The frequency job continues the optimisation
    (Geom=AllCheck), so a file in which they differ contradicts itself: refused in
    both directions.  (Before, 2 then 4 was written and 4 then 2 refused: the first
    statement of the file was the one compared.)"""
    src = REAL / "C_optfreq.log"
    a = src.read_text().splitlines(True)
    assert "Multiplicity = 2" in a[112] and "Multiplicity = 2" in a[2032]
    for i, s in ((112, states[0]), (2032, states[1])):
        a[i] = a[i].replace("Multiplicity = 2", f"Multiplicity = {s}")
    over = tmp_path / "over.log"
    over.write_text("".join(a))
    sp, why = _standalone(src, tmp_path, "--energy-log", str(over))
    if ok:
        assert sp is not None and sp["energy_hartree"] == -1077.09025028
    else:
        assert sp is None and "multiplicity" in why.lower()


# ================================================================ A: the retained two-job log
def _real_copy(tmp_path):
    from hr1d import smiles as S
    d = tmp_path / "C"
    shutil.copytree(REAL, d, ignore=shutil.ignore_patterns("*.chk", "species*.json"))
    f = d / "C_optfreq.log"
    lines = f.read_text().splitlines(True)
    assert "Multiplicity = 2" in lines[2032] and "Normal termination" in lines[2006]
    assert "Multiplicity = 2" in lines[112]
    return S, d, f, lines


@needs_logs
def test_real_log_intact_gives_the_stored_species(tmp_path, monkeypatch):
    _no_backend(monkeypatch)
    S, d, f, lines = _real_copy(tmp_path)
    sp, msgs = S.collect(d)
    assert sp is not None and _prov(d)["status"] == "verified"
    assert (d / "species.json").read_bytes() == (REAL / "species.json").read_bytes()
    assert msgs == ["rotor 4-3: best matching mode (87.5 cm-1) has squared overlap 0.30 only; the "
                    "torsion is mixed with other motions"]


@needs_logs
@pytest.mark.parametrize("edit,word", [
    (("Multiplicity = 2", "Multiplicity = 4"), "multiplicity"),
    (("0 Multiplicity = 2", "1 Multiplicity = 1"), "charge"),
])
def test_real_log_with_another_state_in_the_frequency_job_is_refused(tmp_path, monkeypatch, edit, word):
    """The reviewer's single-line edits of line 2033 (the statement of the frequency
    job); the neutral doublet of line 113 was read and the entry verified."""
    _no_backend(monkeypatch)
    S, d, f, lines = _real_copy(tmp_path)
    assert edit[0] in lines[2032]
    lines[2032] = lines[2032].replace(*edit)
    f.write_text("".join(lines))
    from hr1d.gaussian import parse_log
    with pytest.raises(ValueError, match=word):
        parse_log(f)
    _never(S, d, tmp_path, word)
    assert _standalone(f, tmp_path)[0] is None


@needs_logs
def test_real_log_without_the_state_of_the_frequency_job_needs_consent(tmp_path, monkeypatch):
    _no_backend(monkeypatch)
    S, d, f, lines = _real_copy(tmp_path)
    lines[2032] = ""
    f.write_text("".join(lines))
    from hr1d.gaussian import parse_log
    rec = parse_log(f)
    assert rec["charge"] is None and rec["mult"] is None
    assert S.collect(d)[0] is None
    sp, msgs = S.collect(d, accept_unverified=True)
    assert sp is not None and _prov(d)["status"] == "unverified"
    alone, why = _standalone(f, tmp_path)
    assert alone is None and "charge and multiplicity" in why


@needs_logs
def test_real_log_without_the_geometry_of_the_frequency_job_is_refused(tmp_path, monkeypatch):
    _no_backend(monkeypatch)
    S, d, f, lines = _real_copy(tmp_path)
    for n in (2203, 2149):
        assert "orientation:" in lines[n] and "------" in lines[n + 18]
        del lines[n:n + 19]
    f.write_text("".join(lines))
    from hr1d.gaussian import parse_log
    with pytest.raises(ValueError, match="geometry"):
        parse_log(f)
    _never(S, d, tmp_path, "geometry")
    assert _standalone(f, tmp_path)[0] is None


@needs_logs
def test_real_logs_are_read_as_two_linked_jobs():
    from hr1d.gaussian import parse_log, route_level
    for name, state in (("C", (0, 2)), ("chloroethyl", (0, 2)), ("vinyl_chloride", (0, 1))):
        rec = parse_log(ROOT / "data" / "g16" / name / f"{name}_optfreq.log")
        assert rec["n_jobs"] == 2 and rec["job"] == 2
        assert (rec["charge"], rec["mult"]) == state and rec["sigma_ext"] == 1
        assert route_level(rec["route"]) == ("b3lyp", "cbsb7")
        assert "geom=allcheck" in rec["job_route"].lower()


# ================================================================ A: scans hold one job
def test_scan_file_with_a_second_job_is_refused(tmp_path, monkeypatch):
    """The scan reader takes points, state and route from the whole file; a file with
    more than one job cannot be read that way and is refused."""
    _no_backend(monkeypatch)
    from hr1d.gaussian import parse_scan
    S, d, log = _g16(tmp_path)
    scan = d / "ethane_scan1.log"
    assert parse_scan(scan)["complete"]                       # positive control
    text = scan.read_text()
    first_job = (d / "ethane_optfreq.log").read_text().split(" Normal termination")[0] + END + "\n"
    for both in (first_job + text, text + first_job):
        scan.write_text(both)
        with pytest.raises(ValueError, match="job"):
            parse_scan(scan)
        _never(S, d, tmp_path, "job")


# ================================================================ B: malformed metadata
ACTIONS = ("plan", "ensure", "collect", "cli run", "backend", "rxn")


def _act(action, S, B, lib, d, backend):
    from hr1d.cli import main
    if action == "plan":
        return S.plan("CCN", lib, backend=backend)
    if action == "ensure":
        return S.ensure("CCN", lib, backend=backend)
    if action == "collect":
        return S.collect(d)
    if action == "cli run":
        return main(["smiles", "run", str(d)])
    if action == "backend":
        return B.run(d, log=lambda *a: None)
    return main(["rxn", "CCN>>CCN", "--lib", str(lib), "--backend", backend])


@pytest.mark.parametrize("backend", ["psi4", "g16"])
@pytest.mark.parametrize("label", [[], ["C1-N3"], {}, {"a": 1}, 7, None, "", True])
@pytest.mark.parametrize("action", ACTIONS)
def test_rotor_label_that_is_not_text_is_refused_without_a_crash(tmp_path, monkeypatch, capsys,
                                                               backend, label, action):
    """The reviewer's case: a list as rotor label raised TypeError (unhashable) in
    plan, ensure, collect, the run command and the backend."""
    B, calls = _trap(monkeypatch)
    from hr1d import smiles as S
    d = S.prepare("CCN", tmp_path, backend=backend)
    _index(tmp_path, CCN=d.name)
    meta = _read(d / "meta.json")
    meta["rotors"][0]["label"] = label
    (d / "meta.json").write_text(json.dumps(meta))
    before = sorted(p.name for p in d.iterdir())
    try:
        out = _act(action, S, B, tmp_path, d, backend)
    except (ValueError, SystemExit) as e:
        out = str(e)
    text = json.dumps(out, default=str) + capsys.readouterr().err
    assert "label" in text, text
    assert calls == [] and sorted(p.name for p in d.iterdir()) == before


def test_two_rotors_with_one_label_are_still_refused(tmp_path, monkeypatch):
    from hr1d import smiles as S
    d = S.prepare("CCO", tmp_path, backend="psi4")
    meta = _read(d / "meta.json")
    assert len(meta["rotors"]) == 2
    meta["rotors"][1]["label"] = meta["rotors"][0]["label"]
    assert any("same label" in m for m in S._meta_problems(meta))


# ================================================================ B: a run that needs a scan step
@pytest.mark.parametrize("how", ["missing", "null"])
@pytest.mark.parametrize("action", ["ensure", "cli run", "backend", "rxn"])
def test_new_calculation_is_not_started_without_a_scan_step(tmp_path, monkeypatch, capsys, how, action):
    """The reviewer's case: with step_deg missing or null in meta.json, the Python
    route reached the set-up of a new calculation (the step is needed only after the
    frequencies) and the run command raised KeyError or TypeError.  A run that would
    have to scan needs a usable step before anything is set up."""
    B, calls = _trap(monkeypatch)
    from hr1d import smiles as S
    d = S.prepare("CCN", tmp_path, backend="psi4")
    _index(tmp_path, CCN=d.name)
    meta = _read(d / "meta.json")
    if how == "missing":
        meta.pop("step_deg")
    else:
        meta["step_deg"] = None
    (d / "meta.json").write_text(json.dumps(meta))
    try:
        out = _act(action, S, B, tmp_path, d, "psi4")
    except (ValueError, SystemExit) as e:
        out = str(e)
    else:
        assert action in ("ensure", "rxn") and (out is None or out[0] is None)
    text = json.dumps(out, default=str) + capsys.readouterr().err
    assert "step" in text, text
    assert calls == [] and sorted(p.name for p in d.iterdir()) == ["meta.json"]


def test_plan_says_that_an_entry_without_a_step_is_not_started(tmp_path, monkeypatch):
    B, calls = _trap(monkeypatch)
    from hr1d import smiles as S
    d = S.prepare("CCN", tmp_path, backend="psi4")
    _index(tmp_path, CCN=d.name)
    meta = _read(d / "meta.json")
    meta.pop("step_deg")
    (d / "meta.json").write_text(json.dumps(meta))
    lines = S.plan("CCN", tmp_path, backend="psi4")
    assert "will start now" not in lines[-1] and "step" in lines[-1], lines


def test_entry_without_rotors_needs_no_step_to_run(tmp_path, monkeypatch):
    """Positive control: no rotor, no scan, so no step is needed."""
    B, calls = _trap(monkeypatch)
    from hr1d import smiles as S
    d = S.prepare("C=C", tmp_path, backend="psi4")
    meta = _read(d / "meta.json")
    assert meta["rotors"] == []
    meta.pop("step_deg")
    (d / "meta.json").write_text(json.dumps(meta))
    with pytest.raises(RuntimeError, match="optimiser"):
        B.run(d, log=lambda *a: None)
    assert calls == ["setup", "optimize"]


@pytest.mark.parametrize("backend", ["psi4", "g16"])
def test_complete_records_without_a_declared_step_are_still_read(tmp_path, monkeypatch, backend):
    """Preserved: an entry whose meta.json declares no step but whose scans are
    complete is read with the step of the scan itself; nothing is started."""
    B, calls = _trap(monkeypatch)
    S, d = _entry(tmp_path, backend=backend)
    meta = _read(d / "meta.json")
    meta.pop("step_deg")
    (d / "meta.json").write_text(json.dumps(meta))
    sp, msgs = S.collect(d, accept_unverified=True)
    assert sp is not None and len(sp["rotors"]) == 1, msgs
    assert S.run_problems(d) == []                         # nothing left to scan: no step needed
    assert calls == []


def test_interrupted_run_without_a_step_is_not_resumed(tmp_path, monkeypatch):
    """A scan is still to be done and the step is not declared: the step of another
    scan in the entry is not borrowed for it."""
    B, calls = _trap(monkeypatch)
    S, d = _entry(tmp_path, smiles="CCO", name="ethanol")
    (d / "psi4_scan2.json").unlink()
    meta = _read(d / "meta.json")
    meta.pop("step_deg")
    (d / "meta.json").write_text(json.dumps(meta))
    with pytest.raises(ValueError, match="step"):
        B.run(d, log=lambda *a: None)
    assert calls == []


# ================================================================ B: MP2 routes and energy lines
@pytest.mark.parametrize("route,level", [
    ("#p opt,mp2=full/cc-pVDZ", ("mp2=full", "cc-pvdz")),
    ("#p Freq UMP2(FC)/6-31G(d,p)", ("ump2(fc)", "6-31g(d,p)")),
    ("#p MP2=(Full,Direct)/cc-pVDZ", ("mp2=(full,direct)", "cc-pvdz")),
    ("#P MP2/CBSB7 Opt Freq", ("mp2", "cbsb7")),
    ("#P ROMP2(Full)/6-311+G(2d,p) SP", ("romp2(full)", "6-311+g(2d,p)")),
    ("#P HF/STO-3G", ("hf", "sto-3g")),
    ("#P B3LYP/6-31G(d,p) Opt=(CalcFC,TS) Freq", ("b3lyp", "6-31g(d,p)")),
])
def test_level_of_an_mp2_route_is_recognised_where_its_energy_is(route, level):
    """The reviewer's routes: the energy kind was recognised (MP2) but the level was
    not, so that a library entry needed consent for a route the reader had placed."""
    from hr1d.gaussian import energy_kind, route_level
    assert route_level(route) == level
    kind = "mp2" if "mp2" in level[0] else "scf"
    assert energy_kind(route, [" E2 = -0.3D+00 EUMP2 = -0.793D+02"] if kind == "mp2" else []) == kind


@pytest.mark.parametrize("route", ["#P Opt=(CalcFC,TS) Freq", "#P Opt=(MaxCycles=50)/x", "#P SCRF=(PCM,Solvent=Water)",
                                   "#P CCSD(T)/STO-3G", "#P Geom=AllCheck Guess=TCheck"])
def test_route_level_does_not_take_an_option_for_a_method(route):
    from hr1d.gaussian import route_level
    assert route_level(route) is None


def test_library_entry_at_mp2_full_is_verified_without_consent(tmp_path, monkeypatch):
    _no_backend(monkeypatch)
    text = (job(level="MP2=Full/STO-3G", e=-108.9, mp2=" E2 = -0.2D+00 EUMP2 = -0.1091D+03", dist=1.10)
            + fq(1.15, level="MP2=Full/STO-3G", e=-108.95, mp2=" E2 = -0.2D+00 EUMP2 = -0.10915D+03"))
    S, d, log = n2(tmp_path, text, method="MP2=Full")
    sp, msgs = S.collect(d)
    assert sp is not None and _prov(d)["status"] == "verified", msgs
    assert sp["energy_hartree"] == -109.15


MARKERS = [" E2 = -0.2D+00 EUMP2 = -0.1204D+03", " E2 = -0.2D+00 EUMP2= -0.1204D+03",
           " E2 = -0.2D+00 EUMP2  = -0.1204D+03", " E2=-0.2D+00 EUMP2=-0.1204D+03",
           " E2 =    -0.2D+00 EUMP2 =    -0.12040000000D+03"]


@pytest.mark.parametrize("marker", MARKERS)
def test_mp2_energy_marker_is_read_whatever_its_spacing(marker):
    """The reviewer's markers: "EUMP2=" and "EUMP2  =" were not seen, neither as the
    energy of an MP2 job nor as a conflict in an SCF job.  One pattern now serves
    both."""
    from hr1d.gaussian import _energies, energy_kind
    assert energy_kind("#P MP2/cc-pVDZ", [marker]) == "mp2"
    assert _energies([marker], "mp2") == [(0, -120.4)]
    with pytest.raises(ValueError, match="another kind"):
        energy_kind("#P HF/STO-3G", [marker])


@pytest.mark.parametrize("second", MARKERS[1:4])
def test_two_mp2_energies_with_different_spacing_are_both_seen(tmp_path, second):
    """One ordinary and one differently spaced marker for the same geometry: before,
    only the first was visible and its value was taken."""
    from hr1d.gaussian import parse_log
    p = tmp_path / "f.log"
    p.write_text(_mp2job(1.10, "-0.10910000000D+03")
                 + _mp2job(1.15, "-0.10915000000D+03", freq=True).replace(
                     " Harmonic frequencies", second + "\n Harmonic frequencies"))
    with pytest.raises(ValueError, match="energ"):
        parse_log(p)


def test_unreadable_mp2_value_is_an_error():
    from hr1d.gaussian import _energies
    for bad in (" EUMP2 = ", " EUMP2 = abc", " EUMP2 = NaN", " EUMP2= -0.1D+999"):
        with pytest.raises(ValueError):
            _energies([bad], "mp2")


# ================================================================ B: preflight of a whole reaction
def _rxn(args, capsys):
    from hr1d.cli import main
    capsys.readouterr()
    try:
        main(["rxn", *args])
        code = 0
    except SystemExit as e:
        code = e.code
    io = capsys.readouterr()
    return code, io.out + io.err + (code if isinstance(code, str) else "")


@pytest.mark.parametrize("fault", ["unknown field", "list label", "another molecule", "foreign records"])
def test_reaction_starts_no_calculation_when_one_species_cannot_be_used(tmp_path, monkeypatch, capsys, fault):
    """The reviewer's case: `hr1d rxn CCO>>C=C.O` with a refused ethanol entry skipped
    ethanol and started the calculation of ethene.  The whole reaction is examined
    before anything is started: if a species cannot be used, none is computed."""
    import hr1d.psi4_backend as B
    from hr1d import smiles as S
    started = []
    monkeypatch.setattr(B, "run", lambda d, **k: started.append(Path(d).name))
    d = S.prepare("CCO", tmp_path, backend="psi4")
    _index(tmp_path, CCO=d.name)
    meta = _read(d / "meta.json")
    if fault == "unknown field":
        meta["extra"] = "unsupported"
    elif fault == "list label":
        meta["rotors"][0]["label"] = []
    elif fault == "another molecule":
        meta["canonical_smiles"] = "COC"
    else:
        (d / "ethanol_optfreq.log").write_text("x")
        (d / "psi4_freq.json").write_text("{}")
    (d / "meta.json").write_text(json.dumps(meta))
    for order in ("CCO>>C=C.O", "C=C.O>>CCO"):
        for extra in ([], ["--plan"]):
            code, text = _rxn([order, "--lib", str(tmp_path), "--backend", "psi4", *extra], capsys)
            assert started == [], (order, extra, text)
            assert "no calculation is started for any species" in text, text
            # a request the library refuses outright (the index points at another
            # molecule) ends the command with or without --plan
            assert (code not in (0, None)) is (not extra or fault == "another molecule")
    assert sorted(p.name for p in tmp_path.iterdir() if p.is_dir()) == [d.name]   # nothing prepared either


def test_reaction_with_sound_species_still_starts(tmp_path, monkeypatch, capsys):
    """Positive control, and the recovery workflow: a species that only waits for its
    calculation (or for `hr1d smiles run`) does not stop the others."""
    import hr1d.psi4_backend as B
    from hr1d import smiles as S
    started = []
    monkeypatch.setattr(B, "run", lambda d, **k: started.append(Path(d).name))
    code, text = _rxn(["CCO>>C=C.O", "--lib", str(tmp_path), "--backend", "psi4"], capsys)
    assert len(started) == 3 and "no calculation is started for any species" not in text
    # an interrupted, sound entry (frequencies there, one scan missing) blocks nothing
    started.clear()
    lib = tmp_path / "second"
    S2, d = _entry(lib, smiles="CCO", name="ethanol", **{})
    (d / "psi4_scan2.json").unlink()
    (d / "species.json").unlink(missing_ok=True)
    _index(lib, CCO="ethanol")
    code, text = _rxn(["CCO>>C=C.O", "--lib", str(lib), "--backend", "psi4", "--method", LVL["method"],
                       "--basis", LVL["basis"]], capsys)
    assert len(started) == 2 and "hr1d smiles run" in text, text


# ================================================================ B: the library index
def test_index_that_does_not_list_a_directory_is_not_a_contradiction(tmp_path, monkeypatch):
    """What the documents now say: with an index present, a directory the index names
    for another molecule is refused; a directory it does not list at all is found by
    its meta.json, as in a library without an index."""
    _no_backend(monkeypatch)
    S, d = _entry(tmp_path, smiles="CCO", name="ethanol")
    meta = _read(d / "meta.json")
    _index(tmp_path)                                         # present and empty
    assert S._identity_problems(d, meta)[0] == []
    assert S.ensure("CCO", tmp_path, backend="psi4", compute=False, **LVL)[0] is not None
    _index(tmp_path, OCC="ethanol")                          # the same molecule, written differently
    assert S._identity_problems(d, meta)[0] == []
    _index(tmp_path, COC="ethanol")                          # another molecule under this directory
    assert S._identity_problems(d, meta)[0] != []


# ================================================================ A: enumeration of multi-job files
def _enumerated(n_jobs):
    """Every file of n_jobs N2 jobs over a small set of properties per job.  Each job
    has its own bond length, energy and symmetry number, and its own multiplicity
    unless it continues the job before it, so that a value taken from the wrong job
    shows.  Yields (text, jobs) with jobs a list of dicts."""
    import itertools
    full = n_jobs == 2
    tables = [(), ("Input",), ("Standard",), ("Input", "Standard")] if full else [(), ("Input", "Standard")]
    per_job = list(itertools.product(tables, [False, True], [True, False],
                                     [True, False] if full else [True], [END, None] if full else [END],
                                     [False, True]))
    for combo in itertools.product(per_job, repeat=n_jobs):
        jobs, text = [], ""
        for j, (tab, freq, state, energy, end, cont) in enumerate(combo):
            cont = cont and j > 0
            mult = jobs[j - 1]["mult"] if cont else 2 * j + 1
            spec = dict(dist=1.10 + 0.02 * j, tables=tab, freq=freq, state=state, mult=mult,
                        e=-109.0 - j if energy else None, sigma=j + 1, end=end, cont=cont)
            jobs.append(spec)
            text += job(spec["dist"], tables=tab, freq=freq, state=state, mult=mult, e=spec["e"],
                        sigma=spec["sigma"], end=end, first=not cont,
                        label="RHF" if mult == 1 else "UHF",
                        route=CHAIN.format("HF/STO-3G") if cont else None)
        yield text, jobs


# (Round 9: the test that stood here, test_every_field_of_the_record_comes_from_the_selected_job,
# enumerated these files against the rule "the last job with frequencies is selected".  That
# rule is gone; the enumeration against the rule that replaced it is
# test_enumeration_of_files_under_the_one_calculation_rule in tests/test_review_round10.py.
# _enumerated() is kept for audit/checks/chk9_enum.py, the record of the eighth round.)
