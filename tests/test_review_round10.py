"""Regression tests for the findings of the ninth round of the independent review
(audit/response_round9.md).  Each test names the rule it protects.

The decision behind them (first author, 27 December 2026): the Gaussian reader is
not made more general.  It reads ONE CALCULATION PER FILE and refuses the rest:

  * a file is one job, or the pair Gaussian writes for "Opt Freq" (the optimisation,
    then a frequency job that continues it with Geom=AllCheck); the record is read
    from the last job.  Any other file with more than one job is refused;
  * a job has one route section, read to the dashed line that closes it; a second
    one in the same job is refused;
  * the orientation tables of the evaluation the record belongs to must describe one
    structure;
  * every row of the normal-mode displacements must name the atom it stands for.

All electronic-structure records used here are SYNTHETIC (made-up numbers in the
layout of Gaussian output), except in the tests that need the local Gaussian logs
and are skipped without them.  No test starts a calculation.
"""
import itertools
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tests"))

import fake_g16  # noqa: E402
from test_review_round5 import LVL, _entry, _no_backend  # noqa: E402
from test_review_round8 import _g16, _index  # noqa: E402
from test_review_round9 import (BAR, CHAIN, END, ERR, N2_KW, OPT, REAL, S_115, _along, _dist,  # noqa: E402
                                _rxn, _s300, _standalone, job, n2, needs_logs)

pytest.importorskip("rdkit")

HF = "HF/STO-3G"
SCF = " SCF Done:  E(RHF) =  {:.9f}     A.U. after    7 cycles"
#: the pair Gaussian writes for "Opt Freq": optimisation at 1.10 A, frequency job at 1.15 A
FIRST = job(**OPT)


def fjob(seq=(("Input", 1.15), ("Standard", 1.15), -109.1), **kw):
    """A frequency job (by default the continuation of FIRST) that prints, before its
    frequencies, the tables and energies of ``seq`` in this order: (kind, bond
    length[, axis]) is an orientation table, a number an SCF energy.  SYNTHETIC."""
    kw = {"route": CHAIN.format(HF), "first": False, **kw}
    text = job(tables=(), freq=True, e=None, **kw)
    body = [fake_g16._orientation(["N", "N"], _along(*it[1:]), it[0]) if isinstance(it, tuple)
            else SCF.format(it) for it in seq]
    head = " Harmonic frequencies"
    assert head in text
    return text.replace(head, "\n".join(body) + "\n" + head, 1)


PAIR = FIRST + fjob()


def _reader(tmp, text):
    from hr1d.gaussian import parse_log
    p = Path(tmp) / "reader.log"
    p.write_text(text)
    return parse_log(p)


def _refused_everywhere(tmp, monkeypatch, capsys, bad, word, good=PAIR):
    """``bad`` gives no record and no species on any path: the reader, a fresh
    collection, a lookup of a species built before the file was edited (twice),
    `hr1d g16`, the file as --energy-log of a sound log, and a reaction that needs
    the entry.  ``good`` is the intact neighbour and is read on every path."""
    from hr1d import smiles as S
    _no_backend(monkeypatch)
    assert _dist(_reader(tmp, good)) == pytest.approx(1.15, abs=1e-6)
    with pytest.raises(ValueError, match=word):
        _reader(tmp, bad)
    lib = Path(tmp) / "lib"
    S, d, log = n2(lib, good)
    ask = dict(backend="g16", **N2_KW)
    rxn = ["N#N>>N#N", "--lib", str(lib), "--backend", "g16", "--method", "HF", "--basis", "STO-3G",
           "-T", "300", "--allow-missing", "--accept-unverified"]
    p, _ = S.ensure("N#N", lib, **ask)
    assert p is not None and _s300(json.loads(p.read_text())) == pytest.approx(S_115, abs=1e-9)
    assert _rxn(rxn, capsys)[0] in (0, None)
    log.write_text(bad)                                    # the source is edited after the build
    for _ in range(2):
        try:
            got = S.ensure("N#N", lib, allow_partial=True, accept_unverified=True, **ask)[0]
        except ValueError:
            got = None
        assert got is None
    code, text = _rxn(rxn, capsys)
    assert code not in (0, None) and "dH" not in text.split("note")[0], text
    for name in ("species.json", S.PROVENANCE):
        (d / name).unlink(missing_ok=True)
    for kw in ({}, dict(strict=False, accept_unverified=True)):   # a fresh collection
        try:
            sp = S.collect(d, **kw)[0]
        except ValueError:
            sp = None
        assert sp is None and not (d / "species.json").exists()
    bad_log, good_log = Path(tmp) / "bad.log", Path(tmp) / "good.log"
    bad_log.write_text(bad)
    good_log.write_text(good)
    assert _standalone(good_log, tmp)[0] is not None
    assert _standalone(bad_log, tmp)[0] is None
    assert _standalone(good_log, tmp, "--energy-log", str(bad_log))[0] is None


# ================================================================ M22: the geometry of the final evaluation
@pytest.mark.parametrize("seq,want", [
    ((("Input", 1.15), ("Standard", 1.15), -109.1), 1.15),                      # as Gaussian prints it
    ((("Input", 1.15), ("Standard", 1.15, 0), -109.1), 1.15),                   # standard frame turned
    ((("Input", 1.15), -109.1), 1.15),                                          # NoSymm
    ((("Z-Matrix", 1.15), ("Standard", 1.15), -109.1), 1.15),
    ((("Z-Matrix", 1.15), -109.1), 1.15),
    # an earlier evaluation in front, with and without an energy between the two
    ((("Input", 1.22), ("Standard", 1.22), -109.0, ("Input", 1.15), ("Standard", 1.15), -109.1), 1.15),
    ((("Input", 1.22), ("Standard", 1.22), -109.0, ("Input", 1.15), -109.1), 1.15),
    ((("Input", 1.22), ("Standard", 1.22), ("Input", 1.15), -109.1), 1.15),     # the reviewer's case
    ((("Standard", 1.22), ("Input", 1.15), -109.1), 1.15),
    ((("Standard", 1.22), ("Standard", 1.15), -109.1), 1.15),
    ((("Input", 1.22), ("Standard", 1.22), ("Input", 1.15), ("Standard", 1.15), -109.1), 1.15),
    ((("Z-Matrix", 1.22), ("Standard", 1.22), ("Z-Matrix", 1.15), -109.1), 1.15),
    ((("Standard", 1.22), -109.0, ("Input", 1.15), -109.1), 1.15),
])
def test_coordinates_are_those_of_the_final_evaluation(tmp_path, monkeypatch, seq, want):
    """The reviewer's case (A1): the frequency job printed Input and Standard
    orientation of one structure and then the Input orientation of another, without
    an energy between them; the reader returned the earlier Standard orientation.
    Rule: an Input or Z-Matrix table opens a new evaluation, and so does a Standard
    table that follows a Standard table or an energy; the coordinates are those of
    the last evaluation, never a Standard orientation of an earlier one."""
    _no_backend(monkeypatch)
    text = FIRST + fjob(seq)
    rec = _reader(tmp_path, text)
    assert _dist(rec) == pytest.approx(want, abs=1e-6) and rec["energy_hartree"] == -109.1
    S, d, log = n2(tmp_path / "lib", text)
    sp, msgs = S.collect(d)
    assert json.loads((d / S.PROVENANCE).read_text())["status"] == "verified"
    assert _s300(sp) == pytest.approx(S_115, abs=1e-9)
    assert _dist(_standalone(log, tmp_path)[0]) == pytest.approx(want, abs=1e-6)


@pytest.mark.parametrize("seq", [
    (("Input", 1.15), ("Standard", 1.22), -109.1),          # the reviewer's conflict
    (("Input", 1.22), ("Standard", 1.15), -109.1),
    (("Z-Matrix", 1.15), ("Standard", 1.1502), -109.1),
    (("Input", 1.22), ("Standard", 1.22), -109.0, ("Input", 1.15), ("Standard", 1.16), -109.1),
])
def test_tables_of_one_evaluation_that_differ_are_refused(tmp_path, monkeypatch, capsys, seq):
    """Two tables of one evaluation are two frames of one structure.  If they are
    not (after the best rotation and shift, beyond what six printed decimals
    explain), which of them the frequencies belong to cannot be told."""
    _refused_everywhere(tmp_path, monkeypatch, capsys, FIRST + fjob(seq), "same structure")


@pytest.mark.parametrize("kind", ["Standard", "Input"])
def test_table_without_its_title_is_refused(tmp_path, kind):
    """Found by the line-by-line check of this round on a retained log: with the line
    "Standard orientation:" deleted, the table was not seen and the input
    orientation of the same structure was returned, which is not the frame of the
    normal modes."""
    lines = PAIR.splitlines()
    k = max(n for n, ln in enumerate(lines) if ln.strip() == f"{kind} orientation:")
    with pytest.raises(ValueError, match="names the table"):
        _reader(tmp_path, "\n".join(lines[:k] + lines[k + 1:]) + "\n")


def test_same_structure_allows_a_rotation_and_a_shift_and_nothing_else():
    from hr1d.gaussian import TABLE_TOL, _same_structure
    a = np.array([[0.0, 0.0, 0.0], [1.1, 0.0, 0.0], [-0.4, 1.0, 0.1], [-0.4, -0.5, 0.9], [-0.3, -0.6, -0.8]])
    t = 0.7
    rot = np.array([[np.cos(t), -np.sin(t), 0], [np.sin(t), np.cos(t), 0], [0, 0, 1.0]])
    moved = a @ rot.T + [3.0, -2.0, 0.5]
    assert _same_structure(a, moved) and _same_structure(a, np.round(moved, 6))
    assert not _same_structure(a, a * [1, 1, -1])                    # the mirror image
    assert not _same_structure(a, a[[0, 1, 3, 2, 4]])                # two atoms exchanged
    b = moved.copy()
    b[4] += [0.0, 0.0, 20 * TABLE_TOL]
    assert not _same_structure(a, b)
    for bad in (a[:4], np.full_like(a, np.nan)):                     # fails closed
        assert not _same_structure(a, bad)
    assert 1e-6 < TABLE_TOL <= 1e-4


@needs_logs
@pytest.mark.parametrize("name", ["C", "chloroethyl", "vinyl_chloride"])
def test_tables_of_the_retained_logs_agree_far_inside_the_limit(name):
    """The three retained Opt+Freq logs: Input and Standard orientation of the final
    evaluation differ, after the fit, by less than a tenth of the limit."""
    from hr1d.gaussian import TABLE_TOL, _fit_error, _orientations
    lines = (REAL.parent / name / f"{name}_optfreq.log").read_text(errors="replace").splitlines()
    geos, _ = _orientations(lines)
    head = max(n for n, ln in enumerate(lines) if "Harmonic frequencies" in ln)
    last = [g for g in geos if g[0] < head][-2:]
    assert [g[1] for g in last] == ["Input", "Standard"]
    assert _fit_error(last[0][3], last[1][3]) < TABLE_TOL / 10


# ================================================================ M23: one calculation per file
SP = job(1.17, tables=("Standard",), e=-109.2, route=f"#P {HF} SP", first=True)
SP_BARE = SP.split("\n", 1)[1]                              # without the line that opens a new run


@pytest.mark.parametrize("text", [FIRST.replace("Opt", "Opt Freq") + fjob(), fjob(route=f"#P {HF} Freq", first=True),
                                  job(1.15, freq=True), SP])
def test_one_job_and_the_opt_freq_pair_are_read(tmp_path, text):
    """Positive controls: a single job, and the pair Gaussian writes for "Opt Freq"."""
    rec = _reader(tmp_path, text)
    assert rec["n_jobs"] in (1, 2) and rec["job"] == rec["n_jobs"]
    assert rec["energy_ended_normally"] and rec["mult"] == 1


@pytest.mark.parametrize("text", [
    FIRST + fjob(route=f"#P {HF} Freq", first=True),                       # two runs appended
    FIRST + fjob(route=f"#P {HF} Freq"),                                   # --Link1--, not a continuation
    FIRST + fjob(route=f"#P {HF} Geom=Check Guess=Read Freq"),
    FIRST.replace(END, ERR) + fjob(),                                      # the optimisation failed
    FIRST.replace(END + "\n", "") + fjob(),                                # ... or never ended
    job(1.10, freq=True) + fjob(),                                         # frequencies in the first job too
    PAIR + SP,                                                             # a third job
    PAIR + job(1.17, e=-109.2, route=CHAIN.format(HF).replace("Freq", "SP"), first=False),
    SP + SP,
])
def test_other_files_with_several_jobs_are_refused(tmp_path, monkeypatch, capsys, text):
    """The decision of this round: files with more than one calculation are not
    interpreted.  Before, an unchained job was passed over with a note and the last
    frequency job was read; that needed rules for boundaries, chains and states
    that the reviewer broke three rounds running."""
    _refused_everywhere(tmp_path, monkeypatch, capsys, text, "one calculation per file")


@pytest.mark.parametrize("cut", ["frequency job", "single job"])
def test_second_route_section_inside_a_job_is_refused(tmp_path, monkeypatch, capsys, cut):
    """The reviewer's case (A2): the frequency job has no termination line and is
    followed by another calculation that starts with nothing but its route section.
    The two were read as one job: the unfinished frequency job was closed by the
    termination of the later one.  A job has one route section; a second one is
    refused."""
    freq = fjob() if cut == "frequency job" else fjob(route=f"#P {HF} Freq", first=True)
    head = FIRST if cut == "frequency job" else ""
    assert freq.endswith(END + "\n")
    bad = head + freq[:-len(END) - 1] + SP_BARE
    if head:
        _refused_everywhere(tmp_path, monkeypatch, capsys, bad, "second route section")
    else:                       # (the library takes the Opt+Freq pair; a single job is read by `hr1d g16`)
        with pytest.raises(ValueError, match="second route section"):
            _reader(tmp_path, bad)
        for name, text, ok in (("good.log", freq, True), ("bad.log", bad, False)):
            (tmp_path / name).write_text(text)
            assert (_standalone(tmp_path / name, tmp_path)[0] is not None) is ok
    # neighbours: the same two calculations with the boundary marked are two jobs
    for mark in (" Entering Gaussian System, Link 0=g16\n", " Link1:  Proceeding to internal job step number  3.\n"):
        with pytest.raises(ValueError, match="one calculation per file"):
            _reader(tmp_path, head + freq[:-len(END) - 1] + mark + SP_BARE)
    # and the unfinished job alone is read as unfinished
    rec = _reader(tmp_path, head + freq[:-len(END) - 1])
    assert not rec["frequencies_ended_normally"] and not rec["energy_ended_normally"]


@pytest.mark.parametrize("where", ["after the state", "before the state", "missing state"])
def test_a_later_route_cannot_supply_state_or_termination(tmp_path, where):
    """The other faces of A2: a state that the frequency job does not print, or its
    termination, must not come from a calculation appended without a boundary."""
    late = SP_BARE.replace("Multiplicity = 1", "Multiplicity = 3")
    freq = fjob(state=where != "missing state")
    bad = FIRST + freq[:-len(END) - 1] + late
    with pytest.raises(ValueError, match="second route section"):
        _reader(tmp_path, bad)
    with pytest.raises(ValueError, match="second route section|one calculation per file"):
        _reader(tmp_path, FIRST + SP_BARE + fjob(state=False))


def test_a_line_of_the_archive_entry_that_starts_with_the_route_is_not_a_route(tmp_path):
    """Gaussian repeats the route in the archive entry at the end of a job, folded
    at 70 columns; a fold can put the "#" at the start of a line.  That is not a
    second route section.  Calculation output inside an archive entry is refused:
    the entry holds none."""
    arch = [" 1\\1\\GINC-NODE\\Freq\\RHF\\STO-3G\\N2\\USER\\01-Dec-2026\\0\\\\",
            " #P Geom=AllCheck Guess=TCheck SCRF=Check GenChk HF/STO-3G Freq",
            " \\\\title\\\\0,1\\N,0.,0.,-0.575\\N,0.,0.,0.575\\\\Version=ES64L-G16RevC.02\\HF=-109.1\\\\",
            " @"]
    freq = fjob()
    ok = FIRST + freq[:-len(END) - 1] + "\n".join(arch) + "\n" + END + "\n"
    rec = _reader(tmp_path, ok)
    assert rec["frequencies_ended_normally"] and _dist(rec) == pytest.approx(1.15, abs=1e-6)
    hidden = arch[:2] + [SCF.format(-109.3)] + arch[2:]
    with pytest.raises(ValueError, match="archive"):
        _reader(tmp_path, FIRST + freq[:-len(END) - 1] + "\n".join(hidden) + "\n" + END + "\n")
    # an entry that never closes hides nothing: the route after it is seen
    with pytest.raises(ValueError, match="second route section|archive"):
        _reader(tmp_path, FIRST + freq[:-len(END) - 1] + arch[0] + "\n" + SP_BARE)


def test_a_title_that_starts_with_the_route_sign_is_refused_with_its_reason(tmp_path):
    """A title line "# ..." is printed like a route section and cannot be told from
    one.  It is refused, and the message says what to change."""
    one = fjob(route=f"#P {HF} Freq", first=True)
    bad = one.replace(" Charge", BAR + "\n # nitrogen, second try\n" + BAR + "\n Charge", 1)
    with pytest.raises(ValueError, match="second route section.*title"):
        _reader(tmp_path, bad)


LONG = ["SCF=Tight", "Integral=UltraFine", "NoSymm", "Guess=Read", "MaxDisk=1GB", "IOp(1/7=30)", "Pop=None"]


def _long_route(last, method=HF):
    return f"#P {method} Freq\n " + "\n ".join(LONG) + "\n " + last


def test_route_is_read_to_the_line_that_closes_it(tmp_path, monkeypatch):
    """The reviewer's case (B): the route was read over six lines at most, and a
    Geom=AllCheck or a Freq=Numer on a later line was not seen."""
    from hr1d.gaussian import parse_log
    _no_backend(monkeypatch)
    # numerical frequencies named on the ninth line
    with pytest.raises(ValueError, match="numerical"):
        _reader(tmp_path, fjob(route=_long_route("Freq=Numer"), first=True))
    assert _reader(tmp_path, fjob(route=_long_route("Geom=NoCrowd"), first=True))["n_jobs"] == 1
    # the continuation named on the ninth line: the pair is read as a pair ...
    rec = _reader(tmp_path, FIRST + fjob(route=_long_route("Geom=AllCheck")))
    assert rec["n_jobs"] == 2 and "allcheck" in rec["job_route"].lower()
    # ... and its contradiction is seen
    with pytest.raises(ValueError, match="contradicts"):
        _reader(tmp_path, FIRST + fjob(route=_long_route("Geom=AllCheck"), mult=3, label="UHF"))
    # the same keywords after a line that ends in a blank, as Gaussian folds a route
    with pytest.raises(ValueError, match="numerical"):
        _reader(tmp_path, fjob(route=_long_route("Freq=Numer").replace("\n", " \n"), first=True))
    assert _reader(tmp_path, FIRST + fjob(route=_long_route("Geom=AllCheck").replace("\n", " \n")))["n_jobs"] == 2
    # a keyword folded in the middle of a word, as Gaussian folds it
    folded = CHAIN.format(HF).replace("Geom=AllCheck", "Geom=All\n Check")
    assert _reader(tmp_path, FIRST + fjob(route=folded))["n_jobs"] == 2
    # a route that is never closed is refused, not cut short
    open_route = fjob(route=f"#P {HF} Freq", first=True).replace(f" #P {HF} Freq\n{BAR}\n", f" #P {HF} Freq\n", 1)
    with pytest.raises(ValueError, match="route section.*not closed"):
        _reader(tmp_path, open_route)


def test_scan_file_with_a_second_route_section_is_refused(tmp_path, monkeypatch):
    """The scan reader takes the points, the state and the route from the whole
    file: the same boundary rule applies."""
    from hr1d.gaussian import parse_scan
    _no_backend(monkeypatch)
    S, d = _entry(tmp_path, smiles="CC", name="ethane", backend="g16")
    scan = d / "ethane_scan1.log"
    assert len(parse_scan(scan)["theta_deg"]) == 13
    text = scan.read_text()
    last = " Normal termination"
    assert text.count(last) == 1
    scan.write_text(text.replace(last, BAR + "\n #P B3LYP/CBSB7 SP\n" + BAR + "\n" + last))
    with pytest.raises(ValueError, match="second route section"):
        parse_scan(scan)
    sp, msgs = S.collect(d, strict=False, accept_unverified=True)
    assert sp is None or not sp["rotors"], msgs


@needs_logs
def test_real_log_with_an_appended_calculation_is_refused(tmp_path, monkeypatch):
    """The reviewer's control on the retained log of C: the last normal termination
    is cut and a calculation with its own route, state, geometry, energy and
    termination is appended.  Before: verified, with the frequency job "ended
    normally".  The intact log and the cut log are the neighbours."""
    from hr1d import smiles as S
    from hr1d.gaussian import parse_log
    _no_backend(monkeypatch)
    d = tmp_path / "C"
    shutil.copytree(REAL, d)
    log = d / "C_optfreq.log"
    sp, _ = S.collect(d)
    assert json.loads((d / S.PROVENANCE).read_text())["status"] == "verified"
    assert _s300(sp) == pytest.approx(93.1787119526, abs=1e-9)
    lines = log.read_text(errors="replace").splitlines()
    ends = [n for n, ln in enumerate(lines) if ln.startswith(" Normal termination of Gaussian")]
    assert len(ends) == 2
    cut = lines[:ends[-1]]
    geo = next(n for n in range(len(lines) - 1, -1, -1) if "Standard orientation:" in lines[n])
    stop = next(n for n in range(geo + 5, len(lines)) if lines[n].strip().startswith("-----"))
    scf = [ln for ln in lines if "SCF Done:" in ln][-1]
    state = next(ln for ln in lines if "Multiplicity =" in ln)
    more = [BAR, " #P UB3LYP/6-311G(2d,d,p) SP", BAR, state, *lines[geo:stop + 1], scf, lines[ends[-1]]]
    log.write_text("\n".join(cut + more) + "\n")
    with pytest.raises(ValueError, match="second route section"):
        parse_log(log)
    for kw in ({}, dict(strict=False, accept_unverified=True)):
        try:
            got = S.collect(d, **kw)[0]
        except ValueError:
            got = None
        assert got is None
    log.write_text("\n".join(cut) + "\n")                   # the cut log alone: unfinished, not closed
    rec = parse_log(log)
    assert rec["n_jobs"] == 2 and not rec["frequencies_ended_normally"]


# ================================================================ M24: state, charge and level in the pair
@pytest.mark.parametrize("states", [(3, 3, 1), (3, 1, 1), (3, None, 1), (1, None, 1), (1, 1, None), (1, 1, 1)])
def test_chains_of_three_jobs_are_refused_whatever_they_state(tmp_path, states):
    """The reviewer's case (A3): three jobs chained with Geom=AllCheck, multiplicity
    3, not stated, 1: accepted, because only neighbours were compared.  Chains
    longer than the Opt+Freq pair are no longer read, so there is no state to carry
    across a job that prints none; the consistent chains are refused with the rest."""
    text = ""
    for k, m in enumerate(states):
        kw = dict(state=m is not None, mult=m or 1, label="UHF" if m == 3 else "RHF")
        text += (job(1.15, e=-109.1, **kw) if k == 0 else
                 job(1.15, e=-109.1, first=False, route=CHAIN.format(HF).replace("Freq", "SP"), **kw) if k == 1
                 else fjob(**kw))
    with pytest.raises(ValueError, match="one calculation per file"):
        _reader(tmp_path, text)


@pytest.mark.parametrize("first,second,outcome", [
    (dict(), dict(), "verified"),
    (dict(mult=3, label="UHF"), dict(), "refused"),
    (dict(), dict(mult=3, label="UHF"), "refused"),
    (dict(charge=1, mult=2, label="UHF"), dict(), "refused"),
    (dict(), dict(charge=-1, mult=2, label="UHF"), "refused"),
    (dict(state=False), dict(), "verified"),              # the optimisation prints none: nothing to contradict
    (dict(), dict(state=False), "unverified"),            # the frequency job prints none: not filled in
    (dict(mult=3, label="UHF"), dict(state=False), "unverified"),
])
def test_state_of_the_pair(tmp_path, monkeypatch, first, second, outcome):
    """In the pair the two statements of charge and multiplicity are compared, and
    a missing one is not filled in from the other job."""
    _no_backend(monkeypatch)
    text = job(**{**OPT, **first}) + fjob(**second)
    S, d, log = n2(tmp_path, text)
    if outcome == "refused":
        with pytest.raises(ValueError, match="contradicts"):
            _reader(tmp_path, text)
        assert S.collect(d, strict=False, accept_unverified=True)[0] is None
        return
    rec = _reader(tmp_path, text)
    assert (rec["charge"], rec["mult"]) == ((None, None) if second.get("state") is False else (0, 1))
    if outcome == "unverified":
        try:
            plain = S.collect(d)[0]
        except ValueError:
            plain = None
        assert plain is None and _standalone(log, tmp_path)[0] is None
    sp, _ = S.collect(d, accept_unverified=True)
    assert json.loads((d / S.PROVENANCE).read_text())["status"] == outcome


@pytest.mark.parametrize("second,ok", [
    (dict(), True),
    (dict(route=CHAIN.format("UHF/STO-3G")), True),                       # Gaussian's own spelling
    (dict(route=CHAIN.format("B3LYP/STO-3G"), label="UB3LYP"), False),
    (dict(route=CHAIN.format("HF/6-31G(d)"), basis_line="6-31G(d) (6D, 7F)"), False),
    (dict(basis_line="6-31G(d) (6D, 7F)"), False),
])
def test_level_of_the_pair(tmp_path, second, ok):
    """The analogue for the level of theory: the two jobs of the pair are at one
    level, or the file is refused."""
    text = FIRST + fjob(**second)
    if ok:
        assert _reader(tmp_path, text)["level"] == ("hf", "sto-3g")
    else:
        with pytest.raises(ValueError, match="different levels"):
            _reader(tmp_path, text)


# ================================================================ M25: rows of the normal-mode displacements
def _blocks(lines, hp):
    """(first row, number of rows) of every displacement block of the format."""
    if hp:
        heads = [n for n, ln in enumerate(lines) if "Coord Atom Element" in ln]
    else:
        heads = [n for n, ln in enumerate(lines) if ln.split()[:2] == ["Atom", "AN"]]
    out = []
    for h in heads:
        k = h + 1
        while k < len(lines) and len(lines[k].split()) > 3 and lines[k].split()[0].isdigit() \
                and "." in lines[k].split()[-1]:
            k += 1
        out.append((h + 1, k - h - 1))
    return out


def _swap(ln, a, n, i, j):
    ln[a + i], ln[a + j] = ln[a + j], ln[a + i]


def _field(ln, a, k, col, new):
    p = ln[a + k].split()
    p[col] = new
    ln[a + k] = "  " + "  ".join(p)


ROW_FAULTS = {
    "carbon and hydrogen rows exchanged": lambda ln, a, n, s: _swap(ln, a, n, 1 * s, 2 * s),
    "two hydrogen rows exchanged": lambda ln, a, n, s: _swap(ln, a, n, 2 * s, 3 * s),
    "row repeated": lambda ln, a, n, s: ln.__setitem__(a + 3 * s, ln[a + 2 * s]),
    "row missing": lambda ln, a, n, s: ln.__delitem__(a + 3 * s),
    "last row missing": lambda ln, a, n, s: ln.__delitem__(a + n - 1),
    "row added": lambda ln, a, n, s: ln.insert(a + n, ln[a + n - 1]),
    "atomic number changed": lambda ln, a, n, s: _field(ln, a, 2 * s, 2 if s == 3 else 1, "9"),
    "value not a number": lambda ln, a, n, s: _field(ln, a, 2 * s, 4, "NaN"),
    "value overflowed": lambda ln, a, n, s: _field(ln, a, 2 * s, 4, "*******"),
    "value missing": lambda ln, a, n, s: ln.__setitem__(a + 2 * s, " ".join(ln[a + 2 * s].split()[:-1])),
    "value added": lambda ln, a, n, s: ln.__setitem__(a + 2 * s, ln[a + 2 * s] + "   0.01"),
}


def _ethane(tmp, fmt):
    """A Gaussian entry for ethane with the frequency log in the wanted format."""
    from hr1d.gaussian import parse_log
    S, d, log = _g16(tmp)
    if fmt != "ordinary":
        r = parse_log(log)
        fake_g16.freq_log(log, r["symbols"], r["coords"], r["energy_hartree"], r["frequencies"], r["modes"],
                          hpmodes=True, sigma=r["sigma_ext"])
    return S, d, log


@pytest.mark.parametrize("fmt", ["ordinary", "high precision", "ordinary rows of a high-precision file"])
@pytest.mark.parametrize("block", ["first", "last"])
@pytest.mark.parametrize("fault", sorted(ROW_FAULTS))
def test_displacement_rows_must_name_their_atoms(tmp_path, monkeypatch, fmt, block, fault):
    """The reviewer's case (A4): two rows of the normal-mode displacements exchanged
    in the log; the rows were taken by position, another mode was matched to a rotor
    and the entry stayed verified with another entropy.  Every row must carry the
    number and the atomic number of the atom at its position, every block must hold
    exactly one row for each atom (three in the high-precision layout) with one
    finite value for each coordinate of each mode; otherwise the file is refused.
    Nothing is reordered."""
    from hr1d.gaussian import parse_log
    _no_backend(monkeypatch)
    S, d, log = _ethane(tmp_path, fmt)
    sp, _ = S.collect(d)
    assert sp is not None and json.loads((d / S.PROVENANCE).read_text())["status"] == "verified"
    built = (d / "species.json").read_text()
    ln = log.read_text().splitlines()
    hp = fmt == "high precision"
    a, n = _blocks(ln, hp)[0 if block == "first" else -1]
    assert n == (24 if hp else 8)
    ROW_FAULTS[fault](ln, a, n, 3 if hp else 1)
    log.write_text("\n".join(ln) + "\n")
    with pytest.raises(ValueError, match="normal-mode|frequency section"):
        parse_log(log)
    for _ in range(2):                                      # the species built before is not served
        try:
            got = S.ensure("CC", tmp_path, backend="g16", allow_partial=True, accept_unverified=True, **LVL)[0]
        except ValueError:
            got = None
        assert got is None
    assert (d / "species.json").read_text() == built        # and not rebuilt
    (d / "species.json").unlink()
    (d / S.PROVENANCE).unlink()
    try:
        fresh = S.collect(d, strict=False, accept_unverified=True)[0]
    except ValueError:
        fresh = None
    assert fresh is None
    assert _standalone(log, tmp_path)[0] is None


@pytest.mark.parametrize("fmt", ["ordinary", "high precision"])
def test_intact_displacement_blocks_are_read_as_before(tmp_path, monkeypatch, fmt):
    from hr1d.gaussian import parse_log
    _no_backend(monkeypatch)
    S, d, log = _ethane(tmp_path, fmt)
    r = parse_log(log)
    assert r["modes"].shape == (18, 24) and np.all(np.isfinite(r["modes"]))
    assert S.collect(d)[0] is not None


def test_two_formats_of_one_file_must_agree(tmp_path, monkeypatch):
    """A file with both layouts (Freq=HPModes) prints every frequency twice."""
    from hr1d.gaussian import parse_log
    _no_backend(monkeypatch)
    S, d, log = _ethane(tmp_path, "high precision")
    ln = log.read_text().splitlines()
    k = max(n for n, x in enumerate(ln) if x.startswith(" Frequencies -- "))
    p = ln[k].split()
    ln[k] = " Frequencies -- " + "".join(f"{float(v) + (7.0 if i == 0 else 0):11.4f}            " for i, v in enumerate(p[2:]))
    log.write_text("\n".join(ln) + "\n")
    with pytest.raises(ValueError, match="do not give the same frequencies"):
        parse_log(log)


@pytest.mark.parametrize("fmt", ["ordinary", "high precision"])
@pytest.mark.parametrize("edit", ["delete", "repeat"])
def test_block_without_its_frequency_line_is_refused(tmp_path, monkeypatch, fmt, edit):
    """Found by the line-by-line check of this round (audit/checks/chk10_lines.py): with
    the "Frequencies" line of one block deleted, the block was passed over and the
    file was read with three (five) frequencies fewer."""
    from hr1d.gaussian import parse_log
    _no_backend(monkeypatch)
    S, d, log = _ethane(tmp_path, fmt)
    ln = log.read_text().splitlines()
    mark = " Frequencies --- " if fmt != "ordinary" else " Frequencies -- "
    k = [n for n, x in enumerate(ln) if mark in x or x.startswith(mark)][1]
    ln[k:k + 1] = [] if edit == "delete" else [ln[k], ln[k]]
    log.write_text("\n".join(ln) + "\n")
    with pytest.raises(ValueError, match="normal-mode|frequencies"):
        parse_log(log)
    assert _standalone(log, tmp_path)[0] is None


@needs_logs
def test_real_log_with_two_displacement_rows_exchanged_is_refused(tmp_path, monkeypatch):
    """The reviewer's control: rows of atoms 1 (Cl) and 2 (C) of the first block of
    the retained log of C exchanged.  Before: verified, modes 87.46, 190.26 and
    242.71 removed in place of 87.46, 48.04 and 242.71, S(300 K) 95.8504836650 in
    place of 93.1787119526 cal/mol/K."""
    from hr1d import smiles as S
    from hr1d.gaussian import parse_log
    _no_backend(monkeypatch)
    d = tmp_path / "C"
    shutil.copytree(REAL, d)
    log = d / "C_optfreq.log"
    sp, _ = S.collect(d)
    assert _s300(sp) == pytest.approx(93.1787119526, abs=1e-9)
    ln = log.read_text(errors="replace").splitlines()
    a, n = _blocks(ln, False)[0]
    assert ln[a].split()[:2] == ["1", "17"] and ln[a + 1].split()[:2] == ["2", "6"] and n == len(sp["symbols"])
    _swap(ln, a, n, 0, 1)
    log.write_text("\n".join(ln) + "\n")
    with pytest.raises(ValueError, match="normal-mode"):
        parse_log(log)
    for kw in ({}, dict(strict=False, accept_unverified=True)):
        try:
            got = S.collect(d, **kw)[0]
        except ValueError:
            got = None
        assert got is None


# ================================================================ enumeration under the new contract
def _files(n_jobs):
    """Every file of n_jobs N2 jobs over: tables printed, frequencies, state, energy,
    termination, and whether the job continues the one before it.  Each job has its
    own bond length, energy and symmetry number."""
    tables = [(), ("Input",), ("Standard",), ("Input", "Standard")] if n_jobs < 3 else [(), ("Input", "Standard")]
    per_job = list(itertools.product(tables, [False, True], [True, False], [True, False],
                                     [END, None] if n_jobs < 3 else [END], [False, True]))
    for combo in itertools.product(per_job, repeat=n_jobs):
        jobs, text = [], ""
        for j, (tab, freq, state, energy, end, cont) in enumerate(combo):
            if j == 0 and cont:
                break                                       # the first job continues nothing
            spec = dict(dist=1.10 + 0.02 * j, tables=tab, freq=freq, state=state,
                        e=-109.0 - j if energy else None, sigma=j + 1, end=end, cont=cont)
            jobs.append(spec)
            text += job(spec["dist"], tables=tab, freq=freq, state=state, e=spec["e"], sigma=spec["sigma"],
                        end=end, first=not cont, route=CHAIN.format(HF) if cont else None)
        else:
            yield text, jobs


@pytest.mark.parametrize("n_jobs", [1, 2, 3])
def test_enumeration_of_files_under_the_one_calculation_rule(tmp_path, n_jobs):
    """The expected outcome is worked out here from the description of the jobs.
    Read: one job, or two of which the second continues a first that ended normally
    and printed no frequencies; the record is the last job's (None where it prints
    nothing) and that job prints a geometry.  Everything else is refused."""
    from hr1d.gaussian import parse_log
    p = tmp_path / "f.log"
    seen, wrong = dict(files=0, read=0, refused=0), []
    for text, jobs in _files(n_jobs):
        seen["files"] += 1
        want = jobs[-1]
        readable = bool(want["tables"]) and (
            n_jobs == 1 or (n_jobs == 2 and want["cont"] and jobs[0]["end"] and not jobs[0]["freq"]))
        p.write_text(text)
        try:
            rec = parse_log(p)
        except ValueError as e:
            seen["refused"] += 1
            if readable:
                wrong.append(("refused a readable file", str(e)[-90:], jobs))
            continue
        seen["read"] += 1
        got = (round(_dist(rec), 6), rec["energy_hartree"], rec["mult"], rec["sigma_ext"], rec["job"],
               rec["frequencies_ended_normally"], rec["energy_ended_normally"])
        exp = (round(want["dist"], 6), want["e"], 1 if want["state"] else None,
               want["sigma"] if want["freq"] else None, n_jobs,
               bool(want["freq"] and want["end"]), bool(want["e"] is not None and want["end"]))
        if not readable:
            wrong.append(("read a file outside the rule", got, jobs))
        elif got != exp:
            wrong.append((got, exp, jobs))
    assert not wrong, (len(wrong), wrong[:3])
    assert seen["read"] == {1: 48, 2: 768, 3: 0}[n_jobs], seen
    assert seen["files"] == {1: 64, 2: 8192, 3: 16384}[n_jobs], seen


# ================================================================ B: a stored species is reused without its sources
RX = ["--backend", "psi4", "--method", LVL["method"], "--basis", LVL["basis"], "-T", "300"]


def _psi4_library(root):
    from hr1d import smiles as S
    dirs = {}
    for smi, name in (("CCO", "ethanol"), ("C=C", "ethene"), ("O", "water")):
        dirs[name] = _entry(root, smiles=smi, name=name)[1]
        assert S.ensure(smi, root, backend="psi4", **LVL)[0] is not None
    _index(root, **{"CCO": "ethanol", "C=C": "ethene", "O": "water"})
    return S, dirs


@pytest.mark.parametrize("gone", ["nothing", "frequency record", "one scan", "every record", "every record of every species"])
def test_reaction_reuses_stored_species_without_source_records(tmp_path, monkeypatch, capsys, gone):
    """The reviewer's case (B, a regression of the last candidate): a stored ethanol
    with an intact build record, whose Psi4 frequency record (or all of its records)
    had been removed, was still served by a lookup but stopped the reaction command
    in both directions, because the check for starting a calculation was applied to
    a species that needs none.  Reuse of a stored species is judged as a lookup
    judges it; the check for starting or resuming applies only where something would
    be started."""
    import hr1d.psi4_backend as B
    started = []
    monkeypatch.setattr(B, "run", lambda d, **k: started.append(Path(d).name))
    S, dirs = _psi4_library(tmp_path)
    code, ref = _rxn(["CCO>>C=C.O", "--lib", str(tmp_path), *RX], capsys)
    assert code in (0, None)
    table = [ln for ln in ref.splitlines() if ln.strip().startswith("300.00")]
    assert len(table) == 1
    names = {"nothing": [], "frequency record": ["psi4_freq.json"], "one scan": ["psi4_scan1.json"],
             "every record": ["psi4_freq.json", "psi4_scan1.json", "psi4_scan2.json"]}
    if gone == "every record of every species":
        for d in dirs.values():
            for f in d.glob("psi4_*.json"):
                f.unlink()
    else:
        for n in names[gone]:
            (dirs["ethanol"] / n).unlink()
    before = {n: (d / "species.json").read_bytes() for n, d in dirs.items()}
    assert S.ensure("CCO", tmp_path, backend="psi4", compute=False, **LVL)[0] is not None
    for order in ("CCO>>C=C.O", "C=C.O>>CCO"):
        for extra in ([], ["--plan"]):
            code, text = _rxn([order, "--lib", str(tmp_path), *RX, *extra], capsys)
            assert code in (0, None) and started == [], (order, extra, text)
            assert "no calculation is started for any species" not in text, text
            if not extra and order.startswith("CCO"):
                assert [ln for ln in text.splitlines() if ln.strip().startswith("300.00")] == table
            if gone != "nothing" and not extra:
                assert "taken on its build record" in text, text
    assert before == {n: (d / "species.json").read_bytes() for n, d in dirs.items()}


@pytest.mark.parametrize("fault", ["species edited", "record edited", "record of another entry", "record removed",
                                   "species removed", "records of two kinds", "needs consent"])
@pytest.mark.parametrize("gone", ["frequency record", "every record"])
def test_reaction_still_refuses_orphaned_and_contradictory_entries(tmp_path, monkeypatch, capsys, fault, gone):
    """The other side: without its sources a species stands on its build record
    alone.  If that record is damaged, missing or another entry's, or results are
    there without the species they would belong to, the reaction is refused in both
    directions and nothing is started for the other species; a species that needs
    consent is served only with it."""
    import hr1d.psi4_backend as B
    started = []
    monkeypatch.setattr(B, "run", lambda d, **k: started.append(Path(d).name))
    legacy = fault == "needs consent"
    from hr1d import smiles as S
    dirs = {}
    for smi, name in (("CCO", "ethanol"), ("C=C", "ethene")):
        dirs[name] = _entry(tmp_path, smiles=smi, name=name, legacy=legacy and name == "ethanol")[1]
        assert S.ensure(smi, tmp_path, backend="psi4", accept_unverified=True, **LVL)[0] is not None
    d = dirs["ethanol"]
    for n in (["psi4_freq.json"] if gone == "frequency record" else [f.name for f in d.glob("psi4_*.json")]):
        (d / n).unlink()
    prov = d / S.PROVENANCE
    if fault == "species edited":
        sp = json.loads((d / "species.json").read_text())
        sp["energy_hartree"] -= 0.001
        (d / "species.json").write_text(json.dumps(sp))
    elif fault == "record edited":
        rec = json.loads(prov.read_text())
        rec["status"] = "verified" if rec["status"] != "verified" else "partial"
        prov.write_text(json.dumps(rec))
    elif fault == "record of another entry":
        shutil.copy(dirs["ethene"] / S.PROVENANCE, prov)
    elif fault == "record removed":
        prov.unlink()
    elif fault == "species removed":
        (d / "species.json").unlink()
    elif fault == "records of two kinds":
        (d / "ethanol_optfreq.log").write_text("x")
    # water is not in the library: it is what would be started
    consent = fault == "needs consent"
    for order in ("CCO>>C=C.O", "C=C.O>>CCO"):
        code, text = _rxn([order, "--lib", str(tmp_path), *RX], capsys)
        assert code not in (0, None), text
        if not consent:
            assert started == [] and "no calculation is started for any species" in text, (order, text)
    if consent:
        code, text = _rxn(["CCO>>C=C.O", "--lib", str(tmp_path), *RX, "--accept-unverified"], capsys)
        assert "unverified" in text and "taken on its build record" in text, text


def test_gaussian_library_is_reused_without_its_logs(tmp_path, monkeypatch, capsys):
    """The same for the Gaussian route: species built from logs that were then moved
    away are served on their build records, in both directions of the reaction."""
    from hr1d import smiles as S
    _no_backend(monkeypatch)
    for smi, name in (("CCO", "ethanol"), ("C=C", "ethene"), ("O", "water")):
        d = _entry(tmp_path, smiles=smi, name=name, backend="g16")[1]
        assert S.ensure(smi, tmp_path, backend="g16", **LVL)[0] is not None
        for f in d.glob("*.log"):
            f.unlink()
    rx = ["--lib", str(tmp_path), "--backend", "g16", "--method", LVL["method"], "--basis", LVL["basis"], "-T", "300"]
    for order in ("CCO>>C=C.O", "C=C.O>>CCO"):
        code, text = _rxn([order, *rx], capsys)
        assert code in (0, None) and "taken on its build record" in text, text


@pytest.mark.parametrize("backend", ["g16", "psi4"])
def test_reaction_prepares_nothing_when_an_entry_is_refused(tmp_path, monkeypatch, capsys, backend):
    """The reviewer's case (B): with an unreadable Gaussian output for one species
    the command prepared the input directories of the others before it stopped.
    What a collection of an entry would refuse is found before anything is prepared
    or started, for both programs."""
    import hr1d.psi4_backend as B
    from hr1d import smiles as S
    started = []
    monkeypatch.setattr(B, "run", lambda d, **k: started.append(Path(d).name))
    d = S.prepare("CCO", tmp_path, backend=backend)
    if backend == "g16":
        (d / f"{d.name}_optfreq.log").write_text("incomplete output")
    else:
        (d / "psi4_freq.json").write_text("{}")
    for order in ("O.C=C>>CCO", "CCO>>C=C.O"):
        code, text = _rxn([order, "--lib", str(tmp_path), "--backend", backend], capsys)
        assert code not in (0, None) and started == []
        assert "no calculation is started for any species" in text, text
        assert sorted(p.name for p in tmp_path.iterdir() if p.is_dir()) == [d.name]
