"""Controls for the tenth round of the independent review (commit 1135093).

Three findings, all in the Gaussian reader, and their intact neighbours:

M26  the charge, the multiplicity and the rotational symmetry number are taken
     from the lines where Gaussian prints them, not from a title, an archive entry
     or other text that holds the same words;
M23  (extended) a fragment of another calculation after the frequency section
     (a geometry, an energy, a statement of charge and multiplicity) is refused: it
     cannot lend the frequency job a termination line, a state or a symmetry number;
M22  (extended) a standard orientation followed by an input orientation of the same
     structure is one evaluation, and the geometry returned is in the frame of the
     normal modes.

Written before the corrections and run against an untouched copy of 1135093
(audit/evidence/round11/tests_round11_on_candidate.txt).  The made-up logs are N2 at
HF/STO-3G with made-up numbers (SYNTHETIC); the tests marked needs_logs edit copies
of the retained log of species C and are skipped without it.  No test starts a
calculation.
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))

import fake_g16  # noqa: E402
from test_review_round5 import _no_backend  # noqa: E402
from test_review_round9 import (BAR, END, N2_KW, OPT, REAL, S_115, _along, _dist, _rxn, _s300,  # noqa: E402
                                _standalone, fq, job, n2, needs_logs)
from test_review_round10 import FIRST, PAIR, SCF, _reader, _refused_everywhere, fjob  # noqa: E402

S_C = 93.1787119526                                         # S(300 K) of species C, cal/mol/K
STATE = " Charge =  0 Multiplicity = {}"
SIGMA4 = " Rotational symmetry number  4."
RXN = ["N#N>>N#N", "--backend", "g16", "--method", "HF", "--basis", "STO-3G", "-T", "300"]


def titled(text, *title):
    """The job with a title section after its route section, as Gaussian prints it:
    a dashed line, the title, a dashed line.  SYNTHETIC."""
    ln = text.split("\n")
    bars = [n for n, x in enumerate(ln) if x == BAR]
    assert len(bars) >= 2 and ln[bars[0] + 1].startswith(" #")
    dash = " " + "-" * max(len(t.strip()) for t in title)
    return "\n".join(ln[:bars[1] + 1] + [dash, *title, dash] + ln[bars[1] + 1:])


def _status(S, d):
    return json.loads((d / S.PROVENANCE).read_text())["status"]


def _collect(S, d, **kw):
    try:
        return S.collect(d, **kw)[0]
    except ValueError:
        return None


# ================================================================ M26: the state is read where Gaussian prints it
@pytest.mark.parametrize("title", [" reference only Charge =  0 Multiplicity = 1", STATE.format(1),
                                   " reference only Charge =  0 Multiplicity = 3", STATE.format(3)])
def test_state_in_the_title_is_not_a_statement_of_the_job(tmp_path, monkeypatch, capsys, title):
    """The reviewer's case.  A frequency job that does not state its charge and
    multiplicity, with the words in its title (as part of a line, and as the whole
    line): the reader returns no state, the library asks for consent, the standalone
    command writes nothing, a species built before the edit is not served, and a
    reaction stops.  Before: the title was read; with the right multiplicity in it
    the entry was verified without consent."""
    _no_backend(monkeypatch)
    good = FIRST + titled(fjob(), " frequencies of nitrogen")
    bad = FIRST + titled(fjob(state=False), title)
    rec = _reader(tmp_path, bad)
    assert rec["charge"] is None and rec["mult"] is None
    assert _reader(tmp_path, good)["mult"] == 1
    lib = tmp_path / "lib"
    S, d, log = n2(lib, good)
    ask = dict(backend="g16", **N2_KW)
    p, _ = S.ensure("N#N", lib, **ask)
    assert p is not None and _status(S, d) == "verified"
    log.write_text(bad)                                     # edited after the build
    for _ in range(2):
        try:
            got = S.ensure("N#N", lib, **ask)[0]
        except ValueError:
            got = None
        assert got is None
    code, text = _rxn([*RXN, "--lib", str(lib)], capsys)
    assert code not in (0, None), text
    for name in ("species.json", S.PROVENANCE):
        (d / name).unlink(missing_ok=True)
    assert _collect(S, d) is None                           # a fresh collection: consent needed
    sp = _collect(S, d, strict=False, accept_unverified=True)
    assert sp is not None and _status(S, d) == "unverified"
    assert _standalone(log, tmp_path)[0] is None


@pytest.mark.parametrize("where", ["frequency job", "optimisation"])
@pytest.mark.parametrize("title", [" reference only Charge =  0 Multiplicity = 3", STATE.format(3),
                                   " Charge = 1 Multiplicity = 2"])
def test_title_that_contradicts_the_statement_does_not_stop_the_file(tmp_path, monkeypatch, title, where):
    """Neighbour: the job states its charge and multiplicity; a title with other
    numbers is a title.  (Before: refused as two different statements.)"""
    _no_backend(monkeypatch)
    text = (FIRST + titled(fjob(), title)) if where == "frequency job" else (titled(FIRST, title) + fjob())
    rec = _reader(tmp_path, text)
    assert (rec["charge"], rec["mult"]) == (0, 1)
    S, d, _ = n2(tmp_path / "lib", text)
    sp = _collect(S, d)
    assert sp is not None and _status(S, d) == "verified" and _s300(sp) == pytest.approx(S_115, abs=1e-9)
    assert _standalone(tmp_path / "reader.log", tmp_path)[0] is not None


def test_statement_of_the_job_is_read_with_and_without_a_title(tmp_path):
    """Neighbours: the statement after the title section, and in a log without one."""
    for text in (PAIR, FIRST + titled(fjob(), " frequencies of nitrogen"),
                 titled(FIRST, " two lines", " of title") + titled(fjob(mult=1), " N2")):
        rec = _reader(tmp_path, text)
        assert (rec["charge"], rec["mult"]) == (0, 1) and _dist(rec) == pytest.approx(1.15, abs=1e-6)
    rec = _reader(tmp_path, job(dist=1.10, e=-109.0, charge=1, mult=2)
                  + titled(fjob(charge=1, mult=2), " cation"))
    assert (rec["charge"], rec["mult"]) == (1, 2)


def test_two_statements_of_one_job_that_differ_are_still_refused(tmp_path):
    """Neighbour: two statements where Gaussian prints one, with different numbers."""
    text = FIRST + fjob().replace(STATE.format(1), STATE.format(1) + "\n" + STATE.format(3), 1)
    with pytest.raises(ValueError, match="more than once"):
        _reader(tmp_path, text)


# ================================================================ M26: the symmetry number
def _sigma_cases():
    plain = FIRST + titled(fjob(sigma=None), " frequencies of nitrogen")
    arch = [" 1\\1\\GINC-NODE\\Freq\\RHF\\STO-3G\\N2\\USER\\01-Dec-2026\\0\\\\#P Geom=AllCheck Freq\\\\",
            " title Rotational symmetry number  4. more text\\\\0,1\\N,0.,0.,-0.575\\N,0.,0.,0.575\\\\",
            " Version=ES64L-G16RevC.02\\HF=-109.1\\\\@"]
    f = fjob(sigma=None)
    return plain, {
        "title, whole line": FIRST + titled(fjob(sigma=None), SIGMA4),
        "title, part of a line": FIRST + titled(fjob(sigma=None), " see" + SIGMA4 + " of the dimer"),
        "archive entry": FIRST + f[:-len(END) - 1] + "\n".join(arch) + "\n" + END + "\n",
        "before the frequencies": FIRST + f.replace(" Harmonic frequencies", SIGMA4 + "\n Harmonic frequencies", 1),
    }


@pytest.mark.parametrize("case", ["title, whole line", "title, part of a line", "archive entry",
                                  "before the frequencies"])
def test_symmetry_number_in_other_text_is_not_read(tmp_path, monkeypatch, case):
    """The reviewer's case.  A frequency job that prints no rotational symmetry
    number, with the words in its title, in its archive entry, or in front of the
    frequency section: no symmetry number is read, and the entropy is that of the
    same file without the words, in the library and in the standalone command.
    Before: 4 was read and the entropy fell by R ln 4 under a verified record."""
    _no_backend(monkeypatch)
    plain, cases = _sigma_cases()
    assert _reader(tmp_path, plain)["sigma_ext"] is None
    assert _reader(tmp_path, cases[case])["sigma_ext"] is None
    got = []
    for k, text in enumerate((plain, cases[case])):
        S, d, log = n2(tmp_path / f"lib{k}", text)
        sp = _collect(S, d)
        assert sp is not None
        alone = _standalone(log, tmp_path)[0]
        assert alone is not None
        got.append((_s300(sp), _status(S, d), sp["sigma_ext"], _s300(alone)))
    assert got[0] == got[1], got


def test_symmetry_number_of_the_job_is_read_whatever_the_title_says(tmp_path, monkeypatch):
    """Neighbours: the number Gaussian prints after the frequencies is read; a title
    with another number is a title.  (Before: refused as two numbers.)  Two numbers
    after the frequencies are still refused."""
    _no_backend(monkeypatch)
    assert _reader(tmp_path, PAIR)["sigma_ext"] == 2
    text = FIRST + titled(fjob(), SIGMA4)
    assert _reader(tmp_path, text)["sigma_ext"] == 2
    S, d, _ = n2(tmp_path / "lib", text)
    sp = _collect(S, d)
    assert sp is not None and _s300(sp) == pytest.approx(S_115, abs=1e-9) and _status(S, d) == "verified"
    two = FIRST + fjob().replace(" Rotational symmetry number  2.", " Rotational symmetry number  2.\n" + SIGMA4)
    assert two != FIRST + fjob()
    with pytest.raises(ValueError, match="more than one rotational symmetry number"):
        _reader(tmp_path, two)


# ================================================================ M26 on the retained log of C
def _c_copy(tmp):
    d = Path(tmp) / "C"
    shutil.copytree(REAL, d)
    log = d / "C_optfreq.log"
    ln = log.read_text(errors="replace").splitlines()
    # the frequency job: title at line 2030 between dashed lines, statement at 2033,
    # symmetry number at 3036
    assert set(ln[2028].strip()) == {"-"} and set(ln[2031].strip()) == {"-"}
    assert ln[2032] == " Charge =  0 Multiplicity = 2" and ln[3035] == " Rotational symmetry number  1."
    return d, log, ln


@needs_logs
@pytest.mark.parametrize("title", [" reference only Charge =  0 Multiplicity = 2", " Charge =  0 Multiplicity = 2"])
def test_real_log_state_in_the_title_needs_consent(tmp_path, monkeypatch, title):
    """The reviewer's control on the retained log of C: the statement of the frequency
    job deleted, the words put in the title.  Before: a doublet was read, the entry
    was verified without consent and `hr1d g16` wrote a species."""
    from hr1d import smiles as S
    from hr1d.gaussian import parse_log
    _no_backend(monkeypatch)
    d, log, ln = _c_copy(tmp_path)
    sp = _collect(S, d)
    assert sp is not None and _s300(sp) == pytest.approx(S_C, abs=1e-9) and _status(S, d) == "verified"
    for plain in (True, False):
        out = list(ln)
        if not plain:
            out[2029] = title
        del out[2032]
        log.write_text("\n".join(out) + "\n")
        rec = parse_log(log)
        assert rec["charge"] is None and rec["mult"] is None, plain
        assert _collect(S, d) is None, plain                # lookup of the species built above
        for name in ("species.json", S.PROVENANCE):
            (d / name).unlink(missing_ok=True)
        assert _collect(S, d) is None, plain                # fresh collection
        assert not (d / "species.json").exists()
        assert _standalone(log, tmp_path)[0] is None, plain


@needs_logs
@pytest.mark.parametrize("where", ["title", "archive entry"])
def test_real_log_symmetry_number_in_other_text_changes_nothing(tmp_path, monkeypatch, where):
    """The reviewer's control on the retained log of C: the symmetry number line
    deleted, "Rotational symmetry number  4." put in the title or in the archive
    entry.  Before: S(300 K) 90.4238618944 in place of 93.1787119526 cal/mol/K,
    verified."""
    from hr1d import smiles as S
    from hr1d.gaussian import parse_log
    _no_backend(monkeypatch)
    d, log, ln = _c_copy(tmp_path)
    out = list(ln)
    if where == "title":
        out[2029] = SIGMA4
    else:
        k = max(n for n, x in enumerate(out) if x.startswith(" 1\\1\\"))
        assert k > 3035 and "\\\\" in out[k + 1]
        out[k + 1] = out[k + 1].replace("\\\\", "\\\\note" + SIGMA4 + " as given\\\\", 1)
    del out[3035]
    log.write_text("\n".join(out) + "\n")
    assert parse_log(log)["sigma_ext"] is None
    sp = _collect(S, d)
    assert sp is not None and _s300(sp) == pytest.approx(S_C, abs=1e-9)
    alone = _standalone(log, tmp_path)[0]
    assert alone is not None and alone["sigma_ext"] == sp["sigma_ext"]


# ================================================================ M23: nothing of a calculation after the frequencies
TABLE = fake_g16._orientation(["N", "N"], _along(1.30), "Standard")
CUT = fjob()[:-len(END) - 1]                                # the frequency job without its termination line
FRAGMENTS = {
    "state, geometry, energy": [STATE.format(1), TABLE, SCF.format(-109.9)],
    "geometry and energy": [TABLE, SCF.format(-109.9)],
    "geometry": [TABLE],
    "energy": [SCF.format(-109.9)],
    "another state": [STATE.format(3)],
    "input orientation": [fake_g16._orientation(["N", "N"], _along(1.15), "Input")],
}


@pytest.mark.parametrize("name", list(FRAGMENTS))
def test_fragment_of_a_calculation_after_the_frequencies_is_refused(tmp_path, name):
    """The reviewer's case: the frequency job lost its termination line, and a piece
    of another calculation follows without a banner, a job step or a route section.
    Its termination line closed the frequency job.  Any geometry, energy or statement
    of charge and multiplicity after the frequency section is refused.  (A statement
    alone after the job's own termination line is outside every job and is not read.)"""
    bad = FIRST + CUT + "\n".join(FRAGMENTS[name]) + "\n" + END + "\n"
    with pytest.raises(ValueError, match="after its frequency section"):
        _reader(tmp_path, bad)
    if name != "another state":
        # after the job's own termination line the same lines are a third job
        with pytest.raises(ValueError, match="one calculation per file"):
            _reader(tmp_path, FIRST + fjob() + "\n".join(FRAGMENTS[name]) + "\n")


@pytest.mark.parametrize("own,frag", [
    (dict(), FRAGMENTS["state, geometry, energy"]),                          # lends a termination
    (dict(state=False), FRAGMENTS["state, geometry, energy"]),               # lends the state
    (dict(sigma=None), FRAGMENTS["geometry and energy"] + [SIGMA4]),         # lends a symmetry number
])
def test_fragment_lends_nothing_on_any_path(tmp_path, monkeypatch, capsys, own, frag):
    """The same through the reader, a fresh collection, a lookup after the edit (twice),
    `hr1d g16`, --energy-log and a reaction.  Before: the frequency job was taken as
    ended normally, and the fragment supplied a missing state without consent or a
    missing symmetry number."""
    bad = FIRST + fjob(**own)[:-len(END) - 1] + "\n".join(frag) + "\n" + END + "\n"
    _refused_everywhere(tmp_path, monkeypatch, capsys, bad, "after its frequency section")


def test_frequency_job_that_was_cut_or_carries_an_archive_entry_is_read_as_before(tmp_path):
    """Neighbours: the cut alone is read as a job that did not end normally; the
    thermochemistry and the archive entry after the frequencies are what a job
    prints."""
    rec = _reader(tmp_path, FIRST + CUT)
    assert not rec["frequencies_ended_normally"] and _dist(rec) == pytest.approx(1.15, abs=1e-6)
    arch = [" 1\\1\\GINC-NODE\\Freq\\RHF\\STO-3G\\N2\\USER\\01-Dec-2026\\0\\\\#P Geom=AllCheck Freq\\\\",
            " title\\\\0,1\\N,0.,0.,-0.575\\N,0.,0.,0.575\\\\Version=ES64L-G16RevC.02\\HF=-109.1\\\\@"]
    rec = _reader(tmp_path, FIRST + CUT + "\n".join(arch) + "\n" + END + "\n")
    assert rec["frequencies_ended_normally"] and rec["sigma_ext"] == 2 and rec["mult"] == 1
    # a line that repeats the statement of the job contradicts nothing (an earlier
    # control); where the job states nothing, the same line is not its statement
    rec = _reader(tmp_path, FIRST + CUT + STATE.format(1) + "\n" + END + "\n")
    assert rec["mult"] == 1
    with pytest.raises(ValueError, match="after its frequency section"):
        _reader(tmp_path, FIRST + fjob(state=False)[:-len(END) - 1] + STATE.format(1) + "\n" + END + "\n")


@needs_logs
@pytest.mark.parametrize("variant", ["termination", "state", "symmetry number"])
def test_real_log_with_a_fragment_after_the_frequencies_is_refused(tmp_path, monkeypatch, variant):
    """The reviewer's control on the retained log of C: the last line replaced by a
    statement of charge and multiplicity, the first orientation table of the
    optimisation, another SCF energy and a termination line.  Before: verified, and
    the fragment supplied the state (without consent) or a symmetry number of 4
    (S(300 K) 90.4238618944)."""
    from hr1d import smiles as S
    from hr1d.gaussian import parse_log
    _no_backend(monkeypatch)
    d, log, ln = _c_copy(tmp_path)
    assert "Normal termination" in ln[-1] and "orientation:" in ln[281] and "SCF Done" in ln[2293]
    frag = [ln[2032]] + ln[281:300] + [ln[2293].replace("1077.09025028", "1077.99025028"), ln[-1]]
    assert frag[-2] != ln[2293]
    body = ln[:-1]
    if variant == "state":
        body = ln[:2032] + ln[2033:-1]
    if variant == "symmetry number":
        body, frag = ln[:3035] + ln[3036:-1], frag[:-1] + [SIGMA4, ln[-1]]
    log.write_text("\n".join(body + frag) + "\n")
    with pytest.raises(ValueError, match="after its frequency section"):
        parse_log(log)
    for kw in ({}, dict(strict=False, accept_unverified=True)):
        assert _collect(S, d, **kw) is None
    assert _standalone(log, tmp_path)[0] is None
    log.write_text("\n".join(ln) + "\n")                    # restored: the entry is as before
    sp = _collect(S, d)
    assert sp is not None and _s300(sp) == pytest.approx(S_C, abs=1e-9)


# ================================================================ M22: the frame of the normal modes
FRAMES = {"Input": _along(1.15, axis=0), "Standard": _along(1.15, axis=2)}


def _stretch_alignment(rec):
    """|cos| of the angle between the bond and the displacement of atom 1 in the
    stretching mode: 1 when the geometry is in the frame of the normal modes."""
    bond = rec["coords"][1] - rec["coords"][0]
    mode = np.asarray(rec["modes"][0]).reshape(2, 3)
    return abs(mode[0] @ bond) / (np.linalg.norm(mode[0]) * np.linalg.norm(bond))


@pytest.mark.parametrize("tables", [("Input", "Standard"), ("Standard", "Input")])
def test_tables_of_one_structure_give_the_frame_of_the_modes_in_either_order(tmp_path, monkeypatch, tables):
    """The reviewer's case: the standard orientation printed before the input
    orientation of the same structure, with nothing between them.  The two are one
    evaluation; the geometry returned is the standard orientation, in which the
    modes are printed.  Before: the input orientation was returned, in another
    frame than the modes (for C the wrong modes were then replaced)."""
    _no_backend(monkeypatch)
    text = job(**OPT) + fq(1.15, tables=tables, coords=FRAMES)
    rec = _reader(tmp_path, text)
    assert np.allclose(rec["coords"], FRAMES["Standard"], atol=1e-9)
    assert _stretch_alignment(rec) == pytest.approx(1.0, abs=1e-9)
    S, d, log = n2(tmp_path / "lib", text)
    sp = _collect(S, d)
    assert sp is not None and _s300(sp) == pytest.approx(S_115, abs=1e-9)
    assert np.allclose(sp["coords"], FRAMES["Standard"], atol=1e-9)
    alone = _standalone(log, tmp_path)[0]
    assert alone is not None and np.allclose(alone["coords"], FRAMES["Standard"], atol=1e-9)


def test_other_orders_of_tables_are_read_as_before(tmp_path):
    """Neighbours.  An input orientation of another structure after a standard
    orientation is a new evaluation (round 9); a job that prints input orientations
    only (NoSymm) is read in that frame; an energy between the two tables separates
    them."""
    z = lambda r: _along(r, axis=2)                         # noqa: E731
    for seq, want in [
        ((("Input", 1.22), ("Standard", 1.22), ("Input", 1.15)), 1.15),
        ((("Standard", 1.22), ("Input", 1.15)), 1.15),
        ((("Input", 1.15),), 1.15),
        ((("Input", 1.22), -109.0, ("Input", 1.15)), 1.15),
        ((("Standard", 1.15), -109.0, ("Input", 1.15)), 1.15),
    ]:
        rec = _reader(tmp_path, FIRST + fjob(seq=seq))
        assert _dist(rec) == pytest.approx(want, abs=1e-6), seq
    # the structure that differs is returned in its own table, not in the earlier one
    rec = _reader(tmp_path, job(**OPT) + fq(1.15, tables=("Standard", "Input"),
                                            coords={"Standard": z(1.22), "Input": _along(1.15, axis=0)}))
    assert np.allclose(rec["coords"], _along(1.15, axis=0), atol=1e-9)
    rec = _reader(tmp_path, job(**OPT) + fq(1.15, tables=("Input",), coords=FRAMES))
    assert np.allclose(rec["coords"], FRAMES["Input"], atol=1e-9)
    # with an energy between them the two tables are two evaluations
    rec = _reader(tmp_path, FIRST + fjob(seq=(("Standard", 1.15, 2), -109.0, ("Input", 1.15, 0))))
    assert np.allclose(rec["coords"], _along(1.15, axis=0), atol=1e-9)


@needs_logs
def test_real_log_with_its_two_tables_exchanged_gives_the_same_species(tmp_path, monkeypatch):
    """The reviewer's control on the retained log of C: the input and the standard
    orientation of the frequency job (lines 2150-2168 and 2204-2222) exchanged,
    everything else as printed.  Before: verified, with the modes 359.88, 190.26 and
    3030.69 cm-1 replaced in place of 87.46, 48.04 and 242.71, and S(300 K)
    100.2370704255 in place of 93.1787119526 cal/mol/K."""
    from hr1d import smiles as S
    _no_backend(monkeypatch)
    d, log, ln = _c_copy(tmp_path)
    sp0 = _collect(S, d)
    assert sp0 is not None and [r["frequency"] for r in sp0["rotors"]] == [87.46, 48.04, 242.71]
    i, s = ln[2149:2168], ln[2203:2222]
    assert "Input orientation" in i[0] and "Standard orientation" in s[0]
    log.write_text("\n".join(ln[:2149] + s + ln[2168:2203] + i + ln[2222:]) + "\n")
    for name in ("species.json", S.PROVENANCE):
        (d / name).unlink(missing_ok=True)
    sp = _collect(S, d)
    assert sp is not None and _status(S, d) == "verified"
    assert [r["frequency"] for r in sp["rotors"]] == [87.46, 48.04, 242.71]
    assert _s300(sp) == pytest.approx(S_C, abs=1e-9)
    assert sp == sp0
    alone = _standalone(log, tmp_path)[0]
    assert alone is not None and np.allclose(alone["coords"], sp0["coords"], atol=1e-12)
