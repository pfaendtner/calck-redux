"""Regression tests for the findings of the seventh round of the independent review
(audit/response_round7.md).  Each test names the rule it protects.

All electronic-structure records used here are SYNTHETIC (made-up numbers in the
layout of the real records), except in the tests that need the local Gaussian logs
and are skipped without them.  No test starts a calculation.
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pytest

from hr1d.species import Species

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tests"))

from test_review_round5 import LVL, _entry, _no_backend, _psi4_sources, _sha  # noqa: E402
from test_review_round7 import (_as_mp2, _edit, _fresh, _lines, _lookup, _prov, _put,  # noqa: E402
                                _read, _rebind)

pytest.importorskip("rdkit")

REAL = ROOT / "data" / "g16" / "C"
needs_logs = pytest.mark.skipif(not (REAL / "C_optfreq.log").exists(),
                                reason="Gaussian log files are not in the repository")
EVERY = dict(allow_partial=True, accept_unverified=True)


# ---------------------------------------------------------------- helpers
def _ask(S, root, smiles, backend="psi4", **kw):
    """A lookup; a refusal by exception counts as a refusal with that message."""
    try:
        return _lookup(S, root, smiles, backend, **kw)
    except ValueError as e:
        return None, [str(e)]


def _never(S, d, tmp, word=None):
    """A fresh collection from these records gives nothing, under any option."""
    for kw in ({}, dict(strict=False, accept_unverified=True)):
        text, msgs, _ = _fresh(S, d, tmp, **kw)
        assert text in (None, "raise"), (kw, msgs)
        if word:
            assert word in (msgs if isinstance(msgs, str) else " | ".join(msgs)), (kw, msgs)


def _index(root, **names):
    (Path(root) / "index.json").write_text(json.dumps(names))


def _spare_h(meta):
    """A hydrogen that is in no scanned dihedral (0-based)."""
    used = {a - 1 for r in meta["rotors"] for a in r["dihedral"]}
    return next(k for k, s in enumerate(meta["symbols"]) if s == "H" and k not in used)


# ================================================================ A1: molecular identity
@pytest.mark.parametrize("backend", ["psi4", "g16"])
@pytest.mark.parametrize("index", ["unchanged", "removed", "edited too"])
def test_relabelled_entry_is_not_served_as_another_isomer(tmp_path, monkeypatch, backend, index):
    """The reviewer's case: the records of ethanol, with only canonical_smiles in
    meta.json changed to dimethyl ether (same atoms, same charge).  Asked for COC,
    the library rebuilt the entry "as COC", record checks passed, with the ethanol
    numbers."""
    _no_backend(monkeypatch)
    S, d = _entry(tmp_path, smiles="CCO", name="ethanol", backend=backend)
    _index(tmp_path, CCO="ethanol")
    assert _lookup(S, tmp_path, "CCO", backend)[0] is not None
    before = (d / "species.json").read_bytes()
    _edit(d / "meta.json", canonical_smiles="COC")
    if index == "removed":
        (tmp_path / "index.json").unlink()
    elif index == "edited too":
        _index(tmp_path, COC="ethanol")
    for smi in ("COC", "CCO"):
        p, msgs = _ask(S, tmp_path, smi, backend, **EVERY)
        assert p is None, (smi, msgs)
    p, msgs = _ask(S, tmp_path, "COC", backend, **EVERY)
    assert any("not the molecule" in m or "index.json" in m for m in msgs), msgs
    _never(S, d, tmp_path)
    assert (d / "species.json").read_bytes() == before            # not rewritten as COC


def test_methane_is_not_accepted_as_the_name_of_a_nine_atom_record(tmp_path, monkeypatch):
    """The reviewer's second identifier: "C" for the record of ethanol."""
    _no_backend(monkeypatch)
    S, d = _entry(tmp_path, smiles="CCO", name="ethanol")
    assert _lookup(S, tmp_path, "CCO")[0] is not None
    _edit(d / "meta.json", canonical_smiles="C")
    p, msgs = _ask(S, tmp_path, "C", **EVERY)
    assert p is None and any("not those of" in m for m in msgs), msgs
    _never(S, d, tmp_path, "not those of")


def test_charge_of_the_entry_must_be_the_charge_of_the_smiles(tmp_path, monkeypatch):
    """Charge changed consistently in meta.json and in every record: the records agree
    with each other and with the entry, but not with the molecule named."""
    _no_backend(monkeypatch)
    S, d = _entry(tmp_path, smiles="CCO", name="ethanol")
    for f in [d / "meta.json", d / "psi4_freq.json"]:
        _edit(f, charge=1)
    _rebind(d)
    for f in d.glob("psi4_scan*.json"):
        _edit(f, charge=1)
    p, msgs = _ask(S, tmp_path, "CCO", **EVERY)
    assert p is None and any("formal charge" in m for m in msgs), msgs
    _never(S, d, tmp_path, "formal charge")


@pytest.mark.parametrize("backend", ["psi4", "g16"])
def test_intact_neighbours_are_served_each_under_its_own_name(tmp_path, monkeypatch, backend):
    """Positive control: ethanol and dimethyl ether side by side; and with ethanol
    relabelled, a request for COC still gets the real dimethyl ether."""
    _no_backend(monkeypatch)
    S, d1 = _entry(tmp_path, smiles="CCO", name="ethanol", backend=backend)
    _, d2 = _entry(tmp_path, smiles="COC", name="dme", backend=backend)
    _index(tmp_path, CCO="ethanol", COC="dme")
    for smi, d in (("CCO", d1), ("COC", d2)):
        p, msgs = _lookup(S, tmp_path, smi, backend)
        assert p == d / "species.json" and _prov(d)["status"] == "verified", msgs
        assert _read(p)["smiles"] == smi
    dme = (d2 / "species.json").read_bytes()
    _edit(d1 / "meta.json", canonical_smiles="COC")
    p, _ = _lookup(S, tmp_path, "COC", backend)
    assert p == d2 / "species.json" and p.read_bytes() == dme
    assert _ask(S, tmp_path, "CCO", backend, **EVERY)[0] is None


def test_library_without_an_index_is_still_usable_and_still_checked(tmp_path, monkeypatch):
    """Missing index: entries are found by their meta.json; the identity then rests on
    the structures, which is said nowhere as a defect."""
    _no_backend(monkeypatch)
    S, d1 = _entry(tmp_path, smiles="CCO", name="ethanol")
    _, d2 = _entry(tmp_path, smiles="COC", name="dme")
    assert not (tmp_path / "index.json").exists()
    assert _lookup(S, tmp_path, "CCO")[0] == d1 / "species.json"
    assert _lookup(S, tmp_path, "COC")[0] == d2 / "species.json"
    assert not (tmp_path / "index.json").exists()                  # a lookup writes no index


def test_index_that_names_the_directory_otherwise_is_a_contradiction(tmp_path, monkeypatch):
    """The index records which molecule a directory was made for.  If it says ethanol
    and meta.json says dimethyl ether, one of them is wrong; the entry is not used
    under either name, also by a direct collection."""
    _no_backend(monkeypatch)
    S, d = _entry(tmp_path, smiles="COC", name="dme")
    _index(tmp_path, CCO="dme")
    for smi in ("COC", "CCO"):
        p, msgs = _ask(S, tmp_path, smi, **EVERY)
        assert p is None, (smi, msgs)
    assert any("index.json" in m for m in _ask(S, tmp_path, "COC", **EVERY)[1])
    sp, msgs = S.collect(d, strict=False, accept_unverified=True)
    assert sp is None and any("index.json" in m for m in msgs), msgs


@pytest.mark.parametrize("written", ["OCC", "C(O)C", "[CH3][CH2][OH]", "C-C-O", "CCO"])
def test_equivalent_smiles_reach_the_same_entry(tmp_path, monkeypatch, written):
    _no_backend(monkeypatch)
    S, d = _entry(tmp_path, smiles="CCO", name="ethanol")
    p, _ = _lookup(S, tmp_path, "CCO")
    h = _sha(p), _sha(d / S.PROVENANCE)
    p2, msgs = _lookup(S, tmp_path, written)
    assert p2 == p and (_sha(p), _sha(d / S.PROVENANCE)) == h, msgs


@pytest.mark.parametrize("order", ["reversed", "hydrogens first"])
def test_another_atom_order_is_the_same_molecule(tmp_path, monkeypatch, order):
    """An entry numbered differently from the SMILES (prepared by hand) is the same
    molecule: structures are compared by elements and bonds, not by atom number."""
    _no_backend(monkeypatch)
    from hr1d import smiles as S
    d = S.prepare("CCO", tmp_path, name="perm", backend="psi4", **LVL)
    meta = _read(d / "meta.json")
    n = len(meta["symbols"])
    perm = list(range(n))[::-1] if order == "reversed" else \
        sorted(range(n), key=lambda k: (meta["symbols"][k] != "H", k))
    new = {old: k for k, old in enumerate(perm)}
    meta["symbols"] = [meta["symbols"][p] for p in perm]
    meta["coords"] = [meta["coords"][p] for p in perm]
    for r in meta["rotors"]:
        r["dihedral"] = [new[a - 1] + 1 for a in r["dihedral"]]
    (d / "meta.json").write_text(json.dumps(meta))
    _psi4_sources(d)
    p, msgs = _lookup(S, tmp_path, "CCO")
    assert p is not None and _prov(d)["status"] == "verified", msgs
    assert len(_read(p)["rotors"]) == 2


@pytest.mark.parametrize("where", ["frequency record", "one scan point"])
def test_structure_in_a_record_must_be_the_molecule_named(tmp_path, monkeypatch, where):
    """Available structures are compared with the SMILES: a frequency structure, or a
    scan point, in which a hydrogen has left is not this molecule."""
    _no_backend(monkeypatch)
    S, d = _entry(tmp_path, smiles="CCO", name="ethanol")
    meta = _read(d / "meta.json")
    h = _spare_h(meta)
    if where == "frequency record":
        fr = _read(d / "psi4_freq.json")
        fr["coords"][h] = (np.array(fr["coords"][h]) + [0.0, 0.0, 4.0]).tolist()
        (d / "psi4_freq.json").write_text(json.dumps(fr))
        _rebind(d)
        for f in d.glob("psi4_scan*.json"):
            s = _read(f)
            for g in s["coords"]:
                g[h] = (np.array(g[h]) + [0.0, 0.0, 4.0]).tolist()
            f.write_text(json.dumps(s))
    else:
        s = _read(d / "psi4_scan1.json")
        s["coords"][5][h] = (np.array(s["coords"][5][h]) + [0.0, 0.0, 4.0]).tolist()
        (d / "psi4_scan1.json").write_text(json.dumps(s))
    p, msgs = _ask(S, tmp_path, "CCO", **EVERY)
    assert p is None and any("not the molecule" in m or "bonds" in m for m in msgs), msgs
    assert not (d / "species.json").exists()


def test_gaussian_scan_point_with_other_bonds_is_refused(tmp_path, monkeypatch):
    _no_backend(monkeypatch)
    import fake_g16
    from hr1d.inertia import find_top, rotate_top
    S, d = _entry(tmp_path, smiles="CC", name="ethane", backend="g16")
    assert S.collect(d)[0] is not None                             # positive control
    meta = _read(d / "meta.json")
    sym, xyz = meta["symbols"], np.array(meta["coords"], float)
    r = meta["rotors"][0]
    _, b, c, _ = [i - 1 for i in r["dihedral"]]
    top = find_top((sym, xyz), c, b)
    geoms = [rotate_top(xyz, (b, c), top, 30.0 * j) for j in range(13)]
    geoms[6][_spare_h(meta)] += [0.0, 0.0, 4.0]
    e = [-79.0 + 1.5 * (1 - np.cos(3 * np.radians(30.0 * j))) / 627.5095 for j in range(13)]
    fake_g16.scan_log(d / "ethane_scan1.log", sym, r["dihedral"], 30.0, geoms, e)
    _never(S, d, tmp_path, "bonds")


def test_stereo_named_in_the_smiles_is_said_not_to_be_compared(tmp_path, monkeypatch):
    """Identity that cannot be established is said: the comparison uses elements,
    charge and bonds, so the configuration of a stereoisomer is not checked."""
    _no_backend(monkeypatch)
    S, d = _entry(tmp_path, smiles="C/C=C/C", name="butene")
    p, msgs = _lookup(S, tmp_path, "C/C=C/C")
    assert p is not None and _prov(d)["status"] == "verified"
    assert any("stereo" in m for m in msgs), msgs
    assert any("stereo" in m for m in _lookup(S, tmp_path, "C/C=C/C")[1])      # and on reuse


def test_without_the_means_to_compare_the_identity_is_unverified(tmp_path, monkeypatch):
    """If the structure cannot be compared with the SMILES at all (RDKit not there),
    the entry is not marked as checked."""
    _no_backend(monkeypatch)
    S, d = _entry(tmp_path, smiles="CCO", name="ethanol")
    monkeypatch.setattr(S, "_chem", lambda: None, raising=False)
    sp, msgs = S.collect(d)
    assert sp is None and any("could not be compared" in m for m in msgs), msgs
    sp, msgs = S.collect(d, accept_unverified=True)
    assert sp is not None and _prov(d)["status"] == "unverified"


def test_identity_that_one_bond_criterion_leaves_open_is_not_a_contradiction(tmp_path, monkeypatch):
    """Contradiction and "cannot be established" are kept apart.  Bonds are found from
    distances; a close contact that is no bond can be taken for one.  Here the two
    hydrogens of a (made-up) water are 0.78 A apart: bonded by the usual criterion
    (1.3 times the radii), not bonded by a tighter one.  The structure does not
    contradict the SMILES, and it is not shown to be the molecule either: unverified,
    with the reason, and usable on consent.  A structure that is the molecule by no
    criterion stays refused."""
    _no_backend(monkeypatch)
    from hr1d import smiles as S
    from test_review_round7 import _bare
    d = _bare(S, tmp_path / "a", "O", "water", [[0.0, 0.0, 0.0], [0.39, 0.877, 0.0], [-0.39, 0.877, 0.0]],
              [1600.0, 3700.0, 3800.0])
    sp, msgs = S.collect(d)
    assert sp is None and any("not established" in m for m in msgs), msgs
    sp, msgs = S.collect(d, accept_unverified=True)
    assert sp is not None and _prov(d)["status"] == "unverified"
    assert any("not established" in m for m in _prov(d)["unverified"])
    d = _bare(S, tmp_path / "b", "O", "water", [[0.0, 0.0, 0.0], [0.76, 0.59, 0.0], [-0.76, 0.59, 0.0]],
              [1600.0, 3700.0, 3800.0])
    assert S.collect(d)[0] is not None and _prov(d)["status"] == "verified"      # an ordinary water
    d = _bare(S, tmp_path / "c", "O", "water", [[0.0, 0.0, 0.0], [0.76, 0.59, 0.0], [-3.0, 0.59, 0.0]],
              [1600.0, 3700.0, 3800.0])
    sp, msgs = S.collect(d, strict=False, accept_unverified=True)
    assert sp is None and any("not the molecule" in m for m in msgs), msgs


def test_scan_point_is_judged_against_the_frequency_structure_with_a_margin(tmp_path, monkeypatch):
    """A bond stretched by a quarter is not a change of bonds (positive control); one
    stretched beyond 1.5 times the sum of the covalent radii is."""
    _no_backend(monkeypatch)
    S, d = _entry(tmp_path, smiles="CCO", name="ethanol")
    meta = _read(d / "meta.json")
    h = _spare_h(meta)
    xyz = np.array(meta["coords"], float)
    heavy = min((k for k, s in enumerate(meta["symbols"]) if s != "H"),
                key=lambda k: np.linalg.norm(xyz[k] - xyz[h]))
    for stretch, ok in ((1.25, True), (1.6, False)):
        s = _read(d / "psi4_scan1.json")
        g = np.array(s["coords"][5], float)
        g[h] = g[heavy] + (g[h] - g[heavy]) * stretch          # C-H 1.09 A -> 1.37 A, 1.75 A
        s["coords"][5] = g.tolist()
        (d / "psi4_scan1.json").write_text(json.dumps(s))
        sp, msgs = S.collect(d, strict=False, accept_unverified=True)
        assert (sp is not None) is ok, (stretch, msgs)
        if not ok:
            assert any("bonds" in m for m in msgs)


def test_species_passed_on_without_records_is_checked_for_identity_too(tmp_path, monkeypatch):
    _no_backend(monkeypatch)
    S, d = _entry(tmp_path, smiles="CCO", name="ethanol")
    assert _lookup(S, tmp_path, "CCO")[0] is not None
    for f in d.glob("psi4_*.json"):
        f.unlink()
    p, msgs = _lookup(S, tmp_path, "CCO")
    assert p is not None and any("not present" in m for m in msgs)  # positive control
    sp = _read(d / "species.json")
    sp["symbols"][-1] = "F"
    (d / "species.json").write_text(json.dumps(sp, indent=1))
    _edit(d / S.PROVENANCE, species_sha256=_sha(d / "species.json"))
    assert _ask(S, tmp_path, "CCO", **EVERY)[0] is None


# ================================================================ A2: the mode a rotor replaces
def _pair(tmp, f, torsions_at, smiles="CC", name="ethane", drop_modes=False, mode=None):
    """An entry whose lowest frequencies are ``f`` and whose torsions (pure, squared
    overlap 1) are the modes at the 0-based positions ``torsions_at``."""
    S, d = _entry(tmp, smiles=smiles, name=name)
    fr = _read(d / "psi4_freq.json")
    nrot = len(_read(d / "meta.json")["rotors"])
    assert len(torsions_at) == nrot
    fr["frequencies"][:len(f)] = f
    rest = [k for k in range(len(f)) if k not in torsions_at]
    old = list(fr["modes"])
    for k, pos in enumerate(torsions_at):
        fr["modes"][pos] = old[k]
    for k, pos in enumerate(rest):
        fr["modes"][pos] = old[nrot + k]
    if drop_modes:
        fr.pop("modes")
    (d / "psi4_freq.json").write_text(json.dumps(fr))
    _rebind(d)
    if mode is not None:
        meta = _read(d / "meta.json")
        for r, m in zip(meta["rotors"], mode):
            r["mode"] = m
        (d / "meta.json").write_text(json.dumps(meta))
    return S, d


def _removed_as_assigned(sp, torsions_at, T=300.0):
    """The species read back from its file removes the modes at ``torsions_at``: the
    entropy is the one obtained when those positions are named outright."""
    back = Species.from_dict(json.loads(json.dumps(sp)))
    explicit = json.loads(json.dumps(sp))
    for r, pos in zip(explicit["rotors"], torsions_at):
        r.pop("frequency", None)
        r["mode"] = pos + 1
    want = Species.from_dict(explicit)
    got = sorted(back.frequencies[k] for k in back._assign())
    assert got == sorted(sp["frequencies"][k] for k in torsions_at), (got, sp["frequencies"][:4])
    for key in ("S", "Cv", "H", "lnq"):
        assert back.thermo(T)[key] == want.thermo(T)[key], key


HALF_CENTS = [((250.01, 250.015), [1]), ((250.015, 250.01), [0]), ((250.005, 250.01), [0]),
              ((250.005, 250.01), [1]), ((250.025, 250.03), [0]), ((250.02, 250.025), [1]),
              ((250.014999, 250.015001), [0]), ((250.014999, 250.015001), [1]),
              ((250.01, 250.016), [1]), ((0.125, 0.13), [0]), ((1234.565, 1234.57), [0]),
              ((1234.56, 1234.565), [1])]


@pytest.mark.parametrize("f,at", HALF_CENTS)
def test_rotor_removes_the_mode_it_was_assigned_at_rounding_boundaries(tmp_path, monkeypatch, f, at):
    """The reviewer's case: modes at 250.01 and 250.015 cm-1, the torsion being the
    second with squared overlap 1.  The file held [250.01, 250.02] and the rotor asked
    for 250.01, so the reloaded species removed the first mode.  One rounding rule is
    used for the list and for the rotor, on both sides of every half cent."""
    _no_backend(monkeypatch)
    S, d = _pair(tmp_path, list(f), at)
    sp, msgs = S.collect(d)
    assert sp is not None and _prov(d)["status"] == "verified", msgs
    assert sp["rotors"][0]["frequency"] == sp["frequencies"][at[0]]
    assert sp["rotors"][0]["overlap2"] == 1.0
    _removed_as_assigned(sp, at)
    _removed_as_assigned(_read(d / "species.json"), at)             # as stored


@pytest.mark.parametrize("f", [(250.015, 250.015), (250.011, 250.014), (250.01, 250.01)])
@pytest.mark.parametrize("at", [[0], [1]])
def test_modes_that_are_equal_in_the_file_are_interchangeable(tmp_path, monkeypatch, f, at):
    _no_backend(monkeypatch)
    S, d = _pair(tmp_path, list(f), at)
    sp, msgs = S.collect(d)
    assert sp is not None and _prov(d)["status"] == "verified", msgs
    assert sp["frequencies"][0] == sp["frequencies"][1]
    _removed_as_assigned(sp, at)


@pytest.mark.parametrize("f,at", [((250.01, 250.015, 250.02), [1, 2]), ((250.01, 250.015, 250.02), [2, 1]),
                                  ((250.005, 250.01, 250.015), [0, 2]), ((250.015, 250.02, 250.025), [0, 1]),
                                  ((250.015, 250.015, 250.02), [0, 2])])
def test_two_rotors_at_rounding_boundaries(tmp_path, monkeypatch, f, at):
    """The reviewer's two-rotor record (propane)."""
    _no_backend(monkeypatch)
    S, d = _pair(tmp_path, list(f), at, smiles="CCC", name="propane")
    sp, msgs = S.collect(d)
    assert sp is not None and _prov(d)["status"] == "verified", msgs
    _removed_as_assigned(sp, at)


def test_mode_given_by_hand_at_a_rounding_boundary(tmp_path, monkeypatch):
    """Forced choices: confirmed by the modes (verified), and without normal modes
    (unverified, on consent).  Both remove the position given."""
    _no_backend(monkeypatch)
    S, d = _pair(tmp_path / "a", [250.01, 250.015], [1], mode=[2])
    sp, msgs = S.collect(d)
    assert sp is not None and _prov(d)["status"] == "verified", msgs
    assert sp["rotors"][0]["mode"] == 2
    _removed_as_assigned(sp, [1])
    S, d = _pair(tmp_path / "b", [250.01, 250.015], [1], mode=[2], drop_modes=True)
    assert S.collect(d)[0] is None
    sp, msgs = S.collect(d, accept_unverified=True)
    assert sp is not None and _prov(d)["status"] == "unverified"
    _removed_as_assigned(sp, [1])
    S, d = _pair(tmp_path / "c", [250.01, 250.015], [1], mode=[1])     # contradicts the modes
    assert S.collect(d, accept_unverified=True)[0] is None


def test_direct_build_and_one_rounding_rule():
    """The Python interface, without a library: build_species gives the rotor the
    value the list holds, for a sweep of values around half cents."""
    from hr1d.assign import build_species, torsion_vector
    from hr1d.checks import cm2
    from hr1d.inertia import find_top, masses_of
    sym = ["H", "O", "O", "H"]
    xyz = np.array([[-0.22, 0.94, 0.0], [0.0, 0.0, 0.0], [1.48, 0.0, 0.0], [1.70, -0.2, 0.92]])
    t = torsion_vector(sym, xyz, 1, 2, find_top((sym, xyz), 2, 1))
    q, _ = np.linalg.qr(np.array([t] + list(np.eye(12))).T)
    modes = q[:, :6].T / np.sqrt(np.repeat(masses_of(sym), 3))[None, :]
    th = np.arange(0.0, 361.0, 30.0)
    scan = {"dihedral": [1, 2, 3, 4], "theta_deg": th.tolist(),
            "energy_hartree": (-150.0 + 0.001 * (1 - np.cos(np.radians(th)))).tolist()}
    for base in (250.0, 31.4, 1999.99):
        for k in range(-3, 4):
            lo, hi = base + 0.005 + k * 1e-13 * base, base + 0.012
            for at in (0, 1):
                freqs = [lo, hi, 700.0, 1200.0, 3500.0, 3600.0]
                m = modes[[1, 0, 2, 3, 4, 5]] if at else modes
                sp = build_species({"symbols": sym, "coords": xyz, "frequencies": freqs, "modes": m,
                                    "mult": 1, "energy_hartree": -150.0}, [scan])
                assert sp["frequencies"][:2] == [cm2(lo), cm2(hi)]
                assert sp["rotors"][0]["frequency"] == sp["frequencies"][at]
                _removed_as_assigned(sp, [at])


def test_a_species_that_would_not_reload_as_assigned_is_not_written(monkeypatch):
    """The check behind the rule: the species is read back before it is returned, and
    the frequencies it removes are compared with the assignment."""
    from hr1d import assign
    sp = {"label": "x", "symbols": ["H", "O", "O", "H"],
          "coords": [[-0.22, 0.94, 0.0], [0.0, 0.0, 0.0], [1.48, 0.0, 0.0], [1.70, -0.2, 0.92]],
          "frequencies": [250.01, 250.02, 700.0, 1200.0, 3500.0, 3600.0], "multiplicity": 1,
          "sigma_ext": 1, "energy_hartree": -150.0, "scale": {},
          "rotors": [{"label": "OO", "axis": [2, 3], "top": [3, 4], "sigma": 1, "inertia": 0.4,
                      "theta_deg": [30.0 * k for k in range(13)],
                      "energy": [1.0 - float(np.cos(np.radians(30.0 * k))) for k in range(13)],
                      "frequency": 250.01}]}
    assign.check_reload(sp, [250.01])                               # consistent: no error
    with pytest.raises(ValueError, match="read back"):
        assign.check_reload(sp, [250.02])


# ================================================================ A3: energy of a Gaussian job
def _g16(tmp, method="B3LYP"):
    S, d = _entry(tmp, smiles="CC", name="ethane", backend="g16", method=method)
    if method == "MP2":
        for f in d.glob("*.log"):
            _as_mp2(f)
    return S, d, d / "ethane_optfreq.log"


def _energy_lines(ln, word="SCF Done"):
    return [i for i, x in enumerate(ln) if word in x]


@pytest.mark.parametrize("other", [-78.99996, -79.0])
def test_second_final_energy_in_a_frequency_log_is_refused(tmp_path, monkeypatch, other):
    """The reviewer's case: a second SCF line after the one of the frequency job.  The
    reader took the last energy in the file; the entry stayed verified with it.  A
    repeated line with the same value is refused as well, as in scans."""
    _no_backend(monkeypatch)
    from hr1d.gaussian import parse_log
    S, d, log = _g16(tmp_path)
    assert S.collect(d)[0]["energy_hartree"] == -79.0
    ln = _lines(log)
    k = _energy_lines(ln)[-1]
    _put(log, ln[:k + 1] + [f" SCF Done:  E(UB3LYP) =  {other:.9f}     A.U. after    1 cycles"] + ln[k + 1:])
    with pytest.raises(ValueError, match="energ"):
        parse_log(log)
    (d / "species.json").unlink()
    (d / S.PROVENANCE).unlink()
    _never(S, d, tmp_path, "energ")
    assert _ask(S, tmp_path, "CC", "g16", **EVERY)[0] is None


def test_energies_of_the_optimisation_before_the_frequency_job_do_not_conflict(tmp_path, monkeypatch):
    """Positive control: any number of optimisation steps, each with its geometry and
    energy, before the frequency job; and a frequency job alone in its file."""
    _no_backend(monkeypatch)
    S, d, log = _g16(tmp_path / "a")
    ln = _lines(log)
    g0 = next(i for i, x in enumerate(ln) if "orientation:" in x)
    s0 = _energy_lines(ln)[0]
    step = ln[g0:s0] + [" SCF Done:  E(UB3LYP) =  -78.500000000     A.U. after   11 cycles"]
    _put(log, ln[:g0] + step * 4 + ln[g0:])
    sp, msgs = S.collect(d)
    assert sp is not None and sp["energy_hartree"] == -79.0 and _prov(d)["status"] == "verified", msgs
    S, d, log = _g16(tmp_path / "b")
    ln = _lines(log)
    end1 = next(i for i, x in enumerate(ln) if "Normal termination" in x)
    g0 = next(i for i, x in enumerate(ln) if "orientation:" in x)
    # the frequency job only (round 9: without the route section of the optimisation in
    # front of it, which was passed over before and is now a job of its own)
    _put(log, ln[end1 + 1:])
    from hr1d.gaussian import parse_log
    rec = parse_log(log)
    assert rec["energy_hartree"] == -79.0 and rec["frequencies_ended_normally"]


def test_energy_of_an_earlier_job_is_not_taken_for_the_frequency_structure(tmp_path, monkeypatch):
    """Missing: the frequency job prints no energy of its own.  The energy of the
    optimisation before it is not used in its place."""
    _no_backend(monkeypatch)
    from hr1d.gaussian import parse_log
    S, d, log = _g16(tmp_path)
    ln = _lines(log)
    k = _energy_lines(ln)[-1]
    _put(log, ln[:k] + ln[k + 1:])
    assert parse_log(log)["energy_hartree"] is None
    _never(S, d, tmp_path, "energy")


def test_mp2_frequency_log_binds_the_correlated_energy(tmp_path, monkeypatch):
    """The same rules for MP2: the EUMP2 value of the frequency job; a second one, or
    none, is refused; the SCF value is never taken for it."""
    _no_backend(monkeypatch)
    from hr1d.gaussian import parse_log
    S, d, log = _g16(tmp_path / "ok", method="MP2")
    sp, msgs = S.collect(d)
    assert sp is not None and abs(sp["energy_hartree"] + 79.3) < 1e-9, msgs
    assert _prov(d)["status"] == "verified"
    S, d, log = _g16(tmp_path / "two", method="MP2")
    ln = _lines(log)
    k = _energy_lines(ln, "EUMP2")[-1]
    assert ln[k].replace("-7.93", "-7.94") != ln[k]
    _put(log, ln[:k + 1] + [ln[k].replace("-7.93", "-7.94")] + ln[k + 1:])
    with pytest.raises(ValueError, match="energ"):
        parse_log(log)
    _never(S, d, tmp_path, "energ")
    S, d, log = _g16(tmp_path / "none", method="MP2")
    ln = _lines(log)
    k = _energy_lines(ln, "EUMP2")[-1]
    _put(log, ln[:k] + ln[k + 1:])
    assert parse_log(log)["energy_hartree"] is None
    _never(S, d, tmp_path, "energy")


def _single_point(path, sym, xyz, lines, route="#P B3LYP/CBSB7 SP", charge=0, mult=1, end=True):
    import fake_g16
    out = [fake_g16._head(route, charge, mult), fake_g16._orientation(sym, xyz, "Input"),
           fake_g16._orientation(sym, xyz), *lines]
    if end:
        out.append(" Normal termination of Gaussian 16 at Mon Dec  1 11:00:00 2026.")
    Path(path).write_text("\n".join(out) + "\n")


SCF = " SCF Done:  E(UB3LYP) =  {:.9f}     A.U. after   12 cycles"
MP2 = " E2 =    -0.3000000000D+00 EUMP2 =    {}"


def _d(x):
    return f"{x:.11E}".replace("E-", "D-").replace("E+", "D+")


def _override(tmp_path, capsys, write):
    """Run `hr1d g16 LOG --energy-log OVERRIDE`; returns (species or None, output)."""
    from hr1d.cli import main
    S, d, log = _g16(tmp_path)
    meta = _read(d / "meta.json")
    elog = tmp_path / "energy.log"
    write(elog, meta["symbols"], np.array(meta["coords"], float), log)
    out = tmp_path / "direct.json"
    try:
        main(["g16", str(log), "--energy-log", str(elog), "-o", str(out)])
    except SystemExit as e:
        assert e.code not in (0, None)
        assert not out.exists()
        return None, str(e.code) + capsys.readouterr().err
    return _read(out), capsys.readouterr().out


def test_energy_override_single_point_is_used(tmp_path, monkeypatch, capsys):
    """Positive controls: an intact single point (SCF, and MP2), and an intact
    optimisation-and-frequency log, as the source of the electronic energy."""
    sp, _ = _override(tmp_path / "scf", capsys, lambda p, sym, xyz, log:
                      _single_point(p, sym, xyz, [SCF.format(-79.5)]))
    assert sp["energy_hartree"] == -79.5
    sp, _ = _override(tmp_path / "mp2", capsys, lambda p, sym, xyz, log:
                      _single_point(p, sym, xyz, [SCF.format(-79.5).replace("UB3LYP", "UHF"),
                                                  MP2.format(_d(-79.8))], route="#P MP2/CBSB7 SP"))
    assert abs(sp["energy_hartree"] + 79.8) < 1e-9
    sp, _ = _override(tmp_path / "optfreq", capsys, lambda p, sym, xyz, log:
                      p.write_text(log.read_text().replace("-79.000000000", "-79.250000000")))
    assert sp["energy_hartree"] == -79.25


def test_energy_override_at_another_geometry_is_said(tmp_path, monkeypatch, capsys):
    """Nothing in two Gaussian files ties an energy to a frequency calculation except
    the geometry.  A single point at the same structure in another orientation gives
    no note; one at a structure with a bond 0.05 A longer is used, with a note."""
    from hr1d.cli import main
    S, d, log = _g16(tmp_path)
    meta = _read(d / "meta.json")
    xyz = np.array(meta["coords"], float)
    turn = np.array([[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]])
    moved = xyz.copy()
    moved[-1] += 0.05 * (xyz[-1] - xyz[0]) / np.linalg.norm(xyz[-1] - xyz[0])
    for name, geom, said in (("turned", xyz @ turn.T + 1.0, False), ("moved", moved, True)):
        elog, out = tmp_path / f"{name}.log", tmp_path / f"{name}.json"
        _single_point(elog, meta["symbols"], geom, [SCF.format(-79.5)])
        main(["g16", str(log), "--energy-log", str(elog), "-o", str(out)])
        assert _read(out)["energy_hartree"] == -79.5
        assert ("another geometry" in capsys.readouterr().err) is said, name


@pytest.mark.parametrize("case", ["final termination cut", "second energy", "energy job unfinished",
                                  "error termination", "no energy", "other charge",
                                  "mp2 without its energy"])
def test_energy_override_that_is_unfinished_or_ambiguous_is_refused(tmp_path, monkeypatch, capsys, case):
    """The reviewer's case: an override whose final termination line was cut still
    gave a species, on the strength of the termination of the optimisation before it."""
    def write(p, sym, xyz, log):
        if case == "final termination cut":
            _put(p, _lines(log)[:-1])
        elif case == "second energy":
            _single_point(p, sym, xyz, [SCF.format(-79.5), SCF.format(-79.4)])
        elif case == "energy job unfinished":
            # a finished first job, then a second job with the energy and no end
            _single_point(p, sym, xyz, [SCF.format(-79.5)])
            import fake_g16
            p.write_text(p.read_text() + "\n".join([
                fake_g16._orientation(sym, xyz, "Input"), SCF.format(-79.6)]) + "\n")
        elif case == "error termination":
            _single_point(p, sym, xyz, [SCF.format(-79.5)], end=False)
            p.write_text(p.read_text() + " Error termination via Lnk1e in /g16/l502.exe at Mon Dec  1 2026.\n")
        elif case == "no energy":
            _single_point(p, sym, xyz, [])
        elif case == "other charge":
            _single_point(p, sym, xyz, [SCF.format(-79.5)], charge=1, mult=2)
        else:
            _single_point(p, sym, xyz, [SCF.format(-79.5).replace("UB3LYP", "UHF")],
                          route="#P MP2/CBSB7 SP")
    sp, text = _override(tmp_path, capsys, write)
    assert sp is None, text


@needs_logs
def test_real_log_with_a_second_scf_line_after_line_2294(tmp_path, monkeypatch):
    """The reviewer's edit of the real C_optfreq.log."""
    _no_backend(monkeypatch)
    from hr1d import smiles as S
    d = tmp_path / "C"
    shutil.copytree(REAL, d, ignore=shutil.ignore_patterns("*.chk"))
    sp, _ = S.collect(d)
    assert sp is not None and sp["energy_hartree"] == -1077.09025028
    assert (d / "species.json").read_bytes() == (REAL / "species.json").read_bytes()
    f = d / "C_optfreq.log"
    lines = f.read_bytes().splitlines(keepends=True)
    assert b"SCF Done" in lines[2293] and b"-1077.09025028" in lines[2293]
    f.write_bytes(b"".join(lines[:2294] + [lines[2293].replace(b"-1077.09025028", b"-1077.09021028")]
                           + lines[2294:]))
    (d / "species.json").unlink()
    (d / S.PROVENANCE).unlink()
    _never(S, d, tmp_path, "energ")


@needs_logs
def test_real_log_as_override_without_its_final_termination(tmp_path, monkeypatch, capsys):
    from hr1d.cli import main
    cut = tmp_path / "cut.log"
    lines = (REAL / "C_optfreq.log").read_bytes().splitlines(keepends=True)
    assert b"Normal termination" in lines[3737]
    cut.write_bytes(b"".join(lines[:3737]))
    out = tmp_path / "o.json"
    main(["g16", str(REAL / "C_optfreq.log"), "--energy-log", str(REAL / "C_optfreq.log"), "-o", str(out)])
    assert _read(out)["energy_hartree"] == -1077.09025028           # positive control
    out.unlink()
    with pytest.raises(SystemExit) as e:
        main(["g16", str(REAL / "C_optfreq.log"), "--energy-log", str(cut), "-o", str(out)])
    assert e.value.code not in (0, None) and not out.exists()


# ================================================================ B: which energy a route means
@pytest.mark.parametrize("route", ["#P Opt,CCSD(T)/STO-3G Freq", "#P B2GPPLYP/CBSB7 Opt Freq",
                                   "#P Opt Freq CCSD/CBSB7", "#P XYZ99/CBSB7 Opt Freq",
                                   "#P Opt Freq", "#P B3LYP/CBSB7 MP2/CBSB7 Opt Freq",
                                   "#P Opt=(CalcFC),QCISD(T)/6-31G(d) Freq"])
def test_route_that_does_not_name_a_recognised_energy_is_refused(tmp_path, monkeypatch, route):
    """The reviewer's route: "Opt,CCSD(T)/STO-3G".  Split at blanks only, the method was
    hidden and the SCF energy was read.  A route is now read token by token (commas
    too), and the energy is taken only if the method is one the reader knows: no
    default to SCF."""
    from hr1d.gaussian import parse_log
    S, d, log = _g16(tmp_path)
    _put(log, [x.replace("#P B3LYP/CBSB7 Opt Freq", route) for x in _lines(log)])
    with pytest.raises(ValueError, match="energy"):
        parse_log(log)


@pytest.mark.parametrize("method,kind", [("HF", "scf"), ("RHF", "scf"), ("UB3LYP", "scf"), ("b3lyp", "scf"),
                                         ("M062X", "scf"), ("wB97XD", "scf"), ("PBE1PBE", "scf"),
                                         ("CAM-B3LYP", "scf"), ("BLYP", "scf"), ("ROB3LYP", "scf"),
                                         ("MP2", "mp2"), ("UMP2", "mp2"), ("ROMP2", "mp2"),
                                         ("MP2(Full)", "mp2"), ("MP2=Full", "mp2"),
                                         ("mp2=(fc,direct)", "mp2"), ("TPSSh", "scf")])
@pytest.mark.parametrize("form", ["#P {}/CBSB7 Opt Freq", "#P Opt,Freq,{}/CBSB7", "# opt freq {}/6-31G(d,p)",
                                  "#N Geom=AllCheck Guess=TCheck SCRF=Check GenChk {}/6-311G(2d,d,p) Freq"])
def test_recognised_methods_are_read_in_every_spelling_of_the_route(method, kind, form):
    from hr1d.gaussian import energy_kind
    lines = [" E2 = -0.3D+00 EUMP2 = -0.793D+02"] if kind == "mp2" else []
    assert energy_kind(form.format(method), lines) == kind


@pytest.mark.parametrize("marker", [" CCSD(T)= -1.503123D+02", " E(CORR)=     -79.4567",
                                    " E2 = -0.3D+00 EUMP2 = -0.793D+02", " EUMP3=      -0.79512D+02",
                                    " E2(B2PLYP) =    -0.11D+00 E(B2PLYP) =    -0.79D+02"])
@pytest.mark.parametrize("kind", ["frequency log", "scan"])
def test_printed_energy_of_another_kind_conflicts_with_the_route(tmp_path, monkeypatch, marker, kind):
    """A file whose route says SCF but which prints a correlated energy: which of them
    is the energy of the job cannot be told."""
    from hr1d.gaussian import parse_log, parse_scan
    S, d, log = _g16(tmp_path)
    f = log if kind == "frequency log" else d / "ethane_scan1.log"
    ln = _lines(f)
    out = []
    for x in ln:
        out.append(x)
        if "SCF Done" in x:
            out.append(marker)
    _put(f, out)
    with pytest.raises(ValueError, match="energ"):
        (parse_log if kind == "frequency log" else parse_scan)(f)
    _never(S, d, tmp_path)


# ================================================================ B: printed symmetry number
@pytest.mark.parametrize("printed,ok", [(" 2.", True), ("  6.", True), (" 2.9.", False), (" 2.9", False),
                                        (" 0.", False), (" -2.", False), (" **.", False), (" 2e0.", False)])
def test_printed_rotational_symmetry_number_is_read_whole(tmp_path, monkeypatch, printed, ok):
    """The reviewer's case: a printed 2.9 was read as 2 (the digits before the point)
    and the entry was built as verified."""
    _no_backend(monkeypatch)
    from hr1d.gaussian import parse_log
    S, d, log = _g16(tmp_path)
    _put(log, [f" Rotational symmetry number{printed}" if "Rotational symmetry number" in x else x
               for x in _lines(log)])
    if ok:
        assert parse_log(log)["sigma_ext"] == int(printed.strip(" ."))
        assert S.collect(d)[0]["sigma_ext"] == int(printed.strip(" ."))
    else:
        with pytest.raises(ValueError, match="symmetry number"):
            parse_log(log)
        _never(S, d, tmp_path, "symmetry number")


# ================================================================ B: stored record and consent
def test_consent_is_decided_from_the_records_not_from_the_stored_status(tmp_path, monkeypatch):
    """The reviewer's case: status and reason in the stored record set to
    unverified/"bogus".  The lookup asked for consent although the records give a
    verified species.  With all sources present the verdict is derived again first."""
    _no_backend(monkeypatch)
    S, d = _entry(tmp_path)
    p, _ = _lookup(S, tmp_path)
    good = p.read_bytes(), _prov(d)
    _edit(d / S.PROVENANCE, status="unverified", unverified=["bogus"])
    p, msgs = _lookup(S, tmp_path)                                  # no consent given
    assert p is not None and p.read_bytes() == good[0]
    assert {k: v for k, v in _prov(d).items() if k != "strict"} == \
           {k: v for k, v in good[1].items() if k != "strict"}
    assert not any("bogus" in m for m in msgs)
    _edit(d / S.PROVENANCE, status="partial", rotors_harmonic=["C1-C2"], harmonic_reasons=["bogus"],
          strict=False)
    p, msgs = _lookup(S, tmp_path)
    assert p is not None and _prov(d)["status"] == "verified"


def test_consent_is_still_needed_when_the_records_call_for_it(tmp_path, monkeypatch):
    """The other direction (positive control of the rule): the records give a partial
    or an unverified species; the options decide, whatever the stored status says."""
    _no_backend(monkeypatch)
    S, d = _entry(tmp_path / "p", smiles="CCC", name="propane")
    (d / "psi4_scan2.json").unlink()
    assert _lookup(S, tmp_path / "p", "CCC", allow_partial=True)[0] is not None
    with pytest.raises(ValueError, match="allow"):
        _lookup(S, tmp_path / "p", "CCC")
    S, d = _entry(tmp_path / "u", legacy=True)
    assert _lookup(S, tmp_path / "u", accept_unverified=True)[0] is not None
    with pytest.raises(ValueError, match="accept"):
        _lookup(S, tmp_path / "u")


@pytest.mark.parametrize("field,value", [("charge", False), ("mult", True), ("mult", 1.0), ("charge", 0.0),
                                         ("step_deg", 30), ("charge", "0")])
def test_stored_record_is_compared_with_the_entry_type_for_type(tmp_path, monkeypatch, field, value):
    """The reviewer's case: recorded charge false instead of 0 survived a lookup (in
    Python False == 0).  Records are compared as they are written."""
    _no_backend(monkeypatch)
    S, d = _entry(tmp_path)
    assert _lookup(S, tmp_path)[0] is not None
    good = _prov(d)
    ident = dict(good["identity"])
    ident[field] = value
    _edit(d / S.PROVENANCE, identity=ident)
    p, msgs = _lookup(S, tmp_path)
    assert p is not None and _prov(d)["identity"] == good["identity"]
    assert type(_prov(d)["identity"][field]) is type(good["identity"][field])
    assert any("rebuilt" in m for m in msgs), msgs
    # without the source records there is nothing to rebuild from: refused
    _edit(d / S.PROVENANCE, identity=ident)
    for f in d.glob("psi4_*.json"):
        f.unlink()
    assert _ask(S, tmp_path, "CC", **EVERY)[0] is None


@pytest.mark.parametrize("rotors", [[None], None, "none", [[1, 2, 3, 4]], [7], {"a": 1}])
@pytest.mark.parametrize("stored", [True, False])
def test_malformed_rotor_list_is_refused_cleanly_everywhere(tmp_path, monkeypatch, capsys, rotors, stored):
    """The reviewer's case: rotors=[null] raised AttributeError on lookup.  The shape
    of meta.json is checked before anything in it is used: lookup, collection, plan,
    preparation and the explicit run all refuse with a message."""
    _no_backend(monkeypatch)
    import hr1d.psi4_backend as B
    from hr1d.cli import main
    S, d = _entry(tmp_path)
    if stored:
        assert _lookup(S, tmp_path)[0] is not None
    _edit(d / "meta.json", rotors=rotors)
    p, msgs = _lookup(S, tmp_path, **EVERY)
    assert p is None and any("rotor" in m for m in msgs), msgs
    sp, msgs = S.collect(d, strict=False, accept_unverified=True)
    assert sp is None and any("rotor" in m for m in msgs)
    lines = S.plan("CC", tmp_path, backend="psi4", **LVL)
    assert any("rotor" in x and "not used" in x for x in lines), lines
    assert not any("will start" in x for x in lines)
    with pytest.raises(ValueError, match="rotor"):
        S.prepare("CC", tmp_path, name="ethane", backend="psi4", **LVL)
    monkeypatch.undo()
    monkeypatch.setitem(sys.modules, "psi4", type(sys)("psi4"))
    monkeypatch.setattr(B, "_setup", lambda *a, **k: (_ for _ in ()).throw(AssertionError("set up")))
    with pytest.raises(ValueError, match="rotor"):
        B.run(d, log=lambda *a: None)
    with pytest.raises(SystemExit) as e:
        main(["smiles", "run", str(d)])
    assert e.value.code not in (0, None)


def test_scan_left_behind_by_a_rotor_no_longer_listed_is_not_ignored(tmp_path, monkeypatch):
    """A rotor taken out of meta.json while its scan is still there looked like a
    deliberate harmonic treatment and was built as verified.  A rotor left out on
    purpose (--skip-rotors at preparation) has no scan and stays possible."""
    _no_backend(monkeypatch)
    S, d = _entry(tmp_path / "a", smiles="CCC", name="propane")
    meta = _read(d / "meta.json")
    _edit(d / "meta.json", rotors=meta["rotors"][:1])
    p, msgs = _ask(S, tmp_path / "a", "CCC", **EVERY)
    assert p is None and any("psi4_scan2.json" in m for m in msgs), msgs
    _never(S, d, tmp_path, "psi4_scan2.json")
    from hr1d import smiles as S
    d = S.prepare("CCC", tmp_path / "b", name="propane", backend="psi4", skip_rotors=(2,), **LVL)
    _psi4_sources(d)
    sp, msgs = S.collect(d)
    assert sp is not None and len(sp["rotors"]) == 1 and _prov(d)["status"] == "verified", msgs


# ================================================================ B: plan and execution
@pytest.mark.parametrize("step", ["0", "-30", "nan", "50", "0.01"])
def test_plan_refuses_a_step_the_command_would_refuse(tmp_path, monkeypatch, capsys, step):
    """The reviewer's case: --plan with step 0 ended in ZeroDivisionError, and -30
    announced -12 optimisations per scan.  The plan checks the request as the command
    does."""
    _no_backend(monkeypatch)
    from hr1d.cli import main
    lib = tmp_path / "lib"
    with pytest.raises(SystemExit) as e:
        main(["rxn", "CCO>>C=C.O", "--backend", "psi4", "--basis", "6-31G(d)", "--lib", str(lib),
              "--plan", "--step", step])
    assert e.value.code not in (0, None) and "step" in str(e.value.code)
    out = capsys.readouterr()
    assert "optimisations each" not in out.err and not lib.exists()


def test_plan_says_what_the_command_will_do(tmp_path, monkeypatch, capsys):
    """The plan and the command are judged by the same checks.  A Gaussian request for
    an entry prepared for Psi4 was announced as "a Psi4 calculation will start now",
    and the command then refused."""
    import hr1d.psi4_backend as B
    from hr1d import smiles as S
    from hr1d.cli import main
    started = []
    monkeypatch.setattr(B, "run", lambda *a, **k: started.append(a))
    lib = tmp_path / "lib"
    S.prepare("CCO", lib, backend="psi4", basis="6-31G(d)")
    for extra in (["--plan"], []):
        with pytest.raises(SystemExit) as e:
            main(["rxn", "CCO>>CCO", "--backend", "g16", "--lib", str(lib), "--basis", "6-31G(d)", *extra])
        assert e.value.code not in (0, None) and "different settings" in str(e.value.code)
        assert "will start now" not in capsys.readouterr().err
    assert started == []
    # positive control: the matching request is announced and (stubbed) started
    main(["rxn", "CCO>>CCO", "--backend", "psi4", "--lib", str(lib), "--basis", "6-31G(d)", "--plan"])
    assert "a Psi4 calculation will start now" in capsys.readouterr().err and started == []


def _trap(monkeypatch):
    """Psi4 replaced by a stand-in; every set-up and optimisation is recorded."""
    import hr1d.psi4_backend as B
    fake = type(sys)("psi4")
    fake.__version__ = "stub"
    monkeypatch.setitem(sys.modules, "psi4", fake)
    calls = []
    monkeypatch.setattr(B, "_setup", lambda *a, **k: calls.append("setup"))

    def optimize(psi4, meta, coords, frozen_dihedral=None):
        calls.append("optimize")
        raise RuntimeError("stopped at the optimiser")
    monkeypatch.setattr(B, "_optimize", optimize)
    return B, calls


def _interrupted(tmp_path, tag):
    S, d = _entry(tmp_path, smiles="CCO", name="ethanol")
    (d / "psi4_scan2.json").unlink()
    if tag == "other level in the frequency record":
        _edit(d / "psi4_freq.json", method="HF")
    elif tag == "scan without a frequency record":
        (d / "psi4_freq.json").unlink()
    elif tag == "unknown field":
        _edit(d / "meta.json", top=[1])
    elif tag == "damaged scan":
        s = _read(d / "psi4_scan1.json")
        s["energy_hartree"][3] = "x"
        (d / "psi4_scan1.json").write_text(json.dumps(s))
    elif tag == "relabelled":
        _edit(d / "meta.json", canonical_smiles="COC")
    return S, d


@pytest.mark.parametrize("tag", ["other level in the frequency record", "scan without a frequency record",
                                 "unknown field", "damaged scan", "relabelled"])
def test_explicit_run_checks_the_entry_before_psi4_is_set_up(tmp_path, monkeypatch, capsys, tag):
    """The reviewer's case: `hr1d smiles run` reached the optimiser in an interrupted
    entry whose records a collection would refuse.  The checks a collection applies
    are applied before anything is set up, by the command and by the backend itself."""
    from hr1d.cli import main
    B, calls = _trap(monkeypatch)
    S, d = _interrupted(tmp_path, tag)
    assert S.collect(d, strict=False, accept_unverified=True)[0] is None
    before = sorted(p.name for p in d.iterdir())
    with pytest.raises(ValueError):
        B.run(d, log=lambda *a: None)
    with pytest.raises(SystemExit) as e:
        main(["smiles", "run", str(d)])
    assert e.value.code not in (0, None)
    assert calls == [] and sorted(p.name for p in d.iterdir()) == before
    assert "starting Psi4" not in capsys.readouterr().err


def test_explicit_run_of_a_sound_interrupted_entry_still_starts(tmp_path, monkeypatch):
    """Positive control: the neighbour with nothing wrong reaches the optimiser."""
    B, calls = _trap(monkeypatch)
    S, d = _interrupted(tmp_path, "sound")
    with pytest.raises(RuntimeError, match="optimiser"):
        B.run(d, log=lambda *a: None)
    assert calls == ["setup", "optimize"]


@pytest.mark.parametrize("edit", [dict(extra="unknown"), dict(rotors=[None]), dict(charge=1),
                                  dict(canonical_smiles="COC"), dict(step_deg=0)])
def test_automatic_run_checks_the_entry_before_the_backend(tmp_path, monkeypatch, edit):
    """The reviewer's case: an entry holding only a meta.json with an unknown field
    was handed to the backend by `hr1d rxn`."""
    import hr1d.psi4_backend as B
    from hr1d import smiles as S
    started = []
    monkeypatch.setattr(B, "run", lambda *a, **k: started.append(a))
    d = S.prepare("CCO", tmp_path, backend="psi4", **LVL)
    _index(tmp_path, CCO=d.name)
    _edit(d / "meta.json", **edit)
    for smi in ("CCO", "COC") if "canonical_smiles" in edit else ("CCO",):
        try:
            p, msgs = S.ensure(smi, tmp_path, backend="psi4", **LVL)
        except ValueError:
            p = None
        assert p is None
    assert started == [] and sorted(q.name for q in d.iterdir()) == ["meta.json"]


# ================================================================ B: oscillator at the ends of the number range
BIG = float(np.finfo(float).max)
TINY = 5e-324


@pytest.mark.parametrize("zpe", [True, False])
@pytest.mark.parametrize("nu,T", [(1e308, 1.0), (BIG, 1.0), (BIG, 1.4387), (BIG / 2, 0.6), (1e308, 1e-3),
                                  (BIG, BIG), (1.0, BIG), (TINY, 1.0), (TINY, BIG), (1.0, TINY),
                                  (BIG, TINY), (1e300, 1e-300), (1e-300, 1e300), (700.0, 1.0), (1e5, 1.0)])
def test_harmonic_oscillator_gives_numbers_or_an_error_for_every_finite_input(nu, T, zpe):
    """The reviewer's case: at x = 1e308 and at the largest float, S and Cv were NaN
    (R times x overflowed before the product with exp(-x/2) = 0).  For every finite,
    positive input the function returns finite numbers, or raises if a result is not
    a number a float can hold; it never returns NaN or infinity."""
    from hr1d.constants import KB_CM
    from hr1d.thermo import harmonic_oscillator
    try:
        h = harmonic_oscillator(nu, T, include_zpe=zpe)
    except ValueError as e:
        assert "cannot be held" in str(e)
        # an error only where a result truly leaves the range: x or the zero-point term
        x = nu / (KB_CM * T)
        assert not (1e-300 < x < 1e300 and nu < 1e300)
        return
    for key in ("S", "Cv", "E", "lnq"):
        assert np.isfinite(getattr(h, key)), (key, getattr(h, key))
    if nu / (KB_CM * T) > 2000:
        assert h.S == 0.0 and h.Cv == 0.0


def test_harmonic_oscillator_at_the_reviewers_two_points():
    from hr1d.constants import KB_CM
    from hr1d.thermo import harmonic_oscillator
    for x in (1e308, BIG):
        h = harmonic_oscillator(x * KB_CM, 1.0, include_zpe=False)
        assert (h.S, h.Cv, h.E, h.lnq) == (0.0, 0.0, 0.0, 0.0)
    # each quantity reaches zero where it, not another one, leaves the range
    h = harmonic_oscillator(746.0 * KB_CM, 1.0, include_zpe=False)
    assert h.S > 0 and h.Cv > 0
    h = harmonic_oscillator(755.0 * KB_CM, 1.0, include_zpe=False)
    assert h.Cv > 0
