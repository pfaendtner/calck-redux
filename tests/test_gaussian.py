"""Gaussian log reader, tested on synthetic logs written from this
repository's own Psi4 data (see fake_g16.py), and the SMILES front end."""
import json
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).parent))
import fake_g16
from hr1d.assign import build_species, symmetry_number
from hr1d.gaussian import optfreq_input, parse_log, parse_scan, scan_input
from hr1d.species import SCOTT_RADOM_B3LYP_CBSB7, Species

ROOT = Path(__file__).resolve().parents[1]


def _c():
    fr = json.loads((ROOT / "data/freqs/C_b3lyp_cbsb7.json").read_text())
    freqs = np.array(fr["frequencies_cm"])
    modes = np.array(fr["normal_modes_cart"])[-len(freqs):]
    return fr, freqs, modes


@pytest.mark.parametrize("hp", [False, True])
def test_freq_log_roundtrip(tmp_path, hp):
    fr, freqs, modes = _c()
    p = tmp_path / "C_optfreq.log"
    fake_g16.freq_log(p, fr["symbols"], fr["coords"], fr["energy_hartree"], freqs, modes, mult=2, hpmodes=hp)
    d = parse_log(p)
    assert d["symbols"] == fr["symbols"] and d["mult"] == 2 and d["charge"] == 0
    assert np.allclose(d["coords"], fr["coords"], atol=1e-6)
    assert np.allclose(d["frequencies"], freqs, atol=1e-4)
    assert d["energy_hartree"] == pytest.approx(fr["energy_hartree"], abs=1e-8)
    assert d["modes"].shape == modes.shape
    assert np.allclose(d["modes"], modes, atol=6e-3 if not hp else 1e-5)
    assert d["normal_termination"] == 2 and d["sigma_ext"] == 1
    assert "B3LYP/CBSB7" in d["route"]


def test_species_from_logs_matches_reference(tmp_path):
    """Synthetic Gaussian logs of structure C must give the same species
    thermochemistry as examples/data/species_C.json (built from Psi4 JSON)."""
    fr, freqs, modes = _c()
    p = tmp_path / "C_optfreq.log"
    fake_g16.freq_log(p, fr["symbols"], fr["coords"], fr["energy_hartree"], freqs, modes, mult=2)
    ref_d = json.loads((ROOT / "examples/data/species_C.json").read_text())
    scans = []
    for key, sigma in (("r43", 1), ("r23", 1), ("r45", 3)):
        rec = json.loads((ROOT / f"data/scans/C_b3lyp_cbsb7_{key}_s30.json").read_text())
        q = tmp_path / f"C_{key}.log"
        fake_g16.scan_log(q, rec["symbols"], rec["dihedral_atoms_1based"], 30.0,
                          [pt["coords"] for pt in rec["points"]],
                          [pt["energy_hartree"] for pt in rec["points"]], mult=2)
        s = parse_scan(q)
        assert s["complete"] and s["dihedral"] == rec["dihedral_atoms_1based"]
        assert s["max_angle_deviation_deg"] < 0.5
        assert np.allclose(s["energy_hartree"], [pt["energy_hartree"] for pt in rec["points"]], atol=1e-8)
        scans.append({"dihedral": s["dihedral"], "theta_deg": s["theta_deg"],
                      "energy_hartree": s["energy_hartree"], "sigma": sigma})
    msgs = []
    d = build_species(parse_log(p), scans, scale=SCOTT_RADOM_B3LYP_CBSB7, messages=msgs)
    assert sorted(r["frequency"] for r in d["rotors"]) == sorted(r["frequency"] for r in ref_d["rotors"])
    new, ref = Species.from_dict(d), Species.from_dict(ref_d)
    for T in (298.15, 1000.0):
        a, b = new.thermo(T), ref.thermo(T)
        assert a["S"] == pytest.approx(b["S"], abs=0.01)
        assert a["H"] == pytest.approx(b["H"], abs=0.005)


def test_input_files():
    t = optfreq_input("x", ["O", "H", "H"], [[0, 0, 0], [0, 0, 1], [0, 1, 0]], ts=True)
    assert "%chk=x_optfreq.chk" in t and "Opt=(TS,CalcFC,NoEigenTest) Freq" in t and t.endswith("\n\n")
    s = scan_input("x", "scan1", (1, 2, 3, 4), mult=2, step=30, frozen=["B 3 4 F"])
    assert "%oldchk=x_optfreq.chk" in s and "D 1 2 3 4 S 12 30.0000\nB 3 4 F\n" in s
    assert "Geom=Check" in s and "\n0 2\n\n" in s


def test_symmetry_number():
    ch4 = [[0, 0, 0], [.629, .629, .629], [-.629, -.629, .629], [-.629, .629, -.629], [.629, -.629, -.629]]
    assert symmetry_number(["C", "H", "H", "H", "H"], ch4) == 12
    assert symmetry_number(["O", "H", "H"], [[0, 0, .117], [0, .757, -.469], [0, -.757, -.469]]) == 2
    assert symmetry_number(["O", "C", "O"], [[0, 0, -1.16], [0, 0, 0], [0, 0, 1.16]]) == 2
    assert symmetry_number(["H", "C", "N"], [[0, 0, -1.06], [0, 0, 0], [0, 0, 1.15]]) == 1


def test_smiles_front_end(tmp_path):
    pytest.importorskip("rdkit")
    from hr1d import smiles as S
    m = S.from_smiles("C[CH]Cl")
    assert m["mult"] == 2 and m["charge"] == 0 and len(m["rotors"]) == 1 and m["rotors"][0]["sigma"] == 3
    assert S.from_smiles("Cc1ccccc1")["rotors"][0]["sigma"] == 6
    assert S.from_smiles("CC#N")["rotors"] == []
    assert S.parse_reaction("C[CH]Cl + C=CCl -> CC(Cl)C[CH]Cl") == (["C[CH]Cl", "C=CCl"], ["CC(Cl)C[CH]Cl"])
    assert S.parse_reaction("CCO>>C=C.O") == (["CCO"], ["C=C", "O"])
    S.check_balance(["CCO"], ["C=C", "O"])
    with pytest.raises(ValueError):
        S.check_balance(["CCO"], ["C=C"])
    d = S.prepare("CCO", tmp_path, name="ethanol")
    assert sorted(p.name for p in d.iterdir()) == ["ethanol_optfreq.gjf", "ethanol_scan1.gjf",
                                                   "ethanol_scan2.gjf", "meta.json", "run_g16.sh"]
    sp, msgs = S.collect(d)
    assert sp is None and "not found" in msgs[0]
    # rxn-style lookup finds an entry prepared under a name of the user's choosing
    path, msgs = S.ensure("OCC", tmp_path)
    assert path is None and str(d) in msgs[-1]          # found; its jobs have not been run
    # a species file of unknown origin (no provenance record, no source records) is not used
    (d / "species.json").write_text("{}")
    with pytest.raises(ValueError, match="cannot be verified"):
        S.ensure("OCC", tmp_path)


def test_real_gaussian_logs():
    """Gaussian 16 logs of structure C (kept locally, not in the repository)."""
    from pathlib import Path
    from hr1d.gaussian import parse_log, parse_scan
    d = Path(__file__).resolve().parents[1] / "data" / "g16" / "C"
    if not (d / "C_optfreq.log").exists():
        pytest.skip("Gaussian log files not present")
    f = parse_log(d / "C_optfreq.log")
    assert f["version"].startswith("Gaussian 16") and f["mult"] == 2 and not f["error_termination"]
    assert len(f["frequencies"]) == 33 and f["modes"].shape == (33, 39)
    assert abs(f["energy_hartree"] + 1077.09025) < 1e-5 and abs(f["frequencies"][0] - 48.04) < 0.01
    s = parse_scan(d / "C_scan1.log")
    assert s["complete"] and s["n_failed"] == 0 and s["max_angle_deviation_deg"] < 0.01
    assert abs(s["energy_hartree"][0] - f["energy_hartree"]) < 1e-6
