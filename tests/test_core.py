"""Unit tests against analytic limits and against numbers printed in the paper."""
import numpy as np
import pytest
from scipy.special import mathieu_a, mathieu_b

from hr1d import (FourierPotential, classical_hindered_rotor, fgh_levels,
                  fit_fourier, free_rotor, harmonic_oscillator, hindered_rotor,
                  planewave_levels, reduced_moment)
from hr1d.constants import B_CONST, KCAL_TO_CM, R_CAL
from hr1d.fourier import default_n_pairs
from hr1d.inertia import dihedral, find_rotors, find_top, rotate_top
from hr1d.species import Rotor, Species


def test_constants():
    assert R_CAL == pytest.approx(1.98720, abs=1e-5)
    assert KCAL_TO_CM == pytest.approx(349.755, abs=1e-3)
    assert B_CONST == pytest.approx(16.8576, abs=1e-4)


def test_free_rotor_levels_and_limit():
    lev = fgh_levels(FourierPotential.cosine(0.0, 3), 5.0, n_grid=401)
    B = B_CONST / 5.0
    assert lev[:5] == pytest.approx([0, B, B, 4 * B, 4 * B], abs=1e-8)
    hr, fr = hindered_rotor(lev, 300.0, 3), free_rotor(5.0, 300.0, 3)
    assert hr.q == pytest.approx(fr.q, rel=1e-6)
    assert hr.S == pytest.approx(fr.S, abs=1e-5)
    assert hr.Cv == pytest.approx(R_CAL / 2, abs=1e-5)


def test_mathieu_exact():
    """V = V0/2 (1 - cos theta) is Mathieu's equation: E = V0/2 + (B/4) a_2r(q)."""
    I, V0 = 2.5, 3.0
    B, v = B_CONST / I, V0 * KCAL_TO_CM
    q = v / B
    exact = sorted([v / 2 + B / 4 * mathieu_a(2 * r, q) for r in range(6)]
                   + [v / 2 + B / 4 * mathieu_b(2 * r, q) for r in range(1, 6)])
    pot = FourierPotential.cosine(V0, 1)
    assert fgh_levels(pot, I)[:11] == pytest.approx(exact, rel=1e-8)
    assert planewave_levels(pot, I)[:11] == pytest.approx(exact, rel=1e-8)


def test_fgh_equals_planewave_asymmetric():
    pot = FourierPotential([1.2, 0.3, 2.0, 0.1], [0.2, -0.4, 0.1, 0.05])
    a, b = fgh_levels(pot, 14.1), planewave_levels(pot, 14.1)
    assert a[:300] == pytest.approx(b[:300], abs=1e-6)


def test_grid_convergence_claim():
    """Paper Sect. 2.1.3: 1000 grid points converge properties to << 1%."""
    pot = FourierPotential.cosine(6.0, 3)
    for I in (1.0, 30.0, 100.0):
        ref = hindered_rotor(fgh_levels(pot, I, n_grid=2001), 1000.0)
        got = hindered_rotor(fgh_levels(pot, I, n_grid=1001), 1000.0)
        assert got.q == pytest.approx(ref.q, rel=1e-6)
        assert got.S == pytest.approx(ref.S, rel=1e-6)


def test_harmonic_limit():
    """Deep 3-fold well: fundamental -> n sqrt(B V0), thermo -> 3 x HO / sigma."""
    I, V0, n = 3.0, 40.0, 3
    lev = fgh_levels(FourierPotential.cosine(V0, n), I)
    nu = n * np.sqrt(B_CONST / I * V0 * KCAL_TO_CM)
    assert lev[3] - lev[0] == pytest.approx(nu, rel=0.02)
    hr = hindered_rotor(lev, 200.0, sigma=3)
    ho = harmonic_oscillator(lev[3] - lev[0], 200.0)
    assert hr.S == pytest.approx(ho.S, abs=0.02)


def test_classical_limit():
    pot = FourierPotential.cosine(2.0, 3)
    lev = fgh_levels(pot, 50.0)
    q, c = hindered_rotor(lev, 1000.0, 3), classical_hindered_rotor(pot, 50.0, 1000.0, 3)
    assert q.q == pytest.approx(c.q, rel=2e-3)
    assert q.S == pytest.approx(c.S, abs=5e-3)


def test_convergence_guard():
    lev = fgh_levels(FourierPotential.cosine(1.0, 3), 200.0, n_grid=21)
    with pytest.raises(ValueError):
        hindered_rotor(lev, 2000.0)


def test_fourier_fit_roundtrip_and_rule():
    true = FourierPotential([1.0, 0.2, 1.5, 0.0, 0.1], [0.3, -0.6, 0.1, 0.0, 0.02])
    th = np.arange(0, 361, 30.0)
    fit = fit_fourier(th, true(np.radians(th)))
    assert fit.n_terms == 5
    assert fit.a == pytest.approx(true.a, abs=1e-10)
    assert fit.b == pytest.approx(true.b, abs=1e-10)
    assert default_n_pairs(13) == 5 and default_n_pairs(10) == 4 and default_n_pairs(361) == 5
    c = FourierPotential.cosine(4.0, 3).checks()
    assert c["sum_k_bk"] == 0 and c["sum_k2_ak"] > 0 and c["barrier_max"] == pytest.approx(4.0)


def _ethane_like():
    """Two staggered CH3-like tops on a C-C axis along z."""
    sym, xyz = ["C", "C"], [[0, 0, 0], [0, 0, 1.54]]
    for k, (z0, sgn, off) in enumerate([(0.0, -1, 0.0), (1.54, 1, 60.0)]):
        for a in (0, 120, 240):
            t = np.radians(a + off)
            sym.append("H")
            xyz.append([1.03 * np.cos(t), 1.03 * np.sin(t), z0 + sgn * 0.36])
    return sym, np.array(xyz)


def test_reduced_moment_symmetric_tops():
    sym, xyz = _ethane_like()
    top = find_top((sym, xyz), 1, 0)
    assert top == [1, 5, 6, 7]
    i_top = 3 * 1.00782503223 * 1.03 ** 2
    for n in (1, 2, 3):
        assert reduced_moment(sym, xyz, (0, 1), top, n) == pytest.approx(i_top / 2, rel=1e-9)
    assert find_rotors(sym, xyz) == [(0, 1)]


def test_reduced_moment_ordering_asymmetric():
    sym, xyz = _ethane_like()
    sym[2], sym[5] = "Cl", "Cl"
    xyz[2] *= [1.7, 1.7, 1.0]
    xyz[5, :2] *= 1.7
    top = [1, 5, 6, 7]
    i1, i2, i3 = (reduced_moment(sym, xyz, (0, 1), top, n) for n in (1, 2, 3))
    assert i1 > i2 > i3 > 0
    # same answer whichever half is called "the top"
    other = [i for i in range(len(sym)) if i not in top]
    assert reduced_moment(sym, xyz, (0, 1), other, 3) == pytest.approx(i3)


def test_rotate_top_changes_dihedral():
    sym, xyz = _ethane_like()
    top = find_top((sym, xyz), 1, 0)
    d0 = dihedral(xyz, 2, 0, 1, 5)
    d1 = dihedral(rotate_top(xyz, (0, 1), top, 30.0), 2, 0, 1, 5)
    assert abs(((d1 - d0 + 180) % 360) - 180) == pytest.approx(30.0, abs=1e-8)


# ---- numbers printed in the paper -------------------------------------------
SR = dict(scale_S=1.0015, scale_E=0.9989, scale_Cv=0.9989, scale_zpe=0.9806)


@pytest.mark.parametrize("T,S,E", [(200, 2.92, 0.41), (400, 4.27, 0.80),
                                   (600, 5.07, 1.19), (800, 5.64, 1.59),
                                   (1000, 6.09, 1.99)])
def test_paper_table2_harmonic_columns(T, S, E):
    """Table 2 HO reference for the 4-3 rotor, using 88.2 cm^-1 (footnote c)."""
    h = harmonic_oscillator(88.2, T, **SR)
    assert h.S == pytest.approx(S, abs=0.011)
    assert h.E == pytest.approx(E, abs=0.006)


def test_paper_east_radom_statement():
    """Sect. 5.4: a factor 4.6 in I_red raises S by ~1.5 cal/mol/K (V/RT = 1.6)."""
    T = 298.15
    pot = FourierPotential.cosine(1.6 * R_CAL * T / 1000, 3)
    s = [hindered_rotor(fgh_levels(pot, I), T, 3).S for I in (0.65, 3.0)]
    assert s[1] - s[0] == pytest.approx(1.5, abs=0.1)


def test_species_correction_is_additive():
    sym, xyz = _ethane_like()
    pot = FourierPotential.cosine(2.9, 3)
    kw = dict(symbols=sym, coords=xyz, frequencies=[300.0, 900.0, 1400.0, 2900.0],
              sigma_ext=6)
    plain = Species(**kw)
    corr = Species(**kw, rotors=[Rotor(axis=(1, 2), sigma=3, potential=pot, frequency=300.0)])
    T = 298.15
    a, b = plain.thermo(T), corr.thermo(T)
    assert corr.thermo(T, hindered=False) == a
    r = corr.rotors[0]
    assert r.inertia == pytest.approx(3 * 1.00782503223 * 1.03 ** 2 / 2)
    d = r.thermo(T).S - harmonic_oscillator(300.0, T).S
    assert b["S"] - a["S"] == pytest.approx(d, abs=1e-10)
    # Sackur-Tetrode check through the translational term: He, 1 bar, 298.15 K
    he = Species(symbols=["He"], coords=[[0, 0, 0]], frequencies=[])
    assert he._translation(T)[1] * 4.184 == pytest.approx(126.15, abs=0.02)


# ---------------------------------------------------------------- reactions
def _toy_reaction(scale=None):
    """A + B -> [TS] -> P with made-up but physically shaped species."""
    from hr1d.reaction import Reaction
    scale = scale or {}
    ethane_like = [[0, 0, 0], [1.53, 0, 0], [-0.4, 1.0, 0], [-0.4, -0.5, 0.87],
                   [-0.4, -0.5, -0.87], [1.93, -1.0, 0], [1.93, 0.5, 0.87], [1.93, 0.5, -0.87]]
    sym = ["C", "C", "H", "H", "H", "H", "H", "H"]
    pot = FourierPotential.cosine(2.9, 3)
    a = Species(symbols=["H"], coords=[[0, 0, 0]], frequencies=[], multiplicity=2,
                energy=0.0, label="A")
    b = Species(symbols=sym[:-1], coords=ethane_like[:-1], multiplicity=2, energy=0.0,
                frequencies=[150, 800, 900, 1000, 1200, 1400, 1450, 2900, 3000, 3000, 3050,
                             3100, 480, 1100, 1380], scale=scale, label="B",
                rotors=[Rotor(axis=(1, 2), sigma=3, potential=pot, frequency=150.0)])
    p = Species(symbols=sym, coords=ethane_like, energy=-95.0, scale=scale, label="P",
                frequencies=[300, 820, 820, 995, 1200, 1200, 1380, 1390, 1470, 1470, 1470,
                             1470, 2900, 2950, 2950, 2970, 3000, 3000], sigma_ext=6,
                rotors=[Rotor(axis=(1, 2), sigma=3, potential=pot, frequency=300.0)])
    ts_xyz = [r[:] for r in ethane_like]; ts_xyz[-1] = [3.2, 1.2, 2.0]
    ts = Species(symbols=sym, coords=ts_xyz, energy=2.5, multiplicity=1, scale=scale, label="TS",
                 frequencies=[120, 200, 320, 800, 900, 1000, 1200, 1400, 1450, 2900, 3000,
                              3000, 3050, 3100, 480, 1100, 1380],
                 rotors=[Rotor(axis=(1, 2), sigma=3, potential=pot, frequency=120.0)])
    return Reaction([a, b], [p], ts, imaginary_frequency=600.0, tunneling="wigner")


@pytest.mark.parametrize("T", [250.0, 298.15, 700.0, 1500.0])
def test_reaction_thermodynamic_consistency(T):
    from hr1d.species import SCOTT_RADOM_B3LYP_CBSB7, tst_rate
    from hr1d.constants import R_CAL
    rx = _toy_reaction()
    th, kin = rx.thermo(T), rx.kinetics(T)
    # dG = dH - T dS and K = exp(-dG/RT)
    assert th["dG"] == pytest.approx(th["dH"] - T * th["dS"] / 1000, abs=1e-10)
    assert np.log(th["Kp"]) == pytest.approx(-th["dG"] * 1000 / (R_CAL * T), rel=1e-12)
    # detailed balance
    assert kin["forward"]["k"] / kin["reverse"]["k"] == pytest.approx(th["Kc"], rel=1e-9)
    # free-energy form == partition-function form of TST when nothing is scaled
    c = rx.consistency(T)
    assert c["lnK_vs_q"] < 1e-9
    k_q = tst_rate(rx.ts, rx.reactants, T, kappa=kin["kappa"])
    assert kin["forward"]["k"] == pytest.approx(k_q, rel=1e-9)
    # with Scott-Radom scale factors detailed balance must still hold exactly
    rs = _toy_reaction(SCOTT_RADOM_B3LYP_CBSB7)
    ks, ts_ = rs.kinetics(T), rs.thermo(T)
    assert ks["forward"]["k"] / ks["reverse"]["k"] == pytest.approx(ts_["Kc"], rel=1e-9)


def test_reaction_temperature_derivatives():
    """van 't Hoff, Gibbs-Helmholtz and Arrhenius relations by finite differences."""
    from hr1d.constants import R_CAL
    rx, T, h = _toy_reaction(), 600.0, 0.05
    lo, hi = rx.thermo(T - h), rx.thermo(T + h)
    mid = rx.thermo(T)
    dlnK_dT = (hi["lnKp"] - lo["lnKp"]) / (2 * h)
    assert dlnK_dT == pytest.approx(mid["dH"] * 1000 / (R_CAL * T ** 2), rel=1e-5)   # van 't Hoff
    assert (hi["dG"] - lo["dG"]) / (2 * h) * 1000 == pytest.approx(-mid["dS"], rel=1e-5)
    assert (hi["dH"] - lo["dH"]) / (2 * h) * 1000 == pytest.approx(mid["dCp"], rel=1e-4)
    assert (hi["dS"] - lo["dS"]) / (2 * h) * T == pytest.approx(mid["dCp"], rel=1e-4)
    for side in ("forward", "reverse"):
        dlnk = (rx.kinetics(T + h)[side]["lnk"] - rx.kinetics(T - h)[side]["lnk"]) / (2 * h)
        assert R_CAL * T ** 2 * dlnk / 1000 == pytest.approx(rx.kinetics(T)[side]["Ea"], rel=1e-5)


# ------------------------------------------------- input checks (audit F1, F8, F9)
def test_reaction_refuses_species_without_energy():
    """A species file with no electronic energy must stop a reaction, not count as zero."""
    import json
    from pathlib import Path
    from hr1d.reaction import Reaction
    from hr1d.species import tst_rate
    ex = Path(__file__).resolve().parents[1] / "examples" / "data"
    d = json.loads((ex / "species_C.json").read_text())
    assert "energy_hartree" in d          # the example file itself must carry it
    full = Species.from_dict(d)
    assert full.energy is not None and np.isfinite(full.energy)
    d.pop("energy_hartree")
    bare = Species.from_dict(d)
    assert bare.energy is None
    bare.thermo(298.15)                   # thermal functions do not need it
    rx = Reaction.from_json(ex / "reaction_B.json")
    good = rx.thermo(298.15)["dG"]
    assert good == pytest.approx(-6.984633, abs=1e-5)
    rx.products = [bare]
    for call in (lambda: rx.thermo(298.15), lambda: rx.kinetics(298.15),
                 lambda: rx.consistency(298.15), lambda: tst_rate(bare, [full], 298.15)):
        with pytest.raises(ValueError, match="no electronic energy"):
            call()


def test_fit_rejects_or_flags_bad_scans():
    th = np.arange(0.0, 361.0, 30.0)
    v = 2.0 * (1 - np.cos(np.radians(3 * th)))
    with pytest.warns(UserWarning, match="does not close"):
        bad = v.copy(); bad[-1] += 2.0
        fit_fourier(th, bad)
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        fit_fourier(th, v)                # a closing scan gives no warning
    with pytest.raises(ValueError, match="rank"):
        fit_fourier(np.arange(0.0, 361.0, 60.0), np.array([0, 1, 2, 3, 2, 1, 0.0]), n_pairs=3)
    for junk in ([0.0, np.nan, 1.0, 0.0], []):
        with pytest.raises(ValueError):
            fit_fourier(np.linspace(0, 360, len(junk)), np.array(junk, float), n_pairs=1)


def test_invalid_symmetry_number_and_temperature_are_rejected():
    lev = np.linspace(0.0, 5000.0, 500)
    for sigma in (0, -1, float("nan")):
        with pytest.raises(ValueError):
            hindered_rotor(lev, 300.0, sigma)
        with pytest.raises(ValueError):
            free_rotor(5.0, 300.0, sigma)
    for T in (0.0, -5.0, float("nan")):
        with pytest.raises(ValueError):
            hindered_rotor(lev, T, 1)
    with pytest.raises(ValueError):
        hindered_rotor(np.array([0.0, np.nan]), 300.0, 1)
    with pytest.raises(ValueError):
        free_rotor(float("nan"), 300.0, 1)


def test_free_rotor_switch_does_not_depend_on_energy_unit():
    """0.1 kcal/mol barrier, threshold barrier/RT < 0.25 at 298.15 K: free rotor in any unit."""
    from hr1d.constants import KCAL_TO_CM
    q = []
    for unit, f in (("kcal/mol", 1.0), ("kJ/mol", 4.184), ("cm-1", KCAL_TO_CM)):
        r = Rotor(axis=(1, 2), potential=FourierPotential([0.05 * f], [0.0], unit),
                  inertia=5.0, free_rotor_below=0.25)
        r.prepare(None, None)
        q.append(r.thermo(298.15).q)
    assert q[0] == pytest.approx(free_rotor(5.0, 298.15).q, rel=1e-12)
    assert q[1] == pytest.approx(q[0], rel=1e-12) and q[2] == pytest.approx(q[0], rel=1e-12)


def test_rotor_must_replace_a_listed_frequency_once():
    sym, xyz = _ethane_like()
    pot = FourierPotential.cosine(2.9, 3)
    kw = dict(symbols=sym, coords=xyz, frequencies=[300.0, 900.0, 1400.0, 2900.0], sigma_ext=6)
    Species(**kw, rotors=[Rotor(axis=(1, 2), sigma=3, potential=pot, frequency=300.0)])
    with pytest.raises(ValueError, match="not in"):
        Species(**kw, rotors=[Rotor(axis=(1, 2), sigma=3, potential=pot, frequency=310.0)])
    with pytest.raises(ValueError, match="not in"):   # the same mode replaced twice
        Species(**kw, rotors=[Rotor(axis=(1, 2), sigma=3, potential=pot, frequency=300.0),
                              Rotor(axis=(1, 2), sigma=3, potential=pot, frequency=300.0)])
    with pytest.raises(ValueError, match="sigma"):
        Species(**kw, rotors=[Rotor(axis=(1, 2), sigma=0, potential=pot, frequency=300.0)])


def test_arrhenius_energy_with_scale_factors_is_close_not_exact():
    """Documented limit: with property-specific scale factors Ea = dH_act + nRT is not the
    exact slope of ln k; it must still be within 0.01 kcal/mol of it."""
    from hr1d.constants import R_CAL
    from hr1d.species import SCOTT_RADOM_B3LYP_CBSB7
    rx, T, h = _toy_reaction(SCOTT_RADOM_B3LYP_CBSB7), 600.0, 0.05
    for side in ("forward", "reverse"):
        dlnk = (rx.kinetics(T + h)[side]["lnk"] - rx.kinetics(T - h)[side]["lnk"]) / (2 * h)
        assert abs(R_CAL * T ** 2 * dlnk / 1000 - rx.kinetics(T)[side]["Ea"]) < 0.01


def test_reaction_energy_must_be_given_for_every_species_but_may_be_zero():
    """Missing energy on reactant, product or TS stops the calculation; an explicit 0.0 does not."""
    for which in ("reactant", "product", "ts"):
        rx = _toy_reaction()
        sp = {"reactant": rx.reactants[1], "product": rx.products[0], "ts": rx.ts}[which]
        sp.energy = None
        with pytest.raises(ValueError, match="no electronic energy"):
            (rx.kinetics if which == "ts" else rx.thermo)(298.15)
        with pytest.raises(ValueError, match="no electronic energy"):
            rx.kinetics(298.15)
    rx = _toy_reaction()                  # reactants A and B have energy=0.0 explicitly
    assert rx.reactants[0].energy == 0.0 and rx.reactants[1].energy == 0.0
    assert np.isfinite(rx.thermo(298.15)["dG"]) and np.isfinite(rx.kinetics(298.15)["forward"]["lnk"])
    d = dict(symbols=["H"], coords=[[0, 0, 0]], frequencies=[])
    assert Species.from_dict({**d, "energy": 0.0}).energy == 0.0
    assert Species.from_dict({**d, "energy_hartree": 0.0}).energy == 0.0
    assert Species.from_dict(d).energy is None


def test_unequal_path_degeneracies_are_reported_not_hidden():
    rx = _toy_reaction()
    k = rx.kinetics(600.0)
    assert k["lnkf_over_kr_minus_lnKc"] == pytest.approx(0.0, abs=1e-9)
    rx.path_degeneracy, rx.path_degeneracy_reverse = 1.0, 2.0
    k = rx.kinetics(600.0)
    assert k["detailed_balance_error"] < 1e-9                       # the built-in identity
    assert k["lnkf_over_kr_minus_lnKc"] == pytest.approx(np.log(0.5), abs=1e-9)   # plain balance
    assert rx.consistency(600.0)["lnkf_over_kr_minus_lnKc"] == pytest.approx(np.log(0.5), abs=1e-9)
    from hr1d.reaction import Reaction
    for bad in (0.0, -1.0, float("nan")):
        with pytest.raises(ValueError):
            Reaction(rx.reactants, rx.products, rx.ts, path_degeneracy=bad)


def test_rate_units_per_molecule_and_per_mole():
    """k_f/k_r = Kc holds in molecule units; the per-mole rate differs by Avogadro's number."""
    from hr1d.constants import N_A
    from hr1d.reaction import per_mole
    rx = _toy_reaction()
    k, th = rx.kinetics(500.0), rx.thermo(500.0)
    assert k["forward"]["k"] / k["reverse"]["k"] == pytest.approx(th["Kc"], rel=1e-9)
    assert per_mole(k["forward"]["k"], 2) == pytest.approx(k["forward"]["k"] * N_A, rel=1e-12)
    assert per_mole(k["reverse"]["k"], 1) == k["reverse"]["k"]


def test_fit_closure_modes():
    th = np.arange(0.0, 361.0, 30.0)
    v = 2.0 * (1 - np.cos(np.radians(3 * th))); v[-1] += 2.0
    with pytest.raises(ValueError, match="does not close"):
        fit_fourier(th, v, closure="raise")
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        fit_fourier(th, v, closure="ignore")       # the explicit, flagged exception
    with pytest.raises(ValueError):
        fit_fourier(th, v, closure="yes")


def test_scan_restart_refuses_a_file_made_with_other_settings(tmp_path, monkeypatch):
    """qm/driver.scan resumes by file name; it must check that the file is the same scan.
    No quantum chemistry is run: a complete stored scan needs no new point."""
    import json, sys
    from pathlib import Path
    root = Path(__file__).resolve().parents[1]
    sys.path.insert(0, str(root / "qm"))
    import driver
    src = json.loads((root / "data" / "scans" / "C_b3lyp_cbsb7_r43_s30.json").read_text())
    start = dict(symbols=src["symbols"], coords=src["points"][0]["coords"], charge=src["charge"],
                 mult=src["mult"], method=src["method"], basis=src["basis"],
                 energy_hartree=src["points"][0]["energy_hartree"])
    (tmp_path / "data" / "scans").mkdir(parents=True)
    (tmp_path / "data" / "scans" / "x.json").write_text(json.dumps(src))
    monkeypatch.setattr(driver, "ROOT", tmp_path)
    dih, step = src["dihedral_atoms_1based"], src["step_deg"]
    assert len(driver.scan("x", start, dih, step)["points"]) == 13      # complete: nothing to run
    for kw in (dict(method="hf"), dict(basis="3-21g")):
        with pytest.raises(ValueError, match="different settings"):
            driver.scan("x", start, dih, step, **kw)
    with pytest.raises(ValueError, match="different settings"):
        driver.scan("x", start, dih, 15.0)
    with pytest.raises(ValueError, match="different settings"):
        driver.scan("x", start, [1, 2, 3, 4], step)
    broken = dict(src, points=src["points"][:3] + src["points"][4:])
    (tmp_path / "data" / "scans" / "x.json").write_text(json.dumps(broken))
    with pytest.raises(ValueError, match="not a prefix"):
        driver.scan("x", start, dih, step)


def test_smiles_library_refuses_an_entry_made_at_another_level(tmp_path):
    pytest.importorskip("rdkit")
    import json
    from hr1d import smiles as S
    can = "CC"
    # (until round 8 of the review this meta.json was written by hand with five fields
    # and no atoms; such a record is now refused as it stands, before the settings are
    # compared: see the end of this test)
    d = S.prepare(can, tmp_path, name="ethane", method="B3LYP", basis="CBSB7", backend="g16")
    (d / "species.json").write_text("{}")
    (tmp_path / "index.json").write_text(json.dumps({can: "ethane"}))
    # (this species.json has no provenance record and no source records: since the third
    # review round it is refused as unverifiable; tests/test_review_round4.py covers reuse)
    with pytest.raises(ValueError, match="cannot be verified"):
        S.ensure("CC", tmp_path, backend="g16", method="b3lyp", basis="CBSB7")
    for kw in (dict(method="HF", basis="CBSB7"), dict(method="B3LYP", basis="6-31G(d)")):
        with pytest.raises(ValueError, match="different settings"):
            S.ensure("CC", tmp_path, backend="g16", **kw)
    with pytest.raises(ValueError, match="different settings"):
        S.ensure("CC", tmp_path, backend="psi4", method="B3LYP", basis="CBSB7")
    (d / "meta.json").write_text(json.dumps({"canonical_smiles": can, "name": "ethane",
                                             "method": "B3LYP", "basis": "CBSB7", "backend": "g16"}))
    p, msgs = S.ensure("CC", tmp_path, backend="g16", method="b3lyp", basis="CBSB7")
    assert p is None and any("no list of atoms" in m for m in msgs)


def test_every_stored_species_file_carries_its_electronic_energy():
    """All example builders must write the energy (audit F1); the stored files are checked."""
    import json
    from pathlib import Path
    root = Path(__file__).resolve().parents[1]
    files = sorted((root / "examples" / "data").glob("species_*.json")) \
        + sorted((root / "data" / "g16").glob("*/species.json"))
    assert len(files) >= 7
    for f in files:
        e = Species.from_dict(json.loads(f.read_text())).energy
        assert e is not None and np.isfinite(e) and e < 0, f


def test_two_axis_reduced_moment_is_a_separate_named_option():
    """The two-axis I(2,2) (inferred from the paper's Fig. 7b, not from its text) must give
    the figure's values for structure C and must leave I(2,1), I(2,2), I(2,3) untouched."""
    import json
    from pathlib import Path
    from hr1d.inertia import TWO_AXIS, masses_of
    st = json.loads((Path(__file__).resolve().parents[1] / "data" / "structures" / "C_b3lyp_cbsb7.json").read_text())
    sym, xyz = st["symbols"], np.array(st["coords"])
    avg = np.array([{"H": 1.00794, "C": 12.0107, "Cl": 35.453}[s] for s in sym])
    for (b, c), text22, iso, average in (((3, 2), 75.210, 47.754, 48.009), ((2, 1), 23.00, 19.934, 20.024)):
        top = find_top((sym, xyz), c, b)
        assert reduced_moment(sym, xyz, (b, c), top, 2) == pytest.approx(text22, abs=0.006)
        assert reduced_moment(sym, xyz, (b, c), top, TWO_AXIS) == pytest.approx(iso, abs=0.001)
        assert reduced_moment(sym, xyz, (b, c), top, TWO_AXIS, masses=avg) == pytest.approx(average, abs=0.001)
        # independent route: moment about the bond axis minus the parallel-axis term, per top
        m = masses_of(sym); left = np.zeros(len(m), bool); left[list(top)] = True
        u = (xyz[c] - xyz[b]) / np.linalg.norm(xyz[c] - xyz[b]); part = []
        for sel in (left, ~left):
            r = xyz[sel] - xyz[b]; perp = r - np.outer(r @ u, u)
            i_bond = float((m[sel] * (perp ** 2).sum(1)).sum())
            rc = (m[sel, None] * perp).sum(0) / m[sel].sum()
            part.append(i_bond - m[sel].sum() * float(rc @ rc))
        assert reduced_moment(sym, xyz, (b, c), top, TWO_AXIS) == pytest.approx(part[0] * part[1] / sum(part), rel=1e-10)
    # where both centres of mass lie on the bond, every definition coincides
    s2, x2 = _ethane_like(); t2 = find_top((s2, x2), 1, 0)
    assert reduced_moment(s2, x2, (0, 1), t2, TWO_AXIS) == pytest.approx(reduced_moment(s2, x2, (0, 1), t2, 3), rel=1e-9)
    with pytest.raises(ValueError):
        reduced_moment(sym, xyz, (3, 2), find_top((sym, xyz), 2, 3), "2b")
    assert Rotor(axis=(1, 2)).n_inertia == 3      # the default is unchanged
