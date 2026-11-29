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
