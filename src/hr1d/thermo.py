"""Partition functions and thermodynamic functions of a single 1-D mode.

Hindered rotor by direct count over levels (paper Eqs. 2, 11-13), free rotor
(Eqs. 10, 14-16), classical hindered rotor, and the harmonic oscillator that
the rotor replaces.

Units: q dimensionless; S and Cv in cal/(mol K); E in kcal/mol.  E is the
thermal energy  RT^2 d(ln q)/dT  measured from the bottom of the well, i.e.
it *includes* the zero-point energy, exactly as in Table 2 of the paper.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .constants import (AMU, ANGSTROM, H, KB, KB_CM, KCAL_TO_CM, R_CAL)
from .fourier import FourierPotential


@dataclass
class ModeThermo:
    T: float
    q: float
    S: float    # cal/(mol K)
    Cv: float   # cal/(mol K)
    E: float    # kcal/mol
    lnq: float | None = None    # ln q; kept separately because q can under- or overflow

    def __post_init__(self):
        if self.lnq is None:
            self.lnq = float(np.log(self.q)) if self.q > 0 else float("-inf")

    def as_dict(self):
        return {"T": self.T, "q": self.q, "S": self.S, "Cv": self.Cv, "E": self.E}


def _check_sigma_T(sigma, T):
    if not (np.isfinite(sigma) and sigma >= 1):
        raise ValueError(f"symmetry number must be >= 1, got {sigma}")
    if not (np.isfinite(T) and T > 0):
        raise ValueError(f"temperature must be positive and finite, got {T}")


def hindered_rotor(levels_cm, T: float, sigma: int = 1,
                   tail_tol: float = 1e-6) -> ModeThermo:
    """Direct-count thermodynamics from rotor levels (cm^-1 above the well bottom).

    Raises if the Boltzmann weight of the highest retained level is not
    negligible, which signals that the basis/grid is too small for this T.
    """
    _check_sigma_T(sigma, T)
    e = np.asarray(levels_cm, dtype=float)
    if e.size == 0 or not np.all(np.isfinite(e)):
        raise ValueError("rotor levels are empty or not finite")
    kT = KB_CM * T
    # Everything is computed from the levels relative to the lowest one, in units of
    # kT, so that the result does not depend on where the energy zero lies:
    #   ln q = ln z - e0/kT - ln sigma,   S/R = ln z - ln sigma + <x>,
    #   Cv/R = <(x - <x>)^2>,             E = e0 + kT <x>
    # with z = sum exp(-x) and <.> the Boltzmann average.  Forming q first and taking
    # its logarithm loses digits once exp(-e0/kT) leaves the normal floating-point
    # range (it gave a wrong S before it failed altogether).
    e0 = e.min()
    x = (e - e0) / kT
    w = np.exp(-x)
    z = w.sum()
    if w[e.argmax()] / z > tail_tol:
        raise ValueError(
            f"level sum not converged at T={T} K: increase n_grid/m_max "
            "or use the free-rotor limit")
    p = w / z
    mean_x = (p * x).sum()
    var_x = (p * (x - mean_x) ** 2).sum()
    lnq = np.log(z) - e0 / kT - np.log(sigma)
    with np.errstate(over="ignore", under="ignore"):
        q = np.exp(lnq)             # 0.0 or inf if it cannot be represented; lnq is exact
    return ModeThermo(
        T=T, q=float(q),
        S=float(R_CAL * (np.log(z) - np.log(sigma) + mean_x)),
        Cv=float(R_CAL * var_x),
        E=float((e0 + kT * mean_x) / KCAL_TO_CM),
        lnq=float(lnq),
    )


def free_rotor(inertia: float, T: float, sigma: int = 1) -> ModeThermo:
    """Classical free rotor: q = sqrt(8 pi^3 I k T) / (sigma h)."""
    _check_sigma_T(sigma, T)
    if not (np.isfinite(inertia) and inertia > 0):
        raise ValueError(f"reduced moment of inertia must be positive and finite, got {inertia}")
    I_si = inertia * AMU * ANGSTROM ** 2
    q = np.sqrt(8.0 * np.pi ** 3 * I_si * KB * T) / (sigma * H)
    return ModeThermo(T=T, q=float(q), S=float(R_CAL * (np.log(q) + 0.5)),
                      Cv=0.5 * R_CAL, E=0.5 * R_CAL * T / 1000.0)


def classical_hindered_rotor(potential: FourierPotential, inertia: float,
                             T: float, sigma: int = 1,
                             n_quad: int = 3600) -> ModeThermo:
    """Classical configuration-integral hindered rotor (high-T reference)."""
    theta = 2.0 * np.pi * np.arange(n_quad) / n_quad
    scale = {"kcal/mol": KCAL_TO_CM, "cm-1": 1.0,
             "kJ/mol": KCAL_TO_CM / 4.184}[potential.unit]
    v = potential(theta) * scale
    kT = KB_CM * T
    w = np.exp(-v / kT)
    z = w.mean()
    vm = (w * v).mean() / z
    vm2 = (w * v * v).mean() / z
    fr = free_rotor(inertia, T, sigma)
    q = fr.q * z
    return ModeThermo(
        T=T, q=float(q),
        S=float(R_CAL * (np.log(q) + 0.5 + vm / kT)),
        Cv=float(R_CAL * (0.5 + (vm2 - vm ** 2) / kT ** 2)),
        E=float((0.5 * kT + vm) / KCAL_TO_CM),
    )


def harmonic_oscillator(freq_cm: float, T: float, include_zpe: bool = True,
                        scale_S: float = 1.0, scale_E: float = 1.0,
                        scale_zpe: float = 1.0, scale_Cv: float = 1.0) -> ModeThermo:
    """Quantum harmonic oscillator with optional property-specific scale factors.

    The paper follows Scott & Radom: 1.0015 (S), 0.9989 (E_vib, Cv), 0.9806 (ZPE)
    for B3LYP/CBSB7 frequencies.  ``q`` is referenced to the well bottom when
    ``include_zpe`` is true (consistent with the hindered-rotor q).
    """
    for name, v in (("frequency", freq_cm), ("temperature", T), ("scale_S", scale_S),
                    ("scale_E", scale_E), ("scale_zpe", scale_zpe), ("scale_Cv", scale_Cv)):
        if not (np.ndim(v) == 0 and np.isfinite(v) and v > 0):
            raise ValueError(f"harmonic oscillator: {name} must be positive and finite, got {v}")
    kT = KB_CM * T

    def x(scale):
        return freq_cm * scale / kT

    xs, xe, xc = x(scale_S), x(scale_E), x(scale_Cv)
    zpe = 0.5 * freq_cm * scale_zpe if include_zpe else 0.0
    with np.errstate(over="ignore", under="ignore"):
        # for very large x, e^x overflows to inf and x / inf is the correct limit, 0
        S = R_CAL * (xs / np.expm1(xs) - np.log1p(-np.exp(-xs)))
        E_th = kT * xe / np.expm1(xe)
        if xc < 500.0:
            Cv = R_CAL * xc ** 2 * np.exp(xc) / np.expm1(xc) ** 2
        else:                       # the same function, written so that nothing overflows
            Cv = R_CAL * xc ** 2 * np.exp(-xc) / np.expm1(-xc) ** 2
        q = np.exp(-zpe / kT) / (-np.expm1(-xs))
    # ln q: from q where q is an ordinary number, directly where exp(-zpe/kT) underflows
    lnq = np.log(q) if q > 1e-290 else -zpe / kT - np.log(-np.expm1(-xs))
    return ModeThermo(T=T, q=float(q), S=float(S), Cv=float(Cv),
                      E=float((E_th + zpe) / KCAL_TO_CM), lnq=float(lnq))
