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


def _real(v) -> bool:
    """A finite real number.  A Boolean is not one (True would otherwise be read as
    1 cm^-1, 1 K or a scale factor of 1), nor is text."""
    return (isinstance(v, (int, float, np.integer, np.floating))
            and not isinstance(v, (bool, np.bool_)) and bool(np.isfinite(v)))


def _check_sigma_T(sigma, T):
    if not (_real(sigma) and sigma >= 1):
        raise ValueError(f"symmetry number must be a number >= 1, got {sigma!r}")
    if not (_real(T) and T > 0):
        raise ValueError(f"temperature must be positive and finite, got {T!r}")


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
    if not (_real(inertia) and inertia > 0):
        raise ValueError(f"reduced moment of inertia must be positive and finite, got {inertia!r}")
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
        if not (_real(v) and v > 0):
            raise ValueError(f"harmonic oscillator: {name} must be positive and finite, got {v!r}")
    if not isinstance(include_zpe, (bool, np.bool_)):
        raise ValueError(f"harmonic oscillator: include_zpe must be True or False, got {include_zpe!r}")
    kT = KB_CM * T

    def x(scale):
        return freq_cm * scale / kT

    xs, xe, xc = x(scale_S), x(scale_E), x(scale_Cv)
    zpe = 0.5 * freq_cm * scale_zpe if include_zpe else 0.0
    # With x = h c nu / kT:
    #   S/R  = x / (e^x - 1) - ln(1 - e^-x)        Cv/R = x^2 e^x / (e^x - 1)^2
    # Each term is written in the form that keeps its digits in the range of x at hand.
    # In the ordinary range (ln 2 <= x < 300) these are the expressions used before,
    # operation for operation.
    #   ln(1 - e^-x): log1p(-e^-x) loses digits as x -> 0, where 1 - e^-x is formed by
    #     cancellation and finally rounds to 0 (S infinite at x = 1e-17);
    #     log(-expm1(-x)) loses them as x grows.  The two are equally good at x = ln 2,
    #     the usual crossover for this function.
    #   x / (e^x - 1): exact until e^x overflows near x = 709.8, where it returns 0
    #     although x e^-x is still a (tiny) number; above 700 it is formed from e^-x.
    #   x^2 e^x / (e^x - 1)^2: the square overflows near x = 354.9, and the quotient
    #     inf/inf or x^2 * 0 (for x below 1e-154) is not a number.  Above 300 the same
    #     function is formed from e^-x; below 1e-3 the ratio x / (1 - e^-x) is formed
    #     first, so that nothing is squared before it is of order one.
    #   The far tail, x >= 708 (_TAIL).  There e^-x is below 1e-307, so 1 - e^-x is 1 to
    #     far more digits than a float holds and the three functions are
    #       S/R = (x + 1) e^-x      Cv/R = x^2 e^-x      E_thermal/kT = x e^-x.
    #     They are still numbers a float can hold (down to 4.9e-324) where e^x has
    #     overflowed (x > 709.8: E was returned as 0), where e^-x itself has become 0
    #     (x > 745.1: S and Cv were returned as 0), and where x^2 overflows (x > 1.3e154:
    #     Cv was 0 * inf, not a number).  Each is formed as (c x h) h with h = e^(-x/2),
    #     so that every intermediate is an ordinary number and only the last product
    #     rounds, once, to the nearest float; beyond the smallest float the result is 0.
    with np.errstate(over="ignore", under="ignore"):
        log_term = np.log(-np.expm1(-xs)) if xs < _LN2 else np.log1p(-np.exp(-xs))
        if xs < _TAIL:
            first = xs / np.expm1(xs) if xs < 700.0 else xs * np.exp(-xs) / -np.expm1(-xs)
            S = R_CAL * (first - log_term)
        else:
            # h = 0 from x = 1490 on, where the true value is far below the smallest
            # float: the result is 0, and is not formed as (R x) * 0, in which R x
            # overflows for x near the largest float (inf * 0 is not a number)
            h = np.exp(-0.5 * xs)
            S = (R_CAL * (xs + 1.0) * h) * h if h > 0.0 else 0.0
        if xe < _TAIL:
            E = (kT * xe / np.expm1(xe) + zpe) / KCAL_TO_CM
        else:
            h = np.exp(-0.5 * xe)
            E = ((kT / KCAL_TO_CM * xe * h) * h if h > 0.0 else 0.0) + zpe / KCAL_TO_CM
        if 1e-3 <= xc < 300.0:
            Cv = R_CAL * xc ** 2 * np.exp(xc) / np.expm1(xc) ** 2
        elif xc < _TAIL:
            Cv = R_CAL * (xc / np.expm1(-xc)) ** 2 * np.exp(-xc)
        else:
            h = np.exp(-0.5 * xc)
            Cv = (R_CAL * xc * h) * (xc * h) if h > 0.0 else 0.0
        q = np.exp(-zpe / kT) / (-np.expm1(-xs))
    # ln q = -zpe/kT - ln(1 - e^-x).  With the zero-point energy (the form every
    # species uses) it is taken from q where q is an ordinary number, as before, and
    # directly where q is not: exp(-zpe/kT) underflows, or 1/(1 - e^-x) overflows
    # (x = 1e-312 gave an infinite ln q; it is 718.4).  Without the zero-point energy q
    # tends to 1 and its logarithm loses every digit of a small ln q (it was 0 from
    # x = 37 on), so that case is always computed directly.
    if include_zpe and 1e-290 < q < np.inf:
        lnq = np.log(q)
    else:
        lnq = -zpe / kT - log_term
    # Every finite input gives finite results or this error.  A result leaves the
    # range of a float only at the ends of that range: x = nu/kT itself overflows or
    # rounds to 0 (S and ln q are then infinite), or the zero-point term nu/2, or its
    # ratio to kT, is larger than the largest float.  q is not part of the promise: it
    # may be 0 or infinite where ln q is an ordinary number.
    if not all(np.isfinite(v) for v in (S, Cv, E, lnq)):
        raise ValueError(
            f"harmonic oscillator: the result for frequency {freq_cm!r} cm^-1 at {T!r} K cannot be "
            "held by a floating-point number (S, Cv, E, ln q = "
            f"{float(S)!r}, {float(Cv)!r}, {float(E)!r}, {float(lnq)!r})")
    return ModeThermo(T=T, q=float(q), S=float(S), Cv=float(Cv), E=float(E), lnq=float(lnq))


_LN2 = float(np.log(2.0))
#: From here on the oscillator functions are formed from e^(-x/2) (see harmonic_oscillator).
_TAIL = 708.0
