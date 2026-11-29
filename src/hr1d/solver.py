"""Energy levels of the 1-D hindered rotor (paper Eq. 1).

    -(hbar^2 / 2 I) psi'' + V(theta) psi = E psi,   psi periodic on [0, 2 pi)

Two independent solvers are provided:

* ``fgh``       Fourier grid Hamiltonian of Marston & Balint-Kurti
                (J. Chem. Phys. 91, 3571 (1989)) on a periodic grid - the
                method used in the paper.
* ``planewave`` variational expansion in exp(i m theta), using the Fourier
                coefficients of V directly.  Used as a cross-check.

Energies are returned in cm^-1 relative to the *bottom of the potential as
supplied* (V(0) = 0), so the rotor zero-point energy is included, as in the
paper.
"""
from __future__ import annotations

from typing import Callable

import numpy as np
from scipy.linalg import eigvalsh

from .constants import B_CONST, KCAL_TO_CM
from .fourier import FourierPotential

_UNIT_TO_CM = {"cm-1": 1.0, "kcal/mol": KCAL_TO_CM,
               "kJ/mol": KCAL_TO_CM / 4.184}


def rotational_constant(inertia: float) -> float:
    """B = hbar^2 / 2I in cm^-1 for I in amu A^2."""
    return B_CONST / inertia


def _v_on_grid(potential, theta, unit):
    if isinstance(potential, FourierPotential):
        return potential(theta) * _UNIT_TO_CM[potential.unit]
    return np.asarray(potential(theta), dtype=float) * _UNIT_TO_CM[unit]


def fgh_levels(potential: FourierPotential | Callable, inertia: float,
               n_grid: int = 1001, unit: str = "kcal/mol") -> np.ndarray:
    """Fourier grid Hamiltonian eigenvalues (cm^-1), ascending.

    ``n_grid`` is forced odd (the original FGH formulation); the paper found
    ~1000 points sufficient and that is the default here.
    """
    n = int(n_grid) | 1
    theta = 2.0 * np.pi * np.arange(n) / n
    v = _v_on_grid(potential, theta, unit)
    B = rotational_constant(inertia)
    m = np.arange(1, (n - 1) // 2 + 1)
    # T_ij = (2B/N) sum_m m^2 cos(m (theta_i - theta_j)); circulant matrix
    row = (2.0 * B / n) * (np.cos(np.multiply.outer(theta, m)) @ (m * m))
    idx = np.abs(np.subtract.outer(np.arange(n), np.arange(n)))
    Hmat = row[idx]
    Hmat[np.diag_indices(n)] += v
    return eigvalsh(Hmat)


def planewave_levels(potential: FourierPotential, inertia: float,
                     m_max: int = 300) -> np.ndarray:
    """Variational eigenvalues (cm^-1) in the basis exp(i m theta), |m|<=m_max."""
    if not isinstance(potential, FourierPotential):
        raise TypeError("planewave solver needs a FourierPotential")
    B = rotational_constant(inertia)
    scale = _UNIT_TO_CM[potential.unit]
    nb = 2 * m_max + 1
    c = potential.complex_coefficients(potential.n_terms) * scale
    Hmat = np.zeros((nb, nb), dtype=complex)
    ms = np.arange(-m_max, m_max + 1)
    Hmat[np.diag_indices(nb)] = B * ms.astype(float) ** 2 + c[potential.n_terms]
    for k in range(1, potential.n_terms + 1):
        ck = c[potential.n_terms + k]          # coefficient of exp(+i k theta)
        i = np.arange(k, nb)
        Hmat[i, i - k] = ck                    # <m|V|m-k> = c_k
        Hmat[i - k, i] = np.conj(ck)
    return eigvalsh(Hmat)


def solve_levels(potential, inertia: float, method: str = "fgh",
                 n_grid: int = 1001, m_max: int = 300,
                 unit: str = "kcal/mol") -> np.ndarray:
    if method == "fgh":
        return fgh_levels(potential, inertia, n_grid=n_grid, unit=unit)
    if method == "planewave":
        return planewave_levels(potential, inertia, m_max=m_max)
    raise ValueError(f"unknown method {method!r}")
