"""Fourier-series representation of a hindrance potential (paper Eqs. 3-7).

    V(theta) = sum_{k=1..n} [ a_k (1 - cos k theta) + b_k sin k theta ]

The form has no constant term, so V(0) = 0 by construction: the scan must
start at the minimum-energy structure, as in the paper.
"""
from __future__ import annotations

import warnings
from dataclasses import dataclass

import numpy as np


@dataclass
class FourierPotential:
    """Coefficients a_k, b_k (k = 1..n) in the energy unit of the fitted data."""

    a: np.ndarray
    b: np.ndarray
    unit: str = "kcal/mol"

    def __post_init__(self):
        self.a = np.atleast_1d(np.asarray(self.a, dtype=float))
        self.b = np.atleast_1d(np.asarray(self.b, dtype=float))
        if self.a.shape != self.b.shape:
            raise ValueError("a and b must have the same length")

    @property
    def n_terms(self) -> int:
        return len(self.a)

    def __call__(self, theta):
        """Evaluate V at theta (radians)."""
        theta = np.asarray(theta, dtype=float)
        k = np.arange(1, self.n_terms + 1)
        kt = np.multiply.outer(theta, k)
        return (1.0 - np.cos(kt)) @ self.a + np.sin(kt) @ self.b

    def slope_at_zero(self) -> float:
        """dV/dtheta at theta=0 = sum k b_k; ~0 for a stationary point (Eq. 6)."""
        k = np.arange(1, self.n_terms + 1)
        return float(np.sum(k * self.b))

    def curvature_at_zero(self) -> float:
        """d2V/dtheta2 at theta=0 = sum k^2 a_k; > 0 at a minimum.

        (The paper's Eq. 7 prints sum k a_k; differentiating Eq. 3 twice gives
        k^2. Both are reported by :meth:`checks`.)
        """
        k = np.arange(1, self.n_terms + 1)
        return float(np.sum(k * k * self.a))

    def checks(self) -> dict:
        k = np.arange(1, self.n_terms + 1)
        grid = np.linspace(0.0, 2.0 * np.pi, 3601)
        v = self(grid)
        return {
            "sum_k_bk": self.slope_at_zero(),
            "sum_k_ak": float(np.sum(k * self.a)),
            "sum_k2_ak": self.curvature_at_zero(),
            "global_min_value": float(v.min()),
            "global_min_theta_deg": float(np.degrees(grid[v.argmin()])),
            "barrier_max": float(v.max()),
        }

    def complex_coefficients(self, m_max: int) -> np.ndarray:
        """Return c_m for m = -m_max..m_max with V = sum_m c_m exp(i m theta)."""
        c = np.zeros(2 * m_max + 1, dtype=complex)
        c[m_max] = np.sum(self.a)
        for k in range(1, min(self.n_terms, m_max) + 1):
            ck = -0.5 * self.a[k - 1] - 0.5j * self.b[k - 1]
            c[m_max + k] = ck
            c[m_max - k] = np.conj(ck)
        return c

    @classmethod
    def cosine(cls, barrier: float, n_fold: int, unit: str = "kcal/mol"):
        """Pitzer-Gwinn potential V = (barrier/2)(1 - cos n theta)."""
        a = np.zeros(n_fold)
        a[-1] = barrier / 2.0
        return cls(a, np.zeros(n_fold), unit)


def default_n_pairs(n_points: int) -> int:
    """Paper's rule: 5 cos/sin pairs, or 2n = m - 2 when few points are available.

    ``n_points`` counts every scan point including the repeated 0/360 point
    (13 for a 30-degree scan -> 5 pairs; 10 for a 40-degree scan -> 4 pairs).
    """
    return max(1, min(5, (n_points - 2) // 2))


def fit_fourier(theta_deg, energy, n_pairs: int | None = None,
                unit: str = "kcal/mol", closure: str = "warn") -> FourierPotential:
    """Least-squares fit of scan data to Eq. 3 (normal equations of Eq. 4-5).

    Parameters
    ----------
    theta_deg : scan angles in degrees, measured from the starting structure.
    energy    : energies relative to the theta=0 point (any unit).
    n_pairs   : number of (a_k, b_k) pairs; default follows the paper.
    closure   : what to do when a point one full turn from the first does not
                return to the starting energy (by more than 2 % of the range):
                "warn" (default), "raise", or "ignore".  Use "ignore" only for
                a scan that is known not to close and is reported as such.
    """
    if closure not in ("warn", "raise", "ignore"):
        raise ValueError("closure must be 'warn', 'raise' or 'ignore'")
    theta = np.radians(np.asarray(theta_deg, dtype=float))
    e = np.asarray(energy, dtype=float)
    if theta.shape != e.shape:
        raise ValueError("theta and energy must have the same length")
    if theta.size == 0 or not (np.all(np.isfinite(theta)) and np.all(np.isfinite(e))):
        raise ValueError("scan data are empty or contain non-finite values")
    # A point one full turn from the first one has a zero row in the design
    # matrix: the fit cannot see it.  Say so when its energy does not close.
    span = float(e.max() - e.min())
    for k in np.flatnonzero(np.isclose(np.abs(theta - theta[0]), 2.0 * np.pi, atol=1e-6)):
        gap = float(e[k] - e[0])
        if abs(gap) > max(0.02 * span, 1e-9) and closure != "ignore":
            msg = (f"scan does not close: the point at {np.degrees(theta[k] - theta[0]):.0f} deg "
                   f"differs from the start by {gap:+.4g} {unit} ({abs(gap) / span:.0%} of the "
                   "range). The fit ignores that point; the scan may have changed conformer.")
            if closure == "raise":
                raise ValueError(msg)
            warnings.warn(msg, stacklevel=2)
    if n_pairs is None:
        n_pairs = default_n_pairs(len(theta))
    if 2 * n_pairs > len(theta):
        raise ValueError("more coefficients than data points")
    k = np.arange(1, n_pairs + 1)
    kt = np.multiply.outer(theta, k)
    A = np.empty((len(theta), 2 * n_pairs))
    A[:, 0::2] = 1.0 - np.cos(kt)
    A[:, 1::2] = np.sin(kt)
    x, _, rank, _ = np.linalg.lstsq(A, e, rcond=None)
    if rank < 2 * n_pairs:
        raise ValueError(
            f"scan angles cannot determine {n_pairs} cos/sin pairs (rank {rank} of "
            f"{2 * n_pairs}): use fewer pairs or more distinct angles")
    return FourierPotential(x[0::2], x[1::2], unit)
