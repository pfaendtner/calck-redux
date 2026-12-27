"""Checks of values as they are written in a record, before any conversion.

``float("1.5")`` and ``float(True)`` succeed, and ``numpy.asarray(x, float)``
converts text and Booleans in the same way, so a check made after the conversion
cannot tell a number from text that looks like one.  The functions here look at
the value itself.  All fail closed: anything that is not what is asked for gives
False or None.
"""
from __future__ import annotations

import numpy as np


def is_real(x) -> bool:
    """A finite real number.  A Boolean is not one, nor is text."""
    return (isinstance(x, (int, float, np.integer, np.floating))
            and not isinstance(x, (bool, np.bool_)) and bool(np.isfinite(x)))


def is_whole(x) -> bool:
    """A whole number written as one (2, not 2.0, 2.9, True or "2")."""
    return isinstance(x, (int, np.integer)) and not isinstance(x, (bool, np.bool_))


def numbers(x, shape=None):
    """``x`` as a float array if it holds finite real numbers only (nested lists or
    tuples of numbers, or a numeric array), else None.  With ``shape`` the array must
    have exactly that shape; -1 in it stands for any length."""
    if isinstance(x, np.ndarray):
        if x.dtype.kind not in "fiu":
            return None
        a = x.astype(float)
    else:
        def ok(v):
            if isinstance(v, (list, tuple)):
                return all(ok(u) for u in v)
            return (isinstance(v, (int, float, np.integer, np.floating))
                    and not isinstance(v, (bool, np.bool_)))
        if not isinstance(x, (list, tuple)) or not ok(x):
            return None
        try:
            a = np.asarray(x, float)
        except (TypeError, ValueError):         # rows of different length
            return None
    if not np.all(np.isfinite(a)):
        return None
    if shape is not None and (a.ndim != len(shape)
                              or any(s != -1 and s != n for s, n in zip(shape, a.shape))):
        return None
    return a


#: Atoms count as lying on one line if none is further than this from it (Angstrom).
LINEAR_TOL = 1e-3


def cm2(x) -> float:
    """A frequency (cm^-1) as a species file holds it: two decimals.

    This is the one rounding rule for frequencies: the list of a species, the
    frequency a rotor names, and the groups of equal frequencies in the assignment of
    modes to rotors are all formed with it, so that a value means the same mode
    wherever it is written.  (It is NumPy's rule, round(100 x)/100 with ties to even,
    which the frequency lists have always used.  Python's own round() decides a value
    such as 250.015 by its binary expansion and gives 250.01 where this gives 250.02;
    until round 8 of the review the rotor used one rule and the list the other.)"""
    return float(np.round(np.float64(x), 2))


def is_linear(coords) -> bool:
    """All atoms on one straight line (two or more atoms)."""
    xyz = np.asarray(coords, float)
    if len(xyz) < 2:
        return False
    d = xyz - xyz[0]
    far = int(np.argmax(np.linalg.norm(d, axis=1)))
    length = np.linalg.norm(d[far])
    if not length > 0:
        return False
    u = d[far] / length
    return bool(np.all(np.linalg.norm(d - np.outer(d @ u, u), axis=1) <= LINEAR_TOL))


def n_vibrations(coords) -> int:
    """Number of normal vibrations of a molecule with these coordinates: 3N - 6, or
    3N - 5 if it is linear, or none for an atom."""
    n = len(coords)
    if n == 1:
        return 0
    return 3 * n - (5 if is_linear(coords) else 6)
