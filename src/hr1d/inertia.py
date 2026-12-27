"""Reduced moments of inertia I(2,n) for internal rotation (paper Eqs. 8-9).

Notation of East & Radom (J. Chem. Phys. 106, 6655 (1997)): the molecule is
split by the rotating bond into two counter-rotating halves L and R and

    1 / I(2,n) = 1 / I_L + 1 / I_R ,   I_side = sum_i m_i d_i^2

where d_i is the distance of atom i from the rotation axis, chosen as

    n = 1 : the rotating bond itself
    n = 2 : parallel to the bond, through the centre of mass of the lighter half
    n = 3 : the line through the centres of mass of the two halves

A fourth, separately named variant, n = "2-two-axis", is not from the paper's
text: each half about its own axis parallel to the bond through its own
centre of mass.  It reproduces the values plotted in the paper's Fig. 7b at
the minimum of structure C; see ``reduced_moment``.  Nothing uses it by default.
"""
from __future__ import annotations

import numpy as np

from .constants import COVALENT_RADII, MASSES


def masses_of(symbols) -> np.ndarray:
    return np.array([MASSES[s] for s in symbols])


def connectivity(symbols, coords, scale: float = 1.3) -> list[set[int]]:
    """Bond graph from covalent radii (0-based adjacency sets)."""
    xyz = np.asarray(coords, dtype=float)
    n = len(symbols)
    r = np.array([COVALENT_RADII[s] for s in symbols])
    d = np.linalg.norm(xyz[:, None, :] - xyz[None, :, :], axis=-1)
    adj = [set() for _ in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            if d[i, j] < scale * (r[i] + r[j]):
                adj[i].add(j)
                adj[j].add(i)
    return adj


def find_top(adj, pivot: int, origin: int) -> list[int]:
    """Atoms on the ``pivot`` side of the bond origin-pivot (0-based, incl. pivot).

    ``adj`` may be an adjacency list or ``(symbols, coords)``.  Raises if the
    bond is part of a ring (the two sides are then not separable).
    """
    if isinstance(adj, tuple):
        adj = connectivity(*adj)
    seen = {pivot}
    stack = [pivot]
    while stack:
        a = stack.pop()
        for b in adj[a]:
            if a == pivot and b == origin:
                continue
            if b == origin:
                raise ValueError("bond is in a ring; top is not separable")
            if b not in seen:
                seen.add(b)
                stack.append(b)
    return sorted(seen)


def find_rotors(symbols, coords) -> list[tuple[int, int]]:
    """Bonds between two polyvalent atoms that are not in a ring (0-based pairs).

    This is a convenience for the 'identification of all tops' step of the
    paper's Fig. 1; it cannot tell single from multiple bonds, so the list
    must be reviewed by the user.
    """
    adj = connectivity(symbols, coords)
    out = []
    for i in range(len(symbols)):
        for j in adj[i]:
            if j > i and len(adj[i]) > 1 and len(adj[j]) > 1:
                try:
                    find_top(adj, j, i)
                except ValueError:
                    continue
                out.append((i, j))
    return out


def _moment_about_axis(m, xyz, point, direction) -> float:
    u = direction / np.linalg.norm(direction)
    r = xyz - point
    perp = r - np.outer(r @ u, u)
    return float(np.sum(m * np.einsum("ij,ij->i", perp, perp)))


TWO_AXIS = "2-two-axis"


def reduced_moment(symbols, coords, axis: tuple[int, int], top,
                   n=3, masses=None) -> float:
    """I(2,n) in amu A^2.

    Parameters
    ----------
    symbols, coords : element symbols and Cartesian coordinates (Angstrom).
    axis  : 0-based indices (i, j) of the two atoms of the rotating bond.
    top   : 0-based indices of the atoms of one half (either one).
    n     : 1, 2 or 3 (see module docstring), or the string "2-two-axis"
            (``inertia.TWO_AXIS``).  The latter is NOT a definition from the
            2007 paper's text.  It takes each top about its own axis, parallel
            to the bond, through its own centre of mass, and combines the two
            as I_L I_R / (I_L + I_R).  It was inferred from the paper's
            Fig. 7b, which it matches at the minimum-energy geometry of
            structure C (about 48 and 20 amu A^2, with average atomic masses
            passed as ``masses``); the paper's text defines I(2,2) with a
            single axis, which is what n = 2 computes.  It is offered so that
            the figure's values can be computed, never as a default.
    masses: atomic masses in amu; default the most abundant isotopes.
    """
    xyz = np.asarray(coords, dtype=float)
    m = masses_of(symbols) if masses is None else np.asarray(masses, float)
    left = np.zeros(len(m), dtype=bool)
    left[list(top)] = True
    right = ~left
    if not left.any() or not right.any():
        raise ValueError("top must be a proper subset of the atoms")
    i, j = axis
    if left[i] == left[j]:
        raise ValueError("axis atoms must lie on opposite sides")
    bond = xyz[j] - xyz[i]
    com_l = (m[left, None] * xyz[left]).sum(0) / m[left].sum()
    com_r = (m[right, None] * xyz[right]).sum(0) / m[right].sum()
    if n == TWO_AXIS:
        il = _moment_about_axis(m[left], xyz[left], com_l, bond)
        ir = _moment_about_axis(m[right], xyz[right], com_r, bond)
        return il * ir / (il + ir)
    if n == 1:
        point, direction = xyz[i], bond
    elif n == 2:
        ml, mr = m[left].sum(), m[right].sum()
        point = com_l if ml <= mr else com_r
        direction = bond
        if abs(ml - mr) <= 1e-9 * (ml + mr):
            # equal masses (exactly, or to within rounding): "the lighter top" is not
            # defined.  For an exact tie the axis goes through the named top; otherwise
            # through whichever sum is smaller, as always.  Report both candidates.
            both = []
            for pt in (com_l, com_r):
                x = _moment_about_axis(m[left], xyz[left], pt, bond)
                y = _moment_about_axis(m[right], xyz[right], pt, bond)
                both.append(x * y / (x + y))
            if abs(both[0] - both[1]) > 1e-9 * max(both):
                import warnings
                used = 0 if ml <= mr else 1       # the branch that chose the axis above
                warnings.warn(
                    "I(2,2): the two tops have equal mass to within rounding, so the paper's "
                    "rule (axis through the lighter top) does not single one out. Axis through "
                    f"the named top: {both[0]:.4f} amu A^2; through the other: {both[1]:.4f} "
                    f"amu A^2. The mass sums as computed pick the {'named' if used == 0 else 'other'} "
                    f"top: {both[used]:.4f} is returned",
                    stacklevel=2)
    elif n == 3:
        point, direction = com_l, com_r - com_l
    else:
        raise ValueError('n must be 1, 2, 3 or "2-two-axis"')
    il = _moment_about_axis(m[left], xyz[left], point, direction)
    ir = _moment_about_axis(m[right], xyz[right], point, direction)
    return il * ir / (il + ir)


def dihedral(coords, i, j, k, l) -> float:
    """Dihedral angle i-j-k-l in degrees (IUPAC sign convention).

    NaN where the angle is not defined: the two axis atoms coincide, or an outer
    atom lies on the axis (its arm has no component perpendicular to it; this
    includes an outer atom that coincides with its axis atom), or a coordinate is
    not finite.  The limit is 1e-6 Angstrom, the precision of printed coordinates.
    Before version 0.4.0 such a case returned 0 degrees."""
    p = np.asarray(coords, dtype=float)
    b0, b1, b2 = p[i] - p[j], p[k] - p[j], p[l] - p[k]
    n1 = np.linalg.norm(b1)
    if not (np.all(np.isfinite([b0, b1, b2])) and n1 > DIHEDRAL_MIN_ARM):
        return float("nan")
    b1n = b1 / n1
    v = b0 - (b0 @ b1n) * b1n
    w = b2 - (b2 @ b1n) * b1n
    if not (np.linalg.norm(v) > DIHEDRAL_MIN_ARM and np.linalg.norm(w) > DIHEDRAL_MIN_ARM):
        return float("nan")
    return float(np.degrees(np.arctan2(np.cross(b1n, v) @ w, v @ w)))


#: Shortest axis, and shortest perpendicular arm, for which a dihedral is defined (Angstrom).
DIHEDRAL_MIN_ARM = 1e-6


def rotate_top(coords, axis: tuple[int, int], top, angle_deg: float) -> np.ndarray:
    """Rigidly rotate the ``top`` atoms about the bond axis (i -> j)."""
    xyz = np.array(coords, dtype=float)
    i, j = axis
    u = xyz[j] - xyz[i]
    u /= np.linalg.norm(u)
    t = np.radians(angle_deg)
    idx = list(top)
    r = xyz[idx] - xyz[j]
    xyz[idx] = (xyz[j] + r * np.cos(t) + np.cross(u, r) * np.sin(t)
                + np.outer(r @ u, u) * (1.0 - np.cos(t)))
    return xyz
