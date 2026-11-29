"""Reduced moments of inertia I(2,n) for internal rotation (paper Eqs. 8-9).

Notation of East & Radom (J. Chem. Phys. 106, 6655 (1997)): the molecule is
split by the rotating bond into two counter-rotating halves L and R and

    1 / I(2,n) = 1 / I_L + 1 / I_R ,   I_side = sum_i m_i d_i^2

where d_i is the distance of atom i from the rotation axis, chosen as

    n = 1 : the rotating bond itself
    n = 2 : parallel to the bond, through the centre of mass of the lighter half
    n = 3 : the line through the centres of mass of the two halves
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


def reduced_moment(symbols, coords, axis: tuple[int, int], top,
                   n: int = 3, masses=None) -> float:
    """I(2,n) in amu A^2.

    Parameters
    ----------
    symbols, coords : element symbols and Cartesian coordinates (Angstrom).
    axis  : 0-based indices (i, j) of the two atoms of the rotating bond.
    top   : 0-based indices of the atoms of one half (either one).
    n     : 1, 2 or 3 (see module docstring).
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
    if n == 1:
        point, direction = xyz[i], bond
    elif n == 2:
        point = com_l if m[left].sum() <= m[right].sum() else com_r
        direction = bond
    elif n == 3:
        point, direction = com_l, com_r - com_l
    else:
        raise ValueError("n must be 1, 2 or 3")
    il = _moment_about_axis(m[left], xyz[left], point, direction)
    ir = _moment_about_axis(m[right], xyz[right], point, direction)
    return il * ir / (il + ir)


def dihedral(coords, i, j, k, l) -> float:
    """Dihedral angle i-j-k-l in degrees (IUPAC sign convention)."""
    p = np.asarray(coords, dtype=float)
    b0, b1, b2 = p[i] - p[j], p[k] - p[j], p[l] - p[k]
    b1n = b1 / np.linalg.norm(b1)
    v = b0 - (b0 @ b1n) * b1n
    w = b2 - (b2 @ b1n) * b1n
    return float(np.degrees(np.arctan2(np.cross(b1n, v) @ w, v @ w)))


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
