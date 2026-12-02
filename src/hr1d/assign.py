"""Match internal rotors to the harmonic modes they replace, and build a
species description from the output of any electronic-structure program.

The matching projects each mass-weighted normal mode onto a rigid
counter-rotation of the two halves of the molecule about the rotor bond
(overall translation and rotation projected out).  When several rotors are
present each gets a different mode: the assignment maximises the summed
squared overlap (coupled torsions share modes, see MANUSCRIPT.md Sect. 3.8).
"""
from __future__ import annotations

import numpy as np

from .constants import HARTREE_KCAL
from .inertia import find_top, masses_of, reduced_moment, rotate_top


def torsion_vector(symbols, coords, i: int, j: int, top) -> np.ndarray:
    """Unit, mass-weighted displacement for rotation of ``top`` about bond i-j
    (0-based), with overall translation and rotation projected out."""
    xyz = np.asarray(coords, float)
    m = masses_of(symbols)
    v = ((rotate_top(xyz, (i, j), top, 1e-3) - xyz) * np.sqrt(m)[:, None]).ravel()
    com = (m[:, None] * xyz).sum(0) / m.sum()
    basis = []
    for a in range(3):
        t = np.zeros((len(symbols), 3)); t[:, a] = 1
        basis.append((t * np.sqrt(m)[:, None]).ravel())
        e = np.zeros(3); e[a] = 1
        basis.append((np.cross(e, xyz - com) * np.sqrt(m)[:, None]).ravel())
    q, _ = np.linalg.qr(np.array(basis).T)
    v -= q @ (q.T @ v)
    return v / np.linalg.norm(v)


def assign_rotor_modes(symbols, coords, frequencies, modes_cart, rotors):
    """One real mode per rotor.

    frequencies : all frequencies (cm^-1, imaginary ones negative)
    modes_cart  : (n_modes, 3N) Cartesian displacements, same order
    rotors      : list of (i, j, top) with 0-based atom numbers
    Returns a list of (frequency, squared overlap) in rotor order.
    """
    from scipy.optimize import linear_sum_assignment
    freqs = np.asarray(frequencies, float)
    if np.shape(modes_cart) != (len(freqs), 3 * len(symbols)):
        raise ValueError(f"normal modes have shape {np.shape(modes_cart)}; expected "
                         f"({len(freqs)}, {3 * len(symbols)}): one row per frequency")
    mw = np.asarray(modes_cart, float) * np.sqrt(np.repeat(masses_of(symbols), 3))[None, :]
    mw /= np.linalg.norm(mw, axis=1)[:, None]
    real = np.where(freqs > 0)[0]
    if not rotors:
        return []
    ov = np.array([(mw[real] @ torsion_vector(symbols, coords, i, j, top)) ** 2
                   for i, j, top in rotors])
    _, cols = linear_sum_assignment(-ov)
    return [(float(freqs[real][k]), float(o[k])) for o, k in zip(ov, cols)]


def symmetry_number(symbols, coords, tol: float = 0.1) -> int:
    """External rotational symmetry number from the geometry alone: the number
    of proper rotations that map the molecule onto itself (atoms of the same
    element within ``tol`` Angstrom).  Linear molecules give 1 or 2."""
    xyz = np.asarray(coords, float)
    n = len(symbols)
    if n == 1:
        return 1
    m = masses_of(symbols)
    x = xyz - (m[:, None] * xyz).sum(0) / m.sum()
    r = np.linalg.norm(x, axis=1)

    def maps(R):
        y = x @ R.T
        for k in range(n):
            d = np.linalg.norm(x - y[k], axis=1)
            d[[s != symbols[k] for s in symbols]] = np.inf
            if d.min() > tol:
                return False
        return True

    # linear molecule: all atoms on one line through the centre of mass
    far = int(np.argmax(r))
    u = x[far] / r[far]
    if np.all(np.linalg.norm(x - np.outer(x @ u, u), axis=1) < tol):
        return 2 if maps(-np.eye(3) + 2 * np.outer(np.cross(u, _perp(u)), np.cross(u, _perp(u)))) else 1
    # reference frame from two atoms that are not collinear with the centre
    a = far
    b = max((k for k in range(n) if k != a),
            key=lambda k: np.linalg.norm(np.cross(x[a], x[k])))

    def frame(p, q):
        e1 = p / np.linalg.norm(p)
        e3 = np.cross(p, q)
        if np.linalg.norm(e3) < 1e-6:
            return None
        e3 /= np.linalg.norm(e3)
        return np.array([e1, np.cross(e3, e1), e3])

    F = frame(x[a], x[b])
    found = []
    for a2 in range(n):
        if symbols[a2] != symbols[a] or abs(r[a2] - r[a]) > tol:
            continue
        for b2 in range(n):
            if (b2 == a2 or symbols[b2] != symbols[b] or abs(r[b2] - r[b]) > tol
                    or abs(np.linalg.norm(x[a2] - x[b2]) - np.linalg.norm(x[a] - x[b])) > tol):
                continue
            F2 = frame(x[a2], x[b2])
            if F2 is None:
                continue
            R = F2.T @ F                      # proper rotation taking (a, b) to (a2, b2)
            if maps(R):
                found.append(R)
    # count distinct atom permutations (rotations that differ only by noise count once)
    perms = {tuple(int(np.argmin(np.where([s == symbols[k] for s in symbols],
                                          np.linalg.norm(x - (x @ R.T)[k], axis=1), np.inf)))
                   for k in range(n)) for R in found}
    return max(len(perms), 1)


def _perp(u):
    v = np.array([1.0, 0, 0]) if abs(u[0]) < 0.9 else np.array([0, 1.0, 0])
    w = np.cross(u, v)
    return w / np.linalg.norm(w)


def build_species(freq: dict, scans=(), label: str = "", scale: dict | None = None,
                  sigma_ext: int | None = None, energy_hartree: float | None = None,
                  messages: list | None = None) -> dict:
    """Species dictionary (the JSON read by ``hr1d species``) from parsed output.

    freq  : dict with symbols, coords, frequencies, modes, mult, energy_hartree
            and optionally sigma_ext (as returned by hr1d.gaussian.parse_log)
    scans : dicts with dihedral (1-based a, b, c, d), theta_deg, energy_hartree
            and optionally sigma, label, top (1-based)
    """
    say = (messages.append if messages is not None else lambda s: None)
    sym, xyz = freq["symbols"], np.asarray(freq["coords"], float)
    freqs = np.asarray(freq["frequencies"], float)
    n_imag = int((freqs < 0).sum())
    if n_imag:
        say(f"{n_imag} imaginary frequency(ies): {freqs[freqs < 0].round(1).tolist()} cm-1 "
            "(expected: 0 for a minimum, 1 for a transition state)")
    defs, rot = [], []
    for s in scans:
        a, b, c, d = [k - 1 for k in s["dihedral"]]
        top = [t - 1 for t in s["top"]] if s.get("top") else find_top((sym, xyz), c, b)
        e = np.asarray(s["energy_hartree"], float)
        v = (e - e[0]) * HARTREE_KCAL
        name = s.get("label") or f"bond {b + 1}-{c + 1}"
        ref = freq.get("energy_hartree")
        if ref is not None and abs(e[0] - ref) * HARTREE_KCAL > 0.05:
            say(f"rotor {name}: first scan point is {(e[0] - ref) * HARTREE_KCAL:+.2f} kcal/mol from "
                "the optimised structure (different level of theory, or the scan did not start there?)")
        if v.min() < -0.05:
            say(f"rotor {name}: the scan finds a conformer {-v.min():.2f} kcal/mol BELOW the "
                "optimised structure; consider re-optimising from that scan point")
        if abs(v[-1] - v[0]) > 0.1 and abs(s["theta_deg"][-1] - s["theta_deg"][0] - 360) < 1:
            say(f"rotor {name}: the scan does not close ({v[-1]:+.2f} kcal/mol at 360 deg); "
                "other coordinates changed along the scan (hysteresis)")
        defs.append((b, c, top))
        rot.append({"label": name, "axis": [b + 1, c + 1], "top": [t + 1 for t in top],
                    "sigma": int(s.get("sigma", 1)),
                    "inertia": round(reduced_moment(sym, xyz, (b, c), top, 3), 4),
                    "theta_deg": [round(float(t), 3) for t in s["theta_deg"]],
                    "energy": v.round(5).tolist()})
    if rot and "modes" in freq and freq["modes"] is not None:
        for r, (nu, ov) in zip(rot, assign_rotor_modes(sym, xyz, freqs, freq["modes"], defs)):
            r["frequency"] = round(nu, 2)
            r["overlap2"] = round(ov, 3)
            if ov < 0.5:
                say(f"rotor {r['label']}: best matching mode ({nu:.1f} cm-1) has squared overlap "
                    f"{ov:.2f} only; the torsion is mixed with other motions")
    elif rot:
        say("no normal modes available: rotors were NOT matched to frequencies; set "
            "'frequency' for each rotor by hand")
    geo = symmetry_number(sym, xyz)
    sig = sigma_ext if sigma_ext is not None else freq.get("sigma_ext") or geo
    if sig != geo:
        say(f"external symmetry number {sig} used; the geometry alone suggests {geo}")
    return {"label": label, "symbols": list(sym), "coords": xyz.round(6).tolist(),
            "frequencies": freqs.round(2).tolist(), "multiplicity": int(freq.get("mult", 1)),
            "sigma_ext": int(sig),
            "energy_hartree": energy_hartree if energy_hartree is not None else freq.get("energy_hartree"),
            "scale": scale or {}, "rotors": rot}
