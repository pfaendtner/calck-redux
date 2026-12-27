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

from .checks import cm2, is_real, is_whole, n_vibrations, numbers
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


#: Two assignments whose summed squared overlaps agree to this count as equally good.
OVERLAP_TIE_TOL = 1e-9


def choose_modes(ov, fr, forced=None):
    """One column (mode) for every row (rotor) of the matrix of squared overlaps
    ``ov``, by the largest sum.  Returns (cols, cost, open).

    fr     : the frequency of every column
    forced : {row: column} fixed beforehand

    ``open`` answers one question: is there an assignment whose sum is within
    OVERLAP_TIE_TOL of the best one and which removes a different *multiset* of
    frequencies?  What the thermodynamics depend on is that multiset, so exchanging
    two modes of the same frequency, or which rotor takes which of the chosen modes,
    is no ambiguity.

    How it is decided.  Columns are grouped by frequency (to the two decimals a
    species file keeps, by the same rule: checks.cm2).  Let the best assignment use c_g columns of group g.  Any
    assignment with another multiset uses fewer than c_g columns of at least one
    group it shares with the best one (both choose the same number of columns).  So
    for every group in use the best assignment that takes at most c_g - 1 of its
    columns is computed, and the answer is "open" if one of them is within the
    tolerance.  The limit is imposed exactly: |g| - c_g + 1 extra rows are added that
    can only take columns of group g, which leaves c_g - 1 of them for the rotors.
    This is one assignment problem per frequency group in use (at most one per
    rotor), not an enumeration.  (Until round 7 of the review one chosen edge at a
    time was forbidden; a second copy of the same frequency then took its place and
    an equally good mode of another frequency went unseen.)"""
    from scipy.optimize import linear_sum_assignment
    ov = np.asarray(ov, float)
    n, m = ov.shape
    key = [cm2(f) for f in fr]
    forced = dict(forced or {})
    BAR = -10.0 * (n + 1)                            # worse than any real assignment

    def solve(limit=None):
        """Best assignment; ``limit`` = (group, most columns of it the rotors may take)."""
        mat = ov.copy()
        if limit is not None:
            members = [k for k in range(m) if key[k] == limit[0]]
            extra = np.full((len(members) - limit[1], m), BAR)
            extra[:, members] = 0.0
            mat = np.vstack([mat, extra])
        for i, k in forced.items():
            keep = mat[i, k]
            mat[i, :] = BAR
            mat[:, k] = BAR
            mat[i, k] = keep
        if mat.shape[0] > m:
            return None, -np.inf
        rows, cols = linear_sum_assignment(-mat)
        total = float(mat[rows, cols].sum())
        return cols[:n], (total if total > BAR / 2 else -np.inf)

    cols, cost = solve()
    if not np.isfinite(cost):
        raise ValueError("no assignment of modes to rotors is possible with the modes given")
    used = {}
    for k in cols:
        used[key[k]] = used.get(key[k], 0) + 1
    open_ = any(solve((g, c - 1))[1] >= cost - OVERLAP_TIE_TOL for g, c in used.items())
    return cols, cost, bool(open_)


def _assignment(symbols, coords, frequencies, modes_cart, rotors, forced=None):
    """Assignment of real modes to rotors by largest summed squared overlap.

    forced : {rotor number: position among the real modes} fixed beforehand
    Returns (cols, overlaps, real frequencies, open, cost): ``cols[i]`` is the
    position, among the real modes, of the mode of rotor i; ``open`` is True when
    another assignment that removes a different set of frequencies is as good, so
    that the normal modes do not decide which oscillators are replaced; ``cost``
    is the summed overlap.
    """
    freqs = np.asarray(frequencies, float)
    mc = numbers(modes_cart, (len(freqs), 3 * len(symbols)))
    if mc is None:
        raise ValueError(f"normal modes must be finite numbers of shape ({len(freqs)}, "
                         f"{3 * len(symbols)}): one row per frequency; got shape "
                         f"{np.shape(modes_cart) if isinstance(modes_cart, np.ndarray) else 'that is not'}")
    mw = mc * np.sqrt(np.repeat(masses_of(symbols), 3))[None, :]
    norm = np.linalg.norm(mw, axis=1)
    if not (np.all(np.isfinite(mw)) and np.all(norm > 0)):
        raise ValueError("normal modes must be finite and non-zero")
    mw /= norm[:, None]
    real = np.where(freqs > 0)[0]
    if len(real) < len(rotors):
        raise ValueError(f"{len(rotors)} rotors but only {len(real)} real modes")
    ov = np.array([(mw[real] @ torsion_vector(symbols, coords, i, j, top)) ** 2
                   for i, j, top in rotors])
    fr = freqs[real]
    cols, cost, open_ = choose_modes(ov, fr, forced)
    return cols, ov, fr, open_, cost


def assign_rotor_modes(symbols, coords, frequencies, modes_cart, rotors):
    """One real mode per rotor.

    frequencies : all frequencies (cm^-1, imaginary ones negative)
    modes_cart  : (n_modes, 3N) Cartesian displacements, same order
    rotors      : list of (i, j, top) with 0-based atom numbers
    Returns a list of (frequency, squared overlap) in rotor order.
    """
    if not rotors:
        return []
    cols, ov, fr, _, _ = _assignment(symbols, coords, frequencies, modes_cart, rotors)
    return [(float(fr[k]), float(o[k])) for o, k in zip(ov, cols)]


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
                  messages: list | None = None, report: dict | None = None) -> dict:
    """Species dictionary (the JSON read by ``hr1d species``) from parsed output.

    freq  : dict with symbols, coords, frequencies, modes, mult, energy_hartree
            and optionally sigma_ext (as returned by hr1d.gaussian.parse_log)
    scans : dicts with dihedral (1-based a, b, c, d), theta_deg, energy_hartree
            and optionally sigma, label, top (1-based) and mode (the harmonic
            mode the rotor replaces, given by hand: 1-based position among the
            real frequencies, imaginary ones not counted)
    report: if a dict is passed, report["assignment"] says for every rotor how
            its replaced mode was found:
              "modes"       from the normal modes (and in agreement with a mode
                            given by hand, if one was given)
              "explicit"    given by hand, with nothing in the normal modes to
                            confirm it (no normal modes, or the modes leave it open)
              "none"        not found: there are no normal modes
              "open"        not found: two assignments that remove different
                            frequencies match the torsions equally well
            A rotor that is "none" or "open" has no ``frequency`` in the result;
            used as it is, it would be added to the oscillators without replacing
            one.  A mode given by hand that the normal modes contradict is an error.
    """
    say = (messages.append if messages is not None else lambda s: None)
    # every value is checked as it is given, before any conversion: text that looks
    # like a number, and True/False, would otherwise be converted and used
    sym = freq.get("symbols")
    if not (isinstance(sym, (list, tuple)) and sym and all(isinstance(x, str) and x for x in sym)):
        raise ValueError("the frequency record has no list of atoms")
    xyz = numbers(freq.get("coords"), (len(sym), 3))
    if xyz is None:
        raise ValueError("coordinates must be three finite numbers for every atom (text and "
                         "True/False are not numbers)")
    freqs = numbers(freq.get("frequencies"), (-1,))
    if freqs is None or np.any(freqs == 0):
        raise ValueError("frequencies must be finite, non-zero numbers (text and True/False are "
                         "not numbers)")
    if freq.get("modes") is not None and len(freqs) == 0 and len(freq["modes"]) == 0:
        freq = {**freq, "modes": None}                # an atom: no vibrations, no modes
    if freq.get("modes") is not None and numbers(freq["modes"], (len(freqs), 3 * len(sym))) is None:
        raise ValueError(f"normal modes must be finite numbers of shape ({len(freqs)}, {3 * len(sym)}): "
                         "one row for every frequency")
    mult = freq.get("mult")
    if not (is_whole(mult) and mult >= 1):
        raise ValueError(f"the multiplicity must be a whole number >= 1, got {mult!r} (a Gaussian "
                         "log that does not state it is not read as a singlet)")
    e_el = energy_hartree if energy_hartree is not None else freq.get("energy_hartree")
    if e_el is not None and not is_real(e_el):
        raise ValueError(f"the electronic energy must be a finite number, got {e_el!r}")
    for k, s in enumerate(scans, 1):
        th, en = numbers(s.get("theta_deg"), (-1,)), numbers(s.get("energy_hartree"), (-1,))
        if th is None or en is None or len(th) != len(en) or len(th) < 2:
            raise ValueError(f"scan {k}: angles and energies must be two lists of finite numbers "
                             "of one length")
        if not (is_whole(s.get("sigma", 1)) and s.get("sigma", 1) >= 1):
            raise ValueError(f"scan {k}: the symmetry number of the rotor must be a whole number "
                             f">= 1, got {s.get('sigma')!r}")
    want = n_vibrations(xyz)
    if len(freqs) != want:
        say(f"{len(freqs)} frequencies given; a molecule of {len(sym)} atoms with this structure "
            f"has {want} normal vibrations. The vibrational partition function is incomplete (or "
            "overcomplete) unless that is intended")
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
    real = freqs[freqs > 0]
    forced = {}
    for n, s in enumerate(scans):
        m = s.get("mode")
        if m is None:
            continue
        if not (isinstance(m, (int, np.integer)) and not isinstance(m, bool) and 1 <= m <= len(real)):
            raise ValueError(f"rotor {rot[n]['label']}: mode must be a whole number from 1 to "
                             f"{len(real)} (position among the real frequencies), got {m!r}")
        if int(m) - 1 in forced.values():
            raise ValueError(f"rotor {rot[n]['label']}: mode {m} is given for two rotors")
        forced[n] = int(m) - 1
    how = ["none"] * len(rot)
    has_modes = freq.get("modes") is not None
    if rot and has_modes:
        cols, ov, fr, open_, cost = _assignment(sym, xyz, freqs, freq["modes"], defs)
        if forced:
            f_cols, _, _, f_open, f_cost = _assignment(sym, xyz, freqs, freq["modes"], defs, forced)
            if f_cost < cost - OVERLAP_TIE_TOL:
                bad = [n for n in forced if cols[n] != forced[n]]
                raise ValueError(
                    "the mode given by hand contradicts the normal modes: "
                    + "; ".join(f"rotor {rot[n]['label']}: mode {forced[n] + 1} ({fr[forced[n]]:.1f} cm-1, "
                                f"squared overlap {ov[n][forced[n]]:.2f}) is given, the modes point to "
                                f"mode {cols[n] + 1} ({fr[cols[n]]:.1f} cm-1, {ov[n][cols[n]]:.2f})"
                                for n in bad))
            was_open, cols, open_ = open_, f_cols, f_open
        for n, r in enumerate(rot):
            if open_ and n not in forced:
                how[n] = "open"
                continue
            nu, o = float(fr[cols[n]]), float(ov[n][cols[n]])
            r["frequency"] = cm2(nu)
            r["overlap2"] = round(o, 3)
            how[n] = "explicit" if (n in forced and was_open) else "modes"
            if n in forced:
                r["mode"] = forced[n] + 1
            if o < 0.5:
                say(f"rotor {r['label']}: best matching mode ({nu:.1f} cm-1) has squared overlap "
                    f"{o:.2f} only; the torsion is mixed with other motions")
        if open_:
            say("the normal modes match two different sets of frequencies to the rotors equally "
                "well: rotor(s) " + ", ".join(r["label"] for n, r in enumerate(rot) if how[n] == "open")
                + " were NOT matched; give 'mode' for each by hand")
    elif rot:
        for n, r in enumerate(rot):
            if n in forced:
                r["frequency"] = cm2(real[forced[n]])
                r["mode"] = forced[n] + 1
                how[n] = "explicit"
        if any(h == "none" for h in how):
            say("no normal modes available: rotors were NOT matched to frequencies; set "
                "'frequency' for each rotor by hand")
    if report is not None:
        report["assignment"] = how
    geo = symmetry_number(sym, xyz)
    sig = sigma_ext if sigma_ext is not None else freq.get("sigma_ext")
    if sig is None:
        sig = geo
    elif not (is_whole(sig) and sig >= 1):
        # 2.9 was once reported in the warning below and written as 2
        raise ValueError(f"the external symmetry number must be a whole number >= 1, got {sig!r}")
    if sig != geo:
        say(f"external symmetry number {sig} used; the geometry alone suggests {geo}")
    sp = {"label": label, "symbols": list(sym), "coords": xyz.round(6).tolist(),
          "frequencies": [cm2(f) for f in freqs], "multiplicity": int(mult),
          "sigma_ext": int(sig),
          "energy_hartree": None if e_el is None else float(e_el),
          "scale": scale or {}, "rotors": rot}
    check_reload(sp, [r["frequency"] for r in rot if "frequency" in r])
    return sp


def check_reload(sp: dict, removed) -> None:
    """Read the species back as a file would give it and compare the frequencies its
    rotors remove with ``removed`` (the frequencies of the modes assigned to them, as
    written).  Raises ValueError if they differ: the species would not compute what
    the assignment says.  With one rounding rule (checks.cm2) for the list, the rotors
    and the groups of the assignment they cannot differ; this is the check that they
    do not."""
    import json

    from .species import Species
    try:
        # (a species without an electronic energy is written with null and reads back
        # as having none)
        back = Species.from_dict(json.loads(json.dumps(
            {k: v for k, v in sp.items() if not (k == "energy_hartree" and v is None)})))
        got = sorted(back.frequencies[k] for k in back._assign() if k is not None)
    except (ValueError, TypeError, KeyError) as e:
        raise ValueError(f"the species built cannot be read back ({e})") from None
    if got != sorted(float(f) for f in removed):
        raise ValueError(
            f"the species built, read back, replaces the modes at {got} cm-1, but the modes "
            f"assigned to its rotors are at {sorted(float(f) for f in removed)} cm-1; it is not "
            "written")
