"""Read Gaussian (03/09/16) log files and write Gaussian input files.

What is read
  parse_log(path)   optimisation + frequency job: final geometry, energy,
                    charge, multiplicity, frequencies, normal modes,
                    rotational symmetry number
  parse_scan(path)  relaxed scan (Opt=ModRedundant with an "S" line):
                    energy and geometry at every converged scan point

What is written
  optfreq_input(...) and scan_input(...) return the text of .gjf files.

Nothing here runs Gaussian.  The normal modes are those printed in the log
(two decimals by default, five with Freq=HPModes); either is enough for
matching rotors to modes.
"""
from __future__ import annotations

import re
from pathlib import Path

import numpy as np

from .inertia import dihedral

ELEMENTS = ("X H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu "
            "Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe").split()
_FLOAT = r"[-+]?\d+\.\d+(?:[DEde][-+]?\d+)?"


def _f(s: str) -> float:
    return float(s.replace("D", "E").replace("d", "e"))


#: Gaussian's own last line of a job step, e.g. " Normal termination of Gaussian 16 at
#: Mon Dec  1 12:00:00 2026."  The words alone, somewhere in a line, are not one.
_NORMAL_END = re.compile(r"^\s*Normal termination of Gaussian\s+\d\d\b")
_ERROR_END = re.compile(r"^\s*Error termination\b")


def _terminations(lines):
    """(line numbers of normal termination lines, whether an error termination is there)."""
    return ([n for n, ln in enumerate(lines) if _NORMAL_END.match(ln)],
            any(_ERROR_END.match(ln) for ln in lines))


def _orientations(lines, path="log"):
    """All (line number, kind, symbols, coords) geometry blocks, and whether the file
    ends inside one.

    Every block is read to its closing line and must be whole: rows numbered 1, 2, ...
    without a gap, three finite coordinates in each, and the same atoms in the same
    order as in the first block of the file.  A block that is not is an error (the
    file is damaged); a block cut off by the end of the file is left out and reported
    (the job was still running, or was killed)."""
    out, cut = [], False
    for n, ln in enumerate(lines):
        t = ln.strip()
        if t not in ("Standard orientation:", "Input orientation:", "Z-Matrix orientation:"):
            continue
        sym, xyz, closed = [], [], False
        for row in lines[n + 5:]:
            if row.strip().startswith("-----"):
                closed = True
                break
            p = row.split()
            try:
                ok = len(p) == 6 and int(p[0]) == len(sym) + 1 and 0 <= int(p[1]) < len(ELEMENTS)
                vals = [float(v) for v in p[3:6]] if ok else []
            except ValueError:
                ok = False
            if not ok or not np.all(np.isfinite(vals)):
                raise ValueError(
                    f"{path}: the geometry printed at line {n + 1} is damaged (row {len(sym) + 1}: "
                    f"{row.strip()!r}); the file is not used")
            sym.append(ELEMENTS[int(p[1])])
            xyz.append(vals)
        if not closed:
            cut = True
            continue
        if not sym:
            raise ValueError(f"{path}: the geometry printed at line {n + 1} holds no atoms")
        if out and sym != out[0][2]:
            raise ValueError(
                f"{path}: the geometry printed at line {n + 1} does not hold the atoms of the "
                f"first geometry of the file, in the same order ({len(sym)} atoms against "
                f"{len(out[0][2])}, or other elements); the file is not used")
        out.append((n, t.split()[0], sym, np.array(xyz)))
    return out, cut


def route_tokens(route: str) -> list:
    """The keywords of a route line: separated by blanks or commas, with whatever
    stands in parentheses kept whole (6-31G(d,p), Opt=(CalcFC,TS), CCSD(T))."""
    toks, cur, depth = [], "", 0
    for ch in route + " ":
        if ch == "(":
            depth += 1
        elif ch == ")":
            depth = max(0, depth - 1)
        if depth == 0 and (ch.isspace() or ch == ","):
            if cur:
                toks.append(cur)
            cur = ""
        else:
            cur += ch
    return toks


def route_level(route: str):
    """(method, basis) in lower case from a Gaussian route line, or None if no
    method/basis token can be read.  Parentheses are kept, so 6-31G(d,p) stays whole."""
    for tok in route_tokens(route):
        tok = tok.lstrip("#")
        parts = tok.split("/")
        if len(parts) >= 2 and parts[0] and parts[1] and "=" not in parts[0] and "(" not in parts[0]:
            return parts[0].lower(), parts[1].lower()
    return None


#: Methods whose final energy is neither the "SCF Done" value nor the MP2 value: the
#: reader does not know their energy lines and refuses the file rather than return
#: the SCF or MP2 energy that such a job also prints.
_NOT_READ = re.compile(r"^(r|u|ro)?(mp[3-5]|ci[sd]|cc[sd]|qci|bd(\(|$)|cas|cbs-|g[1-4]|w1|eom|sac-ci|"
                       r"b2plyp|mpw2plyp|dsd|pbe0dh|pbeqidh|oniom|td(\(|=|$))")

#: Methods whose energy is the "SCF Done" value: Hartree-Fock and the density
#: functionals named here (Gaussian keywords, lower case; an R, U or RO in front and
#: an LC- prefix are allowed).  The list is closed on purpose: a method that is not
#: on it is not taken to be an SCF method, because a double hybrid or a correlated
#: method prints an SCF energy as well.
_EXCHANGE = "s xa b pw91 mpw g96 pbe o tpss revtpss brx pkzb wpbeh pbeh".split()
_CORRELATION = "vwn vwn5 lyp pl p86 pw91 b95 pbe tpss revtpss kcis brc pkzb vp86 v5lyp".split()
SCF_METHODS = frozenset(
    "hf lsda svwn svwn5 b3lyp b3p86 b3pw91 b1b95 b1lyp mpw1pw91 mpw1lyp mpw1pbe mpw3pbe b98 b971 "
    "b972 pbe1pbe hseh1pbe hse1pbe hse2pbe pbeh1pbe o3lyp x3lyp bhandh bhandhlyp tpssh thcthhyb apf "
    "apfd b97d b97d3 hcth hcth93 hcth147 hcth407 thcth vsxc m05 m052x m06 m06hf m062x m06l m08hx "
    "m11 m11l mn12l mn12sx mn15 mn15l n12 n12sx sogga11 sogga11x pw6b95 pw6b95d3 bmk wb97 wb97x "
    "wb97xd cam-b3lyp lc-wpbe lc-whpbe lc-wpbeh".split()) | frozenset(
    x + c for x in _EXCHANGE for c in _CORRELATION)

_MP2 = re.compile(r"(r|u|ro)?mp2(\(.*\)|=\S+)?")      # MP2, UMP2, MP2(Full), MP2=Full, MP2=(FC,Direct)
#: Printed energies of other kinds than SCF and MP2.  A file that holds one is not a
#: plain SCF or MP2 job, whatever its route says.
_OTHER_ENERGY = re.compile(
    r"EUMP[3-5]\s*=|UMP4\(\w+\)\s*=|E\(CORR\)\s*=|E\(CI\w*\)\s*=|CCSD\(T\)\s*=|QCISD\(T\)\s*=|"
    r"E\([A-Za-z0-9]*PLYP[A-Za-z0-9]*\)\s*=|E\(CBS-|ONIOM: extrapolated energy|E\(TD-HF/TD-DFT\)")


def _scf_method(m: str) -> bool:
    for name in (m, re.sub(r"^(ro|r|u)", "", m)):
        if name in SCF_METHODS or (name.startswith("lc-") and name[3:] in SCF_METHODS):
            return True
    return False


def energy_kind(route: str, lines=()) -> str:
    """Which printed energy is the energy of the job: "scf" (HF and the density
    functionals of SCF_METHODS: the "SCF Done" line) or "mp2" (the EUMP2 value).

    Decided from the route, read keyword by keyword (blanks and commas separate).
    Nothing is assumed: a route that names another correlated or composite method, a
    method that is not recognised, no method at all, or both an SCF method and MP2, is
    refused; so is a file that prints an energy of another kind than its route names
    (MP2 or other correlated energies in an SCF job, other correlated energies in an
    MP2 job)."""
    kinds, unknown = set(), []
    for tok in route_tokens(route):
        t = tok.lstrip("#").lower()
        m = t.split("/")[0]
        if not m:
            continue
        if _NOT_READ.match(m):
            raise ValueError(
                f"the energy of a {m.upper()} calculation is not read by hr1d (only SCF and MP2 "
                "energies are): the electronic energy would be taken from the wrong line")
        if _MP2.fullmatch(m):
            kinds.add("mp2")
        elif _scf_method(m):
            kinds.add("scf")
        elif "/" in t and "=" not in m and "(" not in m:
            unknown.append(m)                      # a method/basis keyword of a method not known
    if unknown:
        raise ValueError(
            f"the route names the method {', '.join(u.upper() for u in unknown)}, which hr1d does "
            "not recognise: which printed energy is the energy of the job cannot be told, and "
            "none is taken (recognised: HF, MP2 and the density functionals listed in "
            "hr1d.gaussian.SCF_METHODS)")
    if len(kinds) != 1:
        raise ValueError(
            ("the route names both an SCF method and MP2" if kinds else
             "no method is named in the route" + ("" if route.strip() else " (no route line was found)"))
            + ": which printed energy is the energy of the job cannot be told, and none is taken")
    (kind,) = kinds
    for n, ln in enumerate(lines):
        if _OTHER_ENERGY.search(ln) or (kind == "scf" and "EUMP2 =" in ln):
            raise ValueError(
                f"the route names {'an SCF' if kind == 'scf' else 'an MP2'} calculation, but the "
                f"file prints an energy of another kind (line {n + 1}: {ln.strip()[:60]!r}): which "
                "energy belongs to the job cannot be told")
    return kind


def _energies(lines, kind="scf"):
    """(line number, energy in hartree) for every energy of the job's kind."""
    out = []
    for n, ln in enumerate(lines):
        try:
            if kind == "scf" and "SCF Done:" in ln:
                out.append((n, float(ln.split("=")[1].split()[0])))
            elif kind == "mp2" and "EUMP2 =" in ln:
                out.append((n, _f(ln.split("EUMP2 =")[1].split()[0])))
        except (IndexError, ValueError):
            raise ValueError(f"line {n + 1}: the energy cannot be read ({ln.strip()!r})") from None
        if out and out[-1][0] == n and not np.isfinite(out[-1][1]):
            raise ValueError(f"line {n + 1}: the energy is not a finite number ({ln.strip()!r})")
    return out


def _header(lines) -> dict:
    """Charge and multiplicity are None if the file does not state them: they are
    not assumed."""
    d = {"charge": None, "mult": None, "route": "", "sigma_ext": None, "version": ""}
    for n, ln in enumerate(lines):
        m = re.search(r"Charge\s*=\s*(-?\d+)\s+Multiplicity\s*=\s*(\d+)", ln)
        if m and "charge_set" not in d:
            d["charge"], d["mult"], d["charge_set"] = int(m.group(1)), int(m.group(2)), True
        if ln.startswith(" #") and not d["route"]:
            r = ln[1:].rstrip("\n")
            for more in lines[n + 1:n + 6]:
                if more.strip().startswith("-----"):
                    break
                r += more[1:].rstrip("\n")
            d["route"] = r.strip()
        m = re.search(r"Rotational symmetry number\s*(\S*)", ln)
        if m:
            # the whole printed value, as Gaussian writes it ("  2."); the digits in
            # front of a decimal point were once taken for it (2.9 read as 2)
            tok = m.group(1)[:-1] if m.group(1).endswith(".") else m.group(1)
            if not (re.fullmatch(r"\d+", tok) and int(tok) >= 1):
                raise ValueError(f"line {n + 1}: the rotational symmetry number printed is not a "
                                 f"whole number >= 1 ({m.group(1)!r})")
            d["sigma_ext"] = int(tok)
        if not d["version"]:
            m = re.search(r"Gaussian (\d\d),\s+Revision\s+(\S+?),", ln)
            if m:
                d["version"] = f"Gaussian {m.group(1)} {m.group(2)}"
    d.pop("charge_set", None)
    return d


def _frequencies(lines, natom):
    """Frequencies and Cartesian normal modes from the last frequency section."""
    starts = [n for n, ln in enumerate(lines) if "Harmonic frequencies (cm**-1)" in ln]
    if not starts:
        return None, None, None
    sec = lines[starts[-1]:]
    freqs, modes = [], []
    hp = any("Frequencies ---" in ln for ln in sec)
    n = 0
    while n < len(sec):
        ln = sec[n]
        if hp and "Frequencies ---" in ln:
            vals = [float(v) for v in ln.split("---")[1].split()]
            k = n + 1
            while k < len(sec) and "Coord Atom Element" not in sec[k]:
                k += 1
            block = np.array([[float(v) for v in sec[k + 1 + r].split()[3:3 + len(vals)]]
                              for r in range(3 * natom)])
            freqs += vals
            modes += list(block.T)
            n = k + 3 * natom
        elif not hp and "Frequencies --" in ln:
            vals = [float(v) for v in ln.split("--")[1].split()]
            k = n + 1
            while k < len(sec) and not sec[k].split()[:2] == ["Atom", "AN"]:
                k += 1
            rows = np.array([[float(v) for v in sec[k + 1 + r].split()[2:2 + 3 * len(vals)]]
                             for r in range(natom)])
            freqs += vals
            modes += [rows[:, 3 * c:3 * c + 3].ravel() for c in range(len(vals))]
            n = k + natom
        elif "Thermochemistry" in ln:
            break
        n += 1
    return starts[-1], np.array(freqs), np.array(modes)


def parse_log(path) -> dict:
    """Parse an Opt+Freq, Freq or single-point log.  Coordinates are those the
    normal modes refer to (the last geometry printed before the frequencies).

    The energy.  A log may hold several jobs one after the other (an optimisation and
    then the frequencies; linked jobs), each closed by a termination line.  The energy
    returned is that of one job: the one that printed the frequencies or, in a file
    without frequencies, the last one that printed a geometry or an energy.  Within
    that job it is the energy of the job's kind (SCF, or MP2) printed after the last
    geometry (and before the frequencies).  Exactly one such energy must be there:

      none   energy_hartree is None.  The energies of earlier jobs and of earlier
             steps of an optimisation belong to other structures or other jobs and are
             not taken in its place.  (An optimisation alone prints its final geometry
             once more after the last energy, so it has none; use the frequency job or
             a single point.)
      two    refused (ValueError), also when the values are equal: which of them is
             the energy of the structure cannot be told from the file.

    energy_ended_normally says whether that job closed with a normal termination
    line of its own; a termination line of an earlier job does not count."""
    lines = Path(path).read_text(errors="replace").splitlines()
    try:
        d = _header(lines)
    except ValueError as e:
        raise ValueError(f"{path}: {e}") from None
    geos, cut = _orientations(lines, path)
    if not geos:
        raise ValueError(f"{path}: no geometry found; is this a Gaussian log file?")
    natom = len(geos[-1][2])
    try:
        fline, freqs, modes = _frequencies(lines, natom)
    except (IndexError, ValueError):
        raise ValueError(f"{path}: the frequency section cannot be read (it is cut off or "
                         "damaged); the file is not used") from None
    before = [g for g in geos if fline is None or g[0] < fline]
    std = [g for g in before if g[1] == "Standard"]
    gline, _, sym, xyz = (std or before or geos)[-1]
    try:
        kind = energy_kind(d["route"], lines)
        en = _energies(lines, kind)
    except ValueError as e:
        raise ValueError(f"{path}: {e}") from None
    ends, error = _terminations(lines)
    stops = sorted(set(ends) | {n for n, ln in enumerate(lines) if _ERROR_END.match(ln)})
    # the job the energy is taken from: lines (start, stop], closed by line ``stop``
    anchor = fline if fline is not None else max([g[0] for g in geos] + [n for n, _ in en])
    start = max((n for n in stops if n < anchor), default=-1)
    stop = min((n for n in stops if n > anchor), default=None)
    limit = fline if fline is not None else (len(lines) if stop is None else stop)
    last_geo = max((g[0] for g in geos if start < g[0] < limit), default=start)
    found = [(n, e) for n, e in en if last_geo < n < limit]
    if len(found) > 1:
        raise ValueError(
            f"{path}: {len(found)} energies are printed for the final geometry (lines "
            f"{', '.join(str(n + 1) for n, _ in found)}): which of them is the energy of the "
            "structure cannot be told; the file is not used")
    closed = stop is not None and stop in ends and not cut
    d.update({"symbols": sym, "coords": xyz,
              "energy_hartree": found[0][1] if found else None, "energy_kind": kind,
              "energy_ended_normally": bool(found and closed),
              "frequencies": freqs, "modes": modes,
              "normal_termination": len(ends),
              "error_termination": error,
              # the job that printed the frequencies ran to its end
              "frequencies_ended_normally": bool(fline is not None and closed and not error),
              "truncated": cut,
              "path": str(path)})
    if freqs is None:
        d["frequencies"] = np.array([])
    return d


#: Largest difference (degrees) between the measured dihedral of a scan point and
#: the angle requested for it that is still taken as "on the grid".  Gaussian holds
#: the scanned dihedral fixed, and the dihedral recomputed from the printed geometry
#: differs from the requested angle by a small amount: in the four stored scans by
#: at most 0.00013039 to 0.00025253 degrees.  The six decimals of the printed
#: coordinates are a likely contribution; that they are the whole cause has not been
#: shown.  0.05 degrees is about 200 times the largest deviation seen and 200 times
#: smaller than the finest step in ordinary use (10 degrees), so that neither a
#: deviation of this size nor a point at a wrong grid angle is misjudged.  Scans
#: finer than those stored have not been tested against this limit.
SCAN_ANGLE_TOL_DEG = 0.05
#: A scan step must be at least this many times the angle tolerance (1 degree for
#: the default), so that a point cannot be within the tolerance of two grid angles.
MIN_STEP_FACTOR = 20


def parse_scan(path) -> dict:
    """Parse a relaxed dihedral scan.  Returns the dihedral (1-based a, b, c, d),
    theta_deg, energy_hartree and coords at every converged point.

    theta_deg is *generated*: 0 at the first point, then steps of the requested
    increment.  The dihedral *measured* in each printed geometry is in
    dihedral_deg, and max_angle_deviation_deg is the largest difference between
    the measured displacement from the first point and the generated angle
    (modulo 360).  Whether the scan can be used is decided by scan_problems().

    Every stationary point must have a geometry and an energy of its own, printed
    after the previous stationary point, and the energy must be the one evaluated at
    that geometry: exactly one energy of the job's kind (SCF, or MP2 for an MP2 scan)
    is printed between the last geometry of the point and its "Stationary point
    found" line.  An energy printed before the last geometry belongs to an earlier
    step of the optimisation and is never taken in its place.  Every geometry in the
    file must be whole (see _orientations).  Otherwise the file is refused.

    step_deg is 360/n when the printed increment is 360/n rounded to the four
    decimals Gaussian prints (51.4286 for seven steps); the printed value is kept in
    step_printed."""
    lines = Path(path).read_text(errors="replace").splitlines()
    d = _header(lines)
    scan = None
    for ln in lines:
        m = re.match(r"\s*D\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s+S\s+(\d+)\s+(%s|-?\d+)" % _FLOAT, ln)
        if m:
            scan = ([int(m.group(k)) for k in range(1, 5)], int(m.group(5)), _f(m.group(6)))
            break
    if scan is None:
        raise ValueError(f"{path}: no 'D a b c d S n step' scan line found; "
                         "is this an Opt=ModRedundant scan?")
    atoms, nsteps, printed = scan
    step = printed
    if nsteps >= 1 and abs(nsteps * abs(printed) - 360.0) <= nsteps * 5e-5 + 1e-9:
        step = float(np.copysign(360.0 / nsteps, printed))      # 30.0000 -> 30, 51.4286 -> 360/7
    geos, cut = _orientations(lines, path)
    try:
        kind = energy_kind(d["route"], lines)
        en = _energies(lines, kind)
    except ValueError as e:
        raise ValueError(f"{path}: {e}") from None
    if geos and not (len(set(atoms)) == 4 and all(1 <= a <= len(geos[0][2]) for a in atoms)):
        raise ValueError(f"{path}: the scanned dihedral {atoms} does not name four different "
                         "atoms of the molecule")
    pts, failed, last = [], 0, -1
    for n, ln in enumerate(lines):
        if "-- Stationary point found" in ln:
            g = [x for x in geos if last < x[0] < n]
            if not g:
                raise ValueError(
                    f"{path}: stationary point {len(pts) + 1} has no geometry of its own (none is "
                    "printed since the previous point); the file is damaged")
            e = [x for x in en if g[-1][0] < x[0] < n]
            if len(e) != 1:
                raise ValueError(
                    f"{path}: stationary point {len(pts) + 1}: {len(e) or 'no'} {kind.upper()} "
                    f"energ{'y' if len(e) == 1 else 'ies'} printed between its final geometry (line "
                    f"{g[-1][0] + 1}) and the end of its optimisation (line {n + 1}); exactly one "
                    "energy, evaluated at that geometry, is expected. An energy of an earlier "
                    "step is not taken in its place; the file is not used")
            pts.append((e[0][1], g[-1][3], g[-1][2]))
            last = n
        elif "Optimization stopped" in ln or "-- Number of steps exceeded" in ln:
            failed += 1
    if not pts:
        raise ValueError(f"{path}: no converged scan point found")
    ang = [dihedral(p[1], *[a - 1 for a in atoms]) for p in pts]
    terminations, error = _terminations(lines)
    d.update({"dihedral": atoms, "step_deg": step, "step_printed": printed,
              "n_steps_requested": nsteps, "energy_kind": kind, "truncated": cut,
              "theta_deg": [k * step for k in range(len(pts))],
              "dihedral_deg": ang,
              "energy_hartree": [p[0] for p in pts], "coords": [p[1] for p in pts],
              "symbols": pts[0][2], "n_failed": failed,
              "complete": len(pts) == nsteps + 1,
              "normal_termination": len(terminations),
              "error_termination": error,
              "ended_normally": bool(terminations) and terminations[-1] > last,
              "path": str(path)})
    # the measured dihedral must follow the requested steps (NaN where the dihedral
    # is not defined: scan_problems() then refuses the scan)
    dev = [((a - ang[0] - k * step + 180) % 360) - 180 for k, a in enumerate(ang)]
    d["max_angle_deviation_deg"] = float(np.abs(dev).max()) if np.all(np.isfinite(dev)) else float("nan")
    return d


def scan_problems(s: dict, tol: float = SCAN_ANGLE_TOL_DEG) -> tuple[list[str], list[str]]:
    """Why a parsed scan cannot be used: (contradictions, unfinished).

    unfinished     : the job did not get to its end (points missing, an optimisation
                     that failed, an error termination, no normal termination after
                     the last point).  The scan is missing evidence.
    contradictions : the file is not the scan its request line describes: more points
                     than requested, a request that is not one full turn, or
                     geometries whose measured dihedral is not on the requested grid
                     (to within ``tol`` degrees, modulo 360, in the direction of the
                     step).  Such a file must not be used at all.

    The count of points and the angle labels alone say nothing about either: the
    labels are generated from the request.  Fails closed: a value that is not a
    finite number is a contradiction."""
    name = Path(str(s.get("path", "scan"))).name
    bad, unfinished = [], []
    n, step, npts = s.get("n_steps_requested"), s.get("step_deg"), len(s.get("theta_deg") or [])
    if not (isinstance(n, int) and n >= 1 and isinstance(step, float) and np.isfinite(step) and step != 0):
        return [f"{name}: the scan request (count {n!r}, step {step!r}) is not usable"], []
    if not abs(n * abs(step) - 360.0) <= 1e-6:
        bad.append(f"{name}: {n} steps of {step:.6g} deg are not one full turn")
    if not abs(step) >= MIN_STEP_FACTOR * tol:
        bad.append(f"{name}: a step of {step:.6g} deg is too small to be told from a neighbouring "
                   f"grid point with an angle tolerance of {tol:g} deg (smallest step used: "
                   f"{MIN_STEP_FACTOR * tol:g})")
    if npts > n + 1:
        bad.append(f"{name}: {npts} stationary points for a request of {n + 1}")
    dev = s.get("max_angle_deviation_deg")
    ang = np.asarray(s.get("dihedral_deg") or [], float)
    if len(ang) != npts or npts == 0 or not np.all(np.isfinite(ang)) or dev is None or not np.isfinite(dev):
        k = next((i + 1 for i, a in enumerate(ang) if not np.isfinite(a)), None)
        bad.append(f"{name}: the dihedral could not be measured at every point"
                   + (f": it is not defined at point {k} (two of its atoms coincide, or an outer "
                      "atom lies on the axis)" if k else ""))
    elif not dev <= tol:
        k = int(np.argmax(np.abs([((a - ang[0] - i * step + 180) % 360) - 180 for i, a in enumerate(ang)])))
        bad.append(f"{name}: the measured dihedral is not on the requested grid: point {k + 1} is "
                   f"{((ang[k] - ang[0]) % 360):.6f} deg from the first, {(k * step) % 360:.6f} deg was "
                   f"requested (largest deviation {dev:.6f} deg, limit {tol:g})")
    if npts < n + 1:
        unfinished.append(f"{name}: {npts} of {n + 1} scan points converged")
    if s.get("n_failed"):
        unfinished.append(f"{name}: {s['n_failed']} optimisation(s) did not converge")
    if s.get("error_termination"):
        unfinished.append(f"{name}: the job ended with an error termination")
    if s.get("truncated"):
        unfinished.append(f"{name}: the file ends inside a geometry")
    if not s.get("ended_normally"):
        unfinished.append(f"{name}: no normal termination after the last scan point")
    return bad, unfinished


# ---------------------------------------------------------------- input files
def _link0(chk, nproc, mem, oldchk=None):
    s = f"%nprocshared={nproc}\n%mem={mem}\n"
    if oldchk:
        s += f"%oldchk={oldchk}\n"
    return s + f"%chk={chk}\n"


def optfreq_input(name, symbols, coords, charge=0, mult=1, method="B3LYP", basis="CBSB7",
                  nproc=8, mem="8GB", ts=False, extra="", title=None) -> str:
    """Optimisation followed by frequencies.  ``ts=True`` asks for a
    first-order saddle point with a Hessian computed at the start."""
    opt = "Opt=(TS,CalcFC,NoEigenTest)" if ts else "Opt"
    xyz = "\n".join(f"{s:<2s} {x:14.8f} {y:14.8f} {z:14.8f}" for s, (x, y, z) in zip(symbols, coords))
    return (_link0(f"{name}_optfreq.chk", nproc, mem)
            + f"#P {method}/{basis} {opt} Freq {extra}".rstrip() + "\n\n"
            + f"{title or name} optimisation and frequencies (written by hr1d)\n\n"
            + f"{charge} {mult}\n{xyz}\n\n")


def scan_input(name, tag, dihedral_atoms, charge=0, mult=1, method="B3LYP", basis="CBSB7",
               step=30.0, nproc=8, mem="8GB", frozen=(), extra="", title=None) -> str:
    """Relaxed scan of one dihedral (1-based a, b, c, d) over 360 degrees,
    starting from the geometry and orbitals in <name>_optfreq.chk.

    ``frozen`` lists extra coordinates to hold fixed, e.g. "B 3 4 F" for the
    forming bond of a transition state (the paper's "frozen TS" scan).
    """
    n = int(round(360.0 / step))
    a, b, c, d = dihedral_atoms
    # four decimals where they say the step exactly (30.0000), else all digits: a step
    # of 360/7 written as 51.4286 would end at 360.0002 degrees
    inc = f"{step:.4f}" if float(f"{step:.4f}") == float(step) else f"{step:.10f}"
    mod = f"D {a} {b} {c} {d} S {n} {inc}\n" + "".join(f"{x}\n" for x in frozen)
    return (_link0(f"{name}_{tag}.chk", nproc, mem, oldchk=f"{name}_optfreq.chk")
            + f"#P {method}/{basis} Opt=ModRedundant Geom=Check Guess=Read {extra}".rstrip() + "\n\n"
            + f"{title or name} relaxed scan of dihedral {a}-{b}-{c}-{d} (written by hr1d)\n\n"
            + f"{charge} {mult}\n\n{mod}\n")
