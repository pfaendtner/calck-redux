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


def _orientations(lines):
    """All (line number, kind, symbols, coords) geometry blocks."""
    out = []
    for n, ln in enumerate(lines):
        t = ln.strip()
        if t in ("Standard orientation:", "Input orientation:", "Z-Matrix orientation:"):
            sym, xyz = [], []
            for row in lines[n + 5:]:
                p = row.split()
                if len(p) != 6 or not p[0].isdigit():
                    break
                sym.append(ELEMENTS[int(p[1])])
                xyz.append([float(v) for v in p[3:6]])
            if sym:
                out.append((n, t.split()[0], sym, np.array(xyz)))
    return out


def _energies(lines):
    """(line number, energy in hartree) for every SCF/MP2 energy printed."""
    out = []
    for n, ln in enumerate(lines):
        if "SCF Done:" in ln:
            out.append((n, float(ln.split("=")[1].split()[0])))
        elif "EUMP2 =" in ln:
            out.append((n, _f(ln.split("EUMP2 =")[1].split()[0])))
    return out


def _header(lines) -> dict:
    d = {"charge": 0, "mult": 1, "route": "", "sigma_ext": None, "version": ""}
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
        m = re.search(r"Rotational symmetry number\s+(\d+)", ln)
        if m:
            d["sigma_ext"] = int(m.group(1))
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
    """Parse an Opt+Freq (or Freq) log.  Coordinates are those the normal
    modes refer to (the last geometry printed before the frequencies)."""
    lines = Path(path).read_text(errors="replace").splitlines()
    d = _header(lines)
    geos = _orientations(lines)
    if not geos:
        raise ValueError(f"{path}: no geometry found; is this a Gaussian log file?")
    natom = len(geos[-1][2])
    fline, freqs, modes = _frequencies(lines, natom)
    before = [g for g in geos if fline is None or g[0] < fline]
    std = [g for g in before if g[1] == "Standard"]
    _, _, sym, xyz = (std or before or geos)[-1]
    en = [e for n, e in _energies(lines) if fline is None or n < fline]
    d.update({"symbols": sym, "coords": xyz,
              "energy_hartree": en[-1] if en else None,
              "frequencies": freqs, "modes": modes,
              "normal_termination": sum("Normal termination" in ln for ln in lines),
              "error_termination": any("Error termination" in ln for ln in lines),
              "path": str(path)})
    if freqs is None:
        d["frequencies"] = np.array([])
    return d


def parse_scan(path) -> dict:
    """Parse a relaxed dihedral scan.  Returns the dihedral (1-based a, b, c, d),
    theta_deg (0 at the first point, in steps of the requested increment), the
    measured dihedral, energy_hartree and coords at every converged point."""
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
    atoms, nsteps, step = scan
    geos, en = _orientations(lines), _energies(lines)
    pts, failed = [], 0
    for n, ln in enumerate(lines):
        if "-- Stationary point found" in ln:
            g = [x for x in geos if x[0] < n]
            e = [x for x in en if x[0] < n]
            pts.append((e[-1][1], g[-1][3], g[-1][2]))
        elif "Optimization stopped" in ln or "-- Number of steps exceeded" in ln:
            failed += 1
    if not pts:
        raise ValueError(f"{path}: no converged scan point found")
    ang = [dihedral(p[1], *[a - 1 for a in atoms]) for p in pts]
    d.update({"dihedral": atoms, "step_deg": step, "n_steps_requested": nsteps,
              "theta_deg": [k * step for k in range(len(pts))],
              "dihedral_deg": ang,
              "energy_hartree": [p[0] for p in pts], "coords": [p[1] for p in pts],
              "symbols": pts[0][2], "n_failed": failed,
              "complete": len(pts) == nsteps + 1,
              "normal_termination": sum("Normal termination" in ln for ln in lines),
              "path": str(path)})
    # the measured dihedral must follow the requested steps
    dev = [((a - ang[0] - k * step + 180) % 360) - 180 for k, a in enumerate(ang)]
    d["max_angle_deviation_deg"] = float(np.abs(dev).max())
    return d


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
    mod = f"D {a} {b} {c} {d} S {n} {step:.4f}\n" + "".join(f"{x}\n" for x in frozen)
    return (_link0(f"{name}_{tag}.chk", nproc, mem, oldchk=f"{name}_optfreq.chk")
            + f"#P {method}/{basis} Opt=ModRedundant Geom=Check Guess=Read {extra}".rstrip() + "\n\n"
            + f"{title or name} relaxed scan of dihedral {a}-{b}-{c}-{d} (written by hr1d)\n\n"
            + f"{charge} {mult}\n\n{mod}\n")
