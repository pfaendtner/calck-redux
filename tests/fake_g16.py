"""Write files in the layout of Gaussian 16 log files from data computed with
another program.  SYNTHETIC: used only to test hr1d.gaussian; the layout is
reproduced from the documented Gaussian output format, not from a run.

Round 8 of the review: the frequency job of freq_log() now opens the way Gaussian
opens the second job of "Opt Freq" (a "Link1:" line, a route of its own with
Geom=AllCheck, and its own statement of charge and multiplicity), and both jobs
print a "Standard basis:" line.  Before, the second job had neither route nor
state, which no Gaussian log does; the reader now takes both from the job it
reads, as in the retained real logs."""
import numpy as np

from hr1d.gaussian import ELEMENTS


def _orientation(sym, xyz, kind="Standard"):
    bar = " " + "-" * 69
    rows = [f" {k + 1:6d} {ELEMENTS.index(s):10d} {0:11d}     {x:11.6f} {y:11.6f} {z:11.6f}"
            for k, (s, (x, y, z)) in enumerate(zip(sym, xyz))]
    return "\n".join([f"                         {kind} orientation:", bar,
                      " Center     Atomic      Atomic             Coordinates (Angstroms)",
                      " Number     Number       Type             X           Y           Z", bar,
                      *rows, bar])


BASIS = " Standard basis: 6-311G(2d,d,p) (5D, 7F)"


def _head(route, charge, mult):
    return "\n".join([" Entering Gaussian System, Link 0=g16", " ******************************************",
                      " Gaussian 16:  ES64L-G16RevC.02  7-Dec-2021", " " + "-" * 70, f" {route}", " " + "-" * 70,
                      f" Charge =  {charge} Multiplicity = {mult}"])


def freq_log(path, sym, xyz, energy, freqs, modes, charge=0, mult=1, hpmodes=False, sigma=1):
    """modes: (n_modes, 3N) Cartesian displacements."""
    n = len(sym)
    out = [_head("#P B3LYP/CBSB7 Opt Freq" + (" Freq=HPModes" if hpmodes else ""), charge, mult),
           _orientation(sym, xyz, "Input"), _orientation(sym, xyz), BASIS,
           f" SCF Done:  E(UB3LYP) =  {energy:.9f}     A.U. after   12 cycles",
           " Optimization completed.", "    -- Stationary point found.",
           " Normal termination of Gaussian 16 at Mon Dec  1 10:00:00 2026.",
           " Link1:  Proceeding to internal job step number  2.", " " + "-" * 70,
           " #P Geom=AllCheck Guess=TCheck SCRF=Check GenChk B3LYP/CBSB7 Freq", " " + "-" * 70,
           f" Charge =  {charge} Multiplicity = {mult}",
           _orientation(sym, xyz, "Input"), _orientation(sym, xyz), BASIS,
           f" SCF Done:  E(UB3LYP) =  {energy:.9f}     A.U. after    1 cycles",
           " Harmonic frequencies (cm**-1), IR intensities (KM/Mole), Raman scattering",
           " activities (A**4/AMU), depolarization ratios for plane and unpolarized",
           " incident light, reduced masses (AMU), force constants (mDyne/A),",
           " and normal coordinates:"]
    modes = np.asarray(modes)
    if hpmodes:
        for c in range(0, len(freqs), 5):
            k = range(c, min(c + 5, len(freqs)))
            out += ["".join(f"{i + 1:10d}" for i in k).rjust(22 + 10 * len(k)),
                    "".join(f"{'A':>10s}" for _ in k).rjust(22 + 10 * len(k)),
                    "       Frequencies ---" + "".join(f"{freqs[i]:10.4f}" for i in k),
                    "    Reduced masses ---" + "".join(f"{1.0:10.4f}" for _ in k),
                    "   Force constants ---" + "".join(f"{0.1:10.4f}" for _ in k),
                    "    IR Intensities ---" + "".join(f"{1.0:10.4f}" for _ in k),
                    " Coord Atom Element:"]
            for r in range(3 * n):
                out.append(f"{r % 3 + 1:4d}{r // 3 + 1:6d}{ELEMENTS.index(sym[r // 3]):6d}     "
                           + "".join(f"{modes[i][r]:10.5f}" for i in k))
    for c in range(0, len(freqs), 3):
        k = range(c, min(c + 3, len(freqs)))
        out += ["".join(f"{i + 1:23d}" for i in k), "".join(f"{'A':>23s}" for _ in k),
                " Frequencies -- " + "".join(f"{freqs[i]:11.4f}            " for i in k),
                " Red. masses -- " + "".join(f"{1.0:11.4f}            " for _ in k),
                " Frc consts  -- " + "".join(f"{0.1:11.4f}            " for _ in k),
                " IR Inten    -- " + "".join(f"{1.0:11.4f}            " for _ in k),
                "  Atom  AN" + "".join("      X      Y      Z  " for _ in k)]
        for a in range(n):
            out.append(f"{a + 1:6d}{ELEMENTS.index(sym[a]):4d}  "
                       + "  ".join("".join(f"{modes[i][3 * a + x]:7.2f}" for x in range(3)) for i in k))
    out += ["", " -------------------", " - Thermochemistry -", " -------------------",
            " Temperature   298.150 Kelvin.  Pressure   1.00000 Atm.",
            f" Rotational symmetry number {sigma:2d}.",
            " Normal termination of Gaussian 16 at Mon Dec  1 10:05:00 2026."]
    open(path, "w").write("\n".join(out) + "\n")


def scan_log(path, sym, dihedral_atoms, step, coords_list, energies, charge=0, mult=1):
    a, b, c, d = dihedral_atoms
    n = len(coords_list) - 1
    out = [_head("#P B3LYP/CBSB7 Opt=ModRedundant Geom=Check Guess=Read", charge, mult),
           " The following ModRedundant input section has been read:",
           f" D {a:7d} {b:7d} {c:7d} {d:7d} S {n:3d} {step:.4f}"]
    for xyz, e in zip(coords_list, energies):
        for wobble in (1e-4, 0.0):          # an intermediate step, then the converged one
            out += [_orientation(sym, np.asarray(xyz) + wobble, "Input"),
                    f" SCF Done:  E(UB3LYP) =  {e + 100 * wobble:.9f}     A.U. after   10 cycles"]
        out += [" Optimization completed.", "    -- Stationary point found."]
    out.append(" Normal termination of Gaussian 16 at Mon Dec  1 12:00:00 2026.")
    open(path, "w").write("\n".join(out) + "\n")
