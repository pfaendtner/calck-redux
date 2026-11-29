"""Command-line interface.

    hr1d fit      scan.csv                       Fourier coefficients + checks
    hr1d rotor    scan.csv -I 14.1 -T 298.15     q, S, Cv, E of one rotor
    hr1d inertia  mol.xyz --axis 2 3             I(2,1), I(2,2), I(2,3)
    hr1d species  species.json -T 300 600 1000   RRHO vs 1-DHR-corrected thermo

scan.csv has two columns: angle (degrees from the starting structure) and
energy relative to the first point (kcal/mol unless --unit is given).
"""
from __future__ import annotations

import argparse
import json
import sys

import numpy as np

from .constants import HARTREE_KCAL
from .fourier import fit_fourier
from .inertia import find_rotors, find_top, reduced_moment
from .solver import solve_levels
from .species import Species
from .thermo import harmonic_oscillator, hindered_rotor


def read_scan(path, unit="kcal/mol"):
    data = np.loadtxt(path, delimiter=",", comments="#", ndmin=2)
    theta, e = data[:, 0], data[:, 1]
    e = e - e[0]
    if unit == "hartree":
        e, unit = e * HARTREE_KCAL, "kcal/mol"
    return theta - theta[0], e, unit


def read_xyz(path):
    lines = open(path).read().splitlines()
    n = int(lines[0])
    sym, xyz = [], []
    for ln in lines[2:2 + n]:
        p = ln.split()
        sym.append(p[0].capitalize())
        xyz.append([float(v) for v in p[1:4]])
    return sym, np.array(xyz)


def _fit(args):
    theta, e, unit = read_scan(args.scan, args.unit)
    pot = fit_fourier(theta, e, args.pairs, unit)
    return theta, e, pot


def cmd_fit(args):
    theta, e, pot = _fit(args)
    resid = pot(np.radians(theta)) - e
    out = {"unit": pot.unit, "a": pot.a.tolist(), "b": pot.b.tolist(),
           "rms_residual": float(np.sqrt(np.mean(resid ** 2))), **pot.checks()}
    print(json.dumps(out, indent=1))


def cmd_rotor(args):
    _, _, pot = _fit(args)
    lev = solve_levels(pot, args.inertia, n_grid=args.grid)
    print(f"# I = {args.inertia} amu A^2, sigma = {args.sigma}, "
          f"barrier = {pot.checks()['barrier_max']:.3f} {pot.unit}")
    hdr = f"{'T/K':>8} {'q_hr':>10} {'S':>8} {'Cv':>8} {'E':>8}"
    if args.frequency:
        hdr += f" | {'q_ho':>10} {'S_ho':>8} {'Cv_ho':>8} {'E_ho':>8}"
    print(hdr + "    (S, Cv: cal/mol/K; E: kcal/mol incl. ZPE)")
    for T in args.T:
        t = hindered_rotor(lev, T, args.sigma)
        row = f"{T:8.2f} {t.q:10.4f} {t.S:8.3f} {t.Cv:8.3f} {t.E:8.3f}"
        if args.frequency:
            h = harmonic_oscillator(args.frequency, T)
            row += f" | {h.q:10.4f} {h.S:8.3f} {h.Cv:8.3f} {h.E:8.3f}"
        print(row)


def cmd_inertia(args):
    sym, xyz = read_xyz(args.xyz)
    if args.axis is None:
        print("candidate rotors (1-based atom pairs):",
              [(i + 1, j + 1) for i, j in find_rotors(sym, xyz)])
        return
    i, j = args.axis[0] - 1, args.axis[1] - 1
    top = [t - 1 for t in args.top] if args.top else find_top((sym, xyz), j, i)
    print("top atoms (1-based):", [t + 1 for t in top])
    for n in (1, 2, 3):
        print(f"I(2,{n}) = {reduced_moment(sym, xyz, (i, j), top, n):.4f} amu A^2")


def cmd_species(args):
    sp = Species.from_json(args.json)
    print(f"# {sp.label}: {len(sp.rotors)} rotor(s); S, Cp in cal/mol/K; H in kcal/mol")
    for r in sp.rotors:
        print(f"#   rotor {r.label or r.axis}: I = {r.inertia:.3f} amu A^2, sigma = {r.sigma}, "
              f"replaces {r.frequency} cm^-1")
    print(f"{'T/K':>8} {'S_rrho':>9} {'S_1dhr':>9} {'Cp_rrho':>9} {'Cp_1dhr':>9} "
          f"{'H_rrho':>9} {'H_1dhr':>9}")
    for T in args.T:
        a, b = sp.thermo(T, hindered=False), sp.thermo(T, hindered=True)
        print(f"{T:8.2f} {a['S']:9.3f} {b['S']:9.3f} {a['Cp']:9.3f} {b['Cp']:9.3f} "
              f"{a['H']:9.3f} {b['H']:9.3f}")


def main(argv=None):
    p = argparse.ArgumentParser(prog="hr1d", description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)

    def scan_args(s):
        s.add_argument("scan")
        s.add_argument("--pairs", type=int, help="number of (a_k, b_k) pairs")
        s.add_argument("--unit", default="kcal/mol",
                       choices=["kcal/mol", "kJ/mol", "cm-1", "hartree"])

    s = sub.add_parser("fit"); scan_args(s); s.set_defaults(fn=cmd_fit)
    s = sub.add_parser("rotor"); scan_args(s)
    s.add_argument("-I", "--inertia", type=float, required=True)
    s.add_argument("-s", "--sigma", type=int, default=1)
    s.add_argument("-T", type=float, nargs="+", default=[298.15])
    s.add_argument("--frequency", type=float, help="HO frequency to compare (cm^-1)")
    s.add_argument("--grid", type=int, default=1001)
    s.set_defaults(fn=cmd_rotor)
    s = sub.add_parser("inertia")
    s.add_argument("xyz"); s.add_argument("--axis", type=int, nargs=2)
    s.add_argument("--top", type=int, nargs="+")
    s.set_defaults(fn=cmd_inertia)
    s = sub.add_parser("species")
    s.add_argument("json")
    s.add_argument("-T", type=float, nargs="+", default=[298.15, 500, 1000])
    s.set_defaults(fn=cmd_species)
    args = p.parse_args(argv)
    args.fn(args)


if __name__ == "__main__":
    sys.exit(main())
