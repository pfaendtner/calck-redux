"""Command-line interface.

    hr1d fit      scan.csv                       Fourier coefficients + checks
    hr1d rotor    scan.csv -I 14.1 -T 298.15     q, S, Cv, E of one rotor
    hr1d inertia  mol.xyz --axis 2 3             I(2,1), I(2,2), I(2,3)
    hr1d species  species.json -T 300 600 1000   RRHO vs 1-DHR-corrected thermo
    hr1d reaction reaction.json -T 300 600 1000  dH, dS, dG, K, and TST k_f, k_r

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
    print(f"# {sp.label}: {len(sp.rotors)} rotor(s); S, Cp in cal/mol/K; H, G in kcal/mol; "
          f"standard pressure {sp.pressure / 1e5:g} bar")
    for r in sp.rotors:
        print(f"#   rotor {r.label or r.axis}: I = {r.inertia:.3f} amu A^2, sigma = {r.sigma}, "
              f"replaces {r.frequency} cm^-1")
    if args.absolute:
        print(f"# H and G include the electronic energy, {sp.energy:.3f} kcal/mol")
    else:
        print("# H and G are thermal (incl. ZPE), relative to the bottom of the electronic well")
    e0 = sp.energy if args.absolute else 0.0
    cols = ["S", "Cp", "H", "G"]
    print(f"{'T/K':>8} " + " ".join(f"{c + '_rrho':>10} {c + '_1dhr':>10}" for c in cols))
    for T in args.T:
        a, b = sp.thermo(T, hindered=False), sp.thermo(T, hindered=True)
        row = f"{T:8.2f}"
        for c in cols:
            off = e0 if c in ("H", "G") else 0.0
            row += f" {a[c] + off:10.3f} {b[c] + off:10.3f}"
        print(row)


def cmd_reaction(args):
    from .reaction import Reaction, per_mole
    rx = Reaction.from_json(args.json)
    rx.hindered = not args.rrho
    if args.tunneling:
        rx.tunneling = args.tunneling
    nr, npd = len(rx.reactants), len(rx.products)
    print(f"# {rx.label}")
    print(f"# {' + '.join(s.label or '?' for s in rx.reactants)} -> "
          f"{' + '.join(s.label or '?' for s in rx.products)}")
    print(f"# internal rotors: {'harmonic (RRHO)' if args.rrho else '1-D hindered rotors'}; "
          f"standard pressure {rx.reactants[0].pressure / 1e5:g} bar")
    if args.species:
        print("\n# species: H, G in kcal/mol (incl. electronic energy); S, Cp in cal/mol/K")
        print(f"{'T/K':>8} {'species':<28} {'H':>14} {'S':>9} {'G':>14} {'Cp':>8}")
        for T in args.T:
            for s in rx.reactants + rx.products + ([rx.ts] if rx.ts else []):
                p = rx._props(s, T)
                print(f"{T:8.2f} {(s.label or '?')[:28]:<28} {p['H']:14.3f} {p['S']:9.3f} "
                      f"{p['G']:14.3f} {p['Cp']:8.3f}")
    th0 = rx.thermo(args.T[0])
    print(f"\n# reaction thermochemistry: dH, dG in kcal/mol; dS in cal/mol/K; "
          f"Kp in {th0['Kp_unit']}; Kc in {th0['Kc_unit']}")
    print(f"{'T/K':>8} {'dH':>9} {'dS':>9} {'dG':>9} {'Kp':>12} {'Kc':>12}")
    for T in args.T:
        t = rx.thermo(T)
        print(f"{T:8.2f} {t['dH']:9.3f} {t['dS']:9.3f} {t['dG']:9.3f} {t['Kp']:12.4e} {t['Kc']:12.4e}")
    if rx.ts is not None:
        def unit(n):
            if n == 1:
                return "s^-1"
            v = "cm^3" if n == 2 else f"cm^{3 * (n - 1)}"
            return f"{v} {'molecule' if args.per_molecule else 'mol'}^-{n - 1} s^-1"
        conv = (lambda k, n: k) if args.per_molecule else per_mole
        print(f"\n# TST kinetics (tunnelling: {rx.tunneling}); k_f in {unit(nr)}, k_r in {unit(npd)};")
        print("# dH_act, dG_act, Ea in kcal/mol; dS_act in cal/mol/K; A in the units of k")
        print(f"{'T/K':>8} {'k_f':>11} {'A_f':>11} {'Ea_f':>7} {'dH_act':>7} {'dS_act':>7} {'dG_act':>7} "
              f"{'k_r':>11} {'A_r':>11} {'Ea_r':>7} {'kappa':>6}")
        for T in args.T:
            k = rx.kinetics(T)
            f, r = k["forward"], k["reverse"]
            print(f"{T:8.2f} {conv(f['k'], nr):11.4e} {conv(f['A'], nr):11.4e} {f['Ea']:7.2f} "
                  f"{f['dH_act']:7.2f} {f['dS_act']:7.2f} {f['dG_act']:7.2f} "
                  f"{conv(r['k'], npd):11.4e} {conv(r['A'], npd):11.4e} {r['Ea']:7.2f} {k['kappa']:6.3f}")
    worst = {}
    for T in args.T:
        for key, v in rx.consistency(T).items():
            worst[key] = max(worst.get(key, 0.0), v)
    print("\n# consistency checks (largest deviation over the temperatures above)")
    print(f"#   dG - (dH - T dS)           : {worst['dG_identity']:.1e} kcal/mol")
    if "detailed_balance" in worst:
        print(f"#   ln(k_f/k_r) - ln(Kc)       : {worst['detailed_balance']:.1e}")
    note = "" if worst["lnK_vs_q"] < 1e-8 else \
        "  (non-zero because property-specific frequency scale factors are in use)"
    print(f"#   ln Kp - ln Kp(partition fn): {worst['lnK_vs_q']:.1e}{note}")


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
    s.add_argument("--absolute", action="store_true",
                   help="add the electronic energy to H and G")
    s.set_defaults(fn=cmd_species)
    s = sub.add_parser("reaction")
    s.add_argument("json")
    s.add_argument("-T", type=float, nargs="+", default=[298.15, 500, 1000])
    s.add_argument("--species", action="store_true",
                   help="also print H, S, G, Cp of every species")
    s.add_argument("--rrho", action="store_true",
                   help="treat internal rotors as harmonic oscillators")
    s.add_argument("--tunneling", choices=["none", "wigner"])
    s.add_argument("--per-molecule", action="store_true",
                   help="bimolecular k in cm^3 molecule^-1 s^-1 instead of cm^3 mol^-1 s^-1")
    s.set_defaults(fn=cmd_reaction)
    args = p.parse_args(argv)
    args.fn(args)


if __name__ == "__main__":
    sys.exit(main())
