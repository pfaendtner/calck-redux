"""Command-line interface.

    hr1d fit      scan.csv                       Fourier coefficients + checks
    hr1d rotor    scan.csv -I 14.1 -T 298.15     q, S, Cv, E of one rotor
    hr1d inertia  mol.xyz --axis 2 3             I(2,1), I(2,2), I(2,3)
    hr1d species  species.json -T 300 600 1000   RRHO vs 1-DHR-corrected thermo
    hr1d reaction reaction.json -T 300 600 1000  dH, dS, dG, K, and TST k_f, k_r
    hr1d g16      freq.log --scan s1.log ...     species.json from your own Gaussian logs
    hr1d smiles   prepare|collect|show ...       SMILES -> Gaussian inputs -> species.json
    hr1d rxn      "CC.[H]>>C[CH2].[H][H]" --lib L  reaction thermochemistry from SMILES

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
    if args.two_axis:
        from .inertia import TWO_AXIS
        print(f"two-axis estimate = {reduced_moment(sym, xyz, (i, j), top, TWO_AXIS):.4f} amu A^2"
              "   (each top about its own parallel axis; inferred from Fig. 7b of the 2007 "
              "paper, not a definition from its text)")


def cmd_species(args):
    sp = Species.from_json(args.json)
    print(f"# {sp.label}: {len(sp.rotors)} rotor(s); S, Cp in cal/mol/K; H, G in kcal/mol; "
          f"standard pressure {sp.pressure / 1e5:g} bar")
    for r in sp.rotors:
        print(f"#   rotor {r.label or r.axis}: I = {r.inertia:.3f} amu A^2, sigma = {r.sigma}, "
              f"replaces {r.frequency} cm^-1")
    if args.absolute and (sp.energy is None or not np.isfinite(sp.energy)):
        sys.exit(f"{args.json}: no finite electronic energy ('energy_hartree' or 'energy') in the "
                 "file; --absolute needs one")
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
          f"Kp {th0['Kp_unit']}; Kc in {th0['Kc_unit']}")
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
        print("# Ea = dH_act + n R T (+ Wigner term); A = k exp(Ea/RT). With property-specific")
        print("# frequency scale factors Ea is close to, not equal to, -R dln k/d(1/T).")
        print(f"{'T/K':>8} {'k_f':>11} {'A_f':>11} {'Ea_f':>7} {'dH_act':>7} {'dS_act':>7} {'dG_act':>7} "
              f"{'k_r':>11} {'A_r':>11} {'Ea_r':>7} {'kappa':>6}")
        for T in args.T:
            k = rx.kinetics(T)
            f, r = k["forward"], k["reverse"]
            print(f"{T:8.2f} {conv(f['k'], nr):11.4e} {conv(f['A'], nr):11.4e} {f['Ea']:7.2f} "
                  f"{f['dH_act']:7.2f} {f['dS_act']:7.2f} {f['dG_act']:7.2f} "
                  f"{conv(r['k'], npd):11.4e} {conv(r['A'], npd):11.4e} {r['Ea']:7.2f} {k['kappa']:6.3f}")
    worst, at = {}, {}              # for each check, the value of largest magnitude, with its sign
    for T in args.T:
        for key, v in rx.consistency(T).items():
            if key not in worst or abs(v) > abs(worst[key]):
                worst[key], at[key] = v, T
    print("\n# consistency checks (value of largest magnitude over the temperatures above)")
    print(f"#   |dG - (dH - T dS)|         : {abs(worst['dG_identity']):.1e} kcal/mol")
    if "detailed_balance" in worst:
        Lf = rx.path_degeneracy
        Lr = Lf if rx.path_degeneracy_reverse is None else rx.path_degeneracy_reverse
        if Lf == Lr:
            print(f"#   ln(k_f/k_r) - ln(Kc)       : {worst['lnkf_over_kr_minus_lnKc']:+.1e}"
                  "  (k and Kc both per molecule)")
        else:
            print(f"#   ln(k_f/k_r) - ln(Kc)       : {worst['lnkf_over_kr_minus_lnKc']:+.6f}"
                  f"  (signed; at {at['lnkf_over_kr_minus_lnKc']:g} K; k and Kc both per molecule)")
            print(f"#   path degeneracies differ (L_f/L_r = {Lf / Lr:g}): the line above equals "
                  f"ln(L_f/L_r) = {np.log(Lf / Lr):+.6f} by construction;")
            print(f"#   |ln(k_f/k_r) - ln(Kc L_f/L_r)|: {abs(worst['detailed_balance']):.1e}. "
                  "This identity cannot show whether the degeneracies are the right ones.")
    note = "" if abs(worst["lnK_vs_q"]) < 1e-8 else \
        "  (non-zero because property-specific frequency scale factors are in use)"
    print(f"#   |ln Kp - ln Kp(partition fn)|: {abs(worst['lnK_vs_q']):.1e}{note}")


def _report(msgs):
    for m in msgs:
        print("# note:", m, file=sys.stderr)


def cmd_g16(args):
    from .assign import build_species
    from .gaussian import parse_log, parse_scan, scan_problems
    from .species import SCOTT_RADOM_B3LYP_CBSB7
    try:
        freq = parse_log(args.log)
    except ValueError as e:
        sys.exit(str(e))
    msgs = []
    if len(freq["frequencies"]) == 0:
        sys.exit(f"{args.log}: no frequencies found (need a Freq job)")
    if not freq["frequencies_ended_normally"]:
        # the frequency job itself must have ended: an earlier normal termination in
        # the same file (the optimisation of an Opt+Freq job) says nothing about it
        sys.exit(f"{args.log} is not used: the frequency job did not end normally (no normal "
                 "termination line of Gaussian after the frequencies"
                 + (", and an error termination" if freq["error_termination"] else "") + ")")
    if freq["mult"] is None or freq["charge"] is None:
        sys.exit(f"{args.log} is not used: "
                 + ("it" if freq["n_jobs"] == 1 else f"the frequency job (job {freq['job']} of "
                    f"{freq['n_jobs']} in the file)")
                 + " does not state its charge and multiplicity (they are not assumed, and not "
                 "taken from another job)")
    if freq["energy_hartree"] is None and not args.energy_log:
        msgs.append(f"{args.log}: no energy is printed for the final geometry; the species has "
                    "no electronic energy (reactions will refuse it)")
    sig = args.sigma or []
    scans = []
    for k, path in enumerate(args.scan or []):
        try:
            s = parse_scan(path)
        except ValueError as e:
            sys.exit(str(e))
        damaged, unfinished = scan_problems(s)
        if damaged or unfinished:
            # the angles of the potential are generated from the scan request, so a scan
            # whose geometries are not on that grid, or that did not finish, is not used
            sys.exit(f"{path} is not used: " + "; ".join(damaged + unfinished))
        if list(s["symbols"]) != list(freq["symbols"]):
            sys.exit(f"{path}: atoms differ from {args.log}")
        scans.append({"dihedral": s["dihedral"], "theta_deg": s["theta_deg"],
                      "energy_hartree": s["energy_hartree"], "sigma": sig[k] if k < len(sig) else 1})
    e = None
    if args.energy_log:
        try:
            elog = parse_log(args.energy_log)
        except ValueError as err:
            sys.exit(str(err))
        e = elog["energy_hartree"]
        # the job that printed the energy must itself have ended normally: a
        # termination line of an earlier job in the same file says nothing about it
        ends_ok = (elog["energy_ended_normally"] and not elog["error_termination"]
                   and not elog["truncated"])
        if e is None or not ends_ok:
            sys.exit(f"{args.energy_log} is not used: " + (
                "no energy is printed for its final geometry" if e is None
                else "the job that printed the energy did not end normally (no normal "
                     "termination line of Gaussian after it)"))
        if list(elog["symbols"]) != list(freq["symbols"]):
            sys.exit(f"{args.energy_log}: atoms differ from {args.log}")
        # charge and multiplicity of the job that printed the energy (not of another
        # job of that file) against those of the frequency job
        if elog["charge"] is None or elog["mult"] is None:
            sys.exit(f"{args.energy_log} is not used: the job that printed the energy"
                     + (f" (job {elog['job']} of {elog['n_jobs']})" if elog["n_jobs"] > 1 else "")
                     + " does not state its charge and multiplicity, so that they cannot be "
                     f"compared with those of {args.log}")
        if (elog["charge"], elog["mult"]) != (freq["charge"], freq["mult"]):
            sys.exit(f"{args.energy_log} is not used: its charge and multiplicity "
                     f"({elog['charge']}, {elog['mult']}) are not those of {args.log} "
                     f"({freq['charge']}, {freq['mult']})")
        # The energy is not tied to the frequency structure by anything in the two
        # files; what can be compared is the geometry.  Interatomic distances do not
        # depend on the orientation the program printed.
        def dist(x):
            x = np.asarray(x, float)
            return np.linalg.norm(x[:, None, :] - x[None, :, :], axis=-1)
        dmax = float(np.max(np.abs(dist(elog["coords"]) - dist(freq["coords"]))))
        if not dmax <= 1e-3:
            msgs.append(f"the energy of {args.energy_log} is for another geometry than the "
                        f"frequencies of {args.log}: interatomic distances differ by up to "
                        f"{dmax:.4f} A.  It is used as given; whether it belongs to this "
                        "structure is for you to judge")
    try:
        sp = build_species(freq, scans, label=args.label or f"{args.log} ({freq['route']})",
                           scale=SCOTT_RADOM_B3LYP_CBSB7 if args.scale == "b3lyp-cbsb7" else {},
                           sigma_ext=args.sigma_ext, energy_hartree=e, messages=msgs)
    except ValueError as err:
        sys.exit(f"{args.log} is not used: {err}")
    _report(msgs)
    out = args.output or str(args.log).rsplit(".", 1)[0] + "_species.json"
    with open(out, "w") as fh:
        json.dump(sp, fh, indent=1)
    n_imag = sum(f < 0 for f in sp["frequencies"])
    print(f"wrote {out}: {len(sp['symbols'])} atoms, {len(sp['frequencies']) - n_imag} real modes, "
          f"{n_imag} imaginary, multiplicity {sp['multiplicity']}, external symmetry number {sp['sigma_ext']}")
    for r in sp["rotors"]:
        print(f"  rotor {r['label']}: sigma {r['sigma']}, I = {r['inertia']} amu A^2, "
              f"barrier {max(r['energy']) - min(r['energy']):.2f} kcal/mol, "
              f"replaces {r.get('frequency')} cm^-1 (overlap^2 {r.get('overlap2')})")


def _prep_kw(args):
    return dict(method=args.method, basis=args.basis, step=args.step, nproc=args.nproc,
                mem=args.mem, hours=args.hours, scheduler=args.scheduler, module=args.module,
                exe=args.exe, sbatch_extra=args.sbatch_extra)


def cmd_smiles(args):
    from pathlib import Path
    from . import smiles as S
    if args.action == "show":
        m = S.from_smiles(args.target)
        print(f"{m['canonical_smiles']}: {m['formula']}, charge {m['charge']}, multiplicity {m['mult']}, "
              f"{len(m['symbols'])} atoms, {len(m['rotors'])} rotor(s) proposed")
        for k, r in enumerate(m["rotors"], 1):
            print(f"  rotor {k}: {r['label']}, dihedral {r['dihedral']}, symmetry number {r['sigma']}")
        print("  (from the SMILES and a force-field structure, before any quantum chemistry; nothing "
              "was written. Atom numbers: heavy atoms in SMILES order, then hydrogens)")
    elif args.action == "prepare":
        d = S.prepare(args.target, args.lib, name=args.name, backend=args.backend,
                      skip_rotors=args.skip_rotors or (), **_prep_kw(args))
        meta = json.loads((d / "meta.json").read_text())
        print(f"{meta['canonical_smiles']} -> {d}  ({len(meta['rotors'])} rotor scan(s), "
              f"{meta['method']}/{meta['basis']}, step {meta['step_deg']:g} deg, backend "
              f"{meta['backend']})")
        for r in meta["rotors"]:
            a, b, c, e = r["dihedral"]
            print(f"  rotor {r['label']}: dihedral {a}-{b}-{c}-{e} (atom numbers), symmetry "
                  f"number {r['sigma']}")
        print("  no calculation has been started")
        if args.backend == "g16":
            print(f"  run the jobs:  cd {d} && sbatch run_g16.sh   (or bsub < run_g16.sh)")
            print(f"  then:          hr1d smiles collect {d}")
        else:
            print(f"  then:          hr1d smiles run {d}")
    elif args.action == "run":
        from . import psi4_backend
        try:
            meta = json.loads((Path(args.target) / "meta.json").read_text())
        except (OSError, ValueError):
            sys.exit(f"{args.target}: no readable meta.json; `hr1d smiles run` takes the directory "
                     "of a species prepared with `hr1d smiles prepare ... --backend psi4`")
        # the entry is checked as a collection would check it, before anything is
        # announced or set up
        bad = S.run_problems(args.target)
        if bad:
            sys.exit(f"no Psi4 calculation is started in {args.target}: " + "; ".join(bad))
        if meta.get("backend") != "psi4":
            sys.exit(f"{args.target} was prepared for the backend {meta.get('backend')!r}, not for "
                     "Psi4. `hr1d smiles run` starts Psi4 calculations and is not used in it: "
                     "records of two programs are not mixed. Run the Gaussian jobs there "
                     "(run_g16.sh) and then `hr1d smiles collect`, or prepare a Psi4 entry in "
                     "another library directory (--backend psi4 --lib OTHER_DIRECTORY).")
        step = meta.get("step_deg")
        print(f"# plan: starting Psi4 in {args.target}: {meta['method']}/{meta['basis']}, "
              f"{len(meta['rotors'])} relaxed scan(s)"
              + (f" in steps of {step:g} deg" if meta["rotors"] and step is not None else "")
              + "; pieces already finished are kept", file=sys.stderr)
        try:
            psi4_backend.run(args.target, threads=args.threads)
        except ValueError as e:
            sys.exit(str(e))
        args.action = "collect"
    if args.action == "collect":
        try:
            sp, msgs = S.collect(args.target, scale=args.scale, strict=not args.allow_missing,
                                 accept_unverified=args.accept_unverified)
        except ValueError as e:
            sys.exit(str(e))
        _report(msgs)
        if sp is None:
            sys.exit(1)
        print(f"wrote {Path(args.target) / 'species.json'} ({len(sp['rotors'])} hindered rotor(s))")
        prov = json.loads((Path(args.target) / S.PROVENANCE).read_text())
        meta = json.loads((Path(args.target) / "meta.json").read_text())
        print(f"  {meta['method']}/{meta['basis']}, backend {meta.get('backend')}; "
              f"{S.scale_text(meta['method'], meta['basis'], args.scale)}; reduced moment I(2,3); "
              "standard pressure 1 bar")
        for r in sp["rotors"]:
            print(f"  rotor {r['label']}: symmetry number {r['sigma']}, I = {r['inertia']} amu A^2, "
                  f"barrier {max(r['energy']) - min(r['energy']):.2f} kcal/mol, replaces the "
                  f"{r.get('frequency')} cm^-1 mode (squared overlap {r.get('overlap2')})")
        print("  " + S.status_text(prov))


def cmd_rxn(args):
    from . import smiles as S
    from .reaction import Reaction
    from .species import Species
    reac, prod = S.parse_reaction(args.reaction)
    S.check_balance(reac, prod)
    # what will be done, with the settings in effect, before anything is written or started
    def say(text):
        print("# plan:", text, file=sys.stderr)
    try:
        say(f"backend {args.backend}; level {args.method}/{args.basis}; scan step {args.step:g} deg; "
            f"{S.scale_text(args.method, args.basis, args.scale)}; reduced moment I(2,3); standard "
            f"pressure 1 bar; T = {', '.join(f'{t:g}' for t in args.T)} K; library {args.lib}")
        say("these settings apply to species that are not in the library yet; a species already "
            "there keeps the settings it was made with, and a different request is refused")
        for smi in dict.fromkeys(reac + prod):
            for line in S.plan(smi, args.lib, backend=args.backend, scale=args.scale,
                               method=args.method, basis=args.basis, step=args.step):
                say(line)
        # the reaction as a whole: if one species cannot be used, nothing is started
        # for the others either (each "next:" line above speaks of its species alone)
        blocked = S.reaction_problems(reac + prod, args.lib, backend=args.backend, scale=args.scale,
                                      method=args.method, basis=args.basis, step=args.step)
    except ValueError as e:
        sys.exit(f"{e} (no calculation is started for any species of the reaction)")
    for line in blocked:
        say("reaction: no calculation is started for any species, because one of them cannot "
            "be used: " + line)
    if args.plan:
        say("--plan: nothing was written and nothing was started")
        return
    if blocked:
        sys.exit("The reaction is not evaluated and no calculation is started for any species: "
                 + " | ".join(blocked) + ". Repair or move that entry (or use another --lib), "
                 "then repeat this command.")
    paths, missing = {}, []
    for smi in dict.fromkeys(reac + prod):
        try:
            p, msgs = S.ensure(smi, args.lib, backend=args.backend, scale=args.scale,
                               threads=args.threads, allow_partial=args.allow_missing,
                               accept_unverified=args.accept_unverified, **_prep_kw(args))
        except ValueError as e:
            # a species that needs consent, or cannot be used, is known only here: what
            # was prepared or started for the species before it stays as it is
            sys.exit(f"{e} (the reaction is not evaluated)")
        _report(msgs)
        paths[smi] = p
        if p is None:
            missing.append(smi)
        else:
            prov = json.loads((p.parent / S.PROVENANCE).read_text())
            print(f"# status: {smi}: {S.status_text(prov).split('. Checked')[0]}", file=sys.stderr)
    if missing:
        print("Not all species are available yet. Run the jobs listed above "
              f"(one directory per species under {args.lib}), then repeat this command.")
        sys.exit(2)
    rx = {"label": args.reaction, "reactants": [str(paths[s]) for s in reac],
          "products": [str(paths[s]) for s in prod]}
    if args.ts:
        rx["ts"] = args.ts
        ts = json.load(open(args.ts))
        imag = [f for f in ts["frequencies"] if f < 0]
        if len(imag) != 1:
            sys.exit(f"{args.ts}: expected exactly one imaginary frequency, found {len(imag)}")
        rx["imaginary_frequency"] = abs(imag[0])
        rx["path_degeneracy"] = args.path_degeneracy
    import os, tempfile
    with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False, dir=".") as fh:
        json.dump({**rx, "reactants": [os.path.abspath(x) for x in rx["reactants"]],
                   "products": [os.path.abspath(x) for x in rx["products"]],
                   **({"ts": os.path.abspath(args.ts)} if args.ts else {})}, fh)
    try:
        args.json = fh.name
        cmd_reaction(args)
    finally:
        os.unlink(fh.name)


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
    s.add_argument("--two-axis", action="store_true",
                   help="also print the two-axis I(2,2) inferred from Fig. 7b of the 2007 "
                        "paper (each top about its own parallel axis); not the paper's text")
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
    rx_parser = s

    def qm_args(s):
        s.add_argument("--method", default="B3LYP", help="default: B3LYP (the 2007 paper's)")
        s.add_argument("--basis", default="CBSB7",
                       help="default: CBSB7 = 6-311G(2d,d,p), the 2007 paper's; a smaller one "
                            "such as \"6-31G(d)\" is much faster for a first try")
        s.add_argument("--step", type=float, default=30.0,
                       help="scan step in degrees (default: 30); must divide 360, from 1 to 120")
        s.add_argument("--backend", choices=["g16", "psi4"], default="g16",
                       help="your choice of program. psi4: run the calculations locally with Psi4; "
                            "g16: write Gaussian inputs for you to run (the default only "
                            "because it starts no calculation)")
        s.add_argument("--nproc", type=int, default=8,
                       help="g16: processors in the Gaussian inputs and batch script (default: 8)")
        s.add_argument("--mem", default="8GB", help="g16: memory in the Gaussian inputs (default: 8GB)")
        s.add_argument("--hours", type=int, default=24, help="g16: time limit of the batch script (default: 24)")
        s.add_argument("--scheduler", choices=["slurm", "lsf"], default="slurm",
                       help="g16: kind of batch script (default: slurm)")
        s.add_argument("--module", default="module load gaussian",
                       help="line that makes Gaussian available in the batch script")
        s.add_argument("--exe", default="g16", help="g16: name of the Gaussian executable (default: g16)")
        s.add_argument("--sbatch-extra", default="", help="extra #SBATCH/#BSUB line(s)")
        s.add_argument("--threads", type=int, default=4, help="threads for the psi4 backend (default: 4)")
        s.add_argument("--scale", choices=["auto", "none", "b3lyp-cbsb7"], default="auto",
                       help="frequency scale factors (default: auto = the Scott-Radom factors if the "
                            "level is B3LYP/CBSB7, and no scaling at any other level)")

    s = sub.add_parser("g16", help="species.json from Gaussian log files")
    s.add_argument("log", help="Opt+Freq (or Freq) log file")
    s.add_argument("--scan", nargs="*", help="relaxed-scan log files, one per rotor")
    s.add_argument("--sigma", type=int, nargs="*", help="rotor symmetry numbers, in --scan order")
    s.add_argument("--sigma-ext", type=int, help="external symmetry number (default: from the log)")
    s.add_argument("--energy-log", help="take the electronic energy from this log instead")
    s.add_argument("--scale", choices=["none", "b3lyp-cbsb7"], default="none",
                   help="frequency scale factors (default: none; this command does not look at the "
                        "level of the log)")
    s.add_argument("--label"); s.add_argument("-o", "--output")
    s.set_defaults(fn=cmd_g16)
    s = sub.add_parser("smiles", help="SMILES -> inputs -> species.json")
    s.add_argument("action", choices=["show", "prepare", "run", "collect"])
    s.add_argument("target", help="a SMILES string (show, prepare) or a species directory (run, collect)")
    s.add_argument("--lib", default="hr1d_lib", help="library directory (prepare; default: hr1d_lib)")
    s.add_argument("--name", help="prepare: name of the species directory (default: formula and a hash)")
    s.add_argument("--skip-rotors", type=int, nargs="*",
                   help="prepare: numbers (as listed by `show`) of proposed rotors to leave as "
                        "harmonic oscillators; they get no scan")
    s.add_argument("--allow-missing", action="store_true",
                   help="collect: leave rotors without a usable scan harmonic (the species is "
                        "marked partial)")
    s.add_argument("--accept-unverified", action="store_true",
                   help="collect: build although the records leave something open: Psi4 records "
                        "of version 0.2.0 (no level of theory), Psi4 scans of 0.3.0 or earlier (no "
                        "geometries), a Gaussian log that does not state its level, charge or "
                        "multiplicity, or a replaced mode named by hand that the normal modes do not "
                        "confirm. The species is marked unverified")
    qm_args(s); s.set_defaults(fn=cmd_smiles)
    s = sub.add_parser("rxn", help="reaction thermochemistry from SMILES")
    s.add_argument("reaction", help="'A.B>>C' or 'A + B -> C' with SMILES")
    s.add_argument("--lib", default="hr1d_lib", help="library directory (default: hr1d_lib)")
    s.add_argument("--ts", help="species.json of the transition state (e.g. from `hr1d g16`)")
    s.add_argument("--path-degeneracy", type=float, default=1.0)
    s.add_argument("--plan", action="store_true",
                   help="only show the settings in effect, the rotors found for every species and "
                        "whether a calculation would start; write and start nothing")
    s.add_argument("--allow-missing", action="store_true",
                   help="use library species in which a rotor without a scan was left harmonic")
    s.add_argument("--accept-unverified", action="store_true",
                   help="use library species marked unverified: records that leave something "
                        "open (see `hr1d smiles collect --help`)")
    for act in rx_parser._actions:          # same output options as `hr1d reaction`
        if act.dest in ("T", "species", "rrho", "tunneling", "per_molecule"):
            s._add_action(act)
    qm_args(s); s.set_defaults(fn=cmd_rxn)
    args = p.parse_args(argv)
    args.fn(args)


if __name__ == "__main__":
    sys.exit(main())
