# Gaussian log files and SMILES input

Three ways in, from most manual to most automatic. All end in a
`species.json` that `hr1d species` and `hr1d reaction` read.

## 1. You already have Gaussian log files

You need one optimisation + frequency log, and one relaxed-scan log per rotor
you want treated as a hindered rotor (`Opt=ModRedundant` with a line such as
`D 4 1 2 3 S 12 30.0`).

```bash
hr1d g16 mol_optfreq.log --scan mol_scan1.log mol_scan2.log --sigma 3 1 -o mol.json
```

```bash
hr1d species mol.json -T 298.15 600 1000
```

What is taken from the logs:

| Quantity | Where it comes from |
|---|---|
| Geometry | last "Standard orientation" before the frequencies (or "Input orientation" with NoSymm) |
| Electronic energy | the one `SCF Done` (or, in an MP2 job, `EUMP2`) printed for the final geometry before the frequencies; none or more than one there, and the log is not used. `--energy-log` takes it from another SCF or MP2 log (for example a single point in a larger basis), which must end normally, have the same charge and multiplicity and print one final energy; a different geometry gives a note |
| Frequencies, normal modes | the last frequency section; `Freq=HPModes` is read when present |
| Charge, multiplicity | the `Charge = … Multiplicity = …` line |
| External symmetry number | Gaussian's "Rotational symmetry number" (`--sigma-ext` overrides) |
| Rotor potential | energy at each "Stationary point found" of the scan, relative to the first point |
| Rotor axis and top | the scanned dihedral a-b-c-d: axis b-c, top = atoms on the c side |
| Reduced moment | I(2,3) at the optimised geometry |
| Mode replaced by each rotor | projection of the normal modes on the internal rotation |

`--sigma` gives the symmetry number of each rotor in the order of `--scan`
(3 for a methyl group). `--scale b3lyp-cbsb7` applies the Scott–Radom factors
used in the 2007 paper. Notes are printed when something needs a look: an
imaginary frequency, a scan that does not close, a scan that finds a lower
conformer, a rotor whose torsion is mixed with other modes.

A transition state works the same way (one imaginary frequency is expected
and is left out of the partition function). For its scans, freeze the
reactive coordinates in the scan input as well, as the paper recommends.

## 2. Start from a SMILES string, run Gaussian yourself

```bash
hr1d smiles show "CC(Cl)C[CH]Cl"
```

lists the rotors hr1d proposes, with atom numbers, and the symmetry number
it will use for each. Nothing is written or computed. The defaults of the
commands below (B3LYP/CBSB7, 30° steps, frequency scaling only at that
level) and what they decide for you are in the README, section "Install".

```bash
hr1d smiles prepare "CC(Cl)C[CH]Cl" --lib mylib --name C --method B3LYP --basis CBSB7 --nproc 8
```

writes `mylib/C/` with a starting structure (the lowest of up to 30
force-field conformers), `C_optfreq.gjf`, one `C_scanN.gjf` per rotor (each starts from
the optimised geometry in the checkpoint file) and a batch script
`run_g16.sh` (`--scheduler slurm|lsf`, `--module "module load gaussian"`).
Run the script on your cluster, copy the `.log` files back into the same
directory, then

```bash
hr1d smiles collect mylib/C
```

writes `mylib/C/species.json` and prints the status of the species
("record checks passed" with what was checked, or the reasons why not).
`--skip-rotors 2` at the prepare step leaves rotor 2 harmonic (the option
exists only there, not in `hr1d rxn`); `--allow-missing` at the collect
step does the same for any rotor whose scan is missing or incomplete, or
for which the normal modes do not single out one mode. A log is used only
if it is whole: every scan point needs its final geometry and one energy
evaluated at it, and only SCF and MP2 energies are read.

The conformer is the force-field minimum, re-optimised by Gaussian. It is not
guaranteed to be the global minimum at the quantum-chemical level; the
collect step tells you if a scan finds a lower one.

## 3. A reaction written in SMILES

```bash
hr1d rxn "C[CH]Cl + C=CCl -> CC(Cl)C[CH]Cl" --lib mylib -T 298.15 600 1000 --species
```

For every species the command looks in the library. If the results are there
it uses them; if only the log files are there it collects them; if nothing
is there it writes the inputs and tells you what to run. It first prints
what it is going to do (lines marked `# plan:`); with `--plan` it prints
that and stops. When all species
are available it prints ΔH, ΔS, ΔG, Kp and Kc, as `hr1d reaction` does.

Rate constants need a transition state, which cannot be derived from SMILES.
Build it from your own logs with `hr1d g16` (which applies no frequency
scaling unless you pass `--scale b3lyp-cbsb7`) and pass it:

```bash
hr1d rxn "C[CH]Cl + C=CCl -> CC(Cl)C[CH]Cl" --lib mylib --ts ts_species.json --tunneling wigner
```

### With Psi4 instead of Gaussian

The program is your choice. Psi4 is open source and is what the
reproduction in this repository was computed with; the Gaussian route above
was added at the end for people who have Gaussian. `--backend psi4` runs
the same steps locally with Psi4 (density-fitted) and geomeTRIC instead of
writing Gaussian inputs:

```bash
hr1d rxn "CCO>>C=C.O" --lib lib_psi4 --backend psi4 --method b3lyp --basis "6-31G(d)" --threads 8
```

This starts the calculation at once (about 20 minutes on the laptop it was
tested on). Use a library directory of its own for Psi4: an entry holds
the records of one program. At this level no frequency scaling is
applied, because `--scale auto` scales only B3LYP/CBSB7. If the run is
interrupted, continue it with `hr1d smiles run lib_psi4/NAME` (the
directory the message names) and then repeat the command; repeating
`hr1d rxn` alone does not continue it.

## Limits

* Symmetry numbers of rotors come from the molecular graph (methyl 3, a
  methyl on a phenyl ring 6). Check them with `hr1d smiles show`.
* Rotors are every acyclic single bond between two atoms that each carry
  another substituent, except bonds to a linear centre. Partial double
  bonds (amides, allylic radicals, conjugated dienes) are included; a high
  barrier there may mean that a one-dimensional rotor is a poor model, and
  that is for you to judge. Ring torsions are not rotors.
* One conformer per species; no Boltzmann averaging over conformers beyond
  what the 1-D rotor potentials contain.
* Each rotor is treated independently (the 1-D approximation of the paper).
