# hr1d — an open, laptop-scale reproduction of "The 1-D hindered rotor approximation"

This repository is an independent attempt to reproduce

> J. Pfaendtner, X. Yu, L. J. Broadbelt, *The 1-D hindered rotor approximation*,
> Theor. Chem. Acc. **118**, 881–898 (2007). doi:[10.1007/s00214-007-0376-5](https://doi.org/10.1007/s00214-007-0376-5)

and packages the method as a small, tested Python library and command-line
tool (`hr1d`). The method was rebuilt from the text of the paper: the
original codes (Calctherm, Calck) and the Gaussian 03 outputs were not used.
Some of the paper's results are reproduced, some are not, and some of its
printed numbers are inconsistent with each other; MANUSCRIPT.md, Sect. 1,
lists which. The Supplementary Information was obtained after the scans and
tables for the main molecule existed. The electronic-structure runs did not
need it. Two analysis scripts (`reproduce/si_fourier_check.py`,
`reproduce/gaussian_check.py`) compute with its coefficients, and their
results are marked as such (see PROVENANCE.md, Sect. 1). The
electronic-structure data of the reproduction were regenerated with
open-source software (Psi4) on one laptop; a separate cross-check of one
molecule and one reaction used Gaussian 16.

> **Review in progress.** An independent review of this repository (OpenAI
> Codex, December 2026) found errors in the text and defects in the
> software. Corrections are being made and have not all been retested by
> the reviewer. Its assessment after four rounds has two parts: a
> substantial partial reproduction of the paper, and software that is
> verified for the stored example but not shown to be generally reliable.
> See [AUDIT.md](AUDIT.md). One defect matters to anyone who runs the
> commands below on the committed versions up to and including `41b1f09`.
> It is corrected from version 0.3.0 on (the commit after `41b1f09`; check
> `pyproject.toml` or `hr1d.__version__`). Version 0.3.0 also stops some
> input that 0.2.0 accepted; the migration table is in
> `audit/response_round4.md`, Sect. 6. The code of 0.3.0 that answers the
> reviewer's fourth round has not been retested by the reviewer.
> On the affected versions,
> `bash reproduce/run_all.sh` removes an energy from an example file, and
> `hr1d reaction` then prints a reaction enthalpy wrong by about 676 000
> kcal/mol without an error. On those commits, run
> `python reproduce/build_reaction_example.py` after `run_all.sh`.

> **What this repository is.** It is an artifact of an AI model. The code, the
> calculations, the analysis and the text were produced by Claude Fable 5.2
> (Anthropic) working in Claude Code, at the direction of Jim Pfaendtner, first
> author of the 2007 paper, who set the task, supplied the paper and made the
> decisions recorded in [PROGRESS.md](PROGRESS.md). It is kept as a record of
> that work, so changes from other people are not merged here. Questions and
> bug reports are welcome as GitHub issues.
>
> **If you want to use the software.** The usable part is the `hr1d` Python
> package in `src/hr1d`: see [Install](#install) and
> [Use](#use) below, and the guides in
> `examples/`. You may copy, fork and modify it under the MIT license. A
> separate `hr1d` repository that accepts contributions is planned.

| Document | What it is |
|---|---|
| [MANUSCRIPT.md](MANUSCRIPT.md) | The write-up: what was reproduced, what was not, what was found in the paper, and example uses of the product |
| [PROVENANCE.md](PROVENANCE.md) | Where every number and figure comes from: script → data file → calculation |
| [PROGRESS.md](PROGRESS.md) | Chronological lab notebook, including dead ends |
| [RESOURCES.md](RESOURCES.md) | What the reproduction cost: CPU core-hours, wall time, model tokens |
| [AUDIT.md](AUDIT.md) | The independent review: findings, what was checked by whom, corrections, what is still open |
| [CLAUDE.md](CLAUDE.md) | Guide for AI assistants: open a clone in Claude Code (or another coding assistant) and ask it how to install and use the code, or where any number came from |

## Install

```bash
conda env create -f environment.yml
```

```bash
conda activate hr1d
```

```bash
pytest -q
```

This environment includes Psi4, geomeTRIC and RDKit, so a reaction can be
computed from SMILES on your own machine with nothing else installed:

```bash
hr1d rxn "CCO>>C=C.O" --backend psi4 --method b3lyp --basis "6-31G(d)" --lib mylib --species -T 298.15 600
```

The library itself needs only NumPy and SciPy (`pip install -e .`). In that
case `hr1d` does not install or call any quantum-chemistry program: it reads
Gaussian log files or scan tables that you supply. RDKit is needed for SMILES
input; Psi4 and geomeTRIC for `--backend psi4`.

## Use

One rotor, from a scan of energy against dihedral angle (two-column CSV):

```bash
hr1d rotor examples/data/C_rotor_23.csv -I 14.07 -T 298.15 600 1000 --frequency 49.96
```

Reduced moments of inertia I(2,1), I(2,2), I(2,3) for a bond:

```bash
hr1d inertia examples/data/C.xyz --axis 3 2
```

Add `--two-axis` for a fourth value, a two-axis estimate that approximates
the two equilibrium values in the paper's Fig. 7b (47.8 and 19.9 amu Å²
with the package's isotopic masses, 48.0 and 20.0 with average atomic
masses). It is inferred from that figure and is not a definition from the
paper's text (MANUSCRIPT.md, Sect. 5.2).

Whole-species thermochemistry, rigid-rotor/harmonic-oscillator against
1-DHR-corrected:

```bash
hr1d species examples/data/species_C.json -T 298.15 600 1000
```

Add `--absolute` to include the electronic energy in H and G.

Reaction thermochemistry, equilibrium constants and transition-state-theory
rate coefficients (forward and reverse), from a small JSON file naming the
reactant, product and transition-state species files:

```bash
hr1d reaction examples/data/reaction_B.json -T 298.15 600 1000 --species
```

prints ΔH, ΔS, ΔG, Kp, Kc, then k, A, Ea, ΔH‡, ΔS‡, ΔG‡ in both directions.
`--species` adds H, S, G, Cp of every species; `--rrho` switches the rotors
back to harmonic oscillators; `--tunneling wigner` adds a Wigner correction.
All quantities derive from one G(T) per species, so ΔG = ΔH − TΔS,
K = exp(−ΔG/RT) and k_f/k_r = Kc × L_f/L_r (the path degeneracies in the
reaction file; k and Kc in molecule units) hold to machine precision. The
command prints the residuals, the balance one with its sign. They show that
the code is self-consistent, not that the inputs or the path degeneracies
are right. Ea is reported as ΔH‡ + nRT, plus a Wigner term when tunnelling
is on. With property-specific frequency scale factors it is close to, not
equal to, the slope RT² d ln k/dT: in the stored example the difference is
at most 0.0034 kcal/mol, which is not a bound for other species
(MANUSCRIPT.md, Sect. 5.4). A species file used in a reaction must contain
its electronic energy; the command stops if one is missing.

From Python:

```python
import numpy as np
from hr1d.fourier import fit_fourier
from hr1d.solver import solve_levels
from hr1d.thermo import hindered_rotor

theta, V = np.loadtxt("examples/data/C_rotor_23.csv", delimiter=",", unpack=True)
pot = fit_fourier(theta, V)                 # Eq. 3 of the paper; kcal/mol
levels = solve_levels(pot, inertia=14.07)   # Eq. 1; cm^-1
print(hindered_rotor(levels, T=298.15, sigma=1))
```

More in [examples/](examples/).

### Gaussian log files and SMILES input (new in 0.2)

From your own Gaussian logs (one Opt+Freq log, one relaxed-scan log per rotor):

```bash
hr1d g16 mol_optfreq.log --scan mol_scan1.log mol_scan2.log --sigma 3 1 -o mol.json
```

From a SMILES string, writing Gaussian inputs and a batch script for you to run:

```bash
hr1d smiles prepare "CC(Cl)C[CH]Cl" --lib mylib --name C
```

Reaction thermochemistry straight from SMILES (uses what is in the library,
prepares what is missing):

```bash
hr1d rxn "C[CH]Cl + C=CCl -> CC(Cl)C[CH]Cl" --lib mylib -T 298.15 600 1000
```

Add `--backend psi4` to run everything locally with Psi4 instead of Gaussian.
See `examples/04_gaussian_and_smiles.md`. The SMILES commands need RDKit.
The Gaussian route has been run end to end once, with Gaussian 16 (Rev.
A.03) on structure C and reaction B at UB3LYP/CBSB7; no other level,
version or molecule was tested. There, rotor entropies agree with the
Psi4 route within 0.012 cal/mol K and the reaction enthalpy within
0.01 kcal/mol (`results/tables/gaussian_check.md`).

## Reproduce the paper

The analysis runs in a few minutes from the stored data. It reads `data/`,
`reproduce/paper_values.py` and the compute ledgers; it rewrites `results/`
and every file in `examples/data/`, and runs no quantum chemistry:

```bash
bash reproduce/run_all.sh
```

Conventions and limits worth knowing before use. The standard pressure is
1 bar by default; a species file may give another as `pressure`, in Pa.
Kp is the dimensionless exp(−ΔG°/RT) for that pressure and is printed with
it. A library made by `hr1d smiles` or `hr1d rxn` records what each species
was built from and reuses a species only against that record: a species
built with a rotor left harmonic needs `--allow-missing` again, and a
library made with the Psi4 backend of an earlier version, whose records do
not name their own level of theory, needs `--accept-unverified` or a rerun
(`MANUSCRIPT.md`, Sect. 5.7).

Outputs go to `results/figures` and `results/tables`. (On commit `41b1f09`
or earlier, see the note on the review at the top first.) To regenerate the
electronic-structure data as well (about a day of laptop time; see
RESOURCES.md), follow the "Regenerating the data" section of PROVENANCE.md.

## Layout

```
src/hr1d/      library: fourier.py, solver.py, thermo.py, inertia.py, species.py, reaction.py, cli.py
tests/         unit tests (analytic limits, exact Mathieu eigenvalues, numbers printed in the paper)
qm/            Psi4 drivers that produced data/ (optimisations, frequencies, relaxed scans, TS searches)
data/          structures, frequencies, Hessians and scans as JSON (the inputs to every result)
reproduce/     one script per table/figure of the paper
results/       generated figures and tables
examples/      worked examples of the CLI and the Python API
resources/     compute ledger (one line per quantum-chemistry job) and token accounting
audit/         the independent review: responses, check scripts and their stored output
```

## Status

See the summary table at the top of [MANUSCRIPT.md](MANUSCRIPT.md).

## License and citation

Code: MIT (see LICENSE). If you use it, cite the 2007 paper above and this
repository (CITATION.cff). The paper and its Supplementary Information are
© Springer-Verlag 2007 and are not included here; get them from the publisher
at https://doi.org/10.1007/s00214-007-0376-5.
