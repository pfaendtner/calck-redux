# hr1d — an open, laptop-scale reproduction of "The 1-D hindered rotor approximation"

This repository independently reproduces

> J. Pfaendtner, X. Yu, L. J. Broadbelt, *The 1-D hindered rotor approximation*,
> Theor. Chem. Acc. **118**, 881–898 (2007). doi:[10.1007/s00214-007-0376-5](https://doi.org/10.1007/s00214-007-0376-5)

and packages the method as a small, tested Python library and command-line
tool (`hr1d`). Everything here was rebuilt from the text of the paper: the
original codes (Calctherm, Calck) and the Gaussian 03 outputs were not used.
The Supplementary Information was obtained only after the results existed
and is used for one after-the-fact check (see PROVENANCE.md). All electronic-structure data were
regenerated with open-source software (Psi4) on one laptop.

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
K = exp(−ΔG/RT) and k_f/k_r = Kc hold to machine precision; the command
prints the residuals, and `tests/` checks them together with the van 't Hoff,
Gibbs–Helmholtz and Arrhenius derivative relations.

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
The Gaussian route has been run end to end with Gaussian 16 (Rev. A.03) on
structure C and reaction B at UB3LYP/CBSB7: rotor entropies agree with the
Psi4 route within 0.012 cal/mol K and the reaction enthalpy within
0.01 kcal/mol (`results/tables/gaussian_check.md`).

## Reproduce the paper

The analysis runs in seconds from the data shipped in `data/`:

```bash
bash reproduce/run_all.sh
```

Outputs go to `results/figures` and `results/tables`. To regenerate the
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
```

## Status

See the summary table at the top of [MANUSCRIPT.md](MANUSCRIPT.md).

## License and citation

Code: MIT (see LICENSE). If you use it, cite the 2007 paper above and this
repository (CITATION.cff). The paper and its Supplementary Information are
© Springer-Verlag 2007 and are not included here; get them from the publisher
at https://doi.org/10.1007/s00214-007-0376-5.
