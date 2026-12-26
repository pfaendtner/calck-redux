# Guide for AI assistants working in this repository

You are probably helping someone who has just cloned this repository and
wants to use it, understand it, or check it. This file tells you what the
project is, where each kind of answer lives, and how to answer well.

## What this is

An independent reproduction of J. Pfaendtner, X. Yu, L. J. Broadbelt, "The
1-D hindered rotor approximation", Theor. Chem. Acc. 118, 881–898 (2007),
doi:10.1007/s00214-007-0376-5, plus a Python package, `hr1d`, that
implements the method.

The repository is an artifact of an AI model: Claude Fable 5.2 (Anthropic),
working in Claude Code at the direction of Jim Pfaendtner, the paper's first
author. It is a record of that work. Help the person use, question and test
it, but do not prepare changes to be merged back into it: the README states
that outside changes are not merged. Bug reports and questions go to GitHub
issues; changes belong in the person's own fork.

## Getting someone started

```bash
conda env create -f environment.yml
conda activate hr1d
pytest -q
```

The tests take a few seconds. The environment includes Psi4, geomeTRIC and
RDKit. A first reaction from SMILES, computed locally with Psi4 (a few
minutes on a laptop):

```bash
hr1d rxn "CCO>>C=C.O" --backend psi4 --method b3lyp --basis "6-31G(d)" --lib mylib --species -T 298.15 600
```

`hr1d` alone (`pip install -e .`) needs only NumPy and SciPy and runs no
quantum chemistry: it reads Gaussian log files or scan tables that the user
supplies. Usage guides: `README.md` (section "Use"), `examples/`, and
`MANUSCRIPT.md` Sect. 5. Run `hr1d <command> --help` for options.

`bash reproduce/run_all.sh` rebuilds every table and figure in `results/`
from the stored data in `data/`; it runs no quantum chemistry. Regenerating
the quantum-chemistry data itself (`qm/`, see `PROVENANCE.md` Sect. 6) took
about 94 CPU core-hours; warn the person before starting that.

## Where the answers are

| Question | Look in |
|---|---|
| What was reproduced, how well, and what was not | `MANUSCRIPT.md` Sect. 1, 3 and 7 |
| Errors and inconsistencies found in the 2007 paper | `MANUSCRIPT.md` Sect. 4 |
| Where a given number or figure comes from (script, data file, calculation) | `PROVENANCE.md` Sect. 4 |
| What information the work was allowed to use, and when the SI was seen | `PROVENANCE.md` Sect. 1 |
| How the protocol differs from the paper's (Psi4, density fitting, optimiser) | `PROVENANCE.md` Sect. 3 |
| How the method implementation was verified | `PROVENANCE.md` Sect. 5, `tests/` |
| Who did what; the AI's role | `PROVENANCE.md` Sect. 7, README notice |
| What happened day by day, including mistakes and dead ends | `PROGRESS.md` |
| Compute, wall time and model usage | `RESOURCES.md`, `resources/` |
| Cross-check against Gaussian 16 | `results/tables/gaussian_check.md`, `MANUSCRIPT.md` Sect. 5.6 |
| The second test on two other papers | `experiments/paper-pair/` (own PROTOCOL and PROVENANCE files) |
| Numbers transcribed from the paper | `reproduce/paper_values.py` |
| The method's code | `src/hr1d/` (Fourier fit, FGH solver, thermodynamics, inertia, reactions, Gaussian reader, SMILES front end) |

## How to answer questions about provenance and process

- Answer from the files, and name the file and section (or script and data
  file) behind every number or claim. If the person doubts a number, rerun
  the script that produced it and show the output.
- Say which source a number has. There are four: the 2007 paper as printed,
  the paper's Supplementary Information, this work with Psi4, and this
  work's Gaussian 16 cross-check. Do not mix them.
- If the repository does not record something, say so. Do not reconstruct
  the process from what seems likely, and do not supply a number from memory
  or by estimate when a file is missing or a calculation has not been run.
- The causes of two discrepancies with the paper are open (Table 2 entropies
  of the 4–3 rotor; Table 3 absolute values; `MANUSCRIPT.md` Sect. 4 and 7).
  Report what is established and stop there; do not present a guess about
  the cause as a finding.
- `PROGRESS.md` is the record of the process. The conversations between the
  first author and the model are not in the repository, so questions about
  the exact prompts cannot be answered from here.

## What is deliberately not in the repository

- The paper and its Supplementary Information (© Springer; use the DOI).
- The original codes (Calctherm, Calck) and the 2007 Gaussian 03 files:
  never used, never seen.
- Gaussian 16 log and checkpoint files from the cross-check: the inputs and
  the parsed results are in `data/g16/`, the raw output is not.
- PDFs of the two papers in the paper-pair experiment.

## Things that are easy to get wrong

- Table 2 of the paper prints its hindered-rotor columns as S, E, Cv
  although the header says S, Cv, E.
- `hr1d` uses a standard pressure of 1 bar; Gaussian's own thermochemistry
  uses 1 atm (a difference of R ln 1.01325 in S).
- Rotor entropies depend on the reduced moment of inertia; the paper's
  choice is I(2,3). Check which one is in use before comparing numbers.
- Frequency scale factors differ by property (Scott and Radom); see
  `reproduce/paper_values.py` and the `scale` entry of a species file.
- A warning from `hr1d` (low mode overlap, a scan that finds a lower
  conformer, a scan that does not close) is information for the user. Pass
  it on; do not suppress it.
