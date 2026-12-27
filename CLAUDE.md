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
and the files in `examples/data/` from the stored data in `data/`, the
transcribed paper values and the two compute ledgers; it runs no quantum
chemistry. Regenerating the quantum-chemistry data itself (`qm/`, see
`PROVENANCE.md` Sect. 6) is long: the recorded jobs total about 94 CPU
core-hours, of which about 83 are for the 2007 paper and 11 for the
paper-pair experiment; Gaussian jobs and failed attempts are not in that
count, and a complete rebuild has not been tested. Warn the person before
starting that.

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
| The independent audit: findings, verdicts, corrections, what is open | `AUDIT.md`, `audit/` |
| Cross-check against Gaussian 16 | `results/tables/gaussian_check.md`, `MANUSCRIPT.md` Sect. 5.6 |
| The second test on two other papers | `experiments/paper-pair/` (own PROTOCOL and PROVENANCE files) |
| Numbers transcribed from the paper | `reproduce/paper_values.py` |
| How the review was done and what it changed | `MANUSCRIPT.md` Sect. 9 |
| What input the software refuses or flags | `MANUSCRIPT.md` Sect. 5.7 |
| The method's code | `src/hr1d/` (Fourier fit, FGH solver, thermodynamics, inertia, reactions, Gaussian reader, SMILES front end) |

## How to answer questions about provenance and process

- Answer from the files, and name the file and section (or script and data
  file) behind every number or claim. If the person doubts a number, rerun
  the script that produced it and show the output.
- Say which source a number has: the 2007 paper as printed, the paper's
  Supplementary Information, this work with Psi4, this work's Gaussian 16
  cross-check, the independent reviewer's own calculations and its
  digitisation of the paper's figures (quoted in `MANUSCRIPT.md` as the
  reviewer's), or the two other papers of the paper-pair experiment. Do
  not mix them.
- If the repository does not record something, say so. Do not reconstruct
  the process from what seems likely, and do not supply a number from memory
  or by estimate when a file is missing or a calculation has not been run.
- Two discrepancies with the paper are not fully explained (`MANUSCRIPT.md`
  Sect. 3.4, 3.5, 4 and 7). The printed 4–3 block of Table 2 agrees within
  0.01 with a calculation that uses a reduced moment near 48, the I(2,2)
  value plotted in the paper's Fig. 7b; whether that value was used in
  2007, and why, is not known. The Table 3 absolute values, and the
  inconsistency between Tables 2 and 3, are unexplained. Report what is
  established and stop there; do not present a guess about the cause as a
  finding.
- The work is under independent review (OpenAI Codex, from 2026-12-26; not
  finished). `AUDIT.md` records the findings, who checked what, what was
  corrected and what is still open; `audit/` holds the responses, the
  checks and the evidence behind them. The reviewer's assessment after
  four rounds has two parts, and they should be kept apart in any answer.
  The reproduction: a substantial partial reproduction of the paper. The
  software: verified for the stored example, the regeneration and the
  reduced moments on the snapshots it tested; not shown to be generally
  reliable. The corrections made after the fourth round have not been
  retested. Do not describe the paper as fully reproduced or the software
  as generally validated, and do not describe a correction as verified by
  the reviewer unless `AUDIT.md` says it was retested.
- `MANUSCRIPT.md` Sect. 9 describes the review process; Sect. 5.7 lists
  what the software refuses, what it only warns about, which behaviour
  changed during the review, and what is still not checked. The tests
  cover the cases listed there, not every invalid input; twice during the
  review a passing suite was followed by new counterexamples.
- `hr1d` computes four reduced moments. I(2,1), I(2,2) and I(2,3) follow
  the paper's text. The fourth, `n="2-two-axis"` or `hr1d inertia
  --two-axis`, was added during the review. It approximates the two
  equilibrium values plotted in the paper's Fig. 7b (47.8 and 19.9 amu Å²
  with the package's isotopic masses, 48.0 and 20.0 with average atomic
  masses; it does not reproduce the whole 2–3 curve) and is inferred from
  that figure, not defined in the paper. Never present it as the paper's
  I(2,2), and say which one a number comes from.
- The reaction command prints Ea = ΔH‡ + nRT (plus a Wigner term when
  tunnelling is on). With property-specific scale factors this is close
  to, not equal to, the slope RT² d ln k/dT: in the stored example the
  difference is at most 0.0034 kcal/mol, which is not a bound for other
  species. The balance line ln(k_f/k_r) − ln Kc is printed with its sign
  and equals ln(L_f/L_r) when the path degeneracies differ; it cannot show
  whether the degeneracies are right.
- A species file may give `pressure` (Pa; default 1 bar) and the energy
  unit of a rotor scan (`unit`). Kp is dimensionless and printed with its
  standard pressure. A rotor may name the mode it replaces by position
  (`mode`); if its frequency fits two modes equally the input is refused.
- A library entry made by `hr1d smiles` or `hr1d rxn` carries a status in
  `species.provenance.json`: verified, partial (a rotor left harmonic;
  needs `--allow-missing` again) or unverified (records that do not name
  their own level of theory, as Psi4 records of earlier versions; needs
  `--accept-unverified`). The source records are compared with the entry
  before a species is built, and a contradiction is refused. The record
  shows that files have not changed and that the records agree with the
  entry in what they state. It cannot show that the calculation behind a
  record was right. Recovery never starts a calculation. Pass such
  messages on.
- On commit `41b1f09` or earlier (package version 0.2.0), `bash reproduce/run_all.sh` removes the
  electronic energy from `examples/data/species_C.json`, and `hr1d
  reaction` then gives a wrong ΔH and ΔG without an error (`AUDIT.md`,
  F1). Check which commit and version the person is on before they run
  it. Version 0.3.0, the commit after `41b1f09`, holds the corrections of
  all four review rounds; it also stops some input that 0.2.0 accepted
  (migration table: `audit/response_round4.md`, Sect. 6). The trees the
  reviewer examined in rounds 3 and 4 were uncommitted states between the
  two and are identified by the reviewer's file hashes, not by a commit.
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
- `hr1d` uses a standard pressure of 1 bar by default (a species file may
  give another, in Pa); Gaussian's own thermochemistry uses 1 atm (a
  difference of R ln 1.01325 in S).
- Rotor entropies depend on the reduced moment of inertia; the paper's
  choice is I(2,3). Check which one is in use before comparing numbers.
- Frequency scale factors differ by property (Scott and Radom); see
  `reproduce/paper_values.py` and the `scale` entry of a species file.
- A warning from `hr1d` (low mode overlap, a scan that finds a lower
  conformer, a scan that does not close) is information for the user. Pass
  it on; do not suppress it.
