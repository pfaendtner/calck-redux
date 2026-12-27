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

The tests take a few minutes. The environment includes Psi4, geomeTRIC and
RDKit. A first reaction from SMILES, computed locally with Psi4 (a few
minutes on a laptop):

```bash
hr1d rxn "CCO>>C=C.O" --backend psi4 --method b3lyp --basis "6-31G(d)" --lib mylib --species -T 298.15 600
```

That command starts a Psi4 calculation at once. With `--plan` added it
only prints what it would do: the settings in effect, the rotors it
found, and whether a calculation would start. The example's basis is not
CBSB7, so no frequency scaling is applied; the defaults (B3LYP/CBSB7,
30° steps, scaling only at that level, I(2,3), 1 bar) are in the README
table "Defaults". The README section "Install" is the starting document
for a new user; send people there and do not improvise a walkthrough.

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
  ten rounds has two parts, and they should be kept apart in any answer.
  The reproduction: a substantial partial reproduction of the paper. The
  software: the archived workflow passes (tests, regeneration, value
  comparisons) and the named acceptance controls passed; not shown to be
  generally reliable; and none of the five 0.4.0 candidates was
  accepted for release. After round 9 the first author had the Gaussian
  reader narrowed to one calculation per file (27 December 2026); the
  reviewer accepted that in round 10. The fifth candidate (commit
  `1135093`, not pushed) was held in round 10 for three cases in edited
  copies of the real log of C: charge, multiplicity or symmetry number
  read from the title of a job (consent bypassed; S 90.42 in place of
  93.18 cal/mol/K); a fragment of another calculation after the
  frequencies lending a termination, a state or a symmetry number; and
  the two orientation tables reversed, which put the geometry in another
  frame than the normal modes (S 100.24, verified). The corrections of
  those three keep the version number 0.4.0 (a local commit, not pushed)
  and have not been retested. Everything else from round 10 is deferred:
  `audit/BACKLOG_0.4.1.md`. Do not present a backlog item as done. Do not describe the paper as fully reproduced or the software
  as generally validated, and do not describe a correction as verified by
  the reviewer unless `AUDIT.md` says it was retested.
- `MANUSCRIPT.md` Sect. 9 describes the review process; Sect. 5.7 lists
  what the software refuses, what it only warns about, which behaviour
  changed during the review, and what is still not checked. The tests
  cover the cases listed there, not every invalid input; eight times
  during the review a passing suite was followed by new counterexamples,
  from the fifth time on with the agreed acceptance list included. Statements in
  these files about what the software checks describe the cases that were
  tested; do not turn them into "always" or "never".
- The saddle character of the six re-optimised transition-state
  geometries (`MANUSCRIPT.md` Sect. 3.7) is not established: the reviewed
  outputs show no final constrained Hessian analysis. The first author
  decided not to pursue that calculation. Present it as a stated limit of
  the reproduction, not as a pending task or a software defect.
- Computed values agree to the last digit only between runs with the same
  thread settings: default and single-thread runs of the same code differ
  in 156 of 581 values of the stored example, by up to 1.7 × 10⁻¹²
  (`audit/evidence/round6/values_compare.txt`). No printed digit is
  affected. Do not describe such differences as "in the last bit".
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
  The position is counted among the real frequencies only: with
  frequencies [-400, 100, 200], `mode` 2 is the 200 cm⁻¹ mode.
- Psi4 or Gaussian is the user's choice, and neither is the reference for
  the other (`MANUSCRIPT.md` Sect. 5.6, stated by the first author). Psi4
  is what the whole reproduction was computed with, is open source, and is
  the route for anyone without Gaussian. Reading Gaussian output was added
  at the end as an add-on, for people who have Gaussian on a cluster; it
  was run end to end once. `--backend g16` is the default only because it
  writes input files and starts no calculation. Do not present the
  Gaussian route as the main one or the Psi4 route as a fallback, and do
  not present either as equally tested: the library command with Psi4 was
  run end to end on one reaction (ethanol to ethene and water), the
  Gaussian route on one molecule and one reaction.
- A library entry made by `hr1d smiles` or `hr1d rxn` carries a status in
  `species.provenance.json`: verified, partial (a rotor left harmonic;
  needs `--allow-missing` again) or unverified (records that do not name
  their own level of theory, as Psi4 records of earlier versions; needs
  `--accept-unverified`; also a replaced mode given by hand in `meta.json`
  that the normal modes do not confirm). The source records are compared
  with the entry before a species is built and again at a lookup when
  they are present, and a contradiction is refused. In the tree after
  0.3.0 (record schema 3) "verified" means: the records state the entry's
  level, charge, multiplicity, atoms, dihedrals and grid; every number is
  finite; the frequency record holds all 3N − 6 (linear: 3N − 5)
  vibrations; every scan geometry is complete and on the requested grid
  within 0.05°, every scan energy was evaluated at the final geometry of
  its point, and the scan finished; every rotor replaces exactly one
  harmonic mode, and no other assignment that removes a different set of
  frequencies fits the normal modes equally well. After the seventh round
  it also means: the structures of the entry have the atoms, the charge
  and the bonds of its SMILES (bonds from interatomic distances, any atom
  order), the library index, if there is one, does not list the entry's
  directory under another molecule (a directory the index does not list
  is used, as in a library without an index), every scan point has the
  bonds of the frequency structure, a Gaussian frequency log prints
  exactly one energy for its final geometry, and the species file, read
  back, removes the assigned frequencies. After the ninth round the
  whole record of a Gaussian log (structure, energy, charge and
  multiplicity, symmetry number, frequencies and modes) is read from one
  job of a file that holds one calculation, the orientation tables of
  the final geometry agree, and every row of the normal modes names the
  atom at its place. After the tenth round the charge, multiplicity and
  symmetry number are read only from the lines where Gaussian prints
  them (never from a title or an archive entry), and a geometry, energy
  or contradicting state after the frequency section is refused. Bonds that fit the SMILES only under another distance
  criterion, or a missing RDKit, make the entry unverified, not refused.
  The software shows this
  status as "record checks passed"; use those words, and say what is not
  checked (conformer, convergence, method, rotor choice and symmetry
  numbers; stereochemistry, isotopes, bond orders and the spin state are
  not compared with the SMILES). Stereoisomers differ in structure,
  energy and frequencies, so an entry's numbers are those of the isomer
  that was computed; never say that the thermochemistry does not depend
  on the configuration. A scan off its grid is refused;
  an unfinished scan or a rotor without an identifiable mode stops the
  build unless the rotor is left harmonic on request. The same angle
  check applies to Psi4 scans, whose records hold the geometry of every
  point from version 0.4.0 on; a Psi4 scan record written before that has
  no geometries and makes the entry unverified. The
  record cannot show that the calculation behind a record was right.
  When all source records are present, a lookup rebuilds the species in
  memory and uses the stored files only if they are identical; when some
  are absent it stands on the stored record and says so. `meta.json` has
  a closed list of fields; an unknown one, such as `top` on a rotor, is
  refused. Recovery never starts a calculation, and an interrupted Psi4
  run is continued with `hr1d smiles run DIRECTORY`, not by repeating
  `hr1d rxn`. The reasons for a partial or
  unverified status and the warnings of the build are repeated at a
  lookup (shown for the cases tested; a lookup that cannot repeat the
  build repeats what the record holds). Pass such messages on.
- The Gaussian reader takes the method from the route line and reads SCF
  energies (Hartree-Fock and the functionals in
  `hr1d.gaussian.SCF_METHODS`) and MP2 energies. A route it cannot place
  is refused; that includes functionals missing from its list. MP2 may
  be written `MP2`, `UMP2`, `MP2(Full)`, `MP2=Full`, `MP2(FC)` or
  `MP2=(Full,Direct)`; the level of an entry is the keyword as written,
  so `MP2` and `MP2=Full` are different levels. Do not say that every
  unsupported method is refused: the recognition was tested on the
  spellings in `tests/test_review_round8.py` and
  `tests/test_review_round9.py`.
- A Gaussian log file must hold one calculation: one job, or the two
  jobs Gaussian writes for one "Opt Freq" input (an optimisation that
  ended normally, then the frequency job with `Geom=AllCheck`); a scan
  file holds the scan job alone. Everything is read from the last job.
  What that job does not print is missing, not borrowed: no geometry is a
  refusal; no statement of charge and multiplicity makes a library entry
  unverified and is refused by `hr1d g16`. The one thing taken from the
  optimisation is the name of the level, under the conditions in the
  README section "Gaussian log files and SMILES input". Refused: any
  other file with several jobs (appended runs, hand-chained jobs, three
  or more jobs; the message says `one calculation per file`, and the fix
  is one log per calculation), a second route section in a job (also a
  title that starts with `#`), a route that is not closed, two
  orientation tables of the final geometry that are not one structure,
  a normal-mode row that does not name its atom, the two jobs at
  different levels or in different states, `Freq=Numer`, a geometry or
  an energy after the frequency section. A standard orientation
  directly followed by an input orientation of the same structure is
  read in the standard orientation; the reader does not test the frame
  of the normal modes itself. Up to commit
  `b06862f` files with other jobs were read with a note; that was
  withdrawn by decision of the first author, not because such files are
  wrong. These rules were tested on the three retained Opt+Freq logs
  and on made-up files, not on MP2 logs, `Freq=HPModes` logs or other
  Gaussian versions. Do not say the reader detects every damaged file:
  it was tested against the cases in `tests/test_review_round10.py`,
  `tests/test_review_round11.py` and single-line damage
  (`audit/checks/chk10_lines.py`). Known gaps are in
  `audit/BACKLOG_0.4.1.md` (for example: the two jobs are not checked to
  be an optimisation and its own frequency job).
- `hr1d rxn` examines every species before it prepares or starts
  anything: if the library entry of one cannot be used (what a
  collection would refuse outright, for either program), nothing is done
  for the others. A species that only waits for its calculation does not
  stop them, and a stored species whose output files were removed is
  used on its build record, with a note (pass it on). Whether a species
  needs consent (`--accept-unverified`, `--allow-missing`) is known only
  when it is built, so the command can still stop there after starting
  another species. A Psi4 entry with scans still to make needs `step_deg` in
  `meta.json`; complete records without it are still read.
- `hr1d rxn --plan` checks the request and the library with the code of
  the real command and starts nothing. It does not predict whether a
  calculation will succeed.
- On commit `41b1f09` or earlier (package version 0.2.0), `bash reproduce/run_all.sh` removes the
  electronic energy from `examples/data/species_C.json`, and `hr1d
  reaction` then gives a wrong ΔH and ΔG without an error (`AUDIT.md`,
  F1). Check which commit and version the person is on before they run
  it. Version 0.3.0, the commit after `41b1f09` (`8bbe6cd`), holds the
  corrections of the first four review rounds; it also stops some input
  that 0.2.0 accepted (migration table with 0.2.0 as baseline:
  `audit/response_round5.md`, Sect. 6). The corrections of the fifth
  and sixth rounds are version 0.4.0 (decided by the first author on
  27 December 2026): record schema 3, and further input that 0.3.0
  accepted is refused (migration table: `audit/response_round6.md`,
  Sect. 8, which replaces the earlier one; the reviewer's corrections to
  it and the further refusals of the seventh-round corrections are in
  `audit/response_round7.md`, Sect. 8; those of the eighth-round
  corrections in `audit/response_round8.md`, Sect. 7; those of the
  ninth-round corrections, the largest of which is "one calculation per
  file", in `audit/response_round9.md`, Sect. 6; those of the
  tenth-round corrections in `audit/response_round10.md`, Sect. 5). The trees the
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
- `hr1d g16` (logs named by hand) is less strict than the library: it
  applies no frequency scaling unless asked, adds an unmatched rotor as an
  extra mode with a warning, and has no entry to compare the logs with.
  Only SCF and MP2 energies are read from Gaussian logs.
- `--skip-rotors` belongs to `hr1d smiles prepare`, not to `hr1d rxn`.
- A warning from `hr1d` (low mode overlap, a scan that finds a lower
  conformer, a scan that does not close) is information for the user. Pass
  it on; do not suppress it.
