# Changelog and release notes

`hr1d` is a Python package and command-line tool for the 1-D hindered
rotor correction to thermochemistry and transition-state-theory rate
constants. It was written as part of CALCK-REDUX, an independent
reproduction of J. Pfaendtner, X. Yu, L. J. Broadbelt, "The 1-D hindered
rotor approximation", Theor. Chem. Acc. 118, 881–898 (2007),
doi:10.1007/s00214-007-0376-5. The repository is the work of an AI model
(Claude Fable 5.2, in Claude Code) directed by Jim Pfaendtner; see the
notice at the top of [README.md](README.md).

## After 0.4.0 (on `main`, not released, not reviewed)

- **Installation defect in `v0.4.0`, corrected on `main`.** The last line
  of `environment.yml` (`-e . --no-deps`) is not a valid pip requirement,
  so `conda env create -f environment.yml` stopped with `ERROR: Invalid
  requirement` after installing everything except `hr1d` itself. The line
  dates from the first version of the file (29 November 2026); the
  environment used for the work was never created from it, and a fresh
  installation was outside the independent review. Found by the first
  author on 28 December 2026 in a new clone of `v0.4.0` with a new
  environment. Workaround on the tag: `conda activate hr1d`, then `pip
  install -e . --no-deps`. Correction: the line is now `-e .`; pip accepts
  it in a dry run (`Would install hr1d-0.4.0`), and a complete fresh
  installation with the corrected file has not been repeated.
- No change to `src/`, `tests/`, `data/`, `results/` or `pyproject.toml`.
  The tag `v0.4.0` is not moved.

## 0.4.0 (28 December 2026)

Version 0.4.0 is the first version accepted for release by the
independent reviewer. It replaces 0.3.0. The numerical method did not
change: of 593 stored values, four differ from 0.3.0, by at most
2.8 × 10⁻¹⁴ (`audit/evidence/round11/values_compare.txt`). What changed is
how much the software checks before it gives a result, and how much
input it refuses.

### What it does

- Fits a rotor potential, solves the 1-D Schrödinger equation for the
  rotor, and gives q, S, Cv and E for each rotor in place of the harmonic
  mode it replaces; from these, thermochemistry of species and TST rate
  constants of reactions.
- Three reduced moments of inertia from the paper, I(2,1), I(2,2) and
  I(2,3) (the default), and a fourth, two-axis estimate added during the
  review, which is not defined in the paper.
- From a reaction written as SMILES, finds the rotors, prepares the
  quantum-chemistry calculations, and builds a library of species with a
  record of what each was built from (`hr1d rxn`, `hr1d smiles`).

### Principal changes since 0.3.0

- **Library records, schema 3.** A library entry records its level of
  theory, charge, multiplicity, atoms, dihedrals and scan grid, and the
  source records are compared with it when a species is built and again
  at every lookup. A contradiction is refused. An entry is shown as
  "record checks passed", partial or unverified; README, section
  "What 'record checks passed' means", says what that covers and what it
  does not.
- **Scan checks.** The dihedral of every scan point is measured from the
  stored geometry and must be on the requested grid within 0.05°; every
  scan point must have the bonds of the frequency structure; a scan must
  have finished. This applies to Psi4 scans too, whose records hold the
  geometry of every point from this version on.
- **Identity checks.** The structures of an entry must have the atoms,
  the charge and the bonds of its SMILES. Each rotor must replace exactly
  one harmonic mode, with no equally good alternative.
- **`hr1d rxn --plan`** prints what the command would do, with the
  settings in effect, and starts nothing. `hr1d rxn` examines every
  species before it prepares or starts anything.
- **Gaussian log reader, rewritten and narrowed** (next section).
- **Input validation.** Booleans and text are no longer read as numbers;
  `meta.json` has a closed list of fields; a symmetry number must be a
  whole number.
- **Harmonic oscillator at extreme arguments** is computed correctly to
  the last representable number.

### Two ways to get the quantum chemistry

Psi4 or Gaussian is the user's choice; neither is the reference for the
other.

- **Psi4** (open source, in `environment.yml`): `hr1d rxn --backend psi4`
  runs the optimisations, frequencies and scans locally. The whole
  reproduction was computed this way. Tested end to end on one reaction
  (ethanol to ethene and water, B3LYP/6-31G(d)).
- **Gaussian**: `hr1d rxn --backend g16` writes input files and starts
  nothing; you run them where you have Gaussian and `hr1d` reads the
  logs. `hr1d g16` reads logs you name by hand. Tested end to end once,
  with Gaussian 16 Rev. A.03 on one molecule and one reaction at
  UB3LYP/CBSB7. Only SCF and MP2 energies are read.

### The Gaussian input contract: one calculation per file

A Gaussian log file must hold **one calculation**: a single job, or the
two jobs Gaussian writes for one `Opt Freq` input (the optimisation, then
the frequency job with `Geom=AllCheck`). A scan file holds the scan job
alone. Everything is read from the last job. The files `hr1d` prepares
input for satisfy this. If you have a file with several calculations,
split it into one log per calculation.

Within the job, the charge and multiplicity are read only from the line
Gaussian prints for them in the input section, and the rotational
symmetry number only from its line after the frequencies. Text in a
title or an archive entry is not taken for either.

### Migrating from 0.3.0: input that is now refused

Full tables, each row run on the versions it names:
`audit/response_round6.md`, Sect. 8 (baseline 0.2.0), with later additions
in `audit/response_round7.md` Sect. 8, `audit/response_round8.md` Sect. 7,
`audit/response_round9.md` Sect. 6 and `audit/response_round10.md` Sect. 5.
The ones most likely to be met:

| Input | 0.4.0 | What to do |
|---|---|---|
| Gaussian log with several calculations | Refused: `one calculation per file` | One log per calculation |
| Opt+Freq log whose two jobs are at different levels or in different states | Refused | One level per entry; a separate energy with `--energy-log` |
| Frequency job with `Freq=Numer` | Refused | Analytic frequencies |
| Gaussian log of a functional that is not in `hr1d.gaussian.SCF_METHODS` | Refused: method not recognised | Open an issue; there is no override |
| Frequency job that states no charge and multiplicity | Library: unverified, needs `--accept-unverified`; `hr1d g16`: refused | Consent, or rerun |
| Frequency job that prints a geometry or an energy after its frequencies | Refused | See "Known limits" |
| A job title that starts with `#` | Refused | Remove the `#` |
| Library entry of 0.3.0 with its source records | Rebuilt | Nothing |
| Library entry without a build record and without source records | Refused | Put the outputs back and collect again |
| Psi4 scan records written before 0.4.0 (no geometries) | Unverified, needs `--accept-unverified` | Consent, or compute again in a new library directory |
| Psi4 entry with scans still to make and no `step_deg` in `meta.json` | Nothing is started | Add `step_deg` |
| Unknown field in `meta.json` | Refused | Remove it |
| Scan off its grid by more than 0.05° | Refused | Check the scan |

Users of 0.2.0 or of commit `41b1f09` and earlier: see the warning at the
top of the README first.

### Install and verify

```bash
conda env create -f environment.yml
conda activate hr1d
pytest -q
```

In a clone the suite should end with `924 passed, 31 skipped` (the
skipped tests need Gaussian log files that are not distributed). The
package alone, without quantum chemistry: `pip install -e .` (NumPy and
SciPy). `bash reproduce/run_all.sh` rebuilds every table and figure of
the reproduction from the stored data in a few minutes and runs no
quantum chemistry. README, section "Install", is the starting point.

### Known limits

- "Record checks passed" is about the records. It does not show that the
  calculation behind them was right: conformer, convergence, method,
  rotor choice and symmetry numbers are the user's to check, and
  stereochemistry, isotopes, bond orders and the spin state are not
  compared with the SMILES.
- The Gaussian reader was tested on seven Gaussian 16 A.03 logs at
  B3LYP and on made-up files. No real `Freq=HPModes` log, MP2 log or log
  of another Gaussian version has been read.
- The reader relies on the order of Gaussian's orientation tables to
  return the geometry in the frame of the normal modes; it does not test
  the frame itself.
- The first job of an Opt+Freq pair is not checked to be an optimisation
  of the same run.
- A frequency job that itself prints a geometry or an energy after its
  frequency section is refused, although it is one calculation. Whether
  a Gaussian job type that `hr1d` should read does this is not known.
- In `hr1d rxn`, whether a species needs consent is known only when it is
  built, so the command can stop there after starting another species.
- Computed values agree to the last digit only between runs with the
  same thread settings (differences up to 1.7 × 10⁻¹²; no printed digit
  is affected).

The full list, with a suggested test for each item:
[audit/BACKLOG_0.4.1.md](audit/BACKLOG_0.4.1.md). Nothing in it is
implemented.

### Independent review

The work was reviewed by a second AI system (OpenAI Codex) in eleven
rounds, 26 to 28 December 2026. Five 0.4.0 candidates were held; the
sixth, commit `090e8906ca002896071fb96b723e2e318b7e9a1c`, was accepted
for release. The review ran the tests (955 with the local Gaussian logs,
924 and 31 skipped without, under two thread settings), regenerated the
results twice under each setting, compared 593 values with the previous
candidate and with 0.3.0, rebuilt six real library entries and 76
archived scans, and tested the Gaussian reader with files of its own.

Scope of that acceptance: the named controls of a fixed list, in the
supported workflows (one Gaussian calculation per file as `hr1d` prepares
it; Psi4 records written by `hr1d`). It is not a claim that the software
is correct for every input. The release commit adds documentation only
to the accepted commit, and that documentation, this file included, was
not reviewed. Record: [AUDIT.md](AUDIT.md),
[audit/acceptance_round11.md](audit/acceptance_round11.md). A review by
two AI systems is not a review by a human scientist.

### Status of the reproduction of the 2007 paper

Unchanged by this release: a substantial partial reproduction. Some
results are reproduced, some are not, and two discrepancies with the
paper are not explained ([MANUSCRIPT.md](MANUSCRIPT.md), Sects. 1, 3, 4
and 7). The saddle character of six re-optimised transition-state
geometries is not established; that is a stated limit.

## 0.3.0 (26 December 2026)

Commit `8bbe6cd`. The corrections of the first four review rounds. A
species without an electronic energy is an error in a reaction (0.2.0
took it as zero and gave a wrong ΔH and ΔG without a message after
`reproduce/run_all.sh`); `pressure` and `unit` are read from species
files; a rotor names the mode it replaces; library records of schema 2.
Migration table with 0.2.0 as baseline: `audit/response_round5.md`,
Sect. 6, replaced by `audit/response_round6.md`, Sect. 8.

## 0.2.0 and earlier

Commit `41b1f09` and before. Do not use for `hr1d reaction` after
`bash reproduce/run_all.sh` without reading the warning at the top of
the README. History: [PROGRESS.md](PROGRESS.md).
