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

> **Independent review: version 0.4.0 accepted for release.** An
> independent review of this repository (OpenAI Codex, eleven rounds,
> 26 to 28 December 2026) found errors in the text and defects in the
> software, which were corrected round by round. Its final assessment has
> two parts. The reproduction: a substantial partial reproduction of the
> 2007 paper, not a full one. The software: version 0.4.0 at commit
> `090e890` was accepted for release against a fixed list of acceptance
> controls ([audit/acceptance_round11.md](audit/acceptance_round11.md)).
> That is not a statement that the software is correct for every input:
> the controls are named cases, and the known limits are listed in
> [CHANGELOG.md](CHANGELOG.md) and
> [audit/BACKLOG_0.4.1.md](audit/BACKLOG_0.4.1.md). The reviewer examined
> the accepted commit; the release notes, the changelog and the other
> documentation changes made after it were not reviewed.
> See [AUDIT.md](AUDIT.md). One defect matters to anyone who runs the
> commands below on the committed versions up to and including `41b1f09`.
> It is corrected from version 0.3.0 on (the commit after `41b1f09`; check
> `pyproject.toml` or `hr1d.__version__`). Versions 0.3.0 and 0.4.0 also
> stop some input that earlier versions accepted; the migration table,
> with 0.2.0 as its baseline, is in `audit/response_round6.md`, Sect. 8.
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
| [CHANGELOG.md](CHANGELOG.md) | Release notes: what changed in each version, what is newly refused, known limits |
| [CLAUDE.md](CLAUDE.md) | Guide for AI assistants: open a clone in Claude Code (or another coding assistant) and ask it how to install and use the code, or where any number came from |

## Install

You need `git` and a conda installation (Miniforge or Miniconda). Nothing
else has to be installed beforehand: the environment brings Python 3.11,
NumPy, SciPy, RDKit, Psi4 1.11 and geomeTRIC 1.1.1.

```bash
git clone https://github.com/pfaendtner/calck-redux.git
```

```bash
cd calck-redux
```

```bash
conda env create -f environment.yml
```

```bash
conda activate hr1d
```

```bash
pytest -q
```

The tests take a few minutes (three to seven in the recorded runs,
`audit/evidence/round11/tests_after.txt`) and should end with a line such as
`924 passed, 31 skipped`. The skips are expected: those tests read
Gaussian log files that are not in the repository. Every command below is
run from the `calck-redux` directory with the `hr1d` environment active.

Tested on one platform only: macOS on Apple silicon (arm64), Python 3.11,
Psi4 1.11, with the environment above (`environment.lock.yml` is the exact
export). Installation on Linux or Windows has not been tested here, and a
fresh installation was not part of the independent review.

**If you cloned the tag `v0.4.0`:** `conda env create` ends with
`ERROR: Invalid requirement: -e . --no-deps`. The environment is complete
except for `hr1d` itself. Activate it and run `pip install -e . --no-deps`
in the clone; nothing else is affected. The first author found this on
28 December 2026 in the first fresh installation of the release (a new
clone and a new environment on the platform above); after that one
command the test suite, the stored example, the regeneration and the
Psi4 example reaction of this section ran as described. `environment.yml`
on `main` is corrected, and the first author reports that a fresh
installation with the corrected file works (his output was not kept).
The steps he ran are in `examples/05_fresh_install_check.md`, an addendum
added for clarity.

### Which program does the quantum chemistry?

`hr1d` needs an optimised structure with frequencies and one relaxed
torsional scan per rotor. You choose where they come from:

| You have | Install | Use |
|---|---|---|
| No Gaussian | the conda environment above (it includes Psi4 and geomeTRIC) | `--backend psi4`: the calculations run on your machine |
| Gaussian, on this machine or a cluster | the conda environment above, or `pip install -e ".[smiles]"` | `--backend g16` (the default): `hr1d` writes the inputs and a batch script, you run them, `hr1d` reads the logs |
| Log files or scan tables you already made | `pip install -e .` (NumPy and SciPy only) | `hr1d g16`, `hr1d species`, `hr1d reaction` |

If you have no Gaussian, install the conda environment, not the pip
package alone: Psi4 is not installed by pip. `--backend g16` is the
default only because it starts no calculation. Neither program is the
reference for the other (`MANUSCRIPT.md`, Sect. 5.6).

The reproduction of the 2007 paper was computed with Psi4 through the
scripts in `qm/` (`qm/driver.py`) and analysed with the scripts in
`reproduce/`. The SMILES commands described next are a separate workflow
built on the same package and the same Psi4 settings; they were not used
to produce the paper's tables.

### What the SMILES commands do by themselves, and what they leave to you

`hr1d smiles` and `hr1d rxn` take SMILES strings. For each molecule they

1. build a starting structure: RDKit embeds up to 30 conformer candidates,
   minimises each with a force field (MMFF, or UFF where MMFF has no
   parameters) and takes the one of lowest force-field energy. Fewer than
   30 may be produced, and a minimisation that did not converge is still
   ranked. This is a starting point for the optimisation, not a search
   for the lowest conformer at the quantum-chemical level;
2. propose the internal rotors: every single bond that is not in a ring
   and whose two atoms each carry at least one other atom, except bonds
   to a linear (sp) centre;
3. give each rotor a symmetry number from the equivalence of the atoms
   attached at each end (ethane 3, toluene 6);
4. take the charge from the SMILES and the multiplicity from its radical
   electrons (singlet, or doublet for one radical centre);
5. optimise the structure, compute the frequencies and scan every rotor
   over 360° with all other coordinates relaxed (Psi4 runs these, or
   Gaussian inputs are written for you to run);
6. match each rotor to the one harmonic mode it replaces, from the normal
   modes.

The rotors found in step 2 are candidates, and the rule is deliberately
simple. It does not know chemistry: it proposes the C–N bond of an amide
and the central single bond of a conjugated diene, which have high
barriers and may be poor one-dimensional rotors, and it cannot tell
whether two rotors are strongly coupled. Neither the bond order nor the
neighbour count establishes that a torsion is separable, that its
symmetry number is right for the conformer at hand, or that the spin
state is the one you want. Look before you compute:

```bash
hr1d smiles show "CCO"
```

lists the rotors with their atom numbers and symmetry numbers, before any
quantum chemistry and without writing a file. To leave a proposed rotor
as a harmonic oscillator, prepare the species yourself and name the
rotors to skip by their number in that list:

```bash
hr1d smiles prepare "CCO" --lib mylib --backend psi4 --skip-rotors 2
```

`--skip-rotors` belongs to `hr1d smiles prepare`. `hr1d rxn` has no such
option: it takes the rotors of an entry that is already in the library,
and all proposed rotors for a molecule that is not.

Not automatic, and yours to supply or judge: a transition state (from
your own calculation, as a species file); a conformer search at the
quantum-chemical level (you are warned if a scan finds a lower conformer
than the optimised one); the external symmetry number when the geometry
alone does not give it; and whether a one-dimensional rotor is a fair
model of each torsion.

### Defaults

Read this table before the first command that starts a calculation.

| Setting | Default | Note |
|---|---|---|
| Program (`--backend`) | `g16` | Writes Gaussian inputs and starts no calculation. `psi4` computes on your machine as soon as the command is given |
| Level (`--method`, `--basis`) | B3LYP, CBSB7 | The level of the 2007 paper; CBSB7 is 6-311G(2d,d,p). A smaller basis such as `"6-31G(d)"` is much faster for a first try |
| Scan step (`--step`) | 30° | 13 points per rotor (12 constrained optimisations); the step must divide 360 and lie between 1° and 120° |
| Frequency scaling (`--scale`) | `auto` | The Scott and Radom factors (S 1.0015, E and Cv 0.9989, ZPE 0.9806) **only** at B3LYP/CBSB7. At any other level `auto` means no scaling. `none` and `b3lyp-cbsb7` set it by hand |
| Reduced moment of inertia | I(2,3) | Not an option of the SMILES commands |
| Standard pressure | 1 bar | A species file may give another (`pressure`, in Pa) |
| Temperatures (`-T`) of `hr1d rxn` | 298.15, 500 and 1000 K | |
| Threads for Psi4 (`--threads`) | 4 | |
| Library directory (`--lib`) | `hr1d_lib` | One directory per species; see below |

These apply to a species when it is first made. A species that is already
in the library keeps the settings it was made with, and a command that
asks for the same molecule with another program, level or step is
refused, not recomputed: use another `--lib` for another set of settings.

`hr1d g16`, which reads Gaussian log files you already have, is a
different command with its own default: `--scale none`. It applies the
Scott and Radom factors only if you ask (`--scale b3lyp-cbsb7`).

### A first reaction with Psi4

To see what a command would do without writing or starting anything, add
`--plan`:

```bash
hr1d rxn "CCO>>C=C.O" --backend psi4 --method b3lyp --basis "6-31G(d)" --lib lib_psi4 --species -T 298.15 600 --plan
```

It prints the settings in effect, the rotors of every species with their
atom numbers and symmetry numbers, and for every species whether a
calculation would start. A request that cannot be carried out (a scan
step that is not usable, an unknown scale request, a library entry of
another program or level) is refused here with the message the real
command would give. The plan looks at the request and at what the library
holds; it does not predict whether a calculation will succeed. Each
`next:` line speaks of one species. The reaction is then looked at as a
whole: if the library entry of one species cannot be used (the line says
why), nothing is prepared and no calculation is started for the others
either, and a line `reaction: no calculation is started for any species`
says so. "Cannot be used" means what a collection of the entry would
refuse outright, for records of either program: a `meta.json` that
cannot be used, records that contradict the entry or each other, an
output file that cannot be read, results without the species or the
frequency record they would belong to. A species that only waits for
its calculation does not hold the others back, and neither does a stored
species whose output files were removed: it is used on its build record,
with a note, as a lookup uses it. One thing this look ahead does not
cover: whether a species needs your consent (`--accept-unverified`,
`--allow-missing`) is known only when it is built, so the command can
still stop at such a species after it has prepared or started another. The
same lines are printed (marked `# plan:`) at the start of a real run,
before Psi4 is called. The real run is the same command without `--plan`:

```bash
hr1d rxn "CCO>>C=C.O" --backend psi4 --method b3lyp --basis "6-31G(d)" --lib lib_psi4 --species -T 298.15 600
```

This example sets the basis to 6-31G(d) so that it finishes in minutes.
Because the level is then not B3LYP/CBSB7, **no frequency scaling is
applied** (the plan says so). On the laptop named above it took about 20
minutes with 8 threads. While it runs, Psi4 prints one line per scan
point. It is finished when the tables of H, S, G, Cp and of ΔH, ΔS, ΔG,
Kp, Kc have been printed; before them, a line per species gives its
status, for example `# status: CCO: record checks passed (status:
verified)`. Lines starting with `# note:` are warnings about the
chemistry or the records (for ethanol at this level: a scan finds a
conformer 0.30 kcal/mol below the optimised structure). Read them; the
calculation is not stopped for them.

### Prepare, run, collect: the steps one at a time

`hr1d rxn` does everything for species that are missing. The same steps
can be taken singly, which is the way to inspect or change the rotors
first:

| Step | Command | What it does |
|---|---|---|
| prepare | `hr1d smiles prepare "SMILES" --lib DIR --backend psi4` (or `g16`) | Writes the entry (`meta.json`; for Gaussian also the input files and a batch script). Starts no calculation |
| run | `hr1d smiles run DIR/NAME` | Psi4 entries only: checks the entry and the records already there (an entry that `collect` would refuse is refused here, before Psi4 is set up), runs what is not yet there (optimisation and frequencies, then each scan), then collects. For Gaussian entries you run the jobs yourself (`run_g16.sh`) |
| collect | `hr1d smiles collect DIR/NAME` | Reads the records, checks them and writes `species.json` with its build record. Starts no calculation |

An interrupted Psi4 run keeps the pieces it finished (the frequency
record, and every scan that was completed). Repeating `hr1d rxn` does
**not** continue it: once an entry holds results, `rxn` starts no
calculation there and tells you so. Resume with

```bash
hr1d smiles run lib_psi4/NAME
```

where `NAME` is the directory the message names; finished pieces are
kept and only the missing scans are computed. Then repeat the `rxn`
command.

### With Gaussian

Use a separate library directory for each program; a library entry holds
the records of one program only.

```bash
hr1d smiles prepare "CCO" --lib lib_g16 --name ethanol
```

writes `ethanol_optfreq.gjf`, one `ethanol_scanK.gjf` per rotor and
`run_g16.sh` (a batch script; edit its module line for your cluster) into
`lib_g16/ethanol`. `hr1d` never submits or runs Gaussian. Run the jobs,
leave the `.log` files in that directory, then

```bash
hr1d smiles collect lib_g16/ethanol
```

`hr1d rxn ... --lib lib_g16` (the default backend) does the same for
every species of a reaction: the first time it writes the inputs and
stops; once the logs are there it reads them and prints the tables.

One calculation per file. `hr1d` reads a Gaussian log that holds one job,
or the two jobs Gaussian writes for one "Opt Freq" input (the
optimisation, then the frequency job that continues it); the input files
that `hr1d` prepares give exactly these. From the pair it takes the
structure, the energy, the charge and multiplicity, the symmetry number
and the normal modes from the frequency job alone; what that job does
not print is missing and is not filled in from the optimisation. A file
with any other combination of jobs is refused, and a scan file must hold
the scan job alone ([Use](#use) has the details).

For Gaussian logs that were not made this way, `hr1d g16` builds a
species file from one Opt+Freq log and one scan log per rotor, with the
rotor symmetry numbers given by you (see [Use](#use)). It applies the
same checks to each file but keeps no library record: there is no stored
level of theory or rotor definition to compare the logs with, so what the
files are is on your word.

### What "record checks passed" means

Every library species has a status, stored as a word in
`species.provenance.json` and shown in words when the species is built or
used.

- **record checks passed** (stored as `verified`). The structures in the
  entry have the atoms, the charge and the bonds of its SMILES (bonds are
  found from interatomic distances; the atom order is free), and the
  library index, where there is one, does not list the entry's directory
  under another molecule (a directory the index does not list at all is
  found by its own `meta.json`, as in a library without an index).
  The records name the level of theory, charge, multiplicity, atoms,
  dihedrals and scan grid of the entry; every number is finite; the
  frequency record holds the complete set of vibrations and one final
  energy, and in a Gaussian log all of it is read from the frequency job,
  whose orientation tables agree with each other and whose normal-mode
  rows name the atoms of the structure; every scan geometry is on its grid and has the bonds of the
  frequency structure, and every scan energy belongs to its final
  geometry; each hindered rotor replaces one harmonic mode that the
  normal modes single out, and the species file, read back, removes
  those frequencies.
- **incomplete** (`partial`): a rotor was left harmonic at your request
  (`--allow-missing`), because it has no usable scan or no mode could be
  singled out for it. Needs `--allow-missing` each time it is used.
- **not verified** (`unverified`): something the checks need is not in
  the records and rests on your word (`--accept-unverified`), for example
  a mode named by hand, records of an earlier version (below), or a
  structure whose bonds agree with the SMILES only under another distance
  criterion than the usual one.

None of these says that the calculation was right for your purpose. The
conformer, the convergence, the method and basis, the rotor symmetry
numbers and the choice of rotors are not checked and are yours to judge.
Stereochemistry (cis/trans, R/S), isotopes, bond orders and the spin
state are not compared with the SMILES: two stereoisomers are the same
entry as far as these checks can tell, and a SMILES that names
stereochemistry or an isotope gives a note saying so. This matters:
stereoisomers can differ in structure, energy and vibrational
frequencies, so the thermochemistry of an entry is that of the isomer
that was actually computed, and the note cannot tell you which one that
is. Check the structure yourself when the configuration matters.
The checks compare records with each other and with the entry; they are
not a defence against records that were deliberately made to agree.

### If something stops

| What you see | What it means | What to do |
|---|---|---|
| `Not all species are available yet` after a Gaussian `rxn` | Inputs were written; the jobs have not been run | Run them, then repeat the command |
| `the Psi4 calculation in ... is not complete` | A Psi4 run was interrupted | `hr1d smiles run` on the directory named, then repeat |
| `... computed with different settings` | The library holds this molecule at another level, step or program | Use another `--lib` |
| `the normal modes fit two modes equally well` | No single mode can be named for a rotor | Name it in `meta.json` (`"mode"`, then `--accept-unverified`), or leave the rotor harmonic (`--allow-missing`) |
| `whether the structure is the molecule ... is not established` | The bonds found from the distances fit the SMILES only under a tighter or looser criterion than the usual one | Look at the structure; `--accept-unverified` if it is the molecule |
| `holds no geometries` (Psi4 scan of version 0.3.0 or earlier) | The scan stored its energies but not its structures, so its angles cannot be measured | `--accept-unverified`, or compute the entry again in a new `--lib` |
| `does not state its level of theory` (Psi4 records of version 0.2.0) | The records do not say what they are | as above |
| `is not used: ...` for a Gaussian log | The file is incomplete or inconsistent (the message says where) | Rerun that job; a damaged file is never repaired or partly used |
| `the structure is not the molecule ...`, `the atoms listed ... are not those of ...` or `index.json of the library records ... as ...` | A structure or the library index contradicts the SMILES of the entry | The entry is not used. Find out which is right; prepare the molecule again in a new `--lib` if in doubt |
| `energies are printed for the final geometry` | A Gaussian frequency log holds more than one final energy of the kind the route asks for | Rerun the job, or split the file so that it holds one calculation |
| `hr1d reads one calculation per file` | The log holds several jobs that are not the optimisation and frequency job of one "Opt Freq" input: runs appended to one file, jobs chained with `--Link1--`, three or more jobs | Give each calculation its own log file. Up to the fourth 0.4.0 candidate such files were read, with a note |
| `starts a second route section` | A job of the log holds two route sections: a second calculation begins without the line that ends the first, or the title of the job starts with `#` | Split the file; if it is the title, remove the `#` from it |
| `after its frequency section` | A frequency job prints a geometry, an energy or another statement of charge and multiplicity after its frequencies. Often a piece of another calculation was appended to the file; the reader cannot tell where the lines come from | If another calculation was appended, give each its own log file. A job type that itself prints such output after its frequencies is not read |
| `the route section ... is not closed` | The route is not followed by the dashed line that ends it | The file is damaged; rerun the job |
| `do not describe the same structure` | The input and the standard orientation printed for the final geometry are not two views of one structure | The file is damaged or was edited; rerun the job |
| `a row of the normal-mode displacements for atom ... is expected` or `must hold N finite numbers` | A row of the normal modes is missing, repeated, out of order, or does not name the atom of the structure at its place | The file is damaged; rerun the frequency job. Rows are not put back in order |
| `the line that names the table ... is not in front of it` | A coordinate table has lost its title line | The file is damaged; rerun the job |
| `prints no geometry of its own` | The frequency job (or the job that printed the energy) holds no structure; the structure of the optimisation in front of it is not taken for it | Rerun the frequency job, or give the log of the job that holds both |
| `continues the job before it (Geom=AllCheck) but states ...` | The frequency job and the optimisation it continues state different charges or multiplicities: the file contradicts itself | The file is not used; rerun the job |
| `jobs at different levels of theory in one file are not read` | The optimisation and the frequency job of one log are at two levels | Give each calculation its own log file |
| `does not state its charge` after `cannot be verified` (Gaussian) | The frequency job itself states no charge and multiplicity; an earlier job's statement is not taken for it | `--accept-unverified` if you know the state, or rerun the job |
| `the level of theory of the frequency job is not established` | The frequency job continues another job, the two are named differently, and they do not both print the method and basis they used | `--accept-unverified`, or rerun |
| `the file holds N jobs` for a scan | A scan log with a second job in it | Give the scan job its own file |
| `declares no scan step (step_deg)` | A Psi4 entry in which scans are still to be made has no step in `meta.json` | Add `"step_deg"` (30 is the default of `prepare`) |
| `reaction: no calculation is started for any species` | The library entry of one species of the reaction cannot be used | Repair or move that entry, or use another `--lib`; nothing was prepared or computed for the other species |
| `source records not present ...; the species is taken on its build record` | A note, not a refusal: the output files a stored species was built from are no longer in its entry, and the species is used as its record describes it | Nothing, if you removed them on purpose. Put the files back to have the species checked against them again |
| `the route names the method ..., which hr1d does not recognise` or `no method is named in the route` | The Gaussian reader knows Hartree-Fock, a list of density functionals and MP2, and refuses a route it cannot place. A functional that is not on the list, and a semi-empirical method, are refused too | Only SCF and MP2 energies are read (list: `hr1d.gaussian.SCF_METHODS`) |
| `holds scan record(s) for which meta.json names no rotor` | A rotor was removed from `meta.json` while its scan is still in the entry | Restore the rotor, or move the scan file out if the rotor is meant to stay harmonic |

Records made by earlier versions are never upgraded silently. A build
record of version 0.3.0 is rebuilt from its source records when they are
present and refused when they are not.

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

### Gaussian log files and SMILES input

From your own Gaussian logs (one Opt+Freq log, one relaxed-scan log per
rotor; the rotor symmetry numbers are yours to give; no frequency scaling
unless `--scale b3lyp-cbsb7`):

```bash
hr1d g16 mol_optfreq.log --scan mol_scan1.log mol_scan2.log --sigma 3 1 -o mol.json
```

What a log file may hold: one calculation. Three kinds of file are read:

- a file with **one job** (a frequency job, or a single point for
  `--energy-log`);
- a file with the **two jobs of one "Opt Freq" input**: an optimisation
  that ended normally and printed no frequencies, then the frequency job
  Gaussian starts from it, whose route says `Geom=AllCheck`;
- for a scan, a file with the **scan job alone**.

Other files with several jobs are refused with `hr1d reads one
calculation per file`: runs appended to one file, jobs chained with
`--Link1--` that are not that pair (`Geom=Check`, a new structure, a
single point after the frequencies), three or more jobs, two frequency
jobs. One exception is known: the reader does not check that the first
job of a pair is an optimisation of the same run, so a file with another
job that ended normally without frequencies, followed by a
`Geom=AllCheck` frequency job, is read as a pair
(`audit/BACKLOG_0.4.1.md`, item 3). Split such a file into one log per calculation. This is narrower
than the fourth 0.4.0 candidate, which selected the last frequency job
of any file and passed over the others with a note; the rules that
needed (where a job ends when a line is missing, what a chain of jobs
carries from one to the next) were found wanting in three rounds of the
review, and the first author decided to read less (27 December 2026).

How the jobs are told apart. A job ends at Gaussian's termination line;
a line that starts a new run or job step starts a new job. A job has one
route section, read over as many lines as it has, up to the dashed line
that closes it. A second line that starts with ` #` in the same job is a
second route section, and the file is refused (a title that starts with
`#` looks the same and is refused with it; lines of the archive entry at
the end of a job are not counted). A route that is not closed is
refused.

What is read, in the pair from the frequency job only: the structure,
the energy, the charge and multiplicity, the rotational symmetry number,
the frequencies and normal modes, and whether the job ended normally.
The charge and multiplicity are read from the line Gaussian prints for
them in the input section of the job (after the route and the title,
before the first geometry), and the symmetry number from its line after
the frequencies. The same words in the title of the job, inside a longer
line or in the archive entry are not read. (An archive entry that
holds what only a calculation prints, such as a geometry table, an
energy or a statement of charge and multiplicity on a line of its own,
is not ignored: the file is refused.) A frequency job that prints a
geometry, an energy or a different statement of charge and multiplicity
after its frequencies is refused: those lines belong to another
calculation.
Nothing is filled in from the optimisation: a frequency job without a
geometry is refused, and one that does not state its charge and
multiplicity is refused by `hr1d g16` (the library asks for
`--accept-unverified`). The one thing taken from the optimisation is the
*name* of the level, when both jobs name the same method and either the
same basis set or two names of a basis set that both print alike (CBSB7
and 6-311G(2d,d,p)). If the two jobs state different charges or
multiplicities, or are at different levels, the file is refused.

The structure is that of the last evaluation before the frequencies.
Gaussian prints the tables of one evaluation together, the input (or
Z-matrix) orientation and then the standard orientation, so an input or
Z-matrix table opens a new evaluation, and so does a standard table
that follows a standard table or an energy. Of the one or two tables of
the last evaluation the standard orientation is returned (the frame of
the normal modes); a job that prints none (NoSymm) gives the input or
Z-matrix orientation. Two tables must be two views of one structure: if
an atom is more than 0.00005 Å from its place after the best rotation
and shift, the file is refused. A standard orientation directly followed
by an input orientation of the same structure (the reversed order,
within the same limit and with no energy between them) is read as one
evaluation and returned in the standard orientation. A table of another
structure from an earlier evaluation is not returned. The reader does
not test the frame of the normal modes itself; it relies on these rules
(`audit/BACKLOG_0.4.1.md`, item 7).

The normal modes are checked row by row. Each row must carry the number
and the atomic number of the atom at its place (and the coordinate
number in the `Freq=HPModes` layout) and one finite value for every
coordinate of every mode of its block; each block must hold one row per
atom (three in the high-precision layout). A missing, repeated,
exchanged or malformed row is refused; rows are not put back in order.
A file with both layouts must give the same frequencies in both.
Frequencies by numerical differentiation (`Freq=Numer`) are refused, and
so is a job with a geometry or an energy between two frequency sections
(`Opt=CalcAll`).

These rules were tested on the three retained Opt+Freq logs and on
made-up files (`tests/test_review_round9.py`,
`tests/test_review_round10.py`, `tests/test_review_round11.py`), and by damaging every line of those
logs in turn (`audit/checks/chk10_lines.py`). They were not tested on
logs of other Gaussian versions, on a real `Freq=HPModes` log or on MP2
logs, of which none is at hand.

A log is used only if the job that is read ended normally, states its charge
and multiplicity, prints exactly one energy for its final geometry, and,
for a scan, every point has a whole geometry on the requested grid and
one energy evaluated at that geometry. Only SCF (Hartree-Fock and the
density functionals the reader knows by name) and MP2 energies are read.
The method is taken from the route of the job: a route whose method the
reader does not recognise is refused, and so is a log that prints an
energy of another correlated or composite method; this recognition was
tested on the spellings listed in `tests/test_review_round8.py` and
`tests/test_review_round9.py`, not on every route Gaussian accepts. MP2
may be written `MP2`, `UMP2`, `ROMP2`, `MP2(Full)`, `MP2=Full`,
`MP2(FC)` or `MP2=(Full,Direct)`; the level of a library entry is the
keyword as written, so an entry prepared with `--method "MP2=Full"` is
compared with a route that says `MP2=Full`, and `MP2` and `MP2=Full` are
different levels. The MP2 energy is the value after `EUMP2`, with any
spacing around the `=`. `--energy-log` takes the energy from another
log: the job of that file that printed the energy must itself end
normally, state the charge and multiplicity of the frequency job, and
print exactly one final energy; if its structure differs from the
frequency structure, a note says so.

From SMILES: see [Install](#install) above for the commands
(`hr1d smiles show`, `prepare`, `run`, `collect`, and `hr1d rxn`), their
defaults and what they decide for you, and
`examples/04_gaussian_and_smiles.md` for a worked example. They need
RDKit.

The two routes have not been tested equally (`MANUSCRIPT.md`, Sect. 5.6).
The library command with Psi4 was run end to end on one reaction (ethanol
to ethene and water, B3LYP/6-31G(d)). The Gaussian route was run end to
end once, with Gaussian 16 (Rev. A.03) on structure C and reaction B at
UB3LYP/CBSB7; no other level, version or molecule was tested. There,
rotor entropies agree with the Psi4 route within 0.012 cal/mol K and the
reaction enthalpy within 0.01 kcal/mol
(`results/tables/gaussian_check.md`).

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
was built from. When the source records are present, a stored species is
used only if building it again from them gives the same file and the same
record; otherwise it is rebuilt, or refused. When they have been removed
(all of them, or some, with those that remain unchanged), the species is
used on its build record and a note says so; `hr1d rxn` does the same.
A species file without a whole build record of its own entry is refused. What its status means, and
what it does not, is described under
[What "record checks passed" means](#what-record-checks-passed-means);
what the software refuses or only warns about is listed in
`MANUSCRIPT.md`, Sect. 5.7.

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
repository (CITATION.cff). Version 0.4.0 is archived on Zenodo:
[doi:10.5281/zenodo.25714681](https://doi.org/10.5281/zenodo.25714681)
(the source tree of the tag `v0.4.0`; the DOI was registered after the
tag, so the archived README still says there is none). The paper and its Supplementary Information are
© Springer-Verlag 2007 and are not included here; get them from the publisher
at https://doi.org/10.1007/s00214-007-0376-5.
