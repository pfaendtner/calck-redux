# Provenance

How every result in this repository was produced, and from what.

## 1. Sources of information

| Used | Not used / not available |
|---|---|
| The published article (Theor. Chem. Acc. 118, 881, 2007), text and tables, read from the publisher PDF supplied by the first author (© Springer-Verlag 2007; not included in this repository, see https://doi.org/10.1007/s00214-007-0376-5). | The Supplementary Information was not available while the scans, tables and figures for structure C and TS A were made, and no quantum-chemistry calculation, scan or figure uses it. It was supplied by the first author on 2026-11-30 at 05:10 (PROGRESS.md). Finished after that: the lower rotamer of TS B (search started at 05:02, results 06:31–07:49; its panel of Fig. 4, `examples/data/species_TSB.json`, the reaction example) and the Gaussian 16 cross-check (2026-12-02). No input of those calculations comes from the SI; that they finished later cannot by itself prove that knowing the SI had no influence on choices made afterwards. Generating the Gaussian 16 scans does not use the SI; comparing them with the SI potential (`gaussian_check.py`) does, by construction. The SI's Fourier coefficients and reference energy (typed into `reproduce/paper_values.py`) are used in two scripts: `reproduce/si_fourier_check.py`, which compares them with this work's and recomputes Tables 2 and 3 from them, including a fit of the reduced moment to the printed entropies; and `reproduce/gaussian_check.py`, which compares them with the Gaussian 16 potentials. `audit/checks/chk1.py` and `chk3.py` use them too. Statements in MANUSCRIPT.md that rest on the SI are marked there. The SI is on the publisher's page for the article. |
| Physical constants: CODATA values in `src/hr1d/constants.py` | The original codes Calctherm and Calck |
| Scott & Radom scale factors as quoted in the paper | Gaussian 03 and any original input/output files or geometries |
| Standard basis-set definitions shipped with Psi4 | East & Radom (1997), cited for Fig. 8: for the reproduction of the 2007 paper only the numbers quoted in the 2007 paper were used. (That paper was later reproduced separately; see section 8.) |

Numbers transcribed from the 2007 paper live in `reproduce/paper_values.py`
(one test, `tests/test_core.py::test_paper_table2_harmonic_columns`, repeats
five rows of Table 2). They play three different roles:

* **Declared inputs.** The stationary reduced moments printed in the paper,
  31.1 and 14.1 amu Å², are used as the moment in this work's Table 2
  (`table2_fig6_step_size.py`) in place of this work's own 31.0 and 14.1,
  and the Table 3 moments (4, 10, 14.1, 20, 21) are the paper's. The
  Scott–Radom scale factors are taken as quoted in the paper.
  `build_examples.py` computes its moments from this work's geometry.
* **Comparison targets.** Everything in a "paper" column.
* **Values inferred from targets.** The 46.7 cm⁻¹ of
  `table2_harmonic_reference.md` (from the printed entropies) and the
  moment fitted to the printed 4–3 entropies in `si_fourier_check.md`.

Three tables are computed from transcribed values on purpose and say so:
`si_fourier_check.md` (the SI coefficients), `table2_harmonic_reference.md`
(the frequencies quoted in the paper) and the SI columns of
`gaussian_check.md`.

## 2. Software

| Component | Version | Role |
|---|---|---|
| Python | 3.11 | |
| NumPy / SciPy / Matplotlib | see `environment.lock.yml` | numerics, plots |
| Psi4 | 1.11 | all electronic-structure calculations of the main reproduction (the Gaussian 16 cross-check below is separate) |
| geomeTRIC | 1.1.1 | geometry optimisation, constrained scans, saddle-point searches |
| `hr1d` | this repository | the 1-DHR method |
| Gaussian 16 | Rev. A.03 (macOS, Intel build under Rosetta) | cross-check only: structure C and reaction B at UB3LYP/CBSB7, `data/g16/`, `reproduce/gaussian_check.py`. No reproduced number of the paper depends on it. The first author's licensed copy, installed locally on 2026-12-02 |

Hardware: one Apple M5 laptop (10 cores, 24 GB), macOS (Darwin 25.6). No
cluster or cloud compute was used.

## 3. Differences from the paper's computational protocol

| Paper (2007) | This work | Expected effect |
|---|---|---|
| Gaussian 03 | Psi4 1.11 for the reproduction; Gaussian 16 for the cross-check only | not separated from the other differences in this table |
| Exact two-electron integrals | Density fitting (`scf_type df`, default auxiliary bases) | ~0.01 kcal/mol on relative conformational energies |
| B3LYP as defined in Gaussian (VWN functional III) | Psi4 `b3lyp` (VWN1-RPA variant, the same definition Gaussian uses) | none |
| CBSB7 basis | 6-311G(d,p) on H, C, O; 6-311G(2d) on Cl (176 basis functions for C4H7Cl2), assembled in `qm/driver.py` | should be identical to CBSB7 for these elements |
| Gaussian default integration grid | Psi4 default (75 radial, 302 angular) | small |
| Gaussian Berny optimiser, default criteria | geomeTRIC, TRIC coordinates, `convergence_set GAU`; Psi4's own optimiser (optking, RS-I-RFO) for the constrained saddle searches of Fig. 4 (`qm/reopt_ts_point.py`) | small where both converge to the same stationary point; an optimiser can end on another branch (HF/3-21G, MANUSCRIPT 3.3) |
| `ModRedundant` relaxed scans | rigid rotation of the top by one step, then optimisation with the dihedral frozen | the same kind of scan; the path followed can differ where a second coordinate has more than one well |
| MP2, frozen core (Gaussian default) | Psi4 density-fitted MP2 (`mp2_type df`, `freeze_core true`) | small |
| 1° scans as the reference for the step-size study | finest scan affordable on a laptop; see RESOURCES.md and MANUSCRIPT.md | discussed in the manuscript |

Unrestricted wavefunctions are used for all radicals (doublets).

## 4. From calculation to number

In the main workflow, every Psi4 job that uses the ordinary optimiser is
run through `qm/driver.py`; the constrained saddle searches (`qm/reopt_ts_point.py`)
use Psi4's own optimiser and write their ledger line through
`driver._ledger`. The driver writes

* a JSON record in `data/` (geometry, energy, method, basis, per-point wall time),
* one line in `resources/compute_ledger.jsonl` (job name, kind, method, basis,
  number of energy+gradient evaluations, wall and CPU seconds, threads, time stamp).

Raw Psi4 output files are written to `qm/runs/` and are not committed (size);
they are regenerated by the commands in section 6.

| Data file(s) | Produced by | Content |
|---|---|---|
| `qm/inputs/C_guess_*.json` | `qm/build_structures.py` (hand-built Z-matrices) | starting geometries for structure C |
| `qm/inputs/TSA_guess.json` | typed by hand (four-membered C–O–O–H ring with two methyl groups); committed as is | starting geometry for TS A |
| `qm/inputs/TSB_guess.json` | the optimised structure C with the C4–C3 distance stretched rigidly to 2.30 Å; committed as is | starting geometry for TS B |
| `data/conformers/C_conf_*.json` | `qm/driver.py opt` on each guess | 12 optimised conformers of structure C |
| `data/structures/C_b3lyp_cbsb7.json` | lowest conformer (`C_conf_b180_c0`) | reference structure C |
| `data/freqs/C_b3lyp_cbsb7.json`, `data/hessians/…` | `qm/driver.py freq` | harmonic frequencies, normal modes, Hessian |
| `data/scans/C_b3lyp_cbsb7_r{43,23,45}_s{step}.json` | `qm/run_scans.py base|steps|fine5` | relaxed scans, UB3LYP/CBSB7 |
| `data/structures/C_{method}_{basis}.json`, `data/scans/C_{method}_{basis}_r{43,45}_s30.json` | `qm/run_scans.py levels` | method/basis study |
| `data/structures/TS{A,B}_*.json`, `data/freqs/TS{A,B}_*.json`, `data/scans/TS{A,B}_*_frozenTS_s30.json` | `qm/run_ts.py A|B` | transition states and their frozen-TS scans |
| `data/scans/TSA_*_reoptTS_points.json` | `qm/reopt_ts_point.py A <angle>` | constrained saddle searches at single dihedral angles (Psi4's native optimiser; geomeTRIC cannot combine a saddle search with a constraint). The character of the points found has not been verified |
| `data/structures/{chloroethyl,vinyl_chloride}_*.json`, `data/freqs/…`, `data/scans/chloroethyl_*_rMe_s30.json` | `qm/run_reactants_b.sh` | reactants of reaction B |

Rotor definitions (dihedral atoms, symmetry numbers) are in `qm/rotors.py`.
Atoms 1–5 (Cl1, C2, C3, C4, C5) are numbered as in Fig. 3 of the paper; the
numbering of atoms 6–13 is this work's own (`qm/build_structures.py`).

| Paper item | Script in `reproduce/` | Inputs | Output in `results/` |
|---|---|---|---|
| Sect. 2.1.3, grid convergence | `grid_convergence.py` | 30° scans | `tables/grid_convergence.md` |
| Check against the SI's Fourier coefficients | `si_fourier_check.py` | `paper_values.py`, `tables/fourier_coefficients_stepsize.csv` | `tables/si_fourier_check.md` |
| Fig. 4, frozen vs re-optimised TS | `fig4_frozen_ts.py` | TS scans, ledger | `figures/fig4_frozen_ts.png`, `tables/fig4_frozen_ts.md` |
| Table 1, Fig. 5, method and basis | `table1_fig5_methods.py` | level scans | `figures/fig5_methods.png`, `tables/table1_methods.md` |
| Table 2 (hindered rotor), Fig. 6, step size | `table2_fig6_step_size.py` | step-size scans | `figures/fig6_step_size.png`, `tables/table2_step_size.md`, `tables/fourier_coefficients_stepsize.csv` |
| Table 2 (harmonic oscillator columns) | `table2_harmonic_reference.py` | frequencies quoted in the paper | `tables/table2_harmonic_reference.md` |
| Fig. 7, Table 3, reduced moment of inertia | `fig7_table3_inertia.py` | 30° scans (geometries at every angle) | `figures/fig7_inertia_vs_angle.png`, `tables/fig7_table3_inertia.md` |
| Fig. 8, entropy vs inertia and barrier | `fig8_entropy_vs_inertia.py` | none (model potential) | `figures/fig8_entropy_vs_inertia.png` |
| Low frequencies, mode assignment | `build_examples.py` | frequencies, normal modes | `tables/rotor_mode_assignment.md`, `examples/data/` |
| Cost of this reproduction | `resources_summary.py` | both compute ledgers | `tables/resources.md` |

`bash reproduce/run_all.sh` regenerates `results/` and rewrites
`examples/data/`. It reads `data/` (including the parsed Gaussian 16
results in `data/g16/`), `reproduce/paper_values.py` and the two compute
ledgers. It does not need anything in `examples/data/` beforehand: the
reviewer ran it in a directory without `examples/` and obtained the nine
stored files. That tests a missing directory, not a fresh installation of
the environment. It takes a few minutes and runs no quantum chemistry.

**Defect found by the independent review (F1), corrected in the working
tree on 2026-12-26 and retested by the reviewer on its round-3 and round-4
snapshots of that tree (closed for those snapshots).** Up to commit
`41b1f09`, `run_all.sh` ran `build_examples.py`, which rewrote
`examples/data/species_C.json` without its electronic energy. After that,
`hr1d reaction examples/data/reaction_B.json` gave a ΔH and ΔG wrong by
about 676 000 kcal/mol with no error, and a second `run_all.sh` stopped in
`gaussian_check.py`. If you are on such a commit, run
`python reproduce/build_reaction_example.py` after `run_all.sh`. In the
corrected tree `build_examples.py` keeps the energy, `run_all.sh` runs
`build_examples.py`, `build_reaction_example.py` and `gaussian_check.py` in
that order, and a reaction with a species that has no electronic energy
stops with an error. The record of two consecutive runs compared with the
baseline is `audit/evidence/f1_replay.txt` (script
`audit/checks/f1_replay.sh`).

Checks made in response to the review are in `audit/checks/` (`chk1.py`,
`chk2.py` for round 1, `chk3.py` for round 2, `chk4.py` for round 3,
`chk5.py` for round 4, `chk6.py` with `chk6_compare.py` and
`chk6_migrate.py` for round 5). `chk3.py` and `chk4.py` compute with values from
the Supplementary Information and the printed tables, like the two scripts
named in Sect. 1. They read `data/`,
`results/tables/`, `examples/data/` and the ledgers, write nothing, and
their output is stored beside them. `chk2.out` records the code as audited;
see `audit/checks/README.md`.

## 5. Verification of the method implementation

`tests/test_core.py` (run with `pytest`) checks the library against results
that do not depend on this repository:

* exact Mathieu-equation eigenvalues for a cosine potential;
* free-rotor, harmonic-oscillator and classical limits;
* the translational entropy from the Sackur–Tetrode equation;
* harmonic-oscillator entries of the paper's Table 2.

The remaining tests check internal consistency. They can detect an error
in the code they exercise; they cannot detect a wrong input or a wrong
electronic-structure result: the two solvers (Fourier grid Hamiltonian and plane-wave basis)
against each other, which share the potential and the constants; fit round
trips; detailed balance, which follows from the shared G(T); and the
Gaussian reader on synthetic log files (`tests/fake_g16.py`), which can
detect errors of the reader but not of a Gaussian run. The test of the
thermodynamic derivatives (S = −dG/dT, Cp = dH/dT, Ea against the slope of
ln k, without frequency scale factors) checks more than an identity of one
G(T), because the derivatives are taken numerically. The
one test on real Gaussian logs is skipped when the logs are absent, as they
are in a clone.

724 tests were added during the independent review. The first 176: 14 after its
second round (section "input checks" of `tests/test_core.py`), 21 in
answer to its third (`tests/test_review_round4.py`; run against the code
as it was before that step, 19 of the 21 fail and the two positive
controls pass: `audit/evidence/round4/controls_before.txt`) and 40 in
answer to its fourth (`tests/test_review_round5.py`; 39 of the 40 fail
before that step, some because a function or option did not exist yet:
`audit/evidence/round5/tests_before.txt`). Four tests of the earlier sets
and their shared fixture were changed in that step (`audit/response_round4.md`, Sect. 4).
In answer to the fifth round 88 were added (`tests/test_review_round6.py`;
60 fail and 28 pass on the code of version 0.3.0:
`audit/evidence/round6/tests_before.txt`), and one assertion and two
fixtures of the earlier sets were changed (`audit/response_round5.md`,
Sect. 4). After the first author had approved a short Psi4 run, 13 more
were added for the geometries of Psi4 scans
(`tests/test_psi4_scan_geometry.py`; all 13 fail before that change:
`audit/evidence/round6/psi4_geometry_tests_before.txt`), and the made-up
Psi4 records of two fixtures were given geometries. In answer to the
sixth round 99 were added (`tests/test_review_round7.py`; on a preserved
copy of the candidate the reviewer had examined, 70 fail and 29 pass, and
of the 70, 57 show behaviour and 13 a missing interface or message or a
crash in place of a refusal: `audit/evidence/round7/tests_round7_on_candidate.txt`);
no earlier test was changed in that step. In answer to the seventh round
231 were added (`tests/test_review_round8.py`; on an untouched copy of
commit `16a6443`, 126 fail and 105 pass:
`audit/evidence/round8/tests_round8_on_candidate.txt`, classified in
`audit/response_round7.md`, Sect. 2), and the inputs of two earlier tests
were corrected (same response, Sect. 4). In answer to the eighth round
218 were added (`tests/test_review_round9.py`; on an untouched copy of
commit `15ce4ff`, 129 fail and 89 pass:
`audit/evidence/round9/tests_round9_on_candidate.txt`, classified in
`audit/response_round8.md`, Sect. 2), and one fixture of the earlier sets
was changed (`tests/fake_g16.py`: its made-up "Opt Freq" log now gives
the frequency job the route, the statement of charge and multiplicity and
the basis line that Gaussian writes; no assertion changed). In answer
to the ninth round 164 were added (`tests/test_review_round10.py`; on
an untouched copy of commit `b06862f`, 102 fail and 62 pass:
`audit/evidence/round10/tests_round10_on_candidate.txt`, classified in
`audit/response_round9.md`, Sect. 2). Because the Gaussian reader was
narrowed in that round to one calculation per file, 25 test functions
of `tests/test_review_round9.py` that fed it files with several
independent jobs were changed, one of `tests/test_review_round8.py` lost
a route section left over in its input, and one
(two cases, an enumeration against the withdrawn rule) was removed;
they are listed with what changed in `audit/response_round9.md`,
Sect. 5. In answer to the tenth round 38 were added
(`tests/test_review_round11.py`; on an untouched copy of commit
`1135093`, 34 fail and 4 pass:
`audit/evidence/round11/tests_round11_on_candidate.txt`), and one of the
25 changed functions,
`test_coordinates_are_in_the_frame_of_the_normal_modes`, was given back
the assertions it had at commit `b06862f`: the reviewer showed that the
change had hidden a regression. The whole
suite is 955 tests; in a clone, where the Gaussian logs are absent,
924 run and 31 are skipped. The tests cover the cases
they name; eight times during the review a passing suite was followed by
new counterexamples. The reviewer ran the suite on commit `090e890` in
its eleventh round with the same counts and accepted version 0.4.0
(`audit/acceptance_round11.md`); the release commit changes no test.
The first fourteen are described next. Most are negative controls: they check that
invalid input is refused or flagged (missing electronic energy, invalid
symmetry numbers, scans that do not close or cannot determine the fit, a
replaced frequency that is not in the list, unequal path degeneracies, a
scan file or library entry made with other settings); one tests the
two-axis moment added during the review. Eleven of them fail on
the code as it was at commit `41b1f09`
(`audit/evidence/new_tests_on_41b1f09.txt`).

## 6. Regenerating the data

With the `hr1d` environment active, from the repository root:

```bash
python qm/build_structures.py
```

```bash
for f in qm/inputs/C_guess_*.json; do n=$(basename $f .json); n=${n/guess/conf}; python qm/driver.py opt $n $f --out data/conformers/$n.json; done
```

then copy the lowest-energy conformer to `data/structures/C_b3lyp_cbsb7.json` and run

```bash
python qm/driver.py freq C_b3lyp_cbsb7 data/structures/C_b3lyp_cbsb7.json
```

```bash
python qm/run_scans.py base && python qm/run_scans.py steps && python qm/run_scans.py levels && python qm/run_scans.py fine5
```

```bash
python qm/run_ts.py A pre hess ts frozen
```

```bash
python qm/run_ts.py B pre hess ts frozen
```

The stages are named because the default list ends with `reopt`, which
fails by design of the optimiser (see below); with the default, and the two
commands joined by `&&`, B would never start.

Scans are restartable: an interrupted scan resumes after the last stored
point. Since the review, the resume refuses a file whose method, basis,
atoms, dihedral, step, charge, multiplicity, saddle-search flag, rotating
top, constraint lists, optimiser options, supplied Hessian or starting
structure differ from the request, or whose stored points are more than
requested or fail a check of each point (angle, finite energy, finite
coordinates of every atom, and relative energies that follow from the
point energies when the file has them; when it does not, they are rebuilt
in the record returned). The constraint lists are compared after sorting,
so a constraint given twice differs from one given once. These checks show
that a file is well formed, not that a stored point had converged or sits
at the angle of its label. The reviewer confirmed the check of each point
in its fifth round, and the handling of a missing list of relative
energies, changed afterwards, in its sixth (MANUSCRIPT 5.7). The
continuation is exercised in the tests with a stub in place of the
optimiser; no electronic-structure job was run for that. Thread count
and memory are not compared.

The commands above do not cover everything in `data/`. Also needed:

```bash
bash qm/run_reactants_b.sh
```

```bash
bash qm/queue_reopt.sh
```

```bash
bash qm/queue_tsb2.sh
```

```bash
python reproduce/build_examples.py && python reproduce/build_reaction_example.py
```

`queue_reopt.sh` runs the three re-optimised points of TS A
(`qm/reopt_ts_point.py A 60|30|90`); `queue_tsb2.sh` locates the lower
rotamer of TS B (`qm/run_tsb_rotamer.py`) and runs its three re-optimised
points. The `reopt` stage inside `qm/run_ts.py` fails by design of the
optimiser (PROGRESS.md, 29 Nov 18:35) and is superseded by these. Both
queue scripts now create `logs/` themselves. No command was recorded for
the reverse HF/3-21G scan (`data/scans/C_hf_321g_r43_s30rev.json`). The
stored file shows what it was: `driver.scan` from the HF/3-21G structure
with a step of −30° and twelve steps (angles 0 to −360°). At the time a
negative step needed the number of steps to be given explicitly; the
driver now takes the count from the size of the step. These commands were
checked by reading the scripts, by a shell syntax check of the two queue
scripts and by running the driver's restart logic on stored scans; none of
the quantum-chemistry stages was rerun. The Gaussian 16 jobs are described in
`examples/04_gaussian_and_smiles.md` and `data/g16/`.

The compute ledger counts jobs that ran through `qm/driver.py` to
completion. It does not include the Gaussian 16 jobs or attempts that
stopped before writing a ledger line.

## 7. Authorship of the work

The reproduction was planned and carried out by an AI model (Claude,
Anthropic; model `claude-fable-5-2`) running as a coding agent on the first
author's laptop, at his request and under his review. He supplied the PDF of
the paper. Model usage is accounted for in RESOURCES.md. The git history
records each stage; commits carry a `Co-Authored-By: Claude` trailer.

## 8. The paper-pair experiment

A separate exercise in `experiments/paper-pair/` reproduces parts of two
other papers. It has its own provenance file
(`experiments/paper-pair/PROVENANCE.md`: the protocol, the
rules, the sealed commitment hashes, the subsets and protocols fixed in
advance, and every later change), its own data directories, and, for
Claude's pick, its own compute ledger. It shares `qm/driver.py` and the
`hr1d` package with the main reproduction, and its Hessian files are written
to `data/hessians/J_*`. In `results/`, only `tables/resources.md` depends on
it (it adds that ledger to the cost).
