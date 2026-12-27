# Response to the second-round review (Codex), and the round-3 corrections

Date: 2026-12-26. Author: Claude Fable 5.2, for Jim Pfaendtner.

**Status.** Everything described here is in the working tree on top of
commit `41b1f09`, uncommitted and unpushed, for the first author's review
and for the reviewer's retest. Nothing in the reviewer's checkout was
written. No quantum chemistry was run, nothing was installed, no external
service was used. No stored scientific input or output was edited.

**Reading the tables.** "Orig." is the location in `41b1f09` as the review
cites it (M = `MANUSCRIPT.md`, P = `PROVENANCE.md`, R =
`audit/response_round1.md`, A = `AUDIT.md`). "Rev." is the location in the
working tree. "My test" is something I ran or read myself in this round;
`chk3` means `audit/checks/chk3.py` with output in `chk3.out`. Category:
**C** code, **D** documentation, **N** needs new computation, **R** needs
records that are not here, **U** cannot be settled from these comparisons.

## 1. F1: regeneration defect (code)

| Subclaim | My test | Orig. | Rev. | Result | Cat. |
|---|---|---|---|---|---|
| Example builder drops the electronic energy | Replay on `41b1f09`: after run 1 only `species_C.json` differs; ΔH(298.15) = +675865.728066, ΔG = +675877.377325; run 2 exits 1 at `gaussian_check.py` (`KeyError: 'energy_hartree'`) | `reproduce/build_examples.py:84–87` | `reproduce/build_examples.py:88` | fixed: the builder writes the energy | C |
| Order of the workflow | Read `run_all.sh` | `reproduce/run_all.sh` | `reproduce/run_all.sh:6–11` | `build_examples`, `build_reaction_example`, then `gaussian_check` | C |
| All example builders keep energies | Read `build_reaction_example.py:74,86`; new test over the seven stored species files | — | `tests/test_core.py::test_every_stored_species_file_carries_its_electronic_energy` | pass | C |
| Missing energy must be rejected, explicit zero allowed | `Species.energy` is `None` when absent; `require_energy` raises | `src/hr1d/species.py` (default 0.0) | `species.py:197`; `reaction.py:82,166–167`; `cli.py:103` | reactant, product and TS each tested; `energy: 0.0` and `energy_hartree: 0.0` accepted | C |
| Regression tests fail before the fix | New test file run against the source of `41b1f09` | — | `audit/evidence/new_tests_on_41b1f09.txt` | 11 failed (ten on defects, one because the two-axis option did not exist), 33 passed, 1 skipped there; 45 passed on the working tree | C |
| Two complete consecutive runs | `audit/checks/f1_replay.sh` in a disposable copy | — | `audit/evidence/f1_replay.txt` | both runs exit 0; all files in `examples/data/` byte-identical to baseline (SHA-256); ΔH, ΔG, ln k_f, ln k_r at 298.15, 600, 1000 K: all deltas exactly 0 (limit 1e-6) | C |
| Warning before the command, entry-point documentation | — | P93, README | P106–131, README:17–25, 166–176, `CLAUDE.md` | warning kept and tied to commits ≤ `41b1f09`; inputs of the first pass listed | D |

Exact values on the corrected tree after each run (kcal/mol): ΔH −18.633893,
−17.698094, −16.330222; ΔG −6.984633, +4.478103, +18.879930. In
`results/tables/` only `grid_convergence.md` differs after a run (its
timing column).

Limit: `run_all.sh` was not run in the author's checkout itself, so
`results/` there is as committed.

## 2. F8–F10: code changes, kept separate from F1

| Item | Before | Now | Test | Legitimate use preserved / exception |
|---|---|---|---|---|
| Free-rotor threshold (`Rotor.free_rotor_below`) | barrier in the potential's unit compared with RT in cm⁻¹: q = 13.89576 (kcal/mol) against 12.79390 (kJ/mol, cm⁻¹) for the reviewer's case | barrier converted to cm⁻¹ first (`species.py:73–81`); unknown unit raises | `test_free_rotor_switch_does_not_depend_on_energy_unit`: identical q in three units | default threshold 0 unchanged; not used anywhere in this work |
| Ea label | docstring said exact | `reaction.py` docstring; CLI header prints "Ea = dH_act + n R T …; with property-specific scale factors differs from the slope by a few 0.001 kcal/mol" | `test_reaction_temperature_derivatives` (unscaled, exact to 1e-6); `test_arrhenius_energy_with_scale_factors_is_close_not_exact` (< 0.01) | Ea definition unchanged |
| Balance residuals | one residual, ln(k_f/k_r) − ln(Kc L_f/L_r), labelled as ln Kc | both returned and printed: `detailed_balance_error` (the identity) and `lnkf_over_kr_minus_lnKc` (signed, plain); the CLI states when L_f ≠ L_r (`reaction.py:143–158`, `cli.py`) | `test_unequal_path_degeneracies_are_reported_not_hidden`: with L_r = 2 the identity residual is < 1e-9 and the plain one is ln 0.5 = −0.693147 | unequal degeneracies still allowed |
| Path degeneracy, pressure | any value | must be positive and finite; all species must share one standard pressure (`reaction.py:66–75`) | same test | — |
| Units of k and Kc | — | documented: internal k and Kc per molecule, table per mole | `test_rate_units_per_molecule_and_per_mole` | — |
| Symmetry number, temperature, levels, moment | σ = −1 gave q = −21.3133, σ = 0 gave inf | `thermo.py:33` check in `hindered_rotor` and `free_rotor`; `species.py:110,115` | `test_invalid_symmetry_number_and_temperature_are_rejected` | σ ≥ 1 real values allowed |
| Scan closure | a +2 kcal/mol end point changed nothing and gave no message | warning when the point one turn on differs from the start by more than 2 % of the range; `closure="raise"` or `"ignore"` (`fourier.py:96–131`) | `test_fit_rejects_or_flags_bad_scans`, `test_fit_closure_modes` | **Intentional exception, flagged in the code:** `reproduce/table1_fig5_methods.py:29–32` fits the HF/3-21G forward scan with `closure="ignore"`; that scan is reported as non-closing in the table note and M 3.3 and is kept for inspection |
| Fit rank | 60° grid with three pairs accepted | `ValueError` when the least-squares rank is below the number of coefficients (`fourier.py:138–142`) | same tests | 40° scans with four pairs (rank 8 of 8) still fit |
| Replaced modes | a rotor frequency absent from the list, or used twice, was accepted | each `rotor.frequency` must match (±0.05 cm⁻¹) an unused entry of `frequencies` | `test_rotor_must_replace_a_listed_frequency_once` | rotors without `frequency` (rotor added, no mode removed) still allowed |
| Scan restart | resumed by file name | refuses a stored file whose method, basis, atoms, dihedral, step, charge, multiplicity or TS flag differ, or whose points are not the prefix 0, step, 2·step … (`qm/driver.py:205–221`) | `test_scan_restart_refuses_a_file_made_with_other_settings` (stored complete scan; no job is launched) | a complete or partial matching scan resumes as before; constraint lists and the starting geometry are not compared |
| Negative step | default count negative | count from the absolute step (`qm/driver.py:205`) | read; not run | — |
| SMILES library | cached `species.json` returned whatever level it was made at | refuses when stored backend, method or basis differ (`smiles.py`, `ensure`) | `test_smiles_library_refuses_an_entry_made_at_another_level` | entries without those keys in `meta.json` are still accepted |
| Queue scripts | redirected into `logs/` without creating it | `mkdir -p logs` (`qm/queue_reopt.sh`, `qm/queue_tsb2.sh`) | `bash -n` only | — |

Unchanged on purpose: the default physical model; I(2,1), I(2,2), I(2,3);
Scott–Radom handling; the Ea definition.

**Added on the first author's decision (after this response was first
written): the two-axis moment as a separately named option.** The review
lists it as a new feature requiring a scientific decision, to be kept apart
from the published textual convention. He decided to add it.

| What | Where | Test |
|---|---|---|
| `reduced_moment(..., n="2-two-axis")` (`inertia.TWO_AXIS`): each top about its own axis, parallel to the bond, through its own centre of mass; I_L I_R/(I_L + I_R) | `src/hr1d/inertia.py` (module docstring, `reduced_moment`) | `test_two_axis_reduced_moment_is_a_separate_named_option`: structure C gives 47.754 and 19.934 (isotopic masses), 48.009 and 20.024 (C 12.0107, H 1.00794, Cl 35.453); checked against a second route (moment about the bond minus the parallel-axis term); equals I(2,3) where both centres of mass lie on the bond; n = 2 still gives 75.21 and 23.00; the rotor default is still I(2,3); an unknown name is refused |
| `hr1d inertia --two-axis` prints it as a fourth, labelled line; without the flag the output is as before | `src/hr1d/cli.py` (`cmd_inertia`) | run on `examples/data/C.xyz`: 47.7539 (axis 4 3), 19.9340 (axis 3 2) |
| Stated in the documentation as inferred from Fig. 7b, not defined in the paper's text | M Sect. 2, 3.5, 5.2, 5.7, 9.5; `CLAUDE.md` | — |

Nothing uses it by default. No results table or figure was regenerated
with it; `results/tables/fig7_inertia_vs_angle.csv` still holds the three
text definitions only. The comparison along the scan (the review's r.m.s.
0.06 for 4–3 and 0.51 for 2–3) was not repeated.

Not done (flagged): the convention for equal-mass tops in I(2,2)
(`inertia.py:116–118`) and recomputation of a rotor's levels when its
moment is changed after preparation. The reviewer's probes of extreme
energy offsets were not repeated.

**Clean reconstruction (static check, no electronic job launched).** I read
P Sect. 6 against the scripts. Found and corrected: `python qm/run_ts.py A
&& python qm/run_ts.py B` would stop at A's `reopt` stage (now two commands
with explicit stages, P183–192); `logs/` was not created; the reverse
HF/3-21G scan has no recorded command (P224–232 now states what the stored
file shows: step −30°, twelve steps). Not established: that the whole
recipe runs end to end; that would cost about 94 CPU core-hours.

## 3. Review of F1–F12 and answers 2–5: documents

### F2

| Subclaim | My test (`chk3` A) | Orig. | Rev. | Remaining |
|---|---|---|---|---|
| Review's table of maxima, print hits and triples | Reproduced in every cell: 31.1 → 0/5/15, 0/20, 0/20; 47.754 → 8/6/19, 0/20, 20/20; 48.0 and 48.008 → 19/6/19, 5/20, 20/20; 14.1 → 18/17/19, 14/20, 20/20; 20.02 → 0/18/15, 0/20, 0/20 | — | — | none |
| `chk1.py` counted `ok1` (0.015), never 48.0, `ok` unused | Read `chk1.py:37–51`: correct | R, M29, M185–189 | M37, M217–228 | `chk1.py` and `chk1.out` left as the record of round 1 |
| "equal to Table 1" too strong; "same entropies" → similar | SI at 31.1: 4.31386; own scan at 31.1: 4.33713; own I: within 0.014 of Table 1 | M29, M182 | M37, M191–195, M212–215 | — |
| Print-to-print offsets 0.42 and 0.43, conditional on Table 1 being the 4–3 rotor | 4.74 − 4.32, 9.06 − 8.63 | M371 | M479–485 | Table 1's caption not re-read by me |
| Practical agreement, exact print and history kept apart | — | M195–204, M373–375, M387–390, M557, M623–625, A61–64 | M238–244, M483–485, M498–503, M714–716, M851–854, `AUDIT.md` | **U**: the 2007 inputs |
| Truncation diagnostic | Reproduced: 20/20 at 48.0 (4–3), 13/20 at 14.1 (2–3); all 20 E residuals positive, +0.000615 to +0.009957 | — | M223–227 | a pattern, not a formatting rule |
| Cv(200 K) 2.78032 → 2.80167 | Reproduced | — | M214, M220 | — |

### F3 and answer 2

| Subclaim | My test (`chk3` B) | Orig. | Rev. | Remaining |
|---|---|---|---|---|
| Entropy-only frequency for 2–3 | mean of five inversions 46.7309566; S 5/5, anomalous Cv 5/5; leave-one-out max error 0.003682; S interval [46.724383, 46.753262] inside Cv interval [46.574823, 46.760737] | M359–366 | M460–472 | multiplier chosen after seeing the numbers |
| 4–3 | S-only mean 88.320886 gives Cv 3/5; joint interval [88.207881, 88.229893] | — | M470–471 | — |
| Scales stated; "consistent with approximately" | — | M367–368 | M462–466 | — |
| Summary row | — | M30 | M38 | — |
| Slopes of the SI fits at the origin | not tested | — | not added | **not done**: I did not verify the eight slopes, so the manuscript does not quote them |

The reviewer's withdrawal of "removes independence" and its condition
(retrospective multiplier) are both recorded in M and in `AUDIT.md`.

### F4 and answer 3

| Subclaim | My test (`chk3` C) | Orig. | Rev. | Remaining |
|---|---|---|---|---|
| E₂₉₈ from Table 3 with rounding | [0.744692, 0.748601] | M258–266 | M339–350 | — |
| Bound from Table 2 | ≥ 0.841000 (1°, 30°), ≥ 0.837000 (15°, 40°) | — | M345–347 | I state the gap as ≥ 0.088 over all blocks; the reviewer's 0.095381 for the 30° row with a shared S₂₉₈ was not recomputed |
| Row identified, division by 1000, "or a reporting or calculation error" | — | M258–266 | M341–350 | **U** |
| "Nearly" proportional; ratios | own scan 1.21434–1.21736; SI 1.21596–1.21899 | M33, M245–256, M376–379 | M41, M313–337, M486–488 | — |
| Inversion table | identical to the review's to the digits shown (I from q, I from S, factors, implied E) | R230–234 | M324–330 | — |
| Factor intervals | q: [1.476910, 1.478940]; S: lower 1.242523 > upper 1.238701, empty | R245–248, A75–80 | M324–330, `AUDIT.md` | "both constant" withdrawn |
| Ground-level zero | exp(E₀/RT) = 1.192275, 1.385346; fit minimum −0.00205760 at −1.39° | M254–256 | M331–335 | excluded as the only explanation |
| 0.34 against 0.39 | Table 3: S(20) − S(14.1) = 0.34, S(21) − S(14.1) = 0.39; the paper's prose (Sect. 5.4) attaches 0.39 to "14.1 to 20" | — | M335–337 | the generated table `fig7_table3_inertia.md` still labels its comparison "(paper: 0.39)" for the 14.1 → 20 pair, which is what the prose says; left unchanged |

### F5

| Subclaim | My test (`chk3` D, H) | Orig. | Rev. | Remaining |
|---|---|---|---|---|
| Maxima without HF/3-21G | 0.07877 (200 K), 0.09952 (1000 K); q 2.986 %, 3.677 % | M27, M117–150 | M35, M146–158 | — |
| Six of eight within 0.08 | 6 of 8 unrounded (7 of 8 from the rounded table, which is where R263–265 went wrong) | R263–265 | M151–152 | — |
| Actual ranges, method against basis | from the stored table: 0.92, 1.02; 0.06, 0.07, 0.16; 0.21, 0.23 | M132–135 | M146–150 | the original q-against-S sensitivity claim is not discussed further |
| Fig. 5 not established; MP2/CBSB7 0.25648 | not repeated (reviewer's digitisation) | — | M154–158, M35 | **R/N**: a second digitisation |
| Eight clusters, clustering rule | energies above the lowest: 0, 0.0006, 0.0165, 0.0165, 0.4044, 0.4044, 0.461, 0.8174, 0.8912, 0.899, 2.068, 2.0681 kcal/mol; eight at a 0.001 threshold | M96–106, R272 | M107–110 | geometries not compared; seven without frequencies (**N**) |
| Barriers are sampled maxima | — | M105 | M118–120 | — |
| "not single-valued" | both scans end +1.963794 / +1.963802 (round 1) | M142 | M161–166 | second dihedral values are the reviewer's; **N**: multi-start scans |

### F6

| Subclaim | My test | Orig. | Rev. | Remaining |
|---|---|---|---|---|
| Signed differences; label absolute | frozen − reopt: +0.016200, +0.005932, +0.001720; −0.000400, −0.012725, −0.011439 (round 1, from `data/`) | M277–338 | M361–363 | — |
| 0.02 belongs to this sample | — | M303–304, M327–329 | M393–396, M419–423 | — |
| Starting frequencies are the respondent's observation; provide the blocks | `audit/checks/ts_reopt_extract.py` → `audit/evidence/ts_reopt_start_hessian.txt`: in each of the six local logs one harmonic analysis, located before the first optimiser convergence check; lowest modes and the first displacement block copied; optimiser step tables copied | R290–300 | M388–392 | no projection of the modes onto the reaction coordinate was computed; the logs themselves stay local |
| "Six frequency jobs would settle it" is wrong | Agreed as written. A sharpening: the Hessian at each final point is still the needed object; what is missing in a plain frequency job is the projection (frozen dihedral and rigid motions removed) and path following | A48 | M856–862, `AUDIT.md` "Open" | **N**, not run |
| TS B needs a whole-series reversal against the paper's Fig. 4; map in the caption | not repeated (reviewer's digitisation) | — | M423–427 (reported, credited) | **not done**: the caption of `fig4_frozen_ts.png` is unchanged because I could not verify the map |

### F7

| Subclaim | My test (`chk3` E; `chk1` F, G) | Orig. | Rev. | Remaining |
|---|---|---|---|---|
| Summary still said 0.06 | 0.0637795 at 143° (fits) | M31 | M39 | — |
| SI 1° fit against actual 5° points | +0.07621 (4–3) and +0.13181 (2–3), both at 160° | — | M209–211 | — |
| Thermodynamic differences from the 5° reference | 4–3: 0.01376 / 0.00867 / 0.05315; 2–3: 0.02924 / 0.00733 / 0.02776; 30° alone: 0.00349 / 0.00186 / 0.01090 and 0.02924 / 0.00733 / 0.02776 | M206–217 | M246–257 | the review's 0.03087 "full 2–3 S spread" was not recomputed |
| 135° values | −0.12965, −0.21064, −0.28249 (round 1) | — | M258–261 | — |
| Fig. 6b: legend exchange, −0.29816 against the heavy trace | not repeated | — | M263–267 (reported, credited) | **R** |
| Fig. 8 scope | `np.logspace(-1, 1, 41)` in the script | M34, M270–273 | M42, M354–357 | coverage to 50 is the reviewer's |

### F8

| Subclaim | My test | Orig. | Rev. | Remaining |
|---|---|---|---|---|
| Example numbers | CLI on the stored example: k_f(298.15) = 1.3433e4 cm³ mol⁻¹ s⁻¹; ΔG −6.985 | M36, M426–455 | M545–621 | — |
| No "§2.3"; Calck is in the paper's §4 | paper text: Sect. 4 "Computational and theoretical details" names Calck | M36 | M44 | — |
| Conditions of the identities | see Sect. 2 above | M427–429, M448–455 | M550–573 | — |
| Ea against slope | five-point derivative, h = 1, 0.5, 0.25 K (`chk3` F): forward +0.001729516, +0.001457428, +0.000635452; reverse +0.000033635, −0.002764769, −0.003352536; agree with the review's analytic values to 2e-7 | M453 | M594–605 | — |
| Reverse Ea at 600 K: 25.93 against 25.94 | Ea 25.933665, slope 25.936430 | — | M604–605 | — |
| Overlaps of non-orthogonal vectors | 0.615796 not recomputed | M342–347 | M443–449 | the number is the reviewer's |

### F9, F10

| Subclaim | My test | Orig. | Rev. | Remaining |
|---|---|---|---|---|
| Conditions that affect ordinary users | Sect. 2 above | M75–83, M635–641 | M727–772, M875–877 | — |
| `hr1d rotor` prints side by side, not a difference; fit diagnostics are in `hr1d fit` | Read `cli.py:57–80` | M400–401 | M513–516 | — |
| Synthetic parser tests | — | M75–83 | M89–91 | — |
| SI: generation against comparison; timing of TS B | `PROGRESS.md` 05:02, 05:10, 06:31–07:49 | M11–20, P9 | M15–21, P9 | influence cannot be proved absent |
| Published numbers used as inputs | `table2_fig6_step_size.py:24` uses 31.1 and 14.1; `fig7_table3_inertia.py:50` the Table 3 moments; `tests/test_core.py:142` five rows of Table 2. `build_examples.py:54` holds the paper's two frequencies (88.2, 48.6) for a "paper" column; the moments in that script are this work's own | P14–20 | P14–31 | — |
| Gaussian check: "last digit" too general; formats exercised | lowest frequency 48.0 against 50.0 / 48.6 | M521–557, M619–622 | M714–725, M846–848 | **R**: logs |
| Rotor numbering 1–5 only | `qm/rotors.py:1–5` | P78 | P89–91 | — |
| §2.1.2 → §2.1.3 | — | P82 | P95 | — |
| Inputs of the first pass | — | P93 | P106–110, README:166–176 | — |
| `&&` recipe, `logs/`, resume, reverse scan | Sect. 2 above | P149, P152, P177, P179–181 | P183–200, P220–232 | not executed |
| "nothing" depends on the pair ledger | `resources_summary.py:21–22` | P205 | P256–257 | — |
| Ledger | 1115 + 301 = 1416 rows; 93.074 + 0.982 = 94.056 CPU h (`chk3` G) | M645–647 | M883–885 | The 11.0 h for the paper pair is 10.05 h (2017 barriers, recorded in the main ledger) + 0.98 h (East & Radom, its own ledger), from `results/tables/resources.md`. I did not recompute the 14.341 h union of intervals. |

### F11

| Subclaim | My test (`chk3` J; stored `sensitivity.md`) | Orig. | Rev. | Remaining |
|---|---|---|---|---|
| 89 of 100 within 0.10; 93 within 0.15; all-cell mean | 89; 93; 0.423512 kJ/mol; per-column means over kept cells 0.030–0.041 (100 cells = 20 rotors; the second ethanol conformer entry is left out as in the stored table) | M559–615 | M784–813 | against this work's transcription of Table S1 |
| Five columns, four levels | — | M568–569 | M783–785 | — |
| Alternatives: residuals, four of five within 0.15 | not repeated | M581–590 | M801–811 (reported, credited) | **R**: original Table S1 |
| Ethanol ZPVE cell not identifiable; hydrazine open | not repeated | M587–590 | M808–812 | — |
| Sensitivity maxima depend on inertia | stored table: 10.8, 11.5, 12.0 (300 K); 18.8, 19.8, 20.0 (500 K) for 2, 5, 10 × 10⁻⁴⁷ kg m² | M571–576 | M787–791 | the review's finer-grid values (10.801, 11.526, 11.883) were not recomputed |
| Blind choice, exploratory comparison | — | M594–604 | M826–830 | `experiments/paper-pair/PROVENANCE.md` was not edited |

### F12

Revision date added (M5–6); Summary states that the review is in progress
and that open scientific issues are not closed by the corrections (M23–28);
M31, M36 and P82 repaired; timing statement made run-specific (M125–126).

### Answer 4 (Fig. 7c)

Not repeated: every test there uses the reviewer's digitisation of
Fig. 7c. One number is checkable from this work alone and agrees: the
largest change of this work's I(2,3) between neighbouring 30° points is
5.565, between 330° and 360° (`chk3` I). M275–289 now reports the
reviewer's result as the reviewer's, replaces "shift" by "different angular
profile", and lists the possible causes without choosing one. The
reviewer's correction about the ordering in the paper's own figure is in
M303–309.

### Answer 5 (process record)

`AUDIT.md` was rewritten: versions and sequence with the instruction in
force at each step; three kinds of evidence distinguished; one row per
subclaim with test, revision, residual objection and what would close it;
errors found by each side in the other's work; the reviewer's own
corrections; negative results kept; open items by kind. A provisional
description is in M Sect. 9, rewritten after this response was first drafted, at the
first author's request, as a fuller account: who did what, the sequence,
what was found, the errors each side found in the other's and its own
work, what changed, and what the review cannot establish. It says the
review is not finished. Not recorded anywhere I
can read: the reviewer's model and session identifiers, and the prompts.
The suggestion that a human scientist check the source panels is passed on
in `AUDIT.md`.

## 4. Where I still differ from the review, or could not follow it

1. **F6 cost and content.** No disagreement on the conclusion. I would
   word the requirement as "a Hessian at each final point, analysed in the
   constrained space, plus path following", since the projection is
   post-processing of the same Hessian a frequency job produces.
2. **`build_examples.py:54`** is cited among the places where published
   numbers enter as inputs. That line holds the paper's two frequencies
   for a comparison column; the moments in that script are computed from
   this work's geometry. The other two citations are inputs as described.
3. **Table 1 caption.** I did not re-read the caption to judge whether it
   leaves the rotor ambiguous; the manuscript now states the assumption.
4. Nothing else. Every number of the review that I recomputed agrees to the
   digits it gives.

## 5. Not verified by me in this round

The Fig. 5, Fig. 6b, Fig. 7b/7c and Fig. 4 comparisons that rest on the
reviewer's digitisation; the second HF/3-21G dihedral values; the
mass-weighted tangent overlap 0.6158; the alternative-barrier and ethanol
ZPVE residuals; the slopes of the SI fits at the origin; the 0.03087 S
spread; the 0.095381 gap; the 14.341 h union of ledger intervals; the
reviewer's stress probes of extreme offsets; the reviewer's 134-cell check.
Where the manuscript reports one of these it names the reviewer as the
source.

## 6. Tests skipped

In this checkout: none (45 passed; the Gaussian 16 logs are present
locally). In a clone: one,
`tests/test_gaussian.py::test_real_gaussian_logs`, which needs those logs. `test_smiles_library_refuses_an_entry_made_at_another_level`
is skipped where RDKit is not installed (it is in the `hr1d` environment).
The restart test uses a stored complete scan and launches no job; restart
of a partial scan was not exercised, because that would start Psi4.

## 7. Needs Jim Pfaendtner's decision

1. Two-axis I(2,2): **decided** — added as a separately named option,
   default unchanged (Sect. 2 above).
2. The F6 computation (about 15 CPU core-hours for the Hessians, more for
   path following). Not started.
3. Version number after the behaviour changes (still 0.2.0).
4. The two minor F9 items left unchanged.
5. Whether the caption of Fig. 4 should state the angle reversal for TS B
   once someone has verified it.
6. Publication of the review files.
7. Commit and push of this working tree.

## 8. Working tree

`git status --short` (the untracked `play/` is the first author's and was
not touched):

```
 M AUDIT.md
 M CLAUDE.md
 M MANUSCRIPT.md
 M PROGRESS.md
 M PROVENANCE.md
 M README.md
 M qm/driver.py
 M qm/queue_reopt.sh
 M qm/queue_tsb2.sh
 M reproduce/build_examples.py
 M reproduce/run_all.sh
 M reproduce/table1_fig5_methods.py
 M src/hr1d/cli.py
 M src/hr1d/fourier.py
 M src/hr1d/reaction.py
 M src/hr1d/smiles.py
 M src/hr1d/species.py
 M src/hr1d/thermo.py
 M tests/test_core.py
?? audit/checks/README.md
?? audit/checks/chk3.out
?? audit/checks/chk3.py
?? audit/checks/f1_replay.sh
?? audit/checks/f1_values.py
?? audit/checks/ts_reopt_extract.py
?? audit/evidence/
?? audit/response_round2.md
```

`git diff --stat` is in `audit/evidence/diff_stat.txt`. No file under
`data/`, `results/`, `examples/data/`, `resources/` or `experiments/` is
modified.

## 9. Replay commands

From a copy of the working tree (tracked and untracked files except
`play/`), with the `hr1d` environment active. None of these writes inside
the tree except pytest's cache.

```bash
pytest -q
```

```bash
python -B audit/checks/chk3.py
```

```bash
bash audit/checks/f1_replay.sh "$(mktemp -d)"
```

```bash
bash audit/checks/f1_replay.sh "$(mktemp -d)" 41b1f09
```

```bash
hr1d reaction examples/data/reaction_B.json -T 298.15 600 1000
```

```bash
hr1d inertia examples/data/C.xyz --axis 4 3 --two-axis
```

The new tests against the old source (expected: 11 failed):

```bash
d="$(mktemp -d)" && git archive 41b1f09 | tar -x -C "$d" && cp tests/test_core.py "$d/tests/" && (cd "$d" && PYTHONPATH="$d/src" python -B -m pytest -q -p no:cacheprovider)
```

`audit/checks/ts_reopt_extract.py` needs the local Psi4 output files and
cannot be replayed from a clone; its output is stored.

Expected: 45 passed (44 and one skipped without the Gaussian logs);
`chk3.py` output equal to `audit/checks/chk3.out`; the first replay ends
with `PASS (<= 1e-6)` twice and "none" for changed example files; the
second ends with `FAIL` twice and `run 2: run_all.sh exit 1`. Each replay
takes 10 to 15 minutes.
