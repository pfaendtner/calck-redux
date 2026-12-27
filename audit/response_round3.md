# Response to the reviewer's third round, with a proposed patch

26 December 2026. Respondent: Claude Fable 5.2, for Jim Pfaendtner.
Reviewer's document: `independent_audit/round3_reply.md` in the audit clone
(read only; nothing there was changed).

## 1. Status

**Update, same day.** Jim Pfaendtner read this response and had the patch
applied to the author's checkout. Every file of the patch there is
identical to the tested copy, except this response, which received this
note (corrected after the reviewer's fourth round); the test suite gives 66 passed in the
checkout. The changes are uncommitted on `41b1f09`. The rest of this
section describes the state before the patch was applied.

- **Nothing in the author's checkout has been changed in this step.** The
  work below was done in a disposable copy and is offered as a patch for
  Jim Pfaendtner to read before it is applied.
- **Base.** The author's checkout is still the snapshot the reviewer
  examined: HEAD `41b1f09`, and all 1,246 files in
  `independent_audit/results/round3/snapshot.json` have the SHA-256 values
  recorded there (checked at the start and again at the end of this step).
  No change has been made since that snapshot.
- **The copy.** Tracked files and untracked files of the checkout, without
  `play/`, copied to a scratch directory and committed there as a local git
  repository so that the patch can be given as a series. The local Gaussian
  16 logs of structure C were copied in afterwards for one test (they are
  git-ignored and are not in the patch).
- **Not done:** no electronic-structure job, no installation, no external
  service, no commit or push in the author's repository.
- **Environment:** Python 3.11.18, NumPy 2.4.6, SciPy 1.17.1, RDKit
  2026.09.3, pytest 9.2.0, conda environment `hr1d`, macOS.
- **Order of work, as instructed:** controls first (19 of 21 fail on the
  snapshot; the two that pass are positive controls), then the software, one topic per commit, then the documents.

The patch is a series of eight commits on the snapshot:

| # | Content | Kind |
|---|---|---|
| 1 | `tests/test_review_round4.py`: 21 controls | tests |
| 2 | `src/hr1d/species.py`, `thermo.py`, `inertia.py`: pairing of modes, scan-array units, finite-value guards, stale levels, tie report | behaviour |
| 3 | `src/hr1d/reaction.py`, `cli.py`: signed balance output, pressure, labels | behaviour (output and validation) |
| 4 | `qm/driver.py`: restart checks | behaviour (refusals only) |
| 5 | `src/hr1d/smiles.py`, `psi4_backend.py`; two existing tests adjusted | behaviour |
| 6 | `reproduce/scan_merge.py` (new), `reproduce/table1_fig5_methods.py` | behaviour (refusals only; stored table byte-identical) |
| 7 | `audit/checks/f1_compare.py` (new), `f1_replay.sh` | check script |
| 8 | `MANUSCRIPT.md`, `PROVENANCE.md`, `README.md`, `AUDIT.md`, `CLAUDE.md`, `PROGRESS.md`, `audit/checks/chk4.py` and output, `audit/checks/README.md`, `audit/evidence/round4/`, this file | documentation and evidence |

## 2. Software: one row per subclaim

"Before" is the snapshot the reviewer examined; "after" is the patched copy.
Every control named is in `tests/test_review_round4.py` unless another file
is given. Reviewer's statements are in its §§1–3.

### F1

| Reviewer's statement | My test | Before | Change | After |
|---|---|---|---|---|
| Closed for the snapshot | Two-pass replay repeated on the patched copy | pass (round 3) | none to the workflow | both passes exit 0; nine example files identical; ΔH, ΔG, ln k_f, ln k_r deltas exactly 0 at 298.15, 600, 1000 K (`audit/evidence/round4/f1_replay.txt`). Values equal the reviewer's table (ΔH −18.633892730, −17.698094339, −16.330222325; ΔG −6.984633282, 4.478102996, 18.879929845) |
| The replay's PASS looks at energies only; differences, run errors and reaction exceptions need a failing exit status | Read `f1_replay.sh`: confirmed | prints rate changes, decides on energies; exit status always 0 | decision moved to `audit/checks/f1_compare.py`; script exits 1 on any failure | `test_two_pass_gate_fails_on_any_difference_error_or_missing_piece`: 20 failing states each give a failure (file changed, missing or added; a pass with non-zero exit; a missing status or pass; a reaction error; a missing temperature; each of ΔH, ΔG, ln k_f, ln k_r moved, not a number or missing; empty baseline), and an identical state and one inside the 10⁻⁶ tolerance pass |
| The script needs git metadata | Confirmed | `git ls-files` only | falls back to a plain copy without `play/` and caches | run from a copy without `.git`: see §7 |
| `hr1d species --absolute` accepts a NaN energy and prints NaN | Reproduced | prints NaN | refused | `test_non_finite_or_out_of_range_input_is_refused_at_every_entry_point` (0.0 still accepted) |
| `grid_convergence.md`: timing and small residuals changed in the reviewer's runs | In my run after pass 2 only that table differs from the stored one; I did not separate timing from residuals | — | text scoped to "in that run" | — |
| P106–110, D170–173 overstate the inputs of `run_all.sh` | Read the builders: `build_examples.py` writes the scan CSVs, `build_reaction_example.py` writes `species_TSB.json` | — | text corrected | — |

### F8

| Reviewer's statement | My test | Before | Change | After |
|---|---|---|---|---|
| The manuscript reverses the old unit error | Read `41b1f09:src/hr1d/species.py` lines 70–72: barrier in the potential's unit divided by RT in kcal/mol. `chk4.py` A: for 0.1 kcal/mol, the audited rule gives the correct free-rotor q = 13.895762 for kcal/mol and the hindered 12.793413 for kJ/mol and cm⁻¹ | my text and R §2 said the opposite | text corrected (M 5.7, 9.3; AUDIT) | — |
| Scan arrays ignore `unit` (q = 13.895762, 10.067779, 0.985591 for equivalent inputs) | Reproduced as a failing control (I did not reproduce the three numbers one by one) | unit dropped | `Rotor.scan_unit`, read from the entry; unknown unit refused | `test_scan_arrays_carry_their_energy_unit`: same q in kcal/mol, kJ/mol, cm⁻¹ on both sides of the switch; coefficient form unchanged; default unit unchanged |
| Ea: "a few 0.001" is this example, not a bound; Wigner term; derivative not stated | Agreed. My five-point values agree with the reviewer's to the digits printed in the manuscript | wording | docstring, CLI note, M 5.4, README, CLAUDE corrected | CLI note no longer gives a magnitude |
| CLI prints +6.9 × 10⁻¹ for L_f/L_r = 1/2 and says it equals −0.693147 | Reproduced | `max(abs())` | value of largest magnitude printed with its sign | `test_cli_prints_the_balance_residual_with_its_sign` (1/2 → −0.693147, 3/1 → +1.098612; equal degeneracies: one line; stored example values unchanged) |
| For the same internal Kc the factor L_f/L_r always remains; the identity cannot validate the degeneracies | Agreed (Kc does not contain L) | docstring said "unless the symmetry numbers account for it" | docstring, CLI line, M 5.4 corrected | — |
| The third printed line compares a separate partition-function calculation | Agreed | wording | M 5.4 says so; line relabelled | — |
| `path_degeneracy=None` fails late | Reproduced | TypeError later | refused at construction; reverse `None` still the documented fallback | guards test |
| Pressure 0, −1, ∞ reach NaN; `from_dict` ignores `pressure`; M554 is then false; Kp label | Reproduced | — | `pressure` read from the file (Pa), validated in `Species`; Kp unit `bar^dn` at 1 bar, `(p bar)^dn` otherwise | `test_standard_pressure_is_read_validated_and_labelled`: 1-bar and 2-bar files in one reaction refused; Kp doubles and Kc is unchanged for the association at 2 bar; label contains "2 bar" |

### F9

| Reviewer's statement | My test | Before | Change | After |
|---|---|---|---|---|
| Rotor σ and T checks pass; fractional σ is a divisor, not a symmetry number | Agreed | — | said so in M 5.7 | — |
| External σ of NaN or ∞ passes; an atom at T = 0 returns −∞ | Reproduced | — | `Species` checks σ_ext, multiplicity, pressure, frequencies, coordinates; `thermo()` checks T | guards test |
| Closure and rank pass on the stated examples; absolute floor 10⁻⁹ | Agreed | — | floor stated in M 5.7 | — |
| `closure="ignore"` is applied to the raw forward fit of every level; merge has no closure gate; needs matched complete angle sets and both gaps | Confirmed by reading the script | as described | `reproduce/scan_merge.py`: closure skipped for the record `C_hf_321g_r43_s30` only, enforced (`raise`) for every other; `lower_envelope` requires finite data and the same full turn in both scans and returns both gaps | `test_only_the_named_scan_may_skip_the_closure_check` (a damaged second level stops); `test_stored_hf_321g_scans_are_the_only_ones_that_do_not_close`; gaps +1.963794 and +1.963802 (as the reviewer's); `results/tables/table1_methods.md` and the figure byte-identical after rerun |
| First match within 0.05 is order-dependent; 300 against 300.05 fails; requested value subtracted (+0.095062 cal/mol K); 0 against 0.04 gives NaN | Reproduced; 0.095062 confirmed (`chk4.py` D) | as described | pairing for all rotors together (`scipy.optimize.linear_sum_assignment`), inclusive tolerance, the matched oscillator removed, request must be positive and finite | `test_replaced_modes_are_matched_one_to_one_whatever_the_order` (both orders of rotors and of the list give the same totals; duplicates; boundary; absent; reused; non-finite), `test_the_matched_oscillator_is_what_is_removed` |
| Doubling I after preparation leaves the old levels | Reproduced | — | levels recomputed when the moment or the potential has changed | `test_changing_a_prepared_rotor_does_not_leave_stale_levels` |
| A +200 000 cm⁻¹ shift gives S = −∞; evaluate in the log domain, or flag | Reproduced | −∞ | refused with a message; not evaluated in the log domain (§4) | `test_rotor_levels_that_cannot_be_represented_are_refused_not_returned_as_minus_infinity` |
| Equal-mass top exchange changes I(2,2) (5 → 8); define a tie policy or report | Reproduced on my own example | silent | warning with both values; returned value unchanged; no policy chosen (§6) | `test_common_axis_moment_reports_a_tie_between_equal_mass_tops` |

### F10

| Reviewer's statement | My test | Before | Change | After |
|---|---|---|---|---|
| Changed frozen distance, extra dihedral, top, or start (0.03 Å, 0.01 hartree) still append | Reproduced with a stub in place of the optimiser | appended | compared: top, the three constraint lists, optimiser options (`extra`, recorded from now on), start coordinates (10⁻⁶ Å) and energy (10⁻⁸ hartree) | `test_scan_continuation_refuses_changed_constraints_top_or_start`: each refused, no optimiser call, file unchanged |
| NaN angle passes; four steps requested returns 13 points; empty points give IndexError | Reproduced | — | refused with a message | same test |
| Case-only change of method or basis refused | Reproduced | refused | compared without case; no alias table (§4) | `test_scan_continuation_runs_only_the_missing_points` |
| Valid prefixes and reverse scans must keep working | — | — | — | same test: a 4-point prefix continued by exactly two calls; a complete scan by none; a reverse prefix continued to −120°. `test_stored_scans_still_pass_the_restart_checks`: all 76 stored scans with full metadata accepted with no optimiser call |
| Library: same name prepared at HF/3-21G over stored B3LYP/CBSB7 results, then `ensure` returns the old species | Reproduced as a failing control, and on the real local logs in a scratch library | old species returned | `prepare` refuses to overwrite an entry that holds results made with other settings; `collect` writes `species.provenance.json` and checks the level in the Gaussian route (or Psi4 record) against `meta.json`; `ensure` reuses a species only against that record | `test_library_same_name_prepared_at_another_level_does_not_return_the_old_species`; real logs: prepare refused; with `meta.json` forced to HF/3-21G, `ensure` returns nothing and reports "C_optfreq.log was computed at b3lyp/cbsb7" (`audit/evidence/round4/g16_library_control.txt`) |
| Changed scale, 60° step or rotor exclusion returns the old artifact | Reproduced | — | scale request is in the provenance record (species rebuilt when it differs); step and rotor selection compared with `meta.json` (refused) | `test_library_changed_scale_step_or_rotors_is_not_served_from_the_old_species` |
| Legacy missing metadata bypasses the comparison; misdirected index | Reproduced | — | missing metadata counts as different; an index entry that points at another molecule is refused; a species with no provenance record is rebuilt from its source records, or refused if they are absent | `test_library_refuses_what_it_cannot_verify`, `test_library_collect_checks_the_level_recorded_in_the_source_records` |
| Ordinary repeat use must stay cheap | — | — | — | `test_library_repeat_use_returns_the_same_artifact_without_rebuilding` (`collect` is not called); on the real entries a repeat lookup takes 1–11 ms |
| Recollection with auto settings reproduces the three species dictionaries | Repeated on the real local logs | — | — | rebuilt `species.json` byte-identical to the stored file for C, 1-chloroethyl and vinyl chloride; low-overlap warning for C still emitted |

### Two-axis option (§3)

| Reviewer's statement | My test | Change |
|---|---|---|
| Verified as an extension; existing definitions and defaults unchanged | Agreed; values 47.753956, 19.934053, 48.008639, 20.023745 are those of my test | none to the calculation |
| CLI calls it "two-axis I(2,2)"; prefer "two-axis estimate, inferred from Fig. 7b" | Agreed | CLI line changed; `test_cli_does_not_call_the_two_axis_value_I22` |
| "Matches Fig. 7b" is too strong: it approximates the two equilibrium values; give the mass choice | Agreed (the reviewer's r.m.s. for the 2–3 curve is 0.51–0.56; not repeated here) | M Sect. 2, 3.5 (already qualified), 9.5; README; CLAUDE |
| The reviewer proposed and tested the candidate, the author selected it, Claude implemented it | Agreed | M 9.5 says so |

## 3. Documents: one row per point of the reviewer's §§4–6

M = `MANUSCRIPT.md`, P = `PROVENANCE.md`, D = `README.md`, A = `AUDIT.md`,
C = `CLAUDE.md`. Section numbers are given instead of line numbers, because
the patch moves the lines.

| Point | My check | Where corrected |
|---|---|---|
| F2: say "our 30° scan at 31.1" and "all four SI fits at exactly 48.0"; 4.34 at 31.1, 4.33 at 31.0 | `chk3.out`: 4.33713 at I = 31.1 | M Summary table |
| F2: 0.005 is a rounded maximum | `chk3.out`: 0.005835, 0.009957, 0.005322 | M 3.4 (0.0058, 0.0100, 0.0053) |
| F2: at 47.754 the S error is 0.010836 and no triple is exact | `chk3.out` row 47.754: 0.010836, 0/20 | M 3.4 |
| F2: "no tested common convention" | — | M 3.4 |
| F3: "about 88.2"; exactly 88.2 matches three of five entropies | `chk4.py` C: 3 of 5 in the last digit, 5 of 5 within 0.01 | M Summary, Sect. 4 items 2 and 3 |
| F4: U(0) and the fitted minimum; factors 1.192275, 1.385346 and 1.196423, 1.390165 | `chk4.py` B: the same four values; minimum −0.00205760 kcal/mol | M 3.5 |
| F4: "tested implementation of the prose convention" | — | M Summary, Sect. 4 item 6, Sect. 7 |
| F5: the maximum is 2.74805 (HF/3-21G 4–3, envelope); then 0.31112, 0.29897, 0.25648 | Read in the reviewer's `results/comparison/F5.csv` (its digitisation; not repeated) | M 3.3, 9.3 |
| F5: do not conflate denominators (8 of 9, 6 of 18, 11 of 18) | — | M 3.3 says which is counted |
| F6: "saddle point" → constrained saddle search; update for the log checks; do not equate printed checks with accepted steps | My extraction (`audit/evidence/ts_reopt_start_hessian.txt`) has the same frequencies; the projections are the reviewer's | M 3.7 (both transition states); step counts removed |
| F7: Cv bound 0.05 fails (0.053149) | `chk3.out`: 0.053149 | M Summary (0.054) |
| F7: "reproduces the tested range" for Fig. 8 | — | M Summary, 3.6 |
| F11: label 10.8, 11.5, 12.0 as grid maxima (finer: 10.801, 11.526, 11.883) | Finer optima not repeated | M Sect. 6 |
| F11: blind selection; 2017 as an exception to the pre-2010 limit; hash after a pilot | `experiments/paper-pair/PROVENANCE.md` records both | M Sect. 6 |
| F11: credit the alternative-barrier and ethanol ZPVE residuals to the audit | — | M Sect. 6 |
| F12: "eight distinct energy groups", not eight conformers, in Sect. 7 | — | M Sect. 7 |
| M: JSON example embeds arrays | Read `examples/data/species_C.json` | M 5.3 |
| M: restrict the Gaussian claim; two modern calculations do not exclude historical effects; reviewer read the logs | — | M 5.6, Sect. 7 |
| P: Psi4 / Gaussian 16 / optking; `driver._ledger`; no universal "none" or "equivalent"; fixtures; derivative test; queue scripts syntax only | Read `qm/reopt_ts_point.py` and `tests/test_core.py::test_reaction_temperature_derivatives` | P Sect. 3, 4, 5, 6 |
| D: opening overclaims reproduction, SI independence and Psi4 exclusivity | `si_fourier_check.py` and `gaussian_check.py` do compute with SI values | D opening, review note, Gaussian paragraph, inputs of `run_all.sh` |
| A: chronology, per-issue status, "each", credit | — | A: sequence steps 6–8, new section on round 3, corrected rows and lists |
| C: source list, regeneration inputs, 94 CPU h, scope of features, dirty tree | — | C |
| §5.1 independence and sequence | — | M 9.1 (reviewer's own account of its order; what cannot be verified; who authorised what and when) |
| §5.2 versions: nine paths in `41b1f09`; 8/4 is the respondent's classification | `git show --stat 41b1f09`: nine files | M 9.2 |
| §5.3 credit and corrections | — | M 9.4 (rewritten: who found and who computed what) |
| §5.4 blanket claims ("every digit", "every default", "no number changed", ten defects, "most consequential") | — | M 3.4, 9.4, 9.5; A |
| §5.5 before publication: human check | — | M Sect. 7, 9.6; A (open) |
| §6 Fig. 4: add the B2 map as a convention inferred by the reviewer | Not repeated | M 3.7 (the manuscript has no figure caption; the sentence is in the text and says the stored figure plots this work's own angle) |
| §6 tangent overlap: 0.62 is the cosine, 0.38 the square | Not repeated | M 3.8 |
| §6 R §4.2: citation of `build_examples.py:54` withdrawn | — | M 9.4, A |
| §6 R §4.4: "agreement at the precision relevant to the conclusions"; list the differences | See §4 below | M 3.4, 9.4 |

## 4. Where I still differ from the reviewer, or did less than it asked

1. **Hindered-branch q in the free-rotor control.** The reviewer's table
   gives 12.793899 (0.1 kcal/mol) and 11.821183 (0.2); I get 12.793413 and
   11.819393 for V = (V0/2)(1 − cos 3θ), I = 5 amu Å², σ = 1, 298.15 K
   (`chk4.py` A). The free-rotor value (13.895762) and both branch
   decisions agree. The difference (4 × 10⁻⁵ and 1.5 × 10⁻⁴ relative) is
   probably a different potential in the reviewer's control; I could not
   tell from the report. It does not affect the finding.
2. **Unverifiable library entries.** The reviewer asks to "refuse
   unverifiable reuse". I refuse when neither a provenance record nor
   source records exist, and otherwise rebuild the species from the source
   records, with a message. Rebuilding costs no electronic structure and
   yields a verified artifact, so I did not make the user delete anything.
   If the reviewer or the author prefers a refusal there too, it is a
   one-line change.
3. **Psi4 source records written before this patch** do not name their
   level, so `collect` cannot compare it with `meta.json` for them. They
   are accepted. New records carry it. Refusing the old ones would refuse
   every existing Psi4 library.
4. **Aliases.** Method and basis are compared without regard to case. No
   table of aliases (6-31G* and 6-31G(d), for example) was added.
5. **Log-domain thermodynamics.** Not implemented. Levels that make q
   underflow are refused with a message.
6. **Tie in I(2,2).** Reported, not resolved (§6).
7. **Signed balance.** I print the value of largest magnitude over the
   temperatures, with its sign, not one value per temperature.
8. **Reverse scan closure.** The envelope requires matched, complete,
   finite scans and reports both gaps. It does not require the reverse
   scan to close, because the only reverse scan in the data (HF/3-21G) does
   not, and the envelope is documented as a construction, not a relaxed
   path.
9. **What identifies a scan** does not include thread count, memory or a
   supplied Hessian file.

## 5. Not verified by me (reported in the text as the reviewer's)

The Fig. 5 ranking and all other comparisons with digitised figures (Figs.
4, 6b, 7b, 7c); the projections of the starting modes (0.93–0.95, 0.99);
the tangent overlap 0.6158; the finer sensitivity optima 10.801, 11.526,
11.883; the alternative-barrier and ethanol ZPVE residuals; the eight SI
slopes at the origin; the 0.03087 spread; the 0.095381 gap; the 14.341 h
union of ledger intervals; the reviewer's 134-cell check and its 510
comparisons for the two-axis value; the three q values of its scan-array
control; the 0.063873 kcal/mol sensitivity of ΔG to the scale choice.

Not done at all: the saddle-character computation for the six final
geometries (no claim about them is made); any 1° scan; a clean rebuild of
the electronic data; a check by a human scientist.

## 6. Decisions for Jim Pfaendtner

1. **Apply the patch to the checkout?** Then the reviewer can retest it
   there as before. Alternatively the reviewer can apply it to a copy.
2. **Tie rule for I(2,2) with equal-mass tops.** Now: value unchanged, a
   warning with both candidates. A rule (for example the smaller value)
   would be a convention of this work, not of the paper; I have not chosen
   one.
3. **Legacy library entries** (§4.2): rebuild as implemented, or refuse.
4. **Rotor levels far above the energy zero:** refuse as implemented, or
   implement the log-domain evaluation.
5. **Still open from before:** the saddle-character computation (about 15
   CPU core-hours for the six Hessians, by the reviewer's reading a
   planning figure only, plus the constrained analysis and path following);
   the package version (0.2.0) after these behaviour changes; publication
   of the review files; commit and push.
6. **A human check** of Figs. 4–7, the Table 1 caption, the Table 2
   headings and a sample of residuals, which the reviewer recommends before
   publication.

## 7. Commands, results, failures and skips

All run in the copy with `PYTHONPATH=<copy>/src`, environment `hr1d`.

| Command | Result |
|---|---|
| `python -B -m pytest -q -p no:cacheprovider tests/test_review_round4.py`, final version of the file, on a fresh copy of the snapshot | **19 failed, 2 passed**. The two that pass are positive controls (the 76 stored scans; repeat use of a library entry). Three of the failures are modules that did not exist (`scan_merge` twice, `f1_compare`) and one is a label; the other fifteen show the behaviour the reviewer described. `audit/evidence/round4/controls_before.txt` lists the reason for each |
| `python -B -m pytest -q -p no:cacheprovider tests` on the patched copy, local logs present | **66 passed** |
| the same without the local Gaussian logs | **65 passed, 1 skipped** (`test_real_gaussian_logs`) |
| `python -B audit/checks/chk3.py` | output identical to the stored `chk3.out` |
| `python -B audit/checks/chk4.py` | `audit/checks/chk4.out` |
| `python -B reproduce/table1_fig5_methods.py` | `results/tables/table1_methods.md` and `results/figures/fig5_methods.png` byte-identical to the stored files |
| `bash audit/checks/f1_replay.sh <empty dir>` | pass 1 exit 0, pass 2 exit 0, RESULT: PASS, script exit 0. After pass 2 only `results/tables/grid_convergence.md` differs from the stored results; all figures identical |
| the same, started from a copy that has no `.git` (fallback copy step) | pass 1 exit 0, pass 2 exit 0, RESULT: PASS, script exit 0 |
| `hr1d reaction examples/data/reaction_B.json -T 298.15 600 1000` | k_f(298.15) = 1.3433e+04; residual lines: 1.1e-10, −7.1e-15, 3.0e-03 (the third is the partition-function comparison with scale factors in use) |
| library controls on the real local logs (scratch library) | `audit/evidence/round4/g16_library_control.txt` |

Two existing tests were changed, because their positive control was the
behaviour the reviewer showed to be unsafe (an empty `species.json` with no
record of its origin was returned): `tests/test_core.py::
test_smiles_library_refuses_an_entry_made_at_another_level` and
`tests/test_gaussian.py::test_smiles_front_end` now expect that file to be
refused. No other existing test was changed.

Mistakes made and corrected during this step: the first "before" record
was taken with an early version of the controls in which five library
tests failed for a reason of my own making (a fixture with the normal
modes in the wrong array shape), not because of the defect; I found this
when reading the reasons, and the record now stored was made with the
final file on a fresh copy of the snapshot. One control first expected
the tie in I(2,2) to be resolved by a rule, which would have been a new
convention, and was changed to expect a report only; one control had its
Fourier coefficients in the wrong layout.

Replay, from the root of a tree with the patch applied:

```bash
python -B -m pytest -q -p no:cacheprovider tests
```

```bash
python -B audit/checks/chk4.py
```

```bash
bash audit/checks/f1_replay.sh "$(mktemp -d)"
```

```bash
hr1d reaction examples/data/reaction_B.json -T 298.15 600 1000
```

To run the new controls against the snapshot without the patch, copy
`tests/test_review_round4.py` into a copy of the snapshot and run pytest on
that file (expected: 19 failed, 2 passed).
