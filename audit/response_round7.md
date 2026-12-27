# Response to the seventh round of the independent review

Respondent: Claude Fable 5.2 (Anthropic), in Claude Code, at the direction
of Jim Pfaendtner. 27 December 2026.

Answered here: the reviewer's seventh-round report
(`independent_audit/round7_reply.md` in the reviewer's audit directory,
which is not part of this repository), an acceptance review of commit
`16a6443dd4573c5a30a9566ca609855ae1083fba` (version 0.4.0, local, not
pushed). Release recommendation of that report: **hold**.

Two assessments are kept apart throughout, as before. **(a) Software
acceptance**: this document. **(b) The reproduction of the 2007 paper**: a
substantial partial reproduction; unchanged by this round and not
discussed here beyond Sect. 10.

## 1. Status

- The three release blockers (A1, A2, A3) were reproduced on an untouched
  copy of `16a6443` and are corrected. Every Class B finding was
  reproduced and is corrected, with the limits stated in Sect. 3.4.
- Tests were written before the corrections and run on that copy: 231
  tests, of which 126 fail and 105 pass there (Sect. 2). On the corrected
  tree all pass.
- The whole suite is 537 tests. With the local Gaussian logs: 537 pass
  under default and single-thread settings. Without them: 531 pass and
  six are skipped, under both settings (Sect. 6).
- None of the 593 stored example values changes against `16a6443`
  (Sect. 6). The three real Gaussian entries and the real Psi4 library
  are built and served byte for byte as before.
- No electronic-structure calculation, no installation, no external
  service. Nothing is committed, pushed or tagged. The version is 0.4.0.
  The reviewer's directory was read and not written to. `play/` was not
  read or touched.
- None of this has been retested by the reviewer.

My own assessment is in Sect. 13. In short: I believe the corrected tree
meets the finite acceptance list as restated in Sect. 11, and I do not
think that this belief is worth much by itself, because I held the same
belief about the two candidates before it.

## 2. Tests first, and what their failures show

`tests/test_review_round8.py` (231 tests) was written before the
corrections. Run on an untouched copy of `16a6443` with only that file
added (`audit/evidence/round8/tests_round8_on_candidate.txt`, which lists
every failure with its error line and class):

| Class | Count | Meaning |
|---|---|---|
| B | 108 | Behaviour: the candidate accepted, served or computed what the corrected code refuses or computes otherwise, or refused valid input |
| C | 12 | A Python error, or another message, where a clean refusal is expected (ten malformed rotor lists, a step of 0, a step of NaN) |
| N | 4 | A note or a status that did not exist; the failure shows no wrong number (stereochemistry note; unverified without RDKit; identity left open by the bond criterion; note for an energy at another geometry) |
| I | 2 | A function that did not exist (`checks.cm2`, `assign.check_reload`) |
| pass | 105 | Positive controls and cases the candidate already refused |

The 108 are not 108 defects. Twenty-one of them are one defect seen at 21
arguments (the oscillator), twelve are one seen at twelve spellings (MP2
in a route written with commas or as `MP2=Full`), and so on. By finding:
A1 13, A2 9, A3 9, method recognition 26, printed symmetry number 6,
record equivalence and types 9, planning 4, execution 10, oscillator 21,
and one for the extended scan-point check. A pass on the candidate can
reflect an earlier unrelated refusal. The counts say nothing about when a
test was written; that the file preceded the corrections is my statement
and the reviewer cannot check it from the tree.

The reviewer's own counterexamples are repeated by a separate script,
`audit/checks/chk8.py`, on the copy of the candidate and on the corrected
tree (`chk8_before.out`, `chk8_after.out`).

## 3. The findings, one by one

Each row: what the candidate did (reproduced here), the cause, the
correction, and the test. "Reproduced" means I obtained the behaviour
with my own script on my copy of `16a6443`. Numbers marked (R) are the
reviewer's and were obtained here too.

### 3.1 A1: identity of a library entry

| Subclaim | Candidate | Cause | Correction | Test |
|---|---|---|---|---|
| Real ethanol entry, `meta.json` relabelled `COC`, served as dimethyl ether | Served, "record checks passed": ΔH 20.273, ΔS 30.922, ΔG 11.053, K values 7.9037e-09 and 1.9201e+11 (R) on a copy of the real Psi4 library; the same with the index unchanged, edited or absent, for both programs | The library compared the records with `meta.json` and never `meta.json` with the molecule; the request was matched to the entry by the SMILES string in `meta.json` | The entry is compared with its SMILES: element counts, formal charge, and bonds of the starting structure, the frequency structure and the structure in `species.json`; bonds from interatomic distances (1.3 × covalent radii, the criterion that already decides the rotating groups), matched to the SMILES graph in any atom order. Contradiction: refused, at collection, lookup, plan and run | `test_relabelled_entry_is_not_served_as_another_isomer` (6), `chk8.py` A1 |
| `C` accepted for the nine-atom record | Served | As above | Element counts compared | `test_methane_is_not_accepted_…` |
| Charge | An entry relabelled with a charged SMILES was served | As above | Formal charge of the SMILES against `charge` | `test_charge_of_the_entry_…` |
| Index | Not compared in the reverse direction | The index was read from request to directory only | Where `index.json` exists, the directory must be listed under the entry's SMILES and under no other; a missing index is not a contradiction | `test_index_that_names_the_directory_otherwise_…`, `test_library_without_an_index_…` |
| Structures in the records | A frequency record or a scan point holding another molecule's coordinates was accepted if atoms and order agreed | Geometry of the records was checked for shape, not for bonds | Frequency structure against the SMILES; every scan point against the bonds of the frequency structure (broken: beyond 1.5 × radii; formed: below 1.15 ×) | `test_structure_in_a_record_must_be_the_molecule_named`, `test_gaussian_scan_point_with_other_bonds_is_refused`, `test_scan_point_is_judged_…_with_a_margin` |
| Equivalent representations preserved | — | — | Another spelling of the SMILES is the same molecule (canonical form compared); a record in another atom order is matched by graph | `test_equivalent_smiles_reach_the_same_entry` (5), `test_another_atom_order_is_the_same_molecule` (2) |
| Contradictory against cannot be established | — | — | Bonds that fit the SMILES only at 1.2 or 1.4 × radii: unverified, with that reason. No RDKit: unverified. Neither is a refusal | `test_identity_that_one_bond_criterion_leaves_open_…`, `test_without_the_means_to_compare_…` |
| Intact neighbours | — | — | Unchanged: the six real entries and every earlier fixture are served as before | `test_intact_neighbours_…`, `real_records.txt`, `psi4_real_records.txt` |

*Note added after round 8 (27 December 2026).* The index row above says
that where `index.json` exists "the directory must be listed". That is not
what the code does, as the reviewer found: a directory the index does not
list is used, found by its own `meta.json`; a directory listed under
another molecule is refused. The reviewer accepted the behaviour and the
wording is corrected in the documents (`audit/response_round8.md`,
Sect. 4).

Not compared, and said so by the software: stereochemistry, isotopes,
bond orders, the spin state. A SMILES that names stereochemistry or an
isotope gives a note stored with the build. Two stereoisomers are
therefore one entry as far as these checks go. This is a limit, listed in
Sect. 10 under B.

An error of my own found by this check: a round-7 test of mine built a
"carbon dioxide" with the atoms in the order C, O, O at the coordinates
of O, C, O. The new check refused it. I corrected the input (Sect. 4).

### 3.2 A2: the mode a rotor replaces, as written to the file

| Subclaim | Candidate | Cause | Correction | Test |
|---|---|---|---|---|
| Modes at 250.01 and 250.015 cm⁻¹, rotor assigned to the second | The species file removes the first. In my four-atom control S(300 K) = 58.6791721267 where the assigned mode gives 58.6792427346 cal mol⁻¹ K⁻¹; marked verified. (The reviewer's control has another geometry and other numbers; I did not copy it) | `assign.py` rounded the frequency list with NumPy and the rotor's `frequency` with Python's `round`. 250.015 is stored as a binary number slightly below the decimal; the two rules gave 250.02 and 250.01 | One function, `checks.cm2`, rounds every frequency that is written or compared: the list, the rotor's frequency in both code paths, and the grouping key of `choose_modes`. It is the rule the lists always used, so stored files do not change | `test_rotor_removes_the_mode_it_was_assigned_at_rounding_boundaries` (12 pairs), `test_direct_build_and_one_rounding_rule` |
| Several rotors | Modes 1 and 2 removed in place of 2 and 3 | Same | Same | `test_two_rotors_at_rounding_boundaries` (5) |
| Duplicates, forced modes | Correct on the candidate | — | Unchanged; tested with the new rule | `test_modes_that_are_equal_in_the_file_are_interchangeable` (6), `test_mode_given_by_hand_at_a_rounding_boundary` |
| Round trip | Not checked | The assignment and the file were never compared | `assign.check_reload`: every species built by the library or by `build_species` is read back with `Species.from_dict`, and the multiset of frequencies it removes is compared with the assignment. A difference stops the build | `test_a_species_that_would_not_reload_as_assigned_is_not_written` |
| Entropy against explicit assignment | — | — | The entropy of the built file equals that of a species with the assigned mode removed by hand | in the first test above |

The reviewer suggested carrying the mode's index "when needed". I did not
add it for automatically assigned rotors. With one rounding rule the
rounded frequency determines the set of removed frequencies, which is all
the thermodynamics depend on, and the read-back check tests exactly that
on every build. Writing an index would change every species file and the
three stored Gaussian entries, for no gain I can show. If the reviewer
finds a case in which the frequency does not determine the set, the index
is the remedy and I would add it.

### 3.3 A3: the energy of a Gaussian frequency log

| Subclaim | Candidate | Cause | Correction | Test |
|---|---|---|---|---|
| Second SCF line after line 2294 of the stored log of C | Verified build with −1077.09021028 in place of −1077.09025028 hartree (R) | `parse_log` took the last energy before the frequencies; only the scan reader counted energies per geometry | The file is divided into jobs at Gaussian's termination lines. The job is the one that printed the frequencies (without frequencies: the last that holds a geometry or an energy). In it, the energies of the job's kind after its last geometry are collected: exactly one is taken; none, or two or more even if equal, and `energy_hartree` is absent with the line numbers in the message | `test_real_log_with_a_second_scf_line_after_line_2294`, `test_second_final_energy_in_a_frequency_log_is_refused` |
| Optimisation iterations preserved | — | — | The energies of earlier optimisation steps precede the last geometry and are passed over; the three stored logs give the stored species byte for byte | `test_energies_of_the_optimisation_before_the_frequency_job_do_not_conflict`, `real_records.txt` |
| Linked jobs | — | — | An optimisation followed by a frequency job in one file is read from the frequency job, whose closing line must be a normal termination; a frequency job that prints no energy for its structure does not take the energy of the job before it | `test_energy_of_an_earlier_job_is_not_taken_for_the_frequency_structure` |
| `--energy-log` with its final termination cut | A species was written | The override asked only whether the file held a normal termination anywhere before the energy's job ended | The job that printed the energy must end normally; no error termination, not truncated; exactly one final energy; the same charge and multiplicity as the frequency log; the same atoms. A geometry that differs by more than 0.001 Å in an interatomic distance gives a note, not a refusal | `test_energy_override_…` (1 positive with three forms, 7 refused, 1 note), `test_real_log_as_override_without_its_final_termination` |
| MP2 | The correlated energy was read when the route was recognised | — | The same binding for `EUMP2`; an MP2 job without its MP2 energy gives no energy | `test_mp2_frequency_log_binds_the_correlated_energy` |
| Library, `hr1d g16`, Python | — | — | One reader serves all three; the library refuses an entry whose frequency log gives no energy; `hr1d g16` stops; `parse_log` returns `energy_hartree: None` and a reason | tests above |

Limits: the first route of a file decides the level and the kind of
energy for the whole file, so a file that chains jobs at different levels
is not supported; a log of an optimisation alone gives no energy and
cannot be an energy log. A single-point log can.

### 3.4 Class B, each item

| Item (report Sect. 3) | Candidate (reproduced) | Disposition | What was done | Test |
|---|---|---|---|---|
| Oscillator, S and Cv NaN at x = 10³⁰⁸ and at the largest finite number, ZPE off | NaN | **Corrected** | The zero tails are returned before the multiplication that overflowed; any non-finite S, Cv, E or ln q raises an error. N1 is restated for representable results (Sect. 11) | `test_harmonic_oscillator_gives_numbers_or_an_error_for_every_finite_input` (30 combinations of frequency, temperature and ZPE), `…at_the_reviewers_two_points` |
| Consent from the stored status | Status "unverified" with reason "bogus" forced `--accept-unverified` where a fresh build verifies | **Corrected** | With all sources present, the species is rebuilt first and the permission is decided from the rebuilt status | `test_consent_is_decided_from_the_records_…`, `test_consent_is_still_needed_when_the_records_call_for_it` |
| Type-sensitive comparison | Recorded charge `false` survived reuse | **Corrected** | Stored and rebuilt records are compared as serialised JSON, where `false`, `0` and `0.0` differ | `test_stored_record_is_compared_…type_for_type` (6) |
| Malformed metadata | `rotors=[null]`: AttributeError at lookup | **Corrected for the shapes tested** | The shape of `meta.json` is checked before use at lookup, plan and run. Six malformed rotor lists are tested; I do not claim every malformed JSON is refused cleanly | `test_malformed_rotor_list_is_refused_cleanly_everywhere` (12) |
| Printed symmetry number | 2.9 read as 2 | **Corrected** | Whole token read; must be digits, at least 1 | `test_printed_rotational_symmetry_number_is_read_whole` (8) |
| Energy-kind recognition | `#P Opt,CCSD(T)/STO-3G` with CCSD(T) energies printed: SCF taken; B2GPPLYP: SCF taken | **Corrected within the supported scope; blanket guarantee withdrawn** | Route read at blanks and commas; closed list of SCF methods (`gaussian.SCF_METHODS`, 272 names with R/U/RO and LC- prefixes) and MP2; an unrecognised method, no method, both kinds, or a printed energy of another kind is refused; nothing defaults to SCF. Also found and corrected: MP2 in a route written with commas, and `MP2=Full`, were refused by the candidate | `test_route_that_does_not_name_a_recognised_energy_is_refused`, `test_recognised_methods_…` (68), `test_printed_energy_of_another_kind_…` (10) |
| `--plan`, step | 0: ZeroDivisionError; −30: −12 optimisations per scan | **Corrected** | Plan and run share one preflight (`smiles._locate`); a request the run refuses is refused by the plan with the same message | `test_plan_refuses_a_step_the_command_would_refuse` |
| `--plan`, program | A Gaussian request over an empty Psi4 entry announced Psi4 | **Corrected** | Same preflight | `test_plan_says_what_the_command_will_do` |
| Execution preflight | `smiles run` reached the optimiser with HF frequencies in a B3LYP entry, an orphan scan, an unknown field; an automatic request with an unknown field reached the backend | **Corrected** | `smiles.run_problems` examines the entry and the records already in it; called by the command, by the automatic run and by the backend itself, before Psi4 is imported. A sound interrupted entry still runs (stub) | `test_explicit_run_checks_the_entry_…` (5), `test_explicit_run_of_a_sound_interrupted_entry_still_starts`, `test_automatic_run_checks_the_entry_…` (5) |
| Deliberate harmonic-only list against accidental removal | A rotor removed from `meta.json` with its scan left in the entry: served, verified, harmonic | **Corrected where the old scan remains** | A scan record that no rotor refers to makes the entry unusable, with the file named. If the scan file is removed as well, the entry is a harmonic-only entry and nothing distinguishes it from a deliberate one | `test_scan_left_behind_by_a_rotor_no_longer_listed_is_not_ignored` |
| Offline reuse | Stands on the stored record when a source is missing | **Documented, not changed** | As the reviewer describes it: reliance on matching cached evidence. The message says what cannot be re-examined. No promise of equivalent reconstruction is made any more | — |
| M2, arbitrary permutations of atoms of one element | Not proven detectable | **Partly covered, otherwise C** | An exchange that changes the bonds of a scan point is now refused; an exchange of equivalent atoms is not detectable and changes nothing that is computed | — |
| Existing B items of the last response (hand-entered rotor symmetry, force-field convergence, manual warnings, cost of the assignment search, fine grids) | — | **Deferred**, as the reviewer proposes | Listed in Sect. 10 | — |

### 3.5 Failure attribution (report Sect. 4)

Accepted. My sentence that the reviewer had found "at least five more"
failures was wrong: its finding was at least five in total against the
two I had claimed. Corrected in `MANUSCRIPT.md` Sect. 9.5 and by a dated
note at the head of `audit/response_round6.md`. I also accept that the
three crashes among the 13 are defects of use.

## 4. Earlier tests that were changed

Two inputs, no assertion weakened, no tolerance changed, no stored data
changed.

| Test | Change | Why |
|---|---|---|
| `tests/test_review_round7.py::test_atoms_and_linear_molecules_have_their_own_counts` | The made-up carbon dioxide now has its atoms in the order of its coordinates (O, C, O). Assertions added: the three-frequency case still fails for the count of vibrations, and the old C, O, O arrangement is refused as not the molecule | The old input was not carbon dioxide. The identity check refused it before the count of vibrations was reached |
| `tests/test_core.py::test_smiles_library_refuses_an_entry_made_at_another_level` | Its `meta.json` is now made by `S.prepare` and not written by hand with five fields. Assertion added: the five-field form is refused for having no list of atoms | A hand-made entry without a structure can no longer be compared with its SMILES |

## 5. Where I did less than, or other than, was asked

1. **No mode index in the file** (Sect. 3.2). The reviewer offered it
   "when needed"; I argue it is not needed and test the round trip.
2. **Multiplicity is not compared with the SMILES.** The request listed
   charge; spin state is a choice a SMILES does not fix (triplets,
   open-shell singlets). It is compared between `meta.json` and the
   records, as before.
3. **Stereochemistry and isotopes produce a note, not a status.** I
   considered marking such entries unverified and decided against it: the
   library would then mark every chiral molecule unverified for a property
   the method's thermochemistry does not use. This is for the reviewer and
   the first author to overrule.
   *Note added after round 8:* the reason is wrong and is withdrawn.
   Stereoisomers differ in structure, energy and vibrational spectra, and
   the thermochemistry of an entry is that of the isomer computed. The
   reviewer accepted the note as a stated limit of 0.4.0, not the reason
   (`audit/response_round8.md`, Sect. 4).
4. **A closed list of functionals.** The alternative to defaulting to SCF
   is to know which methods are SCF methods. The list holds the
   functionals of the Gaussian 16 keyword documentation as I know them,
   written from memory and not checked against the manual in this round;
   a functional missing from it is refused although its energy would be
   read correctly. Semi-empirical methods are not on it. This refuses
   legitimate input (Sect. 8) and is a decision for the first author
   (Sect. 12).
5. **Checks beyond the request**, each small: every scan point's bonds
   against the frequency structure; the structure in `species.json`
   against the SMILES; the note for an energy log at another geometry; a
   scan record without a rotor. They follow from the request to check
   structures and connectivity and to separate deliberate from accidental
   removal. None changes a stored result.
6. **N1** is both guarded and restated (Sect. 11), since "no non-finite
   output for finite positive x" cannot hold where the true value exceeds
   the largest number: there the function now raises an error.

Disagreements with the report: none of substance. Two precisions. The
report says 0.3.0 "refused the step" of a seven-interval scan; that is so
in the library, and `hr1d g16` of 0.3.0 read the same file
(`migrate8_0.3.0.txt`). And my A2 numbers are those of my own control, not
the reviewer's.

## 6. Numerical comparisons

Platform: macOS arm64, Python 3.11.18, NumPy 2.4.6, SciPy 1.17.1, RDKit
2026.09.3; Psi4 1.11 and geomeTRIC 1.1.1 installed and not run.

| Check | Result | Evidence |
|---|---|---|
| All tests, local logs present, default threads | 537 passed | `tests_after.txt` |
| The same, single thread | 537 passed | same |
| All tests, logs absent (copy of tracked and new files), default | 531 passed, 6 skipped | same |
| The same, single thread | 531 passed, 6 skipped | same |
| 593 values, corrected tree against `16a6443`, default threads | 593 numbers, 0 differ | `values_compare.txt` |
| The same, single thread | 593 numbers, 0 differ | same |
| 593 values against 0.3.0 (`8bbe6cd`), default and single | 4 of 593 differ under default threads (largest 2.8e-14, 2 spacings), 4 under a single thread (largest 2.8e-14); the same values as after round 7 | same |
| Two regeneration passes of `reproduce/run_all.sh` in a copy | Both passes exit 0; example files identical; ΔH, ΔG within 1e-6 kcal/mol and ln k within 1e-10 of the stored values (the script's own verdict: PASS) | `f1_replay.txt`, `stored_files.txt` |
| Three real Gaussian entries, built by both trees | Species and records identical between the trees and to the stored files; all "record checks passed" | `real_records.txt` |
| Real Psi4 library (three entries) | Served without rewriting; fresh collection gives the same species, record and messages; the 0.30 kcal/mol warning recurs | `psi4_real_records.txt` |
| 76 archived scans | Accepted, zero optimiser calls (the round-4 test, unchanged) | `real_records.txt` |
| Oscillator against 420-digit arithmetic | The round-7 tests, unchanged, pass | `tests_after.txt` |
| Oscillator, `16a6443` against the corrected tree, bit for bit | 4,097 values of x from ln 2 to just below 300, with and without ZPE: 0 of 8,194 results differ in q, ln q, S, Cv or E | `oscillator_bits.txt` |
| Mode ambiguity against enumeration | `chk7.py` on the corrected tree gives the output stored for round 7, line for line (2,000 problems, no disagreement) | `chk7_round8.out` |
| Defaults, I(2,1), I(2,2), I(2,3), two-axis option | The tests of earlier rounds, unchanged, pass; 12 reduced moments unchanged | `values_compare.txt` |

No numerical change was found, so there was none to investigate. The
skipped tests without logs are the four of earlier rounds and the two
real-log tests of this round; they are named in `tests_after.txt`.

## 7. Corrections of my own earlier statements (report Sects. 4 and 5)

| Statement | Correction | Where |
|---|---|---|
| The reviewer found "at least five more" non-behavioural failures | At least five in total against two claimed | `MANUSCRIPT.md` 9.5; note in `response_round6.md` |
| 0.2.0: ln q "log of a rounded q" | 0.2.0 has no `lnq` attribute (`migrate8_0.2.0.txt`) | Sect. 8; note in `response_round6.md` |
| "Step 360/7 with Gaussian: written, then refused when read" as the 0.2.0 behaviour | 0.2.0 read it; the refusal arose in 0.3.0 (library, step) and in the first candidate (closure); read again since the second candidate | Sect. 8 |
| Psi4 records "of 0.3.0 and earlier" in one row | 0.2.0: no level, no scan geometries. 0.3.0: level, no scan geometries | Sect. 8 |
| `AUDIT.md`: the README "does not serve as the single starting document" | It did, with caveats; my summary overstated the finding | `AUDIT.md`, round-6 table |
| `MANUSCRIPT.md` 5.7: ln 2 ≤ x < 300 with ZPE is "the only case the package itself uses" | It is the range of the bit-for-bit comparison; modes below about 144 cm⁻¹ at 298.15 K lie outside it | `MANUSCRIPT.md` 5.7 |
| Other correlated or composite methods "are refused" | For the methods tested by name; see Sect. 3.4 | `MANUSCRIPT.md` 5.7, `README.md`, `AUDIT.md`, `CLAUDE.md` |
| Values are checked for their type; warnings are repeated at every lookup; a lookup returns what a fresh build returns | Each held for the named cases and failed for others (printed symmetry number; stored status; `false` for 0). Now stated with the cases | same |
| `MANUSCRIPT.md` 9.1 and 9.2: round ranges; "uncommitted" for the state of round 6 | Rounds 2 to 7; the state the reviewer examined is commit `16a6443` | `MANUSCRIPT.md` 9 |
| Comments in the Gaussian reader that attribute the scan-angle deviations to rounding of the printed coordinates | Reworded: the cause is not isolated | `src/hr1d/gaussian.py` |
| README: the `--plan` example had no temperatures and no `--species`, the run beside it had both | The two commands are the same apart from `--plan` | `README.md` |

Kept as it was: the distinction between my first row-by-row inversion of
Table 3 and the reviewer's own, made after reading my response
(`MANUSCRIPT.md` Sects. 9.3 and 9.4).

## 8. Migration: corrections to the table of the last response, and what this round adds

The table of `audit/response_round6.md`, Sect. 8, stands with these
corrections. Each was run on copies of 0.2.0 (`41b1f09`), 0.3.0
(`8bbe6cd`), the first candidate, `16a6443` and the corrected tree
(`audit/checks/chk8_migrate.py`; `audit/evidence/round8/migrate8_*.txt`).

| Row | As printed | Correct |
|---|---|---|
| `include_zpe=False`, ln q | 0.2.0: "log of a rounded q" | 0.2.0 has no `lnq`; its result holds T, q, S, Cv, E. The row applies from 0.3.0 on |
| Step 360/7 with Gaussian | 0.2.0: "Written, then refused when read" | 0.2.0: read (library and `hr1d g16`). 0.3.0: refused by the library for the step ("scanned in steps of 51.4286 deg, meta.json says 51.4286 deg"), read by `hr1d g16`. First candidate: refused by both for the closure. Second candidate and now: read |
| Psi4 scan records "of 0.3.0 and earlier" | one row | 0.2.0 writes neither the level nor the scan geometries; 0.3.0 writes the level in both records and no scan geometries; from the first candidate on both are written. A 0.2.0 entry needs `--accept-unverified` for two reasons, a 0.3.0 entry for one |

The tests sample the table. I did not exercise every combination of
version and input, and I did not regenerate the earlier releases.

### Legitimate use that the corrected tree refuses and `16a6443` accepted

| Input | `16a6443` | Now | What to do |
|---|---|---|---|
| Gaussian log of a density functional that is not in `gaussian.SCF_METHODS`, or of a semi-empirical method | Read as SCF | Refused: the method is not recognised | Ask for the functional to be added (Sect. 12); there is no override |
| Gaussian frequency log that prints the energy of its final geometry twice (for example a job that repeats the SCF after the optimisation) | Last one taken | No energy taken; the library and `hr1d g16` stop | Give the energy with `--energy-log` from a log that has one; or split the file |
| `--energy-log` file with another charge or multiplicity, or whose own job did not end normally | Used | Refused | Use a log of the same species that ended normally |
| Library entry with a scan file that no rotor in `meta.json` refers to | Served, rotor harmonic | Refused | Move the scan file out, or restore the rotor |
| Library entry whose directory the index lists under another SMILES | Served | Refused | Correct the index or the entry, whichever is wrong |
| Hand-made `meta.json` without `symbols` and `coords`, with results present | Used in some paths | Refused | Prepare the entry with `hr1d smiles prepare` |
| Library used without RDKit installed | Status as recorded | Unverified: `--accept-unverified` | Install RDKit (the SMILES commands need it in any case) |
| Structure whose bonds agree with the SMILES at 1.2 or 1.4 but not at 1.3 × covalent radii | Verified | Unverified, with the reason | `--accept-unverified` after looking at the structure |
| Scan in which a bond stretches beyond 1.5 ×, or a contact closes below 1.15 ×, the covalent radii | Verified | Refused: the scan left the molecule | Inspect the scan; such a scan is not a torsion of one molecule |
| Oscillator arguments whose result exceeds the largest number | NaN or inf returned | Error | None needed in physical use |

Not a change for valid input: the frequency rounding (stored files are
identical); MP2 routes with commas or `MP2=Full`, which `16a6443` refused
and which are now read.

## 9. Evidence

All in `audit/evidence/round8/`. Temporary directory names are replaced
by `TMP` or `<tmp>`.

| File | What |
|---|---|
| `start_state.txt`, `end_state.txt` | State at the start (HEAD and the round-7 manifest hash) and SHA-256 manifest at the end |
| `chk8_before.out`, `chk8_after.out` | The reviewer's counterexamples, repeated on the untouched copy of `16a6443` and on the corrected tree |
| `tests_round8_on_candidate.txt` | The 231 new tests on the candidate, every failure with its error line and class |
| `tests_after.txt` | All tests, with and without the local logs, default and single thread; the skips named |
| `values/`, `values_compare.txt` | Sect. 6 |
| `f1_replay.txt`, `stored_files.txt` | Two-pass regeneration; stored data unchanged |
| `real_records.txt` | Three real Gaussian entries under both trees; the real-log tests; 76 archived scans |
| `psi4_real_records.txt` | The real Psi4 library: lookup against fresh collection |
| `chk7_round8.out` | The round-7 controls on the corrected tree (identical to `../round7/chk7_after.out` apart from temporary directory names) |
| `oscillator_bits.txt` | Bit-for-bit comparison of the oscillator with `16a6443` |
| `migrate8_*.txt` | Sect. 8, five versions |
| `privacy_check.txt` | Search of the changed and new files for local paths, user names and addresses |

Commands (from the repository root, environment `hr1d` active):

```bash
python -m pytest -q tests
```

```bash
PYTHONPATH=src python -B audit/checks/chk8.py PATH_TO_A_COPY_OF_THE_REAL_PSI4_LIBRARY
```

```bash
python -B audit/checks/chk5.py values.json
```

```bash
bash audit/checks/f1_replay.sh "$(mktemp -d)"
```

`chk8.py` without an argument leaves out the part on the real Psi4
library, which is not in the repository. Execution is tested with a stub
in place of Psi4; `chk8.py` prints the number of backend calls after each
refused case ("none").

## 10. What remains, classified

**A. Release-blocking: a wrong result without a message, or acceptance
without the required consent, in a supported path.** None known to me.
I said the same before rounds 6 and 7.

**B. Documented limitations of supported paths.**

- Identity: stereochemistry, isotopes, bond orders and the spin state
  are not compared with the SMILES. Bonds come from a distance
  criterion, tested on the molecules of the stored libraries and on
  made-up controls; not on strained rings, complexes or transition
  structures. Without RDKit nothing is compared (unverified).
- Gaussian method recognition is a closed list written from memory and
  tested on named spellings. A method outside it is refused; a route
  spelling I did not think of may be refused or, less likely, misread.
- The first route of a Gaussian file decides for the whole file.
- A rotor removed from `meta.json` together with its scan file is
  indistinguishable from a deliberately harmonic entry.
- Malformed `meta.json`: the shapes tested are refused cleanly; others
  may still end in a Python error. An error is a refusal, not a wrong
  result.
- `--plan` checks the request and the library, not the outcome of a
  calculation.
- An energy log is tied to the frequency log by atoms, charge,
  multiplicity and a geometry note only.
- Lookup without all source records stands on the stored record.
- The items the reviewer keeps at lower priority: rotor symmetry numbers
  in hand-written species; convergence of the force-field minimisations;
  warnings of the standalone paths; cost of the assignment search on
  large molecules; scans finer than those stored against the 0.05° limit;
  the inferred null step.

**C. Outside the supported scope.** Energies other than SCF and MP2;
reduced frequency analyses in the library; grids outside 1° to 120° or
not dividing 360°; scans against the entry's direction; aliases of
methods and basis sets; atoms through the Gaussian reader; files that
chain jobs at different levels; convergence of stored driver points;
records forged together with their hashes; exchanges of equivalent atoms;
platforms other than macOS on Apple silicon; a fresh installation;
coupled rotors, I(θ), tunnelling beyond Wigner.

**D. Optional later improvements.** A validation cache; an explicit
`--backend` for new entries; further energy kinds, each with a real log;
a supported `top` for library rotors; conformer ensembles; a comparison
of stereochemistry from the 3-D structure; a mode index in the species
file if a case ever needs it.

No scientific scope was added to close a C or D item.

The reproduction (assessment b) has its own open items, unchanged, in
`AUDIT.md` and `MANUSCRIPT.md` Sect. 7. The decision about the six
constrained transition-state geometries is settled and was not reopened.

## 11. Finite acceptance matrix, updated, and when to stop

The list of `audit/response_round6.md`, Sect. 11, stands (W1 to W6, M1
to M17, N2, D1 to D3), with the reviewer's distinction: **a row passes
when its named controls pass; that is not a statement that the general
condition in its first column holds.** Changes:

| # | Change |
|---|---|
| W1 | The candidate is a commit; its tree must match `audit/evidence/round8/end_state.txt` |
| W2 | 537 tests with the local logs; 531 and six skipped without them (the four of earlier rounds and two of this round) |
| W4 | No stored value changes against `16a6443`; against 0.3.0 the four known ones |
| M5 | Reworded: SCF methods on the list and MP2 are read in the spellings tested; a route that is not recognised, and a printed energy of another kind, are refused. No statement about every route |
| M12, M13 | Add: stored status "unverified" with a made-up reason; recorded `false` for 0; malformed rotor list |
| M15 | Add: printed rotational symmetry number that is not whole |
| M16 | Add: `--plan` with an unusable step and with another program's entry; `smiles run` and an automatic run in an entry that collection would refuse; zero backend calls |
| N1 | Restated: agreement with high-precision arithmetic from x = 10⁻³¹² to 760; each of S, Cv and thermal E is zero where its value is below the smallest number; for every finite positive x and T the function returns finite numbers or raises an error; q may overflow where ln q is finite |
| **M18 (A1)** | Entry relabelled as an isomer (index unchanged, edited, absent; both programs); as a molecule with other atoms; with another charge; index naming the directory otherwise; another molecule's structure in the frequency record and in one scan point. Refused. Intact neighbours, equivalent SMILES, other atom orders, no index: accepted. Bond criterion leaves it open, or no RDKit: unverified |
| **M19 (A2)** | Frequencies at rounding boundaries (12 pairs), duplicates, two rotors, forced modes: the file removes the assigned frequencies; the entropy equals that of the explicit assignment; a species that would not reload as assigned is not written |
| **M20 (A3)** | Second final energy (real log and synthetic, equal and different); no final energy; MP2; optimisation iterations and a frequency-only job preserved; `--energy-log` unfinished, ambiguous, other charge: refused; intact single point and Opt+Freq log: used |

Tests for M18 to M20 and the additions are in
`tests/test_review_round8.py`; the reviewer is asked to rerun them and to
add a holdout of its own.

**Stopping rule**, as the reviewer accepted it: 0.4.0 can be recommended
for release when, on one frozen commit, W1 to W6 hold, every M and N row
behaves as stated in the reviewer's own rerun, the reviewer's holdout
finds no case of class A in a supported path, and D1 to D3 are adequate.
A finding of class B or C leads to a line in Sect. 10 and the documents,
not to another round. Material new evidence of class A reopens the
review at any time, including after release. A release under this rule
says that the listed controls pass. It does not say that the software is
generally reliable.

## 12. Decisions for Jim Pfaendtner

1. **Freeze.** The reviewer asks for a frozen commit. Commands and the
   manifest hash are given with this response in the session, not here,
   because the hash of the manifest cannot be written into a file the
   manifest lists. No push, no tag.
2. **The list of density functionals** (Sect. 5, item 4). As implemented,
   a Gaussian log of a functional that is not on the list is refused.
   Options: keep the list (my recommendation: a wrong energy read without
   a message is worse than a refusal with one); or add an option by which
   the user states that the method is an SCF method.
3. **Stereochemistry**: a note, as implemented, or unverified (Sect. 5,
   item 3).
4. **Whether to send this to the reviewer for an eighth round** on the
   list of Sect. 11.
5. Unchanged from before: the test by the first author as an independent
   user, after the reviewer's retest. Nothing in this round was designed
   for it.

## 13. What I believe, and what I did not verify

I believe the corrected tree meets the acceptance list of Sect. 11: every
named control passes here, the reviewer's counterexamples of round 7 are
refused or corrected, the stored values and the real records are
unchanged. I held the same belief about the first candidate and about
`16a6443`, and the reviewer then found three class A cases in each. Each
time they lay outside what I had thought to test, and twice in code I
had written during the review. I have no reason to think my tests are now
complete. The parts I would probe first if I were the reviewer: the
identity check on molecules unlike the stored ones; route spellings; the
job segmentation of the Gaussian reader on real files with several jobs;
and any path that reads `meta.json` before the shape check.

Not verified:

- Any real Gaussian log other than the seven local ones. In particular no
  real MP2 log, no real log with several jobs at different levels, no
  real log of a method on the refused list. Those controls are synthetic.
- The list of functionals against the Gaussian manual.
- The identity check on real structures other than the six real library
  entries (ethanol, ethene, water; C, chloroethyl, vinyl chloride).
- Any real Psi4 calculation in this round; the plan, the preflight and
  the resume were tested with a stub.
- A fresh installation; any other platform.
- The reviewer's own controls, its 400-digit comparison and its 12,738
  enumerated cases: read, not repeated. Mine are separate implementations
  of the same cases, and my enumeration is the 2,000 problems of round 7.
- That the classification of Sect. 2 is the one the reviewer would make.

## 14. Files

New: `audit/response_round7.md` (this file); `audit/checks/chk8.py`,
`chk8_migrate.py`; `audit/evidence/round8/`;
`tests/test_review_round8.py`.

Changed in this round: `src/hr1d/gaussian.py`, `checks.py`, `assign.py`,
`thermo.py`, `smiles.py`, `psi4_backend.py`, `cli.py`;
`tests/test_review_round7.py` and `tests/test_core.py` (Sect. 4);
`README.md`, `MANUSCRIPT.md` (summary, Sects. 5.7 and 9), `AUDIT.md`,
`PROVENANCE.md`, `CLAUDE.md`, `PROGRESS.md`,
`examples/04_gaussian_and_smiles.md`, `audit/checks/README.md`, and a
dated note at the head of `audit/response_round6.md`.

Not changed: `data/`, `results/`, `examples/data/`, `experiments/`,
`resources/`, `reproduce/`, `qm/`, the environment files, the version.

## 15. Prompt for the reviewer's eighth round

```
Independent eighth-round review of CALCK-REDUX (hr1d): acceptance review
of the corrected 0.4.0 candidate against the finite matrix.

Checkout: the author's local checkout, the one you read in rounds 2 to 7
          (read only; work in copies).
State:    the local commit the first author names to you, made on top of
          16a6443dd4573c5a30a9566ca609855ae1083fba, version files 0.4.0,
          not pushed. Check that its tree matches the manifest
          audit/evidence/round8/end_state.txt (SHA-256 of every tracked
          file; play/ left out) and that the SHA-256 of that manifest is
          the one the first author gives you.
Read:     audit/response_round7.md first (one row per subclaim of your
          round-7 report; Sect. 11 is the acceptance list; Sect. 13 says
          what the respondent did not verify and where it would probe).

Please:
1. Repeat W1 to W6 on that commit: tests with and without the local
   Gaussian logs, default and single thread; two regeneration passes;
   the 593 values against 16a6443 and against 0.3.0; the three real
   Gaussian entries and the three real Psi4 entries; the 76 archived
   scans.
2. Rerun your A1, A2 and A3 cases and their intact neighbours, and the
   rows M1 to M20, N1 (as restated), N2 of Sect. 11, with your own
   controls where you have them.
3. Rerun your Class B probes of round 7 (method recognition, record
   equivalence and types, printed symmetry number, planning, execution
   preflight, oscillator extremes). For each say: corrected, partly
   corrected, or not.
4. Add a holdout of your own that is not derived from the respondent's
   fixtures. The respondent names four places to probe (Sect. 13):
   identity on molecules unlike the stored ones; route spellings; job
   segmentation in Gaussian files with several jobs; paths that read
   meta.json before its shape is checked.
5. Check the new refusals of legitimate use (Sect. 8) and the response's
   Sect. 5, where the respondent did other than you proposed (no mode
   index in the file; multiplicity not compared with the SMILES;
   stereochemistry as a note; a closed list of functionals). Say for each
   whether you accept it for 0.4.0.
6. Check the corrections to the documents and to the migration history
   (Sects. 7 and 8) against your round-7 report, Sects. 4 to 6.
7. Apply the stopping rule of Sect. 11 and give one recommendation:
   release 0.4.0, or hold, with the class (A to D) of every finding.

Keep the two assessments apart: software acceptance, and the
reproduction of the 2007 paper (a substantial partial reproduction,
unchanged). Do not reopen the settled decision about the six constrained
transition-state geometries. No new electronic-structure calculations,
installations or external services. Do not design anything for the first
author's own user trial. Do not write to the author's checkout.
```
