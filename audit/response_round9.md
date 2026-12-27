# Response to the reviewer's ninth round

Respondent: Claude Fable 5.2 (Anthropic), in Claude Code, at the direction
of Jim Pfaendtner. Date: 27 December 2026. Reviewed report:
`independent_audit/round9_reply.md` in the reviewer's audit directory
(read only; nothing there was changed). Reviewed state: commit `b06862f`
(the fourth 0.4.0 candidate).

Sources are kept apart: "the reviewer's" marks a number or a file made by
OpenAI Codex; everything else was run here, on the files named. No
electronic-structure calculation was started; nothing was installed; no
external service was used. `play/` was not read or listed.

## 1. Status

- The four Class A findings are correct. Each was repeated on an
  untouched copy of `b06862f` before any change
  (`audit/evidence/round10/chk10_before.out`). The Class B findings are
  correct as well, including the two about my own last response.
- **The answer is a narrower reader, not a more general one.** On reading
  the report the first author judged that the work on the Gaussian
  reader had outgrown its use, and decided: narrow the contract. The
  reader now reads one calculation per file and refuses the rest. This
  is the reviewer's own question at the end of its report, answered
  with yes. It **removes function** that `b06862f` had (Sect. 6), and
  it changes assertions of earlier tests (Sect. 5). Both are for the
  reviewer to judge, not settled by this response.
- Version files stay at 0.4.0. The state is frozen as a local commit, not
  pushed and not tagged, and identified by
  `audit/evidence/round10/end_state.txt`.
- Nothing in this response has been retested by the reviewer.

## 2. Tests first, and what their failures show

`tests/test_review_round10.py` (164 tests) was written before the changes
and run on an untouched copy of `b06862f` (git archive plus the seven
local Gaussian logs) with only that file added: **102 fail, 62 pass**
(`tests_round10_on_candidate.txt`). By rule, per test function
(`tests_round10_classification.txt`):

| Class | Tests | What it means |
|---|---|---|
| wrong number | 4 | A1: 1.22 Å returned where 1.15 Å is the final structure (3). A4 on the real log of C: verified with another entropy (1) |
| wrong input accepted | 67 | Damaged or contradictory files read without a refusal: tables of one evaluation that differ (4), a table without its title (2), a second route section (2 + 1 scan + 1 real log), a long route whose `Freq=Numer` was not seen (1), normal-mode rows (50), a block without its frequency line (4), two layouts that disagree (1); input directories written although a Gaussian entry is refused (1) |
| refused, for another reason | 3 | A2 in the three positions of this work's fixture: `b06862f` refused them because the later calculation tripped another check, not as a second calculation. The reviewer's version and the real log of C were accepted (class above) |
| new refusal policy | 19 | Input that `b06862f` read as it documented and the narrowed reader refuses: nine shapes of file with several jobs, six three-job chains, a title that starts with `#`, the message for a line of the archive entry, two enumerations. **These failures do not show a defect of `b06862f`** |
| valid use refused (regression) | 3 | The offline reaction: a stored species without its source records |
| message of the refusal | 2 | The reaction stopped with a Python traceback of the consent error where a message is expected |
| interface that did not exist | 4 | `TABLE_TOL` |
| passes | 62 | Positive controls and cases already refused |

No test of the file fails with a Python error raised inside the package
other than the two traceback cases named.

## 3. The findings, one by one

Numbers marked (r) are the reviewer's; the others are from
`chk10_before.out` and `chk10_after.out`, this work's own files in the
layout of Gaussian output (N2, made-up numbers, labelled SYNTHETIC) and
the retained log of species C.

### A1. The structure of the final evaluation

| | `b06862f` | corrected tree |
|---|---|---|
| Input+Standard of 1.22 Å, then Input of 1.15 Å, no energy between, then the frequencies | 1.22 Å, S(300 K) 46.2470345227, verified | 1.15 Å, 46.0121910302 |
| the reviewer's CO file (r) | 1.22 Å, 47.5819561163 | refused by contract: its file is two separate jobs (Sect. 6); the same content as an Opt+Freq pair reads 1.14 Å, 47.3124014117 (run privately with the reviewer's scripts; no file of the reviewer was changed) |
| Input and Standard of one evaluation that are two structures (0.035 Å apart) | read | refused: "do not describe the same structure" |

Root cause: tables were grouped by the energy lines between them and by
nothing else. My last response said a repeated kind of table opens a new
group. **That statement was false**; I described the rule I meant to
write. Correction: an Input or Z-Matrix table opens a new evaluation; so
does a Standard table that follows a Standard table or an energy. The
last evaluation then has one or two tables. Of two, the Standard
orientation is returned and both must be one structure: best proper
rotation and shift, no atom more than 5 × 10⁻⁵ Å from its place. The
three retained logs have misfits of 0.7 to 1.2 × 10⁻⁶ Å (`table_fit.txt`).
Z-Matrix tables are treated as Input tables: they open an evaluation and
are returned when the job prints no Standard orientation.

A consequence to judge: the order "Standard, then Input" in one job, which
`b06862f` read as one group and returned in the Standard frame, is now
two evaluations and returns the Input table. Gaussian does not print that
order within one evaluation, as far as the three retained logs show.

### A2. A calculation appended without a boundary

| | `b06862f` | corrected tree |
|---|---|---|
| Frequency job without its termination line, then route, state, geometry, energy, termination (retained log of C) | verified; "ended normally" | refused: "starts a second route section" |
| The same, the frequency job stating no charge and multiplicity (r) | state supplied by the later calculation | refused |
| The same with a boundary line between them | three jobs, read with a note | refused: "holds 3 jobs ... one calculation per file" |

Root cause: a job was whatever lay between two termination lines or
job-step markers, and it could hold any number of route sections.
Correction: a job has exactly one route section; a second line that
starts with ` #` outside a closed archive entry is a second route
section and the file is refused. Limit, stated: a calculation appended
with **no** route section cannot be recognised (Sect. 9).

### A3. Contradiction across a chain

The chain 3, not stated, 1 over `Geom=AllCheck` was accepted because only
neighbours were compared. I did not repair the comparison. Chains longer
than the Opt+Freq pair are refused whatever they state; in the pair there
is one comparison, and a missing statement is not filled in (the entry is
then unverified in the library and refused by `hr1d g16`, as before).

### A4. Rows of the normal modes

Reproduced to the last digit on the retained log of C with lines 2797 and
2798 exchanged: frequencies removed 87.46, 190.26, 242.71 in place of
87.46, 48.04, 242.71 cm⁻¹; S(300 K) 95.8504836650 in place of
93.1787119526 cal mol⁻¹ K⁻¹; status verified. On the corrected tree:
refused, naming line 2797.

Root cause: rows were taken by position. This predates the review's
corrections. Correction: every row must carry the number and the atomic
number of the atom at its place, in the `HPModes` layout the coordinate
number too, and exactly one finite value per coordinate and mode; every
block must hold exactly its rows and be preceded by its line of
frequencies; a file with both layouts must give the same frequencies in
both. Rows are never reordered. Tested for eleven kinds of damage in the
first and the last block of three layouts (66 cases).

### B. The offline reaction

Correct, and mine: the whole-reaction check of the last round applied
the test for *starting* a Psi4 calculation to species that need none.
`reaction_problems` now asks three separate questions: can the stored
species be reused as a lookup would reuse it (a whole build record of
this entry and this species file); if not, can a calculation be started
or continued (Psi4); and do the records present contradict the entry
(either program). Tested for the frequency record, a scan record, every
record, and every record of every species removed, in both directions
and with `--plan`. A species file without a build record of its own
entry is still refused (seven faults, two programs).

### B. Long routes

Correct. The route is read to the dashed line that closes it, or the file
is refused. `Geom=AllCheck` and `Freq=Numer` are also found when a
keyword stands on a line of its own (Gaussian joins route lines with a
blank; the fold of a long line joins without one; both joins are
searched).

### B. Reach of the reaction-wide check

- Unreadable or contradictory Gaussian output: corrected. Nothing is
  prepared for the other species.
- Consent (`--accept-unverified`, `--allow-missing`): **not corrected.**
  Whether a species needs consent is known only when it is built, and
  building is what the check precedes. The README says so. The refusal
  at that point was a Python traceback and is now a message.
- Stated consequence: a Gaussian frequency log that is cut off (a job
  still running) is an unreadable record and stops the reaction command
  for all species until the job has finished.

### B. The fixture description, and row D2

Correct. The second job of the earlier `tests/fake_g16.py` log had no
route section at all. `audit/response_round8.md` carries a dated note
with both corrections (this one and the grouping statement of A1); its
text is otherwise left as sent.

## 4. The reader as a whole

Asked for a coherent correction and not a list of special cases. What
was removed: the selection of one job among many, the comparison along
chains, the notes about jobs not read, the six-line route. What was
added: one rule for what a file may hold, and three checks that a
table, a row and a route section are what their place requires.

The module did not get shorter: 870 lines became 1,065. It has fewer
rules about *which* text to read and more checks *that* the text is
whole.

A holdout of my own, not drawn from the report
(`audit/checks/chk10_lines.py`): every line of the three retained
Opt+Freq logs and of three made-up logs deleted, repeated, and exchanged
with the next; 39,088 damaged files. Each must be refused or give the
record of the intact file (possibly not ended normally, or with a value
missing and none changed).

| | another record than the intact file |
|---|---|
| `b06862f` | 654 (`lines_before.txt`) |
| corrected tree | 0 (`lines_after.txt`) |

It found two defects the report does not name, both corrected: a block
of modes was dropped when its line of frequencies was deleted, and the
Input orientation was returned when the title of the Standard
orientation was deleted. The check covers single-line damage of these
six files. The four retained scan logs were not put through it (they are
long); the made-up scan log was.

## 5. Earlier tests that were changed

For the first time in this review, assertions of earlier tests were
changed because the software was made to do less. The complete record is
`git diff b06862f -- tests/test_review_round8.py tests/test_review_round9.py`.
No tolerance was relaxed and no stored data was touched.

`tests/test_review_round8.py`, one function:
`test_energies_of_the_optimisation_before_the_frequency_job_do_not_conflict`.
Its file kept the route section of a removed first job in front of the
second; that is now a job of its own, so the leftover route is removed
from the input. Assertions unchanged.

`tests/test_review_round9.py`, 25 functions changed and one removed:

- **Input rewritten as the Opt+Freq pair, assertions kept** (the second
  job now has the `Geom=AllCheck` route Gaussian writes):
  `test_coordinates_are_those_of_the_frequency_job`,
  `test_frequency_job_without_a_geometry_is_refused`,
  `test_geometry_printed_only_after_the_frequencies_is_not_taken`,
  `test_stored_species_is_not_served_after_the_log_lost_its_geometry`,
  `test_state_is_that_of_the_frequency_job` (the contradiction is now
  asserted through three entrances),
  `test_state_missing_in_the_frequency_job_is_not_inherited`,
  `test_two_different_states_inside_one_job_are_refused`,
  `test_symmetry_number_is_that_of_the_frequency_job`,
  `test_symmetry_number_of_another_job_is_not_inherited`,
  `test_level_is_read_from_the_job_not_from_the_first_route`,
  `test_frequency_section_is_read_inside_its_job`,
  `test_energy_lines_of_the_frequency_job_are_counted_inside_it`,
  `test_supported_mp2_record_is_bound_to_its_job`,
  `test_library_entry_at_mp2_full_is_verified_without_consent`,
  `test_override_file_whose_energy_job_states_nothing_is_refused`,
  `test_override_geometry_note_uses_the_geometry_of_the_energy_job`.
- **Expectation changed to a refusal** ("one calculation per file"; the
  old expectation was a record read from the last frequency job, with a
  note): `test_a_later_job_does_not_replace_the_frequency_structure`,
  `test_last_frequency_job_is_the_one_read_and_must_have_ended`,
  `test_a_new_run_in_the_same_file_starts_a_new_job`,
  `test_continuation_is_recognised_in_the_spellings_of_the_option` (a
  second job that is not a continuation),
  `test_job_step_line_starts_a_job_even_without_a_termination_line`,
  `test_other_method_in_the_route_is_another_level_whatever_is_printed`
  (the case of two separate jobs),
  `test_override_is_compared_by_the_state_of_the_job_that_gives_the_energy`
  (an override file with two jobs is refused; the comparison itself is
  tested with a one-job file).
- **Expected value changed**:
  `test_coordinates_are_in_the_frame_of_the_normal_modes` (the order
  Standard, Input now returns the Input table, see A1);
  `test_separate_jobs_named_differently_that_print_one_level_are_read`
  (written as the pair, the level carries the name of the optimisation,
  `cbsb7`, where two separate jobs gave the name of the frequency job).
- **Removed**: `test_every_field_of_the_record_comes_from_the_selected_job`
  (two cases), the enumeration against the rule "the last job that
  printed frequencies". Its place is taken by
  `test_enumeration_of_files_under_the_one_calculation_rule` (three
  cases). `chk9_enum.py` still runs the old enumeration and is reported
  in `enum_after.txt`.

The reviewer is asked to read this diff with suspicion: changing old
tests to fit new code is how a regression is hidden.

## 6. Migration: what `b06862f` read and this tree refuses

| Input | `b06862f` | This tree |
|---|---|---|
| A log with two or more independent jobs (appended runs, `--Link1--` without `Geom=AllCheck`) | Read from the last frequency job, with a note | Refused: one calculation per file |
| Three or more jobs; two frequency jobs; a single point after the frequencies | Read, with a note | Refused |
| A second job chained with `Geom=Check`, or with a geometry of its own | Read | Refused |
| A pair whose first job printed frequencies, or did not end normally | Read | Refused |
| A job title that starts with `#` | Read | Refused (cannot be told from a second route section) |
| Any output with a further line starting ` #` outside the route section and a closed archive entry | Read | Refused |
| A route section without its closing line | Read over six lines | Refused |
| Standard then Input table in one evaluation | Standard returned | Input returned |
| Input and Standard table more than 5 × 10⁻⁵ Å apart after the fit | Read | Refused |
| A frequency log cut off, in a reaction | Other species prepared | Nothing prepared until it is whole |

None of the files `hr1d` prepares input for produces any of these. The
three retained Opt+Freq logs and four scan logs read as before, with
identical records (`real_records.txt`).

The reviewer's own round-9 neighbours built as two separate jobs
(`a + end + b + end`) are in the first row. They are refused by decision,
not by accident; whether that decision is acceptable is the reviewer's
question to answer.

## 7. Where I did less than, or other than, was asked

- **A3 was not corrected; the input was excluded.** The request asked for
  consistency across `Geom=AllCheck` chains. There are no chains any
  more.
- **Each Class A case through seven entrances**: done for the reader, a
  fresh collection, a cached lookup after the source was edited, a second
  lookup, `hr1d g16`, `--energy-log` and a reaction
  (`_refused_everywhere`), for the synthetic cases. The real-log cases
  (A2, A4 on C) go through the reader and the library, not through all
  seven.
- **Consent in the reaction check**: stated as a limit, not corrected.
- **Beyond what was asked**: the traceback at a consent refusal in
  `hr1d rxn`; the two defects of Sect. 4; the removal of the `notes`
  field of the reader's record, which no longer has anything to say.
- `chk9.py`, the script of the round-8 counterexamples, now reports a
  refusal for every one of its files, because they are two independent
  jobs (`chk9_round10.out`, with a header saying so). The same cases as
  pairs are tests of `tests/test_review_round9.py`.

## 8. Numerical comparisons and the acceptance runs

Platform: macOS arm64, Python 3.11.18, NumPy 2.4.6, SciPy 1.17.1, RDKit
2026.09.3. Files in `audit/evidence/round10/`.

| Check | Result | File |
|---|---|---|
| Tests, with the local logs, default and single thread | 917 passed, both | `tests_after.txt` |
| Tests, tracked files only | 894 passed, 23 skipped, both | `tests_after.txt` |
| 593 values against `b06862f`, default and single thread | 0 differ | `values_compare.txt` |
| 593 values against 0.3.0 | 4 differ, at most 2.8 × 10⁻¹⁴ (the four known ones) | same |
| Default against single thread | 156 of 593 differ, at most 1.7 × 10⁻¹² | same |
| Two regeneration passes | Pass; example files identical; only the timing column of one table differs | `f1_replay.txt`, `stored_files.txt` |
| Three real Gaussian entries | species files and records identical to `b06862f` and to the stored files | `real_records.txt` |
| Three real Psi4 entries | verified, nothing rewritten, fresh collection identical | `psi4_real_records.txt` |
| 76 archived scans | accepted, no optimiser call (named test) | `real_records.txt` |
| Oscillator, 8,194 results bit for bit | 0 differ | `oscillator_bits.txt` |
| `meta.json` fuzz, 3,636 calls | 0 crashes; same 141 set-ups as `b06862f` | `meta_fuzz.txt` |
| Enumeration, 64 + 8,192 + 16,384 files | read 48, 768, 0; none outside the rule; none inside refused; no record that is not the last job's | `enum_after.txt` |
| Checks of rounds 7 and 8 | unchanged output | `chk7_round10.out`, `chk8_round10.out` |
| Version, defaults, inertia, thermodynamics, solver, `reproduce/` | no file changed | `stored_files.txt` |

Counts: 755 − 2 removed + 164 new = 917.

## 9. What remains, classified

**A. Would give a wrong result without a message, or accept what should
be refused:** none known to me. I said the same before rounds 6, 7, 8 and
9, and each found some. Where I would look: a real `Freq=HPModes` log
(only a made-up one was read); a Gaussian version whose tables are laid
out differently; a calculation appended without any route section.

**B. Documented limits.**

- One calculation per file (Sect. 6).
- A calculation appended to an unfinished job with no route section is
  not recognised; its termination line closes the job in front of it.
- Consent in a reaction is decided at build time.
- The table check shows that two tables are one structure. It does not
  check the frame of the normal modes.
- The `#` rule refuses legitimate titles.
- SCF and MP2 energies only; recognised spellings are the tested ones.
- No MP2 log, no `HPModes` log, no log of another Gaussian version is at
  hand. The agreement of the two layouts was tested on made-up files.
- All earlier B items of `audit/response_round8.md`, Sect. 9, except the
  ones about files with several jobs, which no longer apply.

**C. Not checked by design:** conformer, convergence, method, rotor
choice, symmetry numbers, stereochemistry, isotopes, bond orders, spin
state against the SMILES; forgery of records with their provenance.

**D. Not done, and not proposed for 0.4.0:** reading several jobs with a
statement by the user of which is meant; mixed levels; a frame check at
run time; stereochemical matching.

The reproduction of the paper: unchanged. A substantial partial
reproduction; the six constrained transition-state geometries are a
stated limit, settled by the first author; the historical questions need
the 2007 records.

## 10. Finite acceptance matrix, updated, and when to stop

The list of `audit/response_round8.md`, Sect. 10, stands (W1 to W6, M1 to
M21, N1, N2, D1 to D3), with the reviewer's distinction: **a row passes
when its named controls pass; that is not a statement that the general
condition holds.** Changes:

| # | Change |
|---|---|
| W1 | The candidate is the commit the first author names; its tree must match `audit/evidence/round10/end_state.txt` |
| W2 | 917 tests with the local logs; 894 and 23 skipped without them |
| W4 | No stored value changes against `b06862f`; against 0.3.0 the four known ones |
| W5 | Unchanged |
| M16 | Add: a stored species without its source records is reused by `hr1d rxn`; an unreadable Gaussian record prepares nothing |
| M21 | **Restated.** The record is read from the last job of a file that holds one calculation. The round-8 cases are controls as Opt+Freq pairs; as files of independent jobs they are refused |
| **M22 (A, evaluation grouping)** | The structure is that of the last evaluation before the frequencies. Controls: thirteen sequences of tables and energies with the expected bond length; four pairs of tables that differ (refused); a table without its title (refused); the three retained logs far inside the limit |
| **M23 (A, boundaries, routes, termination)** | One job, or the Opt+Freq pair, is read; nine other shapes are refused; a second route section in a frequency job, a scan job and the retained log of C is refused; a route of any length is read to its closing line; an unclosed route is refused; an archive line that starts with `#` is not a route; the enumeration of 24,640 files |
| **M24 (A, state across jobs)** | Six three-job chains refused whatever they state; in the pair, equal states read, different states refused, a missing state not filled in; levels of the pair |
| **M25 (A, displacement rows)** | Eleven kinds of damaged row in the first and last block of three layouts; a block without its line of frequencies; two layouts that disagree; the row exchange in the retained log of C |
| D2 | Add: Sects. 5 and 6 of this response |
| D3 | Add: one calculation per file in README, MANUSCRIPT 5.6, 5.7 and 9, CLAUDE, AUDIT, PROVENANCE; the grouping rule as coded; the offline reaction; the reach of the reaction check; the corrected fixture description |

Stopping rule, unchanged: the candidate is acceptable when every row
passes on the frozen commit and the reviewer's own holdouts for the rows
of the round give no Class A case. A Class A case outside the list holds
the candidate and adds a row. What is outside the list is a stated
limitation, not a promise.

Seven times in this review a passing suite has been followed by new
counterexamples, the last three times with the acceptance list included.
The narrowing is an attempt to make the list finite in fact: there are
far fewer kinds of file left to be wrong about. It is not evidence that
none is left.

## 11. Decisions for Jim Pfaendtner

1. **Taken:** narrow the Gaussian reader to one calculation per file
   (27 December 2026).
2. **Open:** a title that starts with `#` is refused. The alternative is
   to read the title section by position, which is one more rule about
   the layout of the file. I recommend leaving the refusal.
3. **Open:** the pair must be chained by `Geom=AllCheck`, which is what
   Gaussian writes for "Opt Freq". A hand-written second job with
   `Geom=Check` is refused. I recommend leaving it.
4. **Open:** whether to ask a Gaussian user for one real `Freq=HPModes`
   log and one MP2 log before a release. No calculation is proposed
   here.
5. **Open, as before:** pushing waits until a candidate is accepted.

## 12. What I believe, and what I did not verify

I believe the corrected candidate meets the listed criteria: every row
of Sect. 10 passes here, and my own holdout finds no damaged file that
gives another record. I do not believe that this shows the reader to be
reliable in general, and my belief has been wrong four times in a row.

Not verified:

- Anything by the reviewer.
- Real logs other than the seven retained ones: no `HPModes`, no MP2, no
  other Gaussian version, no log of a job chained by hand.
- The line check on the four real scan logs.
- That Gaussian never prints a Standard orientation before the Input
  orientation of the same evaluation. If it does, the reader returns the
  Input frame for such a file, with a correct structure and normal modes
  in another frame; the mode matching would then be wrong. The three
  retained logs do not show that order.
- Damage of more than one line, and damage inside numbers that leaves
  them well-formed (a changed digit in a frequency or a displacement
  cannot be detected from the file).
- Whether a user is helped or hindered by the refusal of files with
  several jobs. No user has tried it.

## 13. Evidence and files

`audit/evidence/round10/`:

| File | Content |
|---|---|
| `start_state.txt` | State before the work |
| `chk10_before.out`, `chk10_after.out` | The round-9 cases on `b06862f` and on the corrected tree |
| `tests_round10_on_candidate.txt`, `tests_round10_classification.txt` | The new tests on `b06862f`, and their classes |
| `tests_after.txt` | The four test runs |
| `enum_before.txt`, `enum_after.txt` | Enumerations |
| `lines_before.txt`, `lines_after.txt` | Single-line damage |
| `table_fit.txt` | Misfit of the tables of the retained logs |
| `values/`, `values_compare.txt` | The 593 values |
| `f1_replay.txt`, `stored_files.txt` | Regeneration; unchanged stored files |
| `real_records.txt`, `psi4_real_records.txt` | Real entries |
| `chk7_round10.out`, `chk8_round10.out`, `chk9_round10.out` | Checks of earlier rounds |
| `meta_fuzz.txt`, `oscillator_bits.txt` | Fuzz and bit comparison |
| `privacy_check.txt` | Search of the changed files for local names and paths |
| `end_state.txt` | SHA-256 of every file of the frozen state |

Changed: `src/hr1d/gaussian.py`, `smiles.py`, `cli.py`;
`tests/test_review_round8.py`, `tests/test_review_round9.py`;
`README.md`, `MANUSCRIPT.md`, `AUDIT.md`, `CLAUDE.md`, `PROVENANCE.md`,
`PROGRESS.md`, `audit/checks/README.md`, `audit/response_round8.md` (a
dated note). New: `tests/test_review_round10.py`,
`audit/checks/chk10.py`, `chk10_enum.py`, `chk10_lines.py`, this
response, the evidence files.

## 14. Prompt for the reviewer's tenth round

```
Independent tenth-round review of CALCK-REDUX (hr1d): acceptance review
of the corrected 0.4.0 candidate against the finite matrix.

Checkout: the author's local checkout, the one you read in rounds 2 to 9
          (read only; work in copies).
State:    the local commit the first author names to you, made on top of
          b06862ffa06a337195f01d9807dddf1ea82b96b6, version files 0.4.0,
          not pushed. Check that its tree matches the manifest
          audit/evidence/round10/end_state.txt (SHA-256 of every tracked
          file; play/ left out) and that the SHA-256 of that manifest is
          the one the first author gives you.
Read:     audit/response_round9.md first (Sect. 1 status; Sect. 5 the
          earlier tests that were changed; Sect. 6 what is newly
          refused; Sect. 10 the acceptance list with rows M22 to M25;
          Sect. 12 what the respondent did not verify).

What changed in kind: in answer to your closing question the first
author decided to narrow the Gaussian input contract. hr1d now reads
one calculation per file: one job, or the optimisation and the
Geom=AllCheck frequency job of one "Opt Freq" input; a scan file holds
the scan job alone. Every other file with several jobs is refused. This
removes function your round-9 controls relied on: your intact neighbours
built as two separate jobs are now refused by design. Please judge the
decision as well as its implementation.

Please:
1. Repeat W1 to W6 on that commit: tests with and without the local
   Gaussian logs, default and single thread; two regeneration passes;
   the 593 values against b06862f and against 0.3.0; the three real
   Gaussian entries and the three real Psi4 entries; the 76 archived
   scans; defaults and inertia definitions.
2. Rerun your round-9 Class A cases (holdout.py, chains.py,
   chain_fixed.py, the row exchange in the log of C) and say for each
   whether it is refused, corrected, or still wrong. Where an intact
   neighbour is now refused, say whether the refusal is the documented
   one.
3. Read the diff of the earlier tests,
   git diff b06862f -- tests/test_review_round8.py tests/test_review_round9.py,
   against Sect. 5 of the response. Assertions were changed there
   because the software does less. Say whether any change hides a
   regression in what is still supported.
4. Test rows M22 to M25 with holdouts of your own that do not use the
   helpers of tests/test_review_round9.py, tests/test_review_round10.py
   or tests/fake_g16.py: the structure of the last evaluation and the
   agreement of its tables (limit 5e-5 A after the fit); job boundaries,
   route sections of any length, unclosed routes, archive lines; the
   state and level of the pair; the rows of the normal modes in both
   layouts. The respondent names where it would probe: a real
   Freq=HPModes log, another Gaussian version, a calculation appended
   without any route section, a Standard orientation printed before the
   Input orientation of one evaluation.
5. Rerun the offline reaction (reaction.py) and the Gaussian preflight
   case; check the stated limit about consent.
6. Check the documents (README, MANUSCRIPT 5.6, 5.7 and 9, AUDIT,
   CLAUDE, PROVENANCE) against the code: the contract, the grouping
   rule, the row checks, the offline policy, the reach of the reaction
   check, the corrected statements about the earlier fixture and the
   grouping. No statement should say you verified a correction of this
   round.
7. Classify what remains as A to D and give a decision on the candidate:
   accept, hold, or reject, with the software assessment kept apart
   from the assessment of the reproduction.

Limits: no new electronic-structure calculation, no installation, no
external service, no change to the author's checkout, play/ excluded.
The settled decision about the six constrained transition-state
geometries and the historical questions that need the 2007 records are
not reopened.
```
