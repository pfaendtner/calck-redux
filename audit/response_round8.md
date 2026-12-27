# Response to the eighth round of the independent review

Respondent: Claude Fable 5.2 (Anthropic), in Claude Code, at the direction
of Jim Pfaendtner. 27 December 2026.

Answered here: the reviewer's eighth-round report
(`independent_audit/round8_reply.md` in the reviewer's audit directory,
which is not part of this repository), a second acceptance review, of
commit `15ce4ff1514040b28eedaba032d20c6f7d951817` (version 0.4.0, local,
not pushed). Release recommendation of that report: **hold**.

Two assessments are kept apart throughout, as before. **(a) Software
acceptance**: this document. **(b) The reproduction of the 2007 paper**: a
substantial partial reproduction; unchanged by this round and not
discussed here beyond Sect. 9.

## 1. Status

- The release blocker (Class A, Gaussian job boundaries) was reproduced in
  every subclaim on an untouched copy of `15ce4ff` and is corrected by
  reading the whole record from one selected job. It is not corrected by
  special cases: the functions that read charge, multiplicity, symmetry
  number, coordinates and frequencies from the whole file no longer exist.
- Every Class B finding of the report's Sect. 3 was reproduced and is
  answered: five corrected, one unchanged and documented (Sect. 3.7).
- The accepted decisions of the report's Sect. 4 are kept. Two statements
  of my last response and one of the documents were wrong and are
  corrected (Sect. 4).
- Nothing in the physical model, the defaults, the inertia definitions or
  the stored data changed. No stored example value changes
  (Sect. 8). Version number 0.4.0 kept.
- No electronic-structure calculation, installation or external service.
  The reviewer's directory was read and not written to. `play/` was left
  out of everything.
- The corrected tree is frozen as a local commit, as the round-8
  instructions allow; not pushed, not tagged. The commit hash and the
  SHA-256 of the manifest are given to the first author in the session,
  because neither can be written into a file the commit contains.
- **None of this has been retested by the reviewer.**

## 2. Tests first, and what their failures show

`tests/test_review_round9.py`, 218 tests, was written before the
implementation was changed, extended while it was changed, and then run
as a whole against an untouched copy of `15ce4ff` (made with `git
archive`, plus the seven local Gaussian logs; the new test file and the
changed fixture `tests/fake_g16.py` added, nothing else):
**129 failed, 89 passed**
(`audit/evidence/round9/tests_round9_on_candidate.txt`; one line per test
with its class in `tests_round9_classification.txt`). The 89 are
controls of valid input and cases that the candidate already handled.

| Class of failure | Tests | What the failure shows |
|---|---|---|
| Behaviour | 68 | The candidate returned a record or took an action that the test forbids, or did not recognise what the test requires. 54 of these are faults in the sense of the report: a structure, state, symmetry number or frequency of another job; a frequency job without geometry read; a continuation that contradicts the job it continues and is read (in four spellings of the option); an override compared by the wrong job; a calculation set up (4 through `ensure` and the backend without a step, 3 through `hr1d rxn`); MP2 levels and `EUMP2` markers not recognised. 14 are refusals that this round introduces by decision and that did not give a wrong number in the candidate's own terms: mixed levels (2), a continuation that prints another level (2) or whose level cannot be compared (1), a route that cannot be placed after the first job (1), numerical frequencies (5), a scan file with a second job (1), two statements of state inside one job (1), an unreadable MP2 value (1) |
| Python error in place of a refusal | 52 | `TypeError` for a list or a dictionary as rotor label (48, and 1 through the reaction command), `KeyError: 'step_deg'` (2), a format error on a `null` step (1). Defects of use; no number is produced |
| Interface that did not exist | 9 | The test reads a key of the new record (`level`, `job`, `n_jobs`). These failures show nothing about behaviour |

These are labels of tests, not counts of defects and not a measure of
severity, and they say nothing about when a test was written. Several
tests fail for one cause: the 48 label tests are one fault in six
actions, two programs and four values.

A control of my own that does not follow the reviewer's cases is the
enumeration of Sect. 3.6.

## 3. The findings, one by one

"Candidate" is the behaviour of `15ce4ff`, obtained here with
`audit/checks/chk9.py` (output: `audit/evidence/round9/chk9_before.out`);
"now" is the corrected tree (`chk9_after.out`). (R) marks a number that
is the reviewer's and was obtained here too. The two-job N₂ files are
made up, as the reviewer's are: 1.10 Å in the first job, 1.15 Å, −109.1
hartree and 2350 cm⁻¹ in the frequency job, HF/STO-3G.

### 3.1 Root cause

`parse_log` read five things from a Gaussian file and bound one of them
to a job. After round 7 the energy was searched inside the job that
printed the frequencies. `_header` still returned the first statement of
charge and multiplicity in the file and the last rotational symmetry
number in the file; the coordinates were the last standard orientation
before the frequencies anywhere in the file, and an input orientation was
used only if the file held no standard orientation at all; the frequency
section was read to the end of the file. The stored logs did not show it:
their frequency jobs print a standard orientation and repeat the state of
the optimisation.

The cause on my side is in the last response: I divided the file into
jobs to answer the finding about the energy, and described the result as
reading "the job that printed the frequencies". That was true of one
field.

### 3.2 Correction

One function, `_place_jobs`, divides the file and describes every job:
its lines, its own route, the kind of energy its route asks for, its own
statement of charge and multiplicity, whether it continues the job before
it, and the name of its level. A job ends at a termination line; the
start of a new run and Gaussian's line for a further job step also begin
a job, so that an unfinished job does not swallow the next. `parse_log`
then selects one job and reads everything between its first and last
line:

| Field | Read from | If the selected job does not print it |
|---|---|---|
| Job | The last job that printed frequencies; in a file without frequencies, the last that printed a geometry or an energy | — |
| Coordinates, atoms | The tables of the last evaluation before the frequencies (Gaussian prints the tables of one evaluation as a group; a new group begins when a kind of table repeats). Of that group: the standard orientation if printed, else the input orientation, else the Z-matrix orientation | Refused. The geometry of another job is never taken |
| Energy | Exactly one energy of the job's kind after that geometry and before the frequencies (unchanged from round 7) | No energy is taken; library and `hr1d g16` stop |
| Charge, multiplicity | The job's own statement | The record has none. Library: unverified, needs consent, as for any record without them. `hr1d g16`: refused. Two different statements in one job: refused |
| Rotational symmetry number | The job's own line | None: the geometry decides, with the existing warning, as for a log that never printed one. Two different values in one job: refused |
| Frequencies, reduced masses, modes | The job's frequency section, bounded by the job's end | — |
| Termination | The job's own last line | Recorded as not ended normally; library and `hr1d g16` refuse as before |
| Method and basis | The job's own route; see below | — |

**Contradictory, missing, and convention.** These three are kept apart:

- *Contradictory evidence is refused.* A frequency job that continues
  another job (`Geom=AllCheck`) takes its molecule, charge and
  multiplicity from that job's checkpoint. If it nevertheless states
  another charge or multiplicity, the file contradicts itself and is not
  used, in either direction. The same for a continuation that prints
  another method or basis set than the job it continues. A selected job
  whose state differs from the library entry is refused by the entry
  comparison, as before.
- *Missing evidence is not filled in.* It leads to the documented consent
  policy (state, level) or to a refusal (geometry, energy). Nothing is
  inherited from another job.
- *Gaussian's conventions are read as such.* The frequency job that
  Gaussian writes for "Opt Freq" spells its level differently from the
  input (UB3LYP/6-311G(2d,d,p) for B3LYP/CBSB7). Its level *name* is taken
  from the job it continues when both name the same method (apart from
  R, U, RO and the default FC of MP2) and either the same basis set or two
  basis-set names for which both jobs print the same "Standard basis:"
  line. This is the only thing the record takes from another job, and it
  is a name, not a number. Input, standard and Z-matrix orientations,
  several optimisation steps, linked Opt+Freq files, single points and
  MP2 jobs are read as before.

**Method and basis; no extension to mixed levels.** Before, the first
route of the file decided the level and the kind of energy for all jobs.
Now each job is placed by its own route, every job must have a route the
reader can place, and all jobs of a file must be at one level. A file with
jobs at different levels is refused with the advice to give each
calculation its own file. On `15ce4ff` a Hartree-Fock job followed by a
B3LYP frequency job was recorded as a Hartree-Fock calculation with the
B3LYP energy; that is now a refusal. When a continuation's level name
differs from the earlier job's and the printed lines do not settle it,
the record's level is marked as not established and the library asks for
consent.

**What was not done.** The reader does not check at run time that the
normal modes and the coordinates are in one frame (Sect. 3.5), does not
compare the geometry of a continuation with the last geometry of the job
it continues, and does not read mixed-level files.

### 3.3 Subclaims of the report's Sect. 1

| Subclaim | Candidate | Now | Tests |
|---|---|---|---|
| Geometry: Standard then Input | 1.10 Å read; S(300 K) 45.8355215664 against 46.0121910302 (R), verified in the library, written by `hr1d g16` | 1.15 Å; 46.0121910302 in the reader, a fresh collection, a second lookup and `hr1d g16` | `test_coordinates_are_those_of_the_frequency_job` (all nine combinations of tables in the two jobs, each through the four routes), `test_the_wrong_structure_gives_the_wrong_entropy` (shows that the control would notice: 2R ln(1.10/1.15)) |
| Geometry: frequency job without one | 1.10 Å, verified (R) | Refused in the reader, the library and `hr1d g16`; a species stored before the log lost its geometry is not served | `test_frequency_job_without_a_geometry_is_refused`, `test_geometry_printed_only_after_the_frequencies_is_not_taken`, `test_stored_species_is_not_served_after_the_log_lost_its_geometry` |
| A later job | A job after the frequency job could replace nothing in the candidate's coordinates but did replace the symmetry number | The later job is not read; a note names the job that was | `test_a_later_job_does_not_replace_the_frequency_structure`, `test_last_frequency_job_is_the_one_read_and_must_have_ended` |
| State: cation doublet or triplet in the frequency job | Recorded as the neutral singlet of job 1, verified (R) | The reader returns the state of the frequency job; the library refuses the entry, whose `meta.json` says otherwise; `hr1d g16`, which has no entry, writes the species with the state of the frequency job | `test_state_is_that_of_the_frequency_job` |
| State: real log, line 2033 a quartet or charge 1 | Verified neutral doublet, species file identical to the stored one (R) | Refused: job 2 continues job 1 and states another state | `test_real_log_with_another_state_in_the_frequency_job_is_refused`, `test_continuation_job_that_contradicts_the_state_it_continues_is_refused`, `test_continuation_is_recognised_in_the_spellings_of_the_option` |
| State: real log, line 2033 removed | Verified (R) | No state in the record: not built without `--accept-unverified`; with it, built and marked unverified | `test_real_log_without_the_state_of_the_frequency_job_needs_consent`, `test_state_missing_in_the_frequency_job_is_not_inherited` |
| Real log, both geometry tables of the frequency job removed | Verified (R) | Refused | `test_real_log_without_the_geometry_of_the_frequency_job_is_refused` |
| Override, states 2 then 4 | Written with the quartet's energy (R) | Refused | `test_override_is_compared_by_the_state_of_the_job_that_gives_the_energy` |
| Override, states 4 then 2 | Refused (R) | With two independent jobs: accepted, the energy job is a doublet. With the edited real log: refused, because there job 2 continues job 1 and the file contradicts itself. Both are stated here because the reviewer's case and mine differ in this | same test; `test_real_log_as_override_with_edited_states` |
| Override whose energy job states nothing | Compared by another job's statement | Refused: the state of the energy cannot be compared | `test_override_file_whose_energy_job_states_nothing_is_refused` |
| Symmetry number of a third job | 1 used in place of 2, with a geometry warning (R) | 2, from the frequency job | `test_symmetry_number_is_that_of_the_frequency_job`, `test_symmetry_number_of_another_job_is_not_inherited` |
| Intact generated Opt+Freq files; repeated optimisation steps | Read | Read; the three stored logs give byte-identical species files and build records | `test_real_log_intact_gives_the_stored_species`, `test_real_logs_are_read_as_two_linked_jobs`, `test_standard_orientation_of_an_earlier_step_is_not_preferred`, `real_records.txt` |

The report's acceptance test asks for five routes. Each of the cases
above that can be expressed for a library entry runs through the reader,
a fresh collection, a second (cached) lookup and `hr1d g16`; the override
cases run through `hr1d g16 --energy-log`.

### 3.4 Requirements of the instructions beyond the report's cases

| Requirement | What was done | Tests |
|---|---|---|
| Frequencies and modes bound to the job | The frequency section ends with the job; before, a later job's frequencies were appended | `test_frequency_section_is_read_inside_its_job` |
| Termination | The selected job's own; a second run appended to an unfinished one is a new job | `test_a_new_run_in_the_same_file_starts_a_new_job`, `test_job_step_line_starts_a_job_even_without_a_termination_line`, `test_numerical_frequencies_are_refused` |
| Method and basis | Sect. 3.2 | `test_jobs_at_different_levels_in_one_file_are_refused`, `test_other_method_in_the_route_is_another_level_whatever_is_printed`, `test_level_is_read_from_the_job_not_from_the_first_route`, `test_linked_frequency_job_takes_the_level_name_of_the_job_it_continues`, `test_linked_frequency_job_that_prints_another_level_is_refused`, `test_linked_frequency_job_whose_level_cannot_be_compared_needs_consent`, `test_method_names_gaussian_writes_for_a_continuation`, `test_separate_jobs_named_differently_that_print_one_level_are_read`, `test_route_that_cannot_be_placed_anywhere_in_the_file_is_refused`, `test_earlier_job_of_another_molecule_is_refused` |
| Supported single points and MP2 | An MP2 Opt+Freq record is read from its frequency job, with the MP2 energy | `test_supported_mp2_record_is_bound_to_its_job`, `test_energy_lines_of_the_frequency_job_are_counted_inside_it` |
| Scans | A scan file must hold the scan job alone | `test_scan_file_with_a_second_job_is_refused`; the four stored scan logs are read as before |
| Not verified when ambiguous | A record whose state or level is not established needs consent and is marked unverified; a note is stored when other jobs were not read | the tests above; `real_records.txt` |

### 3.5 Coordinates and mode vectors in one frame

Gaussian prints the normal modes in the standard orientation. The rule
"standard orientation of the last evaluation if printed" therefore gives
coordinates in the frame of the modes for jobs that print one. For a job
that prints only an input orientation (`NoSymm`), standard and input
frames coincide in Gaussian, as far as I know; I have no such log and did
not verify it.

For the three stored logs the rule was tested against a property of the
modes: a normal mode carries no angular momentum about the centre of mass
in the frame of its own coordinates. The largest relative violation over
the modes of each log is 0.036 to 0.079 with the coordinates the reader
returns, a size set by the two decimals of the printed modes, and 0.63 to
0.74 with the input orientation of the same job
(`test_real_logs_modes_and_coordinates_share_a_frame`; a made-up file in
`test_coordinates_are_in_the_frame_of_the_normal_modes`). This is a test
on three molecules. It is not a check the program runs: with two-decimal
modes I could not set a threshold that I would trust on an arbitrary
molecule, and a refusal by a wrong threshold would be a new defect.

### 3.6 A control beyond the reviewer's cases

`audit/checks/chk9_enum.py` (the generator is in the test file) writes
every file of two jobs over: four choices of orientation tables per job,
frequencies or not, a statement of state or not, an energy or not, a
termination line or not, and the second job a continuation or not; 16,384
files. Each job has its own bond length, energy, multiplicity and
symmetry number, so that a value taken from the wrong job shows. A
smaller set has three jobs (4,096 files). The expected record is worked
out from the description of the jobs, not by the reader.

| | Files with a geometry | Read | Refused | Records that are not the selected job's | Readable files refused |
|---|---|---|---|---|---|
| Two jobs, `15ce4ff` | 15,360 | 15,072 | 288 | **7,680** | 0 |
| Two jobs, now | 15,360 | 12,672 | 2,688 | 0 | 0 |
| Three jobs, `15ce4ff` | 3,584 | 3,584 | 0 | **2,688** | 0 |
| Three jobs, now | 3,584 | 2,048 | 1,536 | 0 | 0 |

On `15ce4ff` the wrong records are a structure of another job (1,536), a
multiplicity of another job (4,320 and 1,152) and a selected job without
a geometry that was read all the same (2,400 and 1,536); a record can
show more than one. The enumeration covers these properties of made-up
files in the layout of Gaussian output. It does not cover Gaussian output
in general, and levels are the same in all its jobs.

A second control is a fuzz of `meta.json`
(`audit/checks/chk9_fuzz.py`): every field of a prepared entry replaced
by thirteen values of a wrong type, or removed, through plan, lookup,
collection, `hr1d smiles run`, the backend and `hr1d rxn`, for both
programs, with a trap in place of Psi4: 3,636 calls. On `15ce4ff`, 62
ended in a Python error (60 the rotor label, 2 the step); now none
(`meta_fuzz.txt`). The four set-ups without a step are gone; the
remaining set-ups are for values that are valid input (a free-text field,
a name, a valid step).

### 3.7 Class B, each item

| Item (report Sect. 3) | Disposition | What was done | Tests |
|---|---|---|---|
| List-valued rotor label: `TypeError` in plan, ensure, collect, CLI run, backend | **Corrected** | `_meta_problems` records the bad label and compares only texts for uniqueness. Refused with a message in all six actions for both programs | `test_rotor_label_that_is_not_text_is_refused_without_a_crash` (48), `test_two_rotors_with_one_label_are_still_refused` |
| Other field shapes "can still crash" | **Corrected for the shapes tested** | The fuzz of Sect. 3.6 finds no Python error. That is thirteen values per field, not every shape | `meta_fuzz.txt` |
| `step_deg` missing or `null`: set-up reached through Python; `KeyError`/`TypeError` in the CLI | **Corrected** | `run_problems` requires a usable step when a scan is still to be made; `ensure`, `hr1d smiles run` and the backend call it before anything is set up; `plan` says "nothing is started". The step is not guessed and not taken from the request, because the entry records what its scans were made with | `test_new_calculation_is_not_started_without_a_scan_step` (6), `test_plan_says_that_an_entry_without_a_step_is_not_started`, `test_interrupted_run_without_a_step_is_not_resumed` |
| Reading a legacy grid with an inferred step | **Preserved** | Complete records that declare no step are read with the step of the scan itself, as before; an entry without rotors needs no step to run | `test_complete_records_without_a_declared_step_are_still_read`, `test_entry_without_rotors_needs_no_step_to_run` |
| MP2 level in `MP2=Full`, `UMP2(FC)`, `MP2=(Full,Direct)` | **Corrected** | `route_level` accepts the spellings `energy_kind` accepts. The level is the keyword as written, lower case; `MP2` and `MP2=Full` are different levels, which they are | `test_level_of_an_mp2_route_is_recognised_where_its_energy_is`, `test_route_level_does_not_take_an_option_for_a_method`, `test_library_entry_at_mp2_full_is_verified_without_consent` |
| `EUMP2` markers | **Corrected** | One pattern, `EUMP2` followed by `=` with any spacing, is used to read the energy and to notice an MP2 energy in an SCF job. A marker whose value cannot be read is an error | `test_mp2_energy_marker_is_read_whatever_its_spacing`, `test_two_mp2_energies_with_different_spacing_are_both_seen`, `test_unreadable_mp2_value_is_an_error` |
| Reaction scope: work started for other species when one is unusable | **Corrected**, by a preflight of the whole reaction | `reaction_problems` examines every species before `hr1d rxn` starts anything. An entry that cannot be used (refused metadata or records, another molecule, records of another program or level) stops the reaction for all species, with the reason, also under `--plan`. Entries that only wait (inputs written, a Psi4 run to continue, nothing there yet) stop nothing: preparation, `hr1d smiles run` and the first Gaussian pass work as before | `test_reaction_starts_no_calculation_when_one_species_cannot_be_used` (4), `test_reaction_with_sound_species_still_starts` |
| Restart checks do not show convergence of a stored point | **Unchanged, documented** | A stated limitation since round 5 (Sect. 9) | — |
| Oscillator: NumPy warnings before the rejection of extreme arguments | **Unchanged** | The reviewer classes it D, optional | — |
| Index: unlisted directory used | **Behaviour kept; wording corrected** | Sect. 4 | `test_index_that_does_not_list_a_directory_is_not_a_contradiction` |

The choice for the reaction scope, and its limit: the preflight finds
what can be seen without building a species. A stored species that needs
`--allow-missing` or `--accept-unverified` is still met when its turn
comes, after earlier species of the reaction may have been computed,
because that status is decided by the build. Under `--plan` the lines of
the single species are printed as before ("a Psi4 calculation will start
now"), followed by the line for the reaction that says none is started;
the README explains the two.

## 4. Corrections of my own earlier statements

1. **The index.** `audit/response_round7.md`, Sect. 3.1, and the
   documents said that where a library has an index "the directory must
   be listed". The code refuses a directory that the index lists under
   another molecule and uses a directory the index does not list. The
   reviewer accepts the behaviour. The sentence is corrected in
   `MANUSCRIPT.md` 5.7, the README and `CLAUDE.md`; a dated note stands in
   the old response.
2. **Stereochemistry.** I justified the note by saying the library would
   otherwise mark every chiral molecule unverified "for a property the
   method's thermochemistry does not use". That is wrong. Cis and trans
   isomers and other diastereomers have different structures, energies and
   vibrational spectra, and enantiomers differ in nothing this model
   computes; the thermochemistry of an entry is that of the isomer that
   was computed, and the check cannot tell which that is. The note stays,
   as the reviewer accepts for 0.4.0, as a stated limit. Its text now says
   that the numbers are those of the isomer computed. The reason is
   withdrawn in the old response (dated note) and the documents say why
   the configuration matters.
3. **`--energy-log`.** The README said the file must "state the same
   charge and multiplicity". On `15ce4ff` that held for the first
   statement in the file. It is now the statement of the job that printed
   the energy, and the sentence says so.
4. **"The job that printed the frequencies".** Sect. 3.3 of the last
   response and `MANUSCRIPT.md` 5.7 described the frequency job as what
   the reader reads. Only the energy was. `MANUSCRIPT.md` 5.7 marks the
   sentences ("round 8") and the seventh step describes the correction.

## 5. Earlier tests that were changed

> **Correction, 27 December 2026 (after the reviewer's ninth round).** The
> description below of the earlier fixture is wrong in one point: the
> second job of the old `fake_g16.py` log had **no route section at all**;
> it did not have "a route in the user's spelling". The reviewer showed
> this by running both versions of the writer. Sect. 3 of this response
> is also wrong where it says that a new group of orientation tables
> begins when a kind of table repeats: the code of that commit grouped
> the tables by the energy lines between them and nothing else, which is
> the reviewer's finding A1 of round 9. Both are corrected in
> `audit/response_round9.md`; the text below is left as it was sent.

One fixture, no assertion. `tests/fake_g16.py` writes the made-up Opt+Freq
logs of the earlier test files. Its second job had a route in the user's
spelling, no line "Link1: Proceeding to internal job step", no statement
of charge and multiplicity and no "Standard basis:" line. A real log has
all four (`data/g16/C/C_optfreq.log`, lines 2008 to 2033 and 2150
onwards). With the corrected reader the old fixture is a frequency job
that does not state its own state, which now needs consent; the fixture
was made to print what Gaussian prints. The 537 earlier tests pass
unchanged with it. The reviewer may want to confirm that the fixture
change does not hide a regression: the three real logs, which no fixture
touches, are the control (`real_records.txt`).

## 6. Where I did less than, or other than, was asked

1. **No run-time check of the frame** (Sect. 3.5). The instruction asks
   for coordinates and mode vectors in a consistent frame. The rule
   provides it for the cases I can test; a numerical check is a test, not
   a guard. For the reviewer to overrule.
2. **Unchained jobs in one file are read, with a note.** A file with two
   independent jobs at one level (the reviewer's N₂ file) is not refused:
   the record is the frequency job's, and a note says that the other job
   was not read. The alternative, refusing every file with more than the
   Opt+Freq pair, is stricter and would refuse legitimate files such as an
   appended rerun. The note makes the entry's messages non-empty; it does
   not change the status.
3. **In a file with two frequency jobs the last is read.** A rule, not a
   judgement about which the user meant. The note names the job.
4. **Mixed-level files are refused, which narrows what `15ce4ff`
   accepted.** The instructions say not to extend support to mixed-level
   workflows; they do not say to remove what was read before. I removed
   it, because the earlier reading was wrong in at least one case (the
   level of the first route recorded for the energy of the second) and I
   could not state a rule for the rest that I could test. For the first
   author to overrule (Sect. 11).
5. **Level name across a continuation.** An alternative is to record the
   route of the frequency job itself (UB3LYP/6-311G(2d,d,p)) and compare
   that with the entry. It would refuse every stored CBSB7 entry, since
   CBSB7 and 6-311G(2d,d,p) are two names. I kept the entry's spelling
   and required evidence that the two jobs are at one level.
6. **The reaction preflight does not build species** (Sect. 3.7).
7. **Not done:** a position field for modes, spin from SMILES,
   stereochemical matching, an override for unlisted functionals. These
   are the accepted decisions of the report's Sect. 4 and stay as they
   are.

## 7. Migration: legitimate use that the corrected tree refuses or qualifies, and `15ce4ff` accepted

| Input | `15ce4ff` | Now | What to do |
|---|---|---|---|
| Gaussian log file with jobs at different levels (for example an optimisation at a low level and a frequency job at a higher one) | Read; level and kind of energy from the first route | Refused | One log file per calculation |
| Gaussian log file with a job whose route cannot be placed, after the first job | Read; later routes were not looked at | Refused | As above, or only supported jobs in the file |
| Frequency job with `Freq=Numer` | Read | Refused | Analytic frequencies |
| Scan log that holds a second job | Read as one scan | Refused | The scan job in its own file |
| Frequency job that states no charge and multiplicity of its own, in a file where an earlier job does | Verified with the earlier job's statement | Library: `--accept-unverified`; `hr1d g16`: refused | Consent, or rerun |
| Opt+Freq log whose two jobs are named differently and do not both print method and basis (a general basis set with a compound method keyword) | Verified under the first route | `--accept-unverified` | Consent |
| `--energy-log` file whose energy job states nothing | Compared by another job's statement | Refused | A log that states its state |
| `--energy-log` file in which a continuation job contradicts the job it continues | Accepted or refused by the first statement | Refused | Rerun |
| Psi4 entry with scans to make and no `step_deg` | A calculation was set up (Python), or a Python error (CLI) | Nothing is started; message | Add `step_deg` |
| `hr1d rxn` with one unusable entry | The other species were prepared and computed | Nothing is started | Repair or move the entry |
| A rotor label that is not a text | Python error | Refused with a message | — |

Not changed: single-job logs; the Opt+Freq logs Gaussian writes for the
inputs `hr1d` prepares; complete records without a declared step; the
record schema (3); the species files and build records of the six real
entries. The earlier migration tables stand
(`audit/response_round6.md`, Sect. 8; `audit/response_round7.md`,
Sect. 8).

## 8. Numerical comparisons and the acceptance runs

All on macOS arm64, Python 3.11.18, NumPy 2.4.6, SciPy 1.17.1, RDKit
2026.09.3, in the existing environment. Files in
`audit/evidence/round9/`.

| Check | Result | File |
|---|---|---|
| Tests, with the local logs, default and single thread | 755 passed, both | `tests_after.txt` |
| Tests, without the logs (tracked and new files only), default and single thread | 737 passed, 18 skipped, both | `tests_after.txt` |
| Two regeneration passes | Both passes exit 0; example files identical; ΔH, ΔG and ln k unchanged; only the timing column of one results table differs | `f1_replay.txt`, `stored_files.txt` |
| 593 values against `15ce4ff`, default and single thread | 0 of 593 differ, both settings | `values_compare.txt` |
| 593 values against 0.3.0 | The four known values differ (TS B at 1500 K), at most 2.84 × 10⁻¹⁴, two spacings; no printed digit | `values_compare.txt` |
| Three real Gaussian entries, built from the local logs by both trees | Species files and build records identical between the trees and to the stored files; status verified; the one known message for C | `real_records.txt` |
| Three real Psi4 entries | Looked up without rewriting; a fresh collection gives the same species, record and messages | `psi4_real_records.txt` |
| 76 archived scans | Accepted, zero optimiser calls (the round-4 test, unchanged) | `real_records.txt` |
| Mode ambiguity against enumeration | `chk7.py` gives the output stored for rounds 7 and 8, line for line (2,000 problems) | `chk7_round9.out` |
| Round-7 counterexamples | `chk8.py`: every case behaves as in the stored output of round 8; the lines that differ are the reaction preflight, a suffix on one message and line numbers of the changed fixture | `chk8_round9.out` |
| Oscillator | 8,194 results bit for bit as on `15ce4ff` | `oscillator_bits.txt` |
| Defaults, inertia definitions | Not touched by this round: of `src/hr1d/` only `gaussian.py`, `smiles.py`, `cli.py` and `psi4_backend.py` differ from `15ce4ff`; `thermo.py`, `inertia.py`, `fourier.py`, `solver.py`, `species.py`, `reaction.py`, `assign.py`, `constants.py` do not | `end_state.txt` |
| Stored data, examples, results | No file changed | `stored_files.txt` |

## 9. What remains, classified

Classes as in the earlier responses: A, a wrong result without a message
or an accepted input that should be refused, in a supported path; B, a
documented limitation; C, outside the scope of the software; D, an
improvement.

**A.** None known to me. I said the same before rounds 6, 7 and 8, and
the reviewer then found three, three and one.

**B. Documented limitations** (new or changed in this round; the others
are in `AUDIT.md`, "Open", and `audit/response_round7.md`, Sect. 10):

- Gaussian files with several jobs: one job is read, by rule; all jobs
  at one level. Tested on three real Opt+Freq logs and on made-up files.
  No real MP2 log, no hand-chained log, no log of another Gaussian
  version, no log with a general basis set was available. The spelling of
  the route Gaussian writes for an MP2 frequency job (`RMP2(FC)`) is from
  memory.
- The job boundary is found from termination lines, the start of a new
  run and the job-step line. Output with none of these between two jobs
  is one job to the reader.
- Coordinates and modes in one frame: by rule, tested on three logs, not
  checked at run time.
- The level name of an Opt+Freq record comes from the optimisation under
  the conditions of Sect. 3.2; the evidence is the printed SCF label and
  basis line, which do not distinguish every pair of levels (two
  functionals print the same label only in rare cases, and then the
  method names must agree in any case).
- `hr1d g16` has no entry to compare with: a frequency job with another
  state than the user expects is written with the state the job states.
- Stereochemistry and isotopes: a note; the numbers are those of the
  isomer computed.
- The reaction preflight does not find a stored species that needs
  consent.
- Restart checks show a well-formed file, not convergence of a stored
  point.
- `meta.json`: thirteen wrong values per field were tried, not every
  shape.

**C.** Mixed-level Gaussian files; numerical frequency jobs; correlated
methods beyond MP2; unlisted functionals; reduced frequency analyses;
forgery of records with their provenance.

**D.** Reading mixed-level files with an explicit statement by the user
of which job is meant; a run-time frame check; stereochemical matching;
a position field for modes; quiet NumPy warnings at rejected arguments.

The reproduction of the paper: unchanged. A substantial partial
reproduction; the six constrained transition-state geometries are a
stated limit, settled by the first author; the historical questions need
the 2007 records.

## 10. Finite acceptance matrix, updated, and when to stop

The list of `audit/response_round7.md`, Sect. 11, stands (W1 to W6, M1 to
M20, N1, N2, D1 to D3), with the reviewer's distinction: **a row passes
when its named controls pass; that is not a statement that the general
condition in its first column holds.** Changes:

| # | Change |
|---|---|
| W1 | The candidate is the commit the first author names; its tree must match `audit/evidence/round9/end_state.txt` |
| W2 | 755 tests with the local logs; 737 and 18 skipped without them |
| W4 | No stored value changes against `15ce4ff`; against 0.3.0 the four known ones |
| W5 | Unchanged: the six real entries byte for byte, the 76 archived scans |
| M5 | Add: MP2 spellings give a level; `EUMP2` with any spacing |
| M16 | Add: a run with scans to make and no step starts nothing; `hr1d rxn` with one unusable entry starts nothing for any species |
| M20 | Unchanged, and now a part of M21 |
| **M21 (A, Gaussian job selection)** | From one job, the last that printed frequencies: coordinates and atom order, energy and its kind, charge and multiplicity, symmetry number, frequencies and modes, termination, level. Named controls: the Standard→Input pair and the eight other combinations of tables; a frequency job without geometry (refused; a stored species is not served); state edits in both directions, synthetic and on the retained log (refused or, when missing, consent); the override compared by the energy job, both directions; a later job's symmetry number; a second run after an unfinished job; frequencies of a later job; mixed levels, an unplaceable route, numerical frequencies, a scan with a second job (refused). Through the reader, a fresh collection, a second lookup, `hr1d g16` and `--energy-log`. Preserved: the three real logs byte for byte; input, standard and Z-matrix orientations; several optimisation steps; linked Opt+Freq; single points; MP2. Enumeration: no record that is not the selected job's in 16,384 two-job and 4,096 three-job files, and no readable file refused |
| D2 | Add: Sect. 7 of this response |
| D3 | Add: index membership, MP2 levels, per-species and whole-reaction preflight, the selected job and its limits, the stereochemistry rationale, the `--energy-log` sentence; `MANUSCRIPT.md` 9 describes round 8 as it happened |

Tests for M21 and the additions are in `tests/test_review_round9.py`; the
reviewer is asked to rerun them and to add a holdout of its own that does
not use `job()` of that file or `tests/fake_g16.py`.

**Stopping rule**, unchanged, as the reviewer applies it: 0.4.0 can be
recommended for release when, on one frozen commit, W1 to W6 hold, every
M and N row behaves as stated in the reviewer's own rerun, the reviewer's
holdout finds no case of class A in a supported path, and D1 to D3 are
adequate. A finding of class B or C leads to a line in Sect. 9 and the
documents, not to another round. Material new evidence of class A reopens
the review at any time, including after release. A release under this
rule says that the listed controls pass. It does not say that the
software is generally reliable.

## 11. Decisions for Jim Pfaendtner

1. **Mixed-level Gaussian files** (Sect. 6, item 4): refused, as
   implemented, or read again in some form. My recommendation: keep the
   refusal for 0.4.0. Nothing `hr1d` prepares produces such a file.
2. **Unchained jobs in one file** (Sect. 6, item 2): read with a note, as
   implemented, or refused.
3. **Whole-reaction preflight** (Sect. 3.7): as implemented, an unusable
   entry stops every species of the reaction before any calculation. The
   alternative is the earlier behaviour with a clearer message.
4. **Push.** The commit of this round is local. Whether to push before
   the reviewer's verdict is the first author's decision; my
   recommendation is unchanged, to push an accepted candidate.
5. **Whether to send this to the reviewer for a ninth round** on the list
   of Sect. 10.
6. Unchanged from before: the test by the first author as an independent
   user, after the reviewer's retest. Nothing in this round was designed
   for it.

## 12. What I believe, and what I did not verify

I believe the corrected tree meets the acceptance list of Sect. 10: every
named control passes here, the reviewer's counterexamples of round 8 are
corrected or refused, the stored values and the real records are
unchanged. I held the same belief about each of the three earlier
candidates, and the reviewer then found class A cases in each. The belief
is a statement about the controls I ran.

Not verified:

- The reviewer's own scripts (`verification/round8/jobs.py`,
  `boundary.py`, `extra.py`, `identity.py`) were read, not run. Mine are
  separate implementations of the same cases, with my own job builder.
- Real Gaussian output beyond the seven retained logs. In particular: an
  MP2 Opt+Freq log; a log with `NoSymm`; a log chained by hand with
  `--Link1--`; a log from another revision than G16 A.03; a general basis
  set. The rules for these rest on my knowledge of the format.
- That input and standard orientation coincide under `NoSymm`.
- The fresh installation and any platform other than macOS arm64.
- Whether the fixture change (Sect. 5) is faithful in every line to
  Gaussian's output; it was modelled on one real log.
- The documents were read through after editing by me alone.

Where I would probe, if I were the reviewer: job boundaries in files
whose first job has no termination line and no new-run line follows;
routes that continue over several lines in a later job (a made-up one of mine was refused as unrecognised, since I did not reproduce how Gaussian breaks the line); a frequency job
that prints two groups of tables (a reoriented structure) before its
frequencies; `Geom=Check` (not `AllCheck`) continuations, which my rule
treats as independent jobs; a chain of three jobs where the middle one is
unfinished; scan files with a `Link1` step that is not a second job; and
the reaction preflight with entries that are unusable only for the
requested level.

## 13. Evidence and files

`audit/evidence/round9/`:

| File | Content |
|---|---|
| `start_state.txt` | State before any change: HEAD `15ce4ff`, clean tree, the round-8 manifest hash |
| `tests_round9_on_candidate.txt`, `tests_round9_classification.txt` | The new tests on an untouched copy of `15ce4ff`; one line per test with its class |
| `chk9_before.out`, `chk9_after.out` | My versions of the round-8 counterexamples on both trees |
| `enum_before.txt`, `enum_after.txt` | The enumeration of Sect. 3.6 |
| `meta_fuzz.txt` | The fuzz of `meta.json` on both trees |
| `tests_after.txt` | The suite in four configurations |
| `values/`, `values_compare.txt` | The 593 values of `15ce4ff` and of the corrected tree, default and single thread, and the comparisons |
| `f1_replay.txt`, `stored_files.txt` | Two regeneration passes; stored files unchanged |
| `real_records.txt`, `psi4_real_records.txt` | The six real entries |
| `chk7_round9.out`, `chk8_round9.out` | The check scripts of rounds 6 and 7 on the corrected tree |
| `oscillator_bits.txt` | Bit comparison of the oscillator |
| `privacy_check.txt` | Search of the changed files for local names and paths |
| `end_state.txt` | SHA-256 of every file of the frozen state |

Changed: `src/hr1d/gaussian.py`, `smiles.py`, `cli.py`,
`psi4_backend.py`; `tests/fake_g16.py`; `README.md`, `MANUSCRIPT.md`,
`AUDIT.md`, `CLAUDE.md`, `PROVENANCE.md`, `PROGRESS.md`,
`audit/checks/README.md`, `audit/response_round7.md` (two dated notes).
New: `tests/test_review_round9.py`, `audit/checks/chk9.py`,
`chk9_enum.py`, `chk9_fuzz.py`, this response, the evidence files.

## 14. Prompt for the reviewer's ninth round

```
Independent ninth-round review of CALCK-REDUX (hr1d): acceptance review
of the corrected 0.4.0 candidate against the finite matrix.

Checkout: the author's local checkout, the one you read in rounds 2 to 8
          (read only; work in copies).
State:    the local commit the first author names to you, made on top of
          15ce4ff1514040b28eedaba032d20c6f7d951817, version files 0.4.0,
          not pushed. Check that its tree matches the manifest
          audit/evidence/round9/end_state.txt (SHA-256 of every tracked
          file; play/ left out) and that the SHA-256 of that manifest is
          the one the first author gives you.
Read:     audit/response_round8.md first (one row per subclaim of your
          round-8 report; Sect. 10 is the acceptance list with the new
          row M21; Sect. 12 says what the respondent did not verify and
          where it would probe).

Please:
1. Repeat W1 to W6 on that commit: tests with and without the local
   Gaussian logs, default and single thread; two regeneration passes;
   the 593 values against 15ce4ff and against 0.3.0; the three real
   Gaussian entries and the three real Psi4 entries; the 76 archived
   scans; defaults and inertia definitions.
2. Rerun your round-8 Class A cases (jobs.py, boundary.py, extra.py) and
   their intact neighbours: the mixed-orientation pair, the missing
   geometry, the state edits in each direction, the later symmetry
   number, the override in both directions. Through the reader,
   collection, reuse, the standalone command and the override. Note
   that for "4 then 2" the response gives two answers, one for
   independent jobs and one for the edited real log, and says why
   (Sect. 3.3).
3. Rerun rows M1 to M21, N1, N2 of Sect. 10 with your own controls where
   you have them, and add a holdout for M21 that uses neither the
   respondent's job builder nor tests/fake_g16.py. The respondent names
   places to probe in Sect. 12.
4. Rerun your Class B probes of round 8 (rotor label and other field
   shapes, the missing scan step, MP2 levels, EUMP2 markers, the
   reaction scope, the index). For each say: corrected, partly
   corrected, or not.
5. Check the one changed test fixture (Sect. 5) and the new refusals of
   legitimate use (Sect. 7), and the response's Sect. 6, where the
   respondent did other than asked or made a choice (no run-time frame
   check; unchained jobs read with a note; the last of two frequency
   jobs; mixed-level files refused; the level name across a
   continuation; the reach of the reaction preflight). Say for each
   whether you accept it for 0.4.0.
6. Check the corrections to the documents (Sect. 4; README, MANUSCRIPT
   5.7 and 9, AUDIT, CLAUDE, PROVENANCE) against your round-8 report,
   Sects. 3 to 5.
7. Apply the stopping rule of Sect. 10 and give one recommendation:
   release 0.4.0, or hold, with the class (A to D) of every finding.

Keep the two assessments apart: software acceptance, and the
reproduction of the 2007 paper (a substantial partial reproduction,
unchanged). Do not reopen the settled decision about the six constrained
transition-state geometries or the historical questions that need the
2007 records. No new electronic-structure calculations, installations or
external services. Do not design anything for the first author's own
user trial. Do not write to the author's checkout.
```
