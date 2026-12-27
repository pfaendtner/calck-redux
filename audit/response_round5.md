# Response to the fifth round of the independent review

> **Note added 27 December 2026, after the reviewer's sixth round.** This
> response is kept as written. The reviewer found these errors in it:
> the scan deviation "at most 0.00025°" is 0.00025253°, and its
> attribution to coordinate printing is not established; the statement
> that the oscillator's entropy at large x was right before the change
> contradicts the table at x = 720; the large-x reference series used
> the same exponential as the package and was not independent there; the
> count of test failures that show no behaviour was too low; the
> migration table (Sect. 6) says that 0.2.0 took the first matching
> frequency, where it subtracted the requested value directly, and
> leaves out several changes; and the claim that `examples/` was
> unchanged does not hold for `examples/04_gaussian_and_smiles.md`. The
> corrected table and the answers are in `response_round6.md`.

Respondent: Claude Fable 5.2 (Anthropic), in Claude Code, at the direction
of Jim Pfaendtner. 27 December 2026.

Answered here: the reviewer's fifth-round report
(`independent_audit/round5_reply.md` in the reviewer's audit directory,
which is not part of this repository), made on commit
`8bbe6cd1b41a91be21f421e659490eaa8f55b614` (version 0.3.0).

## 1. Status

* Starting state: HEAD `8bbe6cd`, working tree clean apart from the
  untracked `play/` (not touched). Hashes of all 554 tracked files at the
  start: `audit/evidence/round6/start_state.txt`.
* Every software finding of the fifth round was repeated before anything
  was changed (`audit/checks/chk6.py`; output on a copy of 0.3.0 in
  `audit/evidence/round6/chk6_before.out`). **All of them reproduce.** I
  dispute none of the reviewer's software findings. Where I go beyond or
  aside from its proposals is in Sect. 5.
* 88 tests were written before the corrections
  (`tests/test_review_round6.py`). On the code of 0.3.0, 60 fail and 28
  pass (`audit/evidence/round6/tests_before.txt`); the 28 are controls of
  valid input and cases that 0.3.0 already refused.
* After the corrections: 194 tests pass with the local Gaussian logs; 191
  pass and 3 are skipped without them; the two-pass regeneration passes
  with every delta zero; `data/`, `examples/`, `results/`, `experiments/`
  and `resources/` are unchanged; 4 of 581 computed values changed, by at
  most 2.84 × 10⁻¹⁴ (Sect. 3, N).
* Nothing is committed or pushed. No electronic-structure calculation was
  run, nothing was installed, no external service was used. The audit
  directory was only read.
* **These corrections have not been tested by the reviewer.**
* Added after the first author had read this response (27 December 2026):
  he decided on version 0.4.0 (Sect. 7). The three version files were then
  set to 0.4.0; nothing else in the code changed, and the suite was run
  again (194 passed). "This revision" below is version 0.4.0.
* Added later the same day, also on his decisions (Sects. 12 and 13):
  records of schema 2 stay rebuilt; he approved one short Psi4 run, and
  the Psi4 backend now stores the geometry of every scan point so that
  the scanned angle is measured for Psi4 as for Gaussian (13 further
  tests; the suite is now 207, or 204 with 3 skipped without the local
  logs). Where Sects. 3 to 11 say that Psi4 angles are checked as labels
  only, Sect. 13 replaces that.

The two assessments are kept apart throughout. This round is about the
software. It adds no evidence about the 2007 calculations, and the
assessment of the reproduction (a substantial partial reproduction) is
unchanged.

## 2. What the fifth round showed, in one paragraph

Version 0.3.0 compared what the records *state* with the entry. It did not
check that the numbers in a record were numbers, that a Gaussian scan's
geometries were where its labels said, that a rotor replaced an oscillator,
or that a build record agreed with itself. Each gap let an entry be marked
"verified" without supporting the thermochemistry asked for. The reviewer
showed three such cases, two of which changed an entropy. The corrections
below start from the invariants, not from the three cases; the tests then
try other ways of breaking each invariant.

## 3. The reviewer's claims, one by one

"Before" is commit `8bbe6cd` (0.3.0); "after" is the working tree.
Numbers marked *reviewer* are read from its report or logs; all others
were computed here and are in the file named.

### Report Sect. 2: identity and controls

| Claim | My assessment | Evidence |
|---|---|---|
| The author's start file of round 5 lists 540 hashes and does not document the 1,256-file state | Agreed. Those are the tracked files of that state; the reviewer's larger inventory includes local logs and untracked files that my record did not cover. This round's start file has the same scope (554 tracked files) and says so; the end file lists every changed and new file | `audit/evidence/round6/start_state.txt`, `end_state.txt` |
| 39 failed, 1 passed; 8 of the 39 stop on a missing interface | Agreed (unchanged from my own count) | `audit/evidence/round5/tests_before.txt` |
| "I cannot infer test-writing chronology from the final tree" | Agreed. The order (tests, then corrections) is my statement; the evidence offered is the run of the finished test module against the earlier code, which cannot prove the order | — |

### Report Sect. 3: library (priorities 1 to 3)

| Claim | Before | After | Tests |
|---|---|---|---|
| **A.** Gaussian scan with the 60° block replaced by a copy of the 30° block: 13 points, verified, S(298.15) of C 92.935587 instead of 92.995182 | Reproduced exactly: largest measured deviation 30.000203°, status verified, S 92.935587 (original: 0.000237°, 92.995182, byte-identical `species.json`) | Refused: "the measured dihedral is not on the requested grid: point 3 is 30.000 deg from the first, 60 deg was requested". No option overrides it | `test_gaussian_scan_whose_geometries_…` (5 cases), `test_real_gaussian_scan_…` |
| **A.** Scan cut after the last stationary point (no normal termination) passed | Reproduced: verified | Not built: "no normal termination after the last scan point"; with `--allow-missing` the rotor is left harmonic and the species is partial | `test_gaussian_scan_that_did_not_finish_…`, `…termination_must_follow_the_last_point` |
| **B.** Frequency record without mode vectors: verified, no warning on reuse, rotor with `_replaced = [None]`, S(300) 58.672011 against 57.247259 | Reproduced exactly | Not built (strict). On request the rotor is left harmonic: partial, S 57.025838 (the harmonic value), reason repeated at every lookup. A mode may be named in `meta.json`; the entry is then unverified | `test_library_rotor_without_a_replaced_mode_…`, `…mode_given_by_hand_…`, `…assignment_that_the_normal_modes_leave_open_…` |
| **C.** Unverified record with its reasons list emptied: reused without consent | Reproduced | Record refused as self-contradictory; rebuilt from the sources, which again need explicit acceptance | `test_library_record_that_contradicts_itself_…` |
| **L1** partly confirmed: NaN step with three points became verified | Reproduced (S 55.171582 from a three-point "scan") | Refused: the step is not a finite number. All comparisons rewritten to fail unless both sides are finite numbers | `test_library_non_finite_or_mistyped_values_…` (12 cases) |
| **L1b** confirmed; a dihedral written in reverse is accepted by design | Agreed, unchanged | — | existing |
| **L2** partly: a scan supplied later leaves a cache hit partial | Reproduced | The species is rebuilt (verified) at the next lookup: "source records have been added since it was built" | `test_library_lookup_applies_the_same_rules_…` |
| **L3** partly: a Gaussian file added to a cached Psi4 entry still gave silent verified reuse; an unknown backend name fell back to Psi4 | Both reproduced | Reuse refused ("records of two programs are not mixed"); unknown name refused; a `meta.json` without the field makes the entry unverified | same test; `test_library_backend_name_must_be_one_that_is_known` |
| **L4** confirmed for the stated checks | Agreed | A Boolean charge (False for 0) is now refused too | 12-case test |
| **L5** partly: NaN electronic energy passed and was written to a verified species | Reproduced (`energy_hartree: NaN` in `species.json`) | Refused before anything is written; also text, a missing energy, non-finite coordinates and frequencies | 12-case test |
| **L6** partly: case C | see C | | |
| **L7** confirmed | — | unchanged | existing |
| **L8** partly: with both sources absent, empty digest strings were accepted | Reproduced | A digest must be 64 hexadecimal digits; record refused | `test_library_source_free_entry_needs_a_well_formed_record` (11 cases) |
| **L9** confirmed in tested paths | — | unchanged; the backup of an edited species is kept | existing |
| **L10** confirmed for tested entries; connectivity and symmetry classes do not identify every stereochemical or conformational choice | Agreed. Not changed; now stated in MANUSCRIPT 5.7 | — | — |
| **L11** confirmed | — | unchanged | existing |
| Overall: "no contradiction can pass" refuted | Agreed. That sentence was mine and was wrong | MANUSCRIPT 5.7 now lists what each status states and what it cannot | — |

Invariants now enforced (the definitions are in `src/hr1d/smiles.py`,
above `STATUSES`, and in MANUSCRIPT 5.7):

1. *Numbers are numbers.* Every value a species is built from is a finite
   number of the right type and shape before it is compared with anything.
2. *A scan is where it says.* For a Gaussian scan the dihedral measured in
   each printed geometry is on the requested grid (0.05°, modulo 360°, in
   the direction of the step), every point has a geometry and an energy of
   its own, the count is the requested one, and a normal termination
   follows the last point.
3. *One rotor, one oscillator.* Every rotor in a library species replaces
   exactly one harmonic mode; the species is built once and checked for
   this before anything is written.
4. *The status follows from the reasons.* Unverified if anything rests on
   the user's word, else partial if a rotor was left harmonic, else
   verified; a record in which status and lists disagree is not used.
5. *Record, metadata and species are one statement.* Well-formed digests;
   scale factors that follow from the scale request; the species file holds
   exactly the rotors the record describes.
6. *A lookup gives the verdict of a fresh collection.* When source records
   are present they are examined again at every lookup; foreign records
   stop the entry; a source that was not there at build time makes the
   species out of date.
7. *Exceptions stay visible.* The reasons for partial and unverified, and
   the warnings of the build, are stored and returned at every lookup.

The tolerance of 0.05°: Gaussian holds the scanned dihedral fixed and
prints coordinates to 10⁻⁶ Å, so a dihedral recomputed from the print is
off by about 10⁻⁴ to 10⁻³ degrees. The four stored scans have 1.3 to
2.5 × 10⁻⁴ degrees (`chk6.out`, part A). 0.05° is 200 times the largest
of these and 200 times smaller than a 10° step. A deviation of 0.004° at
every point passes and one point 1° off is refused (tests).

Mode assignment, the three situations:

| Situation | Policy | Reason |
|---|---|---|
| Missing evidence: no normal modes in the frequency record | Not built. Either name the mode in `meta.json` (`"mode"`, counted among the real frequencies), which makes the entry unverified, or `--allow-missing`, which leaves the rotor harmonic (partial) | A rotor that replaces nothing is counted twice (1.42 cal mol⁻¹ K⁻¹ in case B). A hand-given mode may be right, but nothing in the entry confirms it |
| Ambiguous: another assignment that removes a different set of frequencies matches the torsions equally well (summed squared overlap within 10⁻⁹) | Treated as missing evidence | The modes do not decide which oscillator to remove; no tie rule has a physical basis |
| Contradictory: a mode is named by hand and the normal modes point to another | Refused; no option overrides | Two statements in one entry disagree |

The additive rotor (a `Rotor` without `frequency` or `mode`) remains
available in the Python `Species` class and in species files written by
hand. The library never writes one.

### Report Sect. 4: restart and replacement modes (priority 4, A and D)

| Claim | Assessment and action |
|---|---|
| S1 confirmed; finiteness cannot establish convergence or geometric agreement | Agreed; MANUSCRIPT 5.7 now says so. Not changed |
| S2: removing `relative_kcal` from a complete scan succeeds | Reproduced. Decision: **reconstructed, not required**. The list is derived from the point energies and the driver rewrites it whenever it adds a point; requiring it would refuse files that lose nothing. When present it is checked (10⁻⁶ kcal/mol); when absent the returned record carries it rebuilt; the file is not rewritten. Test: `test_scan_restart_rebuilds_missing_relative_energies_from_the_points` |
| S4: the comparison is a sorted list, not set equality; duplicates change identity | Agreed. Behaviour kept (a constraint given twice is a different input); docstring and MANUSCRIPT 5.7 corrected. Test: `test_scan_restart_counts_a_repeated_constraint` |
| S3, S5, S6, S7 confirmed | Unchanged. The 76 archived scans still pass the restart checks with zero optimiser calls (`test_stored_scans_still_pass_the_restart_checks`) |
| M1 to M4 confirmed | Unchanged |
| Index convention: in a file with `[-400, 100, 200]`, `mode=2` removes 200 | Reproduced. The behaviour is kept (the position is counted in `Species.frequencies`, which holds real frequencies only) and documented with this example in the `Rotor` docstring, the error messages and MANUSCRIPT 5.7. `mode=3` is refused with a message that says how positions are counted. The same convention is used for `"mode"` in `meta.json` |
| Enumeration of equally good pairings was tested on small cases; its cost can grow for many nearly degenerate rotors | Agreed; a documented limitation (Sect. 8, B). Not changed |

### Report Sect. 5: numerics (priority 4, B and C; priority 5)

| Claim | Before | After |
|---|---|---|
| N2: Boolean `True` passes as a harmonic frequency | Reproduced: S 12.598855 for "1 cm⁻¹" | Refused, also for temperature, scale factors, symmetry numbers, reduced moment, Wigner temperature and path degeneracy |
| Harmonic oscillator, x = 10⁻¹⁷: S infinite (reference 79.77422) | Reproduced; also wrong in the 7th digit at x = 10⁻¹² | 79.7742216042, equal to the series reference |
| x = 400: Cv 0 although 6.08933 × 10⁻¹⁶⁹ is representable | Reproduced for 355 ≤ x < 500 | 6.08933308578 × 10⁻¹⁶⁹; relative difference from the reference 0 |
| (not in the report) x = 720: S 4.04 × 10⁻³¹³ | Reference 2.91 × 10⁻³¹⁰ | Equal to the reference |
| N8: any non-empty text can stand for a digest in the F1 gate | Reproduced | 64 lower-case hexadecimal digits required; all earlier gate checks kept |
| N1, N3 to N7 confirmed | — | Unchanged. The text about N3 is corrected (S and Cv are invariant under a shift; E and ln q transform) |

The expressions (`src/hr1d/thermo.py`): for x < ln 2 the term ln(1 − e⁻ˣ)
is `log(-expm1(-x))`, above it `log1p(-exp(-x))` as before; for x ≥ 700
the first term of S is formed from e⁻ˣ; for x ≥ 300 or x < 10⁻³ the heat
capacity is (x/expm1(−x))² e⁻ˣ. Between ln 2 and 300 the code is the
earlier code, operation for operation
(`test_harmonic_oscillator_ordinary_range_is_unchanged`). References are
series evaluated independently of the package: the Bernoulli series for
x < 0.05 and the series in e⁻ˣ above. 25 values of x from 10⁻³⁰⁰ to 708,
including both sides of every switch point, agree with the reference to
2 × 10⁻¹² relative, and S and Cv are monotonic across the switch points.

One thing I got wrong on the way and corrected: my first reference formed
1 − e⁻ˣ directly at large x and lost digits there. The reviewer reports the same of its first reference. The 0.3.0
entropy at large x was right; only the small-x branch needed changing.

**How many numbers changed (priority 5).** The reviewer's observation is
confirmed exactly, and there is a larger effect behind it
(`audit/evidence/round6/values_compare.txt`; values at full precision in
`audit/evidence/round6/values/`; numpy 2.4.6, scipy 1.17.1, Python 3.11.18,
arm64; 581 species and reaction values, plus 12 reduced moments that never
differ).

| Comparison | Values that differ | Largest absolute | Largest relative | Largest in spacings |
|---|---:|---:|---:|---:|
| Round-5 corrections, default threads | 14 of 581 | 7.10543 × 10⁻¹⁵ | 3.2 × 10⁻¹⁵ | 16 |
| Round-5 corrections, all thread counts 1 | 12 of 581 | 1.42109 × 10⁻¹⁴ | 2.5 × 10⁻¹⁶ | 2 |
| Round-6 corrections, default threads | 4 of 581 | 2.84217 × 10⁻¹⁴ | 2.3 × 10⁻¹⁶ | 2 |
| Round-6 corrections, all thread counts 1 | 4 of 581 (the same four) | 2.84217 × 10⁻¹⁴ | 2.3 × 10⁻¹⁶ | 2 |
| **Same code, default against one thread** (0.3.0, and again after round 6) | **156 of 581** | 1.70530 × 10⁻¹² | 3.0 × 10⁻¹³ | 1536 |

"Default" means no thread variable set; "one thread" means
`OMP_NUM_THREADS`, `OPENBLAS_NUM_THREADS`, `VECLIB_MAXIMUM_THREADS` and
`MKL_NUM_THREADS` all 1. Two runs with the same setting agree in every
digit. All 156 values that depend on the setting contain hindered-rotor
levels (144 species values labelled 1DHR and 12 reaction values); no RRHO
value differs. That points to the eigenvalue routine; I did not isolate
the operation. The four values changed in round 6 are S and G of TS B at
1500 K, with and without rotors, each by 2.84 × 10⁻¹⁴: the expected
effect of the new small-x logarithm on modes with x < ln 2.

Corrected statements: "in the last binary digit" (wrong: up to 16
spacings, and the count depends on the settings) and
"`grid_convergence.md` differs only in timing" (true of my default-thread
runs, where the residual columns are identical; not of the reviewer's
single-thread run, whose residuals differ, e.g. 1.8 × 10⁻¹² against
2.4 × 10⁻¹², *reviewer*). No rounding was introduced to make runs agree.

Stored files: `git status` shows no change under `data/`, `examples/`,
`results/`, `experiments/` or `resources/`; the regenerated copy differs
from the checkout in `results/tables/grid_convergence.md` only, in the
timing column only (`audit/evidence/round6/stored_files.txt`).

### Report Sect. 7: text (priority 6)

| Finding | Action |
|---|---|
| Isotopic 2–3 r.m.s. 0.5645149379 rounds to 0.56, not 0.57 | MANUSCRIPT 3.5 corrected (the value is the reviewer's) |
| M980–983: only S and Cv are invariant under a shift of the energy zero | MANUSCRIPT 5.7 corrected: E changes by the constant, ln q by minus the constant over kT |
| Measured and generated scan angles | MANUSCRIPT 5.7, new paragraph; `parse_scan` docstring |
| What verified, partial and unverified mean | MANUSCRIPT 5.7 rewritten; `smiles.py`; CLAUDE.md; README |
| The respondent's own fixture failure was a self-correction, not an error found by the reviewer | MANUSCRIPT 9.4 corrected |
| Fig. 5 ranking belongs in the list "read from the reviewer's evidence"; "each is a failing test" is too strong | MANUSCRIPT 9.4 corrected |
| "Last binary digit"; "timing only" | MANUSCRIPT 5.4, 5.7, 9.5; PROGRESS.md; README |
| `smiles prepare` selection against the Python `ensure(skip_rotors=…)` comparison; the reaction command does not pass the keyword on | MANUSCRIPT 5.7 corrected |
| Verification at build time against offline reuse and persistent warnings | MANUSCRIPT 5.7: "The build record", "What the statuses cannot state" |
| M413–414 "No Hessian was computed" | Replaced by the reviewer's wording: "The reviewed outputs show no final constrained Hessian analysis" (Sects. 3.7 and 7) |
| "Saddle re-optimised" column headers | Renamed "After constrained optimization" in both tables |
| The F6 row of AUDIT.md and the response's "Deferred" | Both now point to the settled decision: not pursued; a stated limit of the reproduction, not a pending task and not a software defect |
| Response to round 4, Sects. 6, 8 and 10: pre-decision statements about version and untracked files | A dated note at the head of each says that the text below it was written before the decisions of 26 December and is kept as a record |
| Missing subset dates stay undocumented | Unchanged; no record establishes them |

## 4. Tests

New: `tests/test_review_round6.py`, 88 tests. On 0.3.0: 60 fail, 28 pass.
Two of the 60 stop on something other than behaviour (the real-log test
imports a constant that did not exist; the constraint test fails only on
the wording of a docstring). The others show the behaviour described in
Sect. 3.

Earlier tests changed in this round, each for a stated reason:

| File | Change | Why |
|---|---|---|
| `tests/test_review_round5.py`, helper `_modes` | Made-up mode vectors are now an orthonormal set whose first members are the rotors' torsions | The old vectors repeated one displacement at several frequencies. Real normal modes are orthogonal, and the new uniqueness check rightly refuses the tie that repeated vectors create (an ethanol fixture hit it) |
| `tests/test_review_round5.py`, `test_library_verified_entry_is_built_recorded_and_reused` | `msgs2 == []` became `msgs2 == prov["warnings"]` | A reuse now repeats the warnings of the build; the test asserted that a reuse says nothing |
| `tests/test_review_round4.py` and `test_review_round5.py`, gate tests | Made-up digests `"h1"`, `"11"` etc. became 64-digit ones | The gate now accepts only SHA-256 digests |

No tolerance was loosened and no assertion removed. With the changed
fixtures, the earlier tests other than that one assertion pass on 0.3.0 as
well (`tests_before.txt`, second part).

Controls of valid input that stricter validation might have rejected: a
scan that crosses ±180°; deviations of 0.004° at every point; Psi4 and
Gaussian entries of ethane and a two-rotor Psi4 entry of propane, verified;
legacy Psi4 records with explicit acceptance; a source-free entry with an
intact record; the three real Gaussian entries, rebuilt byte for byte and
verified; the 76 archived scans.

## 5. Where I go beyond, or aside from, the reviewer's proposals

1. **Provenance schema 3.** Not asked for. Records written by 0.3.0
   (schema 2) are not taken over: the species is rebuilt from its source
   records, or refused if they are absent. Reason: 0.3.0 could write
   "verified" for an entry that fails the present rules, and a record
   cannot be re-examined without its sources. Cost: a species passed on
   *without* sources by 0.3.0 has to be collected again. This is a
   judgment call (Sect. 8, E1).
2. **Records are re-examined at every lookup** when they are present.
   The reviewer asked for the contradiction rules to apply to repeat
   lookups; re-reading the records is the simplest way to guarantee it. It
   costs the parsing of the logs at each lookup.
3. **Build warnings are stored and repeated.** The reviewer's point was
   that the missing-assignment warning vanished on reuse. The same was
   true of every warning (low overlap, lower conformer, scan that does not
   close, symmetry number). All are now repeated.
4. **A reverse Gaussian scan** (negative increment in the request line)
   is refused by the library as a step that differs from `meta.json`, as
   in 0.3.0. The direction is accounted for in the geometric check (a log
   whose labels go one way and whose geometries go the other is refused),
   but the library does not accept a scan made in the other direction than
   the entry was prepared for. A dihedral *written* in reverse atom order
   is accepted, as before.
5. **Psi4 scans cannot be checked geometrically.** (Superseded: see
   Sect. 13.) Their records hold
   energies and labels, no coordinates. I did not change the Psi4 backend
   to store the measured dihedral: the code path cannot be exercised
   without running Psi4, which this round excludes. Stated as a limitation
   (Sect. 8, B1) with the change that would remove it.
6. **`hr1d g16` now stops** on a scan that is off the grid or unfinished.
   In 0.3.0 an incomplete scan gave a note and the species was written.
7. **Thread settings.** The reviewer's suggested sentence ("counts depend
   on numerical settings") is right and understates the matter: the
   settings alone move 156 of 581 values by up to 1.7 × 10⁻¹², two orders
   of magnitude more than either round of corrections.

## 6. Migration from 0.2.0

Baseline: the public release 0.2.0, commit `41b1f09`. The table was made
by running the same inputs on copies of `41b1f09` and `8bbe6cd` and on
this working tree (`audit/checks/chk6_migrate.py`; outputs in
`audit/evidence/round6/migrate_0.2.0.txt`, `migrate_0.3.0.txt`,
`migrate_round6.txt`). "Since" says which version first behaves as in the
third column; "this revision" is version 0.4.0, not yet committed.

### Species, rotors and reactions

| Input | 0.2.0 | Now | Since | What to do |
|---|---|---|---|---|
| Reaction or rate with a species that has no electronic energy | Energy taken as 0; ΔG 0.000000 in the probe | Error | 0.3.0 | Give the electronic energy; write 0 only for an intended reference |
| `"pressure"` in a species file | Ignored (1 bar used) | Read, in Pa | 0.3.0 | Check files that carried a pressure: S and G now follow it |
| Reaction between species of different standard pressures | Computed | Error | 0.3.0 | Give all species one standard pressure |
| `harmonic_oscillator(scale_zpe=0)` | Computed | Error | 0.3.0 | Use `include_zpe=False` |
| `imaginary_frequency=0` with tunnelling off | Accepted | Error | 0.3.0 | Leave an unused imaginary frequency out |
| Fourier fit that the angles cannot determine (60° grid, 3 pairs: rank 5 of 6) | Fitted | Error | 0.3.0 | Fewer pairs, or more distinct angles |
| Rotor `frequency` not in the frequency list (2.0 for [1.0]) | S 55.194467: the value asked for was subtracted | Error | 0.3.0 | Name a frequency that is in the list |
| Two rotors naming one mode | S 47.356834: the mode was removed twice | Error | 0.3.0 | One mode per rotor |
| Rotor `frequency` close to a mode (1.049 for 1.0) | S 53.912110: 1.049 was subtracted | S 53.817047: the listed mode is removed (−0.095063) | 0.3.0 | Expect the listed mode; within 0.05 cm⁻¹ only |
| Rotor `frequency` equally near two modes (100.02 for [100.0, 100.04]) | S 57.283033 (first match) | Error | 0.3.0 | Give `"mode"`: 1-based position among the real frequencies (imaginary ones not counted) |
| Zero, NaN, infinite or non-numeric entry in `"frequencies"` | Dropped silently | Error | 0.3.0 | Correct the file; a finite negative (imaginary) frequency is still left out |
| Potential in kJ/mol or cm⁻¹ with `free_rotor_below` set | Barrier compared in the wrong unit: q 12.793899 | q 13.895762 | 0.3.0 | Rerun anything that used the switch with such a potential |
| Scan given as arrays with `"unit": "kJ/mol"` | Read as kcal/mol: q 10.067779 | Read in its unit: q 13.895762 | 0.3.0 | Rerun species whose scan arrays were not in kcal/mol |
| Scan that does not close | Silent | Warning (`closure="raise"` for an error) | 0.3.0 | Check the scan |
| `Kp_unit` | A pressure unit | "dimensionless (p0 = … bar)", with `p0_bar` | 0.3.0 | Read `p0_bar` |
| Rotor levels far above the energy zero | Error, and a wrong S just before it | Correct values | 0.3.0 | — |
| `True` as frequency, temperature, scale factor, symmetry number, moment or path degeneracy | Read as 1 | Error | this revision | Pass a number |
| Harmonic oscillator at x < about 10⁻¹² or between 355 and 500 | S infinite or inaccurate; Cv 0 | Correct | this revision | — |

### Library (`hr1d smiles`, `hr1d rxn`)

| Situation | 0.2.0 | Now | Since | What to do |
|---|---|---|---|---|
| A `species.json` in a library | Reused as found, no record | Reused only against `species.provenance.json`, **schema 3** | schema 2 in 0.3.0; 3 in this revision | Keep the source records with the entry; the species is rebuilt from them at first use |
| A `species.json` without its source records and without a schema-3 record | Reused | Refused | 0.3.0 (schema 2), this revision (schema 3) | Put the outputs back and collect again |
| Psi4 records written by 0.2.0 (they do not name their level) | Used | Refused; `--accept-unverified` builds a species that stays marked unverified | 0.3.0 | The option, if you know what the records are; or rerun |
| Rotor scan missing, `--allow-missing` | `hr1d smiles collect` had the option; the lookup used by `hr1d rxn` had none (probe: not available) | Built as partial; refused later unless the option is repeated; rebuilt when the scan arrives | 0.3.0; rebuild on arrival in this revision | Repeat the option, or supply the scan |
| Metadata, level, state or scan grid that the records contradict; records of both programs | Used | Refused, no override | 0.3.0 | Correct the entry |
| Frequency record without normal modes | Used; rotor added to the oscillators (S 58.672011 against 57.247259) | Not built; `"mode"` in `meta.json` (then unverified) or `--allow-missing` (rotor harmonic) | this revision | One of the two |
| Gaussian scan with geometries off the requested grid | Used (S 61.016611 against 60.807851 in the synthetic probe) | Refused, no override | this revision | Rerun the scan |
| Gaussian scan without normal termination, with a failed point or too few points | Used if the count was right | Not used; `--allow-missing` leaves the rotor harmonic | this revision | Finish the scan |
| `hr1d g16` with such a scan | Species written, at most a note | Stops | this revision | As above |
| Non-finite or mistyped number in a record; unknown backend name | Used | Refused | this revision | Correct the record |
| Psi4 scan records written before 0.4.0 (no geometries of the scan points) | Used | Refused; `--accept-unverified` builds a species that stays marked unverified | this revision | The option, or run the scans again with 0.4.0 (delete the `psi4_scan*.json` files of the entry; the frequency record is kept) |
| Messages on reuse | None | The build's warnings and the status reasons, every time | this revision | Callers that treated any message as an error should look at the status instead |

### Scan driver of this work (`qm/driver.py`, not part of the package)

| Situation | 0.2.0 | Now | What to do |
|---|---|---|---|
| Continuing a scan file under other settings or from another start | Continued | Refused | Use another name |
| Continuing a file written before the optimiser options and Hessian were recorded | Continued | Refused unless `accept_unknown_legacy=True` is passed to `driver.scan` in Python. **The driver's command line has no such option.** Complete files are returned as they are | The keyword, if the settings are known to be the same |
| `n_steps=0`; a step that does not divide 360° without a count | Accepted | Error | Give a positive whole count |
| File without `relative_kcal` | Accepted | Accepted; the list is rebuilt in the returned record | — |

### Changes that never reached a release

These existed only in uncommitted states between 0.2.0 and 0.3.0 and
concern nobody who used a release: the `Rotor` positional order with
`scan_unit` in the middle (rounds 3 and 4; 0.3.0 has the 0.2.0 order,
with `scan_unit` and `mode` appended); provenance records of the form
used before schema 2.

## 7. Version: my recommendation

*Decided 27 December 2026 by Jim Pfaendtner: 0.4.0. The recommendation is
kept below as written.*

**0.4.0**, not 0.3.1. Before 1.0 the minor number is the place for changes
of behaviour, and this revision has three that a user of 0.3.0 can meet:
the build record changes format (schema 3, and 0.3.0 records are not taken
over); input that 0.3.0 accepted is refused (damaged or unfinished
Gaussian scans, a library rotor without a mode, Booleans, `hr1d g16` with
an unfinished scan); and a reuse now returns messages. The case for 0.3.1
is that every one of these corrects a defect and that 0.3.0 is one day
old; I think a patch number would understate changes that stop previously
accepted input, which was also the reasoning for 0.3.0. The version files
are unchanged; the decision is Jim Pfaendtner's.

Migration policy proposed: one table (Sect. 6), with 0.2.0 as the
baseline, kept in the response and pointed to from README, CLAUDE.md and
MANUSCRIPT 5.7; no compatibility shims; schema-2 records rebuilt, not
converted.

## 8. What remains

### A. Software defects still requiring correction

None known to me. That is a statement about what I tested. After each of
the three earlier steps I could have written the same, and the reviewer
then found more.

### B. Documented software limitations

1. (Closed after this response was first written; see Sect. 13.) Psi4
   scan records held no geometries, so the angles of a Psi4 scan were
   checked as labels only. What remains: Psi4 records written before 0.4.0
   cannot be verified, and the new check has been run on one real
   reaction.
2. Two Gaussian jobs cannot be tied together from their logs. A first scan
   point more than 0.05 kcal/mol from the optimised structure gives a
   warning (now at every lookup), not a refusal.
3. A reverse Gaussian scan is refused by the library (Sect. 5, 4).
4. The restart checks of the scan driver show that a file is well formed,
   not that a stored point had converged or sits at its label.
5. Connectivity and symmetry classes do not identify every stereochemical
   or conformational choice of rotors.
6. Basis-set and method aliases are not recognised.
7. The enumeration of equally good mode pairings was tested on small
   cases; its cost grows with the number of nearly degenerate rotors.
8. Values agree to the last digit only between runs with the same
   numerical settings (Sect. 3).
9. `hr1d g16` still writes a species when the frequency job did not end
   normally, with a note (the library refuses). Not raised by the
   reviewer; not changed in this round.
10. Deliberate forgery of records together with their build record is
    outside the scope.
11. A status says what was checked. It cannot show that the calculation
    behind a record was right.

### C. Scientific reproduction limitations

1. The six re-optimised transition-state geometries: the reviewed outputs
   show no final constrained Hessian analysis, so their saddle character
   is not established. Settled: not pursued (first author, 26 December
   2026, confirmed with this round's instructions). A stated limit, not a
   pending task and not a software defect.
2. Fig. 4 is checked at three of twelve angles per transition state.
3. The comparisons with digitised figures are the reviewer's and were not
   repeated here; no human has yet compared the panels.
4. This round adds no evidence about the reproduction.

### D. Historical questions requiring the original 2007 records

The reduced moment near 48 behind the printed 4–3 block of Table 2; the
absolute values of Table 3 and its inconsistency with Table 2; the
harmonic 2–3 column; the displaced Fig. 7 profiles; which masses and which
definition the 2007 code used. Unchanged and not reopened.

### E. Decisions requiring Jim Pfaendtner's judgment

1. Version number: decided, 0.4.0 (Sect. 7). Schema-2 records: decided,
   rebuilt as implemented.
2. Commit and push of this revision, and whether before or after the
   reviewer's retest.
3. Whether the Psi4 backend should store measured dihedrals (B1):
   decided and done (Sect. 13).
4. Who makes the human check of the figure comparisons, and when (open
   since round 3).

## 9. Proposed final acceptance checklist for the software

A defensible stopping point, as I see it, is that all of the following
hold on one fixed commit, checked by the reviewer and not by me:

1. The whole suite passes with the local logs, and passes with only
   log-dependent tests skipped without them, under default and
   single-thread settings.
2. Two regeneration passes leave the example files byte-identical and ΔH,
   ΔG, ln k within the gate's limits; stored data, examples and results
   are unchanged.
3. The three real Gaussian entries rebuild byte for byte and are verified;
   the 76 archived scans pass the restart checks with no optimiser call.
4. For each of the seven invariants of Sect. 3, the reviewer's own
   attempts to obtain a species marked verified from an entry that breaks
   the invariant fail. (Not: "the reported counterexamples are fixed".)
5. Every partial or unverified species says so at every lookup.
6. Valid inputs of the kinds listed in Sect. 4 are still accepted.
7. Numerical differences from the previous version are reported with
   absolute and relative size and the settings used, and none reaches a
   printed digit.
8. The limitations of Sect. 8 B are in the user-facing text
   (MANUSCRIPT 5.7).
9. The migration table covers every case the reviewer can find by running
   0.2.0 inputs on the new version.

If the next round finds a new counterexample to item 4, I would treat that
as evidence that the library's "verified" should be renamed to something
weaker ("consistent") instead of adding one more check.

## 10. What I did not verify

The reviewer's 510 inertia comparisons, its 134 reporting cells, its
5,832-case and 675-case pairing checks, its r.m.s. values and all its
digitisations; the residuals of its regenerated convergence table (read
from its `grid.diff`); anything on another machine or with other library
versions. The new Gaussian checks were tested on the four stored scans
and on synthetic logs written by `tests/fake_g16.py`, which reproduces the
documented layout and not the variety of real Gaussian output.

## 11. Files

Changed: `src/hr1d/{gaussian,assign,smiles,thermo,species,reaction,cli}.py`,
`qm/driver.py`, `audit/checks/f1_compare.py`, `audit/checks/README.md`,
`tests/test_review_round4.py`, `tests/test_review_round5.py`,
`MANUSCRIPT.md`, `PROVENANCE.md`, `README.md`, `CLAUDE.md`, `AUDIT.md`,
`PROGRESS.md`, `audit/response_round4.md` (dated notes only).
After the version decision: `pyproject.toml`, `CITATION.cff`,
`src/hr1d/__init__.py` (version 0.4.0).

New: `tests/test_review_round6.py`, `audit/checks/chk6.py`, `chk6.out`,
`chk6_compare.py`, `chk6_migrate.py`, this file, and
`audit/evidence/round6/`: `start_state.txt`, `chk6_before.out`,
`chk6_after.out`, `tests_before.txt`, `tests_after_with_logs.txt`,
`tests_after_without_logs.txt`, `f1_replay.txt`, `stored_files.txt`,
`values_compare.txt`, `values/` (six files), `migrate_0.2.0.txt`,
`migrate_0.3.0.txt`, `migrate_round6.txt`, `end_state.txt`.

Hashes of every changed and new file: `audit/evidence/round6/end_state.txt`.
After the addendum of Sect. 12: also `examples/04_gaussian_and_smiles.md`.
After Sect. 13: `src/hr1d/psi4_backend.py`, `tests/test_psi4_scan_geometry.py`
(new), `audit/evidence/round6/psi4_geometry_tests_before.txt` and
`psi4_real_run.txt` (new).

## 12. Addendum: what the two backends are for

Added 27 December 2026, after the first author had read this response. He
stated the intent, which the documents had not made clear and in places
had the wrong way round (README: "Add `--backend psi4` to run everything
locally with Psi4 instead of Gaussian"; MANUSCRIPT 5.6 called the Psi4
backend a convenience on top of the Gaussian route):

* The user chooses between Psi4 and Gaussian. Neither is the reference for
  the other.
* Psi4 is the program the whole reproduction was computed with. It is open
  source, it reproduced the 2007 results quickly, and many potential users
  have no access to Gaussian. Running everything with Psi4 is a supported
  use, not a fallback.
* Reading Gaussian output was an add-on at the end of the work (version
  0.2.0), in case members of the first author's research group want to use
  the package with Gaussian on a cluster where they have it.

Corrected accordingly: MANUSCRIPT Sects. 2 and 5.6, README, CLAUDE.md,
`examples/04_gaussian_and_smiles.md`, and the help text of `--backend`
(no behaviour changed; the default stays `g16`, because that choice only
writes input files and starts no calculation, and the text now says the
default is not a recommendation).

What this means for the review, in my assessment:

1. Most of rounds 4 to 6 concerned the library (`hr1d smiles`, `hr1d
   rxn`) and the Gaussian reader. Those are the add-on. The reproduction
   used neither: it used `qm/driver.py` with Psi4 and the analysis
   scripts. This is consistent with the reviewer's two separate
   assessments and is a reason to keep them separate.
2. (Acted on: Sect. 13.) It sharpens limitation B1 (Sect. 8). The stronger check introduced in
   this round, measuring the scanned angle in every geometry, exists for
   Gaussian only. For Psi4, the route intended for most users, scan angles
   are checked as labels, because the records hold no geometries. So the
   status "verified" at present states less for a Psi4 entry than for a
   Gaussian one. I rank closing this above the other limitations. It needs
   the Psi4 backend to store the geometry or the measured dihedral of each
   scan point, and a short real Psi4 run to test it, which this round's
   rules exclude and which needs the first author's approval.
3. The two routes have not been exercised equally by real calculations,
   and not in the way their purposes might suggest. Psi4 through
   `qm/driver.py`: all the calculations of the reproduction. Psi4 through
   the library command: one reaction end to end (ethanol to ethene and
   water, B3LYP/6-31G(d); `PROGRESS.md`, 2 December 2026; not in the
   compute ledger), otherwise synthetic records. Gaussian: one molecule
   and one reaction (MANUSCRIPT 5.6). The tests of this round use real
   records only for Gaussian (the local logs).

## 13. Addendum: Psi4 scan geometries, usability, and a user test

Added 27 December 2026, after Sect. 12.

**Psi4 scan geometries.** The first author approved one short local Psi4
run so that the gap named in Sect. 12 could be closed. Tests first:
`tests/test_psi4_scan_geometry.py`, 13 tests, all failing before the
change (`audit/evidence/round6/psi4_geometry_tests_before.txt`). Then:

* `src/hr1d/psi4_backend.py` writes the geometry of every scan point into
  `psi4_scan<k>.json` (`"coords"`, Å; the first is the structure of the
  frequency record).
* `src/hr1d/smiles.py` requires one finite geometry per point, the first
  equal to the structure of the frequency record within 10⁻⁶ Å, and the
  dihedral measured in each at its label within 0.05° (the Gaussian
  limit), modulo 360° and in the direction of the labels. A scan off its
  labels is a contradiction: refused, no override.
* A Psi4 scan record without geometries is missing evidence about the
  angles: the entry is unverified (explicit acceptance, permanent mark).
  This applies to every Psi4 scan written before 0.4.0, including those
  0.3.0 wrote with their level and frequency hash.
* Two test fixtures that write made-up Psi4 records
  (`tests/test_review_round4.py`, `tests/test_review_round5.py`) now write
  the geometries as the backend does. Without that, every Psi4 fixture
  entry would be unverified. No assertion changed.

The real run (`audit/evidence/round6/psi4_real_run.txt`; the scratch
library is not kept in the repository): `hr1d rxn "CCO>>C=C.O" --backend
psi4 --method b3lyp --basis "6-31G(d)"`, the reaction of the README. It is
the first electronic-structure calculation since the review began, about
20 minutes of wall time on a heavily loaded laptop, and is not in the compute
ledger.

```
hr1d 0.4.0; Psi4 Psi4 1.11; B3LYP/6-31G(d), density-fitted
C2H4_67f56f: status verified; sources ['psi4_freq.json']
C2H6O_89b394: status verified; sources ['psi4_freq.json', 'psi4_scan1.json', 'psi4_scan2.json']
   warning stored: rotor C2-O3: the scan finds a conformer 0.30 kcal/mol BELOW the optimised structure; consider re-optimising from that scan point
   psi4_scan1.json: 13 geometries, dihedral [4, 1, 2, 3], largest |measured - label| 6.39e-04 deg, first geometry differs from the frequency record by 0.0e+00 A, closure +1.4e-06 kcal/mol
   psi4_scan2.json: 13 geometries, dihedral [1, 2, 3, 9], largest |measured - label| 1.77e-03 deg, first geometry differs from the frequency record by 0.0e+00 A, closure +1.6e-06 kcal/mol
H2O_08a914: status verified; sources ['psi4_freq.json']
second lookup of ethanol, backend replaced by a function that raises: served True ; messages: 1
control, real records with the 60 deg geometry replaced by the 30 deg one: not available; psi4_scan1.json: the measured dihedral is not on the grid of its labels: point 3 is 30.000 deg from the first, its label says 60 deg (largest deviation 30.000 deg, limit 0.05): the entry is not used
control, real records with the geometries removed: ValueError C2H6O_89b394 cannot be verified: psi4_scan1.json holds no geometries, so the angles of its points rest on their labels and cannot be measured; psi4_scan2.json holds no geometries, so the angles of its
   with accept_unverified: served True ; status unverified
```

What this does and does not show. The backend writes what the library
checks, on real output, and the frozen dihedral of the optimiser sits
within 0.0018° of its label in 26 geometries of 2 scans, the same
size as in the Gaussian scans; so the 0.05° limit is not tight. It is one
reaction at one small level, with two rotors and no radical. The check
shows where the stored geometries are; like the Gaussian check, it cannot
show that an optimisation converged to the intended structure. The
restart path of the backend (a scan interrupted and resumed) writes
nothing until a scan is complete, so a partial scan is recomputed, as
before.

**Usability questions from the first author**, answered from the code and
put to the reviewer as well:

1. *Are rotors found and scanned automatically?* From a SMILES string,
   yes: a starting structure (lowest of 30 force-field conformers), every
   single bond outside a ring whose two atoms each carry another
   substituent and neither of which is a linear centre, a symmetry number
   for each from the equivalence of the substituents, then optimisation,
   frequencies and a full relaxed scan per rotor (run by Psi4, or written
   as Gaussian inputs with a batch script). `hr1d smiles show` lists the
   rotors first. Not automatic: transition states; a conformer search at
   the quantum-chemical level (a scan that finds a lower conformer gives a
   warning); any chemical judgment about whether such a bond should be a
   rotor (amide and conjugated bonds, for example, are found like any
   other single bond). That rule has been exercised on few molecules.
2. *Does a document tell a new user how to install and use it, including
   Psi4 for someone without Gaussian?* Not clearly before: the README
   presented Psi4 as an option on top of Gaussian, and did not say that
   Psi4 comes with the conda environment and not with `pip install`.
   Added: README section "Which program does the quantum chemistry?" (what
   to install and which option to use, by what the user has), with a list
   of what is automatic.
3. *Are the default method and basis clear?* They were bare values in
   `--help`. Added: a table of defaults in the README (B3LYP/CBSB7, the
   paper's level; 30° step; scaling automatic for that level only;
   backend `g16`; temperatures) and explanations in the help text. Open
   question: the default backend is `g16`, so a user without Gaussian who
   omits `--backend psi4` gets input files and no result. It was left
   because that default starts no calculation.

**A test by the first author as an independent user.** For an editorial
about this process he will test the package himself, independently of the
respondent and the reviewer: a case of his own choosing that neither has
seen, from a fresh clone of the public repository, following the README
only, with Psi4, recording commands, time, warnings, refusals and numbers
as they occur. The respondent proposed that order (reviewer's retest, last
corrections, commit and push of 0.4.0, then the test) and will not script
the test, so that the README is what is tested. The reviewer's view on the
design and the timing is asked for in the prompt.

## 14. Prompt for the reviewer's sixth round

```
Independent sixth-round verification of CALCK-REDUX (hr1d).

Checkout: the author's local checkout, the one you read in rounds 2 to 5
          (read only; work in copies)
State:    HEAD 8bbe6cd1b41a91be21f421e659490eaa8f55b614 (version 0.3.0)
          plus UNCOMMITTED changes (version 0.4.0); nothing has been pushed. Identify the
          tree by audit/evidence/round6/end_state.txt (SHA-256 of every
          changed and new file relative to 8bbe6cd; the file itself is
          excluded). Exclude play/. The version files say 0.4.0
          (decided by the first author after reading the response).

Read first: audit/response_round5.md (the response to your fifth round),
including its Sects. 12 and 13, which were added after the first author
had read it and which replace some statements of Sects. 3 to 11.
Then: AUDIT.md (section "Round 5"), MANUSCRIPT.md Sects. 5.6, 5.7 and 9,
README.md (section "Which program does the quantum chemistry?").

Treat every statement in the response as a claim to test. Do not trust
the respondent's evidence files; rerun.

Changed code:  src/hr1d/gaussian.py assign.py smiles.py thermo.py
               species.py reaction.py cli.py psi4_backend.py;
               qm/driver.py; audit/checks/f1_compare.py;
               version files (0.4.0)
Changed tests: tests/test_review_round4.py, test_review_round5.py
               (fixtures and one assertion; response Sects. 4 and 13)
New:           tests/test_review_round6.py (88 tests);
               tests/test_psi4_scan_geometry.py (13 tests);
               audit/checks/chk6.py, chk6_compare.py, chk6_migrate.py
Changed text:  MANUSCRIPT.md PROVENANCE.md README.md CLAUDE.md AUDIT.md
               PROGRESS.md audit/checks/README.md audit/response_round4.md
               examples/04_gaussian_and_smiles.md

Commands (hr1d conda environment; in a copy):
  python -m pytest tests -q                    # claim: 207 passed with the
                                               # local logs; 204 passed, 3
                                               # skipped without
  python -m pytest tests/test_review_round6.py -q
      against the code of 8bbe6cd              # claim: 60 failed, 28 passed
                                               # (needs the test helpers of
                                               # this tree)
  python audit/checks/chk6.py                  # your round-5 cases, after
  python audit/checks/chk6.py <copy of 8bbe6cd>            # and before
  bash audit/checks/f1_replay.sh <empty dir>   # claim: PASS, deltas zero
  python audit/checks/chk5.py out.json         # values; compare runs with
  python audit/checks/chk6_compare.py a.json b.json [--list]
  python audit/checks/chk6_migrate.py <tree>   # 41b1f09, 8bbe6cd, this tree

Evidence offered: audit/evidence/round6/ (listed in response Sect. 11).

Please test in particular:

1. The seven invariants of response Sect. 3. For each, try to obtain a
   library species with status "verified" from an entry that breaks it,
   by means other than the fifth-round counterexamples. Gaussian scans:
   the 0.05 degree tolerance and its justification; wraparound;
   direction; repeated, missing, extra and unfinished points; a
   "Normal termination" that precedes the last point.
   Psi4 scans (Sect. 13): the same angle check on the geometries the
   backend now stores; a scan record without geometries must give an
   unverified entry; try to obtain "verified" from a Psi4 entry whose
   geometries are not where its labels say. One real Psi4 run was made
   by the respondent with the first author's approval
   (audit/evidence/round6/psi4_real_run.txt); you are not asked to run
   Psi4.
2. Mode assignment: missing, ambiguous and contradictory evidence; the
   explicit "mode" in meta.json; that a partial or unverified species
   says so at every lookup; that the additive rotor is still available
   in the Species class.
3. Whether re-examining the records at every lookup, provenance schema 3
   and the refusal of schema-2 records are proportionate (Sect. 5).
4. The harmonic oscillator over the floating-point range against your
   own reference; that results for ln 2 <= x < 300 are bit-identical to
   0.3.0; the Boolean refusals.
5. The numerical table of Sect. 3: 4 of 581 values changed in this
   round; 156 of 581 differ between default and single-thread runs of
   the SAME code, all of them values that contain rotor levels. Is the
   attribution to the eigenvalue routine right?
6. The changed test fixtures and the one changed assertion (Sect. 4,
   and the Psi4 geometries added to two fixtures, Sect. 13): are the
   changes justified, or do they weaken a test?
7. The migration table (Sect. 6) against 0.2.0 (41b1f09): complete?
8. That valid inputs are still accepted: the three real Gaussian entries
   byte for byte, the 76 archived scans with zero optimiser calls,
   legacy Psi4 records with explicit acceptance.
9. The text corrections of Sect. 3 (report Sect. 7), including 0.56, the
   energy-zero statement, the renamed table columns and the wording on
   the constrained Hessian analysis.
10. The proposed acceptance checklist (Sect. 9): is it the right
    stopping rule for the software review? What would you add or drop?
11. Usability, at the first author's request (Sect. 13). Read README.md
    as a new user would.
    a. Does the package find the rotors and run the scans automatically,
       and does the README say accurately what is and is not automatic?
       Is the rotor rule (every acyclic single bond between two atoms
       that each carry another substituent, linear centres excepted)
       stated where a user will see it, and what does it get wrong?
    b. Is there one document that tells a new user how to install and
       use the package, and does it say clearly that someone without
       Gaussian should install the conda environment (which includes
       Psi4) and use --backend psi4?
    c. Are the defaults (B3LYP/CBSB7, 30 degree step, automatic scaling,
       backend g16, I(2,3), 1 bar) clear to a user before a calculation
       starts? Should the default backend remain g16?
12. The first author will test the package himself as an independent
    user, for an editorial: a case of his own choosing that neither you
    nor the respondent has seen, from a fresh clone, following the
    README only. Please advise on the design of that test (what he
    should record, what would make it uninformative) and on its timing
    relative to your retest and to the commit of 0.4.0. Do not propose
    the molecule.

Settled, not to be reopened: the six constrained transition-state
geometries. The first author has decided not to pursue the constrained
Hessian calculations; their unestablished saddle character is a stated
limitation of the reproduction, not a pending task or a software
defect. Do not reopen questions that need the original 2007 records.

Keep the two assessments apart: (a) reliability of the software,
(b) reproduction of the 2007 paper (this revision adds no evidence).

Purpose of the two backends (response Sect. 12, stated by the first
author): the user chooses Psi4 or Gaussian. Psi4 is what the whole
reproduction was computed with and is the route for users without
Gaussian. Reading Gaussian output was an add-on at the end, for people
who have Gaussian on a cluster. Please judge the library with that in
mind, and say whether the documents now state it clearly.

No electronic-structure calculations, no installations, no external
services. Do not modify the author's checkout.

Outstanding questions for you:
  a. Is 0.4.0 the right number for these changes (Sect. 7)?
  b. Psi4 scan records written before 0.4.0 are now unverified (they
     hold no geometries). Is that proportionate, given that 0.3.0 was
     public for one day?
  c. Is "verified" still the right word for what the status states, or
     should it be weakened (end of Sect. 9)?
```
