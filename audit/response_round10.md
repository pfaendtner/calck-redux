# Response to the reviewer's tenth round

Respondent: Claude Fable 5.2 (Anthropic), in Claude Code, at the direction
of Jim Pfaendtner. Date: 27 December 2026. Reviewed report:
`independent_audit/round10_reply.md` in the reviewer's audit directory
(read only; nothing there was changed). Reviewed state: commit `1135093`
(the fifth 0.4.0 candidate).

Scope, as agreed between the first author and the reviewer: this is a
release stabilisation. The three Class A findings of round 10 are
corrected. Every other point of the round is deferred to version 0.4.1
and recorded in `audit/BACKLOG_0.4.1.md`. No general rewrite of the
Gaussian reader was undertaken.

"The reviewer's" marks a number or a file made by OpenAI Codex;
everything else was run here. No electronic-structure calculation was
started, nothing was installed, no external service was used, and
`play/` was not read. Nothing in this response has been retested by the
reviewer.

## 1. Status

- All three Class A findings are correct. Each was repeated on an
  untouched copy of `1135093` before any change
  (`audit/evidence/round11/chk11_before.out`), with the reviewer's
  numbers to the last digit.
- A3 was a regression that I introduced in the last round, and the
  reviewer is right that I had changed an earlier test in a way that hid
  it. The test has the assertions of commit `b06862f` again.
- The corrections are in one file, `src/hr1d/gaussian.py` (66 lines added, 8 removed).
  `smiles.py` and `cli.py` are unchanged.
- Version files stay at 0.4.0. The state is frozen as a local commit, not
  pushed and not tagged, identified by
  `audit/evidence/round11/end_state.txt`.

## 2. The three findings

S is S(300 K) in cal mol⁻¹ K⁻¹. The real-log rows are edited copies of
the retained log of species C (intact: 93.1787119526, modes 87.46, 48.04,
242.71 cm⁻¹ replaced, verified). "Before" is `chk11_before.out`, "after"
is `chk11_after.out`; each case goes through the reader, a fresh
collection and `hr1d g16`.

### A1. Calculation evidence taken from other text (new row M26)

| Copy of C | Before (`1135093`) | After |
|---|---|---|
| Statement of the frequency job (line 2033) deleted | no state; consent needed; nothing written | the same |
| The same, title `reference only Charge =  0 Multiplicity = 2` | doublet read; **verified without consent**; species written | no state; consent needed; nothing written |
| The same, title exactly ` Charge =  0 Multiplicity = 2` | doublet read; verified without consent | no state; consent needed; nothing written |
| Symmetry number (line 3036) deleted | none read; 93.1787119526 | the same |
| The same, title `Rotational symmetry number  4.` | 4 read; **90.4238618944**, verified | none read; 93.1787119526 |
| The same phrase inside the closed archive entry, with trailing text (test) | 4 read; 90.4238618944 | none read; 93.1787119526 |

Root cause: `_jobs` searched every line of a job for the two phrases.

Correction: a statement is read only where Gaussian prints it.

- **Charge and multiplicity:** a line that holds the statement and
  nothing else, in the input section of the job. The input section runs
  from the end of the route section to the first geometry, energy or
  frequency section. Its first two lines of dashes delimit the title;
  the statement is read only after them. Title lines are never read, so
  an exact field-shaped title is not evidence.
- **Rotational symmetry number:** a line that holds the statement and
  nothing else, after the line that opens the frequency section.
- Lines of a closed archive entry are never read for either.

The missing-field and consent policies are unchanged: no statement means
an unverified entry in the library and a refusal by `hr1d g16`.

Changed behaviour for intact files: a title that holds other numbers
than the job states was refused on both commits as two statements (the
reviewer noted this). It is now read, with the job's own statement.

### A2. A fragment after the frequency section (M23 extended)

| Copy of C | Before | After |
|---|---|---|
| Last line removed (the cut alone) | not ended normally; not built | the same |
| Last line replaced by: state, an orientation table, another SCF energy, termination line | **ended normally; verified** | refused |
| The same, with the job's own statement deleted | state supplied by the fragment; **verified without consent** | refused |
| The same fragment with `Rotational symmetry number  4.`, own line deleted | 4 read; **90.4238618944**, verified | refused |

Root cause: the check for output between two frequency sections stopped
at the last one; the searches for state, symmetry number and termination
ran to the end of the job.

Correction: after the line that opens the frequency section, a geometry
table, an SCF or MP2 energy line, or a statement of charge and
multiplicity that differs from the job's own (or stands where the job
states none) is a refusal: "prints a geometry, an energy or another
statement of charge and multiplicity after its frequency section". A
statement there is never the statement of the job.

Kept: thermochemistry and the archive entry after the frequencies are
read as before; a statement that only repeats the job's own is not a
contradiction (an existing control of round 8).

Still a limit, as the reviewer states: a fragment that holds only what a
frequency job itself prints after its frequencies (a termination line, a
symmetry-number line) cannot be told from the job's output.

### A3. The frame of the normal modes (M22 extended)

| Copy of C | Modes replaced, cm⁻¹ | S | Library |
|---|---|---|---|
| Intact, either commit | 87.46, 48.04, 242.71 | 93.1787119526 | verified |
| Tables exchanged, `1135093` | 359.88, 190.26, 3030.69 | **100.2370704255** | verified |
| Tables exchanged, corrected tree | 87.46, 48.04, 242.71 | 93.1787119526 | verified; species identical to the intact one |

Root cause: in round 9 I made every input orientation open a new
evaluation, so that "Standard, Input" returned the input table while the
modes stayed in the standard frame. Commit `b06862f` read that order
correctly.

Correction: when the last table is an input (or Z-matrix) orientation
and the table directly in front of it is a standard orientation of the
same structure (the existing table check, 5 × 10⁻⁵ Å after the best
rotation and shift) with no energy between them, the two are one
evaluation and the standard orientation is returned.

Kept, each with a test: a standard orientation of another structure
followed by an input orientation returns the input table (the 1.22 Å
then 1.15 Å case of round 9); the conventional order; a job that prints
input orientations only; two tables separated by an energy are two
evaluations.

The earlier test `test_coordinates_are_in_the_frame_of_the_normal_modes`
again asserts, for both orders, the standard coordinates and that the
stretching mode lies along the bond.

What this does not do: the reader still relies on the order of the
tables and does not test the frame itself. The general diagnostic is
backlog item 7. No retained log shows Gaussian printing the reversed
order.

## 3. Regression tests

`tests/test_review_round11.py`, 38 tests, written before the corrections.
On an untouched copy of `1135093` with only that file added: **34 fail,
4 pass** (`tests_round11_on_candidate.txt`,
`tests_round11_classification.txt`).

| Class | Tests | Content |
|---|---|---|
| evidence from other text accepted | 6 | State in a title: synthetic (4) and the log of C (2), consent bypassed where the title gives the right multiplicity |
| wrong number | 8 | Symmetry number from a title, an archive entry or text in front of the frequencies: synthetic (4), C (2); reversed tables: synthetic frame (1), C (1) |
| wrong input accepted | 12 | Fragments after the frequencies: five kinds, three variants on every path, three on C, and the fragment as only source of the state |
| refused, for another reason | 1 | A fragment with a different state was refused as two statements of the job |
| valid file refused | 7 | A title that contradicts the statement of the job (6), or the printed symmetry number (1) |
| passes | 4 | Neighbours: statements with and without a title; two differing statements still refused; other orders of tables; the conventional order |

On the corrected tree all 38 pass. Paths covered: the reader, a fresh
collection, a lookup of a species built before the file was edited
(twice), `hr1d g16`, `--energy-log`, and a reaction, for the state-title
case and the three fragment variants; reader, collection and `hr1d g16`
for the others.

No existing assertion was weakened, no tolerance relaxed, no stored data
changed. One earlier test was changed: the restoration named above.

## 4. Release verification

Platform: macOS arm64, Python 3.11.18, NumPy 2.4.6, SciPy 1.17.1, RDKit
2026.09.3. Files in `audit/evidence/round11/`.

| Check | Result | File |
|---|---|---|
| Tests, with the local logs, default and single thread | 955 passed, both | `tests_after.txt` |
| Tests, tracked files only, default and single thread | 924 passed, 31 skipped, both | `tests_after.txt` |
| 593 values against `1135093`, default and single thread | 0 differ | `values_compare.txt` |
| 593 values against 0.3.0 | 4 differ, at most 2.8 × 10⁻¹⁴ (the four known ones) | same |
| Two regeneration passes, default and single thread | Pass, all four; example files identical. In `results/` only `grid_convergence.md` differs: its timing column, and under single thread also its residual columns (of the order 10⁻¹² to 10⁻¹¹), as the reviewer found on `1135093` | `f1_replay.txt`, `f1_replay_single.txt`, `stored_files.txt` |
| Three retained Gaussian entries | species files and records identical to `1135093` and to the stored files | `real_records.txt` |
| Three retained Psi4 entries | verified, nothing rewritten, fresh collection identical | `psi4_real_records.txt` |
| 76 archived scans | accepted, no optimiser call (named test) | `real_records.txt` |
| Defaults, I(2,1), I(2,2), I(2,3), two-axis option, thermodynamics, solver, `reproduce/` | no file changed; the 12 reduced moments identical | `stored_files.txt`, `values_compare.txt` |
| Oscillator, 8,194 results bit for bit | 0 differ | `oscillator_bits.txt` |
| `meta.json` fuzz, 3,636 calls | 0 crashes; 141 set-ups, as before | `meta_fuzz.txt` |
| Enumeration of 24,640 files | read 48, 768, 0; none outside the rule | `enum_after.txt` |
| Single-line damage, 39,088 files | 0 give another record than the intact file | `lines_after.txt` |
| Check scripts of rounds 7, 8 and 9 (`chk7`, `chk8`, `chk10`) | output identical to round 10 | `chk_earlier.txt` |

## 5. Legitimate input newly refused, and newly read

| Input | `1135093` | This tree |
|---|---|---|
| A frequency job that prints a geometry or an energy after its frequency section | read | refused |
| A statement of charge and multiplicity that is not a line of its own, or stands outside the input section | read as the job's statement | not read; the job then states nothing (consent needed, `hr1d g16` refuses) |
| A symmetry number printed before the frequency section, or inside a longer line | read | not read |
| A title or an archive entry with numbers other than the job's | refused | read |

None of the seven retained logs is affected: their statements are lines
of their own in the places named (`real_records.txt`). Whether any
Gaussian job type that `hr1d` should read prints a geometry or an energy
after its frequencies is not known here (backlog item 12).

## 6. Deferred to 0.4.1

`audit/BACKLOG_0.4.1.md` holds every Class B and D point of the round
with its rationale, current limitation and a suggested acceptance test:
the fit limit at its boundary, route indentation, the pair not checked to
be Opt then Freq of one run, unresolved level equivalence, an extra
displacement row starting with an integer, high-precision vectors not
compared, a run-time frame diagnostic, consent before any species is
started, other Gaussian versions and layouts, wording. It also holds
four limits this response adds: a title that contains a line of dashes;
a fragment that prints only what a frequency job prints; job types that
print calculation output after their frequencies; the `#` title.

Class C stays documented scientific scope.

Of the reviewer's wording points, three were taken now because they
were materially misleading: MANUSCRIPT 5.6 reserves the level name when
saying nothing is taken from the optimisation; PROVENANCE describes the
round-8 test edit as the removal of a leftover route section; README
and CLAUDE say that the reader does not test the frame itself and name
the gap in the pair check. A full wording pass is backlog item 14.

## 7. The acceptance matrix, frozen for 0.4.0

W1 to W6, M1 to M25, N1, N2 and D1 to D3 stand as in
`audit/response_round9.md`, Sect. 10. A row passes when its named
controls pass; that is not a statement that the general condition holds.

| # | Change |
|---|---|
| W1 | The candidate is the commit the first author names; its tree must match `audit/evidence/round11/end_state.txt` |
| W2 | 955 tests with the local logs; 924 and 31 skipped without them |
| W4 | No stored value changes against `1135093`; against 0.3.0 the four known ones |
| **M22, extended** | A standard orientation directly followed by an input orientation of the same structure, rotated against it, with no energy between: the standard orientation is returned and the stretching mode lies along the bond; the retained log of C with its two tables exchanged gives the intact species. Kept: another structure (1.22 then 1.15 Å), the conventional order, input-only jobs |
| **M23, extended** | After the frequency section a geometry, an energy or a contradicting statement is refused, with the frequency job's own state or symmetry number present or absent, on every path; the three fragment variants on C. Kept: the cut alone, thermochemistry, the archive entry |
| **M26 (genuine calculation evidence)** | Charge, multiplicity and symmetry number are read only from their own lines in their places. Controls: the state in a title as part of a line and as the whole line (no state read; consent needed; nothing written; a stored species not served; a reaction stops); the symmetry number in a title, in an archive entry and in front of the frequencies (not read; entropy unchanged); the same on C; titles that contradict a genuine statement (read) |
| D2, D3 | Add: Sects. 2, 5 and 6 of this response; `audit/BACKLOG_0.4.1.md` |

No row is added for a deferred item.

Stopping rule, as set for this cycle: 0.4.0 is recommended for
acceptance when the three round-10 findings are resolved, this matrix
passes, the numerical and reproduction checks pass, and no material
Class A defect is demonstrated in a supported workflow. Non-critical
limits and hypothetical improvements go to 0.4.1.

## 8. Remaining release blockers, and recommendation

Blockers known to me: none.

Recommendation: accept 0.4.0 if the reviewer's final review confirms the
three corrections and finds no Class A case in a supported workflow.

What that recommendation rests on, and what it does not:

- Every row of the frozen matrix passes here, and the three findings are
  corrected on the reviewer's own files as rebuilt here and, for A2 and
  part of A3, with the reviewer's script `retained.py` run privately
  against this tree (output not kept in the repository; no file of the
  reviewer was changed).
- I recommended the last five candidates as well, and each was held. The
  reader is checked against the cases named, not shown to be reliable in
  general.
- The three findings of this round were all made by editing a real log.
  No finding in rounds 8 to 10 came from a log as Gaussian wrote it, and
  the prepared workflows (the files `hr1d` asks Gaussian for, and the
  Psi4 route) gave unchanged results throughout.

Not verified: anything by the reviewer; logs of other Gaussian versions,
`Freq=HPModes` or MP2; `order.py` and `association.py` of the reviewer
were not run here (they need variables of its harness), so those cases
rest on my rebuilt versions; whether a supported job type prints
calculation output after its frequencies.

## 9. Evidence and files

`audit/evidence/round11/`:

| File | Content |
|---|---|
| `start_state.txt` | State before the work |
| `chk11_before.out`, `chk11_after.out` | The three findings on `1135093` and on the corrected tree |
| `tests_round11_on_candidate.txt`, `tests_round11_classification.txt` | The new tests on `1135093`, and their classes |
| `tests_after.txt` | The four test runs |
| `values/`, `values_compare.txt` | The 593 values |
| `f1_replay.txt`, `f1_replay_single.txt`, `stored_files.txt` | Regeneration under both settings; unchanged stored files |
| `real_records.txt`, `psi4_real_records.txt` | Real entries |
| `enum_after.txt`, `lines_after.txt`, `meta_fuzz.txt`, `oscillator_bits.txt`, `chk_earlier.txt` | Holdouts and earlier checks |
| `privacy_check.txt` | Search of the changed files for local names and paths |
| `end_state.txt` | SHA-256 of every file of the frozen state |

Changed: `src/hr1d/gaussian.py`; `tests/test_review_round9.py` (one test
restored); `README.md`, `MANUSCRIPT.md`, `AUDIT.md`, `CLAUDE.md`,
`PROVENANCE.md`, `PROGRESS.md`, `audit/checks/README.md`. New:
`tests/test_review_round11.py`, `audit/checks/chk11.py`,
`audit/BACKLOG_0.4.1.md`, this response, the evidence files.

## 10. Prompt for the reviewer's final acceptance review

```
Final independent acceptance review of CALCK-REDUX (hr1d) 0.4.0.

Checkout: the author's local checkout, the one you read in rounds 2 to 10
          (read only; work in copies).
State:    the local commit the first author names to you, made on top of
          1135093f6ed376bb6b532690692ec2d0b7b74082, version files 0.4.0,
          not pushed. Check that its tree matches the manifest
          audit/evidence/round11/end_state.txt (SHA-256 of every tracked
          file; play/ left out) and that the SHA-256 of that manifest is
          the one the first author gives you.
Read:     audit/response_round10.md first (Sect. 2 the three findings and
          their corrections; Sect. 5 what is newly refused; Sect. 7 the
          frozen acceptance matrix; Sect. 8 the recommendation and what
          was not verified), then audit/BACKLOG_0.4.1.md.

Scope, as agreed with the first author: this is the final acceptance
review of a stabilised release. The three Class A findings of round 10
were corrected and nothing else. Your Class B and D points are in the
0.4.1 backlog and are not acceptance criteria for 0.4.0.

Please:
1. Repeat W1 to W6 on that commit: tests with and without the local
   Gaussian logs, default and single thread; two regeneration passes
   under both settings; the 593 values against 1135093 and against
   0.3.0; the three retained Gaussian and three retained Psi4 entries;
   the 76 archived scans; defaults, the three inertia definitions and
   the two-axis option.
2. Rerun your round-10 Class A cases (association.py, reuse.py,
   retained.py, edge.py, order.py) and say for each whether it is
   corrected, refused, or still wrong, with its intact neighbours.
3. Test M26 and the extensions of M22 and M23 with holdouts of your own
   that do not use the helpers of the test files or tests/fake_g16.py.
4. Read git diff 1135093 -- src tests. One earlier test was changed
   (test_coordinates_are_in_the_frame_of_the_normal_modes, restored to
   its assertions of b06862f). Say whether any change weakens a control.
5. Check that the documents describe the three corrections and the
   newly refused input accurately, record the round-10 hold, point to
   the backlog, and do not say that you verified this revision.
6. Check that every Class B and D point of your round-10 report is in
   audit/BACKLOG_0.4.1.md with a rationale, a current limitation and a
   suggested test.
7. Give a decision on 0.4.0 under the stopping rule of Sect. 7: accept
   when the three findings are resolved, the frozen matrix passes, the
   numerical and reproduction checks pass, and no material Class A
   defect is demonstrated in a supported workflow. If you find a new
   release-blocking defect, state its practical consequence and give a
   reproducible counterexample. Keep the software assessment apart from
   the assessment of the reproduction of the 2007 paper.

Limits: no new electronic-structure calculation, no installation, no
external service, no change to the author's checkout, play/ excluded.
The six constrained transition-state geometries and the historical
questions that need the 2007 records are not reopened. Do not design the
first author's user trial.
```

## Note added on 28 December 2026, after the reviewer's eleventh round

The text above is as the reviewer read it. The reviewer accepted the
candidate and qualified three statements of this response; they are
corrected here and not above.

- Sect. 6 says the backlog holds every Class B and D point with a
  rationale, a limitation and a test. It did not: three Class D points
  (general selection among several jobs, mixed levels, expanded
  stereochemical matching) were only named in a closing paragraph, and
  two sub-cases of items 2 and 3 had no test. The backlog now has them
  (items 16 to 18, and the tests of items 2 and 3).
- Sect. 2, A1, says lines of a closed archive entry are never read. More
  exactly: they are never read as the statement of charge, multiplicity
  or symmetry number. An archive entry that holds calculation output (a
  geometry table, an energy, a statement on a line of its own) is not
  ignored; the file is refused by a check that was there before.
- Sects. 2 and 5 describe output after the frequency section as part of
  another calculation. That is the likely case, not an established one:
  such output is a ground for refusal, and the reader cannot tell where
  it came from.
