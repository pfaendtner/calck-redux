# Response to the sixth round of the independent review

Respondent: Claude Fable 5.2 (Anthropic), in Claude Code, at the direction
of Jim Pfaendtner. 27 December 2026.

Answered here: the reviewer's sixth-round report
(`independent_audit/round6_reply.md` in the reviewer's audit directory,
which is not part of this repository), made on the uncommitted 0.4.0
candidate on HEAD `8bbe6cd1b41a91be21f421e659490eaa8f55b614`
(`audit/evidence/round6/end_state.txt`).

> **Corrections added on 27 December 2026, after the reviewer's seventh
> round** (`audit/response_round7.md`, Sects. 7 and 8). The text below is
> left as it was sent; these statements in it are wrong or too wide.
> (1) Sects. 2 and 7 say the reviewer found "at least five more"
> non-behavioural failures than I had named. Its finding was at least five
> in total against the two I had claimed, a shortfall of at least three.
> (2) Sect. 8, the row "`include_zpe=False`, ln q": version 0.2.0 has no
> `lnq` attribute (`audit/evidence/round8/migrate8_0.2.0.txt`); the
> comparison with a logarithm of a rounded q applies to 0.3.0 and the
> first candidate, not to 0.2.0. (3) Sect. 8, the row "Step 360/7 with
> Gaussian": 0.2.0 read such a scan; 0.3.0 refused it in the library
> because of the step; the first candidate refused it because of the
> closure; the second candidate reads it. The refusal arose after 0.2.0
> and is not a property of the baseline (`migrate8_*.txt`). (4) Sect. 8
> does not keep apart Psi4 records of 0.2.0, which hold neither the level
> nor the scan geometries, and those of 0.3.0, which hold the level and
> not the geometries. (5) Sects. 5, 10 and 11 state without qualification
> that Gaussian energies of other methods are refused, that values are
> checked for their type, that warnings are repeated at a lookup and that
> a lookup agrees with a fresh build. Each held for the named cases and
> failed for others found in the seventh round. (6) The acceptance list of
> Sect. 11 passed in full on commit `16a6443` and the candidate was held
> for three cases outside it.

Two assessments are kept apart throughout, as before. **(a) Software
reliability** is what this response is about. **(b) The reproduction of
the 2007 paper** is unchanged: a substantial partial reproduction. Nothing
in this round adds evidence about the 2007 calculations, the decision on
the six constrained transition-state geometries is settled and is not
reopened, and no question that needs the 2007 records is taken up.

## 1. Status

- Starting point: the candidate as the reviewer examined it. The working
  tree at the start equalled the round-6 end manifest
  (`audit/evidence/round7/start_state.txt`, 582 file hashes; `play/` left
  out). A copy of that tree, with the local Gaussian logs, was preserved
  outside the repository and is "the candidate" below.
- Nothing is committed or pushed. No package was installed, no external
  service used, no electronic-structure calculation started. The version
  is still 0.4.0. The end state is `audit/evidence/round7/end_state.txt`.
- Every finding I tested was reproduced on the candidate before any code
  was changed. I disagree with none of the three high-priority findings.
  Where I implemented less than, or something other than, what was
  proposed, Sect. 5 says so.
- 99 new tests, written first. On the candidate 70 fail and 29 pass; on
  the corrected tree all pass. With the earlier tests: 306 pass with the
  local logs, 302 pass and 4 are skipped without them, the same under
  default and single-thread settings. No earlier test, fixture or
  assertion was changed.
- None of the 593 stored example values (581 thermodynamic and reaction
  values, 12 reduced moments) differs between the candidate and the
  corrected tree, under either thread setting.
- The reviewer has not seen these corrections. Nothing here is verified
  by the reviewer until its next round is complete.

## 2. Tests first, and what their failures show

`tests/test_review_round7.py` was written before the corrections and run
against the candidate (`audit/evidence/round7/tests_round7_on_candidate.txt`,
one line per failure and my classification of each).

| | Count |
|---|---:|
| Tests | 99 |
| Fail on the candidate | 70 |
| of which show behaviour: input accepted that should be refused, a wrong or non-finite number, a calculation that would have started, or valid input refused | 57 |
| of which do not show behaviour | 13 |
| Pass on the candidate (positive controls, and cases it already handled) | 29 |

The 13 that do not show behaviour: three fail with an ImportError because
`assign.choose_modes` did not exist; two because a message or feature did
not exist (the status wording; the plan lines of `hr1d rxn`); three
because the candidate refused, but with another message (a step of NaN; a
symmetry number of NaN; the undefined dihedral in the library path, which
the candidate refused for the wrong stated reason after reading the angle
as 0); three because the candidate crashed instead of refusing (a step of
zero, a step given as text, a moment given as text); one because cached
and fresh messages said the same in different words (the partial case of
the equivalence test); one because the message of an interrupted Psi4 run
did not name the command that resumes it (the candidate started nothing
there either).

Two of my own first controls passed on the candidate for the wrong reason
and were changed before any code was touched. The first version of the
masked-duplicate control had exactly equal overlaps, so that which of the
two failure modes appeared depended on rounding; it now tilts the overlaps
by a fifth of the tolerance so that the outcome does not depend on a tie
in floating point. The first Boolean-coordinate control only moved an
atom; it was replaced by one that shows the geometry is changed by reading
`True` as 1.0, and by text-valued variants.

In its sixth round the reviewer found my count of non-behavioural
failures for the previous step too low (at least five more than I had
named: test lines 195, 382, 482, the constraint docstring, and 670). I
accept that; the counts above were made by reading every failure line,
not by sampling, and the list is in the evidence file so that it can be
checked.

## 3. The findings, one by one

"Before" is the candidate, "after" the corrected tree; both columns are
from `audit/checks/chk7.py`, run on each
(`audit/evidence/round7/chk7_before.out`, `chk7_after.out`). Numbers
marked *real* come from the local Gaussian 16 logs of structure C; all
others are from synthetic records and are not results. Entropies in
cal mol⁻¹ K⁻¹.

### 3.1 Gaussian scan integrity (high priority; report Sect. 3, claim 2)

| Case | Before | After |
|---|---|---|
| *Real* scan 1 of C, line 11291 (final SCF energy of point 4) removed | Built, verified, S(298.15) 92.995217 (intact: 92.995182) | Refused: point 4 has no energy between its final geometry and the end of its optimisation |
| The same logs, intact | Verified, 92.995182 | Verified, 92.995182; species file and build record byte for byte the same (`real_records.txt`) |
| Synthetic: final SCF line of one point removed | Verified with the earlier step's energy | Refused |
| A second, different SCF energy after the final geometry of a point | Last one taken; verified (`chk7.py`) | Refused |
| A later geometry with a row removed, a NaN outside the dihedral, another element, two atoms exchanged | Verified (the NaN and the exchange); refused for another reason (row removed) | Refused, naming the line |
| Charge and multiplicity lines absent | Read as 0 and 1; verified | Kept as missing; unverified, needs `--accept-unverified` |
| No termination line, but the words "No Normal termination was found" in the text | Counted as a termination | Not a termination; scan not used |
| MP2 scan | SCF energy read | The MP2 energy of the final geometry |
| Log of another correlated or composite method | SCF energy read | Refused (Sect. 5) |
| `hr1d g16`, last termination of the Opt+Freq log removed | Species written, no warning | Refused |
| Seven intervals, `step = 360/7` | Written as 51.4286, then refused by the reader | Verified (S(300) 60.807859) |
| Dihedral with an outer atom on the axis | `dihedral()` returned 0.0 | Returns no value; both readers refuse the scan |

How: the reader walks the log once and treats each optimisation step as a
unit (geometry, then the energies evaluated at it). For a scan point it
takes the last geometry before the stationary-point marker and requires
exactly one energy of the expected kind after that geometry and before
the marker. Every geometry block must be whole, hold the atoms of the
first one in the same order, and hold finite numbers. A termination is a
line of the form Gaussian prints. The frequency job is identified as the
last job of an Opt+Freq log and must itself end normally; this is used by
the library and by `hr1d g16`.

Positive controls: the three real Opt+Freq logs and four real scan logs
(13 points each, largest deviations 0.00023722°, 0.00013039°, 0.00025253°
and 0.00021445°); synthetic logs that print both an input and a standard
orientation at every step, with several optimisation steps per point,
and at MP2. Not covered: a real log that prints only one of the two
orientations (`NoSymm`), which the reader is written for but which no
stored log exercises.

### 3.2 Which mode a rotor replaces (high priority; report Sect. 3, claim 3)

| Case | Before | After |
|---|---|---|
| Overlaps of 1/3 at 300, 300, 494 cm⁻¹, automatic | Verified with 300 removed, S(300) 57.691340 | Refused: the normal modes leave the choice open |
| The same, rotor left harmonic on request | — | Partial, 57.469919 |
| Mode 1 or mode 3 named by hand | Both verified (57.691340 and 58.436865) | Both need `--accept-unverified` and stay marked: the modes do not confirm either |
| 300, 300, 300 (interchangeable) | Verified | Verified, 58.436865 |
| Decision against enumeration, 2,000 small problems | — | 0 disagreements (591 of them ambiguous) |

The principle is the one the reviewer proposed. Let the best assignment
remove the frequency group g (modes equal to two decimals) c_g times. The
choice is open if, for some g with c_g > 0, an assignment exists whose
cost is within 10⁻⁹ of the best and which removes g at most c_g − 1
times. That is a feasibility question for the multiset of removed
frequencies, and it is solved exactly as an assignment problem with the
columns of g limited to c_g − 1 (extra rows that can only take columns of
g absorb the rest). Modes named by hand are fixed in that search. What is
determined, when the choice is not open, is the multiset of frequencies
removed; which of several equal modes is removed is not determined and
does not matter for the thermodynamics. The messages say "mode" for a
frequency that is single and do not claim more.

Reference and cost. `tests/test_review_round7.py` compares the decision
with an enumeration of all assignments on small random problems (seeded;
the random numbers are test input, marked as such), including duplicate
groups, mixed groups, forced choices, and reordered rows and columns, and
checks both sides of the tolerance. The cost is one assignment problem
per distinct frequency removed, each of the size of the original plus at
most (number of modes in the group) rows: polynomial, roughly
(rotors) × (modes)³ in the worst case. With 12 rotors and 90 modes in
three degenerate groups, all open, the decision took 0.4 s here (the test
allows 5 s); very large molecules were not timed (Sect. 10, B).

The additive rotor of the Python `Species` class (a rotor that replaces
nothing, by the author's explicit statement) is unchanged and tested.

### 3.3 Lookup, fresh build, and what an entry may contain (high priority; report Sect. 3, claims 4 to 7)

**Rule.** For a library entry whose recorded source records are all
present, a lookup returns exactly what a fresh build of the same
directory returns: the bytes of the species file, the build record apart
from the permission under which it was built, the replaced modes, the
effective scale factors and settings, the warnings, the status with its
reasons, and the permissions the caller must give. A lookup writes
nothing if the stored files already equal that result.

**Implementation.** One routine, `smiles._build`, turns an entry into
(species, messages, status reasons, file text, record) and writes
nothing. `collect` is that routine plus writing. A lookup with all
sources present calls the same routine and compares; if the stored
species file or record differs from the result, the result replaces
them. So the stored record is never the authority while the sources
exist.

**Test.** `test_cached_lookup_equals_fresh_collection` runs seven kinds of
entry (verified, with a build warning, partial, unverified by hand-given
mode, unverified legacy Psi4 scan, Gaussian, and scaled) through both
paths and compares all of the above; a spy on file writing shows that the
second lookup writes nothing. The real Psi4 library of this morning's run
(ethanol, ethene, water; records written by the candidate) is served
without a rewrite and rebuilt identically by the corrected code
(`psi4_real_records.txt`).

| Case | Before | After |
|---|---|---|
| `"top": [2, 6]` added to a rotor after the build | Lookup: I = 1.5862, S(300) 57.247259, verified. Fresh build: I = 0.7715, 56.698208, verified | Both refuse the entry and name the field |
| Hand-given mode without normal modes; record edited to "verified" with empty reasons | Served without consent | Refused without consent, as the fresh build is |
| Warning of a lower conformer deleted from the record | Not repeated | Repeated (and the record restored) |
| Rotor label changed in `meta.json`; unknown rotor field; unknown top-level field | Mixed | Refused by name, or rebuilt, identically on both paths |

**Supported fields.** `meta.json`: the fields the library writes and uses
(list `META_USED` in `src/hr1d/smiles.py`) and three free-text fields
that affect nothing (`smiles`, `formula`, `note`). A rotor: `dihedral`,
`sigma`, `label`, `mode`. Anything else is refused. `top` is deliberately
not supported in the library: the rotating group is derived from the
bond and the structure, and an entry that overrides it would need the
validation the reviewer describes (against the two sides of the cut
bond) plus a place in the identity. A hand-written species file keeps
`top`, under its author's responsibility. `build_species` now receives
an explicit list of permitted rotor fields from the library.

**Sources partly or wholly absent.** The build cannot be repeated. The
entry stands on its stored record; the lookup adds a message that says
which records are absent and that the species, its status and its
warnings are taken from the record as stored. The internal consistency
checks of the record still apply. This is the offline qualifier the
reviewer asked for. An entry of an earlier schema without sources is
refused, with or without consent.

**Not attempted:** detection of a record forged together with its
hashes.

### 3.4 Types, completeness, requests (report Sect. 3, claim 1)

| Case | Before | After |
|---|---|---|
| Coordinate given as text in a frequency record, a scan record or `meta.json` | Converted and used | Refused |
| `True` as a coordinate | Read as 1.0 (another geometry) | Refused |
| `sigma_ext` 2.9 in the frequency record | Warning names 2.9, 2 is written; verified, S(300) 59.430426 | Refused |
| One frequency and one displacement row out of 18 | Verified, 54.104613 | Refused: 8 atoms of this structure have 18 vibrations |
| Linear molecule, atom | — | 3N − 5; none (positive controls) |
| `Rotor(inertia=True)` | Computed (q 0.501001 in my control; the reviewer's 5.742084 is for another potential) | Refused |
| Stored entry, lookup with step NaN | Served | Refused |
| Scale request `atuo` | No scaling, silently | Refused |
| Step 0, negative, not dividing 360, below 1°, Boolean, text | Accepted, or a crash | Refused at preparation, before any file is written |

Values are checked as they stand in the JSON (`src/hr1d/checks.py`:
`is_real`, `is_whole`, `numbers`), before NumPy conversion or an integer
cast. The expected number of vibrations comes from the structure
(`is_linear`: every atom within 10⁻³ Å of the line through the first
atom and the atom farthest from it).

### 3.5 Harmonic oscillator at its limits (report Sect. 4)

Reference: 420-digit `decimal` arithmetic evaluated at the binary x the
function actually receives, rounded once at the end. kT = 1 cm⁻¹.

| x | Quantity | Before | After | Reference |
|---|---|---|---|---|
| 10⁻³¹² | ln q (no ZPE) | inf | 718.4065490141438 | 718.4065490141438 |
| 50 | ln q (no ZPE) | 0.0 | 1.9287498479639178e-22 | 1.9287498479639178e-22 |
| 710 | E thermal | 0.0 | 9.0868248344947e-309 | 9.086824834494694e-309 |
| 746 | S | 0.0 | 1.54e-321 | 1.54e-321 |
| 746 | Cv | 0.0 | 1.14825e-318 | 1.14825e-318 |
| 10¹⁵⁵ | Cv | NaN | 0.0 | 0.0 |

The complete table of the after run is in `chk7_after.out`; in the
subnormal range the last digits differ from the reference by the spacing
of subnormal numbers, which is the best a float can do. The test
requires finite output, a relative agreement of 5 × 10⁻¹³ or an absolute
one of four subnormal spacings (2 × 10⁻³²³), and exact zeros beyond the
representable range. The agreement actually reached for normal numbers
is at the level of the last digit, as the table shows; the test bound is
looser than that and I have not tightened it.

How: for x ≥ 708 the three functions are written as products with
h = e^(−x/2) applied twice, for example S = (R (x + 1) h) h, so that no
intermediate underflows before the result does. ln q is computed as
−ZPE/kT − ln(1 − e^(−x)) directly whenever q is not between 10⁻²⁹⁰ and
the largest float, and always when the zero-point energy is excluded.

Ordinary range: for ln 2 ≤ x < 300 with the zero-point energy included,
every returned number is bit for bit what the candidate returns (tested
on a grid; the reviewer's own comparison used 4,097 points). This is the
only case the package's own pipeline uses, and it is why none of the 593
stored values moves. No rounding was introduced. **One intentional change
inside that range**: with `include_zpe=False`, ln q is now computed
directly instead of as log of a rounded q, so it can differ from the
candidate's in its last digits (and is more accurate: at x = 30 the
candidate returned 9.370e-14 against the reference 9.3576e-14).

### 3.6 Commands and what a user sees (report Sect. 6)

| Case | Before | After |
|---|---|---|
| `hr1d smiles run` in an entry prepared for Gaussian | The Psi4 backend was called | Refused by the command; the backend refuses too, before importing Psi4 |
| `hr1d rxn`, before a calculation | Nothing shown | `# plan:` lines on standard error: backend, level, step, scaling in words, I(2,3), pressure, temperatures, library; per species formula, charge, multiplicity, atoms, each rotor with the atom numbers of its dihedral and bond and its symmetry number, where the entry comes from, and whether a calculation will start. `--plan` prints this and exits, writing nothing |
| Interrupted Psi4 run, `hr1d rxn` repeated | "no usable scan" | The same refusal, plus the command that resumes (`hr1d smiles run DIRECTORY`); no calculation started (stubbed test) |
| Status display | "verified" | "record checks passed (status: verified)", with what was checked and what is left to the user; the stored token is unchanged |

`--backend g16` stays the default, as the reviewer advised.

## 4. Documentation for a new user (report Sect. 6; request item 7)

`README.md` from "Install" to "If something stops" was rewritten as the
one starting document. In order: prerequisites (git, conda); clone and
change directory; environment; tests and the expected line, with the four
expected skips; the one platform tested and the statement that a fresh
installation was not part of the review; the table of programs; that the
reproduction used `qm/driver.py` and the analysis scripts while the
SMILES commands are a separate workflow; what the SMILES commands decide
(up to 30 force-field candidates, unconverged minimisations still
ranked; the rotor rule; symmetry numbers; charge and multiplicity) and
what the rule does not know (amide C–N, conjugated single bonds,
coupling, conformers, spin state); `hr1d smiles show` "before any quantum
chemistry"; `--skip-rotors` at `smiles prepare` and not at `rxn`; **the
defaults table, placed before the first command that starts a
calculation**, with the temperatures of `rxn`, the options of
preparation and the separate default of `hr1d g16`; the first reaction
with Psi4, preceded by `--plan`, with the bold statement that its basis
disables automatic scaling, the recorded wall time and the signals of
completion; prepare, run and collect one at a time; interruption and
resuming; Gaussian in a library directory of its own; `hr1d g16` against
library collection; what "record checks passed" means and does not;
troubleshooting by message, including Psi4 records of 0.2.0 (no level),
Psi4 scans of 0.3.0 and earlier (no geometries) and hand-given modes.
The help text of every option of the SMILES commands now states its
default, and `--accept-unverified` lists the cases it covers.

Nothing in the documentation is written towards a particular test case.
The example reaction is the one that was already there. I have not
proposed a molecule, a calculation or a walkthrough for the first
author's own trial and will not.

## 5. Where I did less than, or other than, was asked

1. **Correlated energies.** The request was to cover SCF and
   correlated-energy records. Implemented: SCF (HF, DFT) and MP2, the
   second from Gaussian's MP2 line of the final geometry when the route
   asks for MP2. Any other correlated or composite route (CCSD, CBS-QB3,
   G4, double hybrids that print an E2 term, and so on) is **refused**
   with a message, not read. Reason: I have no real log of those methods
   to test against, and a reader that guesses which printed energy
   belongs to the scan is the defect this round was about. The refusal is
   decided from a list of method keywords in the route; a method missing
   from that list that also prints only "SCF Done" would be read as SCF.
   That residual risk is stated in Sect. 10.
2. **Reduced frequency analyses.** The request was to mark supported
   reduced analyses explicitly. Implemented: none is supported in the
   library; a record without the full 3N − 6 (3N − 5) vibrations is
   refused. `hr1d g16` and `build_species` warn about the count and go
   on, because a hand-built species is its author's statement.
3. **"Exactly one energy."** A Gaussian step that prints two energies of
   the same kind for one geometry (for example after a wavefunction
   stability re-optimisation) is refused, although the last one may be
   the right one. I chose refusal over a rule I cannot test on real
   output.
4. **Closed field list.** The request was to decide about `top` and to
   pass an explicit list of permitted fields. I went further and refuse
   every unknown field of `meta.json`, which stops entries that carry
   somebody's private annotations. The free-text field `note` is the
   outlet. This is a tradeoff against convenience and is a decision for
   the first author (Sect. 12).
5. **Scan steps.** The reviewer offered two options for very fine grids
   (a tolerance below half the step, or rejecting unsupported steps). I
   rejected: the step must be at least 20 times the 0.05° limit, that is
   1°, at most 120°, and must divide 360°. A legitimate 0.5° scan is
   therefore refused by the library. The boundary error messages now
   print the measured deviation with more decimals.
6. **Null scan step inferred from a complete grid.** Not changed: the
   reviewer called it less serious; the record still does not distinguish
   an inferred from a declared step for Psi4 records that lack the field.
   Listed in Sect. 10, B.
7. **Validation cache keyed by content and validator version.** Not done;
   the reviewer named it as something for later, after equivalence.
   Every lookup with sources re-reads and rebuilds; for the three real
   Gaussian entries together (seven logs, built and looked up again) the
   test takes under 3 s.
8. **A point on which I differ in emphasis, not in fact.** The reviewer
   describes the 0.05° limit as "reasonable for ordinary 10–30° grids".
   I kept one limit for all supported steps down to 1°; at 1° it is a
   twentieth of the step. I think that is still discriminating, but it
   has not been exercised on a real scan finer than 5°.

Legitimate input that is now refused, in one place, so that the cost of
the stricter checks can be judged: correlated methods beyond MP2 through
the Gaussian reader; reduced frequency analyses in the library; steps
that do not divide 360° or lie outside 1° to 120°; extra fields in
`meta.json`; a repeated energy line for one geometry; a non-whole
external symmetry number; Gaussian logs without charge and multiplicity
(usable only as unverified). None of these occurs in the stored data.

## 6. Numerical comparisons

`audit/evidence/round7/values_compare.txt`; values written by
`audit/checks/chk5.py`, compared by `chk6_compare.py`. 593 numbers = 581
thermodynamic and reaction values of the stored example + 12 reduced
moments.

| Comparison | Differ | Largest absolute | Largest relative | Spacings |
|---|---:|---:|---:|---:|
| Candidate → corrected, default threads | 0 | 0 | 0 | 0 |
| Candidate → corrected, single thread | 0 | 0 | 0 | 0 |
| 0.3.0 → corrected, default threads | 4 | 2.84217e-14 | 2.3e-16 | 2 |
| 0.3.0 → corrected, single thread | 4 | 2.84217e-14 | 2.3e-16 | 2 |
| Corrected, default against single thread | 156 | 1.70530e-12 | 3.0e-13 | 1536 |

The value files written for the candidate in this round are identical,
file for file, to those of round 6. The four values that differ from
0.3.0 are the ones the reviewer identified (S and G of transition state B
at 1500 K, with and without rotors), from the round-6 change. No printed
result changes. The 156 thread-dependent differences are unchanged in
number and size; the reviewer isolated them to the `eigvalsh` call, and
that credit is recorded in `MANUSCRIPT.md` Sects. 5.7 and 9.4.

Regeneration: two passes of `reproduce/run_all.sh` in a copy of the
corrected tree leave the example files and ΔH, ΔG, ln k at 298.15, 600
and 1000 K exactly unchanged (`f1_replay.txt`). In the regenerated
results only `results/tables/grid_convergence.md` differs from the
checkout, and with its timing column removed it does not differ at all
in this default-thread replay (`stored_files.txt`), which matches what
the reviewer found.

Stored records: the three real Gaussian entries are rebuilt byte for
byte, species file and build record, by the candidate and by the
corrected tree; the 76 archived scans pass the restart checks with zero
optimiser calls (`real_records.txt`).

## 7. Corrections of my own earlier statements (report Sect. 5, text review)

| Statement | Correction | Where |
|---|---|---|
| Stored scans deviate by "at most 0.00025°" | 0.00013039° to 0.00025253° over the four scans | `AUDIT.md`, `MANUSCRIPT.md` 5.7 |
| The deviations come from the six printed decimals | Cause not isolated; geometry and constraint convergence also contribute | `MANUSCRIPT.md` 5.7 |
| The old large-x entropy of the oscillator was right | It was not; my own table showed that at x = 720 | note at the head of `audit/response_round5.md` |
| The large-x reference series was independent | It used the same binary exponential; replaced by 420-digit arithmetic | `MANUSCRIPT.md` 5.7, `chk7.py` |
| Count of non-behavioural test failures in the previous step | Too low by at least five | `MANUSCRIPT.md` 9.5; Sect. 2 here |
| 0.2.0 took "the first match" for a rotor frequency | It subtracted the requested value directly | Sect. 8; `MANUSCRIPT.md` 5.7 |
| Zero, NaN, infinite and non-numeric frequencies were "dropped silently" in 0.2.0 | Zero and NaN were dropped; +inf was kept and gave S = NaN; text raised a TypeError; `True` was read as 1 cm⁻¹ | Sect. 8 |
| `True` refused "as a frequency, …, a moment" since the fourth step | Two interfaces: the species list since 0.3.0, the oscillator function since the fourth step; the reduced moment of a `Rotor` and coordinates only now | `MANUSCRIPT.md` 5.7; Sect. 8 |
| "Every number" of Sects. 3 and 4 comes from Psi4 | The electronic-structure calculations do | `MANUSCRIPT.md` 5.6 |
| The Table 3 inversion was made "independently" by both sides | First by the respondent; by the reviewer separately after reading the response | `MANUSCRIPT.md` 3.5, 9.3 |
| `examples/` unchanged | `examples/04_gaussian_and_smiles.md` (a guide, not data) was changed in rounds 6 and 7; `examples/data/` is unchanged | `stored_files.txt` |
| "Deferred" at the end of the settled F6 entry | Removed; the decision is unchanged | `AUDIT.md` |
| Two real Psi4 runs | Two real scans, both of ethanol, in one reaction at one level | `MANUSCRIPT.md` 5.6 |
| "Every value is checked for its type", "warnings are repeated at every lookup", "a lookup agrees with a fresh build" | Stated now as what the code does, with the offline exception | `MANUSCRIPT.md` 5.7, `AUDIT.md`, `CLAUDE.md` |

The reviewer's confirmations of earlier corrections (0.56 from
0.5645149379, the column headings, the signed shift of E and ln q, and
the rest of its list) need no answer.

## 8. Migration from 0.2.0 (replaces Sect. 6 of the previous response)

Baseline: the public release 0.2.0, commit `41b1f09`. Each row was run on
copies of `41b1f09`, of `8bbe6cd` (0.3.0), of the candidate and on the
corrected tree: `audit/checks/chk6_migrate.py` (outputs in
`audit/evidence/round6/`) and `chk7_migrate.py` (outputs in
`audit/evidence/round7/migrate_*.txt`). "Since" names the first version
that behaves as in the third column; "0.4.0" means the corrected tree,
which is not yet committed, and "0.4.0 (r6)" marks what the first
candidate already did. Rows are grouped by public interface.

### Species files and the `Species` class

| Input | 0.2.0 | Now | Since | What to do |
|---|---|---|---|---|
| Reaction or rate with a species that has no electronic energy | Energy taken as 0 | Error | 0.3.0 | Give the energy; 0 only for an intended reference |
| `"pressure"` in a species file | Ignored (1 bar) | Read, in Pa | 0.3.0 | Check files that carried one |
| Reaction between species of different standard pressures | Computed | Error | 0.3.0 | One standard pressure |
| Frequency list entry zero or NaN | Dropped without a message (S 51.144781 for [100, 0]) | Error | 0.3.0 | Correct the file |
| Frequency list entry +inf | Kept; S is NaN | Error | 0.3.0 | Correct the file |
| Frequency list entry that is text | TypeError from a comparison | Error with a message | 0.3.0 | Correct the file |
| Frequency list entry `True` | Read as 1 cm⁻¹ (S 63.743636 for [100, True]) | Error | 0.3.0 | Pass a number |
| Rotor `frequency` not in the list (150 for [100, 200]; 2.0 for [1.0]) | An oscillator at the requested value was subtracted, whether or not it was listed | Error | 0.3.0 | Name a listed frequency, or `mode` |
| Rotor `frequency` near a listed one (100.02 for [100, 200]; 1.049 for [1.0]) | The requested value was subtracted (S 55.961920) | The listed mode is removed (S 55.961530); only within 0.05 cm⁻¹ | 0.3.0 | Expect the listed mode |
| Rotor `frequency` equally near two modes (100.02 for [100.0, 100.04]) | The requested value was subtracted (S 57.283033) | Error | 0.3.0 | Give `mode` |
| Two rotors naming one mode | Removed twice | Error | 0.3.0 | One mode per rotor |
| Rotor `mode` (new field) | — | 1-based position among the real frequencies; imaginary ones are not counted ([-400, 100, 200]: `mode` 2 is 200) | 0.3.0 | — |
| Rotor moment or potential changed in Python after the levels were computed | Old levels kept (q 7.104866 after doubling I; a new rotor gives 10.067147) | Levels recomputed | 0.3.0 | Results obtained that way with 0.2.0 were stale |
| Potential in kJ/mol or cm⁻¹ with `free_rotor_below`; scan arrays with `"unit"` | Wrong unit in the comparison; unit ignored | Correct | 0.3.0 | Rerun such cases |
| Scan that does not close | Silent | Warning | 0.3.0 | Check the scan |
| Rotor levels far above the energy zero | Error, wrong S just before | Correct | 0.3.0 | — |
| Fourier fit the angles cannot determine | Fitted | Error | 0.3.0 | Fewer terms or more angles |
| `sigma_ext` not a whole number (2.9) | Used as a divisor | Error | 0.4.0 | A whole number |
| Coordinate given as text or `True` | Converted ("1.5" → 1.5, `True` → 1.0) | Error | 0.4.0 | Numbers |
| `Rotor(inertia=True)` or text | Computed with 1, or a TypeError | Error | 0.4.0 | A number |
| Number of frequencies differs from 3N − 6 (3N − 5) in `build_species` | Silent | Warning | 0.4.0 | Check the frequency job |

### `hr1d.thermo.harmonic_oscillator` and `Reaction` (a separate interface from the species list)

| Input | 0.2.0 | Now | Since | What to do |
|---|---|---|---|---|
| `scale_zpe=0` | Computed | Error | 0.3.0 | `include_zpe=False` |
| `imaginary_frequency=0`, tunnelling off | Accepted | Error | 0.3.0 | Leave it out |
| `True` as frequency or temperature; `path_degeneracy=True` | Read as 1 (also in 0.3.0) | Error | 0.4.0 (r6) | A number |
| `include_zpe=1` | Accepted as true (also in 0.3.0) | Error | 0.4.0 (r6) | `True` or `False` |
| x below about 10⁻¹², or between 355 and 500 | S infinite or inaccurate; Cv 0 | Correct | 0.4.0 (r6) | — |
| x ≥ 708, or x so small that q overflows | Zeros, NaN or inf where the value is representable | Correct to the last representable number, zero beyond | 0.4.0 | — |
| `include_zpe=False`, ln q | log of a rounded q | Computed directly; last digits can differ | 0.4.0 | — |
| `Kp_unit` | A pressure unit | "dimensionless (p0 = … bar)" with `p0_bar` | 0.3.0 | Read `p0_bar` |

### Library (`hr1d smiles`, `hr1d rxn`)

| Situation | 0.2.0 | Now | Since | What to do |
|---|---|---|---|---|
| A `species.json` in a library | Reused as found | Reused only against a build record of schema 3; with its sources present it is rebuilt in memory at every lookup and replaced if it differs | schema 2 in 0.3.0; 3 in 0.4.0 (r6); rebuild at every lookup in 0.4.0 | Keep the source records with the entry |
| A `species.json` with a record of an earlier schema, or none, and no source records | Reused | Refused, with or without `--accept-unverified`: consent cannot stand in for records | 0.3.0 / 0.4.0 (r6) | Put the outputs back and collect again |
| A record of schema 2 (0.3.0) with its sources | — | Rebuilt | 0.4.0 (r6) | Nothing |
| Psi4 records of 0.2.0: **no level of theory** in the frequency or scan record | Used | Unverified: `--accept-unverified`, stays marked | 0.3.0 | The option if you know what they are; or compute again (below) |
| Psi4 scan records of 0.3.0 and earlier: level present, **no geometries** of the scan points | Used | Unverified: `--accept-unverified`, stays marked | 0.4.0 (r6) | As above. A 0.2.0 entry lacks both and still needs the option after its scans alone are redone |
| Computing a legacy Psi4 entry again | — | Do it in a **new library directory** (`--lib`), so that the old entry is kept as it is; a new `hr1d rxn` there computes everything. Do not delete records in place | — | Keep the old directory as the backup |
| A Psi4 entry that has its frequency record and lacks a scan (an interrupted run) | `hr1d rxn` repeated: "no usable scan", nothing started | The same, and the message names `hr1d smiles run DIRECTORY`, which computes only what is missing | every version; message in 0.4.0 | That command, then `hr1d rxn` again |
| `hr1d smiles run` in an entry prepared for Gaussian | Psi4 was started there | Refused | 0.4.0 | Prepare a Psi4 entry in another `--lib` |
| Rotor scan missing, `--allow-missing` | Only `smiles collect` had the option | Partial; the option is needed again at every use; rebuilt when the scan arrives | 0.3.0; rebuild 0.4.0 (r6) | Repeat the option or supply the scan |
| Metadata, level, state or grid that the records contradict; records of both programs; unknown backend name | Used | Refused, no override | 0.3.0; backend 0.4.0 (r6) | Correct the entry |
| Frequency record without normal modes | Used; rotor added to the oscillators | Not built; `"mode"` (unverified) or `--allow-missing` (partial) | 0.4.0 (r6) | One of the two |
| Normal modes that fit two different frequencies equally | First one taken | Not built; as above. Detected also behind a duplicate frequency | 0.4.0 (r6); behind a duplicate in 0.4.0 | As above |
| `"mode"` given by hand | — | Counted among real frequencies; confirmed by the modes: no effect on the status; not confirmable: unverified; contradicted: refused | 0.4.0 (r6) | — |
| Field in `meta.json` or in a rotor that the library does not use (`top`, own annotations) | Ignored at lookup; `top` used by a fresh build | Refused by name | 0.4.0 | Remove it; free text goes in `note`; another rotating group needs a hand-written species file |
| Frequency record with fewer than all vibrations | Used | Refused | 0.4.0 | A complete frequency job |
| External symmetry number in a record not whole; coordinates as text | Truncated with a warning; converted | Refused | 0.4.0 | Correct the record |
| Scan step: not dividing 360°, below 1°, above 120°, zero, negative, NaN, text | Accepted or a crash | Refused at preparation | 0.4.0 | A supported step |
| Step 360/7 with Gaussian | Written, then refused when read | Read | 0.4.0 | — |
| Scale request other than `auto`, `none`, `b3lyp-cbsb7` (Python) | Read as "no scaling" | Error | 0.4.0 | Spell it |
| Gaussian scan off the requested grid; unfinished; failed point | Used if the count was right | Off grid: refused. Unfinished: not used (`--allow-missing` leaves the rotor harmonic) | 0.4.0 (r6) | Rerun or finish the scan |
| Gaussian scan point without its own final energy, or with a damaged geometry | Used | Refused | 0.4.0 | Rerun the scan |
| Gaussian log without charge and multiplicity | Read as 0 and 1 | Unverified | 0.4.0 | `--accept-unverified` if you know them |
| Gaussian log of a correlated method other than MP2 | SCF energy read | Refused | 0.4.0 | Not supported |
| Scan in which the dihedral is undefined at a point | Read as 0° | Refused | 0.4.0 | Rerun |
| Messages at reuse | None | The warnings of the build and the reasons of the status; with sources absent, a note that the entry stands on its record | 0.4.0 (r6) / 0.4.0 | Callers should read the status, not treat any message as an error |
| Status shown to the user | — | "record checks passed"; the stored token is `verified` | 0.4.0 | — |

### `hr1d g16` (logs named by hand; no library record)

| Situation | 0.2.0 | Now | Since | What to do |
|---|---|---|---|---|
| Scan off its grid, unfinished or damaged | Species written, at most a note | Stops | 0.4.0 (r6) | Rerun the scan |
| Frequency job that did not end normally (an earlier termination of the optimisation is in the file) | Species written without a warning (also the first candidate) | Stops | 0.4.0 | Rerun the frequency job |
| Rotor that matches no mode | Added to the oscillators with a warning | The same: unlike the library, this command does not stop | — | Read the warning |
| Frequency scaling | None unless `--scale b3lyp-cbsb7` | The same; the library's default is `auto` | — | Ask for it |

### Regenerated example files of 0.2.0

On `41b1f09` and earlier, `bash reproduce/run_all.sh` removed the
electronic energy from `examples/data/species_C.json`, after which
`hr1d reaction` printed a wrong ΔH and ΔG without an error (finding F1;
README notice). A copy regenerated with those versions is repaired by
taking `examples/data/` from version 0.3.0 or later
(`git checkout 8bbe6cd -- examples/data`), or by running the
regeneration of 0.3.0 or later, which rebuilds the files with the energy
(checked again in this round by the two-pass replay).

### Scan driver of this work (`qm/driver.py`, not part of the package)

Unchanged in this round; the table of the previous response stands
(continuation under other settings or from another start is refused; a
file written before the optimiser options were recorded needs
`accept_unknown_legacy=True` in Python; a missing list of relative
energies is rebuilt in the returned record). A scan interrupted in the
driver continues from its stored points when called again with the same
settings; that path is tested with a stub in place of the optimiser.

### Changes that never reached a release

As before: the `Rotor` positional order of the uncommitted states of
rounds 3 and 4; provenance records before schema 2. In addition, anything
marked "0.4.0 (r6)" above existed only in the uncommitted first
candidate.

## 9. Evidence

All in `audit/evidence/round7/`. Temporary directory names are replaced
by `<tmp>` in the outputs.

| File | What |
|---|---|
| `start_state.txt`, `end_state.txt` | SHA-256 manifests before and after |
| `chk7_before.out`, `chk7_after.out` | The controls of Sect. 3 on the candidate and on the corrected tree |
| `tests_round7_on_candidate.txt` | The 99 new tests on the candidate, with the classification of Sect. 2 |
| `tests_after.txt` | All tests, with and without the local logs, default and single thread; the four skips named |
| `values/`, `values_compare.txt` | Sect. 6 |
| `f1_replay.txt`, `stored_files.txt` | Two-pass regeneration; stored data unchanged |
| `real_records.txt` | Three real Gaussian entries byte for byte; 76 archived scans, zero optimiser calls |
| `psi4_real_records.txt` | The real Psi4 library: lookup against fresh collection |
| `migrate_*.txt` | Sect. 8 |

Interruption and recovery are tested with a stub in place of Psi4
(`test_psi4_interruption_and_resume`: a run stopped in its second scan,
which leaves the frequency record and the first scan; the lookup
repeated starts nothing and names the command; `smiles run` resumes and
computes only the 12 optimisations of the missing scan), and
`chk7.py` counts the calls of the backend over all its refused cases:
zero.

## 10. What remains, classified

**A. Release-blocking: silent wrong results or incorrect acceptance in
the supported paths.** None known to me after these corrections. That is
a statement about what I tested, made four times before in this review
and four times followed by a counterexample.

**B. Lower-priority defects and weaknesses.**

1. Gaussian energy kinds are recognised by a keyword list. A correlated
   method that is not on the list and prints only "SCF Done" lines would
   be read as SCF. (Refusal is by listing, acceptance by default.)
2. A Psi4 scan record without a declared step has it inferred from a
   complete grid; the record does not say which it was.
3. The symmetry number of a rotor in a hand-written `Species` need not
   be whole.
4. The force-field minimisations behind the starting conformer are not
   checked for convergence (documented in the README).
5. `hr1d g16` only warns about an incomplete set of frequencies and
   about a rotor that matches no mode.
6. The search for an open mode choice was not timed on very large
   molecules.
7. The 0.05° limit has not been exercised on a real scan finer than 5°.

**C. Documented limitations outside the supported domain.** Correlated
methods beyond MP2 and composite methods in Gaussian logs; reduced
frequency analyses; scan steps outside 1° to 120° or not dividing 360°;
a Gaussian scan in the opposite direction to the entry; atoms through
the Gaussian reader; aliases of method and basis names; any link between
a Gaussian scan and the frequency job it followed (a warning only);
convergence of a stored point of the scan driver; records forged
together with their hashes; lookups without source records (they stand
on the stored record and say so); platforms other than macOS on Apple
silicon; a fresh installation; identity of thread settings for
last-digit comparisons; coupled rotors, I(θ), tunnelling beyond Wigner.

**D. Optional later improvements.** A validation cache keyed by content,
settings and validator version; an explicit `--backend` for new entries
in a future major version, as the reviewer suggests; support for
further energy kinds, each with a real log as its control; a supported,
validated `top` for library rotors; reading reduced analyses; a
Boltzmann treatment of conformers.

The reproduction (assessment b) has its own open items, unchanged and
listed in `AUDIT.md` and `MANUSCRIPT.md` Sect. 7. None is affected by
this round.

## 11. Proposed finite acceptance matrix, and when to stop

Following the reviewer's Sect. 7: its earlier checklist items 1 to 3, 6
and 7 are kept; the broad items 4 and 5 ("every attempt fails") are
replaced by the finite matrix below; items 8 and 9 become "limitations
and migration are documented by interface", which Sects. 8 and 10 are
meant to satisfy. Each row names the control in this repository; the
reviewer is asked to rerun them and to add a small holdout of its own
that is not derived from these fixtures.

**Workflow (necessary).**

| # | Condition | Control here |
|---|---|---|
| W1 | The candidate is one identified, unchanging tree | `end_state.txt`; see Sect. 12, decision 1 |
| W2 | All tests pass with the local logs; without them the only skips are the four that read the logs; both under default and single-thread settings | `tests_after.txt` |
| W3 | Two regeneration passes exit 0 and leave the examples and the 12 reaction quantities unchanged | `f1_replay.txt` |
| W4 | No stored value changes against the previous candidate; changes against 0.3.0 are the four known ones; no printed digit changes | `values_compare.txt` |
| W5 | The three real Gaussian entries are rebuilt byte for byte; the 76 archived scans pass with zero optimiser calls | `real_records.txt` |
| W6 | Physical model, defaults, the three inertia definitions and the two-axis option are unchanged | the tests of earlier rounds, unchanged |

**Library and readers (each: the damaged case is refused or marked, and
the intact neighbour is accepted).**

| # | Single change to an otherwise valid entry | Expected | Test in `tests/test_review_round7.py` unless noted |
|---|---|---|---|
| M1 | Final energy line of one scan point removed (real log and synthetic); a second energy added (`chk7.py`); several optimisation steps per point | Refused; refused; the converged pair is used | `test_real_gaussian_log_with_one_final_energy_line_removed`, `test_gaussian_point_energy_belongs_to_its_final_geometry`, `test_gaussian_scan_with_several_iterations_per_point_takes_the_last` |
| M2 | Later geometry truncated, non-finite, other element, atoms exchanged | Refused | `test_gaussian_every_scan_geometry_…` |
| M3 | Charge and multiplicity absent | Unverified | `test_gaussian_missing_charge_and_multiplicity_are_not_assumed` |
| M4 | Termination phrase without a termination line; frequency job unfinished (library and `hr1d g16`) | Not used; refused | `test_gaussian_termination_…`, `test_gaussian_frequency_job_must_end_normally_…` |
| M5 | MP2 scan; other correlated method | Read; refused | `test_gaussian_mp2_…`, `test_unsupported_energy_type_is_refused` |
| M6 | Undefined dihedral at a point, both programs | Refused | `test_scan_with_an_undefined_dihedral_…` |
| M7 | Scan angle just inside and just outside 0.05°, wraparound, direction | Accepted; refused | tests of round 6, unchanged |
| M8 | 360/7 written and read; unusable step requested | Verified; refused before preparation | `test_seven_equal_steps_…`, `test_a_scan_step_that_cannot_be_used_…` |
| M9 | Masked duplicate (300, 300, 494); identical-only (300, 300, 300); mixed groups; forced choices; reordering | Open; determined; as enumerated | `test_duplicate_frequency_…`, `test_interchangeable_copies_alone_are_not_an_ambiguity`, `test_ambiguity_decision_agrees_with_an_exhaustive_reference`, `…tolerance…`, `…stays_cheap…` |
| M10 | Missing normal modes; mode by hand confirmed, unconfirmable, contradicted | Not built; no effect; unverified; refused | tests of round 6, unchanged |
| M11 | `top` or another unknown field added after the build | Refused on both paths | `test_rotating_group_given_in_metadata_is_refused`, `test_unknown_metadata_field_…` |
| M12 | Record relabelled; warning removed; label changed | Result of the build restored | `test_record_relabelled_…`, `test_removed_warning_comes_back_on_lookup`, `test_a_changed_label_or_sigma_in_metadata_is_not_served_from_the_cache` |
| M13 | Fresh against cached, seven kinds of entry: species bytes, record, modes, settings, warnings, status, consent, no write on the second lookup | Equal | `test_cached_lookup_equals_fresh_collection` |
| M14 | Sources partly or wholly absent | Stands on the record, with the note; earlier schema refused | `test_source_free_and_partly_available_records` |
| M15 | Text or Boolean number; fractional symmetry number; incomplete vibrations; linear molecule and atom; NaN step at lookup; unknown scale | Refused; counts right | Sect. "types" of the test file |
| M16 | Interrupted Psi4 run; resume; `smiles run` in a Gaussian entry; any refused recovery | Nothing started; only the missing part computed (stub); refused; zero backend calls | `test_psi4_interruption_and_resume`, `test_smiles_run_does_not_start_psi4_…`, `test_backend_refuses_a_gaussian_entry_itself`, `chk7.py` last line |
| M17 | Real records of both programs, intact | Verified, unchanged | `real_records.txt`, `psi4_real_records.txt` |

**Numerics.**

| # | Condition | Control |
|---|---|---|
| N1 | Oscillator: agreement with high-precision arithmetic from x = 10⁻³¹² to 746, zeros beyond, no non-finite output for finite positive x | `test_harmonic_oscillator_against_high_precision_arithmetic`, `…beyond_representability…`, `…ln_q…` |
| N2 | Bit identity on ln 2 ≤ x < 300 with ZPE | test of round 6, unchanged, and W4 |

**Documentation.**

| # | Condition |
|---|---|
| D1 | The README alone lets a new user install, see the defaults before the first calculation, and know what is decided for them (Sect. 4) |
| D2 | Limitations (Sect. 10) and migration (Sect. 8) are stated by interface |
| D3 | No document says the software is generally validated, the paper fully reproduced, or a correction verified by the reviewer before it was |

**Stopping rule I propose.** Version 0.4.0 can be recommended for release
when, on one identified candidate: W1 to W6 hold; every row M1 to M17
and N1, N2 behaves as stated in the reviewer's own rerun; the reviewer's
holdout finds no case of class A (a silent wrong result, or acceptance
without the required consent, in a supported path); and D1 to D3 are
judged adequate. A finding of class B or C leads to a line in Sect. 10
and the documentation, not to another round. The review is reopened by
material new evidence of class A, at any time, including after release.
Neither a new status word nor resistance to deliberate forgery is part
of the rule. A release under this rule says that the listed controls
pass; it does not say the software is generally reliable.

## 12. Decisions for Jim Pfaendtner

1. **Freezing the candidate.** The reviewer recommends that the next
   round test one immutable commit, and that the same commit be
   published. My instruction for this round was not to commit. Options:
   commit locally without pushing before the seventh round (the commit
   hash then identifies the candidate), or keep the tree uncommitted and
   identified by `end_state.txt` as in rounds 6 and 7. I recommend the
   local commit.
2. **The closed field list of `meta.json`** (Sect. 5, item 4): keep the
   refusal of unknown fields, or allow and ignore them with a warning.
   I recommend keeping it.
3. **Correlated energies beyond MP2** (Sect. 5, item 1): refused as
   implemented, or to be supported later against real logs. I recommend
   leaving it refused for 0.4.0.
4. **Reduced frequency analyses and scan steps below 1°** (Sect. 5,
   items 2 and 5): refused as implemented, or to be supported. I
   recommend leaving them refused for 0.4.0.
5. **Whether to proceed to the reviewer's final acceptance review** on
   the matrix of Sect. 11. I recommend it.

The independent user trial is the first author's own. The reviewer's
advice on its timing and record-keeping is in its report (Sect. 7). I
have nothing to add to it and have prepared nothing for it.

## 13. What I did not verify

- A fresh installation of the environment, on this or any other
  platform.
- Any real Gaussian log other than the seven local ones; in particular no
  real MP2 scan, no real log with a stability re-optimisation, and none
  of a method on the refused list. The MP2 control is synthetic.
- Any real Psi4 calculation in this round. The real Psi4 records are
  those of the run made earlier on 27 December 2026.
- The timing of the mode search on large molecules.
- The reviewer's instrumented `eigvalsh` runs, its 390-digit oscillator
  comparison and its own controls: read, not repeated. My controls are
  separate implementations of the same cases.
- That the classification of Sect. 2 is the one the reviewer would make.

## 14. Files

New: `audit/response_round6.md` (this file); `audit/checks/chk7.py`,
`chk7.out`, `chk7_migrate.py`; `audit/evidence/round7/`;
`src/hr1d/checks.py`; `tests/test_review_round7.py`.

Changed in this round: `src/hr1d/gaussian.py`, `inertia.py`, `assign.py`,
`thermo.py`, `species.py`, `smiles.py`, `psi4_backend.py`, `cli.py`;
`README.md`, `MANUSCRIPT.md` (Sects. 1, 3.5, 5.6, 5.7, 9), `AUDIT.md`,
`PROVENANCE.md`, `CLAUDE.md`, `PROGRESS.md`,
`examples/04_gaussian_and_smiles.md`, `audit/checks/README.md`, and a
dated note at the head of `audit/response_round5.md`.

Not changed: `data/`, `results/`, `examples/data/`, `experiments/`,
`resources/`, `reproduce/`, `qm/`, every earlier test, the environment
files, the version.

## 15. Prompt for the reviewer's seventh round

```
Independent seventh-round review of CALCK-REDUX (hr1d): final acceptance
review against a finite matrix.

Checkout: the author's local checkout, the one you read in rounds 2 to 6
          (read only; work in copies).
State:    HEAD 8bbe6cd1b41a91be21f421e659490eaa8f55b614 (version 0.3.0)
          plus UNCOMMITTED changes, version files 0.4.0, unless the first
          author tells you that the candidate has been committed, in
          which case use the commit he names and check that its tree
          matches the manifest. Identify the candidate by
          audit/evidence/round7/end_state.txt (the files changed and
          added since the round-6 candidate, and the SHA-256 of every
          tracked file and every untracked file outside play/; the
          manifest itself is excluded, git-ignored files are not
          listed). The SHA-256 of that manifest is given to you with
          this prompt. Exclude play/.
          The candidate you examined in round 6 is the state of
          audit/evidence/round7/start_state.txt.

Read first: audit/response_round6.md, the response to your sixth round.
Then: AUDIT.md (section "Round 6" and "Open"), MANUSCRIPT.md Sects. 5.6,
5.7 (the part headed "Fifth step") and 9, README.md from "Install" to
"If something stops", CLAUDE.md.

Treat every statement in the response as a claim to test. Do not trust
the respondent's evidence files; rerun. Keep the two assessments apart:
(a) software reliability, (b) the reproduction of the 2007 paper, which
this round does not touch. The decision about the six constrained
transition-state geometries is settled; historical questions that need
the 2007 records are not reopened.

Constraints: no commit, no push, no installation, no external service,
no electronic-structure calculation (use the stored records, synthetic
controls and stubbed backends). Do not modify the checkout.

1. Identity. Verify the manifest. Confirm that the round-6 candidate
   equals start_state.txt and report which files changed.

2. Workflow conditions W1 to W6 of the response, Sect. 11: all tests
   with and without the local Gaussian logs, under default and
   single-thread settings (expected without logs: 302 passed, 4 skipped,
   the four that read the logs); two regeneration passes; the 593 value
   comparison against the round-6 candidate (expected: no difference)
   and against 0.3.0 (expected: the four known values); the three real
   Gaussian entries byte for byte; the 76 archived scans with zero
   optimiser calls.

3. The matrix M1 to M17 and N1, N2 of Sect. 11. For each row rerun the
   named control and say whether the behaviour is as stated. Then add a
   small holdout of your own that is not derived from the repository's
   fixtures. In particular:
   a. Sect. 3.1: is the energy of every scan point bound to its final
      geometry? Try orientations, several steps per point, MP2, a
      missing or repeated final energy, damage at any point. Is the
      refusal of other correlated methods (Sect. 5, item 1) sound, and
      is the keyword list a risk you can turn into a silent error?
   b. Sect. 3.2: is the test for an open choice of modes correct and
      exact? Compare with your own enumeration, including your
      300/300/494 control, forced choices and mixed groups.
   c. Sect. 3.3: does a lookup with all sources present return what a
      fresh build returns, in species, modes, settings, warnings, status
      and consent? Can a single edit of meta.json, of a record, or of a
      source make the two differ? Is the behaviour without sources
      stated accurately?
   d. Sect. 3.4 and 3.5: types, completeness, linear molecules and
      atoms; the oscillator against your own high-precision reference;
      bit identity on [ln 2, 300) with the zero-point energy, and the
      one intentional change without it.
   e. Sect. 3.6: can any command start a calculation that the plan did
      not announce, or in an entry of the other program? Does a refused
      recovery ever call a backend?

4. Sect. 2: is the classification of the 70 failing tests into 57 that
   show behaviour and 13 that do not correct?

5. Sect. 5: for each place where the respondent did less than, or other
   than, you asked, say whether you accept it for 0.4.0 or consider it
   blocking. Sect. 10: is anything classed B, C or D that belongs in A?

6. Documentation: does README.md now serve an ordinary new user as the
   single starting document (your Sect. 6 points: order of the defaults,
   scaling disabled by the example's basis, rotor rule and its limits,
   --skip-rotors, prepare/run/collect, resuming, separate libraries,
   legacy records, standalone g16, completion signals, troubleshooting)?
   Check the migration table (Sect. 8) against 0.2.0, 0.3.0 and the
   round-6 candidate, and the corrections of Sect. 7. Say whether any
   document overstates what has been verified. Do not design, anticipate
   or tailor anything to the first author's own user trial.

7. Verdict. Apply the stopping rule of Sect. 11, or say how you would
   change it. State separately: (a) whether this candidate can be
   recommended for release as 0.4.0, with any conditions, and what
   remains as documented limitations; (b) that the reproduction
   assessment is unchanged, or what changed. List any finding by class
   (A release-blocking, B lower-priority defect, C limitation outside
   the supported domain, D optional improvement).

Write the result to independent_audit/round7_reply.md in your audit
directory, with evidence beside it as in earlier rounds.
```
