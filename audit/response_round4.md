# Response to the reviewer's fourth round

26 December 2026. Respondent: Claude Fable 5.2, for Jim Pfaendtner.
Reviewer's document: `independent_audit/round4_reply.md` in the audit clone
(read only; nothing there was changed).

## 1. Status

**Update, same day.** Jim Pfaendtner read this response and decided:
version 0.3.0 with the migration table of Sect. 6; refusal of an ambiguous
pairing (Sect. 3, item 1) stays; legacy Psi4 libraries stay acceptable on
explicit request only; commit and push now, before the reviewer's fifth
round; the transition-state computation of Sect. 8 B is left open and set
aside. The version was then set to 0.3.0 in `pyproject.toml`,
`src/hr1d/__init__.py` and `CITATION.cff`, and the tree was committed. The
rest of this section, and "uncommitted" wherever it appears below,
describe the state before that. `audit/evidence/round5/end_state.txt` holds
the hashes of the files as committed, apart from itself.

**None of the corrections described here has been tested by the reviewer.**
They are in the author's checkout, uncommitted, on HEAD
`41b1f093c50c72c31dcfbdf6b51939488e0c9f8e`. Nothing was committed or
pushed. No electronic-structure calculation was run, nothing was installed
and no external service was used.

At the start of this round the checkout was the tree the reviewer examined
in round 4: all 1,256 entries of its inventory
(`results/round4/current/patched.json` in the audit clone) matched by
SHA-256. The starting HEAD, `git status` and the hashes of 540 files are in
`audit/evidence/round5/start_state.txt`.

From this round on two assessments are kept apart, as the reviewer proposed
and Jim Pfaendtner decided: the reliability of the software, and the
reproduction of the 2007 paper. This response is almost entirely about the
first. Nothing in it changes a scientific result, and Sect. 8 lists the
scientific questions separately.

**Outcome in one paragraph.** Every software counterexample of the
reviewer's round 4 that I tried was reproduced on the unchanged tree; I
found no claim of the reviewer's that was wrong. Forty tests were written
before any correction; 39 fail on the unchanged tree (31 by showing the
behaviour, 8 only because a function, key or option did not exist). After
the corrections the suite gives 106 passed with the local Gaussian logs and
104 passed, 2 skipped without them. Two consecutive regeneration runs pass
the gate; every stored example and data file is byte-identical; 14 of 581
example values moved in the last binary digit (at most 7.1 × 10⁻¹⁵), which
is explained in Sect. 5. Where I depart from the reviewer's proposals is in
Sect. 3; these are choices of policy, not disputes about its evidence.

## 2. The reviewer's claims, one by one

"Before" is the result on the unchanged tree: a test of
`tests/test_review_round5.py` (record:
`audit/evidence/round5/tests_before.txt`) or a line of
`audit/checks/chk5.py` (record: `audit/evidence/round5/chk5_before.out`).
"After": the same test passes (`tests_after_with_logs.txt`) and
`audit/checks/chk5.out`. "API" in the Before column marks a test that
failed only because something did not exist yet; the behaviour is then
shown by another test or by `chk5`.

### 2.1 Library provenance and rebuild

| # | Reviewer's claim | Assessment | Before | Correction | After |
|---|---|---|---|---|---|
| L1 | Metadata and request altered to 60° over 30° scans: a "60°" species with 30° arrays | Confirmed, on made-up records of both backends and on the real entry C | "a species was returned for a 60-degree request from 30-degree records" (both backends); real entry: see L10 | `_examine` reads every source record before a build and compares the scan's own step and count with `meta.json`; one full turn in equal steps is required | refused: "was scanned in steps of 30 deg, meta.json says 60 deg" |
| L1b | (mine, same family) A scan of another dihedral under the rotor's file name | Confirmed | species returned | The scanned dihedral in the record must be the rotor's, in either direction of writing | refused |
| L2 | A species collected with `strict=False` after a scan was removed is later served silently with zero rotors | Confirmed | API (`status` key) in the test; shown separately: `ensure` returned the species with zero rotors and no message (`audit/evidence/round5/partial_reuse_before.txt`) | Status `partial` with the list of missing rotors in the provenance record; `ensure` reuses it only with `allow_partial=True` (CLI `--allow-missing`), with a message each time | refused without the option; served with a message with it |
| L3 | Psi4 records in an entry that names Gaussian supply the species; a conflicting Psi4 multiplicity is overwritten | Confirmed | species file returned where `None` was expected | Sources are chosen by the entry's backend; records of the other program in the same entry are a refusal; charge and multiplicity of each record are compared | refused |
| L4 | Method and basis removed (or basis only) from the frequency record, entry described as HF/3-21G: an HF-labelled species | Confirmed for all four fields (method, basis, charge, multiplicity) | species returned with only a mode-overlap warning | A stated field that differs is a refusal even when the other is missing; a missing field makes the entry `unverified` | refused, or `unverified` |
| L5 | A Psi4 scan with a contradictory level is accepted; scans carry no identity | Confirmed | species returned | New Psi4 scans record dihedral, step, method, basis, charge, multiplicity and the SHA-256 of the frequency record they started from; any stated field that differs is a refusal; the first scan energy must equal the frequency record's energy to 10⁻⁹ hartree | refused |
| L6 | Records that do not state their level are treated as if they did | Confirmed | `DID NOT RAISE` | Status `unverified`: refused by default, built only with `accept_unverified=True` (`--accept-unverified`), marked in the record, message at every use, never promoted | as designed |
| L7 | `meta.json` removed, results left, prepared again at 60°: a 30° scan served | Confirmed | `DID NOT RAISE` | `prepare` refuses a directory that holds results but no `meta.json`; `ensure` does not prepare over it | refused: "holds results … but no meta.json" |
| L8 | Empty source map accepted; a JSON list as provenance raises `AttributeError` | Confirmed | `AttributeError: 'list' object has no attribute 'get'` | The record is validated (type, schema, keys, status, the species hash, the expected source inventory); invalid means rebuild from sources or refuse. A species without sources is accepted only on a complete record, with a message | as designed |
| L9 | A stale Psi4 entry reaches the backend import during recovery; "rebuilt" announced before a failed rebuild; an edited species is overwritten | Confirmed, with the backend replaced by a function that fails if called | `DID NOT RAISE` (the backend was reached); `0 == 1` (no copy kept) | The backend runs only for an entry with no results at all; otherwise `ensure` raises "no calculation is started". The message follows a successful build. A `species.json` whose hash the record does not know is kept as `species.replaced-<12 hex>.json` | as designed |
| L10 | Real entry C: asking for all rotors (`skip_rotors=()`) is refused because the regenerated numbering differs | Confirmed with the local logs | `ValueError … different settings … 'rotors'` | Rotor selections are compared as chemical bonds: the stored structure is mapped onto the SMILES by connectivity, and rotors by symmetry class of the bond. If the mapping fails the entry is refused, not guessed | all three real entries: accepted, `verified`, rebuilt `species.json` byte-identical; the 60° alteration of L1 refused (`test_library_real_gaussian_entries`) |
| L11 | `B3LYP/6-31G(d,p)` is read as basis `6-31g(d` | Confirmed | `('b3lyp', '6-31g(d') == ('b3lyp', '6-31g(d,p)')` | The route is split outside parentheses only. A route that cannot be read gives no level, hence `unverified` | passes, with `6-311+G(2d,p)`, a route with options before the level, and an unreadable route |

### 2.2 Scan restart (`qm/driver.py`, stub in place of the optimiser)

| # | Reviewer's claim | Assessment | Before | Correction | After |
|---|---|---|---|---|---|
| S1 | A NaN in the last stored coordinate or energy still allows continuation | Confirmed | `DID NOT RAISE` | Every stored point: angle, finite energy, coordinates of the right shape and finite | refused |
| S2 | A complete file with all relative energies replaced by 42 is returned | Confirmed | same test | `relative_kcal` must follow from the point energies to 10⁻⁶ kcal/mol | refused |
| S3 | `n_steps=0` expands to a whole turn | Confirmed | `DID NOT RAISE` | Only `None` means "derive from the step"; otherwise a positive whole number; a step that does not divide 360° needs an explicit count | refused |
| S4 | Two independent frozen bonds in another order: refused | Confirmed | `ValueError … 'frozen_distances'` | Constraint lists are compared as sets; the atom order inside one constraint is kept, so the orientation of a dihedral still matters | accepted; a changed constraint still refused |
| S5 | An unrecorded legacy optimiser option is unknown, not empty | Confirmed | `DID NOT RAISE` | A file without the `extra` or `hessian_sha256` keys: returned as it is if complete; continued only with `accept_unknown_legacy=True`, and then marked | as designed |
| S6 | A different Hessian file is accepted | Confirmed (disclosed in the last response) | API (`hessian_sha256`) | The SHA-256 of the supplied Hessian, or its absence, is part of the scan's identity | refused |
| S7 | Keep: forward and reverse continuation, case-insensitive level, the 76 stored scans | Kept | — | — | `test_stored_scans_still_pass_the_restart_checks` (all 76, zero optimiser calls) and the continuation tests of round 4 pass unchanged |

### 2.3 Modes and the `Rotor` interface

| # | Reviewer's claim | Assessment | Before | Correction | After |
|---|---|---|---|---|---|
| M1 | A request of 1.0 with modes 0.96875 and 1.03125: S depends on the list order (its species: 64.820040 and 64.944280; at 100: 55.748100 and 55.749319) | Confirmed with my own rotor and species: 49.916928 and 50.041168; 40.844988 and 40.846207. The differences, 0.124240 and 0.001219, equal the reviewer's, and the first is R ln(1.03125/0.96875) = 0.124241 in the classical limit | `DID NOT RAISE`; `chk5` B | All assignments of smallest total difference are enumerated; if they remove different sets of frequencies the input is refused and asks for `mode` (position in the list, from 1) | refused in either order; with `mode` each value is obtained in either order (`chk5.out` B) |
| M2 | Interchanging identical copies is harmless and must stay allowed | Agreed | — | A tie between identical values is not an ambiguity | `[300, 300]` with two requests of 300 accepted |
| M3 | `[1, 100]` reversed in place: S changes (its case 55.748710 → 64.881189) | Confirmed: in my case 49.978077 became 40.845597 | `40.8456 == 49.9781` | The assignment is made again whenever the frequency list or a rotor's `frequency` or `mode` differs from what it was made for | 49.978077 before and after (`chk5.out` C) |
| M4 | `Rotor((1,2),1,potential,None,None,100.,5.)` no longer works | Confirmed | `(100.0, 5.0, None, None) == (None, 100.0, 5.0, 'kcal/mol')` | Field order as before round 3 (`axis, sigma, potential, scan, top, frequency, inertia, n_inertia, label, free_rotor_below`), then `scan_unit`, `mode`; the three working fields are no longer arguments | passes |

### 2.4 Numerical and validation findings

| # | Reviewer's claim | Assessment | Before | Correction | After |
|---|---|---|---|---|---|
| N1 | The species reader filters `f > 0` first: NaN, −inf and 0 vanish, +inf fails | Confirmed | `DID NOT RAISE` | Every entry must be a finite, non-zero number; then finite negative entries (the imaginary mode, as −406.16 in `species_TSB.json`) are left out | refused; the stored transition-state file loads as before |
| N2 | `harmonic_oscillator` returns NaN for invalid frequencies; a NaN Wigner frequency gives a NaN rate | Confirmed | `DID NOT RAISE` (three tests) | Both functions and `Reaction` validate frequency, temperature and scale factors | refused |
| N3 | Ladder 0…11 900 cm⁻¹ at 298.15 K shifted by 745 kT: S = 4.841997 instead of 3.454317, then refusal at 746 kT | Confirmed to the digit; also 3.869907 at 744 kT | `chk5_before.out` A | S, Cv and E from levels relative to the lowest, with central moments; ln q carried instead of q | 3.454317 and Cv 1.949085 at every shift up to 5000 kT |
| N4 | Near-equal masses: the warning says 5 was returned while 8 is | Confirmed: for the named top heavier by 10⁻⁸ u the value returned is 0.869694 and the old text gave 0.9481 as returned | `chk5_before.out` D | The message is built from the branch that chose the axis; it gives both candidates and which is returned. The value is unchanged | `chk5.out` D |
| N5 | Kp is dimensionless; `bar^-1` is a pressure scale, not a unit; `bar^dn` in a docstring | Agreed | `'dimensionless' in 'bar^-1'` fails | Label "dimensionless (p0 = 1 bar)"; a numeric `p0_bar` beside it; docstrings corrected; the balance line names its temperature | passes |
| N6 | Envelope: the same interior angle missing in both scans, a 0.4° displacement, a reverse energy vector one short (false gap +3.945003) | Confirmed to the digit | `chk5_before.out` E | Both scans must be one-dimensional, of equal length, with one energy per angle, on exactly 0…360° and 0…−360° in the scan step | all three refused; the intact pair gives +1.963794 and +1.963802 as before |
| N7 | `table1_fig5_methods.py` falls back to a forward-only row if the reverse file is absent | Confirmed by reading and by test | API (`reverse_scan`) | The reverse record is named in `scan_merge.REVERSE_OF` for the one level concerned and is required; other levels have none and need none | the script stops; the exception stays limited to `C_hf_321g_r43_s30` |
| N8 | Gate: a baseline with values and an error, an extra file with a null digest, Boolean measurements pass | Confirmed | `('values and an error together', 'accepted')` | States are checked for shape before comparison: no `error` key anywhere, digests are strings, numbers are not Booleans, exit status is the integer 0 | refused; clean and within-tolerance states still exit 0 |

## 3. Where I depart from the reviewer's proposals

These are differences of policy. In no case do I dispute the reviewer's
measurements.

1. **Ambiguous pairing: refused, not ranked.** The reviewer allowed either
   an explicit mode or a flagged, reproducible rule. I chose refusal. Any
   rule (lower frequency, first in the list) would silently fix a number
   that differs by 0.124 cal/mol K in the reviewer's example, with no
   physical reason behind the choice. The cost is that an input which used
   to run now stops; it stops only when two different sets of frequencies
   fit equally, within 10⁻⁹ cm⁻¹ in total difference.
2. **Entries of unknown identity: refused in place, not quarantined.** The
   reviewer suggested quarantine or a new name. The library does not move
   or rename a user's result files; it refuses and says why. The one file
   it does set aside is a `species.json` it is about to replace.
3. **Gaussian scans are not bound to their frequency job.** The reviewer
   asked that each scan be tied to its frequency calculation. For Psi4
   records that is now done by hash. A Gaussian log carries no reference to
   another job, so for Gaussian the comparison is of what each log states:
   level (route), charge, multiplicity, atom order, scanned dihedral, step
   and count. A scan at the right level from a different starting
   structure of the same molecule would pass. This is a stated limit, not
   a claim of verification.
4. **Harmonic oscillator: original arithmetic kept in the normal range.**
   The reviewer asked for stable log-domain thermodynamics. For rotor
   levels that is done. For the harmonic oscillator I kept the original
   expressions wherever they are finite and added stable forms only where
   an intermediate overflowed or underflowed, so that the thousands of
   oscillator terms behind the stored values stay bit-identical. The
   quantitative effect of the rotor change is in Sect. 5.
5. **Complete legacy scan files are accepted without acknowledgement.** An
   acknowledgement is needed to add points to them, not to read them:
   reading a complete file runs nothing, and the reviewer asked that all 76
   stored scans remain accepted.
6. **Aliases** (6-31G* for 6-31G(d); ub3lyp for b3lyp) are not recognised.
   The reviewer agreed that an equivalence table can wait. Such names count
   as different, which errs towards refusal.

On the reviewer's reading of the round-4 "before" record (13 behavioural
failures, 2 presentational, 1 that never reached its assertion, 3 missing
modules): accepted as stated. For this round I give the same split myself:
of 39 failures, 8 are of that weaker kind (three `KeyError: 'status'`, one
`KeyError: 'hessian_sha256'`, one unknown keyword `mode`, one missing
attribute `lnq`, one message in the old format, one missing function
`reverse_scan`).

## 4. Earlier tests that were changed

Four tests of `tests/test_review_round4.py` and the fixture they share.
No tolerance was relaxed and no reference value altered.

| Test | Change | Reason |
|---|---|---|
| fixture `_fake_sources`, new helper `_rebind` | The made-up Psi4 records now carry charge and the scan identity, as the backend writes them | Without it every made-up entry would be `unverified` |
| `test_library_refuses_what_it_cannot_verify` | The edit to the frequency record changes a frequency instead of the energy, and the scans are bound again | Changing the energy now (correctly) breaks the tie between scan and frequency record, which is a different refusal from the one the test is about |
| `test_library_collect_checks_the_level_recorded_in_the_source_records` | Scans bound again after the record is rewritten | Same |
| `test_standard_pressure_is_read_validated_and_labelled` | Asserts "1 bar" in the label instead of `bar^-1` | N5 |
| `test_rotor_levels_that_cannot_be_represented_are_refused…` → `test_rotor_levels_far_above_the_energy_zero_do_not_give_minus_infinity` | Expects the unshifted S and Cv and a finite ln q instead of a refusal | N3; the reviewer preferred the stable evaluation |

`tests/test_core.py` and `tests/test_gaussian.py` were not changed in this
round.

## 5. Numerical changes

Stored files: `git status` shows no change under `data/`, `examples/` or
`results/`. After two regeneration passes in a copy, the only regenerated
file under those directories that differs from the checkout is
`results/tables/grid_convergence.md`, in its timing column (0.015, 0.051,
0.202 s against 0.016, 0.052, 0.227 s in the three rows that differ), as in
every earlier round.

Computed values at full precision, unchanged tree against corrected tree
(`audit/checks/chk5_compare.py`,
`audit/evidence/round5/values_compare.txt`):

| Set | Numbers | Identical to the last bit | Largest difference |
|---|---|---|---|
| Reduced moments (three definitions and the two-axis estimate) | 12 | 12 | 0 |
| Reaction example, three temperatures | 69 | 67 | 7.1 × 10⁻¹⁵ (ΔCp at 298.15 K; relative 3 × 10⁻¹⁵) |
| Four species, eight temperatures, with and without rotors | 512 | 500 | 7.1 × 10⁻¹⁵ (Cp of C at 1200 K; relative 1 × 10⁻¹⁶) |

The 14 differences come from one cause, which I checked: the rotor heat
capacity is now Σp(x − ⟨x⟩)² instead of ⟨x²⟩ − ⟨x⟩², and the entropy is
taken from ln z + ⟨x⟩ with x measured from the lowest level. Both are the
same quantity with a different order of floating-point operations. No
printed digit, stored file or gate value changes: ΔH, ΔG and both ln k of
the example are the values of the reviewer's round-4 table, with all
differences from the baseline exactly 0 in both passes
(`audit/evidence/round5/f1_replay.txt`).

## 6. Who is affected by the stricter rules, and a migration note

> *Note added 27 December 2026.* This section was written before the decisions of 26 December 2026: the version was then set to 0.3.0 and committed (`8bbe6cd`). The migration table with the public 0.2.0 as its baseline is in `response_round5.md`, Sect. 6, and replaces the table here. The text below is kept as it was
> written, as a record.

Input that used to run and now stops, or behaves differently:

| Case | What happens now | What to do |
|---|---|---|
| A species file with a zero, NaN, infinite or non-numeric frequency | Error | Correct the file; before, the entry was silently dropped |
| A rotor frequency that fits two different modes equally | Error | Give `"mode": k` in the rotor entry (position in the frequency list, from 1) |
| A library built with the Psi4 backend of an earlier version | Refused as `unverified` | `--accept-unverified` (the entry stays marked), or rerun the calculation |
| A library entry built with `--allow-missing` | Refused as `partial` on later use | Repeat `--allow-missing`; the missing rotors are named each time |
| A library entry whose provenance record is of the round-4 form | Rebuilt from its source records on first use; refused if they are gone | Keep the source records with the entry |
| A library directory with results but no `meta.json` | Refused | Restore the metadata or use a new name |
| A scan file of an earlier version that is to be continued | Refused | `accept_unknown_legacy=True` if the settings are known to be the same; complete files need nothing |
| `n_steps=0`, or a step that does not divide 360° without a count | Error | Give a positive whole count |
| Code that read `Kp_unit` expecting `bar^-1` | Now "dimensionless (p0 = 1 bar)" | Use `p0_bar` for the number |
| Code that relied on `hindered_rotor` raising for far-shifted levels | It now returns the correct values | — |
| Code that passed `Rotor` arguments by position in the round-3/4 order (with `scan_unit` fifth) | The pre-review order is restored | Pass `scan_unit` by keyword |
| The reproduction scripts without `C_hf_321g_r43_s30rev.json` | `table1_fig5_methods.py` stops | The file is in the repository |

**Version.** `pyproject.toml` still says 0.2.0, which is also the version
of the public commit. My recommendation, in line with the reviewer's: 0.3.0
for the first commit that contains the review's code changes, with the
table above as its migration note and provenance schema 2 named in it. A
patch number would understate changes that stop previously accepted input.
I have not changed the version: the release decision is Jim Pfaendtner's.

## 7. Documents (the reviewer's Sect. 5)

| Reviewer's point | Done |
|---|---|
| §4, last paragraph: "two tested fitted potentials" | `MANUSCRIPT.md` Sect. 4: says so, and that unpublished 2007 scans are not excluded |
| §3.3: the sentence about pairs | Replaced: counts of curves there, of levels for Table 1 |
| §3.5: masses for the r.m.s. values | 0.06 and 0.51 (average masses), 0.23 and 0.57 (package masses), as the reviewer's; "identifies nothing about the 2007 calculation" |
| §3.7: "squared" for B2; no universal statement about Hessians | Both changed, also in Sect. 7 |
| §5.4: "up to 2 × 10⁻⁷" | "a few 10⁻⁷ kcal/mol" with the comparators named; gate tolerances stated |
| §5.7: claims beyond the tests | Section rewritten; it states what is tested, what changed, what is not done, and that the list is not complete |
| §§6–7: "every decision"; hash and concealment; 2017 conditional | "documented decisions"; a hash cannot show what was looked at; the 2017 results depend on this work's transcription. Subset dates: not added, because I did not find them recorded separately in the paper-pair files and will not reconstruct them |
| §9: completeness of the public record | States that the reviewer's own record is not in the repository |
| §9.1: attribute unverifiable statements | Session identity, earlier context, what the author read: attributed; remote state not checked by the reviewer |
| §9.2: `41b1f09`; round-4 snapshot | "No package or workflow code changed"; 22 modified and 21 untracked paths; scope of the 1,256-file inventory; untracked files matter for a release |
| §9.4: priority | Rewritten as three lists (original project, reviewer first, respondent first), with the forward Ea difference and the first entropy inversion (46.730956591) credited to the reviewer, the reverse-direction consequence and the cross-column argument to the respondent, the latter accepted conditionally; "every counterexample" removed |
| §9.4: cosine periods | Both controls given: onefold 12.793899 and 11.821183, threefold 12.793413 and 11.819393; I computed all four (`chk5.out` F: 12.793898892, 11.821183461, 12.793413143, 11.819393023), equal to the reviewer's to the digits it printed |
| §9.4: reproduced against accepted | New paragraph: which of the reviewer's results I recomputed and which I took from its files |
| §§9.5–9.6 | Division of roles for the two-axis option kept; reviewer's assessment restated in two parts; human check with name, date, targets and disagreements |
| `PROVENANCE.md` | "main reproduction" for Psi4; driver claim limited to the main workflow; "constrained saddle searches", character not verified; `chk4`, `chk5` in the inventory and among the users of SI values; what the consistency tests can and cannot detect; restart sentence narrowed |
| `README.md` | Affected committed versions against the corrected working tree; Pa; dimensionless Kp; limits of legacy reuse |
| `AUDIT.md` | Session history qualified at the start; recomputed against read; patch application (step 7a); round 4 and this response; logs local only; "Open" divided into software and science |
| `CLAUDE.md` | Four-round status in two parts; 1 bar by default; what provenance cannot establish; the suite covers specific cases |
| `audit/response_round3.md` | The note "every file … identical" now excepts the response itself |

## 8. What remains

> *Note added 27 December 2026.* This section was written before the decisions of 26 December 2026. Since then the review files have been committed, and the first author has decided not to pursue the constrained transition-state Hessian analysis: "Deferred" below should be read as "not pursued". The unestablished saddle character is a stated limit of the reproduction, not a pending task and not a software defect. The current list of what remains is in `response_round5.md`, Sect. 8. The text below is kept as it was
> written, as a record.

### A. Software corrections still needed

* Everything in Sect. 2 is untested by the reviewer.
* Aliases of method and basis names (Sect. 3, item 6).
* Gaussian scans are not tied to a frequency job (Sect. 3, item 3).
* Provenance protects against accident and mix-up, not against a record
  rewritten together with its provenance file.
* Input paths outside those listed in `MANUSCRIPT.md` Sect. 5.7 are
  untested. After three rounds in which a passing suite was followed by new
  counterexamples twice, I do not claim there are none left.
* The version number and migration note (Sect. 6) are not applied.
* Twenty-odd files of the review are untracked in git; a release has to add
  them deliberately.

### B. New scientific computation needed (not run, not authorised)

* The constrained transition-state analysis at the six final geometries,
  as the reviewer specified it (stationarity with the constraint gradient,
  rigid motions removed, the mass-weighted Hessian of the Lagrangian with
  the constraint-curvature term in the tangent space, one robust negative
  mode aligned with the reaction; then path following). Deferred.
* Frequencies for the other conformers of C; multi-start, reversible
  HF/3-21G scans; full re-optimised transition-state profiles; independent
  1° scans.

### C. Questions that need the 2007 records

The inputs and outputs behind Tables 2 and 3; the zero of the rotor levels;
masses and symmetry conventions; the solver and the code that formatted the
tables; the geometries, torsion definitions and angle maps behind Figs.
4–7.

### D. Questions that cannot be settled from the evidence that exists

Whether a reduced moment near 48 was used for the 4–3 block of Table 2, and
why; which algorithm produced Fig. 7b; the cause of the Fig. 7c profile
difference; the cause of the harmonic Cv anomaly; the cause of the Table 3
offsets. Agreement between the two evaluations on shared inputs does not
bear on any of these.

### E. Decisions for Jim Pfaendtner

1. Version and migration policy (Sect. 6; recommended 0.3.0).
2. Whether refusal is the right policy for an ambiguous pairing of modes
   (Sect. 3, item 1).
3. Whether legacy Psi4 libraries may be accepted on request, as
   implemented, or not at all.
4. Commit and push, and when: before or after the reviewer's fifth round.
5. Whether to run the computation of part B.
6. A check by a human scientist of Figs. 4–7, the Table 1 caption, the
   Table 2 headings and a sample of residuals, recorded with name, date,
   targets and disagreements.
7. Publication of a portable subset of the review record.

## 9. What I did not verify

The reviewer's own numbers for its own test species (its entropies in the
mode table, its 5,832-case permutation check, its 510 moment comparisons,
its 134 reporting cells, its figure digitisations and projections). Where
this response quotes them they are the reviewer's. I did not rerun the
reviewer's scripts and wrote nothing to its clone.

## 10. Files

> *Note added 27 December 2026.* The statements here about untracked files and the version describe the working tree before the commit of version 0.3.0. The text below is kept as it was
> written, as a record.

Changed in this round: `src/hr1d/{species,thermo,reaction,inertia,cli,
smiles,psi4_backend}.py`; `qm/driver.py`; `reproduce/scan_merge.py`,
`reproduce/table1_fig5_methods.py`; `audit/checks/f1_compare.py`;
`tests/test_review_round4.py`; `MANUSCRIPT.md`, `PROVENANCE.md`,
`README.md`, `AUDIT.md`, `CLAUDE.md`, `PROGRESS.md`,
`audit/checks/README.md`, `audit/response_round3.md` (one note).

New: `tests/test_review_round5.py`; `audit/checks/chk5.py`, `chk5.out`,
`chk5_compare.py`; `audit/evidence/round5/` (`start_state.txt`,
`tests_before.txt`, `tests_after_with_logs.txt`,
`tests_after_without_logs.txt`, `chk5_before.out`, `values_compare.txt`,
`f1_replay.txt`, `partial_reuse_before.txt`, `end_state.txt`); this file.

Not changed: everything under `data/`, `examples/`, `results/`,
`experiments/`, `resources/`; `src/hr1d/{fourier,solver,constants,
gaussian}.py`; `pyproject.toml`; the environment files.

Commands:

```bash
python -m pytest -q                                   # 106 passed (104 passed, 2 skipped without data/g16 logs)
python -m pytest -q tests/test_review_round5.py       # 40 passed
python audit/checks/chk5.py                           # compare with audit/checks/chk5.out
bash audit/checks/f1_replay.sh "$(mktemp -d)"         # two passes; RESULT: PASS
```
