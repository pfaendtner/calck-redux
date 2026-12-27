# Independent review: record

This file records an independent review of this repository and what was
done about it. **The review is in progress.** The corrections made after
the reviewer's fourth round are committed as version 0.3.0 (the commit
after `41b1f09`, pushed on the first author's decision before the
reviewer's retest) and have not been retested by the reviewer. Nothing here should be read as "audited
and passed".

From the fourth round on, two assessments are kept apart, at the
reviewer's suggestion and the first author's decision: the reliability of
the software, where the remaining defects can be acted on, and the
reproduction of the 2007 paper, where several discrepancies may never be
resolved without the 2007 records. The "Open" section is divided
accordingly.

## Who and what

- **Reviewer:** OpenAI Codex, commissioned by Jim Pfaendtner, working in a
  separate clone of the public repository with the published paper and its
  Supplementary Information. It was asked for an adversarial scientific and
  computational review. Model and session identifiers of the reviewer are
  not recorded in this repository.
- **Respondent:** Claude Fable 5.2 (Anthropic) in Claude Code, the model
  that produced the repository, in a new session that had not seen the
  review (the respondent's own statement; the reviewer cannot verify
  another session's identity or context). It was told to treat each finding as a claim to test, to defend
  nothing, and to change nothing until the first author had read the
  response.
- **Decisions:** Jim Pfaendtner. His instructions at each step are
  summarised in the timeline; the conversations themselves are not in the
  repository.

The reviewer's own files (reports, criteria, scripts, logs, digitised
figures, page images of the paper) are in its clone under
`independent_audit/` and are not copied here; they include the publisher's
PDFs. Whether to publish them, or a portable subset, is undecided.

## Versions and sequence

| Step | Date (2026) | Version | What happened |
|---|---|---|---|
| 1 | 26 Dec | `5ead24c` | Round 1 review. The reviewer reconstructed the paper and SI and set quantitative criteria before examining the implementation and results; its technical assessment preceded its reading of the manuscript. Twelve findings, F1–F12. No new quantum chemistry. |
| 2 | 26 Dec | `5ead24c` | Respondent confirmed that the reviewer's clone, this checkout and `origin/main` were at the same commit, and tested each finding in a scratch copy and read-only. No file changed. Response: `audit/response_round1.md`; checks: `audit/checks/chk1.py`, `chk2.py`. Instruction in force: do not modify, commit or push; inexpensive calculations only. |
| 3 | 26 Dec | → `41b1f09` | The first author read the response and asked for the text errors to be corrected, this record to be kept, and the reviewer to be asked for comments. Documents only; committed and pushed on his instruction. |
| 4 | 26 Dec | `41b1f09` | Round 2 review, informed by the response (`independent_audit/round2_reply.md` in the reviewer's clone). Decision: major revision still appropriate. All 134 cells of its manuscript cell check now pass rounding (131 before); that check covers reporting, not agreement with the 2007 study. |
| 5 | 26 Dec | working tree on `41b1f09`, uncommitted | Round 3. Instruction: test the round-2 findings as claims; correct software, tests and documents locally; no commits, pushes, installs, external services or new quantum chemistry; leave everything for review and for the reviewer's retest. Response: `audit/response_round2.md`. |
| 6 | 26 Dec | that working tree, as a snapshot recorded by the reviewer (base `41b1f09`, 20 modified and 11 new files, 1,246 content hashes) | Round 3 review (`independent_audit/round3_reply.md`). F1 closed for the snapshot (its own runner: two consecutive passes and a first run without `examples/`; nine example files and all values identical). Two-axis calculation verified against a separate formula; existing definitions and defaults unchanged. F8–F10 partly resolved: new counterexamples (library returns a species made at another level, scale or rotor choice; scan resumed under changed constraints or start; order-dependent pairing of close frequencies and subtraction of the requested value; unit of scan arrays ignored; sign lost in the printed balance; pressure in a file ignored; non-finite input at several entry points). Two new errors in the revised text (free-rotor unit history reversed; Fig. 5 maximum). Decision: F1 and the added option accepted for the snapshot; major revision retained for the study and software claims; the 2007 study a partial reproduction under its original criteria. |
| 7 | 26 Dec | proposed patch on that snapshot (not applied to the checkout until the first author has read it) | Response to round 3. Instruction: test the reviewer's statements as claims; write failing controls first; keep the F1 workflow, the numerical defaults and the separately named option; separate behaviour from documentation; no new electronic jobs, installs, external services, commits or pushes; return a subclaim table, a proposed diff and the open decisions before applying anything. Response: `audit/response_round3.md`. |
| 7a | 26 Dec | the checkout | The first author read the response and had the patch applied. The patched files in the checkout are identical to the tested copy, except `audit/response_round3.md`, which received a six-line note saying so. |
| 8 | 26 Dec | the checkout with the patch: HEAD `41b1f09`, 22 modified and 21 untracked paths; hashes and modes of 1,256 files recorded by the reviewer (local logs included; `play/`, git metadata and caches left out) | Round 4 review (`independent_audit/round4_reply.md`). Confirmed: 66 tests (65 and one skipped without logs); 19 of the 21 round-4 controls fail on its round-3 snapshot; two regeneration passes with every example file and value identical; 510 inertia comparisons; 134 reporting cells; the gate's exit statuses. F1 stays closed. Most round-3 cases fixed. Three issues before the package is relied on for new data: a rebuilt library species can carry a false description of its source; a scan can be continued from a non-finite point; equally good mode assignments give different entropies with the order of the list, and the scan unit broke a positional constructor call. Further cases in its Sects. 2–4 and 6; document points in its Sect. 5. The difference in the free-rotor control explained (onefold against threefold cosine). Decision: major revision for general software claims; substantial partial reproduction of the paper. |
| 9 | 26 Dec | working tree on `41b1f09`, uncommitted | Response to round 4. Instruction: work in the checkout, record its state first, test each finding as a claim, write failing tests before the corrections, keep the physical model, defaults, inertia definitions, two-axis option and stored results; no new electronic structure, installs, external services, commits or pushes. Response: `audit/response_round4.md`. |
| 9a | 26 Dec | → version 0.3.0, the commit after `41b1f09` | The first author read the response and decided: version 0.3.0 with the migration table of the response; refusal of an ambiguous pairing of modes; legacy Psi4 libraries accepted only on explicit request and marked; commit and push now, before the retest; the transition-state Hessian computation left open and set aside. The commit holds the corrections of rounds 2 to 4 of the review, which until then existed only as an uncommitted working tree. |
| 10 | pending | — | Reviewer's retest of step 9, on the committed version. |

The reviewer's local file digests support change detection between its
rounds. They do not authenticate times independently and are not a public
preregistration of its criteria.

## What kind of evidence each side produced

Three kinds of check appear in this record and are not interchangeable:

1. **Replays** of this repository's own scripts and workflows (same code,
   same stored inputs).
2. **Independent calculations** of the same quantity with different code
   (the reviewer's Fourier and spectral programs; this work's `hr1d`).
3. **Recovery of original data** (the reviewer's digitisation of the
   paper's figures).

Both sides start from the same published paper, the same SI and largely the
same stored electronic-structure data. Agreement between them is agreement
of two calculations on shared inputs. It says nothing independent about
what was done in 2007.

## Findings, by subclaim

Columns: what the reviewer claimed; how the respondent tested it; where the
text or code was revised; what objection or limit remains; what would
close it. "M", "P" are `MANUSCRIPT.md` and `PROVENANCE.md` in the round-3
working tree. Full detail, with line numbers and commands, is in
`audit/response_round2.md`.

| # | Claim (reviewer) | Respondent's test | Revised | Remaining | Would close it |
|---|---|---|---|---|---|
| F1 | `run_all.sh` deletes the product's electronic energy; `hr1d reaction` then reports ΔG wrong by 676 000 kcal/mol; a second run fails | Reproduced twice (rounds 1 and 3), `audit/evidence/f1_replay.txt` | Code: `build_examples.py`, `run_all.sh`, `species.py`, `reaction.py`, `cli.py`; tests; M 5.4, P 4, README | Not retested by the reviewer | Reviewer's two-pass replay on the corrected tree |
| F2a | 48 is the I(2,2) of the paper's Fig. 7b | Own inertia calculation with two axes: 47.75 / 48.01 | M 3.4, 3.5, Sect. 4 | Which definition and masses were used in 2007 | 2007 inputs |
| F2b | Round-1 response overstated: "reproduces every printed entry"; `chk1.py` counted a 0.015 tolerance, not exact print, and never tested 48.0 | Confirmed; exact counts recomputed (`chk3.py`): 5 of 20 triples at 48.0 | M Summary, 3.4, Sect. 4, Sect. 7 | None on the numbers | — |
| F2c | History not established: inputs of Table 2 unknown | Agreed | M 3.4 (wording), Sect. 7 | Inherent | 2007 inputs |
| F2d | Fig. 7c: no rigid relabelling of the angle explains the 2–3 profile | Not repeated (needs the reviewer's digitisation); one supporting number checked | M 3.5 | Depends on the reviewer's digitisation | 2007 geometries, or a second digitisation |
| F3 | Impossible harmonic "Cv" entries; cause not established | Entropy-only inversion repeated: 46.731 cm⁻¹ predicts all five anomalous values | M Sect. 4 item 2, Summary | Multiplier chosen after the fact; cause unknown | 2007 code |
| F4 | Tables 2 and 3 inconsistent under shared inputs | Bounds recomputed with rounding, all four step sizes | M 3.5 | Cause unknown | 2007 inputs |
| F4b | "Constant factor" overstated; S column has no common factor | Row-by-row inversion with rounding intervals | M 3.5, Summary, Sect. 4 item 6 | Cause unknown | 2007 inputs |
| F5a | Table 1: 0.10, not 0.08; six of eight within 0.08 | Unrounded recomputation: 6 of 8 (round 1 said seven, from rounded values) | M Summary, 3.3 | — | — |
| F5b | Fig. 5 curves not established; conformer set; HF/3-21G branches | Conformer energies recounted; branch wording corrected; Fig. 5 comparison not repeated | M 3.1, 3.3 | Fig. 5 comparison rests on the reviewer's digitisation; seven conformers without frequencies | Frequencies for the other conformers; multi-start HF scans |
| F6 | No evidence of saddle character at the re-optimised points; "six frequency jobs would settle it" is wrong | Local logs re-read: one Hessian per run, before the first step (`audit/evidence/ts_reopt_start_hessian.txt`) | M 3.7, Sect. 7 | Saddle character and connectivity unverified | New computation (see below) |
| F7 | 0.06 understated; "no visible effect" unquantified; scope | Recomputed: 0.064 (fits), 0.076 / 0.132 (SI fit against 5° points); S, E, Cv differences tabulated | M Summary, 3.4, 3.6 | 1° scans not run | 1° scans |
| F8a | Reaction example misdescribed; identities need conditions | Rotor counts, Ea against slope (five-point derivative), unequal path degeneracies | M 5.4, README; code and tests | Not retested | Reviewer's retest |
| F8b | Free-rotor switch depends on the energy unit | Reproduced: correct for potentials in kcal/mol, wrong for kJ/mol and cm⁻¹ (free 13.896 against hindered 12.793; `chk4.py`). The round-2 response and M 5.7 had the direction reversed; found by the reviewer in round 3 | Code: `species.py`; tests; M 5.7 | Corrected switch confirmed by the reviewer; scan arrays still ignored their unit (round 3), corrected in step 7 | Reviewer's retest of step 7 |
| F9 | Invalid inputs accepted | The cases of rounds 1 and 2 reproduced (`chk2.out`), then refused or flagged; round 3 found further cases (table below) | Code: `thermo.py`, `fourier.py`, `species.py`, `reaction.py`, `qm/driver.py`, `smiles.py`; tests; M 5.7 | Two minor items not changed (equal-mass tops in I(2,2); levels not recomputed after a moment is changed) | Decision |
| F10 | SI use, regeneration recipe, Gaussian logs, cost boundaries | Recipe read against the scripts; restart logic tested without jobs; ledgers re-added | P 1, 4, 5, 6, 8; M 1, 5.6, 8; queue scripts | Recipe not executed end to end; Gaussian logs not public | A clean rebuild (about 94 core-hours); the logs |
| F11 | Paper-pair: denominators, exclusions, alternatives, sensitivity | Recounted: 89 / 93 of 100; mean abs. over all 100 = 0.42 kJ/mol; alternative-barrier residuals not repeated | M Sect. 6 | Reviewer has not seen the original Table S1 | Table S1 |
| F12 | Rounding and wording slips | Checked against stored tables | M (several) | — | — |

Counts of "agreed" findings are not used here as a measure of anything:
several findings mix agreed and qualified parts, and agreement does not
measure accuracy or closure.

## What each side found or corrected

The lists below cover rounds 1 and 2. Round 3 is in the next section.

**Found by the reviewer, missed by this work:** the Fig. 7b value; the
regeneration defect; that nothing in the repository supported the saddle
character of the re-optimised transition-state points (the respondent then
identified the quoted imaginary frequencies, from local logs, as those of
the starting geometries); the cross-table inconsistency of Tables 2 and 3,
which needs no calculation from this work; several statements of agreement
contradicted by this work's own tables; the unit dependence of the
free-rotor switch; the identity hidden in the detailed-balance check.

**Added by the respondent (its own calculations, `audit/checks/`):** the
Cv(200 K) test of the 48 hypothesis; the ground-reference factors for
Table 3; the larger reverse-direction Ea difference and the printed digit
it changes; the starting-geometry frequencies read from the local outputs.
Numerical detail added to observations the reviewer had already made, not
new observations: the 2–3 block failing with a high moment (the reviewer's
first matrix, criterion C6, records it) and the row-by-row inversion of
Table 3 (made by both sides independently).

**Errors of the respondent found by the reviewer in round 2:** "reproduces
every printed entry" for a 0.015 tolerance, and a check script that never
tested 48.0 and did not use its exact-rounding test; "constant" for the
implied moments from S; "seven of eight" within 0.08 (six); "six frequency
jobs would settle it".

**Corrections by the reviewer to its own round 1:** it withdrew "removes
independence" for the 46.7 cm⁻¹ argument after repeating the entropy-only
inversion; it corrected its reading of the I(2,1) > I(2,2) > I(2,3)
ordering, which the paper's own figure contradicts at one point.

**Accepted by the reviewer from the response:** the cross-column argument
(as conditional on a multiplier chosen afterwards); that its pass counts are
decisions under its own tolerances; the narrower reading of "SI use".

## Round 3: the reviewer's retest, and the response to it

Evidence of the response: `audit/response_round3.md` (one row per
subclaim), `audit/checks/chk4.py` and its output, `tests/test_review_round4.py`
and `audit/evidence/round4/`.

| Id | Reviewer's round-3 statement | Respondent's test | Outcome in step 7 |
|---|---|---|---|
| F1 | Closed for the snapshot; the replay script's PASS looked at energies only and needed git | Agreed on reading the script | `f1_compare.py` fails on any changed, added or missing file, failed pass or changed rate; replay on the patched copy: pass |
| F8 | Old unit error described the wrong way round | Confirmed from the code of `41b1f09` and `chk4.py` | Text corrected |
| F8 | Scan arrays ignore their unit | Reproduced (control fails before) | Unit applied; unknown unit refused |
| F8 | Printed balance residual has no sign | Reproduced | Signed value printed |
| F8 | Pressure in a species file ignored; non-finite pressures pass; Kp label | Reproduced | Read, validated, labelled |
| F9 | Non-finite external symmetry number, T = 0 for an atom, NaN energy with `--absolute` | Reproduced | Refused |
| F9 | Closure exception applied to every level in the Table 1 script | Confirmed by reading the script | One named record; envelope checks both scans; stored table byte-identical |
| F9 | Pairing of rotors and close frequencies depends on order; requested value subtracted | Reproduced; 0.095062 cal/mol K for the stress case (`chk4.py`) | Paired for all rotors together; matched oscillator removed; stored species unaffected (values equal) |
| F9 | Stale levels after a moment is changed; underflow gives S = −∞; equal-mass tie | Reproduced | Levels recomputed; underflow refused; tie reported, value unchanged |
| F10 | Restart accepts changed constraints, top, start; NaN angle; shorter request; empty file; refuses case-only change | Reproduced with a stub in place of the optimiser | All refused or, for case, accepted; 76 stored scans still accepted |
| F10 | Library returns the old species after the same name is prepared at another level; changed scale, step or rotors; legacy metadata; misdirected index | Reproduced | Provenance record; rebuilt from sources or refused; real Gaussian entries reproduce byte for byte |
| Two-axis | Verified; label and "matches Fig. 7b" too strong | Agreed | Label "two-axis estimate"; text says it approximates the two equilibrium values, with the mass choice |
| F5 | Largest Fig. 5 difference is 2.75, not 0.26 | Confirmed from the reviewer's table (its digitisation; not repeated) | Text corrected |
| F2–F7, F11, F12 | Wording and scope points | Numbers of this work's own tables recomputed (`chk3.py`, `chk4.py`); the reviewer's figure comparisons, projections and residuals read from its results and not repeated (list in `audit/response_round3.md`, Sect. 5) | Text corrected; list in the response |
| F6 | Starting Hessians confirmed from the local logs; projections; final points still unverified | Frequencies agree with `audit/evidence/ts_reopt_start_hessian.txt`; projections not repeated | Text updated; no claim about the final points |

Errors of the respondent found by the reviewer in round 3: the reversed
unit history; the Fig. 5 maximum; `inertia.py` missing from the list of
changed files; "to the digits given" where two results differ in the last
digits because of different inputs; "each" invalid input refused, where
further cases existed; "timing only" for a table whose residuals can also
change. Corrections by the reviewer to its own earlier rounds: the citation
of `build_examples.py` as a place where published moments enter; the
moments used in its step-size script, which it had not stated.

## Round 4: the reviewer's retest, and the response to it

Evidence of the response: `audit/response_round4.md` (one row per
subclaim), `tests/test_review_round5.py` (written first),
`audit/checks/chk5.py` and its output, and `audit/evidence/round5/`. None
of the corrections in this section has been retested by the reviewer.

| Area | Reviewer's round-4 statement | Respondent's test | Outcome in step 9 |
|---|---|---|---|
| Library | Metadata and request altered to 60° return the real 30° scans | Reproduced, on made-up records of both backends and on the local Gaussian logs | Source records compared with the entry before a build (level, charge, multiplicity, atoms, scanned dihedral, step, full turn); contradiction refused |
| Library | A species collected with a rotor left harmonic is reused silently | Reproduced | Status "partial" in the provenance record; reused only with the option repeated, with a message |
| Library | Psi4 records used in a Gaussian entry; conflicting multiplicity overwritten | Reproduced | Sources chosen by the entry's backend; the other kind present is a refusal; state compared |
| Library | Missing method or basis accepted; Psi4 scans carry no identity | Reproduced | Status "unverified", built only on request and never promoted; new Psi4 scans name their frequency record, level, state, dihedral and step |
| Library | Metadata removed, results left, entry prepared again | Reproduced | Refused |
| Library | Empty or malformed provenance | Reproduced (the list caused an exception) | Record validated; rebuilt from sources or refused |
| Library | Recovery reaches the backend; "rebuilt" announced before a failed rebuild; edited species overwritten | Reproduced with the backend replaced by a function that fails if called | No calculation for an entry that holds results; message after success only; a file this program did not write is kept under another name |
| Library | Asking for all rotors refused on the real entry C (atom numbering); `6-31G(d,p)` cut at the comma | Reproduced | Rotors compared as chemical bonds; route read with parentheses |
| Scans | Continuation from a NaN coordinate or energy; relative energies replaced by 42 returned | Reproduced with a stub | Every stored point and the derived energies checked |
| Scans | Zero steps means a whole turn; reordered independent constraints refused; legacy options unknown; other Hessian accepted | Reproduced | Count must be a positive whole number; constraints compared as sets; unknown legacy settings need an acknowledgement to continue; Hessian compared by hash. The 76 stored scans still accepted |
| Modes | Equally good assignments remove different oscillators with the order of the list (0.124 cal/mol K) | Reproduced; the difference is R ln(1.03125/0.96875) (`chk5.py` B) | Refused unless the mode is named by position; identical copies are not an ambiguity |
| Modes | List reversed in place leaves a stale assignment | Reproduced (`chk5.py` C) | Assignment made again when the list or a rotor's request changes |
| API | `scan_unit` shifted the positional arguments of `Rotor` | Reproduced | Old order restored; new fields after it; working storage out of the initialiser |
| Numerics | Non-numeric frequencies dropped on reading; `harmonic_oscillator` and `wigner` return NaN | Reproduced | Validated first; only a finite negative entry (the imaginary mode) is left out |
| Numerics | S of a rotor wrong at a shift of 745 kT, before the refusal at 746 | Reproduced: 4.841997 against 3.454317 (`chk5.py` A) | Computed from relative levels and central moments; 14 of 581 stored example values change in the last binary digit |
| Numerics | Near a tie the I(2,2) warning names the wrong value | Reproduced (`chk5.py` D) | Message built from the branch that chose the axis; value unchanged |
| Labels | Kp given a pressure unit | Agreed | "dimensionless (p0 = … bar)" |
| Envelope | Same interior angle missing in both scans, a 0.4° displacement and a short energy vector accepted (false gap +3.945003); forward-only fallback if the reverse file is absent | Reproduced (`chk5.py` E) | Complete expected grid required; the reverse record is required for the published row |
| Gate | A state with values and an error, a file without a digest, Boolean measurements pass | Reproduced | Refused |
| Documents | Points of its Sect. 5 | Read against the files | Text corrected; list in the response |

Changed in step 9 that was not asked for: nothing in the physical model,
the defaults or the stored data. Earlier tests changed: four and their shared fixture, listed
with reasons in the response.

Errors of the respondent found by the reviewer in round 4: the claims of
`MANUSCRIPT.md` Sect. 5.7 that went beyond the tests; three credits in
Sect. 9.4 (the forward Ea difference and the first inversion of the
harmonic entropies were the reviewer's; "every counterexample"); the
statement that the full review record is in the repository; "every file"
identical after the patch was applied, where the response itself had
received a note. Correction by the reviewer to its own round 3: the period
of the cosine in its free-rotor control, which its table had not stated.

## Changes made

Round 1 follow-up (commit `41b1f09`, documents only): listed in
`audit/response_round1.md`, "Update, same day".

Round 3 (working tree, uncommitted):

- Code: `reproduce/build_examples.py`, `reproduce/run_all.sh`,
  `reproduce/table1_fig5_methods.py` (one flagged exception),
  `src/hr1d/{species,reaction,cli,thermo,fourier,smiles,inertia}.py`
  (`inertia.py` was missing from this list in the version the reviewer
  read),
  `qm/driver.py`, `qm/queue_reopt.sh`, `qm/queue_tsb2.sh`.
- Tests: 14 added to `tests/test_core.py` (45 in all). Eleven fail on the code
  of `41b1f09` (`audit/evidence/new_tests_on_41b1f09.txt`).
- Documents: `MANUSCRIPT.md`, `PROVENANCE.md`, `README.md`, `CLAUDE.md`,
  `PROGRESS.md`, this file.
- New: `audit/response_round2.md`, `audit/checks/chk3.py` (+ output),
  `f1_values.py`, `f1_replay.sh`, `ts_reopt_extract.py`,
  `audit/checks/README.md`, `audit/evidence/`.

- Addition, decided by the first author on 26 Dec after reading the round-3
  report: the two-axis moment (each top about its own parallel axis through
  its own centre of mass) as a separately named option,
  `reduced_moment(..., n="2-two-axis")` and `hr1d inertia --two-axis`. It
  is documented as inferred from the paper's Fig. 7b, not as a definition
  from its text. I(2,1), I(2,2), I(2,3) and all defaults are unchanged.

No stored scientific input or output was edited. No stored example value
changed; `results/` was not regenerated in the checkout. In the
respondent's disposable copies only `grid_convergence.md` differs from the
stored tables, in its timing column in those runs; in the reviewer's runs
its residuals at the 10⁻¹¹ level differ as well. The default physical model and the definitions of the reduced
moments are unchanged. One optional behaviour changed (free-rotor switch,
off by default, unused here).

Step 7 (proposed patch; see `audit/response_round3.md` for the list by
file): 21 controls in `tests/test_review_round4.py`, written first (19
fail on the round-3 snapshot; the two that pass are positive controls); `src/hr1d/{species,thermo,inertia,reaction,
cli,smiles,psi4_backend}.py`; `qm/driver.py`; `reproduce/scan_merge.py`
(new) and `reproduce/table1_fig5_methods.py`; `audit/checks/f1_compare.py`
(new), `f1_replay.sh`, `chk4.py` (new); two existing tests whose positive
control the new library rule supersedes; the documents. Behaviour that can
alter a number is listed in `MANUSCRIPT.md`, Sect. 5.7. Stored inputs,
outputs and example values are unchanged; the two-pass replay passes on
the patched copy.

Negative results kept: the failing replay of `41b1f09`; `chk1.out` and
`chk2.out` as records of the audited code, including the flawed count in
`chk1.py`, which is left as it was.

## Open

Divided as the first author asked after round 4. Software matters can be
acted on; several of the scientific ones cannot be settled without the
2007 records.

### Software

**A. Corrections still needed, or not yet retested**

| Item | State |
|---|---|
| Everything changed in step 9 | Untested by the reviewer |
| Aliases of basis sets and methods (6-31G* and 6-31G(d)) | Not recognised; such names count as different |
| A Gaussian scan is not tied to the frequency job it followed | Gaussian logs carry no such link; level, state, dihedral and grid are compared |
| Records forged together with their provenance file | Out of scope; hashes detect change, not intent |
| Input paths not named in `MANUSCRIPT.md` Sect. 5.7 | Untested; the list there is what has been tested |

**E (software). Decisions for Jim Pfaendtner**

| Item | Options |
|---|---|
| Package version after the behaviour changes | Decided 26 Dec: 0.3.0, with the migration table of `audit/response_round4.md` Sect. 6 |
| Commit and push | Decided 26 Dec: committed and pushed as 0.3.0 before the reviewer's retest; the review files that had been untracked are in that commit |
| Ambiguous pairing of a rotor with two modes | Decided 26 Dec: refused, as implemented |
| Legacy Psi4 libraries | Decided 26 Dec: explicit acceptance with a permanent mark, as implemented |
| Tie in I(2,2) | Named-top convention for an exact tie and both values reported, as implemented and as the reviewer recommends |

### Scientific reproduction

**B. Needs new computation (not run, not authorised)**

| Item | What |
|---|---|
| F6 | The reviewer's specification: at each of the six final constrained transition-state geometries verify ∇E = λ∇g, remove rigid motions, project the mass-weighted Hessian of the Lagrangian, including the constraint-curvature term, into the space tangent to the constraint, and test for one robust negative mode aligned with the intended reaction; then follow the path in both directions. About 15 core-hours is the reviewer's planning figure for the Hessians alone. Deferred. |
| F5–F7 | Frequencies for the other conformers; multi-start, reversible HF/3-21G scans; full re-optimised TS profiles; independent 1° scans. |

**C. Needs the 2007 records**

The inputs and outputs of Tables 2 and 3, the zero of the levels, the
masses and symmetry conventions, the solver and the code that formatted
the tables, and the geometries, torsions and angle maps behind Figs. 4–7.
Separately: the Gaussian 16 logs of the cross-check are local and not
public, and the reviewer has no access to Table S1 of the 2017 paper.

**D. Cannot be settled from the evidence that exists**

Whether a moment near 48 was used in 2007 and why; which algorithm
produced Fig. 7b; the cause of the Fig. 7c difference; the cause of the
harmonic Cv anomaly and of the Table 3 offsets. That Tables 2 and 3
contradict each other on shared inputs is established; why is not.
Agreement on shared inputs cannot show that the sessions were independent,
what was intended in 2007, that the software is generally reliable, or
that a human has validated the work.

**E (science and publication). Decisions for Jim Pfaendtner**

| Item | Options |
|---|---|
| The F6 computation | Decided 26 Dec: not run; the claim about saddle character stays open and the matter is set aside. It is a stated limit of the reproduction (`MANUSCRIPT.md` Sects. 3.7 and 7), not a pending task |
| A check by a human scientist of Figs. 4–7, the Table 1 caption, the Table 2 headings and a sample of residuals | Who and when; the reviewer asks that name, date, targets and disagreements be recorded |
| Publication of the review files | None; this record only; or a portable subset (test cases, manifests, redacted output) without private logs, scratch trees, publisher files and page images |

## For the later description of the process

The description is in `MANUSCRIPT.md`, Sect. 9 (updated after the
reviewer's fourth round; to be updated again after its retest). Points to
keep:

- The reviewer was a different model from a different vendor, in its own
  clone. In round 1 its criteria preceded its examination of the results;
  round 2 was informed by the response.
- The respondent session was not the one that built the project and tested
  each finding before answering (its own statement; the reviewer cannot
  verify another session's identity or context). After round 1 nothing was
  changed until the first author had read the response; after round 2 he
  authorised corrections before the reviewer's retest; after round 3 the
  corrections were prepared as a proposed patch.
- Prompts and session identifiers of both systems are not in the
  repository. The reviewer did not verify the time of the push of
  `41b1f09` remotely.
- Both sides made errors that the other found. They are listed above.
- The critical operational defect was the lost energy (F1). The finding
  that changed the scientific reading most, in the respondent's judgement,
  came from the reviewer reading a figure of the paper that this work had
  compared in one panel only.
- Two reviews by AI systems on shared inputs are neither independent
  molecular data nor a human sign-off.
- A human scientist has not yet checked the source panels, the conventions
  and a sample of residuals directly; the reviewer recommends it.
