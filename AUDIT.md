# Independent review: record

This file records an independent review of this repository and what was
done about it. **The review is finished: in its eleventh round, on
28 December 2026, the reviewer accepted version 0.4.0 at commit
`090e890` for release** (closing record: `audit/acceptance_round11.md`).
The history follows. The corrections made after
the reviewer's fourth round are committed as version 0.3.0 (the commit
after `41b1f09`) and were retested in its fifth round. The corrections
after the fifth round (the first 0.4.0 candidate, uncommitted) were
retested in its sixth round and not accepted for release. The corrections
after the sixth round (the second 0.4.0 candidate, committed locally as
`16a6443` and not pushed) were retested in its seventh round: the named
acceptance controls passed, and the candidate was held because of three
cases outside them. The corrections after the seventh round (the third
0.4.0 candidate, committed locally as `15ce4ff` and not pushed) were
retested in its eighth round: those three cases were found corrected and
the named controls passed, and the candidate was held because of one new
case outside them, in the reading of Gaussian log files that hold several
jobs. The corrections after the eighth round (the fourth 0.4.0 candidate,
committed locally as `b06862f` and not pushed) were retested in its ninth
round: that case was found corrected and the named controls passed, and
the candidate was held because of four new cases outside them, all in the
Gaussian reader. In answer the first author had the reader narrowed to
one calculation per file. The corrections after the ninth round (the
fifth 0.4.0 candidate, committed locally as `1135093` and not pushed)
were retested in its tenth round: the narrowing was accepted, the named
controls passed, and the candidate was held because of three new cases in
edited copies of a real Gaussian log. The first author and the reviewer
then agreed to stabilise 0.4.0: correct those three and defer everything
else to 0.4.1 (`audit/BACKLOG_0.4.1.md`). The corrections after the tenth
round (the sixth 0.4.0 candidate, committed locally as `090e890`) were
retested in its eleventh round and accepted. The acceptance is of that
commit against a fixed list of controls; it does not say that the
software is right for every input, and it does not change the assessment
of the reproduction (a substantial partial reproduction). The release
commit tagged `v0.4.0` adds documentation only to `090e890`, and that
documentation was not reviewed.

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
| 10 | 27 Dec | `8bbe6cd` (version 0.3.0), in the reviewer's own copies | Round 5 review (`independent_audit/round5_reply.md` in the reviewer's audit directory). Confirmed: 106 tests, the 40 new controls, two regeneration passes, 510 inertia comparisons, 134 reporting cells, stored data and results unchanged; most round-4 software findings resolved. Not confirmed: the library's validation. Three new cases ended in a species marked verified (Gaussian scan with a repeated block; frequency record without normal modes; build record with its reasons removed), with further qualifications on non-finite values, backends, cache hits, digests, scan restart, the harmonic oscillator at extreme arguments, the gate, the meaning of `mode`, and the text. Decision: archived workflow passes; library validation to be revised before automatic collection is relied on for new data; reproduction assessment unchanged. |
| 11 | 27 Dec | working tree on `8bbe6cd`, uncommitted; identified by `audit/evidence/round6/end_state.txt` | Response to round 5. Instruction: record the state, test each finding as a claim, write failing tests first, correct software and text locally, no electronic structure, no commit or push; the constrained transition-state Hessian question is settled as a stated limitation. All software findings reproduced; 88 tests (60 fail on 0.3.0), then the corrections; provenance schema 3. Record: `audit/response_round5.md`. |
| 12 | 27 Dec | the working tree of step 11, in the reviewer's own copies | Round 6 review (`independent_audit/round6_reply.md` in the reviewer's audit directory). Confirmed: 207 tests under default and single-thread settings (204 and three skipped without the local logs), two regeneration passes, the value comparisons of step 11, the scan-angle limits on both sides of 0.05°, schema 3 with rebuild or refusal of schema 2. The thread-dependent differences isolated to the `eigvalsh` call. Not accepted for release: three new cases ended in a species marked verified (below). The reproduction assessment is unchanged and kept apart. |
| 13 | 27 Dec | working tree on `8bbe6cd`, uncommitted, version number kept at 0.4.0; identified by `audit/evidence/round7/end_state.txt` | Response to round 6. Instruction: record the state, reproduce each finding before changing code, tests first and run against a preserved copy of the candidate, no electronic structure, no installation, no commit or push, version 0.4.0 retained; nothing designed for the first author's own user test. All findings tested reproduced; 99 tests (70 fail on the candidate), then the corrections. Record: `audit/response_round6.md`. |
| 13a | 27 Dec | → `16a6443` (local commit, not pushed), version 0.4.0 | The first author read the response and had the tree of step 13 committed without change, so that the reviewer could examine an identified state. |
| 14 | 27 Dec | `16a6443`, in the reviewer's own copies; tree identical to `audit/evidence/round7/end_state.txt` | Round 7 review (`independent_audit/round7_reply.md` in the reviewer's audit directory), an acceptance review against the finite list of `audit/response_round6.md`, Sect. 11. Identity and workflow checks W1–W6 and every named control M1–M17 passed, N2 passed, D1 adequate; its own enumeration of 12,738 assignment problems agrees with the algorithm. Release recommendation: hold. Three cases outside the named controls gave a wrong species without a refusal (A1–A3, below); N1 failed as worded; Class B findings; corrections to D2 and D3. The reproduction assessment is unchanged and kept apart. |
| 15 | 27 Dec | working tree on `16a6443`, uncommitted, version number kept at 0.4.0; identified by `audit/evidence/round8/end_state.txt` | Response to round 7. Instruction: address the three blockers; review every Class B item and correct what can safely be corrected in 0.4.0; tests first, run on an untouched copy of `16a6443`; the full acceptance matrix; documents and migration history corrected; no electronic structure, installation, external service, push, tag or release; no widening of the scientific scope; nothing designed for the first author's own user test. All findings tested reproduced; 231 tests (126 fail on the candidate), then the corrections. Record: `audit/response_round7.md`. |
| 15a | 27 Dec | → `15ce4ff` (local commit, not pushed), version 0.4.0 | The first author read the response and had the tree of step 15 committed without change for the reviewer. He asked whether to push as well; pushing was left until a candidate is accepted. |
| 16 | 27 Dec | `15ce4ff`, in the reviewer's own copies; tree identical to `audit/evidence/round8/end_state.txt` (637 hashes and the manifest) | Round 8 review (`independent_audit/round8_reply.md` in the reviewer's audit directory), a second acceptance review against the finite list of `audit/response_round7.md`, Sect. 11, read after the response. The three blockers of round 7 corrected; W1–W6, M1–M20, N1, N2 and D1–D3 passed as named controls. Release recommendation: hold. One new Class A case outside the named controls (Gaussian job boundaries, below); Class B findings; two statements of the response corrected. The five departures of `audit/response_round7.md`, Sect. 5, accepted for 0.4.0. The reproduction assessment is unchanged and kept apart. |
| 17 | 27 Dec | changes on `15ce4ff`, version number kept at 0.4.0; identified by `audit/evidence/round9/end_state.txt`; committed locally as the reviewer's instructions allow, not pushed | Response to round 8. Instruction: correct the job-boundary defect as a whole and not by special cases; review every Class B item; keep the accepted decisions; tests first, run on an untouched copy of `15ce4ff`; own controls beyond the reviewer's; the full acceptance matrix with a new row; documents; no electronic structure, installation, external service, push, tag or release; no widening of scope; nothing designed for the first author's own user test. All findings tested reproduced; 218 tests (129 fail on the candidate), then the corrections. Record: `audit/response_round8.md`. |
| 17a | 27 Dec | → `b06862f` (local commit, not pushed), version 0.4.0 | The tree of step 17, committed for the reviewer. |
| 18 | 27 Dec | `b06862f`, in the reviewer's own copies; tree identical to `audit/evidence/round9/end_state.txt` (667 hashes and the manifest) | Round 9 review (`independent_audit/round9_reply.md` in the reviewer's audit directory), a third acceptance review against the finite list of `audit/response_round8.md`, Sect. 10. Confirmed: identity (W1), 755 tests under both thread settings and 737 with 18 skipped on the committed files (W2), two regeneration passes (W3), 593 values against the parent and 0.3.0 (W4), six real entries and 76 scans (W5), unchanged defaults and inertia definitions (W6); M1 to M20, N1 and N2 pass; the round-8 case corrected in every reported form; the respondent's enumeration reproduced. Decision: hold. Class A (four, all in the Gaussian reader): A1 the wrong one of two structures of one job; A2 a calculation appended without a boundary supplies termination or state; A3 a contradiction across three chained jobs; A4 normal-mode rows taken by position (older than the review's corrections). Class B: a regression in `hr1d rxn` for stored species without source records; a six-line limit on route sections; limits of the reaction-wide check; a wrong description of the earlier fixture in the response; document row D2 in need of corrections. The reviewer asked whether a narrower Gaussian input contract would be a more reliable boundary. |
| 19 | 27 Dec | changes on `b06862f`, version number kept at 0.4.0; identified by `audit/evidence/round10/end_state.txt`; committed locally as the reviewer's instructions allow, not pushed | Response to round 9. The first author, on reading the report: the work on the Gaussian reader had become more complicated than the use of it warrants; narrow the contract. Done: one calculation per file; one route section per job, read whole; the tables of the final evaluation must be one structure; every normal-mode row must name its atom; the reaction command reuses a stored species as a lookup does. Each finding repeated first on an untouched copy of `b06862f`; tests written before the changes; 26 earlier test functions changed to the new rule and one (two cases) removed, all listed. No electronic-structure calculation (`audit/response_round9.md`). |
| 19a | 27 Dec | → `1135093` (local commit, not pushed), version 0.4.0 | The tree of step 19, committed for the reviewer. |
| 20 | 27 Dec | `1135093`, in the reviewer's own copies; tree identical to `audit/evidence/round10/end_state.txt` (701 hashes and the manifest) | Round 10 review (`independent_audit/round10_reply.md` in the reviewer's audit directory), a fourth acceptance review against the finite list of `audit/response_round9.md`, Sect. 10. The decision to read one calculation per file accepted. Confirmed: W1 to W6 (917 tests under both thread settings, 894 and 23 skipped on the committed files; two regeneration passes under each setting; 593 values against the parent and 0.3.0; six real entries and 76 scans; defaults and inertia definitions); the round-9 cases corrected or refused; the classification of the 102 failing tests; the changes to earlier tests reasonable but for one. Decision: hold. Class A (three, in edited copies of the stored log of C): A1 charge, multiplicity or symmetry number read from a title or an archive entry; A2 a fragment of another calculation after the frequencies lends a termination, a state or a symmetry number; A3 the two orientation tables reversed give the geometry in another frame than the modes (a regression of step 19, hidden by a weakened earlier test). Class B: the fit limit at its exact boundary, route indentation, the pair not checked to be Opt then Freq of one run, unresolved level equivalence, an extra displacement row, high-precision vectors not compared, late consent in a reaction, wording. |
| 21 | 27 Dec | changes on `1135093`, version number kept at 0.4.0; identified by `audit/evidence/round11/end_state.txt`; committed locally as the instructions allow, not pushed | Response to round 10, under the agreement of the first author and the reviewer to stabilise the release: the three Class A findings corrected and nothing else; all Class B and D points moved to `audit/BACKLOG_0.4.1.md`; the acceptance list frozen with M26 added and M22, M23 extended. Each finding repeated first on an untouched copy of `1135093`; 38 tests written before the changes; the weakened earlier test restored. No electronic-structure calculation (`audit/response_round10.md`). |
| 21a | 27 Dec | → `090e890` (local commit, not pushed), version 0.4.0 | The tree of step 21, committed for the reviewer. |
| 22 | 28 Dec | `090e890`, in the reviewer's own copies; tree identical to `audit/evidence/round11/end_state.txt` (730 hashes and the manifest) | Round 11, the final acceptance review (`independent_audit/round11_reply.md` in the reviewer's audit directory), on the frozen list. **Decision: accept 0.4.0; release without another correction cycle.** A1, A2 and A3 corrected or refused on the reviewer's files and on its own holdouts; W1 to W6 confirmed; no control weakened; D1 to D3 adequate. Non-blocking: backlog incomplete for three Class D points; three statements worded too broadly. Summary: `audit/acceptance_round11.md`. |
| 23 | 28 Dec | the release commit tagged `v0.4.0`, documentation only on `090e890` | Closing: the acceptance recorded in the documents, the backlog completed, the three statements qualified, `CHANGELOG.md` and the closing record written, release checks run (`audit/evidence/release_0.4.0/`). No source, test, data, script or environment file changed. Not reviewed by the reviewer. |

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
| Numerics | S of a rotor wrong at a shift of 745 kT, before the refusal at 746 | Reproduced: 4.841997 against 3.454317 (`chk5.py` A) | Computed from relative levels and central moments; 14 of 581 stored example values change by at most 7.1 × 10⁻¹⁵ (first described as "in the last binary digit", which round 5 showed to be wrong) |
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

## Round 5: the reviewer's retest of 0.3.0, and the response to it

Evidence of the response: `audit/response_round5.md` (one row per
subclaim), `tests/test_review_round6.py` (written first),
`audit/checks/chk6.py` with its output before and after, and
`audit/evidence/round6/`. The reviewer retested this section in its sixth
round: most of it was confirmed, and the three cases of the next section
were not caught.

| Area | Reviewer's round-5 statement | Respondent's test | Outcome in step 11 |
|---|---|---|---|
| Library, case A | A Gaussian scan with its 60° block replaced by a copy of the 30° block is marked verified; S of C 92.935587 instead of 92.995182. A scan cut after its last point also passes | Reproduced exactly on the local logs (measured deviation 30.0002°; stored scans at most 0.00025253°, corrected in step 13 from "0.00025°", which was slightly low) | Dihedral measured in every printed geometry and compared with the requested grid (0.05°); own geometry and energy for every point; normal termination after the last point. Off the grid: refused. Unfinished: not used |
| Library, case B | Frequency record without normal modes: verified, rotor replaces no oscillator, no warning on reuse; S(300) 58.672011 against 57.247259 | Reproduced exactly | Not built. A mode may be named in `meta.json` (entry then unverified) or the rotor left harmonic on request (partial). An assignment the modes leave open is treated the same; one they contradict is refused |
| Library, case C | Unverified record with its reasons emptied is served without acceptance | Reproduced | The status must follow from the lists; a record that contradicts itself is not used |
| Library, L1, L5 | A step or an energy that is not a number passes the comparisons | Reproduced (a three-point scan verified; NaN energy written to a species) | Every value checked to be a finite number of the right type before it is compared |
| Library, L2, L3 | A scan supplied later and records of the other program added later are not noticed at a lookup; an unknown backend is read as Psi4 | Reproduced | Records re-examined at every lookup; added sources lead to a rebuild; foreign records and unknown backends are refused |
| Library, L8 | Empty text accepted as a file hash | Reproduced | 64 hexadecimal digits required; record, metadata and species file checked against one another |
| Scans, S2, S4 | A missing list of relative energies is accepted; constraints are compared as sorted lists, not sets | Reproduced | The list is derived data: checked when present, rebuilt in the returned record when absent. Behaviour of the comparison kept; text corrected |
| Modes | `mode` counts real frequencies only | Reproduced | Kept; documented with an example and stated in the error message |
| Numerics | Harmonic oscillator: S infinite at hν/kT = 10⁻¹⁷, Cv zero at 400; `True` accepted as a frequency | Reproduced | Stable expressions outside ln 2 ≤ x < 300, unchanged inside; Booleans refused. 4 of 581 stored example values change by 2.8 × 10⁻¹⁴ |
| Numerics | The 14 changed values of round 5 are not "in the last binary digit", and their number depends on thread settings (14 by default, 12 with one thread) | Confirmed exactly. In addition: the same code differs between the two settings in 156 of 581 values, by up to 1.7 × 10⁻¹², all of them values with rotor levels | Text corrected; table in the response |
| Gate | Any text can stand for a digest | Reproduced | SHA-256 format required |
| Documents | The points of its Sect. 7 | Read against the files | Text corrected; list in the response |

Changed in step 11 that was not asked for: provenance schema 3 (records of
0.3.0 are rebuilt from their sources or refused); all warnings of a build
are stored and repeated at a lookup; `hr1d g16` stops on a damaged or
unfinished scan. Nothing in the physical model, the defaults or the stored
data. Earlier tests changed: one assertion and two fixtures, listed with
reasons in the response (Sect. 4).

Errors of the respondent found by the reviewer in round 5: the statement
that no contradiction can pass the library; "in the last binary digit";
"differs only in timing"; the energy-zero statement; 0.57 for 0.5645; the
attribution of its own fixture failure and the "each is a failing test"
claim in `MANUSCRIPT.md` Sect. 9.4; an incomplete migration note.

## Round 6: the reviewer's retest of the first 0.4.0 candidate, and the response to it

Evidence of the response: `audit/response_round6.md` (one row per
finding), `tests/test_review_round7.py` (written first and run against a
preserved copy of the candidate), `audit/checks/chk7.py` with its output
before and after, `audit/checks/chk7_migrate.py`, and
`audit/evidence/round7/`. **None of the corrections in this section has
been retested by the reviewer.** Numbers in the second column are the
reviewer's; "reproduced" means the respondent obtained the same number
with its own script on its preserved copy of the candidate.

| Area | Reviewer's round-6 statement | Respondent's test | Outcome in step 13 |
|---|---|---|---|
| Gaussian scan, high priority | With the final SCF line of one point removed from a real scan of C, the energy of an earlier optimisation step is used: S(298.15) 92.995217 instead of 92.995182, verified | Reproduced exactly on the local log | Each optimisation step read as a unit; exactly one energy at the final geometry; otherwise the scan is not used. SCF and MP2 energies only; other correlated methods refused |
| Gaussian scan | Only the first point's atom list is checked; a truncated or non-finite later geometry passes; a missing charge and multiplicity become 0 and 1; the words "Normal termination" anywhere count as a termination | Reproduced | Every geometry checked for count, elements, order and finite values; charge and multiplicity kept as missing (entry unverified); Gaussian's own termination line required |
| Both readers | An undefined dihedral (outer atom on the axis) is read as 0° | Reproduced | No value is returned; the scan is refused |
| Gaussian scan | Seven intervals (`step=360/7`) are written as 51.4286 and the reader refuses the result | Reproduced | The printed increment is recognised as the rounding of 360/n; steps must divide 360 and lie between 1° and 120°, checked at preparation |
| Modes, high priority | Overlaps of one third at 300, 300 and 494 cm⁻¹: verified with 300 removed; modes 1 and 3 by hand both verified (S(300) 57.691340 and 58.436865) | Reproduced, with a control that needs no rounding accident (the first version of the control passed on the old code for the wrong reason) | A choice is open if any removed frequency can be removed fewer times at equal cost; exact, checked against enumeration on 2,000 problems; one assignment problem per removed frequency |
| Library, high priority | `"top": [2, 6]` added to a rotor after the build: lookup keeps I = 1.5862 (S(300) 57.247259), a fresh build uses 0.7715 (56.698208), both verified | Reproduced exactly | `top` is not a field of a library entry; unknown fields of an entry or a rotor are refused by name |
| Library | A record edited to say "verified" is served without consent; a deleted warning is not repeated | Reproduced | With all sources present a lookup rebuilds in memory and uses the stored files only if identical; without them the entry stands on its record and the lookup says so |
| Types and completeness | Text and Boolean coordinates accepted; `sigma_ext` 2.9 written as 2 (S(300) 59.430426, verified); one frequency of 18 verified (54.104613); a step of "not a number" served from the cache; `atuo` means no scaling | Reproduced. The Boolean-coordinate control was replaced by one that shows the changed geometry | Values checked before conversion; whole symmetry numbers; 3N − 6 or 3N − 5 vibrations required; unknown scale refused; step checked at lookup |
| Oscillator | Thermal energy zero at x = 710, S and Cv zero at 746, Cv not a number at 10¹⁵⁵, ln q infinite at 10⁻³¹²; small ln q lost without ZPE; `Rotor(inertia=True)` computes | Reproduced (the rotor case with another potential than the reviewer's, hence another q) | Tails from e^(−x/2); ln q computed directly where q is not informative; 420-digit reference; bit-identical on ln 2 ≤ x < 300 with ZPE; Boolean and text moments refused |
| Commands | `hr1d g16` writes a species when the frequency job did not end normally; `smiles run` can start Psi4 in a Gaussian entry; no display of effective settings and rotors before a calculation | Reproduced | Refused; refused in the command and in the backend; `# plan:` lines and `--plan` |
| Documentation for a new user | The README already served as a starting document, with caveats to remove (order of defaults and first calculation, scaling disabled by the example's basis, where `--skip-rotors` applies, resuming, legacy records, meaning of "verified"). An earlier version of this row said the reviewer had found that it "does not serve as the single starting document"; that overstated its finding, as the reviewer pointed out in round 7 | Read against the files; agreed | README rewritten from "Install" to "If something stops"; status shown as "record checks passed" |
| Migration table and text | The points of its Sect. 5 | Each rerun on copies of 0.2.0, 0.3.0, the candidate and the corrected tree (`chk7_migrate.py`) | Table replaced (`audit/response_round6.md`, Sect. 8); text corrected |

Changed in step 13 that was not asked for in those words: a closed list
of fields for `meta.json` (the request was to decide about `top` and to
pass an explicit list); the refusal of Gaussian energies other than SCF
and MP2 (the request was to cover SCF and correlated records; only MP2
was implemented, see the response, Sect. 5); the lower limit of 1° for a
scan step. Nothing in the physical model, the defaults, the three inertia
definitions, the two-axis option or the stored data. No earlier test,
fixture or assertion was changed.

Errors of the respondent found by the reviewer in round 6: "at most
0.00025°" for 0.00025253°, and the attribution of those deviations to
coordinate printing; the statement that the entropy of the oscillator at
large x had been right before, against its own table at x = 720; a
reference series called independent that used the same exponential; too
low a count of the test failures that show no behaviour; "every number"
in `MANUSCRIPT.md` Sect. 5.6; "first match" in the migration table and
its omissions; "independently" for the Table 3 inversion in Sect. 9.3;
the claim that `examples/` was unchanged, which did not hold for
`examples/04_gaussian_and_smiles.md`; the word "Deferred" left in the
settled F6 entry; and promises in Sect. 5.7 and in this file about value
types, repeated warnings and the agreement of a lookup with a fresh
build that the code did not keep. Credit to the reviewer: the isolation
of the thread-dependent differences to the boundary of the `eigvalsh`
call.

## Round 7: the reviewer's acceptance review of `16a6443`, and the response to it

Evidence of the response: `audit/response_round7.md` (one row per
subclaim), `tests/test_review_round8.py` (written first and run against an
untouched copy of the commit), `audit/checks/chk8.py` with its output
before and after, and `audit/evidence/round8/`. **None of the corrections
in this section has been retested by the reviewer.** Numbers in the second
column are the reviewer's unless marked; "reproduced" means the respondent
obtained the behaviour with its own script on its copy of the commit.

| Area | Reviewer's round-7 statement | Respondent's test | Outcome in step 15 |
|---|---|---|---|
| A1, identity | The real ethanol entry, relabelled COC in `meta.json` and in the index, is served as dimethyl ether with "record checks passed": ΔH 20.273, ΔS 30.922, ΔG 11.053 for the reaction it was put into; `C` is accepted for the nine-atom record | Reproduced exactly on a copy of the real Psi4 library, and with made-up entries for both programs | An entry is compared with its SMILES: elements, charge, bonds (from distances, any atom order) of the starting, frequency and species structures; scan points against the frequency structure; the index, where present. Contradiction: refused. Bonds that fit only under another distance criterion, or no RDKit: unverified. Stereochemistry, isotopes, bond orders and spin state are not compared |
| A2, modes | With modes at 250.01 and 250.015 cm⁻¹ the species file removes the neighbour of the assigned mode: the rotor frequency is rounded by Python, the list by NumPy | Reproduced with the respondent's own four-atom control (S(300) 58.6791721267 against 58.6792427346; other numbers than the reviewer's control, which has another geometry) and with two rotors (modes 1, 2 removed in place of 2, 3) | One rounding function for every frequency written or compared, with the rule the lists always used; every built species is read back and its removed frequencies compared with the assignment. Existing files unchanged |
| A3, frequency log | A second SCF line after line 2294 of the stored log of C gives a verified build with −1077.09021028 in place of −1077.09025028; `--energy-log` accepts a log whose final termination was cut | Reproduced exactly on the local log; the override with a made-up log | The file is divided into jobs; exactly one energy of the job's kind after the last geometry of the job that printed the frequencies, else no energy is taken; the override must end normally, agree in charge and multiplicity and hold one final energy. SCF and MP2 |
| B, method recognition | `#P Opt,CCSD(T)/STO-3G` with CCSD(T) energies printed is read as SCF; B2GPPLYP defaults to SCF | Reproduced | Route read at blanks and commas; a closed list of SCF methods and MP2; an unrecognised method, no method, both kinds, or a printed energy of another kind: refused. No default to SCF. The blanket statement that other methods are refused is withdrawn: it holds for the spellings tested |
| B, record equivalence and types | A stored status "unverified" with a made-up reason forces consent; recorded charge `false` survives reuse; `rotors=[null]` raises AttributeError at lookup; removal of rotors with old scans present | Reproduced | Consent decided from the rebuilt species when all sources are present; typed comparison of records; shape checked first; a scan record without a rotor refuses the entry |
| B, printed symmetry | A printed rotational symmetry number 2.9 becomes 2 in a verified build | Reproduced | The whole token is read; not a whole number of at least 1: refused |
| B, planning and execution | `--plan` with step 0: ZeroDivisionError; −30: −12 optimisations; a Gaussian request over an empty Psi4 entry announces Psi4. `smiles run` and an automatic run reach the optimiser in entries that collection would refuse | Reproduced with a backend stub (no optimisation was run by either side) | One preflight for plan, lookup and run; the entry and its records examined before Psi4 is set up, in the command and in the backend |
| N1 | S and Cv are "not a number" at x = 10³⁰⁸ and at the largest finite number with ZPE off | Reproduced | Zero tails guarded; a result that a floating-point number cannot hold is an error. The criterion is restated for representable results (`audit/response_round7.md`, Sect. 11) |
| Failure attribution | 57/13 accepted under the rubric; for the round before, "at least five total" against two claimed, not "five more" | Agreed; the respondent's sentence was wrong | Corrected in `MANUSCRIPT.md` 9.5 and noted in `audit/response_round6.md` |
| D2, migration | 0.2.0 has no `lnq`; history of the 360/7 scan; 0.2.0 and 0.3.0 Psi4 records to be separated; guarantees to be narrowed | Rerun on copies of 0.2.0, 0.3.0, both candidates and the corrected tree | `audit/response_round7.md`, Sect. 8; dated notes in `audit/response_round6.md` |
| D3, text | "Only case"; universal statements on types, warnings, cached builds; the README row above; round ranges and "uncommitted" in `MANUSCRIPT.md` 9; comments in the Gaussian reader | Read against the files; agreed | Corrected |

Changed in step 15 that the reviewer did not ask for in those words: the
comparison of every scan point's bonds with the frequency structure and
of the species file's structure with the SMILES (the request named
structures and connectivity); the note when an energy log is for another
geometry; the refusal of a hand-made entry without a starting structure
once results exist. Nothing in the physical model, the defaults, the three
inertia definitions, the two-axis option or the stored data. The inputs of
two earlier tests were corrected, with their assertions kept and extended
(`audit/response_round7.md`, Sect. 4); one of them held a structure that
was not its molecule, an error of the respondent's that the new identity
check found.

Errors of the respondent found by the reviewer in round 7: the three
blocking cases, each in code written or revised during this review; "at
least five more" for at least five in total; an `lnq` comparison for a
version that has no such attribute; the history of the seven-step scan;
0.2.0 and 0.3.0 Psi4 records run together; the README row above; "the
only case the package itself uses"; and statements about types, repeated
warnings, refused methods and the agreement of a lookup with a fresh
build that were wider than the tests behind them. The reviewer's
dispositions of the eight decisions of `audit/response_round6.md`,
Sect. 5, are in its report, Sect. 6, and are followed.

## Round 8: the reviewer's second acceptance review (`15ce4ff`), and the response to it

Evidence of the response: `audit/response_round8.md` (one row per
subclaim), `tests/test_review_round9.py` (written first and run against an
untouched copy of the commit), `audit/checks/chk9.py` and `chk9_enum.py`
with their output before and after, and `audit/evidence/round9/`. **None
of the corrections in this section has been retested by the reviewer.**
Numbers in the second column are the reviewer's unless marked;
"reproduced" means the respondent obtained the behaviour with its own
script on its copy of the commit.

What the reviewer confirmed in round 8, as named controls and with its own
holdouts: the three blockers of round 7 (identity of an entry, one
rounding rule with the read-back check, one final energy per frequency
job); the commit against the manifest; the suite under both thread
settings with and without the local logs; two regeneration passes; 593
values identical to the second candidate; the six real entries; the 76
archived scans; 12,738 assignment problems; the oscillator against
400-digit arithmetic; the defaults and the inertia definitions.

| Area | Reviewer's round-8 statement | Respondent's test | Outcome in step 17 |
|---|---|---|---|
| A, geometry of another job | Two N₂ jobs at one level, 1.10 Å then a frequency job at 1.15 Å. With an input orientation only, or no geometry, in the frequency job the reader returns 1.10 Å: S(300 K) 45.8355215664 against 46.0121910302, in the library ("record checks passed") and in `hr1d g16` | Reproduced with the respondent's own job builder, same numbers; all nine combinations of tables in the two jobs enumerated | One job is selected and everything is read inside it. The structure is that of the last evaluation before the frequencies, in the standard orientation where the job prints one. A selected job without a geometry: refused |
| A, state of another job | A cation or a triplet in the frequency job is recorded as the neutral singlet of the first job; line 2033 of the stored log of C changed to a quartet or to charge 1, or removed, gives a verified build identical to the stored species | Reproduced exactly on the local log and with made-up files | The state is the selected job's own statement. None: no state (library: unverified with consent; `hr1d g16`: refused). A job that continues another (`Geom=AllCheck`) and states another charge or multiplicity: refused, as a file that contradicts itself |
| A, `--energy-log` | The comparison used the first statement of the energy file: with a doublet job followed by a quartet energy job, the quartet energy was written for a doublet; in the other order the correct energy was refused | Reproduced | The state compared is that of the job that printed the energy. Independent jobs: (doublet, quartet) refused, (quartet, doublet) accepted with a note. In an edited copy of the real log both directions are refused, because there the two jobs are a chain that contradicts itself |
| A, symmetry number | A third job after the frequency job, with symmetry number 1, overrides the 2 of the frequency job | Reproduced | Read inside the selected job; two different values in one job: refused |
| A, frame | Coordinates and normal modes must be in one frame | The printed modes of the three stored logs tested for zero angular momentum against both orientations: 0.04–0.08 with the coordinates returned, 0.63–0.74 with the input orientation | The standard orientation is taken where the job prints one. A test on three molecules, not a check the program runs |
| A, level | (asked: method and basis bound to the job where supported; no extension to mixed-level files) | A Hartree-Fock job followed by a B3LYP frequency job was recorded at the first route's level on `15ce4ff` | Every job placed by its own route; the frequency job of "Opt Freq" takes the level name of the job it continues under stated conditions; different levels in one file: refused; not settled by the prints: unverified |
| B, rotor label | A list as label raises TypeError in plan, examine, ensure, the backend and `smiles run` | Reproduced: 60 of 62 crashes in a fuzz of `meta.json` values on `15ce4ff` | Only texts are compared for uniqueness; the type check then refuses with a message. The fuzz finds no crash afterwards |
| B, `step_deg` | Missing or `null`: the Python route reaches the set-up of Psi4, the command raises KeyError or TypeError | Reproduced with a backend stub | A run with a scan still to make needs a usable step before set-up, in `ensure`, the backend and the command; reading complete records that declare none is unchanged |
| B, MP2 spellings | `MP2=Full`, `UMP2(FC)`, `MP2=(Full,Direct)` are accepted as MP2 energies but give no level | Reproduced | `route_level` recognises them; the level is the keyword as written |
| B, `EUMP2` | `EUMP2=` unseen; of `EUMP2 =` and `EUMP2  =` only the first seen | Reproduced | One pattern for reading and for detecting, any spacing |
| B, reaction preflight | With a refused ethanol entry, `hr1d rxn "CCO>>C=C.O"` prepared and set up ethene (one set-up call in the stub) | Reproduced | The command examines all species first; an entry that cannot be used stops the reaction before any calculation. Entries that only wait for a calculation do not. Choice documented in the README |
| B, restart | Convergence of a stored point is not shown by the restart checks | Agreed; documented since round 5 | Unchanged; stays a stated limitation |
| D, index | "The directory must be listed" is not what the code does; an unlisted directory is used, a listing under another molecule refused | Reproduced; the code is as the reviewer describes | Behaviour kept, as the reviewer accepts; the sentence corrected in `MANUSCRIPT.md` 5.7, the README and `CLAUDE.md`, with a dated note in `audit/response_round7.md` |
| D, stereochemistry | The note is acceptable as a limit of 0.4.0; the reason given ("a property the method's thermochemistry does not use") is wrong | Agreed. The reason was the respondent's and is withdrawn | Corrected in the same places; the note itself now says that the numbers are those of the isomer computed |
| D, `--energy-log` | "States the same charge and multiplicity" is too wide | Agreed | Reworded with the correction above |

Changed in step 17 that the reviewer did not ask for in those words: the
refusal of files with jobs at different levels, of a job whose route
cannot be placed wherever it stands, of numerical frequency jobs and of
scan files with a second job; a start of a new run or job step counted as
a job boundary when the job before it has no termination line; the
frequency section bounded to its job; the note that names the job read.
Each follows from reading one job and is listed in
`audit/response_round8.md`, Sect. 7, with what was accepted before.
Nothing in the physical model, the defaults, the inertia definitions, the
two-axis option or the stored data. One earlier test fixture was changed
(`tests/fake_g16.py`): its made-up "Opt Freq" log gave the second job no
route line of Gaussian's own form, no statement of charge and
multiplicity and no basis line, unlike the real logs; it now writes them.
No assertion of an earlier test was changed.

Errors of the respondent found by the reviewer in round 8: the blocking
case, in the reader that step 15 had just divided into jobs for the
energy alone, while the response to round 7 described the frequency job
as the unit that is read; the sentence about the index; the reason given
for the stereochemistry note; and the sentence about the state of an
energy log.

## Round 9: the reviewer's third acceptance review (`b06862f`), and the response to it

Evidence of the response: `audit/response_round9.md` (one row per
subclaim), `tests/test_review_round10.py` (written first and run against
an untouched copy of the commit), `audit/checks/chk10.py`,
`chk10_enum.py` and `chk10_lines.py` with their output before and after,
and `audit/evidence/round10/`. **None of the corrections in this section
has been retested by the reviewer.** Numbers in the second column are the
reviewer's unless marked; all of them were reproduced here on an
untouched copy of `b06862f` (`audit/evidence/round10/chk10_before.out`).

| Finding (reviewer's class) | What was shown | Verdict here | Correction |
|---|---|---|---|
| A1 the structure of the final evaluation | A frequency job prints input and standard orientation of one structure, then the input orientation of another, with no energy between: the earlier standard orientation is returned. CO: 1.22 Å in place of 1.14 Å, S(300 K) 47.5819561163 in place of 47.3124014117 cal/mol/K. This work's N2 version: 1.22 in place of 1.15 Å, 46.2470345227 in place of 46.0121910302 | Correct. The response to round 8 described a grouping rule the code did not have | An input or Z-matrix table opens a new evaluation, as does a standard table after a standard table or an energy. The one or two tables of the last evaluation must be one structure (best proper rotation and shift, 5 × 10⁻⁵ Å) or the file is refused |
| A2 a calculation appended without a boundary | A frequency job without its termination line, followed by a route section, state, geometry, energy and termination: read as one job that ended normally; on the stored log of C the entry stays verified. A state missing in the frequency job is supplied the same way | Correct | A job has one route section; a second one is refused. (A file with the boundary marked holds three jobs and is refused as more than one calculation) |
| A3 contradiction across a chain | Three `Geom=AllCheck` jobs with multiplicities 3, not stated, 1: accepted, because only neighbours were compared | Correct | Not repaired but removed: chains longer than the Opt+Freq pair are refused, whatever they state. In the pair the two statements are compared and a missing one is not filled in |
| A4 rows of the normal modes | Rows of atoms 1 and 2 exchanged in the first block of the stored log of C: modes removed 87.46, 190.26, 242.71 in place of 87.46, 48.04, 242.71 cm⁻¹; S(300 K) 95.8504836650 in place of 93.1787119526; status verified | Correct, reproduced to the last digit. Older than the review's corrections | Every row must name the atom at its place (number, atomic number, coordinate in the high-precision layout) and hold one finite value per coordinate and mode; every block one row per atom and its line of frequencies. Otherwise refused; nothing is reordered |
| B offline reaction | A stored ethanol without its Psi4 frequency record, or without any source record, is served by a lookup but stops `hr1d rxn` in both directions | Correct: a regression of step 17 | Reuse is judged as a lookup judges it; the check for starting a calculation applies only where one would be started; outright refusals are looked for in the records of either program |
| B long routes | The route was read over six lines; a `Geom=AllCheck` or `Freq=Numer` beyond them was missed | Correct | Read to the closing dashed line, or refused; the two restricting keywords are found on a line of their own as well |
| B reach of the reaction-wide check | Consent is decided only at build time; for an unreadable Gaussian output the other input directories were written first | Correct | The second is corrected (nothing is prepared); the first is stated as a limit in the README |
| B the fixture description | The response said the earlier fixture's second job had a route in the user's spelling; it had none | Correct | Dated note in `audit/response_round8.md` |

Found here and not in the report, by damaging every line of the three
stored Opt+Freq logs and three made-up logs in turn
(`audit/checks/chk10_lines.py`): a block of normal modes was passed over
when its line of frequencies was deleted, and the input orientation was
returned when the title of the standard orientation was deleted. Both
are corrected. On `b06862f`, 654 of 39,088 damaged files gave
another record; on the corrected tree none
(`audit/evidence/round10/lines_before.txt`, `lines_after.txt`).

What the narrowing costs: files that `b06862f` read are refused
(`audit/response_round9.md`, Sect. 6). The largest group is a log with
two or more independent jobs, which was read with a note. The reviewer's
own intact control files of round 9, built as two separate jobs, are in
that group.

## Round 10: the reviewer's fourth acceptance review (`1135093`), and the response to it

Evidence of the response: `audit/response_round10.md`,
`tests/test_review_round11.py` (written first and run against an
untouched copy of the commit), `audit/checks/chk11.py` with its output
before and after, and `audit/evidence/round11/`. The corrections in this
section were retested by the reviewer in round 11 and found corrected or
refused as required (`audit/acceptance_round11.md`). Numbers
are the reviewer's and were reproduced here on an untouched copy of
`1135093` (`audit/evidence/round11/chk11_before.out`); S is S(300 K) in
cal mol⁻¹ K⁻¹; the files are edited copies of the stored log of species
C, whose intact value is 93.1787119526 with the modes 87.46, 48.04 and
242.71 cm⁻¹ replaced.

| Finding | What was shown | Verdict here | Correction |
|---|---|---|---|
| A1 statements from other text | The statement of charge and multiplicity of the frequency job deleted and the words put in its title: a doublet read, the entry verified without consent, `hr1d g16` wrote a species. The symmetry number deleted and "Rotational symmetry number 4." in the title or the archive entry: S 90.4238618944, verified | Correct. The reader searched every line of the job for the words | The charge and multiplicity are read only from a line of their own in the input section (after route and title, before the first geometry, energy or frequency section); the symmetry number only from a line of its own after the start of the frequency section; title and archive lines never. A contradicting title no longer stops a file |
| A2 a fragment after the frequencies | The last line replaced by a statement, an orientation table, an energy and a termination line, with no route: the frequency job counted as ended normally; with its own statement deleted the fragment supplied the state without consent; with a symmetry number of 4 in the fragment, S 90.4238618944 | Correct. Step 19 had named this as a limit for the termination line only | A geometry, an energy, or a statement that differs from the job's own (or stands where the job states none), after the frequency section, is refused, and is never the statement of the job. A fragment that holds only what a frequency job prints there stays a stated limit |
| A3 the frame of the normal modes | The input and the standard orientation of the frequency job exchanged: modes 359.88, 190.26, 3030.69 replaced; S 100.2370704255; verified. Commit `b06862f` read the file correctly | Correct: a regression of step 19. The earlier test `test_coordinates_are_in_the_frame_of_the_normal_modes` had been changed so that it no longer checked the alignment of mode and bond | A standard orientation directly followed by an input orientation of the same structure (5 × 10⁻⁵ Å, no energy between) is one evaluation and is returned in the standard orientation. Another structure is a new evaluation, as before. The test has its assertions of `b06862f` again |

Deferred by agreement, with rationale, current limitation and a suggested
test for each: `audit/BACKLOG_0.4.1.md` (all Class B and D points of the
round, and four limits this response adds).

## Open

Divided as the first author asked after round 4, and updated after round 11.
Nothing in this section blocks the release of 0.4.0; what is deferred to
a later version is in `audit/BACKLOG_0.4.1.md`. Software matters can be
acted on; several of the scientific ones cannot be settled without the
2007 records.

### Software

**A. Corrections still needed, or not yet retested**

| Item | State |
|---|---|
| Step 21 | Retested in round 11 and accepted. Nothing is waiting for a retest |
| Step 23 (documentation after the acceptance) | Not reviewed; documentation only |
| Step 19 | Retested in round 10: the narrowing accepted, the round-9 cases corrected or refused, the named controls passed; the three cases it missed are answered in step 21, the other points deferred to 0.4.1 (`audit/BACKLOG_0.4.1.md`) |
| Step 17 | Retested in round 9: the round-8 case corrected and the named controls passed; the four cases it missed and the further findings are answered in step 19 |
| Step 15 | Retested in round 8: the three blockers corrected and the named controls passed; the case it missed and the further findings are answered in step 17 |
| Step 13 | Retested in round 7: named controls passed; the three cases it missed and the further findings are answered in step 15 |
| Step 11 | Retested in round 6; the three cases it missed and the further findings are answered in step 13 |
| Known defects that would give a wrong result without a message, or accept what should be refused | None known to the respondent. That is a statement about what it tested, and the same statement was made before rounds 6, 7 and 8, which then found three, three and one. The classification of what remains (A to D) is in `audit/response_round8.md`, Sect. 9 |

**B (software). Documented limitations** (`audit/response_round8.md`, Sect. 9; `MANUSCRIPT.md` Sect. 5.7)

| Item | State |
|---|---|
| Angles of a Psi4 scan | Measured from version 0.4.0 on, as for Gaussian (the backend stores the geometry of every point; one real run). Records written before 0.4.0 hold no geometries and make the entry unverified |
| A Gaussian scan is not tied to the frequency job it followed | Gaussian logs carry no such link; level, state, dihedral, grid and measured angles are compared, and a first point far from the optimised structure gives a warning at every lookup |
| A Gaussian scan made in the opposite direction to the entry's step | Refused by the library; only the standalone reader accepts a negative step |
| Gaussian energies | SCF and MP2 only. The method is recognised from the route against a list; what is not recognised is refused, which includes density functionals missing from the list. Tested on named spellings, not on every route |
| Gaussian files with several jobs | Refused, by decision after round 9 (one calculation per file): a log is one job, or the optimisation and frequency job of one "Opt Freq" input; a scan log is the scan job alone. Files that the fourth candidate read with a note (appended runs, hand-chained jobs, three or more jobs) are refused. A job has one route section; a title that starts with `#` is refused with a second route section. Tested on the three retained Opt+Freq logs, four scan logs and made-up files; no MP2, `Freq=HPModes` or other-version log is at hand |
| A calculation appended to an unfinished job without any route section | Cannot be recognised as a second calculation; its termination line closes the job in front of it. Stated, not corrected |
| Consent in a reaction | Whether a species needs `--accept-unverified` or `--allow-missing` is known only when it is built; `hr1d rxn` can stop there after it has prepared or started another species |
| Level of a Gaussian "Opt Freq" record | The name is taken from the optimisation the frequency job continues, if both name the same method and the same basis set or two names that print alike. A general basis set prints no such line; with a compound method keyword the entry then needs consent |
| `hr1d rxn`, whole reaction | An entry that cannot be used stops the reaction before any calculation. A stored species that needs `--allow-missing` or `--accept-unverified` is met only when its turn comes |
| Identity of a library entry | Elements, charge and bonds (from interatomic distances) are compared with the SMILES; stereochemistry, isotopes, bond orders and the spin state are not. Stereoisomers differ in structure, energy and spectra, so the numbers of an entry are those of the isomer computed; the note for a SMILES that names a configuration does not certify it. A directory the index does not list is used; one listed under another molecule is refused. The distance criterion was not tested on strained rings, complexes or transition structures. Without RDKit nothing is compared and the entry is unverified |
| `--plan` | Checks the request and the library; does not predict whether a calculation will succeed |
| Harmonic oscillator | A result that a floating-point number cannot hold is an error; q itself may overflow where ln q is finite |
| `hr1d g16` on logs named by hand | Less strict than the library: no entry to compare with; an unmatched rotor is added with a warning; an incomplete set of frequencies gives a warning; no scaling by default |
| Lookup without all source records | Stands on the stored record, with a message; the build cannot be repeated |
| Cost of the search for an open choice of modes | One assignment problem per distinct frequency removed; not timed on very large molecules |
| Reduced frequency analyses | Refused by the library (the full number of vibrations is required) |
| Scan steps | 1° to 120°, dividing 360° |
| Atoms through the Gaussian reader; convergence of the force-field minimisations; whole-number symmetry of a rotor in a hand-written species | Not supported or not checked |
| Platform | Tested on macOS, Apple silicon only; a fresh installation was not part of the review |
| Restart checks of the scan driver | Show a well-formed file, not convergence of a stored point |
| Stereochemical and conformational identity of rotors | Not fully identified by connectivity and symmetry classes |
| Aliases of basis sets and methods (6-31G* and 6-31G(d)) | Not recognised; such names count as different |
| Thread settings | Values agree to the last digit only between runs with the same settings |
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
| Version of the round-5 corrections | Decided 27 Dec: 0.4.0 (record schema and refusals change), with the migration table of `audit/response_round5.md` Sect. 6 |
| Records of schema 2 (version 0.3.0) | Decided 27 Dec: rebuilt from their sources, refused without them, as implemented |
| Commit and push of steps 11 and 13 | Decided 27 Dec: committed locally as `16a6443`, not pushed |
| Commit of step 15 | Decided 27 Dec: committed locally as `15ce4ff`, not pushed; pushing waits for an accepted candidate |
| Commit of step 17 | Committed locally under the round-8 instructions, for the reviewer; not pushed or tagged. Whether and when to push is open |
| Gaussian log files with jobs at different levels | Open: refused in step 17 (each calculation in its own file). The earlier reader accepted them under the first route. To be overruled if such files should be read |
| Density functionals on the Gaussian reader's list | Open: the list in `hr1d.gaussian.SCF_METHODS` decides which SCF logs are read; a functional can be added on request, with a test |
| Version of the round-6 corrections | Decided 27 Dec with the round-6 instructions: 0.4.0 is kept (the first candidate was never committed or released) |
| Whether to proceed to the reviewer's final acceptance review | Done twice (rounds 7 and 8: held). A third on the conditions of `audit/response_round8.md`, Sect. 10, is for the first author to decide |
| Measured dihedrals in new Psi4 scan records | Decided and done 27 Dec: the first author approved a short Psi4 run; the backend stores the geometry of every scan point and the library measures the angle (ethanol to ethene and water at B3LYP/6-31G(d), run again on 27 December 2026 with version 0.4.0: 2 scans, 26 stored geometries, largest deviation 0.0018 degrees; `audit/evidence/round6/psi4_real_run.txt`). Untested by the reviewer |
| Test by the first author as an independent user | Planned, for his editorial: a case chosen by him and not told to either AI beforehand, from a fresh clone, following the README only. After the reviewer's retest and the commit |
| Purpose of the two backends | Stated by the first author 27 Dec: the user chooses Psi4 or Gaussian; Psi4 is what the reproduction was computed with and the route for users without Gaussian; the Gaussian reader was an add-on at the end for people who have Gaussian on a cluster. Documents corrected (`audit/response_round5.md`, Sect. 12) |

### Scientific reproduction

**B. Stated limitations of the reproduction (computation not run and, for F6, not to be run)**

| Item | What |
|---|---|
| F6 | Settled 26 Dec, confirmed 27 Dec: the first author has decided not to pursue this. The reviewed outputs show no final constrained Hessian analysis, so the saddle character of the six re-optimised geometries is not established; that is a stated limit of the reproduction, not a pending task and not a software defect. For the record, the reviewer's specification of what would have been needed: at each of the six final constrained transition-state geometries verify ∇E = λ∇g, remove rigid motions, project the mass-weighted Hessian of the Lagrangian, including the constraint-curvature term, into the space tangent to the constraint, and test for one robust negative mode aligned with the intended reaction; then follow the path in both directions. About 15 core-hours is the reviewer's planning figure for the Hessians alone. Not to be run. |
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
| The F6 computation | Settled: not pursued (decided 26 Dec, confirmed with the round-5 instructions on 27 Dec). The saddle character of the six geometries is not established; a stated limit of the reproduction (`MANUSCRIPT.md` Sects. 3.7 and 7), not a pending task and not a software defect |
| A check by a human scientist of Figs. 4–7, the Table 1 caption, the Table 2 headings and a sample of residuals | Who and when; the reviewer asks that name, date, targets and disagreements be recorded |
| Publication of the review files | None; this record only; or a portable subset (test cases, manifests, redacted output) without private logs, scratch trees, publisher files and page images |

## For the later description of the process

The description is in `MANUSCRIPT.md`, Sect. 9 (updated after the
reviewer's eighth round; to be updated again after its retest). Points to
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
- A finite acceptance list was agreed after round 6. In round 7 every
  named control on it passed and the candidate was still held, on three
  cases outside the list. The list measures what it names.
- The critical operational defect was the lost energy (F1). The finding
  that changed the scientific reading most, in the respondent's judgement,
  came from the reviewer reading a figure of the paper that this work had
  compared in one panel only.
- Two reviews by AI systems on shared inputs are neither independent
  molecular data nor a human sign-off.
- A human scientist has not yet checked the source panels, the conventions
  and a sample of residuals directly; the reviewer recommends it.
