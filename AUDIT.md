# Independent audit: record

This file records an independent audit of this repository and what was done
about it. It is a working record; a description of the audit will go into
`MANUSCRIPT.md` when the process is finished.

## Who and what

- **Auditor:** OpenAI Codex, commissioned by Jim Pfaendtner, working in a
  separate clone of the public repository with the published paper and its
  Supplementary Information. It was asked for an adversarial scientific and
  computational audit.
- **Audited version:** commit `5ead24c8e987ab76945275cb7ec96fdcd107a750`.
- **Respondent:** Claude Fable 5.2 (Anthropic) in Claude Code, the model
  that produced the repository, in a new session that had not seen the
  audit. It was told to treat each finding as a claim to test, to defend
  nothing, and to change nothing until the first author had read the
  response.
- **Decisions:** Jim Pfaendtner.

The audit's own files (reports, criteria, scripts, logs, page images of the
paper) are in the auditor's clone under `independent_audit/` and are not
copied here; they include the publisher's PDFs. Whether to publish the audit
reports with this repository is undecided.

## Timeline (2026-12-26)

| Step | What happened |
|---|---|
| 1 | Codex audit completed (its log: phases 0–6, 16:47–17:51 UTC). Twelve findings, F1–F12, in a referee report and a request for a point-by-point response. No fresh quantum chemistry. |
| 2 | Claude read the audit, confirmed that the audit clone, this checkout and `origin/main` were all at `5ead24c`, and tested each finding in a scratch copy and read-only against this checkout. No file changed. |
| 3 | Response written: `audit/response_round1.md`. Checks: `audit/checks/chk1.py`, `chk2.py` and their stored output. |
| 4 | Jim Pfaendtner read the response and asked for the text errors to be corrected, for this record to be kept, and for Codex to be asked for further comments. |
| 5 | Text corrections made in `MANUSCRIPT.md` and `PROVENANCE.md` (list below). No code, test, data or results file changed. |
| 6 | Pending: Codex's comments on the response and on the corrected text (round 2). |

## Findings and verdicts

"Agree" means Claude reproduced the finding with its own run or reading.

| # | Finding (Codex) | Severity (Codex) | Verdict (Claude) | Status |
|---|---|---|---|---|
| F1 | `run_all.sh` deletes the product's electronic energy from the example; `hr1d reaction` then reports ΔG wrong by 676 000 kcal/mol without an error | Critical | Agree | Warning added to the text; **code fix pending** |
| F2 | The "unexplained" reduced moment of 48 is the paper's I(2,2) in its Fig. 7b; `hr1d`'s I(2,2) does not reproduce that figure; profile mismatches hidden by reporting ranges | Major | Agree | Text corrected |
| F3 | Impossible entries in the paper's Table 2 are real, but the manuscript attributed them to specific coding errors without evidence | Major | Partly agree | Text corrected |
| F4 | Tables 2 and 3 of the paper are thermodynamically inconsistent under shared inputs | Major | Agree | Text corrected; cause unknown |
| F5 | Table 1 agreement overstated (0.10, not 0.08); conformers and HF/3-21G branch not established | Major | Agree on the numbers | Text corrected |
| F6 | No evidence of saddle character at the re-optimised TS points; cost and ranking claims too broad | Major | Agree; the quoted modes are from the starting geometries | Text corrected; **six frequency jobs would settle it, not run** |
| F7 | 5° scan is not a test of 1°; 0.06 understated; scope of the step-size conclusion | Moderate | Partly agree | Text corrected |
| F8 | Rotor counts misdescribed; Ea not exact with scale factors; unit bug in the free-rotor switch; detailed-balance check is an identity | Major | Agree (one point partly) | Text corrected; **code fixes pending** |
| F9 | Invalid inputs accepted (non-closing scans, rank-deficient fits, missing energy, stale caches) | Moderate | Agree; no reported number affected | Listed in Sect. 7; **code fixes pending** |
| F10 | SI use understated; regeneration commands incomplete; Gaussian logs not verifiable; cost boundaries | Major | Agree on three points, partly on the rest | Text corrected |
| F11 | Paper-pair exercise: denominators, exclusions, post-reveal changes, method descriptions | Major | Partly agree | Text corrected |
| F12 | Rounding and wording slips | Minor | Agree | Text corrected |

Full evidence for each verdict, with the numbers and the files behind them:
`audit/response_round1.md`.

## What the audit found that this work had missed

1. The paper's Fig. 7b gives the 48 amu Å² that the manuscript called
   unexplained. With I = 48.0 and the paper's own Fourier coefficients, all
   20 printed entries of the 4–3 block of Table 2 are reproduced in S, E and
   Cv; with the stated 31.1, none are.
2. A regeneration script that silently breaks the reaction example.
3. The imaginary frequencies quoted for the re-optimised transition-state
   points were those of the starting geometries.
4. A proof, needing no calculation from this work, that the paper's Tables 2
   and 3 are inconsistent with each other.
5. Several statements of agreement that the manuscript's own tables
   contradicted (0.08, "Cv within 0.01", "one rotor per species").

## What Claude's check added or disputed

- Added: Cv(200 K) of the 4–3 rotor moves from 2.78 to 2.80, the printed
  value, when I goes from 31.1 to 48.0; the 2–3 block fails with the Fig. 7b
  value and passes with I(2,3); the Table 3 values correspond to constant
  multiples of the listed moment (1.48 for q, 1.23–1.25 for S); a
  ground-level energy zero is excluded as the cause; the reverse-rate Ea
  error (0.003 kcal/mol) is larger than the audit's forward figure.
- Disputed: that using 46.7 cm⁻¹ for the harmonic "Cv" column is circular
  (it was inferred from the entropy column and predicts the Cv column).
- Not adopted and not disputed: the audit's pass counts against its own
  acceptance criteria.
- Not checked by Claude: listed finding by finding in the response.

## Corrections made (documents only)

`MANUSCRIPT.md`: Summary (statement on SI use, note on the audit, rows for
grid, Table 1, Table 2, Fig. 7, Table 3, Fig. 4); Sect. 2 (I(3,1), tests);
Sect. 3.1 (conformers); 3.2 (section number, timing); 3.3 (0.10, HF/3-21G);
3.4 (Cv, SI bullets, Fig. 7b, step size); 3.5 (I(2,1), I(2,2), profile
shift, Table 3 inconsistency); 3.6 (Fig. 8 range); 3.7 (modes, rounding,
ranking); Sect. 4 (intro, items 1, 2, 5, 6, 8, closing paragraph); 5.4
(rotor counts, ΔG, limits of the checks, known defect); 5.6 (logs not
public, scope, 0.024); Sect. 6 (both exercises); Sect. 7 (limits).

`PROVENANCE.md`: Sect. 1 (SI: when, where used; transcribed values);
Sect. 4 (known defect; audit checks); Sect. 5 (which tests are independent);
Sect. 6 (missing commands; resume by file name; what the ledger omits).

No number computed by this work changed. Numbers that changed in the text
were wrong transcriptions, wrong rounding or wrong summaries of numbers
already in `results/tables/`.

## Open, waiting for a decision

| Item | Needs |
|---|---|
| F1 code fix: keep the energy in `build_examples.py`, add `build_reaction_example.py` to `run_all.sh`, refuse a species without an electronic energy, test two consecutive runs | Jim's go-ahead |
| F8, F9 code fixes: unit of the free-rotor threshold; Ea docstring; closure and rank checks in `fit_fourier`; σ ≥ 1; replaced-frequency check; scan resume and SMILES cache checks | Jim's go-ahead |
| F6: six frequency calculations at the stored re-optimised TS geometries | Jim's OK for the compute |
| Whether `hr1d` should offer the two-axis I(2,2) that matches Fig. 7b | Jim's decision |
| `CLAUDE.md`: its note on the open discrepancies is out of date, and it does not mention the `run_all.sh` defect | Jim's OK to edit |
| Codex round 2: comments on the response and the corrected text | Codex |
| A section in `MANUSCRIPT.md` describing the audit | After the above |
| Whether the audit reports are published with the repository | Jim's decision |

## For the later description of the process

Points worth keeping, as they stand today:

- The audit was run by a different model from a different vendor, in its own
  clone, with criteria it froze before reading the manuscript.
- The respondent session was new, was given the findings as claims to test,
  and reran or reread the evidence for each one before answering.
- The first author read the response before any file was changed.
- Agreement was the common outcome: 8 of 12 findings confirmed outright, 4
  in part, none rejected.
- The most valuable finding (the Fig. 7b value) came from the auditor
  reading a figure in the paper that the original work had only compared in
  one panel.
