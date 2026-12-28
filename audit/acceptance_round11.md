# Closing record of the independent review: acceptance of hr1d 0.4.0

Written by Claude Fable 5.2 (Anthropic), in Claude Code, at the direction
of Jim Pfaendtner, on 28 December 2026. This file summarises the
reviewer's final report; it is not the report. The report is
`independent_audit/round11_reply.md` in the reviewer's audit directory,
which is not part of this repository and was not changed. Where this
summary and the report differ, the report holds.

## 1. The decision

| | |
|---|---|
| Reviewer | OpenAI Codex, eleventh and final round, 28 December 2026 |
| Software decision | **Accept 0.4.0.** Release recommended without another correction cycle, under the stopping rule agreed for this cycle |
| Accepted commit | `090e8906ca002896071fb96b723e2e318b7e9a1c` (parent `1135093f6ed376bb6b532690692ec2d0b7b74082`) |
| Accepted state | `audit/evidence/round11/end_state.txt`, SHA-256 `3ffd56ffd8273c32b8bc682de7da47ee2866bcbcfe3337d9419d774f8dd79643`; 730 listed files and the manifest itself are the 731 tracked files of the commit |
| The 2007 paper | A substantial partial reproduction, unchanged. The round supplied no new historical evidence |

## 2. The acceptance criteria

The stopping rule (`audit/response_round10.md`, Sect. 7): accept when the
three Class A findings of round 10 are resolved, the frozen matrix
passes (W1 to W6, M1 to M26, N1, N2, D1 to D3), the numerical and
reproduction checks pass, and no material Class A defect is demonstrated
in a supported workflow. A row passes when its named controls pass; that
is not a statement that the general condition holds. "Supported
workflow": one Gaussian calculation per file as `hr1d` prepares it, or
Psi4 records written by `hr1d`.

## 3. What the reviewer reported

All numbers in this section are the reviewer's.

| Item | Result |
|---|---|
| A1 (state or symmetry number from a title or archive entry), M26 | Corrected, on its files for species C and on edited cached sources, a fresh collection and a second lookup |
| A2 (fragment after the frequencies), M23 | Refused as required in the reader, the library and the command, after a single job and after a pair |
| A3 (frame of the normal modes), M22 | Corrected: intact C, the reversed pair and the standard table alone give 87.46, 48.04 and 242.71 cm⁻¹ and S(300 K) 93.1787119526 cal mol⁻¹ K⁻¹ |
| Holdouts of its own | 100 coordinate-frame checks on 20 translated and rotated HCl examples, made without any file of this work: all passed. The final tables exchanged in copies of two more real logs: species equal to the intact ones |
| Changes to earlier tests | One function changed, restored to its assertions at `b06862f`. No control weakened |
| New tests on the parent | 34 fail, 4 pass; all 34 names match this work's classification. (This shows the behaviour of the parent; it cannot show when the tests were written) |
| W1 identity | Commit, parent, version files and manifest match; every blob and executable bit compared |
| W2 tests | 955 passed with the local Gaussian logs, default and single thread; 924 passed and 31 skipped on tracked files, both settings |
| W3 regeneration | Two passes under each thread setting, exit zero; only `grid_convergence.md` differs (timings; under single thread also small residuals) |
| W4 values | 593 values identical to the parent under matching thread settings; against 0.3.0 four differ, at most 2.84217 × 10⁻¹⁴ |
| W5 real entries | Three Gaussian and three Psi4 entries rebuilt with matching species and provenance; 76 archived scans unchanged |
| W6 defaults | Numerical defaults, pressure and scale policy, I(2,1), I(2,2), I(2,3) and the two-axis option unchanged; 510 inertia controls |
| Documents (D1 to D3) | Adequate for the frozen release |

Not repeated by the reviewer: this work's survey of 39,088 files with
single-line damage.

## 4. Limits that remain

Stated by the reviewer or by this work; none blocked the decision.

- The acceptance covers named controls in the supported workflows. It
  does not show the software to be generally reliable.
- Real `Freq=HPModes` logs, MP2 logs and other Gaussian versions are
  untested.
- Output after the frequency heading (a geometry, an energy, a
  conflicting or previously missing state) is refused. A legitimate job
  layout that prints such output would be lost.
- The reader does not test the coordinate frame itself. Deleting the
  standard table of C while keeping modes printed in that frame still
  gives S 100.2370704255 (the reviewer's manufactured case, present on
  the parent too): backlog item 7.
- The pair is not checked to be an optimisation and its own frequency
  job: backlog item 3.
- In a reaction, consent can still be decided after another species was
  started: backlog item 8.
- Two reviews by AI systems are not a human review. No human scientist
  has yet checked the figure comparisons.
- The six constrained transition-state geometries and the questions that
  need the 2007 records are stated limits of the reproduction and were
  not reopened.

## 5. The reviewer's non-blocking qualifications, and what was done

Done after the acceptance, in the release commit, as documentation only.
**None of this was reviewed.**

| Qualification | Done |
|---|---|
| Backlog incomplete: the Class D points (general selection among several jobs, mixed levels, expanded stereochemical matching) had no entries of their own | `audit/BACKLOG_0.4.1.md`, items 16 to 18, each with disposition, rationale, current limitation and a test if reconsidered |
| Items 2 and 3 lacked tests for two sub-cases | Added: two opening route lines before one closing line; an optimisation followed by an AllCheck single point |
| README promised refusal of every other multi-job file | Qualified in README, MANUSCRIPT and CLAUDE: the pair-recognition gap is an exception |
| "Archive lines are never read" | Qualified: never as a statement; calculation output inside an archive entry is a refusal |
| Output after the frequencies described as an appended calculation | Qualified: a ground for refusal; its origin is not known |
| Response to round 10, Sect. 6, too broad | Dated note at the end of `audit/response_round10.md`; the text above it is unchanged |

## 6. The release commit and the accepted commit

The release of 0.4.0 is a commit made on top of the accepted commit and
tagged `v0.4.0`. It changes documentation and citation metadata only.

- `audit/evidence/round11/`, with `end_state.txt`, is kept exactly as the
  reviewer accepted it. It describes commit `090e890`, not the release
  commit.
- `audit/evidence/release_0.4.0/release_manifest.txt` lists the SHA-256
  of every tracked file of the release commit except itself.
  `changed_since_acceptance.txt` in the same directory lists every file
  that differs from the accepted manifest, and shows that no file under
  `src/`, `tests/`, `data/`, `examples/`, `results/`, `reproduce/`,
  `qm/`, `experiments/` or `resources/`, and neither environment file nor
  `pyproject.toml`, is among them. `release_checks.txt` holds the final
  test run and the hygiene checks.
- To check a clone: `git diff 090e890 v0.4.0 --stat` shows the same list.

## 7. Who did what

- **Jim Pfaendtner** (first author of the 2007 paper): set the task,
  supplied the paper, and made the scientific and scope decisions, among
  them: the version numbers; keeping the two assessments apart; Psi4 and
  Gaussian as equal choices; not pursuing the Hessian analysis of the six
  transition-state geometries; narrowing the Gaussian reader to one
  calculation per file; stabilising 0.4.0 and deferring the rest.
- **Claude Fable 5.2** (Anthropic, in Claude Code): wrote the code, the
  calculations' drivers, the tests, the corrections, the responses and
  the text, and ran this work's own verification. Several defects the
  review found were introduced by its corrections during the review
  (`MANUSCRIPT.md`, Sect. 9).
- **OpenAI Codex**: the independent review, in its own copies, with its
  own scripts, and the acceptance decision.

The development cycle of 0.4.0 is closed. Further work belongs to 0.4.1
(`audit/BACKLOG_0.4.1.md`), which has not been started.
