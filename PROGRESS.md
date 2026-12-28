# Progress log

Detailed, chronological record of the reproduction of
Pfaendtner, Yu & Broadbelt, *Theor. Chem. Acc.* **118**, 881–898 (2007),
doi:10.1007/s00214-007-0376-5.

Conventions: times are local wall-clock on the laptop (2026-11-29 unless
noted). "Decision" marks a choice that differs from, or is not specified by,
the paper. "Finding" marks something learned about the paper itself.

---

## Session 1 — 2026-11-29

### 11:27 Scoping
- Read the 18-page paper (text extracted with `pypdf`; the PDF was added to
  `paper/` later at the first author's request).
- Reproduction targets identified: Tables 1–3, Figs. 4–8, plus the numerical
  claims in the text (grid convergence, I(2,3) values, low frequencies).
- Not available: the original Calctherm/Calck codes, the Supplementary
  Information (Fourier coefficients), the original Gaussian 03 geometries,
  and Gaussian itself. Everything is rebuilt from the paper's text.

### 11:30 Environment
- Hardware: Apple M5 laptop, 10 cores, 24 GB RAM. No HPC.
- `mamba create -n hr1d` (Python 3.11, numpy, scipy, matplotlib, pytest, pypdf),
  then Psi4 1.11, geomeTRIC 1.1.1, optking 0.5.0 from conda-forge.
- **Decision:** Psi4 replaces Gaussian 03 (open source, runs natively on
  arm64). Consequences recorded in `PROVENANCE.md`: density-fitted integrals,
  Psi4's B3LYP (VWN-RPA, same definition as Gaussian's), CBSB7 assembled as
  6-311G(d,p) on H/C/O plus 6-311G(2d) on Cl.

### 11:35 Core package `hr1d`
- `fourier.py` (Eqs. 3–7), `solver.py` (Eq. 1; FGH and an independent
  plane-wave solver), `thermo.py` (Eqs. 2, 10–16 plus HO and classical
  references), `inertia.py` (Eqs. 8–9, I(2,1), I(2,2), I(2,3)),
  `species.py` (whole-species correction and TST rate), `cli.py`.
- 19 unit tests pass. They include exact Mathieu-function eigenvalues,
  free-rotor / harmonic / classical limits and numbers printed in the paper.
- **Finding (Eq. 7):** the paper prints the curvature check as Σ k·a_k > 0;
  differentiating Eq. 3 twice gives Σ k²·a_k. The code reports both.

### 11:45 First paper numbers reproduced without any electronic structure
- **Fig. 8** regenerated. The model gives S(5.65) − S(0.65) = 2.07 cal/mol K
  at V/RT = 1.6, identical to the value quoted in Sect. 5.4, and
  S(3.0) − S(0.65) = 1.45 (paper quotes East & Radom's 1.5).
- **Table 2, harmonic-oscillator columns.** With the Scott–Radom scale
  factors, S and E of the "4–3" column are reproduced to the printed
  precision using ν = 88.2 cm⁻¹.
- **Finding (Table 2 header):** the header gives ν = 84.4 cm⁻¹ for the 4–3
  rotor, but the printed HO numbers correspond to 88.2 cm⁻¹, the value in
  footnote c.
- **Finding (Table 2, HO "Cv" column):** the printed values (6.83 … 2.56 and
  3.85 … 2.27 cal/mol K) exceed the classical limit R = 1.987. All ten equal
  the correct HO heat capacity multiplied by exp(2hν/kT), i.e. they follow
  R·x²·eˣ/(1−e⁻ˣ)² instead of R·x²·e⁻ˣ/(1−e⁻ˣ)². Verified numerically in
  `reproduce/table2_harmonic_reference.py`.
- **Finding (Table 2, 2–3 HO column):** the printed S values correspond to
  ν ≈ 46.7 cm⁻¹ rather than the 48.6 cm⁻¹ in the header (0.08 cal/mol K).

### 11:40–12:00 Electronic-structure driver
- `qm/driver.py`: optimise / frequencies / relaxed scan, JSON results, one
  ledger line per job in `resources/compute_ledger.jsonl`.
- Psi4's native optimiser (optking) failed on the first structure: forces
  converged after 10 steps, then it took very large steps along the flat
  torsions and did not converge in 150 iterations (8.6 min wasted; this run
  predates the ledger and is listed separately in `RESOURCES.md`).
- **Decision:** use geomeTRIC (TRIC coordinates) with Gaussian-default
  convergence criteria (`GAU`). Same structure converged in 38 steps, 4.6 min.
- Timing: one UB3LYP/CBSB7 gradient for C4H7Cl2 (176 basis functions) costs
  about 7 s on 4 threads; total machine throughput is ~0.14 gradients/s
  however the threads are divided among jobs.
- Scans rotate the top rigidly by one step and then re-optimise with the
  dihedral frozen (equivalent to a Gaussian ModRedundant scan).

### 11:52 Conformer search for structure C (CH3–CHCl–CH2–C•HCl)
- 12 hand-built starting geometries (3 backbone × 4 CHCl orientations),
  each fully optimised at UB3LYP/CBSB7 (12 jobs, 253 gradients, 2.8 core-h).
- Result (12:14): eight distinct minima within 2.1 kcal/mol. The lowest
  (`C_conf_b180_c0`, E = −1077.0902909 Eh; C5–C4–C3–C2 = 175.1°,
  C4–C3–C2–Cl1 = −74.5°) has I(2,3) = 31.0 (4–3) and 14.1 (2–3) amu Å².
  The paper quotes 31.1 and 14.1, so this is the paper's conformer.
  A second minimum lies only 0.017 kcal/mol higher.

### 12:05 Transition-state machinery
- The Psi4→geomeTRIC wrapper cannot compute Hessians (no scratch directory)
  and crashes in its frequency analysis. Worked around by computing the
  Hessian with `psi4.frequency`, writing it to `data/hessians/`, and passing
  it as `hessian=file:…` with `frequency=False`.
- A UHF/3-21G test of the 1,3-H-shift TS failed in the SCF; SOSCF is switched
  on for all TS work.

### 12:14–13:16 Base data for structure C
- Frequencies (finite differences of gradients, 31 min): lowest modes
  50.0, 87.9, 191.4 cm⁻¹. Paper: 48.6, 88.2, 190.4.
- 30° relaxed scans of the 4–3, 2–3 and 4–5 rotors (3 × 12 constrained
  optimisations, 421 gradients, ~1 h wall with three scans in parallel).
  No point on any scan lies below the starting structure, and each scan
  returns to its starting energy at 360° (largest closure error 0.001 kcal/mol).
- Barriers: 4–3 rotor 5.83 kcal/mol (three unequal wells); 2–3 rotor
  3.85 kcal/mol; methyl 3.47 kcal/mol (three-fold, as it should be).

### 13:16 First comparisons with the paper's Tables 2 and 3
- **2–3 rotor, Table 2:** S, Cv and E at 200–1000 K agree with the paper's
  30° column to 0.01 in every entry (S 5.02/6.59/7.36/7.84/8.18 against
  5.03/6.59/7.36/7.85/8.18).
- **Finding (Table 2 column order):** confirmed. The hindered-rotor columns
  are printed in the order S, E, Cv although the header reads S, Cv, E.
- **4–3 rotor, Table 2:** E and Cv agree to 0.01 at every temperature; S is
  lower than the paper's by a constant 0.40–0.43 cal/mol K (4.34 against
  4.74 at 200 K). The same quantity in the paper's Table 1 (B3LYP/CBSB7,
  4.32 at 200 K, 8.63 at 1000 K) agrees with this work (4.34, 8.63). So the
  paper's Tables 1 and 2 disagree with each other for this rotor, and this
  work sides with Table 1. A constant entropy offset with unchanged E and
  Cv means the partition function differs by a temperature-independent
  factor of about 1.23. Cause not identified (a reduced moment about 1.5
  times larger would do it; so would a different energy zero in q only).
- **Fig. 7:** I(2,3) varies over 22.4–38.8 (4–3) and 3.9–21.3 (2–3) amu Å²
  along the scans. Paper: 22–39 and 4–21.
- **Table 3:** relative trends reproduced (q −47 % … +22 %, S −21 % … +7 %
  against the paper's −47 % … +22 %, −20 % … +6 %; S(20) − S(4) = 1.58
  against 1.6). Absolute values differ: the paper's q is larger by a
  constant factor 1.215 ± 0.003 and its S by 0.21–0.22 cal/mol K, and its
  entry for I = 14.1 (S = 6.19 at 298 K) does not interpolate between its own
  Table 2 values at 200 and 400 K (5.03, 6.59), whereas this work's 5.97
  does. Cause not identified.
- **Mode assignment:** projecting the normal modes on the internal rotations
  shows the two backbone torsions are strongly mixed: the 50.0 cm⁻¹ mode has
  overlap² 0.90 with the 2–3 rotation and 0.70 with the 4–3 rotation; the
  87.9 cm⁻¹ mode has 0.30 with 4–3. A one-to-one assignment gives the
  paper's pairing (2–3 ↔ ~49, 4–3 ↔ ~88 cm⁻¹); methyl ↔ 242.9 cm⁻¹.
- **Grid convergence (Sect. 2.1.2):** with 1001 grid points S and E agree
  with an independent plane-wave solution to better than 1e-10; 501 points
  are already converged; a solve takes 0.2 s.

### 13:17 Queue
- Running: 15° and 40° scans (4 jobs × 2 threads), TS A Hessian.
- Queued in `qm/chain_after_steps.sh`: nine method/basis levels, TS B, 5° scans.
- Written meanwhile: README, PROVENANCE, LICENSE (MIT, to be confirmed by
  the owner), examples, `resources/token_usage.py`.

### 13:21–13:36 Repository, paper PDF, reaction module
- Repository created by the owner as `pfaendtner/calck-redux` (private);
  commits use his GitHub no-reply address at his request.
- **Mistake, corrected:** a commit claimed to add the paper PDF when the copy
  had failed (file no longer in Downloads). The claim was reverted in the
  next commit; the PDF was added properly once the file was back.
  Lesson applied since: check that a step succeeded before committing a
  description of it.
- Owner's request: per-species thermochemistry, reaction ΔH/ΔS/ΔG,
  equilibrium constants and rate coefficients, thermodynamically consistent.
  Added `src/hr1d/reaction.py` and `hr1d reaction`. **Decision:** every
  quantity derives from one G(T) per species, and rates use the
  free-energy form of TST, because the paper's property-specific scale
  factors (different for ZPE, H, S) make a partition-function rate
  inconsistent with the tabulated thermochemistry. Five new tests (detailed
  balance, van 't Hoff, Gibbs–Helmholtz, Arrhenius); 24 pass.
- Bug found by those tests: a single atom had zero rotational partition
  function. Fixed in `species.py`.

### 14:23–16:27 Paper-pair experiment
- Recorded in `experiments/paper-pair/` (protocol, rules, sealed
  hashes, decisions). Summary in MANUSCRIPT.md Sect. 6.
- Mistakes worth keeping: the first sensitivity script used a 600-function
  basis on three cores for 30 minutes before being stopped (fixed: 200
  functions, single-threaded BLAS); "Part A complete" was written in the
  provenance file before it was true and then corrected; a results table
  used the paper's level codes ("I,n", "IV,n") as headers, which the owner
  read as moments of inertia. Tables now name the level of theory.

### 15:35 Step-size study and TS A
- 15° and 40° scans of the 4–3 and 2–3 rotors finished. Entropies at
  200–1000 K differ from the 15° result by at most 0.014 (4–3) and 0.031
  (2–3) cal/mol K. `results/tables/table2_step_size.md`, Fig. 6.
- TS A (1,3-H shift, 2-propylperoxy): constrained pre-optimisation, Hessian,
  saddle-point search; one imaginary mode, 1788i cm⁻¹.
- Reactants of reaction B optimised (CH3C•HCl, CH2=CHCl) with frequencies;
  methyl rotor of the radical scanned (barrier 0.74 kcal/mol).

### 18:29 Method/basis study (Table 1, Fig. 5)
- Nine levels finished (200 jobs, 2197 gradients, 10.4 core-h). Entropies
  within 0.08 cal/mol K of the paper at 200 K and 1000 K for eight levels;
  partition functions within 4 %.
- **Caught on inspecting Fig. 5:** the HF/3-21G scan of the 4–3 rotor does
  not close (1.96 kcal/mol at 360°). A reverse scan (12 points, 5 min) shows
  the same hysteresis, so the potential has two branches at this level. The
  table now gives both the lower envelope (S = 3.59, 8.53) and the forward
  scan (3.24, 8.29); the paper prints 3.34, 8.27. My first draft of the
  manuscript claimed 0.10 agreement for this row and called the paper's
  q = 3.02 a misprint; that was premature and has been rewritten.
- **Finding (Table 1):** the paper's HF/3-21G q(200 K) = 3.02 does not match
  the entropy in the same row (about 1.6 would).
- MP2 here is density-fitted and frozen-core.

### 18:35 TS A scans; Fig. 4 blocked
- Frozen-TS scan of the methyl rotor in TS A finished: three-fold, barrier
  2.47 kcal/mol, 12 constrained optimisations, 3.95 core-h.
- **Dead end:** the re-optimised-TS scan failed at its first point.
  geomeTRIC refuses a saddle-point search with constraints ("Rational
  function optimization does not support constraints"). The stage had been
  written but never tested.
- Fallback: `qm/reopt_ts_point.py` uses Psi4's native optimiser (RS-I-RFO,
  frozen dihedral, full Hessian at the start) for single angles. A test at
  HF/3-21G from the B3LYP geometry ran 11 steps downhill and then failed in
  the SCF; that test is not informative (HF is a poor model for this TS).
  Three B3LYP/CBSB7 attempts (60°, 30°, 90°) are queued behind TS B.

### 18:35–18:50 Paper-pair: all 20 rotors of the Červinka subset
- Butane's largest-basis step ran out of memory at 2 GB; rerun with 6 GB.
- Comparison script and table: `experiments/paper-pair/jim/`. Details and
  the three diagnostics (ethanol conformer, dichloroethane and butane with
  dispersion) are in `experiments/paper-pair/PROVENANCE.md`.

### 18:50 Documents
- MANUSCRIPT.md and RESOURCES.md written. Pending items are marked as such
  in both.
- Still running: TS B (Hessian → saddle point → frequencies → frozen scan),
  then 5° scans, then the Fig. 4 fallback.

### 19:10 Paper-pair: butane
- Butane methyl barrier computed as a diagnostic. The paper's two
  dispersion-corrected entries in its butane C2H5 row (12.9, 12.4 kJ/mol)
  equal the methyl barrier (12.9, 12.4 here). Six of the seven
  non-matching cells are now traced; hydrazine B3LYP/6-31G(d)+ZPVE is not.

### 20:31 TS B
- Saddle point located, one imaginary frequency (415.5i cm⁻¹). Frozen-TS
  scan about the forming 4–3 bond done: range 1.90 kcal/mol, with a point
  0.45 kcal/mol below the located saddle at 240°, so the located saddle is
  not the lowest rotamer. Not re-located; recorded as a limit.
- The chain's "reopt" stage failed as expected (geomeTRIC, no constrained
  saddle search).

### 22:24 5° scans
- Both rotors of C done (72 points each). Entropy differences from the 5°
  scan: at most 0.014 (4–3) and 0.029 cal/mol K (2–3).

### 22:45–23:23 Fig. 4, TS A re-optimised points
- Psi4 optking, RS-I-RFO, dihedral frozen, at 30°, 60°, 90°: all converged.
  Frozen minus re-optimised: 0.016, 0.006, 0.002 kcal/mol. The 60° point
  has two imaginary modes (reaction coordinate and the methyl torsion at
  its maximum), as expected.
- `reproduce/fig4_frozen_ts.py` adapted to plot these points.

### 23:30 Close-out
- `reproduce/build_reaction_example.py` run: `examples/data/reaction_B.json`
  and `species_TSB.json` written; `hr1d reaction` output checked
  (residuals 1e-10 kcal/mol and 0).
- `bash reproduce/run_all.sh` and the 24 tests pass.
- MANUSCRIPT.md, RESOURCES.md updated to final numbers. No jobs running.
- Open: licence confirmation, repository visibility given the Springer PDF,
  the 2007 paper's Supplementary Information (Table 2 and 3 offsets), a
  full re-optimised scan and the lowest rotamer for TS B.

## 2026-11-30

### 05:02 TS B, lower rotamer
- Started on request: `qm/queue_tsb2.sh` (Hessian at the 240° point of the
  first frozen scan, saddle search, frequencies, frozen scan, then
  re-optimised points at 90°, 180°, 270°). Tag TSB2. Running.

### 05:10 Supplementary Information of the 2007 paper
- Supplied by the first author; copied to `paper/local/` (git-ignored).
  Two pages: Fourier coefficients of both rotors of C at 1°, 15°, 30°, 40°.
- `reproduce/si_fourier_check.py`: the paper's potentials equal this work's
  within 0.04 (4–3) and 0.06 kcal/mol (2–3). With the paper's own
  coefficients the 2–3 column of Table 2 is reproduced and the 4–3 entropy
  offset (0.43) and the Table 3 factor (1.217) persist. So neither offset
  comes from the scans.
- The printed 4–3 entropies are reproduced to 0.003 with I = 48.1 instead
  of 31.1. Origin of 48 unknown (not I(2,1), I(2,2) or I(2,3)).
- Table 3: tried temperature, reduced moment and barrier scaling; none
  reproduces both q and S. Left as unexplained.

### 06:31–07:49 TS B, lower rotamer: results
- New saddle (tag TSB2): one imaginary frequency, 406.2i cm⁻¹, 0.52 kcal/mol
  below the first. Frozen-TS scan: no point below zero, highest 1.96.
- Re-optimised points at 90°, 180°, 270° all converged; frozen minus
  re-optimised −0.001, −0.013, −0.012 kcal/mol.
- `examples/data/species_TSB.json` and `reaction_B.json` now use TSB2;
  Fig. 4 panel (a) uses TSB2. The first saddle's data stay in `data/`.
- k(298 K) of reaction B changed from 2.1e4 to 1.3e4 cm³ mol⁻¹ s⁻¹ with
  the rotamer; recorded in MANUSCRIPT.md Sect. 3.7 as a sensitivity of the
  1-D treatment to the reference geometry.
- `run_all.sh` and tests pass; RESOURCES.md refreshed (94 CPU core-hours).

### 08:15 Licence and paper files
- First author confirmed the MIT licence and explicitly authorised keeping
  the Springer article PDF and the SI PDF in the repository. SI moved from
  the git-ignored `paper/local/` to `paper/Pfaendtner_Yu_Broadbelt_TCA_2007_SI.pdf`.
- The East & Radom and Červinka PDFs remain outside the repository.

## 2026-12-02

### Gaussian log files and SMILES input (version 0.2.0)
- Request from the first author: read users' own Gaussian logs, accept
  SMILES and compute reaction thermochemistry that way. Gaussian jobs on a
  cluster (an exception to the "no HPC" rule) were considered; none was run.
- New modules: `hr1d.gaussian` (log reader, input writer), `hr1d.assign`
  (rotor-mode matching moved into the library, symmetry number from
  geometry, species builder), `hr1d.smiles` (RDKit front end, library
  layout, reaction parser), `hr1d.psi4_backend` (local runs).
  New commands: `hr1d g16`, `hr1d smiles`, `hr1d rxn`.
- Tests: 30 pass. The Gaussian reader is tested on synthetic logs only
  (`tests/fake_g16.py`).
- End-to-end run, Psi4 backend, ethanol -> ethene + water, B3LYP/6-31G(d):
  3 min wall. First result had ethanol S = 69.6 cal/mol K, 2.2 above
  experiment: the backend stored the normal modes with six
  translation/rotation rows in front, so the rotors replaced the 1124 and
  1195 cm-1 modes instead of 250 and 301. Fixed; shape check added. S is
  now 66.6.
- This run is not in the compute ledger (about 0.25 CPU core-hours).

### Gaussian 16 on the laptop; reader checked on real logs
- Gaussian 16 (Rev. A.03), macOS Intel build running under Rosetta,
  installed locally outside the repository.
- Smoke test: water, B3LYP/6-31G(d), Opt Freq. `hr1d g16` gives the same
  thermal enthalpy as Gaussian's own thermochemistry (15.652 kcal/mol) and
  S = 45.163 cal/mol K at 1 bar against Gaussian's 45.137 at 1 atm; the
  difference is R ln 1.01325.
- Structure C, UB3LYP/CBSB7, started from the Psi4 geometry
  (`qm/g16_structure_C.py` writes the inputs): E = -1077.09025 hartree,
  lowest frequencies 48.0, 87.5, 190.3 cm-1 (paper: -1077.09027; 48.6,
  88.2, 190.4). Three 30-degree ModRedundant scans, all 13 points each,
  measured dihedral follows the request exactly.
- Reactants of reaction B from SMILES alone (`hr1d smiles prepare "C[CH]Cl"`,
  `"C=CCl"`), opt+freq and one methyl scan in Gaussian.
- `reproduce/gaussian_check.py` -> `results/tables/gaussian_check.md`.
  Gaussian 16 vs Psi4: rotor potentials within 0.03 kcal/mol, rotor
  entropies within 0.012 cal/mol K, reaction B dH -18.64 vs -18.63
  kcal/mol, dS -39.07 vs -39.07 cal/mol K at 298.15 K. Gaussian 16 vs the
  paper's SI coefficients: potentials within 0.02 kcal/mol. The 4-3 entropy
  offset against Table 2 (0.42 cal/mol K) is still there, so it is not the
  potential or the program.
- The reader needed no change for real logs. One bug found in use:
  `hr1d rxn` did not find library entries made with `--name`; `ensure()`
  now searches the library by canonical SMILES. Test added.
- The 4-3 rotor's best mode has squared overlap 0.30 in Gaussian too
  (coupled torsions, MANUSCRIPT Sect. 3.8); the warning is printed.
- Kept in the repository: inputs, meta.json and species.json under
  `data/g16/`. Gaussian log and checkpoint files stay local (.gitignore).
- No timings of Gaussian are recorded here, and these runs are not in the
  compute ledger.

## 2026-12-03

### Repository made public
- The Springer article PDF and SI PDF
  were removed from the repository and from its git history (history
  rewritten and force-pushed; all commit hashes quoted earlier in this log
  changed). They are replaced by the DOI link. Local copies stay in the
  git-ignored `paper/`.
- History checked before publication: all commits use the GitHub noreply
  address; no private e-mail address or local path in any tracked file.

### README notice
- README now states that the repository is an artifact of Claude Fable 5.2,
  that outside changes are not merged, and where the usable software is.
- A separate `hr1d` software repository is planned, not yet created.

## 2026-12-26

### CLAUDE.md for visitors
- Request from the first author: a guide file so that someone who clones
  the repository can ask an AI assistant how to get started and where the
  provenance and process are recorded. `CLAUDE.md` added: what the project
  is, install and first run, a map from question to file, rules for
  answering (cite the file, keep the four sources of numbers apart, say when
  something is not recorded, do not guess at the open discrepancies), and
  what is deliberately absent. Linked from the README table.

### MANUSCRIPT Sect. 5.6 rewritten
- First author found the Gaussian section confusing: it did not say that
  the feature exists so that others can use the code as the original was
  used, with their own Gaussian log files. Sect. 5.6 now opens with that
  purpose, gives the three-step workflow, lists SMILES input and the Psi4
  backend as conveniences, and presents the Gaussian 16 run as a check that
  is separate from the reproduction. Sect. 2 lists the added modules; the
  test count there is corrected from 24 to 31. No numbers changed.

### Independent audit (OpenAI Codex) and response
- Jim Pfaendtner had OpenAI Codex audit commit `5ead24c` in a separate
  clone. Twelve findings (F1–F12). A new Claude session checked each one
  against the repository before any file was changed: 8 confirmed, 4 partly,
  none rejected. Response: `audit/response_round1.md`; checks and their
  output: `audit/checks/`; running record: `AUDIT.md`.
- **Mistakes of this work that the audit found:**
  - `reproduce/run_all.sh` rewrites `examples/data/species_C.json` without
    its electronic energy; `hr1d reaction` then gives ΔG = +675877 kcal/mol
    at 298.15 K with no error, and a second `run_all.sh` fails. Not fixed
    yet (code); a warning and the workaround are in MANUSCRIPT Sect. 5.4 and
    PROVENANCE Sect. 4.
  - The reduced moment of 48 that reproduces the paper's 4–3 block of
    Table 2 had been called unexplained. It is the I(2,2) value in the
    paper's own Fig. 7b. `hr1d`'s I(2,2) (75.2) follows the paper's text and
    does not reproduce that figure.
  - The imaginary frequencies quoted for the re-optimised TS points are
    from the Hessian at the starting geometry of each optimisation; no
    Hessian exists at the final geometries.
  - Wrong summaries of this work's own tables: Table 1 "within 0.08" (it is
    0.10); 4–3 Cv "within 0.01" (0.05 at 200 K); "one rotor per species" in
    the reaction example (the product has three); ΔG −6.99 (−6.98);
    "MP2 frequencies" for the East and Radom comparison (scaled HF); "six
    cells traced" (five); I(3,1) said to be in `inertia.py` (it is not);
    "no supplementary file was used" in the Summary.
- **Text corrected** in MANUSCRIPT.md and PROVENANCE.md on the first
  author's instruction; the list is in `AUDIT.md`. No code, test, data or
  results file changed, and no number computed by this work changed.
- **Open:** code fixes for F1, F8, F9; six frequency calculations for F6;
  an out-of-date note in CLAUDE.md; Codex's comments on the response; a
  manuscript section on the audit. All wait for the first author.

### Independent review, rounds 2 and 3
- Codex reviewed commit `41b1f09` (round 2): major revision still needed.
  It accepted three points of the response, corrected two points of its own
  first report, and listed where the corrected text still overstated.
- On the first author's instruction (round 3), the software defects were
  corrected and the text revised again. Nothing committed or pushed; left
  for his review and for Codex's retest. Record: `AUDIT.md`,
  `audit/response_round2.md`.
- **Code (F1):** `reproduce/build_examples.py` keeps the electronic energy;
  `reproduce/run_all.sh` runs the example builders before
  `gaussian_check.py`; a species has no default energy any more, and every
  reaction or rate calculation stops if one is missing. Two full
  consecutive `run_all.sh` runs in a copy: all files in `examples/data/`
  unchanged, ΔH, ΔG and ln k unchanged (differences 0). The same replay on
  `41b1f09` fails (`audit/evidence/f1_replay.txt`).
- **Code (F8–F10):** free-rotor threshold compared in consistent units
  (was wrong for kcal/mol and kJ/mol; the option is off by default and was
  not used anywhere here); symmetry numbers, temperatures, levels checked;
  `fit_fourier` warns when a scan does not close and refuses a fit the
  angles cannot determine; a rotor's replaced frequency must be in the
  list, once; path degeneracies checked, and ln(k_f/k_r) − ln Kc reported
  as well as the built-in identity; scan restart and SMILES library refuse
  files made with other settings; queue scripts create `logs/`; a negative
  scan step no longer needs an explicit count. 13 new tests (44 in all);
  10 of them fail on the old code.
- **A mistake of this session:** `audit/checks/chk1.py` counted triples
  within 0.015 and reported them as the printed Table 2 block being
  "reproduced"; it never tested 48.0 itself, and its exact-rounding test
  was computed and not used. The reviewer found this. Exact counts at 48.0:
  5 of 20 triples (S 19, E 6, Cv 19). Text corrected.
- No number computed by this work changed. No quantum chemistry was run.
  `results/` was not regenerated in the checkout; in the copies only the
  timing column of `grid_convergence.md` differs.
- **Open:** see `AUDIT.md`. In particular the saddle character of the
  re-optimised transition-state points (needs new computation of a kind the
  reviewer specifies, not six plain frequency jobs), an optional two-axis
  I(2,2), and whether the review files are published.
- **Added on the first author's decision (same day):** the two-axis reduced
  moment as a separately named option (`n="2-two-axis"`, `hr1d inertia
  --two-axis`), documented as inferred from the paper's Fig. 7b; defaults
  and I(2,1), I(2,2), I(2,3) unchanged; one more test (45). MANUSCRIPT
  Sect. 9 rewritten as an account of the review process.

### Independent review, round 3 and the response to it (26 Dec)

- The reviewer retested the uncommitted working tree. It closed the
  regeneration defect (F1) for that snapshot and verified the two-axis
  option. It found that the first corrections for F8–F10 were incomplete:
  the SMILES library still returned a species made at another level; a scan
  could be resumed under changed constraints; the pairing of rotors with
  close frequencies depended on their order. It also found two errors in
  the text written after round 2 (the free-rotor unit history was reversed;
  the largest Fig. 5 difference is 2.75 kcal/mol, not 0.26).
- Response prepared as a patch on a disposable copy, not applied to the
  checkout before the first author has read it: 21 controls written first
  (19 failed on the snapshot), then the software changes, then the text. No electronic
  structure was run. The two-pass regeneration replay passes on the patched
  copy; stored example values are unchanged. Record: `AUDIT.md`,
  `audit/response_round3.md`.
- Mistakes of this round's predecessor worth remembering: a correction
  described from memory instead of from the old code (the unit history);
  a reviewer's example quoted as its maximum; "each" and "every" used for
  lists that had only been sampled.

### Independent review, round 4 and the response to it (26 Dec)

- The patch of the previous entry was applied to the checkout after the
  first author had read it. The reviewer retested the checkout: 66 tests,
  two regeneration passes, the reduced moments and the reporting cells
  confirmed; F1 stays closed. It still asked for a major revision of the
  software, with new counterexamples: a library species rebuilt from
  30-degree scans under metadata altered to 60 degrees; a scan continued
  from a non-finite point; two equally good pairings of a rotor with
  distinct frequencies that gave different entropies; a positional
  argument of `Rotor` displaced by the scan unit added one step earlier.
- From here on the scientific reproduction and the reliability of the
  software are assessed separately (the reviewer's suggestion, the first
  author's decision).
- Response in the checkout, uncommitted: 40 tests written first (39 fail
  on the tree as it was), then the corrections. Library species now carry
  a status and are built only after the source records have been compared
  with the request; scan restart checks every stored point; an ambiguous
  pairing is refused; rotor thermodynamics are computed from relative
  levels. No electronic structure was run. The two-pass regeneration
  passes; 14 of 581 stored example values moved in the last binary digit
  and none in a printed digit. Record: `AUDIT.md`,
  `audit/response_round4.md`.
- What this round taught: a fix that makes the reported counterexample
  pass is not the same as a rule; the second library fix signed whatever
  the metadata said. And a new argument inserted in the middle of a
  constructor is a breaking change even when every test passes.
- Decisions by the first author on the response: version 0.3.0; an
  ambiguous pairing of modes is refused; old Psi4 libraries only on
  explicit request; commit and push before the reviewer's fifth round; the
  constrained transition-state Hessian analysis is not pursued and the
  claim stays open. Committed as 0.3.0: the first commit that holds the
  code changes of the review.

## 2026-12-27: fifth round of the review, and the response

- The reviewer retested version 0.3.0 (`8bbe6cd`). The archived workflow
  passed: 106 tests, the regeneration, the reduced moments, the reporting
  cells, stored data unchanged. The library did not: three of its new
  cases ended in a species marked verified that did not support the
  numbers. A Gaussian scan whose 60-degree block was a copy of the
  30-degree block (S of C wrong by 0.06 cal/mol K); a frequency record
  without normal modes, so that the rotor replaced no oscillator; a build
  record with its reasons removed. Also: values that are not numbers
  passing comparisons, lookups that did not notice added files, the
  harmonic oscillator at extreme arguments, and corrections to the text.
- The first author's instructions: reproduce each finding, failing tests
  first, no electronic structure, no commit or push. The question of the
  constrained transition-state Hessians is settled: not pursued, a stated
  limit of the reproduction.
- Response in the checkout, uncommitted. All software findings reproduced
  on 0.3.0 (`audit/checks/chk6.py`). 88 tests written first (60 fail on
  0.3.0), then the corrections: the dihedral is measured in every Gaussian
  scan geometry and compared with the requested grid (0.05 degrees); a
  library rotor must replace exactly one mode, which the normal modes must
  single out; the status of a species follows from its recorded reasons;
  every number is checked to be finite before it is compared; records are
  examined again at every lookup; warnings are repeated at every lookup;
  record schema 3. Harmonic oscillator stable over the floating-point
  range; Booleans are not numbers. 194 tests pass (191 and 3 skipped
  without the local logs); the two-pass regeneration passes; stored data,
  examples and results unchanged.
- Numbers: 4 of 581 example values changed, by 2.8e-14. Correction to the
  entry above: the 14 values changed in the previous step did not move "in
  the last binary digit"; the largest difference was 16 spacings, and the
  count depends on the thread settings (the reviewer's observation). A
  larger effect was found while checking that: the same code gives values
  that differ in 156 of 581 places, by up to 1.7e-12, between default and
  single-thread runs, all of them values with rotor levels.
- What this round taught: version 0.3.0 checked what the records said and
  not what they contained. A status word like "verified" has to be defined
  by invariants that are enforced where the species is built, where it is
  stored and where it is read back; three fixes of single counterexamples
  had not produced that. And a reference value needs the same care as the
  code it tests: the first reference for the oscillator at large argument
  was itself inaccurate, on both sides.
- Decision by the first author on the response: version 0.4.0. Set in
  `pyproject.toml`, `CITATION.cff` and `hr1d.__version__`; not committed.
- Not done, by limit: Psi4 scan records still hold no geometries,
  so their angles cannot be measured afterwards. The corrections have not
  been retested by the reviewer. Record: `AUDIT.md`,
  `audit/response_round5.md`.
- Clarification by the first author, same day: the user is meant to choose
  between Psi4 and Gaussian. Psi4 did the whole reproduction and is the
  route for people without Gaussian; reading Gaussian output was an add-on
  at the end, in case members of his group want to use the package with
  Gaussian on a cluster. The README and MANUSCRIPT 5.6 had presented Psi4
  as a convenience on top of the Gaussian route; corrected there, in
  CLAUDE.md, in the example guide and in the help text of `--backend`. The
  default stays `g16` because it starts no calculation. Consequence noted
  in the response to the reviewer (Sect. 12): the scan-angle check added
  this round exists for Gaussian only, so "verified" states less for a
  Psi4 entry; closing that needs a short Psi4 run and approval.
- Decisions by the first author, same day: records of schema 2 are rebuilt,
  as implemented; a short Psi4 run is approved to close the gap in the
  scan-angle check. Done: 13 tests first (all fail), then the Psi4 backend
  stores the geometry of every scan point and the library measures the
  dihedral in each, with the limit used for Gaussian. Real run, the first
  electronic-structure calculation since the review began: ethanol to ethene and water at B3LYP/6-31G(d), run again on 27 December 2026 with version 0.4.0: 2 scans, 26 stored geometries, largest deviation 0.0018 degrees; wall
  time 19 min 37 s on a heavily loaded laptop; not in the compute ledger. A
  Psi4 scan record without geometries now makes an entry unverified. 207
  tests pass.
- Asked by the first author: whether rotors are found and scanned
  automatically (yes, from SMILES; transition states and the conformer
  search are not), whether the install guide tells someone without
  Gaussian to use Psi4, and whether the defaults are clear. The last two
  were not clear enough: README section "Which program does the quantum
  chemistry?" and help text added. He will test the package himself as an
  independent user, on a case of his own choosing, for his editorial.


## 2026-12-27: sixth round of the review, and the response

- The reviewer (OpenAI Codex) retested the uncommitted 0.4.0 candidate.
  Confirmed: 207 tests under both thread settings, the regeneration, the
  value comparisons, the scan-angle limits. It also isolated the
  thread-dependent differences to SciPy's `eigvalsh` call, which this work
  had only suspected. Not accepted for release: three cases still ended in
  a species marked verified. (1) A Gaussian scan point took its energy
  from an earlier optimisation step when the final SCF line was missing;
  on a real scan of C that moved S(298.15) from 92.995182 to 92.995217.
  (2) A duplicate frequency hid an equally good different one in the
  choice of the replaced mode (300, 300, 494 cm-1). (3) A rotating group
  added to the metadata after the build was ignored at lookup and used by
  a fresh build. Further findings: value types, incomplete frequency
  records, undefined dihedrals, the oscillator at the ends of the number
  range, `hr1d g16` on an unfinished frequency job, `smiles run` in a
  Gaussian entry, the README as a starting document, the migration table,
  and several statements of mine that were wrong or too broad.
- Instructions from the first author for the response: reproduce before
  changing, tests first and run against a preserved copy of the
  candidate, keep 0.4.0, no calculation, no installation, no commit; and
  nothing in the documentation tailored to his own user test.
- Reproduced every finding tested (`audit/checks/chk7.py`; before and
  after in `audit/evidence/round7/`). Two of my first controls passed on
  the old code for the wrong reason (exact ties decided by rounding; a
  Boolean coordinate that only changed the geometry) and were sharpened
  before any code was changed.
- 99 tests written first: 70 fail on the candidate (57 show behaviour, 13
  a missing interface, message or a crash instead of a refusal), 29 pass
  as controls. Then the corrections: the Gaussian reader binds one energy
  to the final geometry of each point and checks every geometry; only SCF
  and MP2 energies are read; an undefined dihedral has no value; steps
  must divide 360 and lie between 1 and 120 degrees, and 360/7 is read
  back; the test for an open choice of modes asks whether any removed
  frequency can be removed fewer times at equal cost (exact, checked
  against enumeration); a lookup with all sources present rebuilds in
  memory and uses the stored files only if identical; `meta.json` has a
  closed list of fields and `top` is not one; numbers are checked before
  conversion; the full count of vibrations is required; the oscillator
  tails are formed from exp(-x/2) and checked against 420-digit
  arithmetic; `hr1d rxn` prints its plan first and has `--plan`;
  `smiles run` and the backend refuse a Gaussian entry; `hr1d g16`
  refuses an unfinished frequency job; the status is shown as "record
  checks passed".
- README rewritten from "Install" on as the one starting document:
  prerequisites, the defaults before the first command that computes,
  what the rotor rule does not know, prepare/run/collect, resuming,
  separate libraries per program, what the status means, what to do when
  something stops.
- Result: 306 tests pass with the local logs under default and
  single-thread settings (302 and four skipped without them). None of the
  593 stored example values changes against the candidate; the three real
  Gaussian entries and their records are byte for byte the same; the real
  Psi4 records of this morning's run are served and rebuilt identically;
  two regeneration passes leave the examples unchanged. No earlier test
  was changed. No calculation was run.
- Not implemented as asked, and said so in the response: correlated
  energies beyond MP2 are refused, not read; reduced frequency analyses
  are refused by the library, not marked as supported.
- What this round taught: twice now a rule was stated in the text
  ("a lookup agrees with a fresh build") before the code made it true by
  construction. The rule is now the implementation. And a control that
  passes on the old code has to be read before it is trusted, in both
  directions.
- Not committed. The corrections have not been retested by the reviewer.
  Record: `AUDIT.md`, `audit/response_round6.md`.

## 2026-12-27: seventh round of the review, and the response

- On the first author's instruction the tree of the sixth-round response
  was committed without change as `16a6443` (local, not pushed), so that
  the reviewer could examine an identified state.
- The reviewer (OpenAI Codex) ran its acceptance review on that commit
  against the finite list agreed after round 6. Every named control on
  the list passed. Recommendation: hold. Outside the list it found three
  cases in which supported input gave a wrong species without a refusal.
  (1) The real ethanol entry, relabelled as dimethyl ether in its
  `meta.json`, was served as dimethyl ether with "record checks passed":
  the library compared records with the metadata and never the metadata
  with the molecule. (2) With modes at 250.01 and 250.015 cm-1 the
  species file removed the neighbour of the mode the normal modes had
  singled out: the frequency list was rounded by NumPy and the rotor's
  own frequency by Python, and the two disagree for some values. This one
  needs no damaged record. (3) A second SCF line after the final one of a
  real frequency log changed the energy of a verified build; only the
  scan reader had counted energies per geometry. Smaller findings: a
  route written with commas read as SCF although it named CCSD(T), a
  printed symmetry number 2.9 read as 2, consent decided from a stored
  status, `--plan` crashing on a step of 0, `smiles run` reaching the
  optimiser in entries that collection refuses, and "not a number" from
  the oscillator at the largest arguments.
- All reproduced on an untouched copy of `16a6443` before any change
  (`audit/checks/chk8.py`). 231 tests written first
  (`tests/test_review_round8.py`): 126 fail on that copy and 105 pass.
- Corrections, all in version 0.4.0: an entry is compared with its SMILES
  (elements, charge, bonds from interatomic distances in any atom order,
  the index), with "contradicts" kept apart from "cannot be established";
  one rounding function for every frequency, and every built species is
  read back and compared with its assignment; the Gaussian reader divides
  a file into jobs and takes exactly one energy for the final geometry;
  the method is recognised from the route against a closed list and
  nothing defaults to SCF; plan, lookup and run share one preflight; the
  oscillator returns numbers or raises an error.
- Result: 537 tests pass with the local logs under default and
  single-thread settings (531 and six skipped without them). None of the
  593 stored example values changes against `16a6443`; the three real
  Gaussian entries and the real Psi4 library are byte for byte the same;
  two regeneration passes leave the examples unchanged. The inputs of two
  earlier tests were corrected; one of them was a "carbon dioxide" of my
  own with its atoms in the wrong order, which the new identity check
  refused. No calculation was run.
- Errors of mine in the last response, corrected: "at least five more"
  test failures where the reviewer had found at least five in total; an
  `lnq` comparison for 0.2.0, which has no such attribute; the history of
  the seven-step scan; several statements written as if they held without
  exception.
- What this round taught: the acceptance list passed in full and the
  candidate was still held. A list measures what it names. All three
  blocking cases were at joints between two pieces that had each been
  tested alone: metadata and molecule, assignment and file, scan reader
  and frequency reader. And a closed list of what is recognised refuses
  some valid input; that is the price of not guessing.
- Not committed. The corrections have not been retested by the reviewer.
  Record: `AUDIT.md`, `audit/response_round7.md`.

## 2026-12-27: eighth round of the review, and the response

- On the first author's instruction the tree of the seventh-round
  response was committed without change as `15ce4ff` (local, not pushed).
  He asked whether to push it too; it was left unpushed until a candidate
  is accepted.
- The reviewer (OpenAI Codex) ran a second acceptance review on that
  commit. The three blocking cases of round 7 were found corrected and
  every named control of the list passed. Recommendation: hold, for one
  new case outside the list. A Gaussian log file can hold several jobs,
  and the reader took the energy and the normal modes from the frequency
  job but the structure, the charge and multiplicity and the symmetry
  number from the file as a whole. With two N2 jobs (1.10 and 1.15
  angstrom) the entropy at 300 K came out as 45.8355 where the frequency
  job's own structure gives 46.0122 cal/mol/K, under "record checks
  passed". Changing the multiplicity or the charge in the frequency job
  of the stored log of C, or deleting the line, changed nothing in the
  result. Smaller findings: a list as rotor label raised a Python error;
  a new Psi4 calculation could be set up without a scan step; MP2
  spellings accepted as energies gave no level; `EUMP2` markers with
  other spacing were not seen; `hr1d rxn` started work on ethene when the
  ethanol entry was unusable. Two sentences of my last response were
  wrong: that an index must list every directory, and that the method's
  thermochemistry does not use stereochemistry.
- All reproduced on an untouched copy of `15ce4ff` before any change
  (`audit/checks/chk9.py`). 218 tests written first
  (`tests/test_review_round9.py`): 129 fail on that copy and 89 pass.
- Corrections, all in version 0.4.0. The Gaussian reader selects one job,
  the last that printed frequencies, and reads everything inside it:
  structure, energy, state, symmetry number, frequencies, modes,
  termination. Nothing is filled in from another job; a frequency job
  without a geometry is refused. The one thing taken across jobs is the
  name of the level for the frequency job Gaussian writes after an
  optimisation, under stated conditions. Files with jobs at different
  levels, numerical frequency jobs and scan files with a second job are
  refused. A list as label is a refusal with a message. A run with scans
  to make needs a scan step before anything is set up. MP2 spellings give
  a level. One pattern finds the MP2 energy. `hr1d rxn` examines all
  species before it starts anything.
- My own control beyond the reviewer's: an enumeration of 16,384 two-job
  and 4,096 three-job files, each job with its own bond length, energy,
  multiplicity and symmetry number. The held commit returned a record
  that was not the selected job's for 7,680 and 2,688 of them; the
  corrected reader for none (`audit/checks/chk9_enum.py`).
- Result: 755 tests pass with the local logs under default and
  single-thread settings (737 and 18 skipped without them). None of the
  593 stored example values changes against `15ce4ff`; the three real
  Gaussian entries and the real Psi4 library are byte for byte the same;
  two regeneration passes leave the examples unchanged. One earlier test
  fixture was changed (the made-up Opt+Freq log now has the lines a real
  one has); no assertion. No calculation was run.
- What this round taught: in round 7 I divided the file into jobs to find
  the energy and left every other field reading the whole file. The
  response then described the frequency job as the unit that is read,
  which was true of one field. A boundary introduced for one quantity has
  to be applied to all of them or the record is a mixture. The stored
  logs hid this, because their frequency jobs repeat what the
  optimisation printed.
- Committed locally for the reviewer, as its instructions allow; not
  pushed. The corrections have not been retested by the reviewer.
  Record: `AUDIT.md`, `audit/response_round8.md`.

## 2026-12-27: ninth round of the review, and the response

- The reviewer's ninth round (on commit `b06862f`, the fourth 0.4.0
  candidate): the round-8 case corrected, every named control passing,
  decision hold. Four new cases, all in the Gaussian reader: the earlier
  of two structures printed by one frequency job was returned; a
  calculation appended without a boundary supplied the termination or
  the state of an unfinished frequency job; a chain of three jobs with
  multiplicities 3, not stated, 1 was accepted; and normal-mode rows
  were taken by position, so that two exchanged lines in the stored log
  of C gave S(300 K) 95.8504836650 in place of 93.1787119526 cal/mol/K
  under a verified record (the reviewer's numbers; reproduced here).
  Also: `hr1d rxn` refused a stored species whose source records had
  been removed, which a lookup serves (my regression of the last round);
  route sections were read over six lines only; two statements in my
  last response were wrong.
- The first author's reaction to the report: a great deal of work has
  gone into the Gaussian parser, without it being clear that it is
  needed, and it has become too complicated. I proposed to narrow what
  the reader accepts; he agreed ("Narrow the contract").
- Done, with every finding repeated first on an untouched copy of
  `b06862f` (`audit/checks/chk10.py`) and the tests written before the
  changes (`tests/test_review_round10.py`, 164; 102 fail and 62 pass on
  that copy). A Gaussian log is one calculation: one job, or the two jobs
  of one "Opt Freq" input; everything else with several jobs is refused.
  One route section per job, read to its closing line. The tables of the
  final evaluation must be one structure. Every normal-mode row must
  name its atom. The reaction command reuses a stored species as a
  lookup does, and looks for outright refusals in Gaussian records too
  before it prepares anything.
- The reader did not get shorter: `gaussian.py` grew from 870 to 1,065 lines,
  because the checks of rows, tables and route sections are new. What
  went away is the selection among jobs and the comparison along chains.
- A check of my own, not taken from the report: every line of the three
  stored Opt+Freq logs and of three made-up logs deleted, repeated and
  exchanged with the next (`audit/checks/chk10_lines.py`; 39,088 damaged
  files). The held commit gave another record than the intact file for
  654 of them; the corrected tree for none. It found two defects that
  were not in the report (a block of modes dropped when its line of
  frequencies is missing; the input orientation returned when the title
  of the standard orientation is missing).
- Earlier tests changed, for the first time because the software does
  less: 25 functions of `tests/test_review_round9.py` and one of
  `tests/test_review_round8.py`; one enumeration removed. Listed in the
  response.
- Result: 917 tests pass with the local logs under default and
  single-thread settings (894 and 23 skipped without them). None of the
  593 stored example values changes against `b06862f`; the three real
  Gaussian entries and the real Psi4 library are byte for byte the same;
  two regeneration passes leave the examples unchanged. No calculation
  was run.
- What this round taught: each of the last three rounds added rules to
  read more kinds of file, and each rule had cases its author had not
  thought of. The files the package itself asks for are of one kind.
  Refusing the rest is less function and far fewer rules to be wrong
  about. That question came from the first author, not from me.
- Committed locally for the reviewer, as its instructions allow; not
  pushed. The corrections have not been retested by the reviewer.
  Record: `AUDIT.md`, `audit/response_round9.md`.

## 2026-12-27: tenth round of the review, and the response

- The reviewer's tenth round (on commit `1135093`, the fifth 0.4.0
  candidate): the rule of one calculation per file accepted, every named
  control passing, decision hold. Three cases, each an edited copy of the
  stored log of C: the charge and multiplicity, or the symmetry number,
  read from the title of the job (consent bypassed; S(300 K)
  90.4238618944 in place of 93.1787119526 cal/mol/K); a fragment of
  another calculation after the frequencies lending a termination, a
  state or a symmetry number; and the two orientation tables exchanged,
  which gave the geometry in another frame than the modes (S
  100.2370704255, verified). The numbers are the reviewer's; reproduced
  here.
- The third was my regression of the last round, and I had changed an
  earlier test in a way that hid it: the check that the stretching mode
  lies along the bond was dropped for the reversed order, and I described
  that as a changed expected value. The reviewer found it by reading the
  diff of the tests.
- The first author and the reviewer agreed to stabilise 0.4.0: correct
  these three and defer the rest to 0.4.1. Done that way. The backlog is
  `audit/BACKLOG_0.4.1.md` (15 items, each with a suggested test).
- Corrections, each small: statements are read from the lines where
  Gaussian prints them (state: its own line in the input section;
  symmetry number: its own line after the start of the frequency
  section), never from a title or an archive entry; a geometry, an energy
  or a contradicting statement after the frequency section is refused; a
  standard orientation directly followed by an input orientation of the
  same structure is one evaluation, returned in the standard orientation.
  The earlier test has its old assertions again.
- Tests first (`tests/test_review_round11.py`, 38), run on an untouched
  copy of `1135093`; before and after in `audit/evidence/round11/`.
  No stored value changed; the real entries are byte for byte the same.
  No calculation was run.
- What this round taught: a test changed to fit new code needs the same
  suspicion as the code. I had written that sentence into the last
  response as a request to the reviewer, and had not applied it myself.
- Committed locally for the reviewer; not pushed. Not retested by the
  reviewer. Record: `AUDIT.md`, `audit/response_round10.md`.

## 2026-12-28: the review ends; version 0.4.0 accepted and prepared for release

- The reviewer's eleventh and final round, on commit `090e890`: accept
  0.4.0, release without another correction cycle. The three cases of
  round 10 corrected or refused on its own files and holdouts; tests,
  regeneration, the 593 values, the real entries and the 76 scans
  confirmed (the reviewer's results; summary in
  `audit/acceptance_round11.md`). The assessment of the reproduction is
  unchanged: a substantial partial reproduction.
- Non-blocking qualifications from that round, done today as
  documentation: three Class D points given entries of their own in
  `audit/BACKLOG_0.4.1.md` (items 16 to 18), two tests added to items 2
  and 3, three statements qualified (other multi-job files, archive
  entries, the origin of output after the frequencies).
- Release documentation: `CHANGELOG.md` (release notes), the closing
  record, the acceptance recorded in README, MANUSCRIPT, AUDIT, CLAUDE
  and PROVENANCE. `CITATION.cff`: release date set to 28 December 2026.
- Nothing under `src/`, `tests/`, `data/`, `examples/`, `results/`,
  `reproduce/`, `qm/`, `experiments/` or `resources/` changed, nor the
  environment files or `pyproject.toml`
  (`audit/evidence/release_0.4.0/changed_since_acceptance.txt`). The
  accepted manifest is untouched; the release has its own.
- The documentation written today was not reviewed. No calculation was
  run. Committed locally and tagged `v0.4.0`; not pushed.
- The development cycle of 0.4.0 is closed. 0.4.1 is not started.

### First fresh installation of v0.4.0; `environment.yml` corrected
- The first author ran a fresh-install test written for him by this
  session: new clone of `v0.4.0` (`b893894`), new conda environment, then
  version check, test suite, stored reaction B, `reproduce/run_all.sh`,
  `hr1d rxn --plan`, the Psi4 example reaction, and a repeat from the
  library. macOS arm64, his own terminal.
- Result: `conda env create -f environment.yml` failed at its last step,
  `ERROR: Invalid requirement: -e . --no-deps`. Conda packages were all
  installed (checked here: Psi4 1.11, RDKit, NumPy, SciPy importable);
  `hr1d` was not. After `pip install -e . --no-deps` by hand he reported
  that every remaining step worked. His outputs were not saved, so the
  repository holds no evidence file for this run.
- Cause: the pip line in `environment.yml`. It has been there since the
  file was first written on 2026-11-29; the working environment was never
  built from it. pip 26.2.2 rejects it as well, so it is not a change in
  pip.
- Correction: the line is `-e .`. Checked with `pip install --dry-run -r`
  on a file holding that line (`Would install hr1d-0.4.0`). Not checked:
  a complete `conda env create` with the corrected file.
- README (note for people on the tag), CHANGELOG (section "After 0.4.0").
  No code, test or data change; version stays 0.4.0; tag not moved.

## 2026-12-28: version 0.4.0 published and archived

- GitHub release `v0.4.0` published (the tag at commit `b893894`), after
  the reviewer's check of the release commit.
- The first author decided to archive the release on Zenodo, with himself
  as creator: he conceived and directed the project; the record's
  description says that the code and text were produced by Claude
  Fable 5.2 and reviewed by OpenAI Codex. DOI 10.5281/zenodo.25714681.
  The archived file is the tree of the tag, made with `git archive`.
- This commit adds the DOI to `README.md` and `CITATION.cff`. It comes
  after the tag; the tag and the archive are unchanged and still say the
  repository has no DOI.

### Addendum: the fresh-installation check written down
- `examples/05_fresh_install_check.md`: the sequence the first author ran
  on 28 December, as a file, at his request; a pointer in the README.
  An addendum for clarity, not reviewed.
- The first author reports that a fresh installation with the corrected
  `environment.yml` works. No output was kept; the README sentence that
  said this had not been repeated is changed accordingly.
- Checked here in the existing environment: the version line and the
  stored reaction B at 298.15 K (ΔH −18.634, ΔS −39.072, ΔG −6.985), the
  values quoted in the file. The test count is the one in
  `audit/evidence/round11/tests_after.txt`. Nothing else was run; no
  code, test or data change.
