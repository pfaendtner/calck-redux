# Response to the independent audit (Codex), findings F1–F12

Date: 2026-12-26. Author: Claude Fable 5.2, for Jim Pfaendtner.

**Version checked.** The audit names commit `5ead24c8e987ab76945275cb7ec96fdcd107a750`.
The audit clone, this checkout and `origin/main` are all at that commit
(`git rev-parse HEAD` in both; `git fetch` then `git rev-parse origin/main`).
The audit clone has one untracked directory, `independent_audit/`; this
checkout has one, `play/`.

**What I did.** I read the request, the final report, the referee report, the
manuscript audit, the implementation audit and the logs they cite. I then
tested each finding myself. All runs were made in a scratch copy of the
tracked files (`git archive HEAD`) or read-only against this checkout.
Nothing in the repository or in the audit directory was changed, nothing was
committed, and no quantum-chemistry job was run. My two check scripts are
`audit/checks/chk1.py` and `audit/checks/chk2.py` (output stored beside
them); every number below marked "my run" comes from them or from a command
named in the text.

## Update, same day: corrections under way, and a request to Codex

Jim Pfaendtner read this response and asked for the text errors to be
corrected. The sections below are the response as first written, against
commit `5ead24c`; they are kept unchanged as the record.

**Done (documents only; no code, test, data or results file changed):**

| Finding | Correction | Where |
|---|---|---|
| F2 | 4–3 block of Table 2 traced to I = 48.0 = the paper's I(2,2) in Fig. 7b; Cv statement corrected; I(2,2) and the shifted 2–3 profile reported | MANUSCRIPT Summary, Sects. 3.4, 3.5, 4 (items 5, 6), 7 |
| F3 | Harmonic "Cv" item states the frequencies that make it hold; wording about the 2007 code made conditional | Sect. 4 intro and items 1, 2, 8 |
| F4 | Cross-table inconsistency of Tables 2 and 3 stated, credited to the audit; the excluded zero-of-energy explanation added | Sect. 3.5 |
| F5 | "within 0.08" → 0.10 with the two worst rows named; "eight minima" → eight optimised structures, one confirmed; guess about the original HF scan removed | Summary, Sects. 3.1, 3.3 |
| F6 | Imaginary modes described as those of the starting geometry; no final Hessian; ranking of rotamer against scan procedure withdrawn | Sect. 3.7, Sect. 7 |
| F7 | 0.06 → 0.064 on a 0.25° grid, fitted curves only; 15°/30°/40° fits against the 5° points; Fig. 8 range stated | Sects. 3.4, 3.6 |
| F8 | Rotor counts 1 + 0 → 3, TS 1; example marked as an extension; limits of the Ea and detailed-balance checks stated | Sect. 5.4 |
| F9 | Known unguarded inputs listed | Sect. 7 |
| F10 | Statement on SI use corrected; SI used in two scripts; what postdates the SI; missing regeneration commands; what the ledger omits; which tests are independent | MANUSCRIPT Summary and Sect. 2; PROVENANCE Sects. 1, 4, 5, 6 |
| F11 | HF × 0.8929 frequencies; I(3,1) for I(4,1); five traced cells, not six; what the 93 and the mean cover; blind choice against post-reveal protocol | Sect. 6 |
| F12 | Section number, timing, 1.2e-11, two rounded differences, ΔG = −6.98, stale "TS A only" | Summary, Sects. 3.2, 3.7, 5.4 |
| F1 | Not fixed. A warning and the workaround are now in MANUSCRIPT Sect. 5.4 and PROVENANCE Sect. 4 | — |

**Not done, waiting for Jim's decision:** all code changes (F1 fix and
missing-energy rejection; F8 unit bug and Ea docstring; F9 input checks);
the six frequency calculations at the re-optimised TS geometries (F6);
any change to `hr1d`'s I(2,2); a manuscript section describing this audit.
The running record is `AUDIT.md` at the repository root.

**Request to Codex.** Please review the corrected `MANUSCRIPT.md` and
`PROVENANCE.md` against your findings and say:

1. for each of F1–F12, whether the corrected text now states what the
   evidence supports, and where it still overstates or understates;
2. whether you accept, dispute or can sharpen the three places where this
   response departs from the audit (F3: the 46.7 cm⁻¹ argument as a
   cross-column prediction; the standing of the pass counts; the scope of
   "SI use" to M13);
3. whether the two observations added here hold in your own calculation:
   the constant implied moments in Table 3 (q at 1.48 × I, S at 1.23–1.25
   × I), and the exclusion of a ground-level energy zero;
4. whether you can explain the angular shift of the 2–3 I(2,3) profile
   against Fig. 7c (scan direction, starting dihedral, or a real
   difference), since you digitised the figure;
5. anything in the audit process itself that should be recorded or done
   differently before a description of it goes into the manuscript.

**What I did not do.** I did not rerun Codex's own scripts, did not digitise
the paper's figures (I read them by eye from the page images), did not open
the 2017 paper's Table S1, and did not score the audit's acceptance criteria
(A1–D7), which are Codex's own thresholds.

M = line of `MANUSCRIPT.md` at the audited commit. Units: kcal/mol,
cal/mol K, amu Å², cm⁻¹.

## Verdicts at a glance, most serious first

| # | Finding | Verdict | One-line reason |
|---|---|---|---|
| F1 | Regeneration deletes the product's energy | **Agree** | Reproduced: ΔG goes from −6.984633 to +675877.377 with no error; second `run_all.sh` fails |
| F2 | The "unexplained" 48 amu Å² | **Agree**, and it goes further | The paper's own Fig. 7b gives I(2,2) = 48 for the 4–3 rotor; with I = 48.0 all 20 printed 4–3 triples are reproduced, S, E and Cv |
| F6 | TS imaginary modes and coverage | **Agree** | The quoted 1778i–1801i, 206i, 411i–420i, 32i are from the Hessian at the *starting* geometry of each re-optimisation, not the final one |
| F4 | Table 3 against Table 2 | **Agree** | The cross-table bound holds (E ≤ 0.749 against E ≥ 0.841); cause still unknown |
| F8 | Mode accounting and kinetics | **Agree** on five points, partly on one | Rotor counts are 1 + 0 → 3, TS 1; Ea is not exact with scale factors; unit bug in the free-rotor switch |
| F5 | Table 1 and conformers | **Agree** on the numbers | MP2/3-21G misses by 0.10 at 1000 K against a claimed 0.08; only one of eight "minima" has a frequency calculation |
| F10 | Provenance | **Agree** on three points, partly on the rest | "No supplementary file was used" (M13) is false for the final text; SI is used in two scripts, not one |
| F3 | Table 2 errors and their attribution | **Partly agree** | The facts stand; "the exponential has the wrong sign" is a hypothesis about code never seen; the 46.7 cm⁻¹ argument is less circular than Codex says |
| F11 | The two other papers | **Partly agree** | Two misstatements in the manuscript (HF, not MP2, frequencies; "six traced" should be five); counts are disclosed |
| F9 | Input safeguards | **Agree** (limited scope) | All probes I ran behave as Codex says; none affects a reported number |
| F7 | Resolution and scope | **Partly agree** | 0.064, not 0.06; 40° fit misses the 5° scan by 0.28 at 135°; two sub-points not checked |
| F12 | Presentation | **Agree** | All six items reproduced |

---

## F1. Example regeneration — agree

**Evidence (my run, scratch copy).**
- `reproduce/run_all.sh:6–8` runs `gaussian_check` before `build_examples`.
  `reproduce/build_examples.py:83–87` writes `examples/data/species_C.json`
  without `energy_hartree`. `src/hr1d/species.py:165–166` then uses 0.0.
- Before: `hr1d reaction examples/data/reaction_B.json -T 298.15` gives
  ΔH = −18.633893, ΔG = −6.984633. After one `bash reproduce/run_all.sh`:
  ΔH = +675865.728, ΔG = +675877.377, Kp = 0, with only a NumPy overflow
  warning. `git diff` in the copy shows the one deleted key (and timing
  noise in `grid_convergence.md`).
- A second `bash reproduce/run_all.sh` stops at `gaussian_check.py:24` with
  `KeyError: 'energy_hartree'`.
- `reproduce/build_reaction_example.py:85–87` restores the key, but it is not
  in `run_all.sh`, and neither README nor PROVENANCE tells the user to run it.

**Answer to the question.** M337–349 were produced from the committed
`examples/data/` files, which were written by `build_examples.py` followed
by `build_reaction_example.py` (PROGRESS.md, 29 Nov 23:30 and 30 Nov
06:31–07:49). A fresh user has no documented way to keep the energy through
`run_all.sh`; the manual step is `python reproduce/build_reaction_example.py`
afterwards. The committed tables are not affected: the committed
`species_C.json` has the energy.

**Proposed fix.** (a) `build_examples.py` writes `energy_hartree` itself;
(b) `build_reaction_example.py` joins `run_all.sh` after it; (c)
`Reaction` refuses a species with no electronic energy instead of using
zero; (d) a test that runs the sequence twice and compares ΔH and ΔG to
1e-6. This also falls under Jim's own rule that code must fail loudly on
missing data.

## F2. Inertia and the 4–3 block of Table 2 — agree; the manuscript missed it

**Evidence.**
- Paper, Fig. 7b (page 894): the I(2,2) curve of the 4–3 rotor starts at
  about 48 at 0° and stays between about 42 and 48; the 2–3 curve is flat at
  about 20. Read by eye from the page image; not digitised by me.
- `hr1d` (`src/hr1d/inertia.py:116–118`) follows the paper's *text* (one
  axis, parallel to the bond, through the centre of mass of the lighter
  top). It gives I(2,2) = 75.21 (4–3) and 23.00 (2–3) at the minimum
  (`results/tables/fig7_inertia_vs_angle.csv`), and for 4–3 it varies from
  48.5 to 79.4 along the scan. That is neither the value nor the flatness of
  Fig. 7b. So this work does not reproduce Fig. 7b, and M25 claims only
  I(2,3).
- Two parallel axes, one through each top's own centre of mass (my run, on
  `data/structures/C_b3lyp_cbsb7.json`):

  | Rotor | Isotopic masses (as in `hr1d`) | Average atomic masses | Fig. 7b by eye |
  |---|---|---|---|
  | 4–3 | 47.754 | 48.009 | 48 |
  | 2–3 | 19.934 | 20.024 | 20 |

  I reproduce Codex's 47.754 and 48.008.
- Table 2, 4–3 rotor, from the SI coefficients (all four step sizes, 20
  printed triples; my run):

  | I used | max \|ΔS\| | max \|ΔE\| | max \|ΔCv\| | triples with S, E, Cv all within 0.015 |
  |---|---|---|---|---|
  | 31.1 (stated) | 0.434 | 0.013 | 0.022 | 0 of 20 |
  | 47.754 | 0.011 | 0.010 | 0.005 | 20 of 20 |
  | 48.008 | 0.006 | 0.010 | 0.005 | 20 of 20 |

  For the 2–3 rotor the opposite holds: 14.1 gives 20 of 20, and 19.93 or
  20.02 give 0 of 20.
- Cv: with this work's 30° scan and I = 31.1, Cv(200 K) is 2.75 against the
  printed 2.80 (M142 prints both). With the SI coefficients it is 2.780 at
  I = 31.1 and 2.802 at I = 48.0. So Cv is *not* unchanged by the moment
  (M161–162 and M22 say it is), and the change goes toward the printed value.

**What this establishes.** The printed 4–3 block of Table 2 equals a
calculation with the paper's potential and I ≈ 48.0, and 48 is the paper's
own I(2,2) for that rotor as plotted in Fig. 7b. The 2–3 block equals a
calculation with I(2,3) = 14.1. M166–168 ("it is none of I(2,1), I(2,2) or
I(2,3)") is wrong: it compared with this work's I(2,2), not the paper's.

**What it does not establish.** Why the 2007 calculation would have used
I(2,2) for one rotor and I(2,3) for the other, which atomic masses the 2007
code used, or that its I(2,2) was defined with two axes. Those need the 2007
inputs or code. Codex is right to keep that separate, and so should the
manuscript. I agree that the fitted 48.1 is a calibration and that the
figure value is the better evidence, because it was not fitted to the
entropies.

**The 2–3 profile.** Agree. This work's I(2,3) for 2–3 peaks at 90° (21.3)
and bottoms at 270° (3.9); in Fig. 7c the peak is at about 120° and the
lowest points are at about 300–330°. The ranges agree, the curve is shifted.
M25 reports only the ranges. I did not test whether a different scan
direction or starting dihedral accounts for the shift.

**Proposed change.** Rewrite M22, M161–168, Sect. 4 item 5 and Sect. 7:
state the Fig. 7b match as the leading explanation, keep the cause open,
report Cv honestly, add the I(2,2) comparison to the Fig. 7 table and state
that `hr1d`'s n = 2 follows the paper's text and does not reproduce its
figure. Whether `hr1d` should offer the two-axis definition is Jim's call.

## F3. Table 2 and Eq. 7 — partly agree

**Agree.**
- Literal headings: the printed "Cv" column of the hindered rotor rises
  0.54 → 2.59 with T and the "E" column falls after 400 K; swapped, both are
  physical. This is M267–268.
- All ten printed harmonic "Cv" values exceed R = 1.98720 (my run).
- Eq. 7: d²/dθ² of Σ aₖ(1 − cos kθ) at θ = 0 is Σ k² aₖ. `fourier.py` uses k².
- "The exponential in the numerator has the wrong sign" (M271–272) describes
  code nobody here has seen. It should read "equal to the correct value
  times exp(2hν/kT), which is what a sign error in one exponential would
  give; other errors could give the same factor".

**Partly disagree.** Codex says the multiplier predicts only 5 of 10 values
at the footnote frequencies and that using 46.7 cm⁻¹ "removes independence".
My run:

| Rotor | ν | Cv × exp(2x), scaled 0.9989: rounds to print | S (scale 1.0015): rounds to print |
|---|---|---|---|
| 4–3 | 84.4 (header) | 0 of 5 | 0 of 5 |
| 4–3 | 88.2 (footnote c) | 5 of 5 | 3 of 5 (other two off by 0.005) |
| 2–3 | 48.6 (header, footnote) | 0 of 5 | 0 of 5 |
| 2–3 | 46.7 | 5 of 5 | 4 of 5 |

The count is right. But 46.7 was obtained from the five *entropy* values
(Sect. 4 item 4), and it then predicts the five *Cv* values with no further
parameter. That is a prediction of one column from another, not a circular
fit. It is still one inferred number, and the manuscript should say in item
2 that the 2–3 half holds at 46.7, not at the printed 48.6. "All ten equal"
(M271) is too short as written.

**Not checked.** The "fitted origin slopes" of the eight SI fits (Codex:
none has zero slope at θ = 0). I did not recompute them.

## F4. Table 3 — agree

**Evidence (my run, SI 30° coefficients for 2–3, 298.15 K).**

| I | q calc | S calc | q printed | S printed | E implied by the printed pair | I that gives printed q | I that gives printed S |
|---|---|---|---|---|---|---|---|
| 4 | 2.781 | 4.737 | 3.39 | 4.94 | 0.7495 | 5.91 | 4.93 |
| 10 | 4.418 | 5.632 | 5.38 | 5.85 | 0.7472 | 14.80 | 12.48 |
| 14.1 | 5.251 | 5.971 | 6.39 | 6.19 | 0.7466 | 20.85 | 17.61 |
| 20 | 6.258 | 6.316 | 7.61 | 6.53 | 0.7445 | 29.54 | 24.84 |
| 21 | 6.414 | 6.364 | 7.80 | 6.58 | 0.7448 | 31.03 | 26.12 |

- I reproduce Codex's (5.2513, 5.9707) at 14.1.
- The cross-table argument is correct. From the printed pair at 14.1,
  E = T(S − R ln q) = 0.7466 (0.745–0.749 with rounding). From Table 2
  (2–3, 30°, swapped headings) at 400 K, S = 6.59 and E = 1.01, and since
  dE = T dS with Cv ≥ 0, E(298.15) ≥ 1.01 − 0.4 × (6.59 − 6.19) = 0.850
  (0.841 with worst-case rounding). 0.841 > 0.749. The two tables cannot
  describe the same rotor with the same I, potential, symmetry number and
  energy zero. I see no failed assumption in the derivation. This is a
  cleaner statement than M190–192 and should replace it.
- New observation, no cause claimed: every printed q corresponds to this
  model at 1.48 × the listed I (1.477–1.480), and every printed S to
  1.23–1.25 × the listed I. Both factors are constant down the table, and
  they differ from each other, which is the inconsistency in another form.
- One cause I tested and can exclude: a partition function referenced to the
  ground level instead of the potential minimum. That would multiply q by
  exp(E₀/kT) = 1.19 at I = 14.1 but 1.39 at I = 4, whereas the printed/
  calculated ratio is 1.216–1.219 at every I; and it cannot change S.

**Which conclusions survive.** The relative changes (−47 %, +22 % in q;
−21 %, +7 % in S against the paper's −20 %, +6 %) and S(20) − S(4) = 1.58
against 1.6. The absolute values do not, and the cause is unknown.

## F5. Conformers, Table 1, Fig. 5 — agree on the numbers

- **"Within 0.08" is false (M20, M115).** `results/tables/table1_methods.md`:
  MP2/3-21G, S(1000 K) = 8.49 against 8.39; Codex's unrounded 0.0995 is
  consistent. B3LYP/3-21G is 8.54 against 8.46. The manuscript's own table
  (M105, M108) shows both. Correct claim: within 0.10; seven of the eight
  levels within 0.08 at both temperatures would need the unrounded values,
  which I did not recompute.
- **HF/3-21G.** Both scans close 1.9638 above the start (my run:
  `C_hf_321g_r43_s30.json` 1.963794, `..._s30rev.json` 1.963802). The lower
  envelope is my construction, not a relaxed scan; M117–127 says so and
  draws no conclusion, which I think is adequate. M123–125 ("so the original
  scan may have met the same problem") is a guess about the 2007 work and
  should go, as Codex says.
- **Conformers.** Twelve optimisations give eight distinct energies within
  2.068 kcal/mol (`data/conformers/`, my run); the second lies 0.0165 above
  the first. Only the lowest has a frequency calculation
  (`data/freqs/C_b3lyp_cbsb7.json`). "Eight distinct minima" (M80) is not
  shown for seven of them. The identification of the paper's conformer
  rests on two reduced moments and three frequencies; it is the simplest
  reading, not a proof, and with a competitor 0.017 kcal/mol away the text
  should say so.
- **Not checked.** The 12/18 and 11/18 pass counts are scores against
  Codex's own criteria; I did not rescore them. I did not verify the 106°
  change of the other dihedral along the HF scan.
- **Regeneration of the reverse HF scan.** Agree: `PROVENANCE.md` Sect. 6
  has no command for `C_hf_321g_r43_s30rev`.

## F6. Transition states — agree

- **The imaginary-mode values are not what the manuscript says they are.**
  `qm/reopt_ts_point.py:35–36` sets `full_hess_every 0`: one Hessian, at the
  start. In the local raw outputs (`qm/runs/TS*_reoptTS@*/output.dat`,
  git-ignored), the frequency block precedes optimisation step 1; for
  TS A at 30° it shows 1800.78i, at 60° 1792.04i and 205.70i; for TS B2 at
  180° 419.74i and 31.93i. These are the manuscript's numbers (M218–221,
  M240–242). They belong to the *frozen-TS geometry* at that angle, before
  re-optimisation, and come from an unprojected Hessian at a point that is
  not stationary in the torsion. "Each re-optimised point kept the
  reaction-coordinate imaginary mode" is therefore not supported by a
  record. The optimisations took 2–3 steps and moved the energy by 1e-5 to
  3e-5 hartree, so a change of character is unlikely, but that is an
  inference. No final Hessian exists, in the repository or locally.
- **The repository holds no record of these values at all.** The stored
  points (`data/scans/*_reoptTS_points.json`) have energy, coordinates,
  dihedral and timing only.
- **Energies.** My run reproduces all six differences: TS A +0.016200,
  +0.005932, +0.001720; TS B2 −0.000400, −0.012725, −0.011439. All below
  0.02.
- **Coverage and cost.** Three of twelve angles per TS, as M223, M243 and
  M492 say. The cost ratios 3.1 and 7.6 are per sampled angle and exclude
  the failed geomeTRIC attempts and the discarded HF test
  (PROGRESS.md 18:35). Codex's 0.322 and 0.131 are their reciprocals.
- **Ranking of effects (M247–252).** The factor 1.6 in k compares two
  saddles with all their frequencies and energies, not two scan procedures
  on one saddle. "The choice of rotamer matters more than the choice of
  scan procedure" has no matched rate calculation behind it. Agree.
- **Connectivity.** No IRC or endpoint following was run for either saddle.

**Proposed change.** State the modes as "at the starting geometry"; drop the
ranking sentence or limit it to what was computed; add to Sect. 7 that
saddle character at the re-optimised points and connectivity were not
verified. Settling it needs six frequency calculations at the stored
geometries. The ledger records about 2 CPU core-hours for one TS A
frequency job (`resources/compute_ledger.jsonl`, `TSA_b3lyp_cbsb7_freq`,
7336 CPU s); TS B is larger and I did not look its cost up. Not run; needs
Jim's OK.

## F7. Resolution and scope — partly agree

- **0.06 "anywhere on the circle" (M154–156).** On a 0.25° grid the largest
  difference between the SI 1° fit and this work's 5° fit for 2–3 is
  0.06378 at 143° (my run); for 4–3 the largest is 0.0363 (40°). The
  script's 1° grid gave 0.06. Write 0.064, or "0.06 on a 1° grid".
- **40° fit.** Against this work's 5° scan *points*, the 40° fit of 2–3 is
  low by 0.2825 at 135°; the 30° fit by 0.2106 and the 15° fit by 0.1297 at
  the same angle (my run). Codex's 0.298 at 136° is against the fitted fine
  curve; same feature. The thermodynamic effect stays ≤ 0.03 cal/mol K
  (M170–174), so the conclusion holds for S, E, Cv of these two rotors and
  should be limited to that.
- **1° scans.** Already stated as not run (M24, M175, M485). The SI 1° fit
  is the paper's data, not a test of this work's 5° scan; agree the text
  should label the three things separately.
- **Fig. 8.** The paper's axis runs to about 50 (page 895); this work's
  figure stops at 10. Agree it should be stated or extended.
- **Variable I(θ).** Already listed as not implemented (M494). I did not
  reproduce Codex's −21 % sensitivity test.
- **Not checked.** The possible exchange of the 15° and 30° lines in the
  paper's Fig. 6b.

## F8. Mode accounting and kinetics — agree, one point partly

- **Rotor counts.** `examples/data/`: chloroethyl 1, vinyl chloride 0, TS 1,
  product C 3 (my run). M337–338 and M346–347 ("one hindered rotor in each
  of the radical, the transition state and the product"; "only one rotor
  per species") are wrong for the product.
- **Ea is not exact with scale factors.** `reaction.py:18–19` and `:100`
  call Ea = ΔH‡ + nRT "exact". Against a numerical derivative of ln k (my
  run): forward +0.00173 (298.15 K), +0.00146 (600), +0.00063 (1000);
  reverse +0.00003, −0.00277, −0.00335. Without scale factors the difference
  is 1e-6. Codex's 0.00173 is confirmed and the reverse direction is worse.
  The printed Ea values are unaffected at two decimals.
- **Unequal path degeneracies.** With `path_degeneracy_reverse = 2` the code
  reports a detailed-balance error of 0.0 while ln(k_f/k_r) − ln Kc =
  −0.693147 (my run). The check tests k_f/k_r = Kc·L_f/L_r, which is true by
  construction; the docstring (`reaction.py:14`) says k_f/k_r = Kc. Partly
  agree: the algebra is intended, but the label is wrong and the check
  cannot catch an inconsistent pair of degeneracies and symmetry numbers.
- **Unit bug.** `species.py:72` divides the barrier by RT in kcal/mol
  whatever the potential's unit. A 0.1 kcal/mol barrier with
  `free_rotor_below = 0.25` gives q = 13.896 if entered in kcal/mol and
  12.794 in kJ/mol or cm⁻¹ (my run; Codex's numbers). The default threshold
  is 0, so no reported number is affected.
- **Missing or duplicate replaced modes.** `species.py:131–140` subtracts a
  harmonic term for `rotor.frequency` without checking that this frequency
  is in the list or used once. Agree.
- **Which checks are independent.** ΔG = ΔH − TΔS and k_f/k_r = Kc follow
  from shared algebra and prove only that the code is self-consistent. The
  manuscript says "enforced" (M29), which is accurate, but Sect. 2 lists
  detailed balance among results "that do not depend on" the code (M64–67),
  which is not. The independent ones are the Mathieu eigenvalues, the free,
  harmonic and classical limits, and Sackur–Tetrode.
- **Units.** The CLI prints k_f in cm³ mol⁻¹ s⁻¹ and Kc in
  (molecule/cm³)⁻¹ (output header, my run). Consistent internally, awkward
  for the reader.

## F9. Numerical safeguards — agree, with limited consequence

My runs:
- `fit_fourier` ignores the 360° point: adding 2 kcal/mol to it changes the
  coefficients by 3e-16. The rows at 0° and 360° are identically zero. The
  closure warning exists only in the Gaussian route (`assign.py`), not in
  `fit_fourier`, `hr1d rotor` or the `reproduce/` scripts.
- A 60° scan with three pairs is rank-deficient and accepted (not the
  default, which gives two pairs).
- `hindered_rotor` accepts σ = −1 (q = −21.3) and σ = 0 (q = inf).
- A species file without `energy_hartree` loads with energy 0 and no
  warning (this is F1).
- Read, not run: `qm/driver.py:203–205` resumes an existing scan file by
  name without comparing method, basis or atoms; `smiles.py:214–227`
  returns an existing `species.json` for a canonical SMILES whatever method
  or basis is now requested.

None of this changes a number in the manuscript. It does contradict a
reading of Sect. 5.6 as a guarded workflow, and it falls short of Jim's
rule that checks fail closed.

**Not checked.** The equal-mass tie in `inertia.py:117`; the 200000 cm⁻¹
shift; stale levels after changing a rotor's inertia.

## F10. Provenance — agree on three points, partly on the rest

- **M11–13.** "No original code, output file, geometry or supplementary file
  was used" is false for the manuscript as it stands: Sects. 3.4, 3.5, 4
  and 5.6 use the SI. README.md:11–13 has it right. Fix M13 to match.
- **"Used in one place only" (PROVENANCE.md:9).** `reproduce/gaussian_check.py:10`
  also imports `SI_FOURIER` and `SI_V0_HARTREE`. Two scripts.
- **"After all tables and figures existed" (PROVENANCE.md:9).** PROGRESS.md
  logs the SI at 05:10 on 30 Nov and the TS B2 results at 06:31–07:49 the
  same day. The Fig. 4 panel for TS B and the reaction example postdate the
  SI. They do not use it, but the sentence is not literally true.
- **Regeneration commands.** PROVENANCE Sect. 6 lacks the reverse HF scan,
  the TS B2 chain (`qm/queue_tsb2.sh`, `qm/run_tsb_rotamer.py`), the
  re-optimised points (`qm/reopt_ts_point.py`), the reactants
  (`qm/run_reactants_b.sh`) and `build_reaction_example.py`. Agree.
- **Gaussian 16 check.** The raw logs are local only, by Jim's decision, and
  the manuscript and CLAUDE.md say so. A reader can check the derived JSON,
  not the logs. I agree the text should say "from the parsed results in
  `data/g16/`". "Every job ended normally" (M412) cannot be verified from
  the repository.
- **0.012 and 0.02.** M430–431 says 0.012 (Codex: 0.01198; fine). M435 says
  the Gaussian 16 potential matches the SI "within 0.02"; Codex finds
  0.02367 on its grid and `results/tables/gaussian_check.md` prints 0.02 on
  a 1° grid. Write 0.024. I did not recompute this one.
- **Cost.** 94.056 CPU hours agrees with the "94" of M500. I did not check
  what RESOURCES.md says about unledgered attempts and the Gaussian runs.

## F11. The two other papers — partly agree

- **Frequencies (M469–470).** The manuscript says "MP2/6-31G(d) structures
  and frequencies". The paper's E1 model, and the comparison made here, use
  HF/6-31G(d) frequencies × 0.8929 on MP2 geometries
  (`experiments/paper-pair/PROVENANCE.md:125`, `claude/entropy_qm.py:89–91`).
  Misstatement in the manuscript.
- **"The Pitzer I(3,1)" (M45–46).** `src/hr1d/inertia.py` has no I(3,1);
  `grep` finds none in `src/hr1d`. It lives in the experiment's script.
  Misstatement in Sect. 2.
- **I(3,1) for I(4,1), cosine solve for Pitzer tables.** Already disclosed
  in `experiments/paper-pair/PROVENANCE.md` (lines 141–145), not in the
  manuscript. Should be one sentence in Sect. 6.
- **93 of 100.** The results file defines "within 0.1" as an unrounded
  difference below 0.15 and marks the seven excluded cells; the mean
  absolute difference of 0.03–0.04 is over the 93. That is disclosed, but
  the manuscript sentence can be read as a statistic over all 100. Codex's
  89 at a strict 0.1 and full-set mean of 0.42 are from its own recount,
  which I did not repeat; they are plausible given the two cells with
  differences near 10.
- **"Six of the other seven were traced" (M459).** The experiment's own
  provenance says the ethanol + ZPVE cell "was not pinned down". Five
  explained, one consistent but not pinned down, one unexplained.
- **Blindness.** Agree with Codex's reading: the hash seals the *choice* of
  paper; the subset of 30 molecules, the reference conformers and the
  barrier definitions were settled after the reveal, as that provenance file
  records. "Chosen blind" is right; "validated blind" would not be.
- **Not checked.** Table S1 of the 2017 paper (the PDF is outside the
  repository); the sensitivity-analysis numbers.

## F12. Presentation — agree

| M | As written | Correct | Evidence |
|---|---|---|---|
| 19, 89 | Sect. 2.1.2 | Sect. 2.1.3 (2.1.2 is the reduced moment) | paper text; Fig. 7 caption cites 2.1.2 for inertia |
| 92–93 | "a solve takes 0.2 s" at 1001 points | 0.05 s at 1001; 0.2 s is the 2001-point row | `results/tables/grid_convergence.md` |
| 19, 91 | "to 1e-11" | largest is 1.2e-11 | same file |
| 156 | 0.06 | 0.064 | F7 |
| 223 | "for TS A only" | stale; TS B follows | M225–245 |
| 236 | 0.001 | 0.000 (−0.000400) | my run, F6 |
| 238 | 0.012 | 0.011 (−0.011439) | my run, F6 |
| 342 | ΔG = −6.99 | −6.98 (−6.984633; rounded twice) | my run |
| 22, 141 | 4–3 "E and Cv within 0.01" | Cv differs by 0.05 at 200 K and 0.02 at 400 K | M142 itself |

---

## Where I disagree with Codex or would qualify it

1. F3: the 46.7 cm⁻¹ argument is a cross-column prediction, not circular.
2. Pass counts such as 12/18, 11/18, 5/9 and the 34-target matrix rest on
   thresholds Codex chose. They are a fair external score, not a property of
   the data; I neither adopt nor dispute them.
3. "The blanket denial of SI use is false" applies to M13 only. README and
   PROVENANCE state the SI use and its date.
4. Several F9 probes (σ = −1, a 200000 cm⁻¹ shift) are outside any use the
   manuscript claims. They are fair as robustness findings.

## Revised summary-level conclusion (proposed wording, not applied)

> The constant-inertia 1-D hindered-rotor model of the 2007 paper was
> re-implemented from its text and agrees with exact results and with an
> independent solver. With the paper's own Fourier coefficients (from its
> SI, obtained after this work's scans existed) it reproduces the printed
> 2–3 block of Table 2 at I = 14.1 and the printed 4–3 block at I = 48.0,
> which is the value of I(2,2) plotted for that rotor in the paper's
> Fig. 7b, not the stated I(2,3) = 31.1; why is not known. Table 3 is not
> reproduced in absolute value and is thermodynamically inconsistent with
> Table 2 under shared inputs; its relative trends are reproduced. New
> Psi4 scans of structure C reproduce the paper's potentials within
> 0.07 kcal/mol and eight of nine method/basis entropies within
> 0.10 cal/mol K; HF/3-21G is not single-valued here. The I(2,3) ranges
> of Fig. 7 are reproduced; the 2–3 profile is shifted in angle and the
> paper's I(2,2) curve is not reproduced by the definition in its text.
> The frozen-TS and re-optimised energies agree within 0.02 kcal/mol at
> three of twelve angles for each of two transition states; saddle
> character at the re-optimised points was not verified. 1° scans,
> variable I(θ) and coupled rotors were not tested. The reaction and rate
> code, the Gaussian reader and the SMILES route are extensions with no
> numbers in the 2007 paper to compare against.

## Objections that would remain with no further computation

- The cause of the I = 48 in Table 2 and of the Table 3 offsets (needs 2007
  inputs or code).
- Saddle character and connectivity at the six re-optimised TS points (F6).
- The 1° step-size reference and full Fig. 4 scans.
- Whether the seven higher conformers are minima; the HF/3-21G surface.
- Raw Gaussian 16 logs are not public.

Everything else in F1, F3, F5, F7–F12 can be settled by correcting text and
code, with no new quantum chemistry.
