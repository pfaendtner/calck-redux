# An independent, laptop-scale reproduction of "The 1-D hindered rotor approximation"

*Prepared by Claude (Anthropic, model `claude-fable-5-2`) working as a coding
agent on the first author's laptop, 29 November 2026. Reviewed by J. Pfaendtner.
Revised 26 December 2026 during an independent review that is still in
progress (see the note in Sect. 1 and `AUDIT.md`).*

**Paper reproduced:** J. Pfaendtner, X. Yu, L. J. Broadbelt, *Theor. Chem. Acc.*
**118**, 881–898 (2007), doi:10.1007/s00214-007-0376-5.

## 1. Summary

The paper's method was re-implemented from its text as a small Python package
(`hr1d`), and its electronic-structure data were regenerated with Psi4 on one
laptop. No original code, output file or geometry was used. The paper's
Supplementary Information was obtained on 30 November 2026, after the scans
and the tables for structure C existed. No quantum-chemistry calculation
used it. It is used, and marked, in the comparisons of Sects. 3.4, 3.5, 4
and 5.6, which depend on it by construction. Some printed values of the
paper are inputs to this work rather than targets: the reduced moments 31.1
and 14.1 used for Table 2, and the frequencies and scale factors it quotes.

An independent review of this work (OpenAI Codex, eleven rounds from 26 to 28 December 2026; the first ten on 26 and
27 December 2026) found errors in earlier versions of this text and defects
in the software. Its assessment has two parts, which are kept apart here.
On the reproduction: a substantial partial reproduction of the 2007 paper,
unchanged since its first round; the stored example and the sampled
energies can be used within the limits stated in Sects. 3 and 7. On the
software: the archived workflow passes (the tests, the regeneration, the
reduced moments and the reporting cells it checked), but none of the
three 0.4.0 candidates was accepted for release. In its sixth round the reviewer found
that the library that builds species automatically still marked as
"verified" three kinds of entry whose records did not support the
thermochemistry (a Gaussian scan energy taken from an earlier optimisation
step, a replaced mode that the normal modes left open, and a rotating
group that had been changed after the build). In its seventh round, on the
second candidate (commit `16a6443`), the named acceptance controls passed,
and three further cases outside them gave a wrong species without a
refusal: a library entry relabelled as another molecule, a rotor whose
replaced mode changed when the species file was written, and a Gaussian
frequency log with two different final energies. In its eighth round, on
the third candidate (commit `15ce4ff`), those three were corrected and the
named controls passed again, and one further case outside them was found:
a Gaussian log file that holds several jobs was read in parts, the energy
and the normal modes from the frequency job and the structure, the state
or the symmetry number from another job, with a wrong entropy and a
verified record. In its ninth round, on the fourth candidate (commit
`b06862f`), that case was corrected and the named controls passed again,
and four further cases outside them were found, all in the reading of
Gaussian log files: the wrong one of two structures printed by one job, a
calculation appended without a boundary, a contradiction across a chain
of three jobs, and exchanged rows of the normal modes, which in a real
log gave another entropy under a verified record. The answer narrowed
what the Gaussian reader accepts (one calculation per file; Sect. 5.7,
eighth step). In its tenth round, on the fifth candidate (commit
`1135093`), the reviewer accepted that decision, found the named controls
passing, and held the candidate for three further cases in edited copies
of a real log: the state or the symmetry number read from the title of a
job, a fragment of another calculation after the frequencies, and the two
orientation tables in reversed order. This revision corrects those three
(Sect. 5.7, ninth step) and keeps the version
number 0.4.0. In its eleventh and final round (28 December 2026) the
reviewer retested that state, commit `090e890`, and accepted version
0.4.0 for release under the agreed stopping rule: the three cases
resolved, the frozen list of controls and the numerical checks passing,
and no further blocking case found in a supported workflow
(`audit/acceptance_round11.md`). The acceptance is of that commit against
that list; it is not a statement of general reliability, and the
assessment of the reproduction is unchanged. By agreement of the first
author and the reviewer the remaining, non-blocking points are deferred to
a later version (`audit/BACKLOG_0.4.1.md`). The text changes made after
the acceptance (this paragraph among them) were not reviewed. No human
scientist has yet checked the figure comparisons.
Open scientific questions are listed in Sect. 7 and are not closed by
these corrections. Sect. 9 describes the review; the record is in
`AUDIT.md`.

| Paper item | Status | Agreement |
|---|---|---|
| Structure C, lowest frequencies (Sect. 5) | reproduced | 50.0, 87.9, 191.4 cm⁻¹ against 48.6, 88.2, 190.4 |
| Reduced moments I(2,3) at the minimum | reproduced | 31.0 and 14.1 amu Å² against 31.1 and 14.1 |
| Grid convergence, 1001 points (Sect. 2.1.3) | reproduced | converged to about 1e-11 cal/mol K; 501 points already suffice |
| Table 1: nine method/basis combinations | reproduced for 8 of 9 | S within 0.10 cal/mol K and q within 4 % for eight levels (six of them within 0.08); HF/3-21G is ill-defined (two branches of the scan). The curves of Fig. 5 were not compared point by point here |
| Table 2, 2–3 rotor, hindered rotor | reproduced | every S, E, Cv entry of the 30° block within 0.01 (hindered-rotor headings read as S, E, Cv) |
| Table 2, 4–3 rotor, hindered rotor | partly | this work's 30° scan with the stated I = 31.1: E within 0.01, Cv within 0.05, S lower than printed by 0.40–0.43 cal/mol K and close to the paper's Table 1 (4.34, or 4.33 with this work's own moment of 31.0, against 4.32 at 200 K). With I = 48.0 exactly, close to the I(2,2) value plotted for this rotor in the paper's Fig. 7b, all four of the paper's SI fits agree with the printed block within 0.006 in S and 0.010 in E and Cv; 5 of the 20 printed triples are matched in every digit. The inputs actually used for Table 2 are not known (Sect. 3.4) |
| Table 2, harmonic-oscillator columns | anomalies characterised | the printed entropies and energies follow from about 88.2 and about 46.7 cm⁻¹; the printed "Cv" values are not physical heat capacities (Sect. 4) |
| Table 2, Fig. 6: scan step size | reproduced for 5°, 15°, 30°, 40° | for these two rotors, S from the 15°, 30° and 40° scans differs from the 5° scan by at most 0.03 cal/mol K, E by 0.01 kcal/mol and Cv by 0.054 cal/mol K; the 1° reference scan was not run. The paper's fitted 1° potential (from its SI) and this work's fitted 5° potential differ by at most 0.064 kcal/mol |
| Fig. 7: reduced moments along the scans | partly | I(2,3) ranges 22.4–38.8 and 3.9–21.3 against 22–39 and 4–21, but the 2–3 curve has a different angular profile, with displaced extrema; I(2,1) agrees at the minimum; the paper's I(2,2) curves (panel b) are not reproduced by this work's implementation of the definition in its text (Sect. 3.5) |
| Table 3: sensitivity to the reduced moment | trends reproduced | relative changes match; the printed q is larger by a nearly constant factor (1.214–1.217 at 298.15 K), also with the paper's own Fourier coefficients; the printed Table 3 is not consistent with the printed Table 2 if both used the same inputs (Sect. 3.5) |
| Fig. 8: entropy against I and V | reproduced over the range tested, I = 0.1–10 | S difference 2.07 cal/mol K, identical to the text; the paper's axis runs to about 50 |
| Fig. 4: frozen against re-optimised transition state | energies reproduced at selected angles | TS A and TS B: the two procedures differ by at most 0.02 kcal/mol (absolute) at the three angles tested for each; saddle character at the re-optimised points was not verified (Sect. 3.7) |
| Rate coefficients (the paper's Sect. 4 describes its code Calck) | implemented and tested, no paper numbers to compare | internal consistency enforced; what that does and does not show is in Sect. 5.4 |

A second, separate exercise (Sect. 6) reproduced parts of two other papers
chosen blind by the author and by Claude.

## 2. What was built

`hr1d` implements the paper's Eqs. 1–16:

* `fourier.py`: least-squares Fourier fit of the scanned potential (Eq. 3),
  with the curvature and fit-quality diagnostics of Sect. 2.1.1.
* `solver.py`: energy levels of the 1-D torsional Schrödinger equation
  (Eq. 1) by the Fourier grid Hamiltonian method, and by an independent
  plane-wave (free-rotor basis) method used as a cross-check.
* `thermo.py`: partition function, S, E, Cv by direct summation over levels,
  plus harmonic-oscillator, free-rotor and classical references.
* `inertia.py`: reduced moments of inertia I(2,1), I(2,2), I(2,3) from
  Cartesian coordinates and a bond. I(2,2) follows the paper's text (one
  axis through the centre of mass of the lighter top); see Sect. 3.5 for how
  that differs from the paper's Fig. 7b. A separately named option gives
  a two-axis estimate that approximates the two equilibrium values in that
  figure (47.8 and 19.9 amu Å² with isotopic masses, 48.0 and 20.0 with
  average atomic masses); it is not used by default. (The Pitzer I(3,1) used in Sect. 6
  is in `experiments/paper-pair/claude/compare_with_paper.py`, not in the
  package.)
* `species.py`: whole-molecule thermochemistry in which chosen normal modes
  are replaced by hindered rotors, with Scott–Radom frequency scaling.
* `reaction.py`: reaction enthalpy, entropy and Gibbs energy, equilibrium
  constants, and transition-state-theory rate coefficients in both directions.
* `cli.py`: the `hr1d` command (`fit`, `rotor`, `inertia`, `species`, `reaction`).

Added after the reproduction, so that the code can be used as the original
was, with a user's own Gaussian calculations (Sect. 5.6):

* `gaussian.py`: reads Gaussian optimisation, frequency and relaxed-scan log
  files; writes Gaussian input files.
* `assign.py`: decides which harmonic mode each rotor replaces and builds
  the species description.
* `smiles.py` and `psi4_backend.py`: input from SMILES strings, and
  local calculations with Psi4 as the alternative to Gaussian (the user
  chooses; Sect. 5.6 says why both exist). They add the commands
  `g16`, `smiles` and `rxn`.

66 unit tests (in a clone 65 run and one is skipped, because it needs
Gaussian log files that are not in the repository). Some check the code against results that do not
depend on it: exact Mathieu eigenvalues, the free-rotor, harmonic and
classical limits, and the Sackur–Tetrode entropy. Others are checks of
internal consistency, which a wrong input would also pass: the two solvers
against each other (they share the potential and the constants), fit round
trips, synthetic Gaussian logs (which test the reader's logic, not the
variety of real Gaussian output), detailed balance, and the van 't Hoff,
Gibbs–Helmholtz and Arrhenius relations (tested without frequency scale
factors). 176 were added during the review (14 after its second
round, 21 after its third, 40 after its fourth, 101 after its fifth); most are negative
controls, which check that invalid input is refused, each with a positive
control (Sect. 5.7). The tests cover the cases they name. Three times during the
review a passing suite was followed by new counterexamples, so a passing
suite is not evidence of general reliability.

Electronic structure: Psi4 1.11 with geomeTRIC, density-fitted integrals,
unrestricted wavefunctions for radicals. CBSB7 was assembled as 6-311G(d,p)
on H, C, O and 6-311G(2d) on Cl. Differences from the paper's Gaussian 03
protocol are listed in PROVENANCE.md, Sect. 3.

## 3. Results

Units follow the paper: kcal/mol, cal/mol K, amu Å², cm⁻¹.

### 3.1 Structure C

Twelve starting geometries of CH3–CHCl–CH2–C•HCl gave optimised structures
at eight distinct energies (counting energies closer than 0.001 kcal/mol as
one; the structures were not compared geometrically) within 2.07 kcal/mol
at UB3LYP/CBSB7. Frequencies were
computed for the lowest only, so only that one is confirmed as a minimum.
It has I(2,3) = 31.0 (4–3 bond) and 14.1 (2–3 bond), as the paper's
conformer does (31.1 and 14.1), and it is taken to be the same conformer on
that basis and on the three lowest frequencies; the paper gives no geometry
to compare. A second structure lies 0.017 kcal/mol higher. Lowest harmonic
frequencies: 50.0, 87.9, 191.4 cm⁻¹ (paper: 48.6, 88.2, 190.4).

Highest sampled points of the 30° relaxed scans: 5.83 kcal/mol (4–3, three
unequal wells), 3.85 (2–3) and 3.47 (methyl, 4–5). These are maxima over the
scan points, not located saddle points.

### 3.2 Numerical convergence (Sect. 2.1.3)

With 1001 grid points the entropy and energy agree with the plane-wave
solution to about 1e-11 (largest 1.2e-11 cal/mol K) for all three rotors at
the six temperatures tested between 100 and 1500 K, and a solve took about
0.05 s in the stored run (timings vary from run to run). 501 points are already converged. Table: `results/tables/grid_convergence.md`.

### 3.3 Method and basis set (Table 1, Fig. 5)

4–3 rotor; each level uses its own optimised structure, scan and reduced moment.

| Method | Basis | Barrier | I(2,3) | S(200 K) this work | paper | S(1000 K) this work | paper |
|---|---|---|---|---|---|---|---|
| HF | 3-21G, lower envelope of forward and reverse scans | 7.06 | 33.3 | 3.59 | 3.34 | 8.53 | 8.27 |
| HF | 3-21G, forward scan only | 7.57 | 33.3 | 3.24 | 3.34 | 8.29 | 8.27 |
| HF | 6-31G(d) | 7.02 | 31.2 | 3.25 | 3.27 | 8.38 | 8.38 |
| HF | CBSB7 | 6.93 | 31.1 | 3.31 | 3.32 | 8.40 | 8.40 |
| MP2 | 3-21G | 7.03 | 34.2 | 3.68 | 3.60 | 8.49 | 8.39 |
| MP2 | 6-31G(d) | 6.79 | 31.8 | 3.71 | 3.70 | 8.49 | 8.47 |
| MP2 | CBSB7 | 6.58 | 32.5 | 3.75 | 3.70 | 8.57 | 8.53 |
| B3LYP | 3-21G | 6.49 | 33.7 | 4.23 | 4.17 | 8.54 | 8.46 |
| B3LYP | 6-31G(d) | 6.08 | 31.2 | 4.17 | 4.16 | 8.59 | 8.58 |
| B3LYP | CBSB7 | 5.83 | 31.0 | 4.33 | 4.32 | 8.63 | 8.63 |

In these numbers the choice of method moves the entropy more than the
choice of basis set at 200 K: B3LYP is above HF by 0.92 (6-31G(d)) and 1.02
cal/mol K (CBSB7), while the three basis sets span 0.06 (HF, without
3-21G), 0.07 (MP2) and 0.16 (B3LYP). At 1000 K the HF–B3LYP difference is
0.21 and 0.23 for the two larger basis sets. Eight levels agree with the
paper within 0.10 cal/mol K in S and 4 % in q; six of them are within 0.08
at both temperatures. The largest differences are at MP2/3-21G (0.079 at
200 K, 0.100 at 1000 K, q high by 3.7 % at 1000 K) and B3LYP/3-21G (0.063
and 0.084). These statements are about Table 1. The potentials of Fig. 5
were not compared with the printed figure here. The independent review
digitised the figure and reports that six of its 18 curves (nine levels,
two rotors) lie outside its tolerance. The largest difference is 2.75
kcal/mol, for the HF/3-21G 4–3 curve built here as a lower envelope (see
below); without that level the largest are 0.31 (B3LYP/3-21G), 0.30
(MP2/3-21G) and 0.26 kcal/mol (MP2/CBSB7), all for the 4–3 rotor. (The
previous revision of this text gave 0.26 as the largest; that was the
reviewer's example, not its maximum.) The comparison has not been repeated
here. These counts are of curves; the counts for Table 1 above are of
levels.

HF/3-21G is the exception. The forward scan ends 1.96 kcal/mol above its
starting point: a second coordinate has dropped into a different well, and
a scan in the opposite direction shows the same hysteresis (both end
1.96 kcal/mol above their start, 26 % and 28 % of their range; in the review's analysis of the stored
geometries the second backbone dihedral moves from about −72° to about
−178°). The two scans follow different local branches and do not
establish the global relaxed profile at this level. The lower envelope
of the two scans gives S = 3.59 and 8.53; the forward scan alone gives 3.24
and 8.29; the paper prints 3.34 and 8.27. The lower envelope is a
construction made here, not a relaxed scan. The paper's row is also
internally odd (q(200 K) = 3.02, where the neighbouring rows have about
1.6). Nothing here shows what happened in the original scan, and no
conclusion is drawn from this row. The MP2 rows use density-fitted,
frozen-core MP2. Full table with partition functions:
`results/tables/table1_methods.md`; figure: `results/figures/fig5_methods.png`.

### 3.4 Hindered-rotor thermodynamics and step size (Table 2, Fig. 6)

2–3 rotor, 30° scan, I = 14.1:

| T/K | S this work | S paper | E this work | E paper | Cv this work | Cv paper |
|---|---|---|---|---|---|---|
| 200 | 5.02 | 5.03 | 0.56 | 0.56 | 2.52 | 2.52 |
| 400 | 6.59 | 6.59 | 1.01 | 1.01 | 2.03 | 2.03 |
| 600 | 7.36 | 7.36 | 1.39 | 1.39 | 1.77 | 1.77 |
| 800 | 7.84 | 7.85 | 1.72 | 1.72 | 1.58 | 1.58 |
| 1000 | 8.18 | 8.18 | 2.03 | 2.02 | 1.44 | 1.44 |

4–3 rotor, 30° scan, I = 31.1: E agrees to 0.01 at every temperature. Cv
agrees to 0.01 from 600 K up but is low by 0.05 at 200 K (2.75 against
2.80) and by 0.02 at 400 K. The entropy is 4.34, 6.32, 7.45, 8.16, 8.63
against the printed 4.74, 6.74, 7.88, 8.58, 9.06: lower by 0.40–0.43 at every
temperature. The paper's Table 1 gives 4.32 and 8.63 at the same level
(this work, with its own moment of 31.0: 4.33 and 8.63). Table 1 is taken
here to refer to the 4–3 rotor alone; its caption does not say so
unambiguously.

The paper's Supplementary Information, obtained after the scans and tables
for structure C existed, prints the Fourier coefficients behind Table 2.
They narrow down where the offset comes from (`reproduce/si_fourier_check.py`).
The numbers marked "check" were computed by this work's scripts
`audit/checks/chk1.py`, `chk3.py` and `chk4.py` in response to the review;
the reviewer computed the same quantities with its own code, and the two
agree at the precision that matters for the conclusions (the known
differences in the last digits are listed in Sect. 9.4):

* The paper's fitted potentials and this work's are close: they differ by at
  most 0.04 (4–3) and 0.064 kcal/mol (2–3) on a 0.25° grid, at every step
  size, including the paper's 1° fit against this work's 5° fit. This
  compares fitted curves; it does not show that the underlying scans are
  equal point by point. Against this work's actual 5° scan points the
  paper's 1° fit differs by up to 0.076 (4–3) and 0.132 kcal/mol (2–3),
  both at 160° (check).
* Feeding the paper's own 30° coefficients and its stated I = 31.1 to this
  work's solver gives entropies similar to those from this work's scan
  (4.31 against 4.34 at 200 K), still 0.43 below the printed 4–3 column,
  and Cv(200 K) = 2.78 against the printed 2.80. The 2–3 column is
  reproduced to 0.01 the same way.
* With I = 48.0 instead of 31.1, the paper's coefficients come close to the
  printed 4–3 block: over all four step sizes (20 printed triples of S, E,
  Cv) the largest differences are 0.0058 in S, 0.0100 in E and 0.0053 in Cv,
  and Cv(200 K) becomes 2.80 (check). That is agreement within a practical
  tolerance, not in every printed digit: 19 of 20 S values, 19 of 20 Cv
  values but only 6 of 20 E values round to the printed number, so 5 of
  the 20 triples match exactly. With I = 31.1 none does. All 20 E
  residuals at 48.0 are positive (0.0006 to 0.010); the reviewer notes that
  cutting E off after two decimals instead of rounding would match all 20
  here but fewer for the 2–3 rotor (13 against 17), which is a pattern in
  the residuals and not evidence of how the table was formatted. A
  least-squares fit of the moment to the five 30° entropies gives 48.1. The
  agreement is specific to a value close to 48.0: with 47.754, the two-axis
  estimate for isotopic masses (Sect. 3.5), the largest difference in S is
  0.011 and no triple matches in every digit (check).
* The paper's own Fig. 7b plots I(2,2) for the 4–3 rotor at about 48 at the
  minimum (read from the figure; the independent audit digitised it as
  48.01). The earlier version of this text missed this: it compared 48 only
  with this work's I(2,2) = 75.2, which follows the definition in the
  paper's text and does not reproduce Fig. 7b (Sect. 3.5).
* For the 2–3 rotor the opposite holds: with the stated I(2,3) = 14.1 all
  20 printed triples agree within 0.007 (14 of them in every digit), and
  with the Fig. 7b value of about 20 none does (check).

So the SI curves are compatible, to these tolerances, with a reduced moment
near 48 for the 4–3 rotor and 14.1 for the 2–3 rotor. The former coincides
with the equilibrium I(2,2) plotted in the paper's Fig. 7b; the latter is
the stated I(2,3). No single convention among those tested covers both rotors. The inputs used
for Table 2 in 2007 are unknown: the paper gives the stationary moments but
no record of what was fed to the table, and nothing available here (no
original input, output or code) can show whether 48 was used, or why.

Step size: scans at 5°, 15°, 30° and 40° were run. Taking the fit to the 5°
scan as the reference, at fixed I (31.1 and 14.1) and at 200–1000 K, the
largest differences of the 15°, 30° and 40° results from it are (check):

| Rotor | S, cal/mol K | E, kcal/mol | Cv, cal/mol K | the 30° scan alone: S, E, Cv |
|---|---|---|---|---|
| 4–3 | 0.014 | 0.009 | 0.053 | 0.003, 0.002, 0.011 |
| 2–3 | 0.029 | 0.007 | 0.028 | 0.029, 0.007, 0.028 |

The 5° scan finds a higher maximum for the 4–3 rotor (6.14 kcal/mol against
5.83 at 30°); its effect on S, E and Cv is within the numbers in the table.
The potentials themselves
differ more: against the 5° scan points, the fitted curve of the 2–3 rotor
is low at 135° by 0.13 (15° scan), 0.21 (30°) and 0.28 kcal/mol (40°)
(check). For S, E and Cv of these two rotors, to the tolerances in the
table, this supports the paper's recommendation that 30° is sufficient; it
is not a test of other rotors or of the potential itself. The reviewer
adds, from its digitisation of the paper's Fig. 6b, that exchanging the
legend labels of the 15° and 30° curves there removes most of their
disagreement with the SI fits (0.08 to 0.001 kcal/mol); that has not been
checked here. The paper's 1° reference scan (360
constrained optimisations per rotor) was not run; the comparison with the
paper's 1° fit above uses the paper's data, not a scan made here.

### 3.5 Reduced moment of inertia (Fig. 7, Table 3)

I(2,3) evaluated at every scan geometry spans 22.4–38.8 amu Å² for the 4–3
rotor and 3.9–21.3 for the 2–3 rotor (paper: 22–39 and 4–21). The ranges
agree; the curves do not agree everywhere. For the 2–3 rotor this work's
I(2,3) is highest at 90° and lowest at 270°, whereas in the paper's Fig. 7c
the highest point is near 120° and the lowest points are near 300–330°
(read from the figure). This is a different angular profile with displaced
extrema, not a shift of one curve. The reviewer tested it against its
digitisation of Fig. 7c: both scan directions and all twelve 30° origins,
with the requirement that the same relabelling keep the 2–3 potential of
Fig. 6b. No such relabelling brings the inertia curve into agreement
(best case 1.6 amu Å² r.m.s. in I with 0.68 kcal/mol r.m.s. in the
potential; the direct comparison gives 2.3 and 0.008). It also notes that
the printed curve changes by about 10 amu Å² between 330° and 360°, more
than any 30° step of this work's curve (5.6; check). These tests depend on
the reviewer's digitisation and were not repeated here. Different
geometries, a different path, point indexing or plotting remain possible;
none is identified as the cause.

The other two panels of Fig. 7 (`results/tables/fig7_inertia_vs_angle.csv`):
I(2,1) at the minimum is 94.0 (4–3) and 64.4 (2–3), against about 95 and 65
in panel a. I(2,2) is not reproduced. The paper's text defines it with one
axis, parallel to the bond, through the centre of mass of the smaller top,
and `hr1d` implements that: 75.2 (4–3, varying from 48.5 to 79.4 along the
scan) and 23.0 (2–3). Panel b shows about 48 (nearly constant, 42–48) and
about 20. Taking instead the moment of each top about its own parallel axis
through its own centre of mass gives 47.75 and 19.93 with the isotopic
masses used in `hr1d`, and 48.01 and 20.02 with average atomic masses
(check; the two-axis definition was proposed by the independent review).
That matches panel b at the minimum. Along the scan, in the reviewer's
comparison with its digitised points, the two-axis definition follows the
4–3 curve (r.m.s. 0.06 amu Å² with average atomic masses, 0.23 with the
package's isotopic masses) but not the 2–3 curve (0.51 and 0.56). The
agreement at the minimum identifies nothing about the 2007 calculation. Which definition and
which masses the 2007 code used is not recorded. So that these values can
be computed with the package, `hr1d` now offers this construction under a
separate name (`hr1d inertia --two-axis`, Sect. 5.2); its I(2,2) remains
the single-axis definition of the paper's text. The reviewer also points
out that the printed figure contradicts the ordering I(2,1) > I(2,2) >
I(2,3) stated in the paper's text at one angle of the 2–3 rotor (120°:
19.5 against 21.2, from its digitisation).

For the 2–3
rotor at 298 K, replacing I = 14.1 by 4 or 21 changes q by −47 % and +22 %
and S by −21 % and +7 % (paper: −47 %, +22 %, −20 %, +6 %). The absolute
values of Table 3 are not reproduced: at 298.15 K the paper's q is larger
by a nearly constant factor (1.214–1.217 over the five rows) and its S by
0.21–0.22. Nearly the same offsets appear when the paper's own Fourier
coefficients from the Supplementary Information are used (1.216–1.219 in
q, 0.20–0.22 in S), so the difference between the two fitted potentials
does not explain them; a third potential used in 2007 is not excluded. A
ratio seen at one temperature does not show that q was multiplied by a
constant: a temperature-independent factor 1.217 in q would raise S by
R ln 1.217 = 0.39, not 0.21. No single change of reduced moment,
temperature or barrier height that was tried reproduces both printed
columns. (Those trials are not archived as a script.) Inverting the model
row by row (check; the reviewer's own inversion, computed separately
after it had read the response, gives the same digits): every printed q corresponds to the listed moment times 1.477 to
1.480, and one factor between 1.4769 and 1.4789 fits all five rows within
rounding; the printed S values correspond to 1.232 to 1.249 times the
listed moment, and no single factor fits all five within rounding. Because
q varies nearly as the square root of I, a near-constant ratio in q is
expected from many kinds of change and cannot identify the 2007 input. A
partition function referenced to the ground level instead of the zero of
the potential is excluded as the only explanation: it would change q by a
factor that depends on the moment (1.192 at I = 14.1 and 1.385 at I = 4
when the zero is V(0); 1.196 and 1.390 when it is the minimum of the fitted
potential, which lies 0.0021 kcal/mol below V(0); check `chk4`) and would
not change S at all. A further small inconsistency inside the
paper: its text says that going from I = 14.1 to 20 changes the entropy by
0.39, while its Table 3 gives 0.34 for that pair and 0.39 for 14.1 to 21.

The printed Table 3 is also inconsistent with the printed Table 2, without
reference to any calculation made here (this argument is due to the
independent review). At I = 14.1 and 298.15 K, Table 3 gives q = 6.39 and
S = 6.19, so E = T(S − R ln q)/1000 = 0.747 kcal/mol (0.7447–0.7486
allowing for rounding of both). Table 2 gives, for the 2–3 rotor in its 30°
block read as S, E, Cv, S = 6.59 and E = 1.01 at 400 K. Since dE = T dS and
Cv ≥ 0, E(298.15 K) ≥ 1.01 − 0.4 × (6.59 − 6.19) = 0.85 (0.841 allowing for
rounding; 0.841 for the 1° block and 0.837 for the 15° and 40° blocks). The gap is at
least 0.088 kcal/mol whichever block is used. The two tables therefore
cannot describe the same rotor with the same levels, symmetry number and
energy zero. Whether an input differed, or one table has a reporting or
calculation error, is not known.

### 3.6 Entropy against inertia and barrier (Fig. 8)

The cosine-potential model reproduces the figure over the range tested and
the number quoted in the paper's Sect. 5.4: S(I = 5.65) − S(I = 0.65) = 2.07 cal/mol K at V/RT = 1.6. This
work's figure covers I = 0.1–10 amu Å²; the paper's axis runs to about 50,
and its East and Radom symbols are not redrawn here.

### 3.7 Transition states (Fig. 4)

The differences in the two tables below are absolute values of frozen
minus re-optimised (signed: +0.016, +0.006, +0.002 for TS A; −0.0004,
−0.013, −0.011 for TS B).

TS A, the 1,3-hydrogen shift in the 2-propylperoxy radical, was located at
UB3LYP/CBSB7 with one imaginary frequency (1788i cm⁻¹). The methyl rotor was
scanned with the four ring atoms held rigid ("frozen TS"): the profile is
three-fold with a barrier of 2.47 kcal/mol and closes to 0.00 at 360°.

The comparison, in which a constrained saddle search is started at each
angle, could not be run as a full scan: geomeTRIC does not support a saddle-point
search with a frozen coordinate. Psi4's native optimiser (RS-I-RFO, dihedral
frozen, full Hessian at the start) was used instead at three angles covering
one side of the three-fold barrier.

| Angle | Frozen TS (kcal/mol) | After constrained optimization (kcal/mol) | Difference |
|---|---|---|---|
| 30° | 1.204 | 1.187 | 0.016 |
| 60° (top) | 2.472 | 2.466 | 0.006 |
| 90° | 1.111 | 1.109 | 0.002 |

The Hessian computed at the start of each re-optimisation, that is at the
frozen-TS geometry of that angle, has the reaction-coordinate imaginary mode
(1778i–1801i cm⁻¹), and at 60° a second one (206i), the methyl torsion at
its maximum. Each output file contains one harmonic analysis, before the
first convergence check. The reviewed outputs show no final constrained
Hessian analysis, so the saddle character of the re-optimised geometries is
not established; the searches changed
the energy by less than 0.02 kcal/mol. These frequencies were first read by
the author of this text from the local Psi4 output files, which are not in
the repository. In its third round the reviewer read the same six files
with its own parser: it confirms the frequencies, the place of the single
analysis, and that the starting coordinates are the stored frozen-TS points
(to 5 × 10⁻¹¹ Å). It also projected the modes (its calculation, from the
rounded printed vectors; not repeated here): the first imaginary mode has a
squared projection of 0.94–0.95 on the hydrogen-transfer coordinate, and
the second mode at 60° one of 0.99 on the rotation. That supports the
assignment of the modes at the starting geometries. It does not show what
the optimised structures are: a small energy change does not establish the
character of a stationary point. The re-optimised points cost 3.1 times the CPU time of the frozen
ones at these three angles; failed attempts are not counted. At the three
of twelve angles tested, the two procedures differ by at most 0.02
kcal/mol. The paper calls its two curves nearly indistinguishable; the
bound of 0.02 belongs to this sample, not to the paper.

TS B, the addition of the 1-chloroethyl radical to vinyl chloride (the
paper's main example), was located at UB3LYP/CBSB7. The first saddle point
found (416i cm⁻¹) was not the lowest rotamer: its frozen-TS scan about the
forming 4–3 bond dipped 0.45 kcal/mol below it at 240°. A second search
started from that point gave a saddle 0.52 kcal/mol lower (one imaginary
frequency, 406i cm⁻¹), and its frozen-TS scan has no point below zero. This
second saddle is the one used from here on. The profile is asymmetric with
a highest point of 1.96 kcal/mol.

| Angle | Frozen TS (kcal/mol) | After constrained optimization (kcal/mol) | Difference |
|---|---|---|---|
| 90° | 0.626 | 0.627 | 0.000 |
| 180° (top) | 1.956 | 1.969 | 0.013 |
| 270° | 1.101 | 1.113 | 0.011 |

(Differences are taken before rounding: 0.0004, 0.0127, 0.0114.)

As for TS A, the Hessian at the start of each re-optimisation has the
reaction-coordinate imaginary mode (411i–420i cm⁻¹), and at 180° a second
one (32i), the torsion at its maximum; the reviewed outputs show no final
constrained Hessian analysis of the re-optimised geometries. The reviewer's squared
projections for these starting modes are 0.93–0.94 on the forming-bond
distance and 0.99 on the rotation. The re-optimised points cost 7.6 times the CPU
time of the frozen ones at these angles. For both transition states, at
three of twelve angles each, the frozen-TS energy differs from the
re-optimised one by at most 0.02 kcal/mol, consistent with the paper's
statement that the two are nearly indistinguishable. Reaction-path
following from either saddle point was not done. The reviewer reports that
this work's frozen-TS profile of TS B matches the paper's Fig. 4 only after
the angle is reversed, θ(paper) = −θ(this work) mod 360° (r.m.s. over the
twelve distinct angles 0.39 before, 0.014 kcal/mol after, against its
digitisation), while TS A matches in the direct orientation. This is a
convention for comparing the two figures, inferred by the reviewer; it has
not been checked here, and `results/figures/fig4_frozen_ts.png` plots this
work's own angle.

The rate constant is sensitive to which rotamer of the saddle point is
used. Built on the first saddle, k of reaction B at 298 K is 2.1 × 10⁴
cm³ mol⁻¹ s⁻¹; built on the lower one it is 1.3 × 10⁴ (Sect. 5.4), a factor
of 1.6. The two calculations differ in all harmonic frequencies, the
electronic energy, the torsional potential and the reduced moment (31.9
against 27.7 amu Å²). No rate was computed from re-optimised scans, so this
does not rank the choice of rotamer against the choice of scan procedure.

### 3.8 Mode assignment

Projecting each normal mode onto pure internal rotation shows that the two
backbone torsions of C are strongly mixed. The 50.0 cm⁻¹ mode has squared
overlap 0.90 with rotation about 2–3 and 0.70 with rotation about 4–3; the
87.9 cm⁻¹ mode has 0.30 with 4–3. A one-to-one assignment recovers the
paper's pairing (2–3 with about 49 cm⁻¹, 4–3 with about 88 cm⁻¹). The two
rotation vectors are not orthogonal (the reviewer finds a mass-weighted
cosine of 0.62 between them, 0.38 when squared like the overlaps above), so
these overlaps do not add up to one and
are not fractions of a mode; they also say nothing about energetic
coupling. They show that the assignment of one mode to one rotor is not
clean here, which is the situation the paper warns about in Sect. 3.

## 4. Things found in the paper

Items 1–6 are checked by scripts in `reproduce/` and `audit/checks/`; item 7
follows from differentiating Eq. 3. These are statements about the printed
numbers. The original code and inputs were never seen, so none of them
identifies an error in the 2007 software.

1. **Table 2, hindered-rotor column order.** The header reads S, Cv, E; the
   numbers are in the order S, E, Cv. Read literally, the energy would fall
   with temperature above 400 K.
2. **Table 2, harmonic-oscillator "Cv".** The printed values (6.83 … 2.56 and
   3.85 … 2.27 cal/mol K) exceed the classical limit R = 1.987, which no
   single oscillator can. All ten are consistent with the correct value
   multiplied by exp(2x), x = hc(0.9989 ν)/kT (the paper's scale factor for
   Cv), when ν is about 88.2 cm⁻¹ for the 4–3 column (footnote c) and about
   46.7 cm⁻¹ for the 2–3 column (item 4); at the printed 48.6 cm⁻¹ none of
   the five 2–3 values is. The 46.7 was obtained from the entropy column
   (scale factor 1.0015) and not from these values: the mean of the five
   frequencies that reproduce the five printed entropies is 46.731 cm⁻¹,
   and with it all five printed entropies and all five anomalous "Cv"
   values round correctly (check; the reviewer, who first called this
   circular, repeated it and withdrew that objection). For the 4–3 column
   the frequencies allowed by both columns are 88.208–88.230 cm⁻¹; exactly
   88.2 gives three of the five printed entropies in the last digit and all
   five within 0.01 (check `chk4`). The
   multiplier exp(2x) was chosen after seeing the numbers. A wrong sign of
   one exponential would give it; other errors could too.
3. **Table 2, 4–3 frequency.** The header says 84.4 cm⁻¹; the printed
   harmonic numbers correspond to about 88.2 cm⁻¹ (footnote c; item 2).
4. **Table 2, 2–3 harmonic entropy.** The printed values correspond to about
   46.7 cm⁻¹, not the 48.6 in the header (0.08 cal/mol K).
5. **Table 2 against Table 1, 4–3 rotor entropy.** The printed values differ
   by 0.42 (200 K) and 0.43 cal/mol K (1000 K) at the same level, if
   Table 1 refers to the 4–3 rotor alone; this work is within 0.014 of
   Table 1. The printed Table 2 block agrees within 0.01 in S, E and Cv
   with a calculation using a reduced moment near 48 amu Å², the I(2,2)
   value plotted for this rotor in the paper's Fig. 7b, and not with the
   stated I(2,3) = 31.1 (Sect. 3.4).
6. **Table 3 absolute values.** A nearly constant factor of about 1.215 in
   q at 298.15 K, and values that are not consistent with Table 2 for the
   same rotor under shared inputs (Sect. 3.5).
   Also, this work's implementation of the definition of I(2,2) in the
   paper's Sect. 2.1.2 does not recover the curves of its Fig. 7b
   (Sect. 3.5); which algorithm was used in 2007 is not known.
7. **Eq. 7.** The curvature condition is printed as Σ k·a_k > 0; the second
   derivative of Eq. 3 gives Σ k²·a_k.
8. **Table 1, HF/3-21G q(200 K)** is printed as 3.02, where the other two
   HF rows have 1.60 and 1.62. This level also shows scan hysteresis here
   (Sect. 3.3).

Items 5 and 6 were re-examined with the Fourier coefficients in the
Supplementary Information. The fitted potentials agree within 0.064
kcal/mol, so neither item is explained by the difference between the two
fitted potentials tested, this work's and the SI's. That does not exclude
scans made in 2007 that were not published. For item 5 a reduced moment near 48 (the
value of the paper's plotted I(2,2)) is compatible with the printed block;
that it was used in 2007 is an inference, and no reason for it is known.
Item 6 remains unexplained.

## 5. Using the product

### 5.1 One rotor from a scan

```bash
hr1d rotor examples/data/C_rotor_23.csv -I 14.07 -T 298.15 600 1000 --frequency 49.96
```

prints the highest point of the fitted potential and q, S, Cv and E of the
hindered rotor, with the same four quantities for a harmonic oscillator of
the given frequency beside them (the difference is not computed). The fit
diagnostics (residual, curvature) are printed by `hr1d fit`.

### 5.2 Reduced moments of inertia

```bash
hr1d inertia examples/data/C.xyz --axis 3 2
```

prints I(2,1), I(2,2) and I(2,3) as the paper's text defines them. With
`--two-axis` it also prints a fourth value, labelled as such: each top's
moment about its own axis parallel to the bond through its own centre of
mass, combined as I_L I_R/(I_L + I_R). This construction is not in the
paper's text. It was inferred from the paper's Fig. 7b during the
independent review (Sect. 3.5) and gives 47.75 (4–3) and 19.93 (2–3) for
structure C with the package's isotopic masses, 48.01 and 20.02 with
average atomic masses. In Python: `reduced_moment(..., n="2-two-axis")`.
Nothing in the package uses it unless asked.

### 5.3 Whole-species thermochemistry

```bash
hr1d species examples/data/species_C.json -T 298.15 600 1000
```

prints S, Cp, H and G with all modes harmonic and with the listed modes
replaced by hindered rotors. The JSON file holds the geometry, frequencies,
scale factors, and one entry per rotor (the scan as arrays of angles and
energies, or Fourier coefficients, with their energy unit; the bond; the
symmetry number; the frequency replaced).

### 5.4 Reactions

```bash
hr1d reaction examples/data/reaction_B.json -T 298.15 600 1000 --species
```

gives ΔH, ΔS, ΔG, Kp, Kc, and k, A, Ea, ΔH‡, ΔS‡, ΔG‡ in both directions.
Every quantity is derived from a single G(T) = E_elec + H − TS per species,
all at one standard pressure: 1 bar unless a species file gives `pressure`
(in Pa); the code refuses a reaction whose species differ in it. Kp is the
dimensionless exp(−ΔG°/RT) and is printed with the standard pressure it
refers to. The following then hold by
construction, and the command prints residuals for the first two; the
third line it prints compares ln Kp with a separate evaluation from the
partition functions, which agrees only without property-specific scale
factors:

* ΔG = ΔH − TΔS and K = exp(−ΔG/RT);
* k_forward/k_reverse = Kc × L_f/L_r, where L_f and L_r are the forward and
  reverse path degeneracies given in the reaction file, and k and Kc are in
  the same units (molecules per cm³; the table printed by the command gives
  k per mole, which differs by Avogadro's number for a bimolecular step).
  For equal degeneracies this is k_f/k_r = Kc. For unequal ones the command
  prints ln(k_f/k_r) − ln Kc with its sign, which then equals ln(L_f/L_r)
  whatever the symmetry numbers are, because Kc is computed from the same
  species data and does not contain L. The identity therefore cannot show
  whether the degeneracies supplied are the right ones.

Ea is reported as ΔH‡ + nRT (n = 1 for a unimolecular and 2 for a
bimolecular direction, plus the Wigner term when tunnelling is on), and
A = k exp(Ea/RT). Without property-specific scale factors this Ea equals
−R d ln k/d(1/T) (to 1e-6 kcal/mol in the tests). With them it does not
exactly, because H and S are then built from differently scaled
frequencies; the size of the difference for the example is given below and
is not a bound for other species or scale factors.
The free-energy form was chosen because those scale factors (different
factors for ZPE, H and S, as in the paper) make a partition-function-based
rate inconsistent with the thermochemistry.

The example is reaction B computed in this work at UB3LYP/CBSB7, with one
hindered rotor in the 1-chloroethyl radical (methyl), none in vinyl
chloride, one in the transition state (the forming bond) and three in the
product. The 2007 paper gives no rate constants; this example is an
extension, not a reproduction.

| T/K | ΔH (kcal/mol) | ΔS (cal/mol K) | ΔG (kcal/mol) | Ea, forward (kcal/mol) | k forward (cm³ mol⁻¹ s⁻¹) | k reverse (s⁻¹) |
|---|---|---|---|---|---|---|
| 298.15 | −18.63 | −39.07 | −6.98 | 7.73 | 1.34 × 10⁴ | 4.11 × 10⁻⁶ |
| 600 | −17.70 | −36.96 | 4.48 | 9.43 | 1.64 × 10⁷ | 1.40 × 10⁴ |
| 1000 | −16.33 | −35.21 | 18.88 | 11.81 | 5.39 × 10⁸ | 8.66 × 10⁷ |

These are B3LYP numbers without tunnelling, and the transition state has
only the forming-bond rotor treated as hindered; they demonstrate the tool
and are not a recommended rate. The printed residuals are 1 × 10⁻¹⁰ kcal/mol
for ΔG − (ΔH − TΔS) and 7 × 10⁻¹⁵ for ln(k_f/k_r) − ln Kc. Both follow from
the shared G(T): they show that the code is self-consistent, not that the
inputs are right. For this example the reported Ea minus the slope
RT² d ln k/dT, by a five-point numerical derivative, is (check; the
reviewer's independent calculation gives the same values to the digits
shown; numerical and analytic derivatives, and stencils of 0.25 K and 1 K,
differ among themselves by a few 10⁻⁷ kcal/mol):

| T/K | forward, kcal/mol | reverse, kcal/mol |
|---|---|---|
| 298.15 | +0.0017 | +0.00003 |
| 600 | +0.0015 | −0.0028 |
| 1000 | +0.0006 | −0.0034 |

The largest is 0.0034 kcal/mol. It changes one printed digit: the reverse
Ea at 600 K is 25.93 as reported and 25.94 as the slope.

**Regeneration defect found by the review (F1), corrected, and retested
by the reviewer on the snapshot of its third round.** Up
to commit `41b1f09`, `bash reproduce/run_all.sh` rewrote
`examples/data/species_C.json` without its electronic energy; `hr1d
reaction` then ran without an error and reported ΔH and ΔG wrong by about
676 000 kcal/mol, and a second `run_all.sh` stopped in `gaussian_check.py`.
The committed files and the table above were not affected. Now the example
builder keeps the energy, `run_all.sh` builds the reaction example in the
right order, and any reaction or rate calculation stops with an error when
a species that enters it has no finite electronic energy (an explicit 0.0
is accepted; a transition state without an energy is allowed when only the
reaction thermochemistry is asked for). Two complete consecutive runs of
`run_all.sh` in a disposable copy left every file in `examples/data/`
identical to the stored one, and ΔH, ΔG and both ln k at 298.15, 600 and
1000 K unchanged (differences exactly zero; the same replay on `41b1f09`
fails as described). Record: `audit/evidence/f1_replay.txt`. The reviewer
repeated this with its own runner and comparison, added a third run that
started without `examples/`, and found the nine example files and all
values identical; it regards the defect as closed for that snapshot. In
its runs, as here, the only regenerated results file that differs from the
stored one is `results/tables/grid_convergence.md`, which holds timings
and residuals at the 10⁻¹¹ level. Both kinds of entry can differ: in the
respondent's runs, made with the default thread settings on the machine
that wrote the stored file, only the timing column did; in the reviewer's
fifth-round run, made with every thread count set to one, residuals changed
as well (for example 1.8 × 10⁻¹² to 2.4 × 10⁻¹², read from the reviewer's
record). An earlier version of this text said that only timings differ,
which was true of one setting only. The replay script now fails (non-zero
exit) on any changed, added or missing example file, any failed pass, a
change of ΔH or ΔG beyond 10⁻⁶ kcal/mol or of a ln k beyond 10⁻¹⁰, and
since the last step on malformed states (values together with an error, a
file without a digest, Boolean values).

### 5.5 Your own molecule

`examples/03_your_own_molecule.md` walks through producing a scan with the
Psi4 driver in `qm/` or with any other program, and feeding it to `hr1d`.

### 5.6 Using your own Gaussian calculations

**Two programs, and why both are supported.** A user of `hr1d` chooses
between Psi4 and Gaussian for the electronic-structure calculations.
Neither is the reference for the other, and the purpose of each is stated
here by the first author (27 December 2026) because the order in which
they were built could suggest otherwise.

* *Psi4* is the program this work was done with. All the
  electronic-structure calculations of the reproduction in Sects. 3 and 4
  were made with Psi4 (the tables there also hold values printed in the
  paper, quantities derived from the calculations, and analyses by the
  reviewer, each marked as such), and it reproduced the 2007 results
  quickly on one laptop. It is open source, and many
  potential users have no access to Gaussian. A user can run everything
  with it.
* *Gaussian* is the program the original codes were written for: you ran
  an optimisation with frequencies and a relaxed scan of each rotor
  yourself, gave the output files to the code, and received hindered-rotor
  corrected thermochemistry and rate constants. Reading Gaussian output
  was added at the end of the work (version 0.2.0), as an add-on, in case
  members of the first author's research group want to use the package
  with Gaussian on a cluster where they have it. The reproduction did not
  need it.

What each has been exercised on, which is not the same for the two. Psi4
through the scan driver of this work (`qm/driver.py`): all the
calculations of the reproduction. Psi4 through the library command
(`--backend psi4`): one reaction run end to end, twice (ethanol to ethene
and water, B3LYP/6-31G(d); `PROGRESS.md`, 2 and 27 December 2026), and
otherwise made-up records in the tests. That run contains two real scans,
both in ethanol; it is one chemistry at one level, not two independent
tests. Gaussian: one molecule and one
reaction, described below. The automatic checks of a library entry
(Sect. 5.7) are the same for both from version 0.4.0 on: the scanned angle
is measured in the geometry of every scan point. Psi4 records written
before 0.4.0 hold no geometries and are therefore never marked verified.
The option `--backend`
has the default `g16` because that choice only writes input files and
starts no calculation; the default is not a recommendation.

The rest of this section describes the Gaussian route, because it is the
one that needs explaining: with Psi4 the commands below run the
calculations themselves.

**The workflow.**

1. In Gaussian, run `Opt Freq` on the molecule, and one
   `Opt=ModRedundant` relaxed scan over 360° for each internal rotor,
   starting from the optimised structure.
2. Run

   ```
   hr1d g16 molecule_optfreq.log --scan rotor1.log rotor2.log --sigma 3 1 -o molecule.json
   ```

   `--sigma` gives the symmetry number of each rotor, in the order of the
   scan logs (3 for a methyl group, 1 for an asymmetric top).

3. Use `molecule.json` with `hr1d species` (Sect. 5.3) or in a reaction
   file with `hr1d reaction` (Sect. 5.4).

Step 2 takes everything it needs from the logs: geometry, energy,
frequencies, normal modes, charge, multiplicity and rotational symmetry
number from the frequency log, and the torsional potential from each scan
log. A log file holds one calculation: one job, or the two jobs Gaussian
writes for "Opt Freq", in which case all of these are read from the
frequency job and nothing is taken from the optimisation except the name
of the level; other files
with several jobs are refused (Sect. 5.7, eighth step). It computes the reduced moment I(2,3) of each rotor and decides which
harmonic mode each rotor replaces, as in Sects. 3.5 and 3.8. It prints a
warning when something needs the user's attention: an imaginary frequency, a
scan that does not return to its starting energy, a scan that finds a lower
conformer, or a torsion that is mixed with other motions.

**Two additions to that route.** Neither was part of the original
codes.

* *Starting from SMILES.* `hr1d smiles prepare "C[CH]Cl"` writes the Gaussian
  input files for step 1 (a starting structure, the rotors and their
  symmetry numbers, and a batch script), and `hr1d smiles collect` does
  step 2 once the jobs have finished. `hr1d rxn "A + B -> C"` does both for
  every species of a reaction and prints ΔH, ΔS, ΔG, Kp and Kc; with `--ts`
  it adds the rate constants.
* *With Psi4 instead of Gaussian.* `--backend psi4` runs step 1 on the
  local machine with Psi4 and needs no other program. This is the choice
  for anyone without access to Gaussian, and the one closest to how the
  reproduction itself was computed.

`examples/04_gaussian_and_smiles.md` is the step-by-step guide.

**Does it work on real Gaussian output?** Yes. This check is separate from
the reproduction; no number in Sects. 3 and 4 depends on it. Structure C was
re-optimised with Gaussian 16 (Rev. A.03) at UB3LYP/CBSB7 and its three
rotors were scanned in 30° steps; the two reactants of reaction B were built
from their SMILES strings alone and run the same way. Every job ended
normally and every scan returned all 13 points. (The Gaussian log files are
kept locally and are not in the repository, so a reader can check what
follows from the parsed results in `data/g16/`, not from the logs.) The
logs were then read with
`hr1d` as in step 2 (`results/tables/gaussian_check.md`, script
`reproduce/gaussian_check.py`):

| Quantity, UB3LYP/CBSB7 | Gaussian 16 logs read by `hr1d` | Psi4 (the reproduction) | Paper (Gaussian 03) |
|---|---|---|---|
| Electronic energy of C, hartree | −1077.09025 | −1077.09029 | −1077.09027 |
| Three lowest frequencies of C, cm⁻¹ | 48.0, 87.5, 190.3 | 50.0, 87.9, 191.4 | 48.6, 88.2, 190.4 |
| Highest point of the 4–3 potential, kcal/mol | 6.11 | 6.09 | 6.12 |
| Highest point of the 2–3 potential, kcal/mol | 3.91 | 3.90 | 3.91 |
| S of the 4–3 rotor at 200 K, cal/mol K | 4.32 | 4.33 | 4.74 |
| S of the 2–3 rotor at 200 K, cal/mol K | 5.02 | 5.02 | 5.03 |
| ΔH of reaction B at 298.15 K, kcal/mol | −18.64 | −18.63 | not given |
| ΔS of reaction B at 298.15 K, cal/mol K | −39.07 | −39.07 | not given |

What the check shows:

* For structure C and reaction B at UB3LYP/CBSB7, with these jobs and
  this reader, the Gaussian route gives the same answers as the
  reproduction: the largest difference in a rotor entropy is 0.012
  cal/mol K, and the reaction enthalpy agrees within 0.01 kcal/mol.
* For this molecule and level, the use of Psi4 with density fitting in the
  reproduction, in place of Gaussian, changes no conclusion. The check does
  not separate the effects of program, density fitting, grid and geometry,
  and it covers no other level of theory and no transition state.
* The Gaussian 16 fitted potential for the 4–3 rotor matches the paper's
  printed Fourier coefficients within 0.024 kcal/mol, while the entropy
  with I(2,3) still differs from Table 2 by 0.42 cal/mol K. The offset in
  Sect. 4, item 5, is therefore not explained by the potential or by the
  program used here; a different reduced moment is compatible with it
  (Sect. 3.4). Agreement between two present-day calculations does not
  exclude other potentials or program effects in 2007.

Limits of this check. It exercised one Gaussian version, one level of
theory and one closed set of jobs. The reader takes the SCF energy (or
EUMP2 for MP2 jobs) from the log and has fallbacks for scan closure, turn
direction and mode overlap that these jobs did not all exercise. The
differences between the Gaussian and Psi4 columns are not attributed to a
cause: the lowest frequency differs by 1.9 cm⁻¹, which is more than a last
digit. Termination of the Gaussian jobs, the choice of geometries and the
logs themselves cannot be verified from the repository. The reviewer read
the seven local logs in its third round (normal termination, no error;
energies, 60 frequencies and four 13-point scans agree with the parsed
records); a reader of the repository has the parsed results only.

### 5.7 What the software refuses, and what it only warns about

Added during the independent review (findings F8–F10), in five steps. Each
step answered a round of the review, and after each of the first four the
reviewer built counterexamples that the step had not covered (after the
second: a rebuilt library species that carried a false description of its
source, a scan resumed from a damaged file, two equally good pairings of
rotors and modes that gave different entropies; after the third: a Gaussian
scan with one optimisation block repeated in place of another, a frequency
record without normal modes, and a build record that contradicted itself,
each of which ended in a species marked verified; after the fourth: a
Gaussian scan point whose energy came from an earlier optimisation step
than its geometry, an assignment of the replaced mode in which a duplicate
hid an equally good different frequency, and a rotating group changed in
the metadata after the build, each again marked verified). The third step
is version 0.3.0, which the reviewer retested in its fifth round; the
fourth is the first 0.4.0 candidate, which it retested in its sixth; the
fifth is the second 0.4.0 candidate (commit `16a6443`), which it retested
in its seventh; the sixth is the third candidate (commit `15ce4ff`), which
it retested in its eighth; the seventh is the fourth candidate (commit
`b06862f`), which it retested in its ninth; the eighth is the fifth
candidate (commit `1135093`), which it retested in its tenth; the ninth,
described at the end of this section, is commit `090e890`, which it
retested in its eleventh round and accepted. The
controls are in `tests/test_core.py` (section "input checks"),
`tests/test_review_round4.py` to `tests/test_review_round9.py` and
`tests/test_psi4_scan_geometry.py`; each
negative control has a positive one beside it. Statements in the
description of the first four steps below that turned out too broad (that
every value is checked for its type, that every warning is repeated at a
lookup, that a lookup agrees with a fresh build) are corrected in the
description of the fifth. **The lists below say what has been tested. They are not a claim
that every invalid input is caught, and the history of this section is
evidence that some are not.**

Refused with an error:

* a reaction or rate calculation in which a species that enters it has no
  finite electronic energy (an explicit 0.0 is accepted; a transition state
  without an energy is allowed when only reaction thermochemistry is asked
  for); `hr1d species --absolute` for such a species;
* symmetry numbers, of the molecule or of a rotor, that are not finite and
  at least 1; a multiplicity below 1; temperatures, standard pressures and
  reduced moments that are not positive and finite; coordinates that are
  not finite; rotor levels that are empty or not finite. A non-integer
  symmetry number such as 1.5 is accepted as a divisor; that does not make
  it a molecular symmetry number;
* frequencies: in a species file every entry must be a finite, non-zero
  number. A finite negative entry is taken as the imaginary mode of a
  transition state, as programs print it, and is left out; nothing else is
  left out. A species built in Python must be given positive frequencies
  only. The single-mode functions (`harmonic_oscillator`, `wigner`) refuse
  frequencies, temperatures and scale factors that are not finite and of
  the right sign; a reaction refuses a tunnelling frequency that is not a
  finite, non-zero number;
* a Fourier fit whose angles cannot determine the requested coefficients
  (for example a 60° scan with three cosine and sine pairs), and empty or
  non-finite scan data; a rotor scan given as arrays with an energy unit
  other than kcal/mol, kJ/mol or cm⁻¹;
* a rotor whose replaced mode cannot be identified (next paragraph);
* path degeneracies that are not positive and finite; species with
  different standard pressures in one reaction;
* in the Psi4 driver, resuming a scan: see "Scan files" below;
* in the SMILES library: see "Library entries" below.

Which oscillator a rotor replaces. A rotor names the harmonic mode it
replaces by its frequency (to within 0.05 cm⁻¹, inclusive) or, since
version 0.3.0, by its position (`mode`, counted from 1). The position is
counted among the real frequencies only. A species file may list the
imaginary frequency of a transition state as a negative number; it is left
out before counting. With `"frequencies": [-400, 100, 200]`, `mode` 1 is
the 100 cm⁻¹ mode and `mode` 2 the 200 cm⁻¹ mode, and `mode` 3 is refused
with a message that says how the positions are counted. All
rotors that give a frequency are paired together, by the smallest total
difference, each with a mode of its own. What the thermodynamic functions
depend on is the set of oscillators removed, so that set has to be unique:
if two equally good pairings would remove different frequencies, the input
is refused and `mode` must be given. The reviewer's example is a rotor that
asks for 1.0 cm⁻¹ where the list holds 0.96875 and 1.03125; the two
choices differ by 0.124 cal/mol K in S, and the previous step returned one
or the other according to the order of the list (check `chk5`, part B).
Exchanging identical copies of a frequency is not an ambiguity. The pairing
is made again whenever the frequency list or a rotor's `frequency` or
`mode` has been changed after the species was built. No tie rule was
chosen: there is no physical basis for one.

Scan files (the Psi4 driver of this work, `qm/driver.py`). A scan is
resumed only if the file records the same scan as the one asked for:
method and basis (without regard to case), molecule, charge, multiplicity,
dihedral, step, rotating top, the frozen distances, bends and dihedrals
(each list compared after sorting, so the order of the constraints is free,
a constraint given twice is not the same as given once, and the atom order
inside one constraint is kept), the
optimiser options, the SHA-256 of a supplied Hessian file (or its recorded
absence), the saddle-search flag and the starting structure (coordinates to
10⁻⁶ Å, energy to 10⁻⁸ hartree). Every stored point is then checked: its
angle label, a finite energy and finite coordinates for every atom. These
checks show that the file is well formed; they cannot show that a stored
point had converged or that its geometry is at the angle of its label. The
list of relative energies is derived from the point energies: when the
file has it, it must follow from them to 10⁻⁶ kcal/mol, and when the file
does not have it, it is rebuilt from them in the record that is returned
(the file is rewritten only when a point is added). The number
of steps must be a positive whole number; a step that does not divide 360°
needs an explicit count. Files written before the optimiser options and the
Hessian were recorded do not say what they were. All 76 stored scans of
this work are such files; they are complete, and a complete file is
returned as it is with no calculation. Adding points to such a file needs
an explicit acknowledgement, and the file is then marked. Thread count and
memory are not part of what identifies a scan.

Library entries (`hr1d smiles`, `hr1d rxn`). A species in a library is
built from source records: Gaussian log files or Psi4 records. The source
records are compared with the entry (`meta.json`) and with the request
before a species is built, and the species carries a status. The reviewer's
fifth round showed that in version 0.3.0 the status "verified" could be
given to an entry whose contents did not support it; the rules below are
those of the fourth step, and the next paragraphs say what each status now
states and what it cannot state.

* *verified*: all of the following held when the species was built.
  `meta.json` is well formed and names a known backend, and the entry holds
  records of that backend only. The frequency record and one scan per rotor
  are present and hold finite numbers of the right shape (a finite
  electronic energy, finite non-zero frequencies, finite coordinates for
  every atom, finite scan angles and energies). Every record states its
  level of theory, charge and multiplicity, and they are those of
  `meta.json`; the atom order is that of `meta.json`. Every scan is of the
  rotor's own dihedral (in either direction of writing), in the entry's
  step, over one full turn. Every rotor replaces exactly one harmonic mode,
  and the normal modes single that mode out;
* *partial*: as verified, except that the rotors named in the record are
  not hindered rotors in the species, because they have no usable scan or
  because no mode could be assigned to them. Their torsions stay harmonic
  oscillators, so nothing is counted twice. This happens only on request
  (`--allow-missing`), the species is used later only if the request is
  repeated, and a message names the rotors and the reason each time;
* *unverified*: nothing contradicts the entry, but something the status
  "verified" requires is not stated by the records and rests on the user's
  word: a record that does not state its level or the calculation it
  belongs to (Psi4 records written before version 0.3.0, a Gaussian route
  that cannot be read), a Psi4 scan record without the geometries of its
  points (written before 0.4.0), a `meta.json` that does not name its
  backend, or a replaced mode given by hand that the normal modes do not
  confirm. Such an
  entry is refused by default and built only on request
  (`--accept-unverified`); it stays marked, the message is repeated at
  every use, and it is never promoted to verified.

The status follows from what the record lists (unverified if anything is
listed as resting on the user's word, otherwise partial if a rotor was
left harmonic, otherwise verified), and a record in which the status and
the lists disagree is not used. That closes the reviewer's case C, an
unverified record whose list of reasons had been emptied and which 0.3.0
then served without asking.

Gaussian scans: measured and generated angles. The angles of a scan's
potential are generated from the request line of the log (0, step, 2 step,
…); they are not read from the geometries. Version 0.3.0 checked those
generated angles and the number of stationary points, which a damaged log
can satisfy. The reviewer replaced the 60° optimisation block of the scan
of species C by a copy of the 30° block: 13 points, the right step, a
normal ending, and a species marked verified whose S(298.15 K) was
92.935587 instead of 92.995182 cal mol⁻¹ K⁻¹ (repeated here, check `chk6`
part A). The dihedral is now measured in the printed geometry of every
point, and its displacement from the first point must equal the generated
angle to within 0.05°, modulo 360° and in the direction of the step.
In the four stored scans the largest deviation of a point is between
0.00013039° and 0.00025253° (the reviewer's independent calculation and
this work's agree; an earlier version of the record gave "at most
0.00025°", which is slightly low). What produces deviations of that size
was not isolated: the six printed decimals of the coordinates contribute,
and so do the convergence of the geometry and of the constraint. The limit
is about 200 times the largest measured deviation and 200 times smaller
than a 10° step; a scan step must be at least 20 times the limit (1°), so
that a point cannot be mistaken for its neighbour. A scan off the grid is a contradiction and is refused whatever
option is passed, as is a stationary point without a geometry and an
energy of its own, and a log with more points than its request. A scan is
complete only if every requested point converged, no optimisation failed,
there is no error termination, and a normal termination follows the last
point. A scan that did not finish is missing evidence, not a
contradiction: the species is not built, or on request the rotor is left
harmonic and the species is marked partial. The command `hr1d g16`, which
builds a species file from logs named by hand, applies the same checks and
stops.

Psi4 scans: the same check. Up to and including the first form of this
step, a Psi4 scan record held energies and angle labels and no geometries,
so the angle could not be measured afterwards, and "verified" stated less
for a Psi4 entry than for a Gaussian one. Psi4 is the route intended for
most users (Sect. 5.6), so the first author approved a short calculation
to close this. From version 0.4.0 the backend stores the geometry of every
scan point in the scan record. The library requires one finite geometry
per point, the first equal to the structure of the frequency record (to
10⁻⁶ Å), and the dihedral measured in each to be at its label within
0.05°, the limit used for Gaussian. A scan off its labels is a
contradiction and is refused whatever option is passed. In the one real
run on record (ethanol to ethene and water at B3LYP/6-31G(d), run again on 27 December 2026 with version 0.4.0: 2 scans, 26 stored geometries, largest deviation 0.0018 degrees;
`audit/evidence/round6/psi4_real_run.txt`) the stored geometries are that
close to their labels, which is the same size as for the Gaussian scans. A
Psi4 scan record without geometries (written before 0.4.0) is missing
evidence about the angles: the entry is unverified, built only with
`--accept-unverified`, and stays marked. In addition the scan must name
its frequency record by hash and start at that record's energy, as
before.

Which mode a library rotor replaces. In a library species every hindered
rotor must replace exactly one harmonic mode. The mode is found by
projecting the normal modes on the torsion (Sect. 2). Three situations
are kept apart. *Missing evidence*: the frequency record holds no normal
modes. Version 0.3.0 then built the species with a warning, marked it
verified and returned it afterwards without a warning, with the rotor
added to all the oscillators (the reviewer's case B: 58.672011 instead of
57.247259 cal mol⁻¹ K⁻¹ at 300 K in its synthetic example, repeated in
`chk6` part B). Now the species is not built. The user may name the mode
in `meta.json` (`"mode"`, counted among the real frequencies as above), in
which case the species is built only with `--accept-unverified` and stays
marked, because the choice rests on the user's word; or ask for the rotor
to be left harmonic (`--allow-missing`), which gives a partial species.
*Ambiguous assignment*: normal modes are present, but another assignment
that removes a different set of frequencies matches the torsions equally
well. This is treated like missing evidence. *Contradictory assignment*:
a mode is named by hand and the normal modes point to another one; this is
refused whatever option is passed. A mode named by hand that the normal
modes confirm changes nothing. The reason for the policy is the one given
for species files above: the thermodynamic functions depend on which
oscillator is removed, and a rotor that removes none is counted twice. The
`Species` class in Python still accepts a rotor without a replaced mode,
which is then added to the oscillators; that is a statement made by the
person who writes such an input, and the library never writes it.

A contradiction between a record and the entry is a refusal that no option
overrides: another level, charge or multiplicity; a scan of another
dihedral or in another step (the reviewer's first counterexample: the
metadata and the request altered to 60° over records scanned at 30°);
records of both programs in one entry; a backend name that is not known; a
Psi4 scan that does not start from the energy of its frequency record or
names another frequency record; a value that should be a number and is
missing, text, a Boolean, infinite or not a number. The last group was
added in the fourth step: comparisons with a value that is not a number
are never true, so in 0.3.0 a scan of three points with a step of "not a
number" passed the test for a full turn, and a frequency record whose
energy was not a number passed the test against the first scan point (the
reviewer's L1 and L5 cases). Every comparison is now written so that it
fails unless both sides are finite numbers.

The build record. The status, its reasons, the warnings of the build, the
entry's identity, the scale request and factors, and SHA-256 hashes of
the species file and of every source record present are written to
`species.provenance.json` (schema 3). A stored species is reused only
against a record that is complete, well formed (a hash is 64 hexadecimal
digits) and consistent with itself, with `meta.json` and with the species
file: the species must hold the rotors the record describes, each with a
replaced mode, and the scale factors of the record. If the source records
are present, they are read and compared again at every lookup, so that a
lookup gives the verdict a new collection would give: records of the other
program that appear afterwards stop the entry, and a scan that was missing
when a partial species was built, and has since been supplied, leads to a
rebuild (in 0.3.0 the partial species kept being served). A record that is
missing, malformed, self-contradictory or of an earlier schema leads to a
rebuild from the source records, or to a refusal if they are not there.
Records of schema 2 (version 0.3.0) are treated in that way, because 0.3.0
called entries verified on fewer checks. Warnings of the build that
concern the numbers (low overlap of the replaced mode, a scan that finds a
lower conformer or does not close, an external symmetry number that
differs from the geometry's) are stored and repeated at every lookup; in
0.3.0 they were shown once. A species passed on without its source records
is accepted on a complete record, with a message; what is checked then is
the record and the species file, not the calculation.

What the statuses cannot state. Verification is done when the species is
built and is repeated at a lookup only as far as the files present allow.
The hashes show that files have not changed since then. Neither the
hashes nor the comparisons can show that the calculation behind a record
was right: that an optimisation found the intended structure, that a scan
followed one continuous path, or that two Gaussian jobs which agree in
everything they state belong to one calculation. Someone who replaces the
records and the build record together is outside what these checks are
for; they are meant to catch accidental damage and mix-ups.

Recovery never starts an electronic-structure calculation: the Psi4
backend runs only for an entry that holds no results at all. An entry with
results but no `meta.json` is neither used nor prepared again. A
`species.json` that this program did not write (edited by hand, or of
unknown origin) is kept under another name before it is replaced. Rotors
are selected when an entry is prepared (`hr1d smiles prepare
--skip-rotors`). In Python, `ensure(..., skip_rotors=...)` does not select
anything in an existing entry: it compares the selection asked for with
the entry's rotors, as chemical bonds, by mapping the stored structure
onto the SMILES, and refuses a difference; before 0.3.0 the comparison was
by atom number, and it refused entries whose atoms are numbered
differently, as those of this work are. The reaction command (`hr1d rxn`)
does not pass that keyword on. The comparison by connectivity and
symmetry class does not distinguish every stereochemical or conformational
choice. The basis in a Gaussian route is read with its parentheses, so
6-31G(d,p) is one name; aliases (6-31G* for 6-31G(d)) are not recognised
and count as different. On the three Gaussian 16 entries of this work the
rebuild reproduces the stored `species.json` byte for byte, they are
marked verified, and the 60° alteration is refused
(`tests/test_review_round5.py` and `test_review_round6.py`, with the local
logs).

Warned about, not refused:

* a scan that does not return to its starting energy after a full turn (by
  more than 2 % of its range, with a floor of 10⁻⁹ in the unit of the
  scan). The fit never used the repeated end point, and still does not; it
  now says so. `fit_fourier(..., closure="raise")` turns the warning into
  an error, and `closure="ignore"` silences it. In this work the check is
  skipped for one named record only, the forward HF/3-21G scan of Table 1
  (`reproduce/scan_merge.py`); every other 4–3 scan of that table would
  stop the script if it failed to close, and none does. For HF/3-21G the
  forward and the reverse scan end 1.963794 and 1.963802 kcal/mol above
  their starts. The main row of Table 1 uses the lower of the two at each
  angle. That envelope is now built only from two complete scans on the
  expected grid (0, 30, …, 360° and 0, −30, …, −360°, each angle once, one
  energy per angle), and the script stops if the reverse record is missing
  instead of printing a forward-only row. The envelope closes by
  construction and cannot show that one continuous relaxed path exists
  (Sect. 3.3);
* I(2,2) for two tops of equal mass. The paper's rule (the axis through
  the lighter top) does not then choose an axis. For an exact tie the value
  returned is the one for the top that was named; a warning gives both
  candidates and says which is returned. If the two mass sums differ only
  by rounding, the smaller sum decides as always, and the warning says so
  (before this step it named the wrong one in that case). No tie rule has
  been chosen.

Behaviour that changed in a way that can alter a number:

* The optional switch to a free rotor below a threshold of barrier/RT
  (`free_rotor_below`, off by default). The audited code divided the
  barrier, in whatever unit the potential was given, by RT in kcal/mol. It
  therefore decided correctly for potentials in kcal/mol and wrongly for
  kJ/mol and cm⁻¹: for a threefold 0.1 kcal/mol barrier (V/RT = 0.17),
  threshold 0.25, I = 5 amu Å² at 298.15 K, the correct free-rotor q is
  13.90, and the same potential given in kJ/mol or cm⁻¹ was treated as
  hindered, 12.79 (check `chk4`). The barrier is now converted first.
* A rotor scan given as arrays is read in the unit its entry states.
  Before, arrays were taken as kcal/mol whatever the entry said.
* Rotors and modes are paired as described above, and the oscillator
  removed is the one in the list. In 0.2.0 the contribution of an
  oscillator at the requested value was subtracted directly, whether or
  not that value was in the list (0.095 cal/mol K in S for a 1 cm⁻¹ mode
  named 1.049, the reviewer's stress case; `chk7_migrate.py`, part C. An
  earlier version of this text said that the first match was taken, which
  was wrong). In every stored species
  file the requested and the listed values are equal and the pairing is
  unique.
* A `pressure` entry in a species file (Pa) is read; before, it was
  ignored and 1 bar was used.
* A rotor whose reduced moment or potential is changed in Python after its
  levels were computed has them recomputed (since 0.3.0; in 0.2.0 the old
  levels were kept without a message: q stayed at 7.104866 after the moment
  was doubled, where a new rotor gives 10.067147; `chk7_migrate.py`,
  part D).
* Rotor thermodynamics are computed from the levels relative to the lowest
  one (the logarithm of the partition function, and central moments for
  the heat capacity). A constant added to every level leaves S and Cv
  unchanged; E changes by that constant and ln q by minus the constant
  over kT, as they must. (An earlier version of this text said that "they"
  do not depend on the energy zero, which is true of S and Cv only.)
  Before, levels far above the zero were refused once the partition
  function underflowed, and just before that point the entropy was wrong
  without a message: for levels 0, 100, …, 11 900 cm⁻¹ at 298.15 K shifted
  by 745 kT it was 4.842 instead of 3.454 cal/mol K, the reviewer's
  example (check `chk5`, part A). In the recorded run with the default
  thread settings this changed 14 of 581 computed species and reaction
  values, by at most 7.11 × 10⁻¹⁵ in absolute terms (relative 3.2 × 10⁻¹⁵;
  up to 16 spacings between adjacent floating-point numbers, in a
  difference of heat capacities); with every thread count set to one it
  changed 12, by at most 1.42 × 10⁻¹⁴ (relative 2.5 × 10⁻¹⁶, two
  spacings). The reviewer measured this and it was repeated here
  (`audit/evidence/round6/values_compare.txt`). An earlier version of this
  text said the changes were "in the last binary digit", which was wrong.
  No printed digit and no stored file changed.
* Fourth step: the harmonic oscillator at extreme x = hcν/kT. For x below
  ln 2 the term ln(1 − e⁻ˣ) of the entropy is formed from 1 − e⁻ˣ computed
  without cancellation; before, S was infinite at x = 10⁻¹⁷ (reference
  79.774 cal mol⁻¹ K⁻¹) and wrong in the seventh digit at x = 10⁻¹². For x
  above 300 the heat capacity is formed from e⁻ˣ; before, it was returned
  as zero between x = 355 and 500, where the true value is small but
  representable (6.09 × 10⁻¹⁶⁹ at x = 400). For x above 700 the first term
  of S is formed from e⁻ˣ. Between ln 2 and 300 the expressions are the
  earlier ones, operation for operation. For the stored example this
  changed 4 of 581 values (S and G of one transition state at 1500 K, with
  and without rotors), by 2.84 × 10⁻¹⁴ (relative at most 2.3 × 10⁻¹⁶, one
  or two spacings), the same four under both thread settings. These are
  stress cases; no species of this work is near them. The references of
  that step were series expansions (`chk6` part N); for large x they used
  the same binary exponential as the package and so were not independent
  of it there, as the reviewer pointed out. The fifth step replaces them
  by a 420-digit decimal reference and extends the range (below).
* Fourth step: a Boolean is refused where a frequency, a temperature, a
  symmetry number, a scale factor or a path degeneracy of the oscillator
  and reaction functions is expected, and `include_zpe` must be `True` or
  `False` (the integer 1, accepted before, is refused). Before, `True` was
  read as the number 1. The two interfaces differ in their history: in the
  frequency list of a species `True` has been refused since 0.3.0 (0.2.0
  read it as 1 cm⁻¹); in `harmonic_oscillator` since the fourth step. The
  fourth step did not cover the reduced moment of a `Rotor` or atomic
  coordinates, although this text said "a reduced moment"; the reviewer
  showed `Rotor(inertia=True)` still computing. Both are refused from the
  fifth step on.

Thread settings change more than these corrections do. With the same code,
the same machine and the same libraries, the run with default threads and
the run with every thread count set to one differ in 156 of the 581
values, by up to 1.7 × 10⁻¹² (relative up to 3 × 10⁻¹³). All 156 are
values that contain hindered-rotor levels; no rigid-rotor
harmonic-oscillator value differs, which pointed to the eigenvalue
routine. The reviewer then isolated it (its sixth round): the 19 calls of
SciPy's `eigvalsh` in that run receive byte-identical matrices under both
settings and return different arrays, and a default-thread run that is fed
the single-thread spectra has no difference left in any of the 156 values.
That isolates the boundary of that call, not a particular operation inside
the linear-algebra library. Repeated runs with
one setting agree in every digit. No tolerance of this work is near that
size, and nothing is rounded to hide it; a comparison of this package's
output "to the last digit" is meaningful only between runs with the same
numerical settings (numpy 2.4.6, scipy 1.17.1, Python 3.11.18, arm64, in
these runs).

With those exceptions, far below any printed digit, every stored example
value is unchanged (Sect. 5.4), and none of the other inputs listed occurs
in this work.

**Fifth step (after the reviewer's sixth round; version number still
0.4.0; commit `16a6443`; retested in the reviewer's seventh round).** The
reviewer's three release-blocking findings and the further ones, with what
was done. The retest confirmed the named controls of this step and found
that several of its statements were wider than the code (marked "round 7"
below, and taken up in the sixth step). Checks: `audit/checks/chk7.py`
(before and after in `audit/evidence/round7/`), tests in
`tests/test_review_round7.py`.

*A scan energy is bound to its geometry.* The Gaussian reader had taken,
for every scan point, the last geometry and the last energy after the
previous stationary point, each on its own. The reviewer removed one line
from a copy of a real scan of structure C (the final SCF energy of point
4): the energy of the preceding optimisation step was used, the point
moved by 0.00165 kcal/mol, S(298.15 K) changed from 92.995182 to
92.995217 cal mol⁻¹ K⁻¹ and the species was still marked verified
(repeated here). Now every optimisation step is read as a unit: the
geometry of the last step before the stationary-point marker, and exactly
one energy evaluated at that geometry. A missing final energy, a second
energy, a geometry that is truncated, has another atom count, other
elements or another order than the first, or holds a value that is not a
finite number, makes the scan unusable, at whichever point it occurs. Only
SCF energies (Hartree-Fock and density-functional) and MP2 energies are
read, the second when the route asks for MP2; a log of another correlated
or composite method is refused, because the reader does not know which of
its energies belongs to the scan. (Round 7: that refusal held for the
methods tested by name and not in general. A route written with commas,
`#P Opt,CCSD(T)/STO-3G`, and the functional B2GPPLYP were read as SCF, the
first even with a CCSD(T) energy printed after each SCF energy. See the
sixth step.) Charge and multiplicity are no longer
assumed to be 0 and 1 when a log does not state them. A termination is
recognised by Gaussian's own line, not by the words "Normal termination"
anywhere in the text. The three stored Opt+Freq logs and the four stored
scan logs are read as before, and the three library entries built from
them are byte for byte what they were.

*An undefined dihedral is not zero.* When an outer atom of the scanned
dihedral lies on the axis, the angle does not exist; both readers had
taken it as 0°, which a wrapped displacement could match. The measurement
now returns no value there, and a scan with such a point is refused.

*Grids that the writer and the reader both support.* A scan step must be
a number from 1° to 120° that divides 360°, and this is checked when an
entry is prepared, before any calculation. Gaussian prints the increment
to four decimals; for seven intervals (51.4286°) the reader had refused
its own writer's scan, because 7 × 51.4286 is 360.0002. The reader now
recognises the printed increment as the rounding of 360/n.

*Which mode a rotor replaces: the test for an open choice.* The earlier
test forbade the chosen pairing and looked at the next best one. When the
torsion overlapped equally with modes at 300, 300 and 494 cm⁻¹ (the
reviewer's control), the next best was the other 300 cm⁻¹ mode, the
choice looked unique, and the species was verified with 300 removed,
although 494 fits equally well and gives another entropy (57.691340
against 58.436865 cal mol⁻¹ K⁻¹ at 300 K, repeated here). The test now
asks the question that matters: for every frequency that the best
assignment removes, is there an assignment at least as good, within
10⁻⁹, that removes that frequency fewer times? If so, the set of removed
frequencies is not determined and the choice is open; modes named by hand
are held fixed in that search. Interchangeable modes of one frequency
(300, 300, 300) do not make a choice open, because the thermodynamics do
not depend on which of them is removed; the software then determines the
set of frequencies removed, not an individual mode. The test is exact: it
agrees with a full enumeration on 2,000 small random problems
(`chk7.py`), and it costs one assignment problem per distinct frequency
removed, so the work grows with the cube of the number of modes times the
number of rotors, not with the number of permutations. An additive rotor
in the Python `Species` class is unchanged.

*A lookup and a fresh build must agree.* Rule: when all the source
records of a library entry are present, what a lookup returns (the
species file, the modes replaced, the settings, the warnings, the status
and the permissions it needs) is what building the entry again from those
records and its `meta.json` returns. The implementation is that sentence:
one routine builds a species from an entry without writing anything; a
lookup runs it and uses the stored files only if they are identical to its
result, and writes the new result otherwise. The reviewer's two cases, a
status changed to "verified" in the record alone and a warning deleted
from the record, are then replaced by the result of the build. (Round 7:
the rule as stated did not hold everywhere. A stored status changed to
"unverified" made the lookup ask for consent that a fresh build did not
need, because the permission was decided from the stored record before the
build was repeated; a recorded charge changed from 0 to `false` survived a
lookup, because the comparison was not sensitive to type; and a rotor list
holding `null` ended in a Python error at lookup where collection refused
it cleanly. None of the three gave a wrong number. See the sixth step.) When some or all source
records are absent, the build cannot be repeated; the entry then stands
on its stored record, and the lookup says so in a message that names
what cannot be re-examined. A record that is altered together with its
hashes is not detected and is outside what these checks can do.

*The fields of an entry are a closed list.* `meta.json` may hold the
fields the library uses and three free-text fields (`smiles`, `formula`,
`note`); a rotor may hold `dihedral`, `sigma`, `label` and `mode`. Any
other field is refused, with its name, because a field the program
ignores looks to its author as if it had an effect. This closes the
reviewer's third blocking case: `"top": [2, 6]` added to a rotor after
the build was ignored at lookup (I = 1.5862 amu Å², S(300 K) 57.247259)
and used by a fresh build (I = 0.7715, 56.698208), both marked verified.
The rotating group is not an input of the library: it is the side of the
bond found from the structure. Someone who needs another group writes a
species file by hand, where `top` remains available.

*Types and completeness.* Coordinates, energies, frequencies and normal
modes are checked as they stand in the file, before any conversion: text
and `True`/`False` are not numbers. An external symmetry number must be a
whole number (2.9 was written as 2 with a warning naming 2.9). (Round 7:
this was checked for a number given by the user, not for the rotational
symmetry number that a Gaussian log prints, of which only the leading
digits were read: a printed 2.9 became 2. See the sixth step.) A
frequency record must hold all vibrations of its molecule: 3N − 6, or
3N − 5 for a linear one, with linearity decided from the structure; the
reviewer's record with one frequency out of 18 was marked verified. A
frequency job that analysed only some modes is therefore refused by the
library; `hr1d g16` and `build_species` warn about the count and go on. A
scale request that is not one of `auto`, `none`, `b3lyp-cbsb7` is refused
(a misspelling had meant "no scaling"). A step recorded as "not a number"
is refused at a lookup.

*The harmonic oscillator at the ends of the number range.* For
x = hcν/kT ≥ 708 the functions are formed from e^(−x/2) taken twice, so
that S, Cv and the thermal energy stay correct down to the smallest
representable numbers and are exactly zero beyond them (before: thermal
energy zero at x = 710, S and Cv zero at 746, Cv "not a number" at 10¹⁵⁵).
ln q is computed directly when q itself is not informative (q overflowed
at x = 10⁻³¹², giving an infinite ln q where the value is 718.40655). The
reference is a 420-digit decimal evaluation, independent of the package's
exponential. For ln 2 ≤ x < 300 with the default scale factors and the
zero-point energy included, every returned number is bit for bit what it
was (the reviewer confirmed this at 4,097 points in its seventh round).
That statement is about this comparison only: the package also evaluates
oscillators outside that range (any mode below about 144 cm⁻¹ at 298.15 K
has x < ln 2), where the values were compared with the high-precision
reference and not bit for bit with the earlier code. One deliberate change
inside the range: with `include_zpe=False`, ln q is computed directly
instead of as the logarithm of a rounded q and can differ in its last
digits. (Round 7: at x = 10³⁰⁸ and at the largest finite number, with the
zero-point energy off, S and Cv were "not a number". See the sixth step.)

*Commands.* `hr1d rxn` prints, before anything is written or started, the
settings in effect (with "no frequency scaling" spelled out when the level
is not B3LYP/CBSB7), the rotors of each species with atom numbers and
symmetry numbers, and whether a calculation will start; `--plan` prints
this and stops. `hr1d smiles run` refuses an entry that was not prepared
for Psi4, and so does the backend itself (before, it started Psi4 in a
Gaussian entry). (Round 7: the plan did not check the request as the real
command does, and `hr1d smiles run` set up the optimiser in entries that
collection would refuse. See the sixth step.) `hr1d g16` refuses a frequency log whose frequency job
did not end normally; before, a normal ending of the optimisation earlier
in the same file was enough, and a species file was written without a
warning. The status of a species is shown as "record checks passed" with
what was checked and what is left to the user; the stored word is still
`verified`.

*Two standalone paths are less strict than the library*, by design, and
differ from it as follows. `hr1d g16` reads logs named by hand: it applies
the reader's checks to each file but has no entry to compare them with,
writes an unmatched rotor as an additional mode with a warning where the
library stops, warns about an incomplete set of frequencies where the
library stops, and applies no frequency scaling unless asked
(`--scale none` is its default; the library's is `auto`). A `Species`
written in Python or in a species file may hold a rotor that replaces no
mode.

Changed labels: Kp is printed as dimensionless together with its standard
pressure (for example "dimensionless (p0 = 1 bar)"); it had been given a
unit of pressure. The signed balance line names the temperature of its
largest value.

Compatibility. The public release before the review corrections is
version 0.2.0 (commit `41b1f09`); 0.3.0 holds the first three steps, and
the fourth step is version 0.4.0. Input that 0.2.0 accepted and
that is now refused, or gives another number, is listed with the old and
new behaviour of each case, and what to do, in the migration table of
`audit/response_round6.md` (Sect. 8), which replaces the one in
`audit/response_round5.md` and corrects it; it was made by running the
same inputs on copies of the two commits, of the first 0.4.0 candidate
and on the fifth step (`audit/checks/chk6_migrate.py`,
`chk7_migrate.py`); the reviewer's corrections to that table, and the
changes of the sixth step, are in `audit/response_round7.md`, Sect. 8,
and those of the seventh step in `audit/response_round8.md`, Sect. 7. In short: a reaction with a species that
has no electronic energy stops (0.2.0 used zero); `pressure` in a species
file is read, and a reaction between species of different standard
pressures stops; `scale_zpe = 0` and an imaginary frequency of zero are
refused; a Fourier fit that the angles cannot determine is refused; a
rotor frequency that matches no mode, a mode used by two rotors, and a
frequency that fits two modes equally are refused, and the oscillator
removed is the listed one; scan arrays and the optional free-rotor switch
respect the stated energy unit; a library species needs a build record of
schema 3, Psi4 records written by 0.2.0 need `--accept-unverified` or a
rerun, as do Psi4 scan records written before 0.4.0 (they hold no
geometries), a library species built with `--allow-missing` needs the
option again, and a scan file of an earlier version that is to be continued needs
`accept_unknown_legacy=True` in Python (the driver has no command-line
option for it). New in the fourth step: a Gaussian scan whose geometries
are off the requested grid, or that did not finish, is refused by the
library and by `hr1d g16`; a library rotor without an identifiable mode
stops the build; a Boolean is not a number in the functions named above.
New in the fifth step: fields of `meta.json` outside the supported list
(among them `top`); a scan step outside 1° to 120° or not dividing 360°;
an unknown scale request; an external symmetry number that is not whole;
text or Booleans as coordinates or as a reduced moment; a frequency
record without the full number of vibrations; a Gaussian log without its
charge and multiplicity (unverified), with an energy that is not SCF or
MP2 (refused), or with a scan point lacking its own final energy
(refused); a frequency job that did not end normally in `hr1d g16`
(refused); `hr1d smiles run` in a Gaussian entry (refused). New in the
sixth step: a library entry whose structures, charge, atoms or index do
not agree with its SMILES (refused), or whose bonds agree with it only
under another distance criterion (unverified); a scan point whose bonds
are not those of the frequency structure (refused); a scan record without
a rotor in `meta.json` (refused); a Gaussian log with no, or more than
one, energy for its final geometry (no energy is taken; the library and
`hr1d g16` then stop); a route whose method the reader does not recognise,
including density functionals that are not on its list (refused; they
were read as SCF before); a printed rotational symmetry number that is not
a whole number (refused); an `--energy-log` file that did not end
normally, has another charge or multiplicity, or more than one final
energy (refused); a harmonic-oscillator result that a floating-point
number cannot hold (an error where "not a number" was returned). New in
the seventh step: a Gaussian log file with jobs at different levels of
theory or with a job whose route cannot be placed, a frequency job
without a geometry of its own, a frequency job by numerical
differentiation, a continuation job that states another charge or
multiplicity than the job it continues, and a scan log with a second job
(all refused); a Gaussian frequency job that does not state its own
charge and multiplicity (unverified in the library, refused by
`hr1d g16`; an earlier job's statement was taken before); a Psi4 entry
with scans still to make and no scan step in `meta.json` (no calculation
is started); and `hr1d rxn` with one species whose entry cannot be used
(no calculation is started for the others). A Psi4 entry
whose run was interrupted is not continued by repeating `hr1d rxn`; that
has been so in every version, and the message now names the command that
continues it (`hr1d smiles run DIRECTORY`). Not a change against 0.2.0:
`Rotor` takes its positional arguments in the order it had in 0.2.0; the
scan unit had been inserted in the middle in an unpublished intermediate
state of the review and now comes after the older arguments, followed by
`mode`.

**Sixth step (after the reviewer's seventh round; version number still
0.4.0; commit `15ce4ff`; retested in the reviewer's eighth round).** The
retest found the three cases of this step corrected and its named
controls passing, and one statement of it too wide: the Gaussian reader
bound the energy to its job and nothing else (marked "round 8" below, and
taken up in the seventh step). In its seventh round the reviewer confirmed the
named controls of the fifth step and then found, outside them, three cases
in which supported input gave a wrong species without a refusal, and a
number of smaller ones. Each was repeated here on an untouched copy of
commit `16a6443` before anything was changed (`audit/checks/chk8.py`, with
its output before and after in `audit/evidence/round8/`); the tests are in
`tests/test_review_round8.py`.

*The entry is the molecule its SMILES names.* The library had compared the
records of an entry with its `meta.json`, and never the `meta.json` with
the molecule. The reviewer changed the SMILES in the `meta.json` of the
real ethanol entry to that of dimethyl ether (the same atoms) and added
the entry to the index under that name; a reaction of dimethyl ether was
then computed from ethanol's records, marked "record checks passed"
(ΔH 20.273 and ΔG 11.053 kcal/mol, ΔS 30.922 cal mol⁻¹ K⁻¹ at 298.15 K
for the stored example reaction; repeated here). A nine-atom record was
also accepted for the SMILES `C`. Now an entry is compared with its SMILES
in what a structure can show: the elements and their counts, the formal
charge, and the bonds, which are found from the interatomic distances
(below 1.3 times the sum of the covalent radii, the criterion that already
decides the rotating groups) and matched to the graph of the SMILES in any
atom order. This is done for the starting structure, for the structure of
the frequency record and for the structure in the species file, and every
scan point must have the bonds of the frequency structure (a bond longer
than 1.5 times the sum of the radii, or a new contact below 1.15 times,
counts as a change). Where a library has an index, the directory must not
be listed there under another molecule. (Round 8: this text said the
directory "must be listed" under the SMILES of the entry. That is not what
the code does, and the reviewer accepted the behaviour and asked for the
wording to be corrected: a directory that the index does not list is found
by its own `meta.json`, as in a library without an index; only a listing
under another molecule contradicts the entry.) A
contradiction is a refusal. Two outcomes are kept apart from it. If the
bonds agree with the SMILES only under a tighter or looser criterion (1.2
or 1.4), the identity is not established, and the entry is unverified
with that reason. If RDKit is not installed, nothing can be compared, and
the entry is unverified likewise. Another spelling of the same SMILES
(`OCC` for `CCO`) is the same molecule, and so is a record with the atoms
in another order than RDKit would give. What is not compared:
stereochemistry, isotopes, bond orders and the spin state. Two
stereoisomers are one entry as far as these checks go; a SMILES that names
stereochemistry or an isotope produces a note that says so, stored with
the build and repeated at a lookup. The note does not certify the
configuration, and the configuration matters: cis and trans isomers and
other diastereomers have different structures, energies and vibrational
spectra, so the thermochemistry of an entry is that of the isomer that
was computed. (Round 8: the response to round 7 had justified the note by
saying that the method's thermochemistry does not use the configuration.
The reviewer rejected that reason, rightly, and accepted the note only as
a stated limit of this version.) The check rests on a distance
criterion and cannot be better than it; it was tested on the molecules of
the stored libraries and on made-up controls, not on strained rings,
hydrogen-bonded complexes or transition structures. One of this work's own
earlier tests contained a structure that was not its molecule (a carbon
dioxide written with the atoms in the order C, O, O at the coordinates of
O, C, O); the new check refused it, and the test's input was corrected.

*One rounding rule for frequencies.* A rotor in a species file names the
mode it replaces by its frequency to two decimals. The frequency list was
rounded with NumPy and the rotor's own frequency with Python's `round`,
which differ for some values that lie between two hundredths as binary
numbers: 250.015 became 250.01 in the rotor and 250.02 in the list. With
neighbouring modes at 250.01 and 250.015 cm⁻¹ the species file then
removed the mode next to the one the normal modes had singled out, and the
entry was marked verified. In this work's four-atom control the entropy at
300 K was 58.6791721267 where the assigned mode gives 58.6792427346
cal mol⁻¹ K⁻¹ (the reviewer's own control has other numbers); with two
rotors, modes 1 and 2 were removed in place of 2 and 3. Now one function
rounds every frequency that is written or compared, with the rule the
lists always used, so the files written before are unchanged. In addition
every species that the library or `build_species` produces is read back
as a user would read it, and the frequencies it removes are compared with
the assignment; a difference stops the build. The mode's position is not
written to the file: with one rule the frequency determines the set of
removed frequencies, and the read-back check tests exactly that.

*One energy for the final geometry of a Gaussian frequency log.* The
reader for frequency logs took the last SCF energy before the frequencies.
The reviewer added a second, different SCF line after the final one of the
stored log of C: the library built a verified species with −1077.09021028
in place of −1077.09025028 hartree (repeated on the local log). And
`hr1d g16 --energy-log` accepted a log whose final termination line had
been cut, on the strength of the termination of the optimisation before
it. The reader now divides a file into its jobs at Gaussian's termination
lines, takes the job that printed the frequencies (without frequencies:
the last job that holds a geometry or an energy), and in it the energies
of the job's kind printed after its last geometry. (Round 8: the
coordinates, the charge and multiplicity and the symmetry number were
still read from the file as a whole, the first statement of charge, the
last symmetry number, and a standard orientation of any earlier job in
preference to an input orientation of the frequency job. See the seventh
step.) Exactly one must be
there. None, or two or more even if equal, and no energy is taken, with
the line numbers in the message; the library and `hr1d g16` then stop.
The energies of the earlier optimisation steps are passed over as before,
and the three stored frequency logs give the species files they gave. An
energy log must end normally in the job that printed its energy, state the
charge and multiplicity of the frequency log (round 8: the statement
compared was the first in the file, not that of the job that printed the
energy), and hold one final energy;
if its geometry differs from the frequency structure (interatomic
distances by more than 0.001 Å) it is used with a note. Limits at that
step: the first route of a file decided the level and the kind of energy
for the whole file (changed in the seventh step: every job is placed by
its own route, and a file with jobs at different levels is refused); a
log of an optimisation alone gives no energy.

*Which energy a route asks for.* The kind of energy is no longer assumed
to be SCF when nothing else is recognised. The route is read at blanks and
at commas; the method must be Hartree-Fock, one of the density functionals
the reader lists (`hr1d.gaussian.SCF_METHODS`) or MP2. An unrecognised
method, no method, or both kinds is a refusal, and so is a log that prints
an energy of another kind than its route (CCSD(T), MP3 to MP5, a
double-hybrid correction, CBS, ONIOM, an excited state, or an MP2 energy
in an SCF job). This is recognition of what the reader supports and a
refusal of what it cannot place. It is not a guarantee about every route
that Gaussian accepts: the spellings tested are those in the test file,
and a functional that is missing from the list is refused although its
energy is an SCF energy.

*Smaller corrections.* The rotational symmetry number printed by Gaussian
is read as a whole token and must be a whole number of at least 1 (2.9 is
refused, where 2 had been taken). When all source records are present, the
permission a lookup needs is decided from the species it has just rebuilt
and no longer from the stored status. Stored and rebuilt records are
compared with their types, so that `false` is not 0. The shape of
`meta.json` is checked before anything in it is used (a rotor list holding
`null` is a refusal, where it had been a Python error). A scan record for
which `meta.json` names no rotor makes the entry unusable, which separates
a rotor that was taken out of the metadata after its scan from a rotor
list that is deliberately empty. `--plan` checks the request with the code
the real command uses: a step of 0 or −30 and a Gaussian request over a
Psi4 entry are refused with the same message as in a run (before: a
division by zero, a plan of −12 optimisations, and an announcement of
Psi4). `hr1d smiles run`, the automatic run of `hr1d rxn` and the backend
itself examine the entry and the records already in it before Psi4 is set
up, and refuse what collection would refuse (before, the optimiser was
reached with Hartree-Fock frequencies in a B3LYP entry, with an orphaned
scan, and with an unknown field). The harmonic oscillator returns zero for
the vanishing tails at any finite x, and an error if a result cannot be
held by a floating-point number; it does not return "not a number".

*What this step refuses that was accepted before*, apart from the faulty
cases: Gaussian logs of density functionals that are not on the reader's
list; a Gaussian log that prints the energy of its final geometry twice; a
library entry with scan files that no rotor refers to; an entry whose
directory the index lists under another SMILES; and a hand-made library
entry without a starting structure. Each gives a message that names the
reason.

No value of the stored examples changes in this step
(`audit/evidence/round8/values_compare.txt`).

**Seventh step (after the reviewer's eighth round; version number still
0.4.0; commit `b06862f`; retested in the reviewer's ninth round, and in
its treatment of files with several jobs replaced by the eighth step
below).** In its eighth round the reviewer found the three
cases of the sixth step corrected and every named control passing, and
then one case outside them that again gave a wrong species without a
refusal. It was repeated here on an untouched copy of commit `15ce4ff`
before anything was changed (`audit/checks/chk9.py` and `chk9_enum.py`,
with their output before and after in `audit/evidence/round9/`); the tests
are in `tests/test_review_round9.py`.

*One job of a Gaussian log, the whole record.* A Gaussian log file may
hold several jobs. "Opt Freq" itself writes two, the optimisation and a
frequency job that continues it; jobs can be chained in one input; runs
can be appended to one file. After the sixth step the reader took the
energy and the normal modes from the frequency job. It still took the
charge and multiplicity from the first statement in the file, the
rotational symmetry number from the last one printed anywhere, and the
coordinates from the last standard orientation before the frequencies in
any job, in preference to an input orientation of the frequency job
itself. The reviewer's example is a file with two jobs for N₂ at one
level, made up for the purpose: 1.10 Å in the first job, 1.15 Å in the
frequency job. When the frequency job printed only an input orientation,
or no geometry at all, the 1.10 Å structure of the first job was used
with the energy and the frequency of the second: S(300 K) 45.8355215664
where the structure of the frequency job gives 46.0121910302
cal mol⁻¹ K⁻¹, in the library (record checks passed) and in `hr1d g16`.
The difference is 2R ln(1.10/1.15), the change of the rotational entropy
of a linear molecule. A frequency job that stated another charge or
multiplicity than the first job was recorded with the state of the first,
and so were single-line edits of the stored log of structure C (a quartet
or a cation in line 2033, or that line removed), all verified. An
`--energy-log` file was compared by the first statement of charge and
multiplicity in it and not by that of the job that gave the energy. All
of this was reproduced here before the change.

The reader now selects one job and reads every part of the record inside
it. The job is the last one that printed frequencies; in a file without
frequencies, the last that printed a geometry or an energy. A job ends at
its termination line, and the start of a new run or job step also starts
a job. From the selected job come the coordinates and atoms, the energy,
the charge and multiplicity, the rotational symmetry number, the
frequencies and normal modes, and how the job ended. What the job does
not print is missing and is not taken from another job: a selected job
without a geometry of its own is refused; without a statement of charge
and multiplicity the record has none, which the library treats as it
treats any record that does not state them (unverified, with consent) and
`hr1d g16` refuses; without a symmetry number the geometry decides, as it
does for a record that never printed one. The coordinates are those of
the last evaluation before the frequencies: Gaussian prints the tables of
one evaluation together, and of those the standard orientation is taken
when it is there, because the normal modes are printed in it, and the
input orientation otherwise. For the three stored logs the choice was
tested against a property of the modes themselves: a vibration carries no
angular momentum about the centre of mass in the frame of its own
coordinates, and the printed modes satisfy this to 0.04–0.08 (a relative
measure, limited by their two decimals) with the coordinates the reader
returns, against 0.63–0.74 with the input orientation of the same job.
That is evidence for the rule on three molecules; it is not a check the
program runs.

*What stands between two jobs.* The one thing the record takes from
another job is the name of its level of theory, and only in the case
Gaussian itself creates. The frequency job of "Opt Freq" has a route of
its own, written by the program, with `Geom=AllCheck` and with the method
and basis in another spelling (UB3LYP/6-311G(2d,d,p) where the input said
B3LYP/CBSB7). Such a job is read as a continuation of the job before it,
if that job ended normally. It takes the level name of that job when both
name the same method (apart from the R, U or RO that Gaussian adds, and
the FC of MP2) and either the same basis set or two names for a basis set
that both jobs print alike in their "Standard basis:" lines. If the two
print different methods or basis sets, or name two different SCF methods,
the file is refused. If the names differ and the prints do not settle it,
the level of the record is not established: the library says so and asks
for consent, and does not call the entry verified. A continuation that
states another charge or multiplicity than the job it continues
contradicts it, and the file is refused in either direction. Every job of
a file must have a route the reader can place, and all jobs must be at
one level: a file with jobs at different levels, which the earlier reader
accepted under its first route, is refused, with the advice to give each
calculation its own file. This is a narrowing, made on purpose; reading
mixed-level files was never a tested capability. When a file holds jobs
that are not the selected one or the chain it continues, the record is
built and a note says which job it is. Frequencies by numerical
differentiation (`Freq=Numer`) are refused, because such a job prints
displaced structures before its frequencies. A scan file must hold the
scan job alone: its points, its statement of charge and multiplicity and
its route are read from the whole file, and a second job in it is a
refusal.

The same enumeration was run on both versions
(`audit/checks/chk9_enum.py`): every file of two jobs over four choices
of orientation tables, frequencies or not, a statement of state or not,
an energy or not, a termination line or not, and continuation or not
(16,384 files), and a smaller set of three-job files (4,096), each job
with its own bond length, energy, multiplicity and symmetry number. The
expected record is worked out from the description of the jobs. The
third candidate returned a record that was not the selected job's for
7,680 of the two-job files and 2,688 of the three-job files (a structure
or a multiplicity of another job, or a selected job without a geometry);
the corrected reader returns none, and refuses no file whose selected job
holds a geometry. The files are made up, and the enumeration covers the
properties listed, not Gaussian output in general.

*Limits of this reader, as tested.* The rules were tested on the three
stored Opt+Freq logs, on the four stored scan logs, and on made-up files
in the layout of Gaussian output. No log of an MP2 job, of a job chained
by hand, of another Gaussian version or of a calculation with a general
basis set is at hand, and the spelling Gaussian gives to the route of an
MP2 frequency job is taken from memory. A general basis set prints no
"Standard basis:" line; an "Opt Freq" log with one and with a compound
method keyword would therefore need consent. The selection of the job is
a rule, not a judgement: in a file with two frequency jobs the last is
read, whichever the user meant, and the note says so.

*Smaller corrections.* A rotor label in `meta.json` that is not a text
(the reviewer's list) is a refusal with a message, where the comparison
of labels had raised a Python error in every command. A Psi4 run that
still has a scan to make needs a usable scan step in `meta.json` before
anything is set up: with the step missing or `null`, the Python route had
reached the set-up of a new calculation (the step is needed only after the
frequencies) and `hr1d smiles run` had ended in a Python error. Reading
complete records that declare no step is unchanged; they are read with the
step of the scan itself, and nothing is started. `route_level` recognises
the MP2 spellings that the energy recognition already knew (`MP2=Full`,
`UMP2(FC)`, `MP2=(Full,Direct)`), so that a library entry at such a level
no longer needs consent for a route the reader had placed; the level is
the keyword as written. The MP2 energy is found by one pattern, with any
spacing around the `=` of `EUMP2`, for reading it and for noticing it in
an SCF job; before, `EUMP2=` was seen by neither, and of two differently
spaced values only the first was visible.

*One species, or the whole reaction.* `plan` and `ensure` judge one
species. `hr1d rxn` had run them species by species, so that with a
refused ethanol entry it skipped ethanol, as announced, and started the
calculation of ethene. The command now examines every species of the
reaction first and starts no calculation for any of them if the entry of
one cannot be used; the reason is printed, also under `--plan`. A species
that only waits for its calculation, for Gaussian jobs or for
`hr1d smiles run` is not a reason, so preparation and recovery work as
before. What is not found in advance: a stored species that needs
`--allow-missing` or `--accept-unverified` is met when its turn comes, as
before, because that is decided by building it.

*What this step refuses that was accepted before*, apart from the faulty
cases: a Gaussian log file with jobs at different levels of theory, or
with a job whose route the reader cannot place, wherever it stands; a
frequency job by numerical differentiation; a scan log that holds a
second job; a log whose selected job states its charge and multiplicity
twice with different values, or prints two different symmetry numbers.
And what now needs consent: a Gaussian frequency job that does not state
its own charge and multiplicity although an earlier job in the file does.

No value of the stored examples changes in this step, and the three real
Gaussian entries are rebuilt byte for byte
(`audit/evidence/round9/values_compare.txt`, `real_records.txt`).

Unchanged: the physical model and its defaults, the definitions of I(2,1),
I(2,2) and I(2,3), and the numerical settings (I(2,3), 1001 grid points,
1 bar, the free-rotor switch off). The two-axis estimate of Sect. 5.2 is an
addition under its own name.

Not done, and limits to know: basis-set and method aliases; a check of a
Gaussian scan against the frequency job it followed (Gaussian logs do not
carry one; a first scan point more than 0.05 kcal/mol from the optimised
structure gives a warning, repeated at a lookup whenever the build can be
repeated or the record holds it); any check that a stored point of the
Psi4 driver had converged; any protection against deliberate forgery of a
record together with its provenance file. A Gaussian scan made in the
opposite direction to the entry's step is refused by the library, not
re-read backwards; only the standalone reader accepts a negative step.
The search for an open choice of modes solves one assignment problem per
distinct frequency removed; it was timed on molecules of the size used
here and not on very large ones. Energies other than SCF and MP2 are not
read from Gaussian logs. An atom (no vibrations) is supported with Psi4
and in species files, not through the Gaussian reader. The force-field
minimisations that choose the starting conformer are not checked for
convergence. A symmetry number of a rotor in a hand-written `Species` is
not required to be whole. `hr1d g16` on logs named by hand is less strict
than the library, as described above. A Gaussian log is read as one job
of one level (seventh step); files that mix levels, numerical frequency
jobs and scan files with a second job are refused, not interpreted.

**Eighth step (after the reviewer's ninth round; version number still
0.4.0; commit `1135093`; retested in the reviewer's tenth round).** In its ninth round the reviewer found the case of
the seventh step corrected and every named control passing, and then four
cases outside them, all in the Gaussian reader. Each was repeated here on
an untouched copy of commit `b06862f` before anything was changed
(`audit/checks/chk10.py`, output before and after in
`audit/evidence/round10/`); the tests are in
`tests/test_review_round10.py`.

*The four cases.* (1) A frequency job printed the input and standard
orientation of one structure and then the input orientation of another,
with no energy between them; the reader returned the earlier standard
orientation. The response to round 8 had said that a repeated kind of
table opens a new group; the code grouped by energy lines only, and the
statement was wrong. (2) A frequency job without its termination line,
followed by another calculation that begins with nothing but its route
section, was read as one job: the later calculation supplied the
termination and could supply the statement of charge and multiplicity.
(3) In a chain of three jobs joined by `Geom=AllCheck` with
multiplicities 3, not stated, 1, only neighbours were compared, and the
file was accepted. (4) The rows of the normal-mode displacements were
taken by position. With the rows of atoms 1 and 2 exchanged in the first
block of the stored log of species C, another mode was matched to a
rotor: the frequencies removed became 87.46, 190.26 and 242.71 cm⁻¹ in
place of 87.46, 48.04 and 242.71, S(300 K) became 95.8504836650 in place
of 93.1787119526 cal mol⁻¹ K⁻¹, and the entry stayed verified (the
reviewer's numbers, reproduced here to the last digit). The fourth case
is older than the review's corrections; the first three are in code
written in the seventh step.

*One calculation per file.* The seventh step had made the reader select a
job in a file with any number of jobs. Three of the four cases are
failures of the rules that needs: where a job ends when a line is
missing, what a chain carries from job to job, which of several tables
belongs to the last evaluation. The first author's judgement on reading
the ninth-round report was that this generality is not needed, and that
the reader should accept less (27 December 2026). The reader now reads a
file with one job, or with the two jobs Gaussian writes for one "Opt
Freq" input (an optimisation that ended normally and printed no
frequencies, then a job whose route says `Geom=AllCheck`), and takes the
record from the last job. Other files with several jobs are refused:
appended runs, jobs chained by hand, three or more jobs, two frequency
jobs. (The reader does not check that the first job of a pair is an
optimisation of the same run; a file that only looks like the pair is
read as one. `audit/BACKLOG_0.4.1.md`, item 3.) A scan file holds the scan job alone, as before. A job has one
route section, read to the dashed line that closes it however many lines
it has (the six-line limit the reviewer found is gone; keywords that
restrict what is read, `Geom=AllCheck` and `Freq=Numer`, are also found
when they stand on a line of their own); a second route section in a
job, or a route that is not closed, is refused. With at most two jobs,
the comparison of charge, multiplicity and level between neighbours is
the whole comparison, and the three-job chains of case (3) are refused
whatever they state. This is a loss of function against the fourth
candidate, by decision: files that it read with a note are now refused,
among them the reviewer's own intact controls made of two separate jobs
(`audit/response_round9.md`, Sect. 6). The input files that `hr1d`
prepares produce none of them.

*The structure of the last evaluation.* An input or Z-matrix table opens
a new evaluation, and so does a standard table that follows a standard
table or an energy; the tables of the last evaluation are therefore one
or two. Of two, the standard orientation is returned, and the two must
be one structure: after the best proper rotation and shift no atom may
be more than 5 × 10⁻⁵ Å from its place, or the file is refused. The
limit is about thirty times the misfit that the rounding of six printed
decimals in two tables allows (about 1.7 × 10⁻⁶ Å) and 42 times the
largest misfit in the three stored logs (1.2 × 10⁻⁶ Å;
`audit/evidence/round10/table_fit.txt`). It is a check
that two tables are the same structure, not a check of the frame of the
normal modes, for which no threshold is used.

*Rows of the normal modes.* Each row must carry the number and the atomic
number of the atom at its place (and the coordinate number in the
high-precision layout) and one finite value for each coordinate of each
mode of its block; each block must hold exactly one row per atom (three
in the high-precision layout) and be preceded by its line of
frequencies; a file with both layouts must give the same frequencies in
both. Anything else is refused. Rows are not put back in order: a file
whose rows are out of order has been altered, and what else was altered
cannot be known. A coordinate table that has lost the line naming it is
refused as well.

*A holdout not drawn from the report.* Every line of the three stored
Opt+Freq logs and of three made-up logs was, in turn, deleted, repeated
and exchanged with the next line, and the file read again
(`audit/checks/chk10_lines.py`). A damaged file must be refused, or give
the record of the intact file (possibly marked as not ended normally or
with a value missing). On the fourth candidate 654 of the
39,088 damaged files gave another record; on this tree none
does. Two of the defects it showed were not in the reviewer's report (a
block of modes passed over when its line of frequencies was deleted, and
the input orientation returned when the title of the standard
orientation was deleted) and were corrected with the rest. The check
covers single-line damage of these files, not damage in general.

*A stored species without its output files.* The seventh step had made
`hr1d rxn` examine every species before starting anything, and applied
the check for starting a Psi4 calculation to species that need none: a
stored species whose frequency record, or all of whose records, had been
removed was still served by a lookup but stopped the reaction. That was
a regression and is corrected: reuse of a stored species is judged as a
lookup judges it (a whole build record of this entry and this species
file); the check for starting or continuing applies where something
would be started; and what a collection of an entry would refuse
outright is looked for in the records of either program, so that an
unreadable Gaussian output now stops the command before the input
directories of the other species are written. Not covered, and said so
in the README: whether a species needs consent is known only when it is
built, so the command can still stop there after starting another
species. A refusal at that point is now a message; it had been a Python
traceback.

*Limits.* The rules were tested on the three stored Opt+Freq logs, the
four stored scan logs and made-up files. No log of an MP2 job, of
another Gaussian version, or with `Freq=HPModes` is at hand; for the
high-precision layout only the made-up fixture was read. A title that
starts with `#` is refused because it cannot be told from a route
section. A calculation appended to an unfinished job without any route
section cannot be recognised as a second calculation; its termination
line then closes the job in front of it. An enumeration of 64 one-job,
8,192 two-job and 16,384 three-job made-up files against the new rule
gave no record outside it and no refusal inside it; it covers the
properties listed in the test, not Gaussian output in general.

**Ninth step (after the reviewer's tenth round; version number still
0.4.0; commit `090e890`; retested in the reviewer's eleventh round and
accepted).** The reviewer accepted the rule of one calculation
per file and found the cases of the eighth step corrected or refused.
It held the candidate for three cases, each made by editing a copy of the
stored log of species C and each repeated here on an untouched copy of
commit `1135093` before anything was changed (`audit/checks/chk11.py`,
output before and after in `audit/evidence/round11/`; tests in
`tests/test_review_round11.py`). By agreement of the first author and the
reviewer this step corrects those three and nothing else; the other
points of the round are in `audit/BACKLOG_0.4.1.md`.

*Statements read from other text.* The reader searched every line of a
job for the words "Charge = … Multiplicity = …" and "Rotational symmetry
number". With the statement of the frequency job deleted and the words
put into the title of the job, a doublet was read and the entry was
verified without the consent a missing statement requires. With the
symmetry number deleted and "Rotational symmetry number 4." in the title
or the archive entry, S(300 K) became 90.4238618944 in place of
93.1787119526 cal mol⁻¹ K⁻¹ under a verified record (the reviewer's
numbers, reproduced here). Now the charge and multiplicity are read only
from a line of their own in the input section of the job, after the
route and the title section and before the first geometry, energy or
frequency section; the symmetry number only from a line of its own after
the line that opens the frequency section; lines of the title and of the
archive entry are never read for these statements (an archive entry that
holds calculation output is still a refusal, as before). A title that holds other numbers than the
job states no longer stops the file, which it had done.

*A fragment after the frequencies.* The eighth step had stated as a limit
that a calculation appended without a route section is not recognised.
The reviewer showed the consequence: with the last line of the log
replaced by a statement of charge and multiplicity, an orientation table,
an energy and a termination line, the frequency job counted as ended
normally, and the fragment could supply a missing state without consent
or a symmetry number. Now a geometry, an energy, or a statement of charge
and multiplicity that differs from the job's own (or stands where the job
states none), after the frequency section, is a refusal. Such lines are
never the statement of the job. What remains a limit: a fragment that
holds only what a frequency job itself prints after its frequencies (a
termination line, a symmetry-number line) cannot be told from the job's
own output.

*The frame of the normal modes.* The eighth step read an input
orientation after a standard orientation as a new evaluation and returned
it. With the two tables of the frequency job of C exchanged and nothing
else changed, the geometry was returned in the input frame while the
modes stayed in the standard frame; the modes matched to the rotors
became 359.88, 190.26 and 3030.69 cm⁻¹ in place of 87.46, 48.04 and
242.71, and S(300 K) 100.2370704255 in place of 93.1787119526, verified
(the reviewer's numbers, reproduced here). The commit before had read
this file correctly, so this was a regression of the eighth step, and an
earlier test had been changed in a way that hid it: its check that the
stretching mode lies along the bond had been dropped for this order. Now
a standard orientation directly followed by an input orientation of the
same structure (within the 5 × 10⁻⁵ Å of the table check, no energy
between them) is one evaluation and is returned in the standard
orientation; an input orientation of another structure is a new
evaluation, as in the eighth step. The assertions of the earlier test
are restored. The reader still does not test the frame itself; a
run-time check is deferred (`audit/BACKLOG_0.4.1.md`, item 7). No stored
log shows Gaussian printing the reversed order.

*Newly refused, newly read.* A frequency job that prints a geometry or an
energy after its frequency section is refused; none of the stored logs
does, and whether some supported Gaussian job type does is not known
here. A title that contradicts the statement of the job is no longer a
refusal.

## 6. A second test: two more papers, chosen blind

At the author's suggestion each of us picked a paper on small-molecule
gas-phase thermochemistry, with Claude's pick sealed by a SHA-256 hash
until results existed. What was blind is the selection of the papers. The
protocol set a limit of publication before 2010; the author's pick, from
2017, is an exception to it, recorded as such. The protocol, the
hashes and the documented decisions are in `experiments/paper-pair/`. A
hash shows that a file was not changed after the hash was published; it
cannot show what was or was not looked at before. The results for the 2017
paper depend on this work's transcription of its tables, which the
reviewer could not check against the source.

**Author's pick: Červinka, Fulem, Štejfa, Růžička, *J. Chem. Eng. Data* 2017**
(doi:10.1021/acs.jced.6b00757), on uncertainties in 1-DHR thermochemistry.
A subset was fixed before any calculation: the sensitivity analysis and 20
of its 62 rotors at four levels of theory (five table columns: one level
also with zero-point energy).

* Sensitivity analysis: the stated numbers are reproduced for the model
  tested (heat capacity maximum at a barrier that depends on the reduced
  moment: 10.8, 11.5 and 12.0 kJ/mol at 300 K for 2, 5 and 10 × 10⁻⁴⁷ kg m²,
  and 18.8, 19.8 and 20.0 at 500 K, all maxima on this work's grid of
  barriers; the reviewer's finer search at 300 K gives 10.80, 11.53 and
  11.88; a 15 % barrier error giving up to 4.3 %
  in Cp and 15.9 % in S; a
  6–14 % tolerance on the reduced moment for 3 % in S). One statement is not:
  the paper reports slow convergence with grid size (0.015 J/mol K error at
  1001 points), whereas this implementation is converged to 1e-11 at 201.
* Barriers: of 100 table cells (20 rotors, 5 columns), 89 agree with this
  work's transcription of Table S1 within 0.10 kJ/mol and 93 within 0.15
  kJ/mol. The second limit is the one declared here; it is wider than one
  unit of the last printed digit. The mean absolute difference over those
  93 is 0.03–0.04 kJ/mol in every column. The other seven differ by 1 to
  11 kJ/mol; with them, the mean absolute difference over all 100 cells is
  0.42 kJ/mol (check). For five of the seven a candidate explanation was
  proposed after the results were seen: for 1,2-dichloroethane (two cells)
  and ethanol (one cell) a barrier measured from a different conformer than
  in the paper's other columns, and for butane (two cells) the methyl-rotor
  barrier in place of the ethyl-top barrier. The alternatives were proposed
  here; the residuals are the reviewer's, computed from the stored data: the residuals are +0.03 and −0.01
  (butane), −0.003 and +0.16 (dichloroethane) and +0.05 kJ/mol (ethanol),
  so four of the five fall within 0.15 and one (32.06 against 31.9) does
  not. These are readings that fit most of the numbers, not accounts of how
  the 2017 values were made. For the second ethanol cell (with zero-point
  energy) two different readings both fall within 0.15, so the test cannot
  tell them apart (15.85 and 15.67 against the printed 15.8; the reviewer's
  comparison), and one hydrazine entry is inconsistent with its neighbours
  and stays unexplained. The reviewer has not seen the original
  Table S1; these are comparisons with a transcription.
  Table: `experiments/paper-pair/jim/results/barriers_vs_paper.md`; reasoning:
  `experiments/paper-pair/PROVENANCE.md`.

**Claude's pick: East & Radom, *J. Chem. Phys.* 106, 6655 (1997)**, ab initio
third-law entropies. 30 of the paper's molecules were recomputed at its
levels (MP2/6-31G(d) structures, HF/6-31G(d) frequencies scaled by 0.8929,
MP2/6-311+G(2df,p) barriers). Two approximations differ from the paper's
procedure: for two-top molecules I(3,1) stands in for its I(4,1), and the
cosine-potential rotor is solved numerically instead of read from the
Pitzer tables. The hashes sealed the choice of paper and a first protocol
written from memory; the protocol hash was fixed after one pilot
calculation. A hash shows that a file did not change afterwards. It does
not show what was known when the file was written, or fix later choices. After the reveal the protocol and the molecule set
were realigned to the paper (12 of the 19 sealed molecules kept, 18 added),
as `experiments/paper-pair/PROVENANCE.md` records, together with the later
decisions on the water pilot, the handling of ethanol, conformers and rotor
definitions. The choice of paper was blind; what followed was an
exploratory comparison, not one fixed in advance.

| Total entropy at 298.15 K, J/mol K | Molecules | Mean abs. difference from the paper | Largest |
|---|---|---|---|
| Rigid molecules | 18 | 0.01 | 0.15 (methane; the paper's own tables disagree) |
| Rotor molecules, model E1 | 12 | 0.02 | 0.07 |
| Rotor molecules, model E2 | 12 | 0.02 | 0.12 |

Torsional barriers agree within 0.04 kJ/mol and reduced moments within
0.001 amu Å².

Both papers' source PDFs are kept out of the repository.

## 7. Limits of this reproduction

* No 1° scans; the step-size reference is the 5° scan, and the step-size
  result is for two rotors of one molecule.
* Density fitting and a different program mean energies are not bit-for-bit
  comparable with Gaussian 03. For the 2–3 rotor the Table 2 entries agree
  within 0.01; that is one rotor at one level, not a general bound.
* The printed 4–3 block of Table 2 is compatible with a reduced moment near
  48, the paper's plotted I(2,2) for that rotor. Whether that value was
  used in 2007, and why, is not known. The Table 3 offsets and the
  inconsistency between Tables 2 and 3 remain unexplained.
* The paper's I(2,2) curves (Fig. 7b) are not reproduced by this work's
  implementation of the definition in its text, and the I(2,3) curve of the 2–3 rotor has a different
  angular profile from Fig. 7c; no relabelling of the angle tested by the
  reviewer removes the difference.
* Fig. 4 is checked at three of twelve angles per transition state, not as
  full re-optimised scans, and the reviewed outputs show no final
  constrained Hessian analysis of the re-optimised geometries, whose saddle
  character is therefore not established (Sect. 3.7). This is a stated
  limit of the reproduction: the first author decided on 26 December 2026
  not to pursue the additional calculations. Ordinary frequency calculations there would not
  settle the matter: with the dihedral constrained, the test is one
  negative curvature in the space left free by the constraint, and the
  connection to reactant and product needs path following. Neither was
  done.
* What could resolve the open points on the paper is the 2007 material:
  the input and output of the Table 2 and Table 3 calculations, the
  geometries and angle definitions behind Figs. 4–7, and the code. None of
  it was available. Agreement between this work and the reviewer does not
  replace it: both started from the same paper, the same SI and largely the
  same stored data.
* Of the structures of C found at eight distinct energies, only the lowest
  has a frequency calculation; the others are not shown to be minima or to
  be distinct conformers. The HF/3-21G surface was not mapped beyond the two scans.
* The Gaussian 16 log files are not public; a reader can verify that check
  from parsed results only. The reviewer has read the local logs.
* The software does not reject every invalid input. What it now refuses
  and what it only warns about is in Sect. 5.7, with what is still not
  done. The stress cases found by the review did not affect any number
  reported here. Nothing here supports a general claim that the software
  is reliable beyond the cases tested.
* No human scientist has independently compared this work's figures with
  the paper's panels (Figs. 4–7), or checked the Table 1 caption, the
  interchange of headings in Table 2 and a sample of the residuals. The
  figure comparisons quoted in this text are the reviewer's.
* Coupled rotors, variable reduced moments I(θ) in the Hamiltonian, and
  tunnelling beyond Wigner are not implemented.

## 8. Cost

The figures below are a rounded snapshot of the two compute ledgers (1416
job records). They exclude the Gaussian 16 jobs and attempts that stopped
before writing a record, and model tokens are counted separately.

See RESOURCES.md. In short: one laptop, about 14.5 hours with jobs running,
94 CPU core-hours of electronic structure (83 for the 2007 paper, 11 for the
paper-pair experiment), and about 0.31 million model output tokens.

## 9. The independent review

This section describes how this work was reviewed and what the review
changed. The review ended on 28 December 2026 with its eleventh round, in
which the reviewer accepted version 0.4.0 at commit `090e890` for release
(Sect. 9.2 and `audit/acceptance_round11.md`). The text changes made
after that commit were not reviewed, and nothing should
be read as verified by the reviewer unless it says so. Statements such as
"this revision" and "uncommitted" in the table of Sect. 9.2 describe each
state at the time its response was written; the states the reviewer
examined in its seventh to eleventh rounds are commits (`16a6443`,
`15ce4ff`, `b06862f`, `1135093` and `090e890`; not pushed when they were
examined). This work's side of the
record (responses, check scripts, evidence files) is in `AUDIT.md` and
`audit/`. The reviewer's own record (its calculations, logs, digitised
figures and source images) is in its audit directory, which is not part of
this repository; what is quoted from it here is quoted as the reviewer's.

From its fourth round on, the reviewer keeps two assessments apart, and so
does this text: the reliability of the software, where the remaining
defects can be acted on, and the reproduction of the 2007 paper, where
several discrepancies may never be resolved without the 2007 records.

### 9.1 Who did what

* **Reviewer.** OpenAI Codex, a different AI system from a different
  vendor, commissioned by the first author and working in its own clone of
  the public repository, with the published paper and its Supplementary
  Information. It was asked for an adversarial scientific and computational
  review. By its own account it first inventoried the repository, then
  reconstructed the paper and fixed its acceptance criteria before it
  examined the implementation and the results, and its technical
  assessment preceded its reading of this manuscript; diagnostics it
  developed later (shifted angles, other atomic masses, truncation instead
  of rounding) were exploratory, and rounds 2 to 8 were informed
  follow-ups (in round 8 it read the response first, reran the named
  controls and its earlier scripts, and added holdouts made without the
  respondent's fixture helpers). From its second round on it also read the author's checkout,
  including local files that are not in the repository, without writing to
  it; from its fourth round on it ran its tests and replays in copies.
* **Respondent.** Claude Fable 5.2, the model that produced this work, in a
  session other than the one that built it. It was instructed to treat each
  finding as a claim to test and not to defend the earlier work. That the
  session was a different one and had not seen the review beforehand are
  the respondent's own statements; the reviewer cannot verify another
  session's identity or earlier context, nor exactly what the first author
  read.
* **Decisions.** The first author. After round 1 nothing was changed until
  he had read the response. After round 2 he authorised corrections to the
  software, the tests and the documents before the reviewer's retest. After
  round 3 the corrections were prepared as a proposed patch, which he read
  and then had applied to his checkout. After round 4 he authorised
  corrections in the checkout, with the tests to be written first. He
  chose the version numbers, had the second and third candidates frozen
  as local commits for the reviewer, and decided that nothing is pushed
  before a candidate is accepted.

Neither side ran new electronic-structure calculations. The prompts and
session identifiers of both systems are not in the repository, and the
reviewer did not check any remote state or the time of a push.

What is independent and what is shared. The reviewer's Fourier and
spectral code, its thermochemistry, its parser of the local outputs and
its extraction of points from the paper's figures are its own, and
agreement between its numbers and this work's is agreement between two
implementations. The inputs are shared: the same paper, the same SI and
the same stored electronic-structure data. Agreement therefore tests the
arithmetic and the reading of the paper, not the data, and not what was
done in 2007.

### 9.2 Sequence

| Round | Version | What was done |
|---|---|---|
| 1, review | commit `5ead24c` | The reviewer recomputed quantities with its own Fourier and spectral code, digitised figures of the paper, reanalysed the stored molecular data and replayed the workflows. Twelve findings, F1–F12. |
| 1, response | `5ead24c`, nothing changed | Each finding tested in a scratch copy or read-only (`audit/response_round1.md`, `audit/checks/chk1.py`, `chk2.py`). The respondent classed eight findings as confirmed and four as confirmed in part; that is its own classification, not a score by the reviewer and not a count of subclaims. |
| 1, corrections | commit `41b1f09` | Scientific text corrected in `MANUSCRIPT.md` and `PROVENANCE.md`. The commit also added `AUDIT.md`, the response, the check scripts and a `PROGRESS.md` entry (nine paths in all). No package or workflow code changed; the check scripts it added are executable. |
| 2, review | `41b1f09` | The reviewer checked the corrected text, repeated selected calculations, tested alternative explanations and answered five questions put to it. Its decision: a major revision was still appropriate. |
| 2, response and corrections | uncommitted working tree on `41b1f09` | Round-2 claims tested (`audit/checks/chk3.py`); software corrected with tests; text revised; the two-axis option added on the first author's decision (`audit/response_round2.md`). |
| 3, review | that working tree, as a snapshot recorded by the reviewer with the hashes of 1,246 files | Regeneration defect retested and accepted as closed for the snapshot; two-axis calculation verified as an addition; F8–F10 judged partly resolved, with new counterexamples; two new errors found in the revised text. Decision: major revision retained for the study and software claims. |
| 3, response and corrections | proposed patch on that snapshot, then applied to the checkout | Round-3 claims tested (`audit/checks/chk4.py`); controls written first, then the software changes; text corrected (`audit/response_round3.md`). |
| 4, review | the checkout with that patch: HEAD `41b1f09`, 22 modified and 21 untracked paths; the reviewer recorded hashes and modes of 1,256 files, local logs included, leaving out `play/`, git metadata and caches | 66 tests, two regeneration passes, 510 inertia comparisons and 134 reporting cells confirmed; F1 stays closed; most round-3 cases fixed; three issues to settle before the package is relied on for new data (library identity, scan restart, ambiguous pairing of modes), with further counterexamples. Decision: major revision for general software claims; substantial partial reproduction of the paper. |
| 4, response and corrections | this revision: version 0.3.0, the commit after `41b1f09`, committed on the first author's decision before the retest | Round-4 claims tested (`audit/checks/chk5.py`); 40 tests written first, then the software changes; text corrected (`audit/response_round4.md`). |
| 5, review | commit `8bbe6cd` (version 0.3.0), in the reviewer's own copies | 106 tests, the 40 new controls, two regeneration passes, 510 inertia comparisons and 134 reporting cells confirmed; most round-4 software findings resolved; stored data, examples and results unchanged. New counterexamples in the library, three of which ended in a species marked verified (a Gaussian scan with a repeated block; a frequency record without normal modes; a build record whose reasons had been removed); smaller findings on scan restart, the harmonic oscillator at extreme arguments, the gate and the meaning of `mode`; corrections to this text. Decision: the archived workflow passes; library validation to be revised before automatic collection is relied on for new data; the reproduction assessment unchanged. |
| 5, response and corrections | this revision: version 0.4.0, uncommitted changes on `8bbe6cd` when the response was written | Round-5 claims repeated (`audit/checks/chk6.py`); 88 tests written first, then the software changes; text corrected (`audit/response_round5.md`). |
| 6, review | that working tree (HEAD `8bbe6cd` with uncommitted changes, version 0.4.0), identified by the reviewer's file hashes and by `audit/evidence/round6/end_state.txt` | 207 tests under both thread settings (204 and three skipped without the local logs), two regeneration passes and the value comparisons confirmed; the thread-dependent differences isolated to the `eigvalsh` call. Most round-5 findings resolved. Not accepted for release: three new cases ended in a species marked verified (a scan energy from an earlier optimisation step than its geometry; a duplicate mode hiding an equally good different frequency; a rotating group changed in the metadata after the build), with further findings on value types, incomplete frequency records, undefined dihedrals, the oscillator at the ends of the number range, the standalone Gaussian command, the documentation for a new user and the migration table. |
| 6, response and corrections | uncommitted changes on `8bbe6cd` when the response was written, version number kept at 0.4.0, identified by `audit/evidence/round7/end_state.txt`; then committed without change, on the first author's instruction, as `16a6443` (not pushed) | Round-6 claims repeated (`audit/checks/chk7.py`); 99 tests written first and run against a preserved copy of the candidate, then the software changes; README rewritten as the starting document; text corrected (`audit/response_round6.md`). No electronic-structure calculation. |
| 7, review | commit `16a6443` (the second 0.4.0 candidate), whose tree the reviewer found identical to that manifest | An acceptance review against the finite list of `audit/response_round6.md`, Sect. 11. The identity and workflow checks and every named control of the list passed, among them the six real library entries, the reviewer's own enumeration of 12,738 assignment problems and the bit-for-bit comparison of the oscillator. Decision: hold. Outside the named controls, three cases gave a wrong species without a refusal (an entry relabelled as another molecule; a replaced mode that changed when the file was written, from two rounding rules; a frequency log with two final energies), and one acceptance condition failed as worded (the oscillator at the largest finite arguments). Further findings on method recognition, record comparison, the printed symmetry number, planning and execution; corrections to the migration table and to this text. The reviewer accepted the finite stopping rule, with the distinction between a named test passing and a general condition holding. |
| 7, response and corrections | uncommitted changes on `16a6443` when the response was written, version number kept at 0.4.0, identified by `audit/evidence/round8/end_state.txt`; then committed without change, on the first author's instruction, as `15ce4ff` (not pushed) | Round-7 claims repeated on an untouched copy of `16a6443` (`audit/checks/chk8.py`); 231 tests written first and run against that copy, then the software changes; text and migration history corrected (`audit/response_round7.md`). No electronic-structure calculation. |
| 8, review | commit `15ce4ff` (the third 0.4.0 candidate), whose tree the reviewer found identical to that manifest (637 hashes and the manifest itself) | An acceptance review against the finite list of `audit/response_round7.md`, Sect. 11, informed by that response. The three cases of round 7 were found corrected, and every named row passed (workflow, the twenty named controls, both numerical rows, the three document rows), with the reviewer's own enumeration of 12,738 assignment problems, a 400-digit comparison of the oscillator at 319 points and separate holdouts for the identity check. Decision: hold. One new case outside the named controls gave a wrong species without a refusal: a Gaussian log with several jobs was read in parts (energy and modes from the frequency job; structure, state or symmetry number from another). Further findings, none blocking: a list as rotor label raised a Python error; a new Psi4 calculation could be set up without a scan step; MP2 spellings whose level was not recognised; `EUMP2` markers with other spacing; `hr1d rxn` started work for other species when one was unusable; a statement in the response about the library index that the code does not make true; the reason given for treating stereochemistry as a note. The reviewer accepted the respondent's five departures from its proposals for this version. |
| 8, response and corrections | changes on `15ce4ff`, version number kept at 0.4.0, identified by `audit/evidence/round9/end_state.txt` and frozen as the local commit `b06862f` (not pushed) | Round-8 claims repeated on an untouched copy of `15ce4ff` (`audit/checks/chk9.py`, `chk9_enum.py`); 218 tests written first and run against that copy, then the software changes; text corrected (`audit/response_round8.md`). No electronic-structure calculation. |
| 9, review | commit `b06862f` (the fourth 0.4.0 candidate), whose tree the reviewer found identical to that manifest (667 hashes and the manifest itself) | An acceptance review against the finite list of `audit/response_round8.md`, Sect. 10. The case of round 8 was found corrected in every form the reviewer had reported, and every named row passed (workflow rows, the twenty-one named controls, both numerical rows; of the three document rows two were judged adequate and one in need of corrections). Decision: hold. Four new cases outside the named controls, all in the Gaussian reader (Sect. 5.7, eighth step), one of which predates the review's corrections; a regression in the reaction command (a stored species without its source records); a six-line limit on route sections; limits of the reaction-wide check; and one wrong statement in the response about an earlier test fixture. The reviewer also asked whether a narrower, clearly documented Gaussian input contract would give a more reliable boundary. |
| 9, response and corrections | changes on `b06862f`, version number kept at 0.4.0, identified by `audit/evidence/round10/end_state.txt` and frozen as the local commit `1135093` (not pushed) | The first author decided to narrow the Gaussian reader to one calculation per file. Round-9 claims repeated on an untouched copy of `b06862f` (`audit/checks/chk10.py`); 164 tests written first and run against that copy, then the software changes; 26 earlier test functions changed to the new rule and one (two cases) removed, listed in `audit/response_round9.md`, Sect. 5. No electronic-structure calculation. |
| 10, review | commit `1135093` (the fifth 0.4.0 candidate), whose tree the reviewer found identical to that manifest (701 hashes and the manifest itself) | An acceptance review against the finite list of `audit/response_round9.md`, Sect. 10. The decision to read one calculation per file was accepted. The four cases of round 9 were found corrected or refused, every workflow row and every named control passed, and the changes to earlier tests were read one by one and found reasonable but for one, which hid a regression. Decision: hold. Three new Class A cases in edited copies of the stored log of C (Sect. 5.7, ninth step), and Class B points on boundaries, the pair, row checks and wording. |
| 10, response and corrections | changes on `1135093`, version number kept at 0.4.0, identified by `audit/evidence/round11/end_state.txt` and frozen as the local commit `090e890` (not pushed) | The first author and the reviewer agreed to stabilise 0.4.0: correct the three Class A cases only and defer the rest to 0.4.1 (`audit/BACKLOG_0.4.1.md`). The three repeated on an untouched copy of `1135093` (`audit/checks/chk11.py`); 38 tests written first and run against that copy, then the software changes; the weakened earlier test restored (`audit/response_round10.md`). No electronic-structure calculation. |
| 11, final acceptance review | commit `090e890`, whose tree the reviewer found identical to that manifest (730 hashes and the manifest itself) | By the reviewer, against the list frozen in `audit/response_round10.md`, Sect. 7 (M26 added, M22 and M23 extended). Decision: accept 0.4.0, release without another correction cycle. The three cases of round 10 corrected or refused on the reviewer's files and on holdouts of its own (among them 100 coordinate-frame controls made without any file of this work); the workflow rows confirmed (955 tests under both thread settings, 924 and 31 skipped on the committed files; two regeneration passes under each setting; 593 values against the parent and 0.3.0; six real entries and 76 scans; defaults and inertia definitions unchanged); no earlier control weakened. Non-blocking: the backlog was incomplete for three Class D points, and three statements in the documents were worded too broadly. |
| 11, closing | the release commit tagged `v0.4.0`: documentation only on top of `090e890` | The acceptance recorded; the backlog completed and the three statements qualified; release notes and a closing record written (`CHANGELOG.md`, `audit/acceptance_round11.md`). No source, test, data or script changed (`audit/evidence/release_0.4.0/`). Not reviewed by the reviewer. |

A commit number does not identify the versions reviewed in rounds 3 and
4, which were uncommitted states between `41b1f09` (version 0.2.0) and
version 0.3.0; the reviewer's records hold their file hashes. Version
0.3.0 is the first commit that contains the code changes of the review.
After round 4 the first author decided not to pursue the constrained
Hessian calculations that would be needed to establish the saddle
character of the re-optimised transition-state points. That is a stated
limit of the reproduction (Sects. 3.7 and 7), not a pending task and not a
software defect, and the reviewer accepted it as such in round 5.

### 9.3 What the review found

Defects in the software:

* The regeneration script removed the electronic energy of the product from
  the reaction example, after which the reaction command reported a ΔH and
  ΔG wrong by about 676 000 kcal/mol without an error (F1). This was the
  critical operational defect.
* An optional switch to a free rotor compared a barrier in the unit of the
  potential with RT in kcal/mol, and so decided wrongly for potentials
  given in kJ/mol or cm⁻¹ (F8). It was off by default and not used in this
  work.
* The detailed-balance check printed by the reaction command was an
  identity that also absorbed the path degeneracies, and Ea was described
  as exact where it is not (F8).
* Invalid input was accepted: symmetry numbers below one, scans that do not
  close, fits the data cannot determine, a replaced frequency not in the
  frequency list, scan files and library entries made with other settings
  (F9, F10).
* After the first corrections (round 3): the molecular library could still
  return a species computed at another level of theory, with another scale
  factor or another choice of rotors; a scan could be resumed under changed
  constraints or from another starting structure; the pairing of rotors
  with close frequencies depended on their order, and the wrong oscillator
  value was subtracted; the unit of a scan given as arrays was ignored; the
  printed balance residual had lost its sign; a pressure in a species file
  was ignored; several non-finite inputs passed (F8–F10). None of these
  affected a stored example.
* After the second corrections (round 4): a library species rebuilt from
  its source records carried whatever `meta.json` said, so that metadata
  altered to 60° gave a "60°" species holding 30° scans; a species built
  with a rotor left harmonic was later served without a word; Psi4 records
  were used in an entry of the Gaussian backend; missing or contradictory
  level, charge and multiplicity passed; an attempted recovery could reach
  the point of starting a calculation; a legitimate rotor selection was
  refused because of atom numbering; the basis 6-31G(d,p) was cut at its
  comma. A scan could be continued from a point with a non-finite
  coordinate or energy. Two equally good pairings of a rotor with distinct
  frequencies gave entropies that depended on the order of the list, and a
  list changed in place left a stale pairing. The scan unit added in the
  previous step had changed the meaning of positional arguments. Frequencies
  that were not numbers vanished on reading; the entropy of a rotor was
  wrong just before its partition function underflowed; the envelope
  accepted incomplete and mismatched grids; a warning named the wrong value
  near a tie; Kp carried a pressure unit. None of these affected a stored
  example.
* After the third corrections (round 5, on version 0.3.0): three ways in
  which the library gave the status "verified" to an entry that did not
  support the thermochemistry asked for. A Gaussian scan whose 60° block
  had been replaced by a copy of the 30° block kept 13 points, its step
  and its normal ending, and changed S of species C by 0.059596
  cal mol⁻¹ K⁻¹; a scan cut off after its last point also passed. A
  frequency record without normal modes gave a rotor that replaced no
  oscillator, a warning once and none afterwards. A build record marked
  unverified whose reasons had been removed was served without the
  explicit acceptance that such an entry needs. Further: a scan step or an
  electronic energy that is not a number passed comparisons; an unknown
  backend name was read as Psi4; records of another program added after a
  build, and a scan supplied after a partial build, were not noticed at
  the next lookup; empty text passed as a file hash, in the library and in
  the regeneration gate. In the scan driver a missing list of relative
  energies was accepted, and the text called a sorted-list comparison a
  comparison of sets. The harmonic oscillator returned an infinite entropy
  for extremely small hν/kT and a zero heat capacity over a range of very
  large hν/kT, and accepted `True` as a frequency. The reviewer made the
  damaged copies itself and found no such damage in the stored examples;
  none of these affected a stored value.

Errors and overstatements in the text:

* The reduced moment of about 48 amu Å², which this work had called
  unexplained, is the I(2,2) value plotted in the paper's own Fig. 7b (F2).
* The saddle character of the re-optimised transition-state points was
  asserted without evidence; the imaginary frequencies quoted belong to
  the starting geometries (F6).
* Several statements of agreement were contradicted by this work's own
  tables (for example "within 0.08" for Table 1, where it is 0.10), and
  several attributed discrepancies to specific errors in the 2007 software
  without evidence (F3, F5, F7, F12).
* The use of the Supplementary Information, the regeneration recipe and the
  scope of the second exercise were described incompletely (F10, F11).
* In the text as revised after round 2: the account of the free-rotor unit
  error was the wrong way round, and the largest Fig. 5 difference was
  given as 0.26 kcal/mol where the reviewer's maximum is 2.75 (Sects. 5.7
  and 3.3).
* In the text as revised after round 3: Sect. 5.7 claimed more than the
  tests supported (finite restart points, complete scans, independence of
  order); this section said the full review record was in the repository;
  and several credits in Sect. 9.4 were wrong (below).
* In the text of version 0.3.0 (round 5): the 14 changed values were said
  to differ "in the last binary digit", where the largest difference is 16
  spacings and the count depends on the thread settings; the regenerated
  convergence table was said to differ in timings only; rotor
  thermodynamics were said not to depend on the energy zero, which holds
  for S and Cv only; an r.m.s. of 0.5645 was given as 0.57 after two
  roundings; Sect. 5.7 did not say that scan angles are generated from the
  request, nor that `mode` counts real frequencies only; the migration note
  mixed changes against the public 0.2.0 with changes against unpublished
  intermediate states and left out six cases; and Sect. 3.7 still said
  that no Hessian "was computed" where the record supports only that the
  reviewed outputs show none.

* In the text of the first 0.4.0 candidate (round 6): the largest
  deviation of the stored scans was given as 0.00025° where it is
  0.00025253°, and was attributed to the printing of coordinates without
  evidence for that cause; the response said that the entropy of the
  oscillator at large x had been right before the change, which its own
  table contradicted at x = 720; a reference series was called
  independent although it used the same exponential; the number of
  failures that showed no behaviour was given too low; Sect. 5.6 said
  "every number" where the electronic-structure calculations were meant;
  the migration table said that 0.2.0 took the first matching frequency,
  where it subtracted the requested value directly, and left out several
  changes; and Sect. 5.7 promised more than the code did about value
  types, the repetition of warnings and the agreement of a lookup with a
  fresh build.

Software, round 6 (on the first 0.4.0 candidate): the three cases named
in Sect. 9.2 that ended in a species marked verified, and those listed in
Sect. 5.7 under the fifth step. The reviewer made each damaged or altered
copy itself; none occurs in the stored data, and no stored value is
affected.

Software, round 7 (on the second 0.4.0 candidate, commit `16a6443`): the
three cases named in Sect. 9.2 and those listed in Sect. 5.7 under the
sixth step. Again the reviewer made each case itself, and no stored value
is affected. The second of the three is different in kind from the
earlier ones: it needs no damaged or edited record, only two neighbouring
frequencies that the two rounding rules treat differently, which ordinary
input can contain.

Software, round 8 (on the third 0.4.0 candidate, commit `15ce4ff`): the
case named in Sect. 9.2 and described in Sect. 5.7 under the seventh
step, with the smaller findings listed there. The reviewer made the
two-job file itself and edited private copies of one stored log; no
stored value is affected, and the three stored Gaussian entries are
rebuilt byte for byte before and after. Like the rounding case of round
7, this one needs no damaged record: a log file with more than one job is
ordinary Gaussian output, and the stored logs are of that kind. They were
read correctly only because their frequency jobs print a standard
orientation and repeat the charge and multiplicity of the optimisation.

* In the fifth candidate (round 10): the response to round 9 had changed
  an earlier test so that it no longer checked whether the returned
  geometry is in the frame of the normal modes, and described the change
  as a changed expected value; the reviewer showed that this hid a
  regression against the commit before. The same response listed the
  appended calculation without a route section as a limit about the
  termination line only; it also let the fragment supply a state or a
  symmetry number.
* In the text of the fourth candidate (round 9): the response to round 8
  said that the reader opens a new group of orientation tables when a
  kind of table repeats; the code did not (it grouped by energy lines),
  and the first of the round's cases follows from that. The same response
  said that the second job of the earlier test fixture had a route "in
  the user's spelling"; it had no route at all. Both are corrected by
  dated notes in that response.
* In the text of the third candidate (round 8): the response to round 7
  said that a directory must be listed in the library index wherever an
  index exists, which the code does not require (it refuses a listing
  under another molecule; the reviewer accepted the behaviour); the same
  response justified the stereochemistry note by saying that the method's
  thermochemistry does not use the configuration, which is wrong, since
  stereoisomers differ in structure, energy and spectra; and the
  documents promised that an `--energy-log` file "states the same charge
  and multiplicity", which was true only of the first statement in it.

* In the text of the second candidate (round 7): the response and
  Sect. 9.5 said the reviewer had found "at least five more" test
  failures that show no behaviour, where its finding was at least five in
  total against the two claimed; the migration table compared an `lnq`
  value for 0.2.0, whose `ModeThermo` has no such attribute; it gave the
  history of a scan in seven steps wrongly (0.2.0 accepted it, 0.3.0
  refused the step, the first candidate refused the closure, the second
  accepts it, so the fault arose after 0.2.0); it did not separate Psi4
  records of 0.2.0 (no level and no scan geometries) from those of 0.3.0
  (level, no scan geometries); `AUDIT.md` said the earlier README had not
  served as a starting document, which it had, with caveats; Sect. 5.7
  called the range ln 2 ≤ x < 300 "the only case the package itself
  uses"; and Sect. 5.7, `AUDIT.md` and `CLAUDE.md` made statements about
  value types, repeated warnings, refused methods and the agreement of a
  lookup with a fresh build as if they held without exception.

A result about the paper that needs no calculation from this work: its
Tables 2 and 3 cannot both describe the same rotor with the same inputs
(F4; Sect. 3.5). The reviewer found the contradiction. The explicit
inversion of Table 3 row by row was first made by the respondent; the
reviewer computed its own separately after reading the response
(Sect. 9.4).

### 9.4 Who found and who computed what during the exchange

Errors of the respondent found by the reviewer. In the first response: a
claim that a reduced moment of 48.0 "reproduces every printed entry",
which rested on a tolerance of 0.015 and on a script that never tested
48.0 (in exact print, 5 of 20 triples match; Sect. 3.4); "constant"
implied moments for the entropy column of Table 3 (there is no common
factor); seven of eight levels within 0.08 in Table 1 (six); and the
statement that six frequency calculations would settle the saddle
character. They would not: the local order of a constrained saddle needs
an analysis in the space left free by the constraint, and which channel it
connects is a separate question that needs path following. In the second
response: the two errors named at the end of Sect. 9.3, an incomplete list
of changed files, and statements of agreement "to the digits given" that
were too strong (below). In the third response: three misattributions of
priority, corrected in the list below (the forward difference between Ea
and the slope, the frequency of the harmonic column, and "every
counterexample"). The respondent also found, disclosed and corrected one
error of its own that the reviewer had not found: the first "before"
record of the new tests of that round contained failures caused by a
fixture of the respondent's own and was replaced before it was used. In
the fourth response: a statement that a behaviour had been "verified by
hand" before it had been, made good with a recorded control before the
response was sent. In the fifth response: the first reference values for
the harmonic oscillator at large hν/kT were themselves inaccurate (they
formed 1 − e⁻ˣ directly), as the reviewer had reported of its own first
reference; both were replaced by series expansions.

Corrections by the reviewer to its own work. It withdrew, conditionally,
the objection that the 46.7 cm⁻¹ argument for the harmonic column was
circular, after repeating the calculation (the multiplier was still chosen
after seeing the numbers). It corrected its reading of the ordering of the
three reduced moments at 120°, where the paper's own figure departs from
the paper's text. It withdrew a citation of `reproduce/build_examples.py`
as a place where published moments enter (they enter in
`table2_fig6_step_size.py` and `fig7_table3_inertia.py`). It noted that
its step-size maxima had used this work's computed moments without saying
so. In round 4 it stated the periodicity of its free-rotor control, which
its round-3 table had left out (below).

Who was first. Computing a quantity independently is not the same as
finding it first, and the two are listed apart.

* The original project, before the review: the value of about 46.7 cm⁻¹
  for the harmonic 2–3 column.
* First by the reviewer: the lost energy in the regeneration (F1); the
  missing evidence for the saddle character of the final geometries; the
  identification of the value near 48 with Fig. 7b; the inequality between
  Tables 2 and 3; all comparisons with digitised figures; the two-axis
  candidate; the truncation pattern; the difference between the forward Ea
  and the slope of ln k, which its first audit quantified with a centred
  derivative; the inversion of the harmonic entropies in its first round
  (46.730956591 cm⁻¹, before the first response); the residuals of the
  alternative barrier readings in Sect. 6; the projections of the starting
  modes in Sect. 3.7; the failure of a high-moment convention for the 2–3
  rotor, recorded in its first comparison matrix; the counterexamples
  of rounds 3, 4, 5 and 6 listed in Sect. 9.3; the dependence of the
  number of changed values on the thread settings; and the isolation of
  those thread-dependent differences to the boundary of the `eigvalsh`
  call (Sect. 5.7), which the respondent had only conjectured.
* First by the respondent: the test of the 200 K heat capacity at I = 48;
  the explicit inversion of Table 3 row by row (the reviewer made its own
  in round 2, after reading the response); the ground-reference factors
  for Table 3; the reading of the starting-geometry frequencies from the
  local outputs; the larger Ea difference in the reverse direction and the
  one printed digit it changes; and the argument that a frequency fitted
  to the entropy column alone also predicts the energy and heat-capacity
  columns, which the reviewer accepted with a condition (the multiplier
  was chosen after the numbers had been seen).

What the respondent reproduced itself, and what it took from the reviewer.
Recomputed or repeated with its own code: the software counterexamples of
rounds 1 to 7 that Sect. 5.7 lists (each is a test, or a line of `chk2`,
`chk4`, `chk5`, `chk6`, `chk7` or `chk8`, that gives the faulty result on the earlier
code; some of the tests that fail on the earlier code fail because a
function or option did not exist yet, and those show nothing about
behaviour); the numbers of Sects. 3.4 and 3.5 marked "check"; the counts
and sizes of the changed values under both thread settings (Sect. 5.7).
Read from the reviewer's evidence and not repeated: every comparison with
digitised figure points (Figs. 4, 5, 6b, 7b, 7c), including the ranking of
the Fig. 5 differences, which is read from the reviewer's table; the
r.m.s. values of Sect. 3.5; the projections of the starting modes; the
tangent overlap of Sect. 3.8; the finer sensitivity optima and the
alternative residuals of Sect. 6; its 510 inertia comparisons and its 134
reporting cells; the changed residuals of its regenerated convergence
table (Sect. 5.4); and its instrumented runs of the eigenvalue routine.

Where both sides computed the same quantity, the results agree at the
precision that matters for the conclusions. Known differences in the last
digits: the largest step-size changes for the 2–3 rotor are 0.02923658 (S)
and 0.02775558 (Cv) with the stated moment 14.1, as here, and 0.02923447
and 0.02775164 with this work's computed 14.07, as in the reviewer's
script; and the Ea-minus-slope values depend on the derivative used at the
level of a few 10⁻⁷ kcal/mol. One apparent difference turned out to be two
different controls. For the free-rotor test the reviewer used the onefold
potential V₀(1 − cos θ)/2 and the respondent the threefold
V₀(1 − cos 3θ)/2, and the reviewer's round-3 table did not state the
period. At I = 5 amu Å² and 298.15 K the hindered-rotor q for barriers of
0.1 and 0.2 kcal/mol is 12.793899 and 11.821183 onefold, 12.793413 and
11.819393 threefold; each side now reproduces both pairs (check `chk5`,
part F), and the branch decisions agree. The comparisons that rest on the
reviewer's digitisation of the paper's figures were not repeated here and
are reported in this text as the reviewer's.

### 9.5 What changed

* **Regeneration (F1).** The example builder keeps the energy; the
  regeneration script runs its steps in a working order; a reaction or rate
  calculation stops when a species that enters it has no electronic
  energy. Two complete consecutive regeneration runs leave the example
  files and ΔH, ΔG and ln k unchanged, in the respondent's replay and in
  the reviewer's own (Sect. 5.4).
* **Input checks, pairing of modes, units, labels, library and scan
  records (F8–F10).** Listed in Sect. 5.7, with the behaviour that changed.
  The step after round 4 (version 0.3.0) was retested in round 5: most
  of it was confirmed, and the library validation was not (Sect. 9.3). The
  step after round 5 (the first 0.4.0 candidate) was retested in round 6:
  most of it was confirmed, and three new cases were not caught. The step
  after round 6 (the second candidate) was retested in round 7: its named
  controls passed, and three further cases were not caught. The step after
  round 7 was retested in round 8, and so on to the step after round 10,
  which was retested and accepted in round 11 (Sect. 9.2).
* **One addition to the package.** `hr1d` offers, under a separate name, a
  two-axis estimate that approximates the two equilibrium values in the
  paper's Fig. 7b (Sect. 3.5; `hr1d inertia --two-axis`, or
  `n="2-two-axis"` in Python). The reviewer proposed and tested the
  construction, the first author decided to add it, and the respondent
  implemented it; the reviewer then verified the implementation against a
  separate formula. It is inferred from the figure, not a definition from
  the paper's text, and no historical identification follows from it.
* **Tests.** 926 added and two removed, 955 in all (924 and 31 skipped without the
  local Gaussian logs). Run against the code as it was before the
  corrections of each step, 11 of the first 14, 19 of the next 21, 39 of
  the next 40 and 60 of the following 88 fail; the 28 of that step that
  pass on the earlier code are controls of valid input and cases that
  0.3.0 already refused. The next 13 (`tests/test_psi4_scan_geometry.py`,
  the geometries of Psi4 scans) all fail before that change. Of the 99 of
  the fifth step, 70 fail on the preserved copy of the first 0.4.0
  candidate and 29 pass; the 29 are controls of valid input and of cases
  that the candidate already handled. The response classifies the 70 one
  by one (`audit/response_round6.md`, Sect. 2). For the fourth step the
  reviewer found the respondent's count of failures that show no
  behaviour too low: at least five in total, against the two the
  respondent had claimed (an earlier version of this sentence, and of the
  response, said "at least five more", which overstated the finding). For
  the fifth step the reviewer accepted the division into 57 and 13 under
  the stated rubric, and noted that three of the 13 are crashes, which are
  defects of use although they are not counted among the 57. Of the
  231 of the sixth step, 126 fail on an untouched copy of the second
  candidate and 105 pass (`audit/response_round7.md`, Sect. 2, with the
  classification); the reviewer reproduced both counts and accepted the
  classification as labels of the tests, not of severity. Of the
  218 of the seventh step, 129 fail on an untouched copy of the third
  candidate and 89 pass (`audit/response_round8.md`, Sect. 2).
  Of the 164 of the eighth step, 102 fail on an untouched copy of the
  fourth candidate and 62 pass (`audit/response_round9.md`, Sect. 2); 19
  of the 102 fail only because that candidate read files with several
  jobs, as it documented, which the narrowed reader refuses.
  Of the 38 of the ninth step, 34 fail on an untouched copy of the
  fifth candidate and 4 pass (`audit/response_round10.md`, Sect. 3).
  Some of the failures show a defect and some only
  that a function or option did not exist yet, so the counts are not
  counts of defects, and they say nothing about when a test was written. Earlier tests were changed twice. After round 4: four
  tests and the fixture they share (one encoded a refusal that the
  reviewer asked to be replaced by a stable calculation, one asserted the
  old Kp label, and two used made-up records in the earlier format;
  `audit/response_round4.md`, Sect. 4). After round 5: one assertion (a
  reuse now repeats the warnings of the build, where the test expected no
  message) and two fixtures (made-up normal modes that repeated one vector
  at several frequencies, which the new uniqueness check rightly refuses,
  were replaced by an orthonormal set; made-up file hashes of two
  characters were replaced by ones of 64; and the made-up Psi4 scan
  records of two fixtures were given the geometries that the backend now
  stores; `audit/response_round5.md`,
  Sect. 4). After round 6: no earlier test, fixture or assertion was
  changed. After round 7: the inputs of two earlier tests were corrected
  and their assertions kept and extended (a carbon dioxide whose atoms
  were in the wrong order for its coordinates, which the new identity
  check refused; and a made-up `meta.json` without a structure, which is
  now made by the preparation routine, with the old form asserted to be
  refused). After round 9, for the first time, assertions of earlier
  tests were changed because the software was made to do less: 26 test
  functions that gave the Gaussian reader files with several independent
  jobs were rewritten, most with the same assertions on the Opt+Freq
  pair, several to assert the refusal, and one enumeration against the
  withdrawn rule was removed (`audit/response_round9.md`, Sect. 5).
  After round 10 one of those 26 was given back the assertions it had at
  commit `b06862f`.
* **Text.** The Summary table, Sects. 3.1, 3.3–3.8, 4, 5.1, 5.3, 5.4, 5.6,
  6 and 7, with new Sects. 5.7 and 9. The revisions separate three things
  that earlier versions ran together: agreement within a stated tolerance,
  agreement in every printed digit, and statements about what was done in
  2007.

What did not change: the stored inputs and outputs of the electronic
calculations; the stored example files; the values computed from them,
apart from changes of at most 3 × 10⁻¹⁴ in a few of 581 values, smaller
than the effect of the thread settings (Sect. 5.7; the fifth and sixth
steps change none of them, `audit/evidence/round7/values_compare.txt` and
`audit/evidence/round8/values_compare.txt`);
the default physical model, the definitions of I(2,1), I(2,2), I(2,3) and
the numerical settings. What did change beyond wording: the handling of a
missing energy (now an error), the behaviours listed in Sect. 5.7, and the
numbers in the text that were wrong summaries of values already in
`results/tables/`. The revision also contains new calculations (the check
scripts) and an option that returns a value the package could not compute
before.

### 9.6 What the review cannot establish

Both evaluations start from the same published paper, the same SI and
largely the same stored data. Their agreement is the agreement of two
calculations on shared inputs; it is not independent evidence about the
2007 calculations and cannot establish choices that were not documented.
The open questions about the paper (Sect. 7) need the 2007 inputs,
outputs and code. The saddle character of the re-optimised
transition-state points is not established and will stay so: the first
author decided not to pursue the calculation, and it is a stated limit of
the reproduction (Sect. 7). Two
reviews by AI systems are not a human review: a human scientist has not
yet compared the figure panels, the conventions and a sample of the
residuals directly, and the reviewer recommends that one does, with the
person's name, the date, what was compared and any disagreement recorded.

The reviewer's final assessment, after eleven rounds, in its two parts. The
reproduction: a substantial partial reproduction of the 2007 paper under
the reviewer's original criteria, which it has not changed; the stored
example and the sampled energies can be reported within the limits of
Sects. 3 and 7; a claim of full reproduction would exceed the evidence;
the software versions since 0.3.0 supplied no new evidence about the
calculation choices of 2007. The software, as of the sixth 0.4.0
candidate (commit `090e890`): accepted for release. The archived workflow
passes (the tests under both thread settings, the regeneration, the value
comparisons), and so does every named control of the frozen acceptance
list; the three cases that held the fifth candidate are resolved; no
further blocking case was found in a supported workflow, which here means
one Gaussian calculation per file as `hr1d` prepares it, or Psi4 records
written by `hr1d`. The acceptance is not a claim of general reliability:
real `Freq=HPModes` logs, MP2 logs and other Gaussian versions were not
tested, and the limits in `audit/BACKLOG_0.4.1.md` stand. A
passing test suite does not establish general reliability, and has eight
times in this review been followed by new counterexamples; from the fifth
time on the suite included the agreed acceptance list. The stopping
rule was finite (`audit/response_round10.md`, Sect. 7), with the list frozen for 0.4.0:
a named list of controls, the distinction between a named test passing
and a general condition holding, and what remains outside the list stated
as limitations. The number of blocking cases per round was three, three,
one, four, three and none in the last six rounds; that is a count, not a measure of what
is left, and each of them was in code written or revised during the
review.
