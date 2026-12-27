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

An independent review of this work (OpenAI Codex, four rounds on 26
December 2026) found errors in earlier versions of this text and defects in
the software. Its assessment after the fourth round has two parts, which
are kept apart here. On the reproduction: a substantial partial
reproduction of the 2007 paper; the stored example and the sampled
energies can be used within the limits stated in Sects. 3 and 7. On the
software: the regeneration defect (F1) is closed and the reduced-moment
calculations verified on the snapshots it tested, but a major revision was
still required before the package is relied on for new data. This revision
answers the fourth round and has not been retested. The review is not
finished, and no human scientist has yet checked the figure comparisons. Open scientific questions are listed in Sect. 7 and are
not closed by these corrections. Sect. 9 describes the review; the record is
in `AUDIT.md`.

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
* `smiles.py` and `psi4_backend.py`: optional conveniences, input from
  SMILES strings and local calculations with Psi4. They add the commands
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
factors). Seventy-five were added during the review (14 after its second
round, 21 after its third, 40 after its fourth); most are negative
controls, which check that invalid input is refused, each with a positive
control (Sect. 5.7). The tests cover the cases they name. Twice during the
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
package's isotopic masses) but not the 2–3 curve (0.51 and 0.57). The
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
row by row (check; the reviewer's independent inversion gives the same
digits): every printed q corresponds to the listed moment times 1.477 to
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

| Angle | Frozen TS (kcal/mol) | Saddle re-optimised (kcal/mol) | Difference |
|---|---|---|---|
| 30° | 1.204 | 1.187 | 0.016 |
| 60° (top) | 2.472 | 2.466 | 0.006 |
| 90° | 1.111 | 1.109 | 0.002 |

The Hessian computed at the start of each re-optimisation, that is at the
frozen-TS geometry of that angle, has the reaction-coordinate imaginary mode
(1778i–1801i cm⁻¹), and at 60° a second one (206i), the methyl torsion at
its maximum. Each output file contains one harmonic analysis, before the
first convergence check. No Hessian was computed at the re-optimised
geometries, so their saddle character is not shown; the searches changed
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

| Angle | Frozen TS (kcal/mol) | Saddle re-optimised (kcal/mol) | Difference |
|---|---|---|---|
| 90° | 0.626 | 0.627 | 0.000 |
| 180° (top) | 1.956 | 1.969 | 0.013 |
| 270° | 1.101 | 1.113 | 0.011 |

(Differences are taken before rounding: 0.0004, 0.0127, 0.0114.)

As for TS A, the Hessian at the start of each re-optimisation has the
reaction-coordinate imaginary mode (411i–420i cm⁻¹), and at 180° a second
one (32i), the torsion at its maximum; no Hessian analysis of the
re-optimised geometries is present in the outputs. The reviewer's squared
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
and residuals at the 10⁻¹¹ level. The replay script now fails (non-zero
exit) on any changed, added or missing example file, any failed pass, a
change of ΔH or ΔG beyond 10⁻⁶ kcal/mol or of a ln k beyond 10⁻¹⁰, and
since the last step on malformed states (values together with an error, a
file without a digest, Boolean values).

### 5.5 Your own molecule

`examples/03_your_own_molecule.md` walks through producing a scan with the
Psi4 driver in `qm/` or with any other program, and feeding it to `hr1d`.

### 5.6 Using your own Gaussian calculations

**Why this is here.** The original codes were used in one way: you ran
Gaussian yourself (an optimisation with frequencies, then a relaxed scan of
each rotor), gave the output files to the code, and received hindered-rotor
corrected thermochemistry and rate constants. The reproduction in Sects. 3
and 4 did not need that route, because it generated its own data with Psi4.
The route was added afterwards, at the first author's request, so that other
people can use `hr1d` in the manner the original code was made for: with
their own Gaussian log files, at whatever level of theory they chose.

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
log. It computes the reduced moment I(2,3) of each rotor and decides which
harmonic mode each rotor replaces, as in Sects. 3.5 and 3.8. It prints a
warning when something needs the user's attention: an imaginary frequency, a
scan that does not return to its starting energy, a scan that finds a lower
conformer, or a torsion that is mixed with other motions.

**Two conveniences on top of that route.** Neither was part of the original
codes.

* *Starting from SMILES.* `hr1d smiles prepare "C[CH]Cl"` writes the Gaussian
  input files for step 1 (a starting structure, the rotors and their
  symmetry numbers, and a batch script), and `hr1d smiles collect` does
  step 2 once the jobs have finished. `hr1d rxn "A + B -> C"` does both for
  every species of a reaction and prints ΔH, ΔS, ΔG, Kp and Kc; with `--ts`
  it adds the rate constants.
* *Without Gaussian.* `--backend psi4` runs step 1 on the local machine with
  Psi4, for users who have no Gaussian licence.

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

Added during the independent review (findings F8–F10), in three steps. Each
step answered a round of the review, and after each of the first two the
reviewer built counterexamples that the step had not covered (after the
second: a rebuilt library species that carried a false description of its
source, a scan resumed from a damaged file, two equally good pairings of
rotors and modes that gave different entropies). The third step, described
here, has not been retested by the reviewer. The controls are in
`tests/test_core.py` (section "input checks"), `tests/test_review_round4.py`
and `tests/test_review_round5.py`; each negative control has a positive one
beside it. **The lists below say what has been tested. They are not a claim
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
replaces by its frequency (to within 0.05 cm⁻¹, inclusive) or, new in this
step, by its position in the frequency list (`mode`, counted from 1). All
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
(compared as sets; the atom order inside one constraint is kept), the
optimiser options, the SHA-256 of a supplied Hessian file (or its recorded
absence), the saddle-search flag and the starting structure (coordinates to
10⁻⁶ Å, energy to 10⁻⁸ hartree). Every stored point is then checked: its
angle, a finite energy, finite coordinates for every atom, and relative
energies that follow from the point energies to 10⁻⁶ kcal/mol. The number
of steps must be a positive whole number; a step that does not divide 360°
needs an explicit count. Files written before the optimiser options and the
Hessian were recorded do not say what they were. All 76 stored scans of
this work are such files; they are complete, and a complete file is
returned as it is with no calculation. Adding points to such a file needs
an explicit acknowledgement, and the file is then marked. Thread count and
memory are not part of what identifies a scan.

Library entries (`hr1d smiles`, `hr1d rxn`). A species in a library is
built from source records: Gaussian log files or Psi4 records. The rule
after this step is that the source records themselves are compared with
the entry and the request before a species is built, and that a species
carries a status:

* *verified*: every source record is present and states the same backend,
  level of theory, charge, multiplicity and atom order as `meta.json`, and
  every scan is of the rotor's own dihedral (in either direction of
  writing), in the entry's step, over one full turn. Psi4 scans written
  from this version on also name the frequency record they started from,
  by its hash;
* *partial*: one or more rotors have no usable scan and were left harmonic,
  which happens only on request (`--allow-missing`). Such a species is used
  later only if the request is repeated, and a message names the rotors
  each time;
* *unverified*: nothing contradicts the entry, but a record does not state
  its own level or what it belongs to. That is the case for Psi4 records
  written by earlier versions and for a Gaussian route line that cannot be
  read. Such an entry is refused by default and built only on request
  (`--accept-unverified`); it stays marked, the message is repeated at
  every use, and it is never promoted to verified.

A contradiction between a record and the entry is a refusal that no option
overrides: another level, charge or multiplicity; a scan of another
dihedral or in another step (the reviewer's first counterexample: the
metadata and the request altered to 60° over records scanned at 30°);
Psi4 records in an entry of the Gaussian backend or the reverse; a Psi4
scan that does not start from the energy of its frequency record. The
status, the entry's identity, the scale request and SHA-256 hashes of the
source records and of the species file are written to
`species.provenance.json`. A stored species is reused only against a
complete record of this form; a record that is missing, malformed, empty
or written by an earlier version leads to a rebuild from the source
records, or to a refusal if they are not there. A species passed on
without its source records is accepted on a complete record, with a
message. What the hashes show is that files have not changed since the
species was built. They cannot show that the calculation behind a record
was the right one; that is what the comparison of the records with the
entry is for, and it covers only what the records state.

Recovery never starts an electronic-structure calculation: the Psi4
backend runs only for an entry that holds no results at all. An entry with
results but no `meta.json` is neither used nor prepared again. A
`species.json` that this program did not write (edited by hand, or of
unknown origin) is kept under another name before it is replaced. A rotor
selection (`--skip-rotors`) is compared with the entry's rotors as
chemical bonds, by mapping the stored structure onto the SMILES; before,
the comparison was by atom number, and it refused entries whose atoms are
numbered differently, as those of this work are. The basis in a Gaussian
route is read with its parentheses, so 6-31G(d,p) is one name; aliases
(6-31G* for 6-31G(d)) are not recognised and count as different. On the
three Gaussian 16 entries of this work the rebuild reproduces the stored
`species.json` byte for byte, they are marked verified, and the 60°
alteration is refused (`tests/test_review_round5.py`, with the local logs).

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
  removed is the one in the list. Originally the first match was taken and
  the requested value was subtracted (0.095 cal/mol K in S for a 1 cm⁻¹
  mode named 1.049, the reviewer's stress case). In every stored species
  file the requested and the listed values are equal and the pairing is
  unique.
* A `pressure` entry in a species file (Pa) is read; before, it was
  ignored and 1 bar was used.
* A rotor whose reduced moment or potential is changed in Python after its
  levels were computed has them recomputed.
* Rotor thermodynamics are computed from the levels relative to the lowest
  one (the logarithm of the partition function, and central moments for
  the heat capacity), so they do not depend on where the energy zero lies.
  Before, levels far above the zero were refused once the partition
  function underflowed, and just before that point the entropy was wrong
  without a message: for levels 0, 100, …, 11 900 cm⁻¹ at 298.15 K shifted
  by 745 kT it was 4.842 instead of 3.454 cal/mol K, the reviewer's
  example (check `chk5`, part A). For the stored example this changes 14 of
  581 computed values, in the last binary digit (at most 7 × 10⁻¹⁵,
  `audit/evidence/round5/values_compare.txt`); no printed digit and no
  stored file changes. The harmonic-oscillator arithmetic is unchanged
  where it worked and extended where an intermediate overflowed.

With that exception in the last digit, every stored example value is
unchanged (Sect. 5.4), and none of the other inputs listed occurs in this
work.

Changed labels: Kp is printed as dimensionless together with its standard
pressure (for example "dimensionless (p0 = 1 bar)"); it had been given a
unit of pressure. The signed balance line names the temperature of its
largest value.

Compatibility. `Rotor` takes its arguments in the order it had before the
review (the scan unit, added in the previous step, had been inserted in the
middle and broke positional calls; it now comes after the older arguments,
followed by `mode`). Stricter rules that can stop input which used to run:
a species file with a zero or non-numeric frequency; a rotor frequency
that fits two modes equally; a library made with the Psi4 backend of an
earlier version (needs `--accept-unverified`, or a rerun); a library
species built with `--allow-missing` (needs the option again); a scan file
of an earlier version that is to be continued (needs the acknowledgement).

Unchanged: the physical model and its defaults, the definitions of I(2,1),
I(2,2) and I(2,3), and the numerical settings (I(2,3), 1001 grid points,
1 bar, the free-rotor switch off). The two-axis estimate of Sect. 5.2 is an
addition under its own name.

Not done: basis-set and method aliases; a check of a Gaussian scan against
the frequency job it followed (Gaussian logs do not carry one); any
protection against deliberate forgery of a record together with its
provenance file.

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
  full re-optimised scans, and the outputs hold no Hessian analysis of the
  re-optimised geometries (Sect. 3.7). Ordinary frequency calculations there would not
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
changed. The review is not finished: the corrections made in answer to its
fourth round have not been retested, and nothing in this revision should be
read as verified by the reviewer unless it says so. This work's side of the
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
  of rounding) were exploratory, and rounds 2 to 4 were informed
  follow-ups. From its second round on it also read the author's checkout,
  including local files that are not in the repository, without writing to
  it; in its fourth round it ran its tests and replays in copies.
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
  corrections in the checkout, with the tests to be written first.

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
| 5, retest | pending | By the reviewer, on the committed version. |

A commit number does not identify the versions reviewed in rounds 3 and
4, which were uncommitted states between `41b1f09` (version 0.2.0) and
version 0.3.0; the reviewer's records hold their file hashes. Version
0.3.0 is the first commit that contains the code changes of the review.
After round 4 the first author also decided to leave the saddle character
of the re-optimised transition-state points open (Sects. 3.7 and 7) and
not to pursue that computation.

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

A result about the paper that needs no calculation from this work: its
Tables 2 and 3 cannot both describe the same rotor with the same inputs
(F4; Sect. 3.5). The reviewer found the contradiction; the explicit
inversion of Table 3 row by row was made by both sides independently.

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
counterexample"); and the first "before" record of the new tests, which
contained failures caused by a fixture of the respondent's own and was
replaced before it was used.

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
  rotor, recorded in its first comparison matrix; and the counterexamples
  of rounds 3 and 4 listed in Sect. 9.3.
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
Reproduced with its own code or tests: the software counterexamples of
rounds 1 to 4 that Sect. 5.7 lists (each is a failing test on the earlier
code, or a line of `chk2`, `chk4` or `chk5`); the numbers of Sects. 3.4 and
3.5 marked "check"; the ranking of the Fig. 5 differences only as read
from the reviewer's table. Taken on the reviewer's evidence and not
repeated: every comparison with digitised figure points (Figs. 4, 5, 6b,
7b, 7c), the projections of the starting modes, the tangent overlap of
Sect. 3.8, the finer sensitivity optima and the alternative residuals of
Sect. 6, its 510 inertia comparisons and its 134 reporting cells.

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
  The last step (after round 4) has not been retested by the reviewer.
* **One addition to the package.** `hr1d` offers, under a separate name, a
  two-axis estimate that approximates the two equilibrium values in the
  paper's Fig. 7b (Sect. 3.5; `hr1d inertia --two-axis`, or
  `n="2-two-axis"` in Python). The reviewer proposed and tested the
  construction, the first author decided to add it, and the respondent
  implemented it; the reviewer then verified the implementation against a
  separate formula. It is inferred from the figure, not a definition from
  the paper's text, and no historical identification follows from it.
* **Tests.** 75 added, 106 in all (104 and two skipped without the local
  Gaussian logs). Run against the code as it was before the corrections of
  each step, 11 of the first 14, 19 of the next 21 and 39 of the last 40
  fail. Some of those failures show a defect and some only that a function
  or option did not exist yet, so the counts are not counts of defects.
  Four earlier tests and the fixture they share were changed in the last
  step: one encoded a refusal that the reviewer asked to be replaced by a
  stable calculation, one asserted the old Kp label, and two used made-up
  records in the earlier format (`audit/response_round4.md`, Sect. 4).
* **Text.** The Summary table, Sects. 3.1, 3.3–3.8, 4, 5.1, 5.3, 5.4, 5.6,
  6 and 7, with new Sects. 5.7 and 9. The revisions separate three things
  that earlier versions ran together: agreement within a stated tolerance,
  agreement in every printed digit, and statements about what was done in
  2007.

What did not change: the stored inputs and outputs of the electronic
calculations; the stored example files; the values computed from them,
apart from 14 of 581 that moved in the last binary digit (Sect. 5.7);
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
transition-state points needs new computation that has not been done. Two
reviews by AI systems are not a human review: a human scientist has not
yet compared the figure panels, the conventions and a sample of the
residuals directly, and the reviewer recommends that one does, with the
person's name, the date, what was compared and any disagreement recorded.

The reviewer's assessment after four rounds, in its two parts. The
reproduction: a substantial partial reproduction of the 2007 paper under
the reviewer's original criteria, which it has not changed; the stored
example and the sampled energies can be reported within the limits of
Sects. 3 and 7; a claim of full reproduction would exceed the evidence.
The software: the tested example, the regeneration and the reduced-moment
calculations are verified for the snapshots it examined; a claim of general
reliability is not supported, and it asked for a major revision of the
library, scan-restart and mode-pairing code before the package is used for
new data. The corrections in this revision answer that request and are
untested by the reviewer. A passing test suite does not establish general
reliability, and has twice in this review been followed by new
counterexamples.
