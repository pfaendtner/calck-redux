# An independent, laptop-scale reproduction of "The 1-D hindered rotor approximation"

*Prepared by Claude (Anthropic, model `claude-fable-5-2`) working as a coding
agent on the first author's laptop, 29 November 2026. Reviewed by J. Pfaendtner.*

**Paper reproduced:** J. Pfaendtner, X. Yu, L. J. Broadbelt, *Theor. Chem. Acc.*
**118**, 881–898 (2007), doi:10.1007/s00214-007-0376-5.

## 1. Summary

The paper's method was re-implemented from its text as a small Python package
(`hr1d`), and its electronic-structure data were regenerated with Psi4 on one
laptop. No original code, output file or geometry was used. The paper's
Supplementary Information was obtained on 30 November 2026, after the scans
and the tables for structure C existed; it is used only for the after-the-fact
checks in Sects. 3.4, 3.5, 4 and 5.6, and those uses are marked.

An independent audit of this work (OpenAI Codex, 26 December 2026) found
errors in an earlier version of this text. They are corrected here; the
record is in `AUDIT.md`.

| Paper item | Status | Agreement |
|---|---|---|
| Structure C, lowest frequencies (Sect. 5) | reproduced | 50.0, 87.9, 191.4 cm⁻¹ against 48.6, 88.2, 190.4 |
| Reduced moments I(2,3) at the minimum | reproduced | 31.0 and 14.1 amu Å² against 31.1 and 14.1 |
| Grid convergence, 1001 points (Sect. 2.1.3) | reproduced | converged to about 1e-11 cal/mol K; 501 points already suffice |
| Table 1, Fig. 5: nine method/basis combinations | reproduced for 8 of 9 | S within 0.10 cal/mol K and q within 4 % for eight levels; HF/3-21G is ill-defined (two branches of the scan) |
| Table 2, 2–3 rotor, hindered rotor | reproduced | every S, E, Cv entry of the 30° block within 0.01 (hindered-rotor headings read as S, E, Cv) |
| Table 2, 4–3 rotor, hindered rotor | partly | with the stated I = 31.1: E within 0.01, Cv within 0.05, S lower than printed by 0.40–0.43 cal/mol K but equal to the paper's own Table 1. With I = 48.0, the I(2,2) value plotted for this rotor in the paper's Fig. 7b, the paper's coefficients reproduce every printed S, E and Cv (Sect. 3.4) |
| Table 2, harmonic-oscillator columns | reproduced, with three corrections to the printed table | see Sect. 4 |
| Table 2, Fig. 6: scan step size | reproduced for 5°, 15°, 30°, 40° | step size changes S by at most 0.03 cal/mol K; the 1° reference scan was not run, but the paper's 1° potential (from its SI) matches the 5° scan within 0.06 kcal/mol |
| Fig. 7: reduced moments along the scans | partly | I(2,3) ranges 22.4–38.8 and 3.9–21.3 against 22–39 and 4–21, but the 2–3 curve is shifted in angle; I(2,1) agrees at the minimum; the paper's I(2,2) curves (panel b) are not reproduced by the definition in its text (Sect. 3.5) |
| Table 3: sensitivity to the reduced moment | trends reproduced | relative changes match; absolute q differs by a constant factor 1.215, also with the paper's own Fourier coefficients; the printed Table 3 is not consistent with the printed Table 2 (Sect. 3.5) |
| Fig. 8: entropy against I and V | reproduced | S difference 2.07 cal/mol K, identical to the text |
| Fig. 4: frozen against re-optimised transition state | energies reproduced at selected angles | TS A and TS B: the two procedures agree within 0.02 kcal/mol at the three angles tested for each; saddle character at the re-optimised points was not verified (Sect. 3.7) |
| Rate coefficients (Sect. 2.3) | implemented and tested, no paper numbers to compare | thermodynamic consistency enforced (Sect. 5.4) |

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
  that differs from the paper's Fig. 7b. (The Pitzer I(3,1) used in Sect. 6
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

31 unit tests (in a clone 30 run and one is skipped, because it needs
Gaussian log files that are not in the repository). Some check the code against results that do not
depend on it: exact Mathieu eigenvalues, the free-rotor, harmonic and
classical limits, and the Sackur–Tetrode entropy. The others are checks of
internal consistency, which a wrong input would also pass: the two solvers
against each other (they share the potential and the constants), fit round
trips, synthetic Gaussian logs, detailed balance, and the van 't Hoff,
Gibbs–Helmholtz and Arrhenius relations (tested without frequency scale
factors).

Electronic structure: Psi4 1.11 with geomeTRIC, density-fitted integrals,
unrestricted wavefunctions for radicals. CBSB7 was assembled as 6-311G(d,p)
on H, C, O and 6-311G(2d) on Cl. Differences from the paper's Gaussian 03
protocol are listed in PROVENANCE.md, Sect. 3.

## 3. Results

Units follow the paper: kcal/mol, cal/mol K, amu Å², cm⁻¹.

### 3.1 Structure C

Twelve starting geometries of CH3–CHCl–CH2–C•HCl gave eight distinct
optimised structures within 2.1 kcal/mol at UB3LYP/CBSB7. Frequencies were
computed for the lowest only, so only that one is confirmed as a minimum.
It has I(2,3) = 31.0 (4–3 bond) and 14.1 (2–3 bond), as the paper's
conformer does (31.1 and 14.1), and it is taken to be the same conformer on
that basis and on the three lowest frequencies; the paper gives no geometry
to compare. A second structure lies 0.017 kcal/mol higher. Lowest harmonic
frequencies: 50.0, 87.9, 191.4 cm⁻¹ (paper: 48.6, 88.2, 190.4).

Rotational barriers from 30° relaxed scans: 5.83 kcal/mol (4–3, three unequal
wells), 3.85 (2–3) and 3.47 (methyl, 4–5).

### 3.2 Numerical convergence (Sect. 2.1.3)

With 1001 grid points the entropy and energy agree with the plane-wave
solution to about 1e-11 (largest 1.2e-11 cal/mol K) for all three rotors at
the six temperatures tested between 100 and 1500 K, and a solve takes about
0.05 s. 501 points are already converged. Table: `results/tables/grid_convergence.md`.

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

The paper's conclusion holds: the choice of method moves the entropy more
than the choice of basis set (about 0.9 cal/mol K between HF and B3LYP at
200 K, 0.1–0.2 between basis sets), and the differences shrink to 0.3 at
1000 K. Eight levels agree with the paper within 0.10 cal/mol K; the
largest differences are at MP2/3-21G (0.08 at 200 K, 0.10 at 1000 K) and
B3LYP/3-21G (0.06 and 0.08).

HF/3-21G is the exception. The forward scan ends 1.96 kcal/mol above its
starting point: a second coordinate has dropped into a different well, and
a scan in the opposite direction shows the same hysteresis. The relaxed
potential is therefore not single-valued at this level. The lower envelope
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
temperature. The paper's Table 1 gives 4.32 and 8.63 for the same rotor at
the same level, which agrees with this work.

The paper's Supplementary Information, obtained after the scans and tables
for structure C existed, prints the Fourier coefficients behind Table 2.
They show where the offset comes from (`reproduce/si_fourier_check.py`;
the numbers marked "audit check" are from `audit/checks/chk1.py`):

* The paper's fitted potentials and this work's are close: they differ by at
  most 0.04 (4–3) and 0.064 kcal/mol (2–3) on a 0.25° grid, at every step
  size, including the paper's 1° fit against this work's 5° fit. This
  compares fitted curves; it does not show that the underlying scans are
  equal point by point.
* Feeding the paper's own 30° coefficients and its stated I = 31.1 to this
  work's solver gives the same entropies as this work's scan (4.31 … 8.63),
  still 0.43 below the printed 4–3 column, and Cv(200 K) = 2.78 against the
  printed 2.80. The 2–3 column is reproduced to 0.01 the same way.
* With I = 48.0 instead of 31.1, the paper's coefficients reproduce the
  printed 4–3 block: over all four step sizes (20 printed triples) the
  largest differences are 0.006 in S, 0.010 in E and 0.005 in Cv, and
  Cv(200 K) becomes 2.80 (audit check). A least-squares fit of the moment
  to the five 30° entropies gives 48.1.
* The paper's own Fig. 7b plots I(2,2) for the 4–3 rotor at about 48 at the
  minimum (read from the figure; the independent audit digitised it as
  48.01). The earlier version of this text missed this: it compared 48 only
  with this work's I(2,2) = 75.2, which follows the definition in the
  paper's text and does not reproduce Fig. 7b (Sect. 3.5).
* For the 2–3 rotor the opposite holds: the stated I(2,3) = 14.1 reproduces
  all 20 printed triples, and the Fig. 7b value of about 20 reproduces none
  (audit check).

So the printed 4–3 block of Table 2 equals a calculation with the paper's
potential and a reduced moment of 48.0, which is the paper's I(2,2) for
that rotor, not the stated I(2,3) = 31.1; the 2–3 block was computed with
I(2,3). This identifies the number. It does not show why the 2007
calculation would have used a different moment for the two rotors, and
nothing available here (no original input, output or code) can.

Step size: scans at 5°, 15°, 30° and 40° were run. Taking the 5° scan as the
reference, the entropies from the coarser scans differ from it by at most
0.014 (4–3) and 0.029 cal/mol K (2–3) over 200–1000 K. The 5° scan finds a
higher maximum for the 4–3 rotor (6.14 kcal/mol against 5.83 at 30°) without
a visible effect on the thermodynamic functions. The potentials themselves
differ more: against the 5° scan points, the fitted curve of the 2–3 rotor
is low at 135° by 0.13 (15° scan), 0.21 (30°) and 0.28 kcal/mol (40°)
(audit check). For S, E and Cv of these two rotors this supports the
paper's recommendation that 30° is sufficient; it is not a test of other
rotors or of the potential itself. The paper's 1° reference scan (360
constrained optimisations per rotor) was not run; the comparison with the
paper's 1° fit above uses the paper's data, not a scan made here.

### 3.5 Reduced moment of inertia (Fig. 7, Table 3)

I(2,3) evaluated at every scan geometry spans 22.4–38.8 amu Å² for the 4–3
rotor and 3.9–21.3 for the 2–3 rotor (paper: 22–39 and 4–21). The ranges
agree; the curves do not agree everywhere. For the 2–3 rotor this work's
I(2,3) is highest at 90° and lowest at 270°, whereas in the paper's Fig. 7c
the highest point is near 120° and the lowest points are near 300–330°
(read from the figure). Whether a different scan direction or starting
dihedral accounts for the shift was not tested.

The other two panels of Fig. 7 (`results/tables/fig7_inertia_vs_angle.csv`):
I(2,1) at the minimum is 94.0 (4–3) and 64.4 (2–3), against about 95 and 65
in panel a. I(2,2) is not reproduced. The paper's text defines it with one
axis, parallel to the bond, through the centre of mass of the smaller top,
and `hr1d` implements that: 75.2 (4–3, varying from 48.5 to 79.4 along the
scan) and 23.0 (2–3). Panel b shows about 48 (nearly constant, 42–48) and
about 20. Taking instead the moment of each top about its own parallel axis
through its own centre of mass gives 47.75 and 19.93 with the isotopic
masses used in `hr1d`, and 48.01 and 20.02 with average atomic masses
(audit check; the two-axis definition was proposed by the independent
audit). That matches panel b at the minimum, but which definition and which
masses the 2007 code used is not recorded.

For the 2–3
rotor at 298 K, replacing I = 14.1 by 4 or 21 changes q by −47 % and +22 %
and S by −21 % and +7 % (paper: −47 %, +22 %, −20 %, +6 %). The absolute
values of Table 3 are not reproduced: the paper's q is larger by a constant
factor 1.215 ± 0.003 and its S by 0.21–0.22. The same offsets appear when
the paper's own Fourier coefficients from the Supplementary Information are
used (factor 1.216–1.219 in q, 0.20–0.22 in S), so the potential is not the
cause. No single change of reduced moment, temperature or barrier height
that was tried reproduces both printed columns: a factor 1.217 in q alone
would raise S by 0.39, not 0.21. (The trials are not archived as a script.)
In the same terms, every printed q corresponds to this model at 1.48 times
the listed moment and every printed S to 1.23–1.25 times it (audit check).
A partition function referenced to the ground level instead of the bottom
of the well is excluded: it would change q by a factor that depends on the
moment (1.19 at I = 14.1, 1.39 at I = 4) and would not change S.

The printed Table 3 is also inconsistent with the printed Table 2, without
reference to any calculation made here (this argument is due to the
independent audit). At I = 14.1 and 298.15 K, Table 3 gives q = 6.39 and
S = 6.19, so E = T(S − R ln q) = 0.747 kcal/mol (0.745–0.749 allowing for
rounding). Table 2 gives S = 6.59 and E = 1.01 for the same rotor at 400 K;
since dE = T dS and Cv ≥ 0, E(298.15 K) ≥ 1.01 − 0.4 × (6.59 − 6.19) = 0.85
(0.841 allowing for rounding). The two tables therefore cannot describe the
same rotor with the same moment, potential, symmetry number and energy
zero. Which input differs is not known.

### 3.6 Entropy against inertia and barrier (Fig. 8)

The cosine-potential model reproduces the figure and the number quoted in
Sect. 5.4: S(I = 5.65) − S(I = 0.65) = 2.07 cal/mol K at V/RT = 1.6. This
work's figure covers I = 0.1–10 amu Å²; the paper's axis runs to about 50,
and its East and Radom symbols are not redrawn here.

### 3.7 Transition states (Fig. 4)

TS A, the 1,3-hydrogen shift in the 2-propylperoxy radical, was located at
UB3LYP/CBSB7 with one imaginary frequency (1788i cm⁻¹). The methyl rotor was
scanned with the four ring atoms held rigid ("frozen TS"): the profile is
three-fold with a barrier of 2.47 kcal/mol and closes to 0.00 at 360°.

The comparison, in which the saddle point is re-optimised at each angle,
could not be run as a full scan: geomeTRIC does not support a saddle-point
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
its maximum. No Hessian was computed at the re-optimised geometries, so
their saddle character is inferred, not shown: each optimisation converged
in two or three steps and changed the energy by less than 0.02 kcal/mol.
These values are in the local Psi4 output files, which are not in the
repository. The re-optimised points cost 3.1 times the CPU time of the
frozen ones at these three angles; failed attempts are not counted. At the
three of twelve angles tested, the two procedures give the same energy
within 0.02 kcal/mol, as the paper states.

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
one (32i), the torsion at its maximum; no Hessian was computed at the
re-optimised geometries. The re-optimised points cost 7.6 times the CPU
time of the frozen ones at these angles. For both transition states, at
three of twelve angles each, the frozen-TS energy equals the re-optimised
one within 0.02 kcal/mol, as the paper states. Reaction-path following from
either saddle point was not done.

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
paper's pairing (2–3 with about 49 cm⁻¹, 4–3 with about 88 cm⁻¹). This is a
concrete instance of the coupling the paper warns about in Sect. 3.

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
   single oscillator can. All ten round to the correct value multiplied by
   exp(2hν/kT) when ν is 88.2 cm⁻¹ for the 4–3 column (footnote c) and
   46.7 cm⁻¹ for the 2–3 column (item 4); at the printed 48.6 cm⁻¹ none of
   the five 2–3 values does. The 46.7 was obtained from the entropy column,
   not from these values. A wrong sign of one exponential would give this
   factor; other errors could too.
3. **Table 2, 4–3 frequency.** The header says 84.4 cm⁻¹; the printed
   harmonic numbers correspond to 88.2 cm⁻¹ (footnote c).
4. **Table 2, 2–3 harmonic entropy.** The printed values correspond to about
   46.7 cm⁻¹, not the 48.6 in the header (0.08 cal/mol K).
5. **Table 2 against Table 1, 4–3 rotor entropy.** They differ by 0.41–0.43
   cal/mol K for the same rotor and level; this work agrees with Table 1.
   The printed Table 2 block is reproduced in S, E and Cv with a reduced
   moment of 48.0 amu Å², the I(2,2) value plotted for this rotor in the
   paper's Fig. 7b, not the stated I(2,3) = 31.1 (Sect. 3.4).
6. **Table 3 absolute values.** A constant factor 1.215 in q, and values
   that are not consistent with Table 2 for the same rotor (Sect. 3.5).
   Also, the paper's Fig. 7b does not follow the definition of I(2,2) in
   its Sect. 2.1.2 (Sect. 3.5).
7. **Eq. 7.** The curvature condition is printed as Σ k·a_k > 0; the second
   derivative of Eq. 3 gives Σ k²·a_k.
8. **Table 1, HF/3-21G q(200 K)** is printed as 3.02, where the other two
   HF rows have 1.60 and 1.62. This level also shows scan hysteresis here
   (Sect. 3.3).

Items 5 and 6 were re-examined with the Fourier coefficients in the
Supplementary Information. The fitted potentials agree, so both items are
properties of the printed thermodynamic values, not of the scans. Item 5 is
traced to the value of the reduced moment (48.0, the paper's I(2,2)), but
not to the reason it was used; item 6 remains unexplained.

## 5. Using the product

### 5.1 One rotor from a scan

```bash
hr1d rotor examples/data/C_rotor_23.csv -I 14.07 -T 298.15 600 1000 --frequency 49.96
```

prints the Fourier-fit diagnostics, q, S, E and Cv of the hindered rotor, and
the difference from the harmonic oscillator it replaces.

### 5.2 Reduced moments of inertia

```bash
hr1d inertia examples/data/C.xyz --axis 3 2
```

### 5.3 Whole-species thermochemistry

```bash
hr1d species examples/data/species_C.json -T 298.15 600 1000
```

prints S, Cp, H and G with all modes harmonic and with the listed modes
replaced by hindered rotors. The JSON file holds the geometry, frequencies,
scale factors, and one entry per rotor (scan file, bond, symmetry number,
frequency replaced).

### 5.4 Reactions

```bash
hr1d reaction examples/data/reaction_B.json -T 298.15 600 1000 --species
```

gives ΔH, ΔS, ΔG, Kp, Kc, and k, A, Ea, ΔH‡, ΔS‡, ΔG‡ in both directions.
Every quantity is derived from a single G(T) = E_elec + H − TS per species,
so ΔG = ΔH − TΔS, K = exp(−ΔG/RT) and k_forward/k_reverse = Kc hold to
machine precision, and the command prints the residuals. The free-energy
form was chosen because property-specific frequency scale factors (different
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
inputs are right. Two limits found by the independent audit: with the
property-specific scale factors the reported Ea = ΔH‡ + nRT differs from
the numerical slope of ln k by up to 0.003 kcal/mol (it is exact without
them), and the detailed-balance check assumes the forward and reverse path
degeneracies given by the user are mutually consistent.

**Known defect (found by the audit, not yet fixed in the code).**
`bash reproduce/run_all.sh` rewrites `examples/data/species_C.json` without
its electronic energy. `hr1d reaction` then runs without an error and
reports a ΔH and ΔG wrong by about 676 000 kcal/mol. Until this is fixed,
run `python reproduce/build_reaction_example.py` after `run_all.sh`; it
restores the energy. The committed files and the table above are not
affected.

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

* A user who follows the workflow above with Gaussian gets the same answers
  as the reproduction: the largest difference in a rotor entropy is 0.012
  cal/mol K, and the reaction enthalpy agrees within 0.01 kcal/mol.
* For this molecule and level, the use of Psi4 with density fitting in the
  reproduction, in place of Gaussian, changes no conclusion. The check does
  not separate the effects of program, density fitting, grid and geometry,
  and it covers no other level of theory and no transition state.
* The Gaussian 16 fitted potential for the 4–3 rotor matches the paper's
  printed Fourier coefficients within 0.024 kcal/mol, while the entropy
  with I(2,3) still differs from Table 2 by 0.42 cal/mol K. The offset in
  Sect. 4, item 5, therefore does not come from the potential or from the
  program used here; it comes from the reduced moment (Sect. 3.4).

## 6. A second test: two more papers, chosen blind

At the author's suggestion each of us picked a pre-2010-style paper on
small-molecule gas-phase thermochemistry, with Claude's pick sealed by a
SHA-256 hash until results existed. The protocol, the
hashes and every decision are recorded in `experiments/paper-pair/`.

**Author's pick: Červinka, Fulem, Štejfa, Růžička, *J. Chem. Eng. Data* 2017**
(doi:10.1021/acs.jced.6b00757), on uncertainties in 1-DHR thermochemistry.
A subset was fixed before any calculation: the sensitivity analysis and 20
of its 62 rotors at four levels of theory.

* Sensitivity analysis: the stated numbers are reproduced (heat capacity
  maximum at a barrier of 11.5–12.0 kJ/mol at 300 K moving to about 20 at
  500 K; a 15 % barrier error giving up to 4.3 % in Cp and 15.9 % in S; a
  6–14 % tolerance on the reduced moment for 3 % in S). One statement is not:
  the paper reports slow convergence with grid size (0.015 J/mol K error at
  1001 points), whereas this implementation is converged to 1e-11 at 201.
* Barriers: of 100 table cells (20 rotors, 5 levels), 93 agree with Table S1
  to within one unit of its last printed digit, counted as an unrounded
  difference below 0.15 kJ/mol; the mean absolute difference over those 93
  is 0.03–0.04 kJ/mol at every level. The other seven differ by 1 to
  11 kJ/mol and are left out of that mean. Five of them were traced after
  the results were seen: for 1,2-dichloroethane (two cells) and ethanol (one
  cell) the paper's dispersion-corrected values match a barrier measured
  from a different conformer than its other columns, and for butane (two
  cells) they match the methyl-rotor barrier rather than the ethyl-top
  barrier. These are readings that fit the numbers, not confirmed accounts
  of how the 2017 values were made. A second ethanol cell (with zero-point
  energy) is consistent with the same reading but was not pinned down, and
  one hydrazine entry is inconsistent with its neighbours and stays
  unexplained.
  Table: `experiments/paper-pair/jim/results/barriers_vs_paper.md`; reasoning:
  `experiments/paper-pair/PROVENANCE.md`.

**Claude's pick: East & Radom, *J. Chem. Phys.* 106, 6655 (1997)**, ab initio
third-law entropies. 30 of the paper's molecules were recomputed at its
levels (MP2/6-31G(d) structures, HF/6-31G(d) frequencies scaled by 0.8929,
MP2/6-311+G(2df,p) barriers). Two approximations differ from the paper's
procedure: for two-top molecules I(3,1) stands in for its I(4,1), and the
cosine-potential rotor is solved numerically instead of read from the
Pitzer tables. The hashes sealed the choice of paper and a first protocol
written from memory. After the reveal the protocol and the molecule set
were realigned to the paper (12 of the 19 sealed molecules kept, 18 added),
as `experiments/paper-pair/PROVENANCE.md` records. The choice was blind;
the final comparison was not fixed in advance.

| Total entropy at 298.15 K, J/mol K | Molecules | Mean abs. difference from the paper | Largest |
|---|---|---|---|
| Rigid molecules | 18 | 0.01 | 0.15 (methane; the paper's own tables disagree) |
| Rotor molecules, model E1 | 12 | 0.02 | 0.07 |
| Rotor molecules, model E2 | 12 | 0.02 | 0.12 |

Torsional barriers agree within 0.04 kJ/mol and reduced moments within
0.001 amu Å².

Both papers' source PDFs are kept out of the repository.

## 7. Limits of this reproduction

* No 1° scans; the step-size reference is the 5° scan.
* Density fitting and a different program mean energies are not bit-for-bit
  comparable with Gaussian 03; the effect on the quantities compared here is
  at or below the last printed digit, judged from the 2–3 rotor.
* The offset in Table 2 (4–3 entropy) is traced to a reduced moment of 48.0,
  the paper's I(2,2) for that rotor, but not to the reason it was used; the
  Table 3 offsets remain unexplained.
* The paper's I(2,2) curves (Fig. 7b) are not reproduced by the definition
  in its text, and the I(2,3) curve of the 2–3 rotor is shifted in angle.
* Fig. 4 is checked at three of twelve angles per transition state, not as
  full re-optimised scans, and no Hessian was computed at the re-optimised
  geometries (Sect. 3.7). No reaction path was followed from either saddle.
* Of the eight conformers of structure C, only the lowest has a frequency
  calculation. The HF/3-21G surface was not mapped beyond the two scans.
* The Gaussian 16 log files are not public; that check can be verified from
  parsed results only.
* The software does not reject every invalid input. Known cases (from the
  independent audit, `AUDIT.md`): a scan that does not close is fitted
  without a warning outside the Gaussian route; a species file without an
  electronic energy is read as zero; a rotor's replaced frequency is not
  checked against the frequency list.
* Coupled rotors, variable reduced moments I(θ) in the Hamiltonian, and
  tunnelling beyond Wigner are not implemented.

## 8. Cost

See RESOURCES.md. In short: one laptop, about 14.5 hours with jobs running,
94 CPU core-hours of electronic structure (83 for the 2007 paper, 11 for the
paper-pair experiment), and about 0.31 million model output tokens.
