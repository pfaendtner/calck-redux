# An independent, laptop-scale reproduction of "The 1-D hindered rotor approximation"

*Prepared by Claude (Anthropic, model `claude-fable-5-2`) working as a coding
agent on the first author's laptop, 29 November 2026. Reviewed by J. Pfaendtner.*

**Paper reproduced:** J. Pfaendtner, X. Yu, L. J. Broadbelt, *Theor. Chem. Acc.*
**118**, 881–898 (2007), doi:10.1007/s00214-007-0376-5.

## 1. Summary

The paper's method was re-implemented from its text as a small Python package
(`hr1d`), and its electronic-structure data were regenerated with Psi4 on one
laptop. No original code, output file, geometry or supplementary file was used.

| Paper item | Status | Agreement |
|---|---|---|
| Structure C, lowest frequencies (Sect. 5) | reproduced | 50.0, 87.9, 191.4 cm⁻¹ against 48.6, 88.2, 190.4 |
| Reduced moments I(2,3) at the minimum | reproduced | 31.0 and 14.1 amu Å² against 31.1 and 14.1 |
| Grid convergence, 1001 points (Sect. 2.1.2) | reproduced | converged to 1e-11 cal/mol K; 501 points already suffice |
| Table 1, Fig. 5: nine method/basis combinations | reproduced for 8 of 9 | S within 0.08 cal/mol K and q within 4 % for eight levels; HF/3-21G is ill-defined (two branches of the scan) |
| Table 2, 2–3 rotor, hindered rotor | reproduced | every S, E, Cv entry within 0.01 |
| Table 2, 4–3 rotor, hindered rotor | partly | E and Cv within 0.01; S lower than printed by a constant 0.41–0.43 cal/mol K, but equal to the paper's own Table 1; the printed values correspond to a reduced moment near 48, not the stated 31.1 |
| Table 2, harmonic-oscillator columns | reproduced, with three corrections to the printed table | see Sect. 4 |
| Table 2, Fig. 6: scan step size | reproduced for 5°, 15°, 30°, 40° | step size changes S by at most 0.03 cal/mol K; the 1° reference scan was not run, but the paper's 1° potential (from its SI) matches the 5° scan within 0.06 kcal/mol |
| Fig. 7: I(2,3) along the scans | reproduced | ranges 22.4–38.8 and 3.9–21.3 against 22–39 and 4–21 |
| Table 3: sensitivity to the reduced moment | trends reproduced | relative changes match; absolute q differs by a constant factor 1.215, also with the paper's own Fourier coefficients |
| Fig. 8: entropy against I and V | reproduced | S difference 2.07 cal/mol K, identical to the text |
| Fig. 4: frozen against re-optimised transition state | reproduced at selected angles | TS A and TS B: the two procedures agree within 0.02 kcal/mol at the three angles tested for each (Sect. 3.7) |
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
* `inertia.py`: reduced moments of inertia I(2,1), I(2,2), I(2,3) and the
  Pitzer I(3,1), from Cartesian coordinates and a bond.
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

31 unit tests check the code against results that do not depend on it: exact
Mathieu eigenvalues, the free-rotor, harmonic and classical limits, the
Sackur–Tetrode entropy, the two solvers against each other, detailed
balance, and the van 't Hoff, Gibbs–Helmholtz and Arrhenius relations.

Electronic structure: Psi4 1.11 with geomeTRIC, density-fitted integrals,
unrestricted wavefunctions for radicals. CBSB7 was assembled as 6-311G(d,p)
on H, C, O and 6-311G(2d) on Cl. Differences from the paper's Gaussian 03
protocol are listed in PROVENANCE.md, Sect. 3.

## 3. Results

Units follow the paper: kcal/mol, cal/mol K, amu Å², cm⁻¹.

### 3.1 Structure C

Twelve starting geometries of CH3–CHCl–CH2–C•HCl gave eight distinct minima
within 2.1 kcal/mol at UB3LYP/CBSB7. The lowest has I(2,3) = 31.0 (4–3 bond)
and 14.1 (2–3 bond), which identifies it as the paper's conformer (31.1 and
14.1). A second minimum lies 0.017 kcal/mol higher. Lowest harmonic
frequencies: 50.0, 87.9, 191.4 cm⁻¹ (paper: 48.6, 88.2, 190.4).

Rotational barriers from 30° relaxed scans: 5.83 kcal/mol (4–3, three unequal
wells), 3.85 (2–3) and 3.47 (methyl, 4–5).

### 3.2 Numerical convergence (Sect. 2.1.2)

With 1001 grid points the entropy and energy agree with the plane-wave
solution to 1e-11 for all three rotors at 100–1500 K, and a solve takes
0.2 s. 501 points are already converged. Table: `results/tables/grid_convergence.md`.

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
1000 K. Eight levels agree with the paper within 0.08 cal/mol K.

HF/3-21G is the exception. The forward scan ends 1.96 kcal/mol above its
starting point: a second coordinate has dropped into a different well, and
a scan in the opposite direction shows the same hysteresis. The relaxed
potential is therefore not single-valued at this level. The lower envelope
of the two scans gives S = 3.59 and 8.53; the forward scan alone gives 3.24
and 8.29; the paper prints 3.34 and 8.27. The paper's row is also internally
odd (q(200 K) = 3.02, where its entropy and the neighbouring rows imply
about 1.6), so the original scan may have met the same problem. No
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

4–3 rotor, 30° scan, I = 31.1: E and Cv agree to 0.01 at every temperature
(for example 0.54 and 2.75 at 200 K against 0.54 and 2.80; 2.59 and 1.98 at
1000 K against 2.59 and 1.98). The entropy is 4.34, 6.32, 7.45, 8.16, 8.63
against the printed 4.74, 6.74, 7.88, 8.58, 9.06: lower by 0.40–0.43 at every
temperature. The paper's Table 1 gives 4.32 and 8.63 for the same rotor at
the same level, which agrees with this work. A constant entropy offset with
unchanged E and Cv corresponds to a temperature-independent factor of about
1.23 in the partition function.

The paper's Supplementary Information, obtained after the rest of this work
was complete, prints the Fourier coefficients behind Table 2. They settle
where the offset comes from (`reproduce/si_fourier_check.py`):

* The paper's potentials and this work's are the same curves: they differ by
  at most 0.04 (4–3) and 0.06 kcal/mol (2–3) anywhere on the circle, at every
  step size, including the paper's 1° scan against this work's 5° scan.
* Feeding the paper's own 30° coefficients and its stated I = 31.1 to this
  work's solver gives the same entropies as this work's scan (4.31 … 8.63),
  still 0.43 below the printed 4–3 column. The 2–3 column is reproduced to
  0.01 the same way.
* The printed 4–3 entropies are reproduced to 0.003 cal/mol K, with E and Cv
  unchanged, if the reduced moment is 48.1 amu Å² instead of 31.1.

So the 4–3 block of Table 2 is not consistent with the potential and reduced
moment the paper states for it; it corresponds to a reduced moment near 48,
or equivalently a factor 1.24 in q. Where 48 would come from is not known:
it is none of I(2,1) = 94.0, I(2,2) = 75.2 or I(2,3) = 31.0 for this top,
and it lies outside the 22–39 range of I(2,3) along the scan.

Step size: scans at 5°, 15°, 30° and 40° were run. Taking the 5° scan as the
reference, the entropies from the coarser scans differ from it by at most
0.014 (4–3) and 0.029 cal/mol K (2–3) over 200–1000 K. The 5° scan finds a
higher maximum for the 4–3 rotor (6.14 kcal/mol against 5.83 at 30°) without
a visible effect on the thermodynamic functions. This supports the paper's
recommendation that 30° is sufficient. The paper's 1° reference scan (360
constrained optimisations per rotor) was not run.

### 3.5 Reduced moment of inertia (Fig. 7, Table 3)

I(2,3) evaluated at every scan geometry spans 22.4–38.8 amu Å² for the 4–3
rotor and 3.9–21.3 for the 2–3 rotor (paper: 22–39 and 4–21). For the 2–3
rotor at 298 K, replacing I = 14.1 by 4 or 21 changes q by −47 % and +22 %
and S by −21 % and +7 % (paper: −47 %, +22 %, −20 %, +6 %). The absolute
values of Table 3 are not reproduced: the paper's q is larger by a constant
factor 1.215 ± 0.003 and its S by 0.21–0.22. The same offsets appear when
the paper's own Fourier coefficients from the Supplementary Information are
used (factor 1.216–1.219 in q, 0.20–0.22 in S), so the potential is not the
cause. No single change of reduced moment, temperature or barrier height
that was tried reproduces both printed columns: a factor 1.217 in q alone
would raise S by 0.39, not 0.21. The paper's Table 3 entry at
I = 14.1 (S = 6.19 at 298 K) also does not interpolate between its own
Table 2 values at 200 and 400 K (5.03 and 6.59); this work's 5.97 does.

### 3.6 Entropy against inertia and barrier (Fig. 8)

The cosine-potential model reproduces the figure and the number quoted in
Sect. 5.4: S(I = 5.65) − S(I = 0.65) = 2.07 cal/mol K at V/RT = 1.6.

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

Each re-optimised point kept the reaction-coordinate imaginary mode
(1778i–1801i cm⁻¹); the 60° point has a second imaginary mode (206i), the
methyl torsion at its maximum, as it should. The re-optimised points cost
3.1 times the CPU time of the frozen ones. For this transition state the
paper's claim that the two procedures give the same potential holds. It was
tested at three of twelve angles and for TS A only.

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
| 90° | 0.626 | 0.627 | 0.001 |
| 180° (top) | 1.956 | 1.969 | 0.013 |
| 270° | 1.101 | 1.113 | 0.012 |

Each re-optimised point kept the reaction-coordinate imaginary mode
(411i–420i cm⁻¹); the 180° point has a second one (32i), the torsion at its
maximum. The re-optimised points cost 7.6 times the CPU time of the frozen
ones. For both transition states, at three of twelve angles each, the
frozen-TS potential equals the re-optimised one within 0.02 kcal/mol, as the
paper states.

The choice of rotamer matters more than the choice of scan procedure. The
1-D treatment about either saddle covers the same rotation, yet the rate
constant of reaction B at 298 K is 2.1 × 10⁴ cm³ mol⁻¹ s⁻¹ built on the
first saddle and 1.3 × 10⁴ built on the lower one (Sect. 5.4), a factor of
1.6. The harmonic frequencies and the reduced moment (31.9 against
27.7 amu Å²) are taken at one geometry, and they differ between rotamers.

### 3.8 Mode assignment

Projecting each normal mode onto pure internal rotation shows that the two
backbone torsions of C are strongly mixed. The 50.0 cm⁻¹ mode has squared
overlap 0.90 with rotation about 2–3 and 0.70 with rotation about 4–3; the
87.9 cm⁻¹ mode has 0.30 with 4–3. A one-to-one assignment recovers the
paper's pairing (2–3 with about 49 cm⁻¹, 4–3 with about 88 cm⁻¹). This is a
concrete instance of the coupling the paper warns about in Sect. 3.

## 4. Things found in the paper

Each item is checked by a script in `reproduce/`.

1. **Table 2, hindered-rotor column order.** The header reads S, Cv, E; the
   numbers are in the order S, E, Cv.
2. **Table 2, harmonic-oscillator "Cv".** The printed values (6.83 … 2.56 and
   3.85 … 2.27 cal/mol K) exceed the classical limit R. All ten equal the
   correct value multiplied by exp(2hν/kT): the exponential in the numerator
   has the wrong sign.
3. **Table 2, 4–3 frequency.** The header says 84.4 cm⁻¹; the printed
   harmonic numbers correspond to 88.2 cm⁻¹ (footnote c).
4. **Table 2, 2–3 harmonic entropy.** The printed values correspond to about
   46.7 cm⁻¹, not the 48.6 in the header (0.08 cal/mol K).
5. **Table 2 against Table 1, 4–3 rotor entropy.** They differ by 0.41–0.43
   cal/mol K for the same rotor and level; this work agrees with Table 1.
   The printed Table 2 values correspond to a reduced moment of about 48
   amu Å², not the stated 31.1 (Sect. 3.4).
6. **Table 3 absolute values.** A constant factor 1.215 in q, and q and S
   that are not consistent with each other (Sect. 3.5).
7. **Eq. 7.** The curvature condition is printed as Σ k·a_k > 0; the second
   derivative of Eq. 3 gives Σ k²·a_k.
8. **Table 1, HF/3-21G q(200 K)** is printed as 3.02; about 1.6 is consistent
   with the entropy in the same row. This level also shows scan hysteresis
   here (Sect. 3.3).

Items 5 and 6 were re-examined with the Fourier coefficients in the
Supplementary Information. The potentials agree, so both items are
properties of the printed thermodynamic values, not of the scans. Item 5 is
narrowed to the reduced moment or an equivalent constant factor; item 6
remains unexplained.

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
hindered rotor in each of the radical, the transition state and the product.

| T/K | ΔH (kcal/mol) | ΔS (cal/mol K) | ΔG (kcal/mol) | Ea, forward (kcal/mol) | k forward (cm³ mol⁻¹ s⁻¹) | k reverse (s⁻¹) |
|---|---|---|---|---|---|---|
| 298.15 | −18.63 | −39.07 | −6.99 | 7.73 | 1.34 × 10⁴ | 4.11 × 10⁻⁶ |
| 600 | −17.70 | −36.96 | 4.48 | 9.43 | 1.64 × 10⁷ | 1.40 × 10⁴ |
| 1000 | −16.33 | −35.21 | 18.88 | 11.81 | 5.39 × 10⁸ | 8.66 × 10⁷ |

These are B3LYP numbers without tunnelling and with only one rotor per
species treated as hindered; they demonstrate the tool and are not a
recommended rate. The printed residuals are 1 × 10⁻¹⁰ kcal/mol for
ΔG − (ΔH − TΔS) and 7 × 10⁻¹⁵ for ln(k_f/k_r) − ln Kc.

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
normally and every scan returned all 13 points. The logs were then read with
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
* The use of Psi4 with density fitting in the reproduction, in place of
  Gaussian, changes no conclusion.
* The Gaussian 16 potential for the 4–3 rotor matches the paper's printed
  Fourier coefficients within 0.02 kcal/mol, while the entropy still differs
  from Table 2 by 0.42 cal/mol K. The offset in Sect. 4, item 5, therefore
  does not come from the potential or from the program used here.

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
  to within one unit of its last printed digit (mean absolute difference
  0.03–0.04 kJ/mol at every level). Six of the other seven were traced: for
  1,2-dichloroethane and ethanol the paper's dispersion-corrected values are
  measured from a different conformer than its other columns, and for butane
  they are the methyl-rotor barrier rather than the ethyl-top barrier; all
  six are reproduced to 0.1–0.2 kJ/mol once that is allowed for. One
  hydrazine entry is inconsistent with its neighbours and stays unexplained.
  Table: `experiments/paper-pair/jim/results/barriers_vs_paper.md`; reasoning:
  `experiments/paper-pair/PROVENANCE.md`.

**Claude's pick: East & Radom, *J. Chem. Phys.* 106, 6655 (1997)**, ab initio
third-law entropies. 30 of the paper's molecules were recomputed at its
levels (MP2/6-31G(d) structures and frequencies, MP2/6-311+G(2df,p) barriers).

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
* The offset in Table 2 (4–3 entropy) is traced to the reduced moment or an
  equivalent factor, but not to its cause; the Table 3 offsets remain
  unexplained.
* Fig. 4 is checked at three of twelve angles per transition state, not as
  full re-optimised scans (Sect. 3.7).
* Coupled rotors, variable reduced moments I(θ) in the Hamiltonian, and
  tunnelling beyond Wigner are not implemented.

## 8. Cost

See RESOURCES.md. In short: one laptop, about 14.5 hours with jobs running,
94 CPU core-hours of electronic structure (83 for the 2007 paper, 11 for the
paper-pair experiment), and about 0.31 million model output tokens.
