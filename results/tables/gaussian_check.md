# Cross-check with Gaussian 16

Structure C (CH3-CHCl-CH2-C·HCl) and the species of reaction B, UB3LYP/CBSB7. 'Gaussian 16' is Gaussian 16
Rev. A.03 run for this check and read with `hr1d`'s Gaussian log reader; 'Psi4' is this work's
density-fitted Psi4 1.11 calculation; 'paper' is Pfaendtner, Yu & Broadbelt (2007), Gaussian 03.

## 1. Optimised structure C, UB3LYP/CBSB7

| Quantity | Gaussian 16 | Psi4 | Paper |
|---|---|---|---|
| Electronic energy, hartree | -1077.09025 | -1077.09029 | -1077.09027 |
| Harmonic frequency 1, cm⁻¹ | 48.0 | 50.0 | 48.6 |
| Harmonic frequency 2, cm⁻¹ | 87.5 | 87.9 | 88.2 |
| Harmonic frequency 3, cm⁻¹ | 190.3 | 191.4 | 190.4 |
| Reduced moment I(2,3) of rotor 4-3, amu Å² | 30.95 | 30.99 | 31.1 |
| Reduced moment I(2,3) of rotor 2-3, amu Å² | 14.06 | 14.07 | 14.1 |
| Largest difference over all 33 frequencies, cm⁻¹ | 1.9 (Gaussian 16 − Psi4) | | |

## 2. Rotor potentials of structure C, 30° relaxed scans, UB3LYP/CBSB7

Energies in kcal/mol relative to the optimised structure. Differences between the fitted Fourier
curves are the largest over a 1° grid.

| Rotor | Highest point, Gaussian 16 | Highest point, Psi4 | Highest point, paper (SI coefficients) | Largest difference, Gaussian 16 − Psi4 | Largest difference, Gaussian 16 − paper |
|---|---|---|---|---|---|
| 4-3 | 6.11 | 6.09 | 6.12 | 0.03 | 0.02 |
| 2-3 | 3.91 | 3.90 | 3.91 | 0.02 | 0.02 |
| 4-5 | 3.43 | 3.42 | not printed | 0.01 | |

## 3. Table 2 (30° scans) from the Gaussian 16 scans, UB3LYP/CBSB7

Hindered-rotor S and Cv in cal/mol K, E in kcal/mol (including zero-point energy), each with the reduced
moment of its own optimised structure. 'Paper' is the printed 30° entry of Table 2.

| Rotor | T/K | S, Gaussian 16 | S, Psi4 | S, paper | E, Gaussian 16 | E, Psi4 | E, paper | Cv, Gaussian 16 | Cv, Psi4 | Cv, paper |
|---|---|---|---|---|---|---|---|---|---|---|
| 4-3 | 200 | 4.32 | 4.33 | 4.74 | 0.54 | 0.54 | 0.54 | 2.77 | 2.75 | 2.80 |
| 4-3 | 400 | 6.31 | 6.32 | 6.74 | 1.12 | 1.12 | 1.12 | 2.91 | 2.90 | 2.92 |
| 4-3 | 600 | 7.44 | 7.45 | 7.88 | 1.68 | 1.67 | 1.67 | 2.62 | 2.62 | 2.63 |
| 4-3 | 800 | 8.15 | 8.15 | 8.58 | 2.17 | 2.16 | 2.16 | 2.27 | 2.27 | 2.27 |
| 4-3 | 1000 | 8.62 | 8.63 | 9.06 | 2.59 | 2.59 | 2.59 | 1.98 | 1.98 | 1.98 |
| 2-3 | 200 | 5.02 | 5.02 | 5.03 | 0.57 | 0.56 | 0.56 | 2.52 | 2.52 | 2.52 |
| 2-3 | 400 | 6.58 | 6.59 | 6.59 | 1.01 | 1.01 | 1.01 | 2.03 | 2.03 | 2.03 |
| 2-3 | 600 | 7.36 | 7.36 | 7.36 | 1.39 | 1.39 | 1.39 | 1.77 | 1.77 | 1.77 |
| 2-3 | 800 | 7.84 | 7.84 | 7.85 | 1.73 | 1.72 | 1.72 | 1.58 | 1.58 | 1.58 |
| 2-3 | 1000 | 8.18 | 8.18 | 8.18 | 2.03 | 2.03 | 2.02 | 1.44 | 1.44 | 1.44 |

Largest Gaussian 16 − Psi4 difference in rotor entropy: 0.012 cal/mol K.

## 4. Reaction B, CH3C·HCl + CH2=CHCl → C, UB3LYP/CBSB7, 1-D hindered rotors, 1 bar

Gaussian 16: reactants built from SMILES alone (`hr1d smiles prepare`), product from this work's
structure C. Psi4: this work's hand-built structures. ΔH and ΔG in kcal/mol, ΔS in cal/mol K.

| T/K | ΔH, Gaussian 16 | ΔH, Psi4 | ΔS, Gaussian 16 | ΔS, Psi4 | ΔG, Gaussian 16 | ΔG, Psi4 |
|---|---|---|---|---|---|---|
| 298.15 | -18.64 | -18.63 | -39.07 | -39.07 | -6.99 | -6.98 |
| 600 | -17.70 | -17.70 | -36.96 | -36.96 | 4.48 | 4.48 |
| 1000 | -16.33 | -16.33 | -35.21 | -35.21 | 18.88 | 18.88 |
