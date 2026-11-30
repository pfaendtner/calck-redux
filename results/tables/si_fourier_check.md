# Check against the Fourier coefficients in the paper's Supplementary Information

## 1. Potentials: paper's coefficients against this work's

Energies in kcal/mol. The 'largest difference in V' is over a 1° grid of the two fitted curves.

| Rotor | Step size, paper | Step size, this work | Highest point, paper | Highest point, this work | Lowest point, paper | Lowest point, this work | Largest difference in V |
|---|---|---|---|---|---|---|---|
| 4-3 | 1° | 5° | 6.13 | 6.11 | 0.00 | 0.00 | 0.03 |
| 4-3 | 15° | 15° | 6.13 | 6.10 | 0.00 | 0.00 | 0.03 |
| 4-3 | 30° | 30° | 6.12 | 6.09 | 0.00 | 0.00 | 0.03 |
| 4-3 | 40° | 40° | 6.14 | 6.12 | -0.00 | -0.00 | 0.04 |
| 2-3 | 1° | 5° | 3.89 | 3.88 | -0.00 | 0.00 | 0.06 |
| 2-3 | 15° | 15° | 3.89 | 3.88 | 0.00 | 0.00 | 0.01 |
| 2-3 | 30° | 30° | 3.91 | 3.90 | -0.00 | -0.00 | 0.01 |
| 2-3 | 40° | 40° | 3.95 | 3.94 | 0.00 | 0.00 | 0.01 |

## 2. Table 2 recomputed from the paper's own coefficients

Hindered-rotor S (cal/mol K), E (kcal/mol), Cv (cal/mol K) from this work's solver, the paper's
30° coefficients and the paper's reduced moment. 'Printed' is Table 2 of the paper.

| Rotor | T/K | S, recomputed | S, printed | Difference | E, recomputed | E, printed | Cv, recomputed | Cv, printed |
|---|---|---|---|---|---|---|---|---|
| 4-3 | 200 | 4.31 | 4.74 | +0.43 | 0.54 | 0.54 | 2.78 | 2.80 |
| 4-3 | 400 | 6.31 | 6.74 | +0.43 | 1.12 | 1.12 | 2.92 | 2.92 |
| 4-3 | 600 | 7.45 | 7.88 | +0.43 | 1.68 | 1.67 | 2.63 | 2.63 |
| 4-3 | 800 | 8.15 | 8.58 | +0.43 | 2.17 | 2.16 | 2.27 | 2.27 |
| 4-3 | 1000 | 8.63 | 9.06 | +0.43 | 2.59 | 2.59 | 1.98 | 1.98 |
| 2-3 | 200 | 5.03 | 5.03 | +0.00 | 0.57 | 0.56 | 2.52 | 2.52 |
| 2-3 | 400 | 6.59 | 6.59 | -0.00 | 1.01 | 1.01 | 2.03 | 2.03 |
| 2-3 | 600 | 7.36 | 7.36 | -0.00 | 1.39 | 1.39 | 1.77 | 1.77 |
| 2-3 | 800 | 7.84 | 7.85 | +0.01 | 1.72 | 1.72 | 1.58 | 1.58 |
| 2-3 | 1000 | 8.18 | 8.18 | -0.00 | 2.02 | 2.02 | 1.44 | 1.44 |

## 3. Table 3 recomputed from the paper's own coefficients (2–3 rotor, 298.15 K)

| Reduced moment, amu Å² | q, recomputed | q, printed | Ratio | S, recomputed | S, printed | Difference |
|---|---|---|---|---|---|---|
| 4 | 2.78 | 3.39 | 1.219 | 4.74 | 4.94 | +0.20 |
| 10 | 4.42 | 5.38 | 1.218 | 5.63 | 5.85 | +0.22 |
| 14.1 | 5.25 | 6.39 | 1.217 | 5.97 | 6.19 | +0.22 |
| 20 | 6.26 | 7.61 | 1.216 | 6.32 | 6.53 | +0.21 |
| 21 | 6.41 | 7.80 | 1.216 | 6.36 | 6.58 | +0.22 |

## 4. What reduced moment would reproduce the printed entropies

Reduced moment that minimises the squared S error over the five temperatures of Table 2,
using the paper's 30° coefficients.

| Rotor | Reduced moment stated in the paper | Best-fit reduced moment | RMS S error at stated | RMS S error at best fit | Largest E error at best fit | Largest Cv error at best fit |
|---|---|---|---|---|---|---|
| 4-3 | 31.1 | 48.1 | 0.430 | 0.003 | 0.010 | 0.005 |
| 2-3 | 14.1 | 14.1 | 0.003 | 0.003 | 0.007 | 0.004 |
