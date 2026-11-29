# Sensitivity analysis (paper Sect. 3.1) — this work

## Deviations (%) when Ir is wrong by a factor f, Ir0 = 1e-46 kg m2, 300 K (Figs. 2, 3)

| Vb (kJ/mol) | σC f=0.5 | σC f=2 | σS f=0.5 | σS f=2 | σS f=0.92 | σS f=1.08 | Ir error giving abs(σS) = 3 % |
|---|---|---|---|---|---|---|---|
| 1 | -0.2 | 0.1 | -16.3 | 16.3 | -2.0 | 1.8 | +14 % |
| 8 | -3.2 | 1.6 | -19.4 | 19.8 | -2.4 | 2.2 | +11 % |
| 12 | -4.0 | 2.1 | -22.1 | 22.9 | -2.7 | 2.5 | +10 % |
| 16 | -5.2 | 2.8 | -24.8 | 26.0 | -3.1 | 2.8 | +9 % |
| 20 | -6.5 | 3.5 | -27.1 | 28.7 | -3.4 | 3.1 | +8 % |
| 30 | -10.1 | 5.7 | -31.8 | 34.6 | -4.0 | 3.7 | +6 % |

## Deviations (%) when Vb is wrong, Vb0 = 12 kJ/mol, 300 K (Figs. 4, 5)

| Ir (kg m2) | σC Vb=6 | σC Vb=24 | σS Vb=6 | σS Vb=24 | σC −15 % | σC +15 % | σS −15 % | σS +15 % |
|---|---|---|---|---|---|---|---|---|
| 1e-47 | -9.1 | -35.4 | 59.6 | -58.1 | 1.9 | -4.3 | 15.9 | -13.6 |
| 2e-47 | -14.2 | -24.7 | 46.6 | -47.0 | 0.4 | -2.7 | 12.4 | -10.6 |
| 5e-47 | -17.4 | -15.7 | 33.8 | -35.3 | -0.7 | -1.4 | 9.0 | -7.7 |
| 1e-46 | -18.5 | -12.0 | 27.2 | -28.9 | -1.1 | -0.9 | 7.2 | -6.3 |
| 5e-46 | -19.5 | -8.8 | 18.2 | -19.6 | -1.4 | -0.5 | 4.8 | -4.2 |

## Barrier at which Cp_ir is largest (Fig. 6 and text)

| Ir (kg m2) | T (K) | Vb at maximum Cp_ir (kJ/mol) | Cp_ir max (J/mol/K) |
|---|---|---|---|
| 2e-47 | 300 | 10.8 | 8.08 |
| 2e-47 | 500 | 18.8 | 8.69 |
| 5e-47 | 300 | 11.5 | 9.03 |
| 5e-47 | 500 | 19.8 | 9.33 |
| 1e-46 | 300 | 12.0 | 9.40 |
| 1e-46 | 500 | 20.0 | 9.56 |

## Convergence with Fourier-grid size (Sect. 3.2); methyl rotor, Vb = 16 kJ/mol, Ir = 5.2e-47 kg m2

Reference: plane-wave (free-rotor basis) solution, 401 functions. Largest absolute difference over 100–1000 K.

| HN | max dCp (J/mol/K) this work | paper (vs HN = 10001) | max dS (J/mol/K) this work | paper |
|---|---|---|---|---|
| 51 | level sum not converged at the highest T | | | |
| 101 | 9.4e-07 | — | 4.6e-08 | — |
| 201 | 1.6e-12 | 0.03 | 1.6e-12 | 0.07 |
| 501 | 3.4e-11 | 0.01 | 3.3e-11 | 0.03 |
| 1001 | 4.1e-11 | 0.005 | 3.9e-11 | 0.015 |
