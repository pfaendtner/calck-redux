"""Example 1 - one hindered rotor from a scan.

Fit the Fourier series (paper Eq. 3), solve the 1-D Schroedinger equation
(Eq. 1), and compare the hindered-rotor thermodynamics with the harmonic
oscillator and free-rotor limits.

    python examples/01_single_rotor.py
"""
from pathlib import Path
import numpy as np
from hr1d.fourier import fit_fourier
from hr1d.solver import solve_levels
from hr1d.thermo import free_rotor, harmonic_oscillator, hindered_rotor

here = Path(__file__).parent
theta, V = np.loadtxt(here / "data" / "C_rotor_23.csv", delimiter=",", unpack=True)

pot = fit_fourier(theta, V)            # 5 (a_k, b_k) pairs for a 13-point scan
print("Fourier checks:", pot.checks())

I_RED = 14.07      # amu A^2, I(2,3); see example 2 for how to compute it
NU = 49.96         # cm^-1, the harmonic mode this rotor replaces
levels = solve_levels(pot, I_RED)
print(f"lowest levels (cm^-1): {np.round(levels[:5], 2)}")

print(f"{'T/K':>7} {'S_hr':>7} {'S_ho':>7} {'S_free':>7}   (cal/mol K)")
for T in (200, 298.15, 400, 600, 800, 1000, 1500):
    hr = hindered_rotor(levels, T, sigma=1)
    ho = harmonic_oscillator(NU, T)
    fr = free_rotor(I_RED, T, sigma=1)
    print(f"{T:7.1f} {hr.S:7.3f} {ho.S:7.3f} {fr.S:7.3f}")
