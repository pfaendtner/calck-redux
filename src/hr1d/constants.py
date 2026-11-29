"""Physical constants (CODATA 2018, exact SI definitions where applicable).

Internal working units of the package:
  energy   : cm^-1 (wavenumbers) for rotor levels; kcal/mol at the API surface
  inertia  : amu * Angstrom^2
  entropy  : cal/(mol K)   (thermochemical calorie, 4.184 J)
"""
import math

H = 6.62607015e-34          # J s
HBAR = H / (2.0 * math.pi)
KB = 1.380649e-23           # J/K
N_A = 6.02214076e23         # 1/mol
NA = 6.02214076e23          # 1/mol
C_CM = 2.99792458e10        # cm/s
AMU = 1.66053906660e-27     # kg
ANGSTROM = 1.0e-10          # m
CAL = 4.184                 # J
BOHR = 0.529177210903       # Angstrom
HARTREE_KCAL = 627.5094740631

R_CAL = KB * NA / CAL                       # 1.98720 cal/(mol K)
KB_CM = KB / (H * C_CM)                     # 0.695035 cm^-1 / K
KCAL_TO_CM = 1000.0 * CAL / (NA * H * C_CM)  # 349.755 cm^-1 per kcal/mol
CM_TO_KCAL = 1.0 / KCAL_TO_CM

#: rotational constant B = hbar^2 / (2 I) in cm^-1 for I = 1 amu A^2
B_CONST = HBAR ** 2 / (2.0 * AMU * ANGSTROM ** 2) / (H * C_CM)  # 16.8576

# Atomic masses of the most abundant isotopes (amu), as used by Gaussian/Psi4.
MASSES = {
    "H": 1.00782503223, "D": 2.01410177812, "He": 4.00260325413,
    "Li": 7.0160034366, "B": 11.00930536, "C": 12.0, "N": 14.00307400443,
    "O": 15.99491461957, "F": 18.99840316273, "Na": 22.9897692820,
    "Si": 27.97692653465, "P": 30.97376199842, "S": 31.9720711744,
    "Cl": 34.968852682, "Br": 78.9183376, "I": 126.9044719,
}

# Covalent radii (Angstrom; Cordero et al. 2008) for connectivity perception.
COVALENT_RADII = {
    "H": 0.31, "D": 0.31, "He": 0.28, "Li": 1.28, "B": 0.84, "C": 0.76,
    "N": 0.71, "O": 0.66, "F": 0.57, "Na": 1.66, "Si": 1.11, "P": 1.07,
    "S": 1.05, "Cl": 1.02, "Br": 1.20, "I": 1.39,
}
