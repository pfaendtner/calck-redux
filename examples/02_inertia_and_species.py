"""Example 2 - reduced moments of inertia and whole-species thermochemistry.

    python examples/02_inertia_and_species.py
"""
from pathlib import Path
from hr1d.cli import read_xyz
from hr1d.inertia import find_rotors, find_top, reduced_moment
from hr1d.species import Species

here = Path(__file__).parent
sym, xyz = read_xyz(here / "data" / "C.xyz")

print("rotatable bonds (1-based):", [(i + 1, j + 1) for i, j in find_rotors(sym, xyz)])
for i, j in find_rotors(sym, xyz):
    top = find_top((sym, xyz), j, i)
    I = [reduced_moment(sym, xyz, (i, j), top, n) for n in (1, 2, 3)]
    print(f"  bond {i+1}-{j+1}: I(2,1) = {I[0]:6.2f}  I(2,2) = {I[1]:6.2f}  I(2,3) = {I[2]:6.2f} amu A^2")

# species_C.json holds geometry, frequencies, and for each rotor the scan,
# symmetry number and the harmonic frequency it replaces.
sp = Species.from_json(here / "data" / "species_C.json")
print(f"\n{sp.label}")
print(f"{'T/K':>7} {'S RRHO':>9} {'S 1-DHR':>9} {'Cp RRHO':>9} {'Cp 1-DHR':>9}   (cal/mol K)")
for T in (298.15, 500, 1000):
    a, b = sp.thermo(T, hindered=False), sp.thermo(T, hindered=True)
    print(f"{T:7.1f} {a['S']:9.2f} {b['S']:9.2f} {a['Cp']:9.2f} {b['Cp']:9.2f}")
