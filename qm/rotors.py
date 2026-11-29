"""Rotor definitions for structure C (CH3-CHCl-CH2-C.HCl), 1-based atom numbers.

Atoms 1-5 follow the paper's Fig. 3 (Cl1, C2, C3, C4, C5); see
qm/build_structures.py for atoms 6-13.  The scanned dihedral is a-b-c-d with
b-c the rotation axis; the atoms on the c side are rotated.
"""
ROTORS = {
    # backbone C4-C3, dihedral C5-C4-C3-C2
    "r43": dict(label="4-3", dihedral=(5, 4, 3, 2), sigma=1),
    # CHCl group about C2-C3, dihedral C4-C3-C2-Cl1 (the paper's C-C-C-Cl choice)
    "r23": dict(label="2-3", dihedral=(4, 3, 2, 1), sigma=1),
    # methyl about C4-C5, dihedral C3-C4-C5-H11
    "r45": dict(label="4-5", dihedral=(3, 4, 5, 11), sigma=3),
}
