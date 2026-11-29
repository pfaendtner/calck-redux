"""Initial-guess geometries (hand-written Z-matrices; no external structure source).

Structure "C" of the paper: CH3-CHCl-CH2-C(.)HCl, the product of the first
radical addition in vinyl chloride polymerisation.  Atom numbering follows the
paper's Fig. 3 for atoms 1-5 (Cl1, C2 radical centre, C3 methylene, C4, C5
methyl); atoms 6-13 are our own choice (Cl6 on C4, then hydrogens).
"""
import json, sys
from pathlib import Path
import numpy as np
import psi4

ROOT = Path(__file__).resolve().parents[1]

def product_c(phi_backbone, phi_chcl):
    z = f"""
    0 2
    C
    C 1 1.49
    C 2 1.54 1 113.0
    C 3 1.52 2 112.0 1 {phi_backbone}
    Cl 1 1.72 2 119.0 3 {phi_chcl}
    H 1 1.08 2 121.0 3 {phi_chcl + 180.0}
    H 2 1.10 3 109.0 1 121.0
    H 2 1.10 3 109.0 1 -121.0
    Cl 3 1.82 2 110.0 4 122.0
    H 3 1.10 2 108.0 4 -120.0
    H 4 1.09 3 110.0 2 60.0
    H 4 1.09 3 110.0 2 180.0
    H 4 1.09 3 110.0 2 -60.0
    """
    psi4.core.be_quiet()
    m = psi4.geometry(z); m.update_geometry()
    xyz = np.array(m.geometry().to_array()) * 0.529177210903
    sym = [m.symbol(i) for i in range(m.natom())]
    order = [4, 0, 1, 2, 3, 8, 5, 6, 7, 9, 10, 11, 12]   # -> paper numbering
    return {"symbols": [sym[i].capitalize() for i in order],
            "coords": xyz[order].tolist(), "charge": 0, "mult": 2}

if __name__ == "__main__":
    out = ROOT / "qm" / "inputs"
    for pb in (60, 180, 300):
        for pc in (0, 90, 180, 270):
            (out / f"C_guess_b{pb}_c{pc}.json").write_text(json.dumps(product_c(pb, pc), indent=1))
    print("wrote", len(list(out.glob("C_guess_*.json"))), "guesses")


def reactants_b():
    """Starting geometries for the reactants of reaction B (added for the
    reaction-thermochemistry example): vinyl chloride and the 1-chloroethyl
    radical.  Idealised bond lengths and angles."""
    import json
    from pathlib import Path
    out = Path(__file__).resolve().parent / "inputs"
    s, c = np.sin(np.radians(122.0)), np.cos(np.radians(122.0))
    vc = {"symbols": ["C", "C", "Cl", "H", "H", "H"], "charge": 0, "mult": 1,
          "coords": [[0, 0, 0], [1.33, 0, 0], [1.73 * c, 1.73 * s, 0],
                     [1.08 * c, -1.08 * s, 0], [1.33 - 1.08 * c, 1.08 * s, 0],
                     [1.33 - 1.08 * c, -1.08 * s, 0]]}
    # CH3-C.HCl : C1 radical centre (near planar), C2 methyl
    ce = {"symbols": ["C", "C", "Cl", "H", "H", "H", "H"], "charge": 0, "mult": 2,
          "coords": [[0, 0, 0], [1.49, 0, 0], [1.72 * c, 1.72 * s, 0.15],
                     [1.08 * c, -1.08 * s, -0.10],
                     [1.49 + 0.36, 1.03, 0.0], [1.49 + 0.36, -0.515, 0.89],
                     [1.49 + 0.36, -0.515, -0.89]]}
    (out / "vinyl_chloride_guess.json").write_text(json.dumps(vc, indent=1))
    (out / "chloroethyl_guess.json").write_text(json.dumps(ce, indent=1))


if __name__ == "__main__" and "reactants" in __import__("sys").argv:
    reactants_b()
