"""Table 2, harmonic-oscillator reference columns (no electronic structure).

Shows (i) S and E are reproduced with the Scott-Radom scale factors, (ii) which
frequency the printed numbers actually correspond to, and (iii) that the
printed "Cv" column equals the correct HO Cv times exp(2 h nu / kT)."""
from common import *
from scipy.optimize import brentq
from hr1d import harmonic_oscillator
from hr1d.constants import KB_CM
from paper_values import TABLE2, T_TABLE2, SCOTT_RADOM

out = []
for rotor, nus in (("4-3", (84.4, 88.2)), ("2-3", (48.6,))):
    ho = TABLE2[rotor]["HO"]
    out.append(f"## HO reference for the {rotor} rotor")
    # frequency implied by the printed entropies
    implied = [brentq(lambda nu: harmonic_oscillator(nu, T, **SCOTT_RADOM).S - s, 10, 300)
               for T, (s, _, _) in zip(T_TABLE2, ho)]
    nu_fit = float(np.mean(implied))
    out.append(f"frequency implied by printed S: {nu_fit:.1f} cm^-1 "
               f"(per T: {', '.join(f'{v:.1f}' for v in implied)})")
    for nu in (*nus, nu_fit):
        out.append(f"\nnu = {nu:.1f} cm^-1")
        out.append("| T/K | S paper | S calc | E paper | E calc | 'Cv' paper | Cv calc | Cv calc x exp(2x) |")
        out.append("|---|---|---|---|---|---|---|---|")
        for T, (s, c, e) in zip(T_TABLE2, ho):
            h = harmonic_oscillator(nu, T, **SCOTT_RADOM)
            x = nu * SCOTT_RADOM["scale_Cv"] / (KB_CM * T)
            out.append(f"| {T} | {s:.2f} | {h.S:.2f} | {e:.2f} | {h.E:.2f} | {c:.2f} | "
                       f"{h.Cv:.2f} | {h.Cv * np.exp(2 * x):.2f} |")
    out.append("")
write_table("table2_harmonic_reference.md", "\n".join(out) + "\n")
