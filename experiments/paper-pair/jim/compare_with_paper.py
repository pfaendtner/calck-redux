"""Barriers to internal rotation: this work against Table S1 of Cervinka et al.
(J. Chem. Eng. Data 2017, doi:10.1021/acs.jced.6b00757), 20 of the paper's rotors.

usage: python experiments/paper-pair/jim/compare_with_paper.py
Writes results/barriers_vs_paper.md next to this script.

Paper values are typed from Table S1 of the Supporting Information and are
used only in "paper" columns and difference statistics.
"""
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
# our key, level-of-theory label in the tables
COLS = [("Vb_I_n", "B3LYP/6-31G(d)"),
        ("Vb_I_z", "B3LYP/6-31G(d) + ZPVE"),
        ("Vb_IV_n", "B3LYP/6-311+G(d,p)"),
        ("Vb_ID_n", "B3LYP-D3/6-31G(d)"),
        ("Vb_VD_n", "B3LYP-D3/6-311+G(2df,p)")]
# molecule: (name in the paper, top, saddle point compared, experiment, paper values in COLS order)
# Table S1 columns are I,n  I,z  IV,n  IV,z  ID,n  ID,z  VD,n  VD,z ; we computed I,n I,z IV,n ID,n VD,n
PAPER = {
    "ethane":          ("ethane", "CH3", "ts60", 12.1, (11.8, 12.6, 11.3, 12.1, 11.6)),
    "propane":         ("propane", "CH3", "ts60", 14.0, (13.0, 13.6, 12.5, 13.5, 12.9)),
    "butane":          ("butane", "C2H5", "ts180", 16.5, (23.8, 25.1, 23.8, 12.9, 12.4)),
    "fluoroethane":    ("1-fluoroethane", "CH3", "ts60", 14.0, (15.1, 15.3, 13.3, 15.3, 13.1)),
    "chloroethane":    ("1-chloroethane", "CH3", "ts60", 15.1, (15.3, 15.8, 14.8, 15.8, 15.0)),
    "trifluoroethane": ("1,1,1-trifluoroethane", "CH3", "ts60", 13.0, (14.5, 14.4, 12.6, 14.5, 11.8)),
    "dichloroethane":  ("1,2-dichloroethane", "CClH2", "ts285", 45.3, (37.7, 37.9, 37.5, 32.5, 31.9)),
    "methanol":        ("methanol", "CH3", "ts60", 4.5, (6.0, 6.4, 4.4, 6.1, 4.3)),
    "ethanol_CH3":     ("ethanol (gauche OH, our first choice)", "CH3", "ts60", 13.9, (14.2, 15.8, 13.2, 16.3, 13.4)),
    "ethanol_CH3_trans": ("ethanol (trans OH)", "CH3", "ts60", 13.9, (14.2, 15.8, 13.2, 16.3, 13.4)),
    "ethanol_OH":      ("ethanol", "OH", "ts300", 5.4, (7.0, 7.3, 6.1, 7.0, 5.2)),
    "dimethylether":   ("dimethyl ether", "CH3", "ts60", 11.0, (11.5, 11.5, 10.2, 11.7, 10.1)),
    "methylamine":     ("methyl amine", "CH3", "ts60", 8.6, (10.0, 10.4, 8.2, 10.3, 8.1)),
    "hydrazine":       ("hydrazine", "NH2", "ts225", 11.2, (7.7, 7.2, 13.3, 7.9, 13.4)),
    "propene":         ("propene", "CH3", "ts60", 8.3, (8.7, 8.8, 8.2, 8.7, 8.2)),
    "acetaldehyde":    ("acetaldehyde", "CH3", "ts60", 4.7, (4.7, 4.8, 4.6, 4.7, 4.9)),
    "acetone":         ("acetone", "CH3", "ts60", 3.5, (2.7, 2.9, 2.1, 2.9, 2.5)),
    "aceticacid":      ("acetic acid", "CH3", "ts60", 2.0, (1.5, 1.7, 1.4, 1.7, 1.6)),
    "butadiene":       ("buta-1,3-diene", "C2H3", "ts75", 24.6, (31.7, 30.6, 29.4, 31.8, 29.9)),
    "glyoxal":         ("glyoxal", "CHO", "ts105", 24.8, (28.3, 26.6, 24.8, 28.8, 25.1)),
    "acrolein":        ("acrolein", "C2H3", "ts90", 31.1, (38.8, 37.0, 35.5, 38.9, 35.5)),
}
# entries left out of the summary statistics, with the reason (discussed in the notes)
EXCLUDE = {
    ("ethanol_CH3", None): "different conformer from the paper",
    ("ethanol_CH3_trans", "Vb_I_z"): "paper value mixes conformers (see notes)",
    ("ethanol_CH3_trans", "Vb_ID_n"): "paper value mixes conformers (see notes)",
    ("butane", "Vb_ID_n"): "paper value is the methyl barrier (see diagnostic)",
    ("butane", "Vb_VD_n"): "paper value is the methyl barrier (see diagnostic)",
    ("dichloroethane", "Vb_ID_n"): "paper value is referenced to gauche (see diagnostic)",
    ("dichloroethane", "Vb_VD_n"): "paper value is referenced to gauche (see diagnostic)",
    ("hydrazine", "Vb_I_z"): "paper value inconsistent with its own D3 column",
}


def load(name):
    p = HERE / "data" / f"{name}.json"
    rec = json.loads(p.read_text()) if p.exists() else None
    if rec and name == "ethanol_OH":
        # The scan started from gauche ethanol.  At the two larger basis sets trans is
        # lower; the protocol says "lowest conformer", so re-reference where needed.
        t = load("ethanol_CH3_trans")
        if t:
            for lev in ("I", "ID", "IV", "VD"):
                d = (rec[f"min_{lev}"]["energy_hartree"] - t[f"min_{lev}"]["energy_hartree"]) * 2625.499639
                if d > 0:      # trans is lower by d
                    for s in rec["saddles"].values():
                        s[f"Vb_{lev}_n"] += d
                rec.setdefault("gauche_minus_trans_kJ", {})[lev] = d
    return rec


def main():
    L = ["# Barriers to internal rotation: this work against Červinka et al. (2017), Table S1", "",
         "All values in kJ/mol. Each cell is *this work / paper*. Electronic-energy barriers",
         "(saddle point minus minimum, both optimised at the level named in the column), except",
         "the '+ ZPVE' column, which adds unscaled harmonic zero-point energies with the",
         "torsional mode left out at the minimum. 'Excl.' marks cells left out of the statistics.", "",
         "| Molecule | Top | Experiment | " + " | ".join(c[1] for c in COLS) + " |",
         "|---|---|---|" + "---|" * len(COLS)]
    diffs = {k: [] for k, _ in COLS}
    ours_all, exp_all = {k: [] for k, _ in COLS}, {k: [] for k, _ in COLS}
    for name, (label, top, tag, exp, vals) in PAPER.items():
        rec = load(name)
        if rec is None or tag not in rec.get("saddles", {}):
            continue
        s = rec["saddles"][tag]
        cells = []
        for (k, _), pv in zip(COLS, vals):
            if k not in s:
                cells.append(f"– / {pv:.1f}")
                continue
            ex = (name, None) in EXCLUDE or (name, k) in EXCLUDE
            cells.append(f"{s[k]:.1f} / {pv:.1f}" + (" (excl.)" if ex else ""))
            if not ex:
                diffs[k].append(s[k] - pv)
                ours_all[k].append(s[k]); exp_all[k].append(exp)
        L.append(f"| {label} | {top} | {exp:.1f} | " + " | ".join(cells) + " |")
    L += ["", "## This work minus paper", "",
          "| Level of theory | Cells compared | Mean abs. difference | Largest abs. difference | Cells within 0.1 |",
          "|---|---|---|---|---|"]
    for k, lab in COLS:
        d = np.array(diffs[k])
        L.append(f"| {lab} | {len(d)} | {np.abs(d).mean():.2f} | {np.abs(d).max():.2f} | "
                 f"{int((np.abs(d) < 0.15).sum())} |")
    L += ["", "'Within 0.1' counts cells whose unrounded difference is below 0.15, i.e. at most one",
          "unit in the paper's last printed digit.", "",
          "## Mean relative deviation from experiment, this subset", "",
          "The paper's sigma_abs = mean of |calc - exp| / exp, here over our rotors only (the paper",
          "reports it over its full set of 62 rotors, so the numbers are not expected to coincide).", "",
          "| Level of theory | Rotors | This work, % | Signed mean, % |", "|---|---|---|---|"]
    for k, lab in COLS:
        o, e = np.array(ours_all[k]), np.array(exp_all[k])
        L.append(f"| {lab} | {len(o)} | {100 * np.mean(np.abs(o - e) / e):.1f} | {100 * np.mean((o - e) / e):.1f} |")

    # rotors with more than one distinct barrier
    L += ["", "## Rotors with more than one distinct barrier", "",
          "| Molecule | Saddle point (scan angle) | Dihedral at saddle, deg | Imaginary modes | "
          + " | ".join(c[1] for c in COLS) + " | Compared with the paper |", "|---|---|---|---|" + "---|" * (len(COLS) + 1)]
    for name, (label, top, tag, exp, vals) in PAPER.items():
        rec = load(name)
        if rec is None or len(rec.get("saddles", {})) < 2:
            continue
        for t, s in rec["saddles"].items():
            L.append(f"| {label} | {t} | {s.get('dihedral_deg', float('nan')):.0f} | {s.get('n_imag', '–')} | "
                     + " | ".join(f"{s[k]:.1f}" if k in s else "–" for k, _ in COLS)
                     + f" | {'yes' if t == tag else 'no'} |")

    g = HERE / "data" / "gauche_check.json"
    if g.exists():
        gc = json.loads(g.read_text())
        L += ["", "## Gauche conformers (diagnostic for the dispersion-corrected butane and dichloroethane values)", "",
              "| Molecule | Level of theory | E(gauche) − E(anti) | syn barrier from anti | syn barrier from gauche | Paper |",
              "|---|---|---|---|---|---|"]
        for name, r in gc.items():
            label, top, tag, exp, vals = PAPER[name]
            s = load(name)["saddles"][tag]
            for (k, lab), pv in zip(COLS, vals):
                lev = k.split("_")[1]
                if k.endswith("_z") or lev not in r or k not in s:
                    continue
                d = r[lev]["gauche_minus_anti_kJ"]
                L.append(f"| {label} | {lab} | {d:.1f} | {s[k]:.1f} | {s[k] - d:.1f} | {pv:.1f} |")
    t, g = load("ethanol_CH3_trans"), load("ethanol_CH3")
    if t and g:
        L += ["", "## Ethanol: which conformer", "",
              "| Level of theory | E(gauche) − E(trans) | CH3 barrier, gauche OH | CH3 barrier, trans OH | "
              "trans saddle from gauche minimum | Paper |", "|---|---|---|---|---|---|"]
        vals = PAPER["ethanol_CH3"][4]
        for (k, lab), pv in zip(COLS, vals):
            if k.endswith("_z"):
                continue
            lev = k.split("_")[1]
            d = (g[f"min_{lev}"]["energy_hartree"] - t[f"min_{lev}"]["energy_hartree"]) * 2625.499639
            L.append(f"| {lab} | {d:.1f} | {g['saddles']['ts60'][k]:.1f} | {t['saddles']['ts60'][k]:.1f} | "
                     f"{t['saddles']['ts60'][k] - d:.1f} | {pv:.1f} |")
    bm = load("butane_CH3")
    if bm:
        s = bm["saddles"]["ts60"]
        L += ["", "## Butane: methyl top (diagnostic)", "",
              "The paper's butane row is labelled C2H5. Its two dispersion-corrected entries equal",
              "the methyl barrier computed here, not the ethyl-top barrier.", "",
              "| Level of theory | Methyl barrier, this work | Paper, butane C2H5 row |", "|---|---|---|"]
        for (k, lab), pv in zip(COLS, PAPER["butane"][4]):
            L.append(f"| {lab} | {s[k]:.1f} | {pv:.1f} |")
    out = HERE / "results" / "barriers_vs_paper.md"
    out.parent.mkdir(exist_ok=True)
    out.write_text("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
