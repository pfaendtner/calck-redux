# Paper-pair experiment — provenance

Rules, as understood from [PROMPT.md](PROMPT.md):

1. Two papers, one chosen by Jim Pfaendtner and one by Claude, each reporting
   gas-phase thermochemistry of small molecules, published before 2010, with
   basis sets small enough for a laptop. Both are to be reproduced.
2. Codes or data sets linked from inside either paper may not be used.
3. Claude's choice stays undisclosed until it has good results.
4. Claude may not change its paper without a clear justification recorded here.
5. The constraints of the parent project still hold: laptop only, no HPC.

## Claude's pick: sealed commitment

Rules 3 and 4 pull against each other: the choice has to be fixed now but not
shown. So the choice is committed by hash. Claude wrote its pick (full
citation, DOI, reasons, known limitations, and a random salt) to a text file
that is kept out of the repository (`.sealed/claude_pick.txt`, git-ignored)
and records here the SHA-256 of that file:

    ada5cc8ec74c7fa702b3a180ca8c61cf2d254c3b9146c6f8ef652961f9d3a489

At reveal, the file is committed unchanged; `shasum -a 256` on it must give
the value above. Committed 2026-11-29, before any calculation for this
experiment and before Jim's paper was received.

A second sealed file, `.sealed/claude_protocol.txt` (molecule list, levels of
theory, models and comparison plan for Claude's pick), was fixed on 2026-11-29
after a single test calculation; its SHA-256 is

    07f7bbc79d3c1eb8158bfcd19c327758fbe1a617c7a3da73bd76be2b9a2d2bc5

Claude's working files and compute ledger for its pick stay in `.sealed/work/`
(git-ignored) until the reveal, when they are committed.

## Jim's pick

C. Červinka, M. Fulem, V. Štejfa, K. Růžička, "Analysis of Uncertainty in the
Calculation of Ideal-Gas Thermodynamic Properties Using the One-Dimensional
Hindered Rotor (1-DHR) Model", J. Chem. Eng. Data 62, 445–455 (2017),
doi:10.1021/acs.jced.6b00757, with its Supporting Information. Received as
two PDFs on 2026-11-29 with the instruction: "here is my paper. It is a lot
of calculations, so pick a few reasonable choices." (The paper is from 2016,
later than the "pre 2010" in the original prompt; it is Jim's choice.)
The PDFs are not committed (© American Chemical Society).

Excluded by rule 2: the NIST CCCBDB database, Johnson's FGH-1D program and
Diky's StatTD code, all named in the paper. None is used. Experimental
barriers are taken only from the paper's own Table 1 / Table S1.

### Subset chosen (fixed before any calculation)

**Part A, no electronic structure:** the sensitivity analysis of
Sect. 3.1 (Figs. 2–6 and the quantitative statements drawn from them) and the
grid-convergence test of Sect. 3.2. Script: `jim/sensitivity.py`.

**Part B, barriers to internal rotation (subset):** 20 of the paper's 62
rotors, chosen to be small (at most 14 atoms) and to span its categories:

| Category | Rotors |
|---|---|
| methyl on saturated carbon | ethane, propane, ethanol (CH3), 1-fluoroethane, 1-chloroethane, 1,1,1-trifluoroethane |
| methyl on a heteroatom | methanol, methyl amine, dimethyl ether |
| methyl next to a double bond or carbonyl | propene, acetaldehyde, acetone, acetic acid |
| hydroxyl | ethanol (OH) |
| heavy or asymmetric tops | butane (C2H5), 1,2-dichloroethane (CClH2), hydrazine (NH2) |
| conjugated tops | buta-1,3-diene, glyoxal, acrolein |

Levels of theory (4 of the paper's 8, those tabulated per molecule in its
Table S1): B3LYP/6-31G(d) without and with ZPVE ("I,n", "I,z");
B3LYP/6-311+G(d,p) ("IV,n"); B3LYP-D3/6-31G(d) ("ID,n");
B3LYP-D3/6-311+G(2df,p) ("VD,n"). The ZPVE-corrected columns for IV, ID and
VD are left out to save frequency calculations.

Not attempted: the other 42 rotors (including all aromatic molecules,
ferrocene, biphenyl); basis sets II, III, VI; Fig. 1 (butane Ir(φ) scaling);
Fig. S1 (comparison with StatTD and FGH-1D, which may not be used).

Protocol decided in advance: D3 means Grimme's D3 with zero damping (what
Gaussian 09's `EmpiricalDispersion=GD3` selects; the paper does not say which
damping). Barrier = E(saddle point) − E(lowest conformer). Where a rotor has
more than one distinct barrier, all are computed and reported, and the one
that corresponds to the paper's number is identified afterwards; that
identification is a judgement and is flagged as such.

## Change log

| Date | Event |
|---|---|
| 2026-11-29 | Prompt recorded verbatim; Claude's pick sealed (hash above). No calculations yet. |
| 2026-11-29 | Jim's paper received; subset and protocol fixed (above) before any barrier calculation. |
| 2026-11-29 | Claude's protocol sealed (second hash); calculations for Claude's pick started. |
| 2026-11-29 | Claude's 19 molecules finished. Reveal: the two sealed files are committed unchanged in `claude/sealed/` (their SHA-256 values match the hashes above); working files moved from `.sealed/work/` to `claude/` with path edits only. |
| 2026-11-29 | Jim's pick: all 20 rotors finished; comparison and diagnostics recorded below. |

## Claude's pick, revealed

A. L. L. East and L. Radom, "Ab initio statistical thermodynamical models for
the computation of third-law entropies", J. Chem. Phys. 106, 6655–6674 (1997),
doi:10.1063/1.473958. The paper was not changed after sealing.

State at reveal (results in `claude/entropy_results.md`):

* Computed: S(298.15 K) of 19 molecules with harmonic, free-rotor and 1-D
  hindered-rotor treatments of the torsions, from HF/6-31G(d) and
  MP2(fc)/6-31G(d) data generated here.
* Compared so far only with experimental entropies **typed from Claude's
  memory**. These are provisional and must be replaced by the values in the
  paper (or another citable source) before the comparison is quoted.
* Not yet compared with the paper's own tables: Claude has not read the PDF.
  The molecule list, the level of theory and the model definitions were
  reconstructed from memory and may differ from the paper's E1/E2/E3 models.
  Until that comparison is made this is a reproduction of the paper's
  approach and headline conclusion, not of its numbers.

### After reading the paper (2026-11-29)

Jim supplied the article and its supplementary PDF (kept local, not
committed; © AIP). What changed, and what did not:

* **Paper unchanged.** Still East & Radom (1997).
* **Protocol realigned to the paper** (this departs from the sealed protocol,
  which was written from memory): the comparison is now with the paper's E1
  and E2 models as defined in its Sect. V, at 1 atm, with its own tabulated
  values. E1 = MP2(fc)/6-31G(d) geometry + HF/6-31G(d) frequencies × 0.8929.
  E2 = E1 with torsions as hindered rotors in a single cosine potential,
  barrier from MP2(fc)/6-311+G(2df,p)//MP2/6-31G(d), reduced moment I(3,1).
  Added calculations: MP2/6-311+G(2df,p) single points at the minimum and at
  the top of each torsional scan.
* **Molecule set realigned.** 12 of the sealed 19 molecules are in the
  paper's test set. 18 more from the paper's Table XVIII were added (13 rigid,
  5 with rotors). The 7 sealed molecules that are not in the paper (ethane,
  propane, ethanol, chloroethane, hydrogen peroxide, chloromethane,
  fluoromethane) stay in `entropy_results.md` but are not part of the
  comparison. Not attempted from the paper: toluene, ethylamine,
  trimethylamine, HBr, the cations, the E3 model (two-dimensional coupled
  potentials) and the method studies of its Sect. III.
* **Experimental values.** The from-memory values in `entropy_results.md` are
  superseded by the literature values the paper itself quotes; the from-memory
  table is kept as the record of what was shown at the reveal.
* **Differences from the paper's procedure:** Psi4 with density fitting
  instead of Gaussian/MOLPRO; the cosine-potential rotor is solved
  numerically instead of interpolating the Pitzer tables; I(4,1) for two-top
  molecules is approximated by I(3,1); barrier tops are the 60° points of a
  30° relaxed scan, not optimised saddle points.

## Jim's pick: barrier results (2026-11-29)

All 20 rotors finished at the five tabulated levels. Table and statistics:
`jim/results/barriers_vs_paper.md`, generated by `jim/compare_with_paper.py`
from `jim/data/*.json`. Paper values were typed from Table S1 of the
Supporting Information into that script.

**Agreement.** 93 cells are compared with the paper and all 93 agree to
within one unit of its last printed digit (0.1 kJ/mol); the mean absolute
difference is 0.03–0.04 kJ/mol at every level. Seven cells are set aside,
each for a stated reason:

| Cells | What was found | Status |
|---|---|---|
| 1,2-dichloroethane, both B3LYP-D3 levels (paper 32.5, 31.9; ours 39.7, 38.6 from the anti minimum) | Measured from the *gauche* conformer instead, our syn barrier is 32.5 and 32.1. The paper's two B3LYP-only values (37.7, 37.5) equal ours from the anti minimum. | Explained: the paper's D3 columns for this molecule appear to be referenced to gauche, not to the lowest conformer. Diagnostic: `jim/gauche_check.py`. |
| Ethanol CH3, B3LYP-D3/6-31G(d) (paper 16.3) and B3LYP/6-31G(d)+ZPVE (paper 15.8) | Three of the paper's five ethanol CH3 values (14.2, 13.2, 13.4) equal our barrier for *trans* ethanol (14.2, 13.2, 13.4). The D3/6-31G(d) value equals our trans saddle point measured from the gauche minimum (16.4), which is the global minimum at that level. | Explained for the D3 cell; the ZPVE cell (ours 14.7 trans, 15.7 gauche) is consistent with the same mixed reference but was not pinned down. |
| Hydrazine, B3LYP/6-31G(d)+ZPVE (paper 7.2; ours 8.7) | The paper's own D3 column gives 8.9 with ZPVE against 7.9 without, i.e. +1.0, as we find (+1.0); its B3LYP column gives −0.5. | Unexplained; looks like an inconsistency in the paper's row. |
| Butane, both B3LYP-D3 levels (paper 12.9, 12.4; ours 23.1, 23.2 for the ethyl top) | Not the syn barrier from gauche either (20.7). The *methyl* barrier of butane at these two levels is 12.9 and 12.4 (`butane_CH3`). | Explained: the paper's D3 entries in the butane C2H5 row are the methyl-rotor barrier; its B3LYP-only entries (23.8) are the ethyl-top syn barrier. |

**Protocol slips on our side, both corrected:**

* Ethanol. The RDKit starting structure relaxed to gauche ethanol and we
  scanned the methyl group there; the paper's values are for the trans
  conformer. A second entry (`ethanol_CH3_trans`) was added and is the one
  compared. The gauche result is kept in the table, marked excluded.
* Ethanol OH. Our protocol says "lowest conformer". At the two larger basis
  sets trans ethanol is lower than gauche by 0.1–0.2 kJ/mol, so the OH
  barriers at those levels are now referenced to trans. This moved the
  B3LYP/6-311+G(d,p) cell from 5.8 to 6.1 (paper 6.1).

**Which barrier the paper tabulates** (our judgement, made after seeing the
numbers, as the protocol allowed): the syn (eclipsed heavy atoms) barrier
for butane and 1,2-dichloroethane; the cis barrier for ethanol OH; the
perpendicular barrier for butadiene, glyoxal and acrolein; and the *lower*
of hydrazine's two barriers. All computed barriers are listed in the
results file.

**Deviation from experiment on this subset** (mean of |calc − exp|/exp):
16.5 % for B3LYP/6-31G(d), 12.3 % for B3LYP/6-311+G(d,p), 15.4 % for
B3LYP-D3/6-31G(d), 9.3 % for B3LYP-D3/6-311+G(2df,p). The paper reports
about 15 % for its best basis sets over all 62 rotors; the subsets differ, so
only the ordering (larger basis better, D3 a small effect) is comparable,
and it agrees.

**Extra calculations beyond the fixed subset** (diagnostics only):
`ethanol_CH3_trans`, `butane_CH3`, and gauche minima of butane and
1,2-dichloroethane at the four levels.
