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
