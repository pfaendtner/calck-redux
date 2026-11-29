# Progress log

Detailed, chronological record of the reproduction of
Pfaendtner, Yu & Broadbelt, *Theor. Chem. Acc.* **118**, 881–898 (2007),
doi:10.1007/s00214-007-0376-5.

Conventions: times are local wall-clock on the laptop (2026-11-29 unless
noted). "Decision" marks a choice that differs from, or is not specified by,
the paper. "Finding" marks something learned about the paper itself.

---

## Session 1 — 2026-11-29

### 11:27 Scoping
- Read the 18-page paper (text extracted with `pypdf`; the PDF itself is not
  redistributed in this repository).
- Reproduction targets identified: Tables 1–3, Figs. 4–8, plus the numerical
  claims in the text (grid convergence, I(2,3) values, low frequencies).
- Not available: the original Calctherm/Calck codes, the Supplementary
  Information (Fourier coefficients), the original Gaussian 03 geometries,
  and Gaussian itself. Everything is rebuilt from the paper's text.

### 11:30 Environment
- Hardware: Apple M5 laptop, 10 cores, 24 GB RAM. No HPC.
- `mamba create -n hr1d` (Python 3.11, numpy, scipy, matplotlib, pytest, pypdf),
  then Psi4 1.11, geomeTRIC 1.1.1, optking 0.5.0 from conda-forge.
- **Decision:** Psi4 replaces Gaussian 03 (open source, runs natively on
  arm64). Consequences recorded in `PROVENANCE.md`: density-fitted integrals,
  Psi4's B3LYP (VWN-RPA, same definition as Gaussian's), CBSB7 assembled as
  6-311G(d,p) on H/C/O plus 6-311G(2d) on Cl.

### 11:35 Core package `hr1d`
- `fourier.py` (Eqs. 3–7), `solver.py` (Eq. 1; FGH and an independent
  plane-wave solver), `thermo.py` (Eqs. 2, 10–16 plus HO and classical
  references), `inertia.py` (Eqs. 8–9, I(2,1), I(2,2), I(2,3)),
  `species.py` (whole-species correction and TST rate), `cli.py`.
- 19 unit tests pass. They include exact Mathieu-function eigenvalues,
  free-rotor / harmonic / classical limits and numbers printed in the paper.
- **Finding (Eq. 7):** the paper prints the curvature check as Σ k·a_k > 0;
  differentiating Eq. 3 twice gives Σ k²·a_k. The code reports both.

### 11:45 First paper numbers reproduced without any electronic structure
- **Fig. 8** regenerated. The model gives S(5.65) − S(0.65) = 2.07 cal/mol K
  at V/RT = 1.6, identical to the value quoted in Sect. 5.4, and
  S(3.0) − S(0.65) = 1.45 (paper quotes East & Radom's 1.5).
- **Table 2, harmonic-oscillator columns.** With the Scott–Radom scale
  factors, S and E of the "4–3" column are reproduced to the printed
  precision using ν = 88.2 cm⁻¹.
- **Finding (Table 2 header):** the header gives ν = 84.4 cm⁻¹ for the 4–3
  rotor, but the printed HO numbers correspond to 88.2 cm⁻¹, the value in
  footnote c.
- **Finding (Table 2, HO "Cv" column):** the printed values (6.83 … 2.56 and
  3.85 … 2.27 cal/mol K) exceed the classical limit R = 1.987. All ten equal
  the correct HO heat capacity multiplied by exp(2hν/kT), i.e. they follow
  R·x²·eˣ/(1−e⁻ˣ)² instead of R·x²·e⁻ˣ/(1−e⁻ˣ)². Verified numerically in
  `reproduce/table2_harmonic_reference.py`.
- **Finding (Table 2, 2–3 HO column):** the printed S values correspond to
  ν ≈ 46.7 cm⁻¹ rather than the 48.6 cm⁻¹ in the header (0.08 cal/mol K).

### 11:40–12:00 Electronic-structure driver
- `qm/driver.py`: optimise / frequencies / relaxed scan, JSON results, one
  ledger line per job in `resources/compute_ledger.jsonl`.
- Psi4's native optimiser (optking) failed on the first structure: forces
  converged after 10 steps, then it took very large steps along the flat
  torsions and did not converge in 150 iterations (8.6 min wasted; this run
  predates the ledger and is listed separately in `RESOURCES.md`).
- **Decision:** use geomeTRIC (TRIC coordinates) with Gaussian-default
  convergence criteria (`GAU`). Same structure converged in 38 steps, 4.6 min.
- Timing: one UB3LYP/CBSB7 gradient for C4H7Cl2 (176 basis functions) costs
  about 7 s on 4 threads; total machine throughput is ~0.14 gradients/s
  however the threads are divided among jobs.
- Scans rotate the top rigidly by one step and then re-optimise with the
  dihedral frozen (equivalent to a Gaussian ModRedundant scan).

### 11:52 Conformer search for structure C (CH3–CHCl–CH2–C•HCl)
- 12 hand-built starting geometries (3 backbone × 4 CHCl orientations),
  each fully optimised at UB3LYP/CBSB7.

### 12:05 Transition-state machinery
- The Psi4→geomeTRIC wrapper cannot compute Hessians (no scratch directory)
  and crashes in its frequency analysis. Worked around by computing the
  Hessian with `psi4.frequency`, writing it to `data/hessians/`, and passing
  it as `hessian=file:…` with `frequency=False`.
- A UHF/3-21G test of the 1,3-H-shift TS failed in the SCF; SOSCF is switched
  on for all TS work.
