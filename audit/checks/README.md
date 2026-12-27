# Checks made in response to the independent audit

`chk1.py` and `chk2.py` were written to test the audit's findings against
the repository at commit `5ead24c`. They read `data/`, `results/tables/`,
`examples/data/` and `reproduce/paper_values.py`, and write nothing.

- `chk1.py`, output `chk1.out`: reduced moments under different axis
  conventions and masses; Table 2 recomputed from the paper's SI coefficients
  at several reduced moments; Table 3 and the cross-table bound; the harmonic
  "Cv" column; SI potentials against this work's; 15°, 30° and 40° fits
  against the 5° scan points; `fit_fourier` and a scan that does not close.
  It runs unchanged on later commits, except that its last section now
  produces a warning and an error where it used to show silent acceptance.
- `chk2.py`, output `chk2.out`: rotor counts of the reaction example; Ea
  against the numerical slope of ln k; unequal path degeneracies; the
  free-rotor switch in three energy units; invalid symmetry numbers; a
  species file without an electronic energy.

- `chk3.py`, output `chk3.out` (round 2): this work's own test of the
  numbers in the reviewer's second reply: the Table 2 block at several
  reduced moments with exact-print counts; the harmonic-column frequencies
  from the printed entropies; the Table 3 inversions and rounding
  intervals; the cross-table bound; Table 1 unrounded; step-size
  differences; Ea against the slope of ln k; ledger totals; the largest
  30° change of I(2,3); the 100 barrier cells of the paper-pair exercise.
  Written for the corrected working tree.
- `chk4.py`, output `chk4.out` (round 3): this work's own test of numbers
  in the reviewer's third reply that the corrected text uses: the
  free-rotor switch under the audited rule and now, in three units; the
  ground-reference factors for Table 3 from V(0) and from the fitted
  minimum; the 4–3 harmonic entropies at exactly 88.2 cm⁻¹; the remainder
  left by subtracting a requested instead of a matched frequency; the end
  gaps of the two HF/3-21G scans.
- `chk5.py`, output `chk5.out`, and `chk5_compare.py` (round 4): this work's own
  versions of the reviewer's fourth-round numerical counterexamples (rotor
  levels shifted by many kT; a frequency that fits two modes equally; a
  list reversed in place; I(2,2) near a tie; damaged scan pairs for the
  envelope; the onefold and threefold cosine controls). The script runs on
  the tree before the corrections and after them; the output before is
  `../evidence/round5/chk5_before.out`. With a file name it also writes the
  stored example's values at full precision, which `chk5_compare.py`
  compares between the two trees (`../evidence/round5/values_compare.txt`).
- `f1_values.py`, `f1_compare.py` and `f1_replay.sh` (finding F1): copy the tracked files
  (or a given revision) to an empty directory, run `reproduce/run_all.sh`
  twice there, and compare the files in `examples/data/` (SHA-256) and
  ΔH, ΔG, ln k_f, ln k_r at 298.15, 600 and 1000 K with the values before
  the first run. Nothing in the repository is written. The decision is made
  by `f1_compare.py` and the script exits with status 1 unless both passes
  exit 0 and nothing differs (files added, removed or changed; ΔH, ΔG to
  10⁻⁶ kcal/mol; ln k to 10⁻¹⁰).

- `ts_reopt_extract.py` (finding F6): copies, from the local Psi4 output of
  the six re-optimised transition-state points, where the one Hessian sits
  in each run and what its lowest modes are. It needs `qm/runs/`, which is
  not in the repository, so it cannot be replayed from a clone.

`../evidence/` holds records of runs: `ts_reopt_start_hessian.txt` (output
of the script above), `diff_stat.txt` (the round-3 working-tree changes), `f1_replay.txt` (the replay on the
corrected working tree and on `41b1f09`) and `new_tests_on_41b1f09.txt`
(the new tests run against the code before the corrections).
`../evidence/round4/` holds the records of the step after the reviewer's
third round: the new controls on the snapshot it reviewed
(`controls_before.txt`) and on the patched tree (`controls_after.txt`),
the two-pass replay (`f1_replay.txt`) and the library controls on the
local Gaussian logs (`g16_library_control.txt`).

**The stored outputs of `chk1.py` and `chk2.py` are the record of the code
as audited (`5ead24c`).**
Several things `chk2.py` demonstrates were defects and have since been
fixed, so on a later commit it stops with an error at the first input the
code now rejects. To reproduce `chk2.out`, check out `5ead24c` and run the
script against that tree. The fixed behaviour is tested in
`tests/test_core.py` (section "input checks").

Run from the repository root with the `hr1d` environment active:

```bash
python -B audit/checks/chk1.py
```

```bash
python -B audit/checks/chk3.py
```

```bash
bash audit/checks/f1_replay.sh "$(mktemp -d)"
```

```bash
bash audit/checks/f1_replay.sh "$(mktemp -d)" 41b1f09
```

Each replay takes 10 to 15 minutes and leaves its copy in the directory it
was given.
