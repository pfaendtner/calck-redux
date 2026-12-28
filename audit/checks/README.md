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

- `chk6.py`, output `chk6.out` (round 5): this work's own versions of the
  reviewer's fifth-round counterexamples: the Gaussian scan with a repeated
  block and the one cut short (part A; needs the local Gaussian logs for
  the real example), the frequency record without normal modes (B), the
  build record that contradicts itself (C), the L1 to L11 qualifications,
  the scan restart (S), the harmonic oscillator at extreme arguments
  against series references (N), the gate and the meaning of `mode`. With
  a directory as argument it runs on that copy of the code; the output for
  a copy of commit `8bbe6cd` is `../evidence/round6/chk6_before.out`, for
  the corrected tree `../evidence/round6/chk6_after.out`. No calculation
  is started: the Psi4 entry point is replaced by one that raises.
- `chk6_compare.py a.json b.json [--list]`: compares two files of values
  written by `chk5.py <file>` and reports how many differ, the largest
  absolute and relative difference and the largest difference in spacings
  of adjacent floating-point numbers. Used for
  `../evidence/round6/values_compare.txt`.
- `chk6_migrate.py <tree>`: runs a fixed set of inputs on a copy of the
  code (commit `41b1f09`, commit `8bbe6cd`, the working tree) and prints
  what each does. The three outputs are `../evidence/round6/migrate_*.txt`
  and are the basis of the migration table in `../response_round5.md`,
  Sect. 6. Synthetic records only.
- `chk7.py` (round 6): this work's own versions of the reviewer's
  sixth-round counterexamples: the scan energy from an earlier
  optimisation step (needs the local Gaussian logs for the real example),
  damaged geometries, charge and termination lines, the undefined
  dihedral, seven intervals, the masked duplicate mode with a comparison
  of the new test against enumeration on 2,000 small problems (seeded
  random overlaps, used as test input only), the stale rotating group,
  edited records, value types, incomplete frequency records, the
  oscillator at the ends of the number range against a 420-digit decimal
  reference, and the commands. With a directory as argument it runs on
  that copy of the code; the output for the preserved copy of the first
  0.4.0 candidate is `../evidence/round7/chk7_before.out`, for the
  corrected tree `../evidence/round7/chk7_after.out`. No calculation is
  started.
- `chk7_migrate.py <tree>`: the cases the reviewer asked to be added to or
  corrected in the migration table, run on copies of `41b1f09`, `8bbe6cd`,
  the first 0.4.0 candidate and the working tree
  (`../evidence/round7/migrate_*.txt`); with `chk6_migrate.py` the basis
  of the table in `../response_round6.md`, Sect. 8.
- `chk8.py` (round 7): this work's own versions of the reviewer's
  seventh-round counterexamples: a library entry relabelled as another
  molecule (with a copy of the real Psi4 library given as argument, and
  with made-up records), the replaced mode at a rounding boundary, the
  second final energy in a frequency log (needs the local Gaussian logs
  for the real example) and the cut energy log, route recognition, the
  printed symmetry number, record comparison, planning and execution
  (with a stub in place of Psi4; the number of backend calls is printed),
  and the oscillator at the largest arguments. `PYTHONPATH` selects the
  code under test: `PYTHONPATH=<tree>/src python -B audit/checks/chk8.py
  [LIBRARY]`. It writes into a temporary directory (set `CHK8_TMP` to
  choose it) and leaves it there. Outputs: for an untouched copy of
  `16a6443` `../evidence/round8/chk8_before.out`, for the corrected tree
  `../evidence/round8/chk8_after.out`. No calculation is started.
- `chk8_migrate.py make DIR`, then `chk8_migrate.py run DIR <tree>`: three
  points of the migration history that the reviewer corrected (the `lnq`
  attribute, a Gaussian scan in seven steps through `hr1d g16` and
  through the library, and what the Psi4 backend of each version writes
  into its records), on copies of `41b1f09`, `8bbe6cd`, both 0.4.0
  candidates and the working tree (`../evidence/round8/migrate8_*.txt`);
  the basis of `../response_round7.md`, Sect. 8.
- `chk9.py` (round 8): this work's own versions of the reviewer's
  eighth-round counterexamples: a Gaussian log with two jobs whose
  frequency job has another structure, state or symmetry number than the
  first, or no geometry; edits of line 2033 of the stored log of C (needs
  the local Gaussian logs); the state compared for an energy log; a list
  as rotor label; a missing scan step (with a stub in place of Psi4; the
  number of set-up calls is printed); MP2 spellings and `EUMP2` markers;
  a reaction with one refused entry; an entry the index does not list.
  `PYTHONPATH=<tree>/src python -B audit/checks/chk9.py <tree> <scratch
  directory>`. Outputs: for an untouched copy of `15ce4ff`
  `../evidence/round9/chk9_before.out`, for the corrected tree
  `../evidence/round9/chk9_after.out`. The made-up files are synthetic.
  No calculation is started.
- `chk9_enum.py` (round 8): the enumeration of two-job and three-job
  Gaussian files of `tests/test_review_round9.py`, with counts of the
  records that are not those of the selected job
  (`../evidence/round9/enum_before.txt`, `enum_after.txt`).
- `chk9_fuzz.py` (round 8): every field of the `meta.json` of a prepared
  entry replaced by thirteen values of a wrong type, or removed, and the
  entry used through six actions for both programs, with a trap in place
  of Psi4 (`../evidence/round9/meta_fuzz.txt`).
- `chk10.py` (round 9): this work's own versions of the reviewer's
  ninth-round counterexamples (the structure of the final evaluation, a
  calculation appended without a boundary, three chained jobs, exchanged
  rows of the normal modes, long route sections, a stored species without
  its source records in a reaction, what is prepared when a Gaussian
  output cannot be read), on made-up files and on the retained log of C.
  Run as `PYTHONPATH=<tree>/src python chk10.py <tests directory>
  <scratch directory> [<directory of the logs of C>]`. Outputs: for an
  untouched copy of `b06862f` `../evidence/round10/chk10_before.out`,
  for the corrected tree `chk10_after.out`.
- `chk10_enum.py` (round 9): the enumeration of one-, two- and three-job
  Gaussian files of `tests/test_review_round10.py` against the rule "one
  calculation per file", with counts (`../evidence/round10/enum_before.txt`,
  `enum_after.txt`). `chk9_enum.py` enumerates against the rule of round
  8, which was withdrawn; on trees after `b06862f` it reports the files
  that rule read and the new one refuses.
- `chk10_lines.py` (round 9): every line of a log deleted, repeated and
  exchanged with the next, and the file read again; lists the damaged
  files that give another record than the intact one
  (`../evidence/round10/lines_before.txt`, `lines_after.txt`; rerun after
  round 10: `../evidence/round11/lines_after.txt`).
- `chk11.py` (round 10): this work's own versions of the reviewer's three
  tenth-round counterexamples (charge, multiplicity and symmetry number
  in a title or an archive entry; a fragment of another calculation
  after the frequency section; the two orientation tables in reversed
  order), on made-up files and on edited copies of the retained log of
  C, each through the reader, a fresh collection and `hr1d g16`. Run as
  `chk10.py`. Outputs: for an untouched copy of `1135093`
  `../evidence/round11/chk11_before.out`, for the corrected tree
  `chk11_after.out`.

The files in `../evidence/round11/` are the state the reviewer accepted
and are kept as they were. `../evidence/release_0.4.0/` holds the checks
of the release commit (documentation only on top of the accepted one).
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
