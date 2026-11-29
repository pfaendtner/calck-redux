# Resources spent

What this reproduction cost, as measured. Snapshot taken 2026-11-29 at about
18:45 local time, roughly 7 h 15 min after the work started (11:27). Jobs
still running at that time are listed at the end; the tables are regenerated
by the commands below, so later numbers supersede these.

## 1. Hardware

One Apple M5 laptop: 10 cores, 24 GB memory, macOS (Darwin 25.6). No cluster,
no cloud compute, no GPU use.

## 2. Electronic-structure compute

Source: `resources/compute_ledger.jsonl` and
`experiments/paper-pair/claude/compute_ledger.jsonl`. `qm/driver.py` appends
one line per job (job name, method, basis, optimisation steps, wall seconds,
CPU seconds, threads). Regenerate with `python reproduce/resources_summary.py`.

| Category | Jobs | Energy+gradient evaluations | Wall, h | CPU core-hours |
|---|---|---|---|---|
| **The 2007 paper** | | | | |
| Conformer search, structure C | 12 | 253 | 1.05 | 2.78 |
| Structure C frequencies | 1 | – | 0.53 | 0.91 |
| B3LYP/CBSB7 scans, 30° (three rotors) | 36 | 421 | 2.80 | 4.98 |
| B3LYP/CBSB7 scans, 15° (two rotors) | 48 | 524 | 4.34 | 6.71 |
| B3LYP/CBSB7 scans, 40° (two rotors) | 18 | 247 | 2.41 | 3.35 |
| Method/basis study, Table 1 (9 levels) | 200 | 2197 | 8.96 | 10.39 |
| Transition states: location and Hessians | 9 | 85 | 3.15 | 5.56 |
| Transition states: frozen-TS scan | 12 | 117 | 2.77 | 3.95 |
| Reactants of reaction B | 16 | 160 | 0.62 | 0.71 |
| Tests | 2 | 19 | 0.02 | 0.01 |
| *Subtotal* | *354* | *4023* | *26.65* | *39.35* |
| **Paper-pair experiment** | | | | |
| Červinka et al. barriers (20 rotors, 4 levels) | 549 | 2657 | 11.23 | 9.17 |
| East & Radom entropies (37 molecules) | 301 | 1054 | 1.63 | 0.98 |
| *Subtotal* | *850* | *3711* | *12.86* | *10.15* |
| **Total** | **1204** | **7734** | **39.51** | **49.51** |

Notes on reading the table:

* "Wall" is summed over jobs that ran concurrently, so it exceeds elapsed
  time. Elapsed time for all of it was under 7 hours.
* "CPU core-hours" is user plus system time of the job's process. With 10
  cores the ceiling for 7 hours is 70; the machine was close to saturated
  for most of the afternoon.
* The frequency jobs' gradient counts are not recorded (finite differences
  inside Psi4); their time is.
* Not in the ledger: one optimisation with Psi4's native optimiser that
  failed to converge in 150 iterations before the ledger existed (8.6 min
  wall on 4 threads, about 0.5 core-hours), and a few short interactive
  tests (under 0.2 core-hours in total, including a 4.5 min test of a
  constrained saddle search).
* Analysis (Fourier fits, eigenvalue problems, thermodynamics, figures) is
  negligible: all of `reproduce/run_all.sh` runs in under a minute. One
  sensitivity script was first written with a needlessly large basis and
  consumed about 1.5 core-hours before it was stopped and fixed.

For scale, the largest single calculation is a UB3LYP/CBSB7 gradient for
C4H7Cl2 (176 basis functions): about 7 s on 4 threads.

## 3. Model usage

Source: the Claude Code session transcript, summed by
`resources/token_usage.py` (it reads only the `usage` block of each assistant
message). Snapshot in `resources/token_usage.json`.

| Quantity | Value |
|---|---|
| Model | `claude-fable-5-2` |
| Assistant messages | 176 |
| Output tokens | 244,181 |
| Input tokens, uncached | 384 |
| Input tokens written to cache | 561,668 |
| Input tokens read from cache | 30,177,257 |

The cache-read figure is large because every turn re-reads the conversation
so far; it is billed at a fraction of the normal input rate. No price is
applied here: token prices change and depend on the plan, so the counts are
the durable record. The session was compacted once (context limit), which
resets the size of each subsequent cache read.

## 4. Human time

The first author wrote ten short messages, downloaded four PDFs, created the
GitHub repository and approved tool permissions. No estimate of his reading
time is made here.

## 5. Storage

| Item | Size | In the repository |
|---|---|---|
| `data/` (structures, frequencies, Hessians, scans, as JSON/text) | 3.6 MB | yes |
| `qm/runs/` (raw Psi4 outputs) | 291 MB | no (regenerable) |
| Git history | 4.6 MB | – |

## 6. Still running at the time of the snapshot

* TS B: Hessian, saddle-point search, frequencies, frozen-TS scan.
* 5° scans of the structure C rotors.
* Three constrained saddle-point searches for TS A (Fig. 4).
* Three small diagnostics for the paper-pair experiment.
