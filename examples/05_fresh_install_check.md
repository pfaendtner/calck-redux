# A check of a fresh installation

This is an addendum, added on 28 December 2026 for clarity. It is the
sequence the first author ran himself after version 0.4.0 was released, to
see whether someone starting with nothing could install and use the code.
It was written after the independent review ended and was not part of it.

It takes about a quarter of an hour, most of it the tests and the Psi4
example. Every step runs on a laptop; none needs Gaussian.

## Steps

Use a directory that holds no earlier clone, and an environment name that
does not exist yet (the name `hr1d-fresh` below is only an example).

```bash
git clone https://github.com/pfaendtner/calck-redux.git
```

```bash
cd calck-redux
```

```bash
conda env create -f environment.yml -n hr1d-fresh
```

```bash
conda activate hr1d-fresh
```

1. The package is installed and is the version you expect:

   ```bash
   python -c "import hr1d; print(hr1d.__version__)"
   ```

   Prints `0.4.0`.

2. The tests:

   ```bash
   pytest -q
   ```

   A few minutes; the last line should read `924 passed, 31 skipped`. The
   skipped tests read Gaussian log files that are not in the repository.

3. A stored example, reaction B of the paper at 298.15 K:

   ```bash
   hr1d reaction examples/data/reaction_B.json -T 298.15 --species
   ```

   The reaction line should read ΔH = −18.634 and ΔG = −6.985 kcal/mol,
   ΔS = −39.072 cal/mol/K.

4. Rebuild every table and figure from the stored data (no quantum
   chemistry is run):

   ```bash
   bash reproduce/run_all.sh
   ```

5. Step 3 again. The numbers must be the same. (In versions up to 0.2.0
   they were not: the rebuild removed an energy from the example. See
   `AUDIT.md`, finding F1.)

6. What a new calculation would do, without starting it:

   ```bash
   hr1d rxn "CCO>>C=C.O" --backend psi4 --method b3lyp --basis "6-31G(d)" --lib lib_check --species -T 298.15 600 --plan
   ```

7. The same without `--plan`. This starts Psi4 at once and takes a few
   minutes: ethanol to ethene and water, from SMILES to thermochemistry.

   ```bash
   hr1d rxn "CCO>>C=C.O" --backend psi4 --method b3lyp --basis "6-31G(d)" --lib lib_check --species -T 298.15 600
   ```

8. Step 7 again. No calculation should start: the species are read
   from `lib_check`.

Pass on any warning the commands print; they are meant for the user.

## What happened when this was first run

On the tag `v0.4.0` the third command above failed at its last line
(`ERROR: Invalid requirement: -e . --no-deps`): the conda packages were
installed and `hr1d` was not. After `pip install -e . --no-deps` in the
clone, the first author reported that every step worked. `environment.yml`
on `main` has been corrected since, and he reports that a fresh
installation with the corrected file works. His terminal output was not
kept, so the repository holds no evidence file for either run
(`PROGRESS.md`, 28 December 2026). Tested on macOS on Apple silicon only.

This check shows that the release can be installed and used as described.
It does not check the comparisons with the 2007 paper.
