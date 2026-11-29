# Example 3 — applying `hr1d` to your own molecule

1. **Optimise and compute frequencies** with any electronic-structure code.
2. **Find the rotors.** `hr1d inertia mol.xyz` lists candidate bonds;
   `hr1d inertia mol.xyz --axis i j` prints I(2,1), I(2,2), I(2,3).
   The paper (Sect. 5.4) and this reproduction use I(2,3) at the
   stationary point.
3. **Scan each rotor** (relaxed scan, 30° steps is enough — Sect. 5.3 of the
   paper, confirmed here). Save `angle_deg,energy` as CSV. With Psi4 you can
   reuse this repository's driver:

   ```bash
   python qm/driver.py scan my_scan my_structure.json --dihedral a b c d --step 30
   ```

4. **Check one rotor**: `hr1d rotor scan.csv -I <I23> -s <sigma> -T 300 1000`.
5. **Assemble a species file** (see `examples/data/species_C.json`): geometry,
   real frequencies, and for each rotor `axis`, `sigma`, the scan
   (`theta_deg`, `energy`) and the `frequency` of the harmonic mode it
   replaces. `reproduce/build_examples.py` shows one way to pick that mode
   (projection of the normal modes on the internal rotation).
6. `hr1d species species.json -T ...` gives RRHO and 1-DHR-corrected S, Cp, H.
   For rate coefficients use `hr1d.species.tst_rate(ts, [reactants], T)`.

Caveats, all discussed in the paper: the rotors are treated as uncoupled; the
reduced moment is taken at one geometry although it changes along the scan;
and the scan must start from the lowest conformer, or a lower one found
during the scan must be re-optimised and used as the new reference.
