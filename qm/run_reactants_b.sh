#!/bin/bash
# Reactants of reaction B (CH3C.HCl + CH2=CHCl -> C): optimise, frequencies,
# and the methyl-rotor scan of the 1-chloroethyl radical.
cd "$(dirname "$0")/.."
T=${1:-2}
for m in vinyl_chloride chloroethyl; do
  n=${m}_b3lyp_cbsb7
  [ -f data/structures/$n.json ] || python qm/driver.py opt $n qm/inputs/${m}_guess.json --threads $T
  [ -f data/freqs/$n.json ] || python qm/driver.py freq $n data/structures/$n.json --threads $T
done
# atoms (1-based): C1 radical, C2 methyl, Cl3, H4, H5-7 methyl -> dihedral Cl3-C1-C2-H5
python qm/driver.py scan chloroethyl_b3lyp_cbsb7_rMe_s30 data/structures/chloroethyl_b3lyp_cbsb7.json \
    --dihedral 3 1 2 5 --step 30 --threads $T
echo "reactants done $(date)" >> logs/chain.log
