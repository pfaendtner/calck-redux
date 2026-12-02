#!/bin/bash
# Regenerate every table and figure in results/ from the data in data/.
# usage: bash reproduce/run_all.sh   (conda env hr1d active)
set -e
cd "$(dirname "$0")"
for s in fig8_entropy_vs_inertia table2_harmonic_reference grid_convergence \
         table2_fig6_step_size fig7_table3_inertia table1_fig5_methods \
         fig4_frozen_ts si_fourier_check gaussian_check build_examples resources_summary; do
    echo "== $s"
    python $s.py > /dev/null
done
echo "done: see results/figures and results/tables"
