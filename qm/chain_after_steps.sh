#!/bin/bash
# Queue used on 2026-11-29: runs after the step-size scans finish.
# usage: bash qm/chain_after_steps.sh   (from the repository root, env hr1d active)
cd "$(dirname "$0")/.."
while pgrep -f "run_scans.py steps" > /dev/null; do sleep 20; done
echo "steps done $(date)" >> logs/chain.log
python qm/run_scans.py levels --workers 4 --threads 2 > logs/phase_levels.log 2>&1
echo "levels done $(date)" >> logs/chain.log
python qm/run_ts.py B --threads 4 > logs/TSB.log 2>&1
echo "TSB done $(date)" >> logs/chain.log
python qm/run_scans.py fine5 --workers 2 --threads 4 > logs/phase_fine5.log 2>&1
echo "fine5 done $(date)" >> logs/chain.log
