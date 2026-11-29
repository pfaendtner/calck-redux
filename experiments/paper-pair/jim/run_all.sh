#!/bin/bash
# Run the barrier pipeline for every rotor in the subset, N at a time.
# usage: bash experiments/paper-pair/jim/run_all.sh [N=3]
cd "$(dirname "$0")/../../.."
mkdir -p logs
python experiments/paper-pair/jim/barriers.py --list | \
  xargs -P ${1:-3} -I{} sh -c 'python experiments/paper-pair/jim/barriers.py {} --threads 1 > logs/J_{}.log 2>&1; echo "{} exit $?" >> logs/J_all.log'
echo "jim barriers done $(date)" >> logs/chain.log
