#!/bin/bash
# wait for the chain (TS B, 5-degree scans) to finish, then try the constrained saddle searches for Fig. 4
cd "$(dirname "$0")/.."
mkdir -p logs
source ~/miniforge3/etc/profile.d/conda.sh; conda activate hr1d
while pgrep -f "chain_after_steps|run_ts.py|run_scans.py" > /dev/null; do sleep 60; done
for ang in 60 30 90; do
  python qm/reopt_ts_point.py A $ang --threads 4 > "logs/TSA_reopt_$ang.log" 2>&1
  echo "reopt A $ang exit $? $(date)" >> logs/chain.log
done
