#!/bin/bash
# TS B lower rotamer: relocate, scan, then three re-optimised saddle points.
cd "$(dirname "$0")/.."
mkdir -p logs
source ~/miniforge3/etc/profile.d/conda.sh; conda activate hr1d
python qm/run_tsb_rotamer.py --threads 8 > logs/TSB2.log 2>&1
echo "TSB2 exit $? $(date)" >> logs/chain.log
for ang in 90 180 270; do
  python qm/reopt_ts_point.py B2 $ang --threads 8 > logs/TSB2_reopt_$ang.log 2>&1
  echo "reopt B2 $ang exit $? $(date)" >> logs/chain.log
done
