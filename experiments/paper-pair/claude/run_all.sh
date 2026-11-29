#!/bin/bash
cd "$(dirname "$0")/../../.."
python experiments/paper-pair/claude/entropy_qm.py --list | xargs -P ${1:-2} -I{} sh -c 'nice -n 5 python experiments/paper-pair/claude/entropy_qm.py {} > experiments/paper-pair/claude/{}.log 2>&1; echo "{} exit $?" >> experiments/paper-pair/claude/all.log'
echo "K done $(date)" >> logs/chain.log
