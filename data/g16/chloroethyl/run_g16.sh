#!/bin/bash
#SBATCH --job-name=chloroethyl
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --time=24:00:00
#SBATCH --output=chloroethyl.%j.out

# Written by hr1d.  Edit the module line for your cluster.
module load gaussian
export GAUSS_SCRDIR=${GAUSS_SCRDIR:-${TMPDIR:-/tmp}}
cd "${SLURM_SUBMIT_DIR:-$(dirname "$0")}"
g16 < chloroethyl_optfreq.gjf > chloroethyl_optfreq.log || exit 1
for f in chloroethyl_scan*.gjf; do
    [ -e "$f" ] || continue
    g16 < "$f" > "${f%.gjf}.log"
done
