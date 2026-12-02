#!/bin/bash
#SBATCH --job-name=vinyl_chloride
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --time=24:00:00
#SBATCH --output=vinyl_chloride.%j.out

# Written by hr1d.  Edit the module line for your cluster.
module load gaussian
export GAUSS_SCRDIR=${GAUSS_SCRDIR:-${TMPDIR:-/tmp}}
cd "${SLURM_SUBMIT_DIR:-$(dirname "$0")}"
g16 < vinyl_chloride_optfreq.gjf > vinyl_chloride_optfreq.log || exit 1
for f in vinyl_chloride_scan*.gjf; do
    [ -e "$f" ] || continue
    g16 < "$f" > "${f%.gjf}.log"
done
