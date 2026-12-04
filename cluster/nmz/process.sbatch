#!/bin/bash
#SBATCH --job-name=coar-nmz-process
#SBATCH --partition=epyc
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH --output=logs/%x-%j.out
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?}"
source cluster/nmz/cluster_env.sh
TIMEFORMAT='NMZ processing_wall_seconds=%R'
time mpirun -np 1 ./driver.exe "$1"
