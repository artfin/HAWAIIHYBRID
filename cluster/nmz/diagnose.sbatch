#!/bin/bash
#SBATCH --job-name=coar-nmz-diagnose
#SBATCH --partition=epyc
#SBATCH --nodes=1
#SBATCH --ntasks=128
#SBATCH --mem=32G
#SBATCH --time=00:30:00
#SBATCH --output=logs/%x-%j.out
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?}"
source cluster/nmz/cluster_env.sh
make -j8 GIT_COMMIT=88dbb1f-nmz-uncommitted GIT_BRANCH=feature/co-ar-nmz-lineshape driver.exe
export HAWAII_SEED=2100000000
TIMEFORMAT='NMZ diagnostic_wall_seconds=%R'
time mpirun -np "$SLURM_NTASKS" ./driver.exe cluster/nmz/diagnose.conf
