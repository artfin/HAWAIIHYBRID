#!/bin/bash
#SBATCH --job-name=coar-nmz-replay
#SBATCH --partition=epyc
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH --output=logs/%x-%j.out
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?}"
source cluster/nmz/cluster_env.sh
export HAWAII_SEED=2103351328
TIMEFORMAT='NMZ replay_wall_seconds=%R'
if time mpirun -np 1 ./driver.exe cluster/nmz/replay-original.conf > logs/replay-original-39439.log 2>&1; then
    echo 'ERROR: original limit did not reproduce the rejection'; exit 1
fi
grep 'reason=length_limit rank=0 seed=2103351328 block=4 attempt=118' logs/replay-original-39439.log
grep 'attempts=640 successful=639 failed=0 unresolved=1' logs/replay-original-39439.log
time mpirun -np 1 ./driver.exe cluster/nmz/replay-extended.conf > logs/replay-extended-39439.log 2>&1
grep 'attempts=640 successful=640 failed=0 unresolved=0' logs/replay-extended-39439.log
