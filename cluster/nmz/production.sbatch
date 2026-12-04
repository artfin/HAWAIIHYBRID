#!/bin/bash
#SBATCH --job-name=coar-nmz-campaign
#SBATCH --partition=epyc
#SBATCH --nodes=1
#SBATCH --ntasks=128
#SBATCH --cpus-per-task=1
#SBATCH --mem=96G
#SBATCH --time=24:00:00
#SBATCH --output=logs/%x-%j.out
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?}"
source cluster/nmz/cluster_env.sh
cp cluster/nmz/Makefile.config Makefile.config
make -j8 GIT_COMMIT=88dbb1f-nmz-uncommitted GIT_BRANCH=feature/co-ar-nmz-lineshape driver.exe build/potv.so build/perm_dipole_coar.so
sha256sum driver.exe build/potv.so build/perm_dipole_coar.so > "logs/binaries-${SLURM_JOB_ID}.sha256"
TIMEFORMAT='NMZ wall_seconds=%R user_seconds=%U system_seconds=%S'
manifest=${1:-cluster/nmz/campaign.list}
expected=$(awk 'NF && $1 !~ /^#/ {n++} END {print n+0}' "$manifest")
[[ "$expected" -gt 0 ]] || { echo 'Empty campaign manifest'; exit 1; }
completed=0
# Keep the manifest separate from MPI stdin: launchers may read stdin to EOF.
while read -r case_name case_seed trajectory_config processing_config <&3; do
    [[ -z "$case_name" || "$case_name" == \#* ]] && continue
    # Never overwrite a previous ensemble or silently reuse its output.
    [[ ! -e "run_${case_name}/connected.nmz" ]] || { echo "Existing ensemble: $case_name"; exit 1; }
    export HAWAII_SEED="$case_seed"
    printf 'START %s %s\n' "$case_name" "$(date -Is)"
    { time mpirun -np "$SLURM_NTASKS" ./driver.exe "$trajectory_config" < /dev/null; } > "logs/${case_name}-${SLURM_JOB_ID}.log" 2>&1
    { time mpirun -np 1 ./driver.exe "$processing_config" < /dev/null; } > "logs/${case_name}-processing-${SLURM_JOB_ID}.log" 2>&1
    printf 'COMPLETE %s %s\n' "$case_name" "$(date -Is)"
    completed=$((completed+1))
done 3< "$manifest"
[[ "$completed" -eq "$expected" ]] || { echo "Incomplete campaign: $completed of $expected"; exit 1; }
printf 'CAMPAIGN_FINISHED completed=%s expected=%s\n' "$completed" "$expected"
