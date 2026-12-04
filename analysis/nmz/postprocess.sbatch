#!/bin/bash
#SBATCH --job-name=coar-nmz-analysis
#SBATCH --partition=epyc
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=4G
#SBATCH --time=02:00:00
#SBATCH --output=logs/%x-%j.out
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?}"
source cluster/nmz/cluster_env.sh
gcc -std=c11 -O2 -Isrc analysis/nmz/campaign_stats.c src/nmz_flux.c -lm -o analysis_39443/campaign_stats.exe
sha256sum analysis/nmz/campaign_stats.c src/nmz.h src/nmz_response.c src/nmz_flux.c analysis_39443/campaign_stats.exe > analysis_39443/analysis-code.sha256
while read -r name seed conf processing <&3; do
    [[ "$name" == nmz_baseline_full_retry1 ]] && continue
    tail_begin=96
    [[ "$name" == nmz_longlag_retry1 || "$name" == nmz_finelag_retry1 ]] && tail_begin=192
    output="analysis_39443/statistics/$name"
    mkdir -p "$output"
    printf 'START %s %s\n' "$name" "$(date -Is)"
    analysis_39443/campaign_stats.exe "run_$name/connected.nmz" "$tail_begin" "$output" 0 < /dev/null
    printf 'COMPLETE %s %s\n' "$name" "$(date -Is)"
done 3< cluster/nmz/recovery.list
mkdir -p analysis_39443/extras
analysis_39443/campaign_stats.exe run_nmz_baseline_check_retry1/connected.nmz 96 analysis_39443/extras 1 < /dev/null
printf 'ANALYSIS_COMPLETE %s\n' "$(date -Is)"
