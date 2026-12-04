#!/bin/bash
#SBATCH --job-name=coar-nmz-pilot
#SBATCH --partition=epyc
#SBATCH --nodes=1
#SBATCH --ntasks=128
#SBATCH --cpus-per-task=1
#SBATCH --mem=64G
#SBATCH --time=00:30:00
#SBATCH --output=logs/%x-%j.out
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?}"
source cluster/nmz/cluster_env.sh
cp cluster/nmz/Makefile.config Makefile.config
make -j8 GIT_COMMIT=88dbb1f-nmz-uncommitted GIT_BRANCH=feature/co-ar-nmz-lineshape driver.exe build/potv.so build/perm_dipole_coar.so
cc -O2 -std=c11 -DNMZ_TEST_MAIN -Isrc -I/opt/software/GSL/2.6-GCC-9.3.0/include tests/nmz/test_nmz.c build/nmz_flux.o build/nmz_response.o -L/opt/software/GSL/2.6-GCC-9.3.0/lib64 -lgsl -lgslcblas -lm -o build/nmz_controls.exe
./build/nmz_controls.exe
sha256sum driver.exe build/potv.so build/perm_dipole_coar.so > logs/binaries.sha256
export HAWAII_SEED=2026102701
TIMEFORMAT='NMZ wall_seconds=%R user_seconds=%U system_seconds=%S'
time mpirun -np "$SLURM_NTASKS" ./driver.exe cluster/nmz/pilot.conf
