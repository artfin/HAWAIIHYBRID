export PATH=/opt/software/binutils/2.40-GCCcore-12.3.0/bin:/opt/software/GCCcore/12.3.0/bin:/opt/software/OpenMPI/4.1.5-GCC-12.3.0/bin:${PATH}
export LD_LIBRARY_PATH=/opt/software/GCCcore/12.3.0/lib64:/opt/software/GSL/2.6-GCC-9.3.0/lib64:/opt/software/OpenMPI/4.1.5-GCC-12.3.0/lib64:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
