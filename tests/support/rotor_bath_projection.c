#include <math.h>
#include <mpi.h>
#include <stdbool.h>
#include <stdio.h>

static FILE *samples;

/** @brief Open a private sample record for the MPI correlation regression. */
void dipole_init(bool log) {
    (void)log;
    int rank;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    char path[64];
    snprintf(path, sizeof(path), "rotor-projection-rank-%d.dat", rank);
    samples = fopen(path, "w");
    if (!samples) MPI_Abort(MPI_COMM_WORLD, 86);
}

/** @brief Record one Cartesian projection of the rotor axis to vary the zero-lag weights. */
void dipole_lab(double *q, double out[3]) {
    out[0] = cos(q[4]);
    out[1] = out[2] = 0.;
    if (fprintf(samples, "%.17g\n", out[0]) < 0) MPI_Abort(MPI_COMM_WORLD, 86);
}

/** @brief Flush the private sample record before the regression reads it. */
void dipole_free(void) {
    if (fclose(samples) != 0) MPI_Abort(MPI_COMM_WORLD, 86);
}
