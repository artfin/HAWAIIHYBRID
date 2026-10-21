#include <math.h>
#include <mpi.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>

#ifndef DIPOLE_ID
#define DIPOLE_ID 1
#endif

static int rank, state;
static bool evaluated;

static void event(const char *name)
{
    char path[80];
    snprintf(path, sizeof(path), "dipole-%d-rank-%d.log", DIPOLE_ID, rank);
    FILE *stream = fopen(path, "a");
    if (stream == NULL) {
        perror(path);
        abort();
    }
    fprintf(stream, "%s\n", name);
    fclose(stream);
}

static void invalid(const char *message)
{
    fprintf(stderr, "TEST dipole %d rank %d: %s\n", DIPOLE_ID, rank, message);
    fflush(stderr);
    MPI_Abort(MPI_COMM_WORLD, 86);
    abort();
}

__attribute__((constructor)) static void loaded(void)
{
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    event("load");
#ifdef DIPOLE_NO_INIT
    state = 1;
#endif
}

#ifndef DIPOLE_NO_INIT
void dipole_init(bool log)
{
    if (state != 0) invalid("double initialization");
    event(log ? "init log=1" : "init log=0");
    state = 1;
}
#endif

void dipole_lab(double *q, double *out)
{
    if (state != 1) invalid("evaluation outside initialized lifetime");
    if (!evaluated) event("evaluate");
    evaluated = true;
    for (int k = 0; k < 3; ++k) out[k] = DIPOLE_ID * (k + 1) * exp(-q[2] * q[2] / 25.);
}

void dipole_free(void)
{
    if (state != 1) invalid("cleanup outside initialized lifetime");
    event("free");
    state = 2;
}

__attribute__((destructor)) static void unloaded(void)
{
    int finalized = 0;
    MPI_Finalized(&finalized);
    // An unbalanced dlopen reference would defer this until process exit.
    event(finalized ? "unload after MPI_Finalize" : "unload");
}
