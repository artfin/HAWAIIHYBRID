#include <math.h>
#include <mpi.h>
#include <stdbool.h>
#include <stddef.h>
#include <stdio.h>
#include <stdlib.h>

static int rank;
static bool initialized, evaluated;

// Separate files avoid interleaving events from different MPI processes.
static void event(const char *name)
{
    char path[64];
    snprintf(path, sizeof(path), "envelope-lifecycle-%d.log", rank);
    FILE *stream = fopen(path, "a");
    if (stream == NULL) {
        perror(path);
        abort();
    }
    fprintf(stream, "%s\n", name);
    fclose(stream);
}

__attribute__((constructor)) static void loaded(void)
{
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    event("load");
}

void envelope_init(bool log)
{
    event(log ? "init log=1" : "init log=0");
    initialized = true;
}

int envelope_lab(const double *q, size_t channels, double *out)
{
    if (!initialized || channels != 3) return 73;
    if (!evaluated) event("evaluate");
    evaluated = true;
    for (size_t k = 0; k < channels; ++k) out[k] = (k + 1) * exp(-q[2] * q[2] / 25.);
    return 0;
}

void envelope_free(void)
{
    event("free");
    initialized = false;
}

__attribute__((destructor)) static void unloaded(void)
{
    event("unload");
}
