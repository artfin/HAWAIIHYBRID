#include <dlfcn.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

/* A directional unit vector gives C(0)=1 in atomic dipole units for every
 * accepted phase point, while retaining nontrivial angular dynamics. */
void dipole_lab(double *q, double out[3]) {
    out[0] = sin(q[1])*cos(q[0]);
    out[1] = sin(q[1])*sin(q[0]);
    out[2] = cos(q[1]);
}

/* This PES wrapper is used only for the deliberate propagation failure.
 * Sampling and preliminary moments see the unchanged physical PES. */
double pes_lab(double *q) {
    static double (*reference_pes)(double *) = NULL;
    if (reference_pes == NULL) {
        const char *path = getenv("HAWAII_TEST_REFERENCE_PES");
        void *handle = path ? dlopen(path, RTLD_NOW | RTLD_LOCAL) : NULL;
        reference_pes = handle ? (double (*)(double *))dlsym(handle, "pes_lab") : NULL;
        if (reference_pes == NULL) {
            fprintf(stderr, "TEST ERROR: cannot load reference PES\n");
            exit(91);
        }
    }
    return reference_pes(q);
}

void dpes_lab(double *q, double out[3]) {
    (void)q;
    static int announced = 0;
    if (!announced) {
        fprintf(stderr, "TEST: injecting NaN potential gradient\n");
        fflush(stderr);
        announced = 1;
    }
    out[0] = out[1] = out[2] = NAN;
}
