#include <math.h>
#include <stddef.h>
#ifndef CHANNELS
#define CHANNELS 3
#endif
#ifndef Q_SIZE
#define Q_SIZE 3
#endif
double pes_lab(double *q) { (void)q; return 0.; }
void dpes_lab(double *q, double *out) {
    (void)q;
    for (size_t k=0; k<Q_SIZE; ++k) out[k]=0.;
}
static double radial(const double *q) { return exp(-q[2]*q[2]/25.); }
void dipole_lab(double *q, double *out) {
    for (size_t k=0; k<3; ++k) out[k]=(k+1)*radial(q);
}
#ifndef OMIT_ENVELOPE
int envelope_lab(const double *q, size_t channels, double *out) {
    if (channels != CHANNELS) return 17;
    for (size_t k=0; k<channels; ++k) out[k]=(k+1)*radial(q);
#ifdef NONFINITE_ENVELOPE
    out[channels-1] = NAN;
#endif
    return 0;
}
#endif
