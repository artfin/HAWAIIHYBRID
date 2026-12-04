#ifndef HAWAII_NMZ_H
#define HAWAII_NMZ_H
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <complex.h>
/* Internal atomic-unit connected scattering response. Row = later channel,
 * column = origin channel; channel 0 static, 1..K positive, K+1..2K conjugate.
 * q stores raw flux-weighted origin integrals, NOT sample-normalized CFnc. */
typedef double _Complex NmzComplex;
typedef struct {
    double t, angular_momentum, inertia;
    int requantized;
    NmzComplex d[3];
} NmzSample;
typedef struct {
    size_t count, capacity;
    NmzSample *samples;
} NmzHistory;
typedef struct {
    size_t kmax, channels, lags, blocks;
    double dt, temperature, radius, escape_radius;
    double *omega, *population, *s0;
    NmzComplex *q, *s1;
    /* attempted, successful, failed, unresolved, overflow samples, transfers */
    uint64_t *counts, *incoming, *outgoing;
    double *flux, *residence, *balance, *occupancy;
    char provenance[2048];
} NmzCorrelation;
typedef struct {
    NmzCorrelation *correlation;
    size_t tail_begin;
    /* Per block + pooled estimate; polynomial diagonal, harmonic off diagonal. */
    NmzComplex *c0, *c1;
    double *tail_rms;
} NmzMemory;
typedef struct {
    size_t points, blocks, channel;
    int matrix, impact;
    double density, epsilon, binary_occupancy;
    uint64_t incoming, outgoing;
    double *frequency, *value, *stderr, *replicates;
    NmzComplex *memory;
    double peak, left, right, area, minimum;
    double peak_stderr, left_stderr, right_stderr;
} NmzSpectrum;
NmzCorrelation *nmz_create(size_t kmax,size_t lags,size_t blocks,double dt);
void nmz_free(NmzCorrelation *c);
NmzCorrelation *nmz_clone(const NmzCorrelation *c);
void nmz_history_free(NmzHistory *h);
int nmz_history_add(NmzHistory *h,double t,const double dipole[3],const double angular[3],double inertia,int req);
/* Accumulate one complete trajectory; count attempted/failed outside this call. */
int nmz_accumulate(NmzCorrelation *c,size_t block,const NmzHistory *h,double flux,int triangular);
int nmz_write(FILE *f,const NmzCorrelation *c);
NmzCorrelation *nmz_read(FILE *f);
NmzMemory *nmz_memory(const NmzCorrelation *c,size_t tail_begin);
void nmz_memory_free(NmzMemory *m);
NmzComplex nmz_sigma(const NmzMemory *m,size_t estimate,size_t row,size_t col,NmzComplex z,double reference);
NmzSpectrum *nmz_spectrum(const NmzMemory *m,size_t channel,double pressure_bar,double lo_cm,double hi_cm,size_t points,double epsilon_cm,int impact,int matrix);
void nmz_spectrum_free(NmzSpectrum *s);
int nmz_spectrum_write(FILE *f,const NmzSpectrum *s);
int nmz_memory_write(FILE *f,const NmzMemory *m);
/* General ordered static normalization and resolvent, also used in controls. */
int nmz_inverse(size_t n,const NmzComplex *a,NmzComplex *inverse);
int nmz_static_normalize(size_t n,const NmzComplex *c1,const NmzComplex *f0,const NmzComplex *s1,const NmzComplex *s0,NmzComplex *f1);
double nmz_density(double pressure_bar,double temperature);
double nmz_frequency_jacobian(void);
#endif
