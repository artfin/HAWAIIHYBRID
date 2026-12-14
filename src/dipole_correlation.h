#ifndef DIPOLE_CORRELATION_H_
#define DIPOLE_CORRELATION_H_

#include <stdbool.h>
#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
    double component[3];
} CartesianDipole;

void multiply_real_fft_by_conjugate(double *spectrum, const double *reference, size_t length);
bool accumulate_dipole_autocorrelation_sums(const CartesianDipole *dipoles, size_t samples,
                                            double *lag_sums, size_t lags);
bool normalize_correlation_by_zero_lag(double *lag_sums, size_t lags);

#ifdef __cplusplus
}
#endif

#endif
