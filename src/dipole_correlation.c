#include "dipole_correlation.h"

#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include <gsl/gsl_errno.h>
#include <gsl/gsl_fft_halfcomplex.h>
#include <gsl/gsl_fft_real.h>

/**
 * @brief Multiply a GSL radix-2 real spectrum by a conjugate spectrum in place.
 *
 * The packed imaginary part at frequency k is stored at length-k. Coincident
 * inputs produce the one-sided powers used by flux-based. Length is a power of two
 * and is at least two.
 */
void multiply_real_fft_by_conjugate(double *spectrum, const double *reference, size_t length) {
    spectrum[0] *= reference[0];
    spectrum[length / 2] *= reference[length / 2];
    for (size_t k = 1; k < length / 2; ++k) {
        const size_t imag = length - k;
        const double real_part = spectrum[k] * reference[k] + spectrum[imag] * reference[imag];
        spectrum[imag] = spectrum[imag] * reference[k] - spectrum[k] * reference[imag];
        spectrum[k] = real_part;
    }
}

/**
 * @brief Add the fixed-origin Cartesian dipole sums from one rotor-bath history.
 *
 * Every lag from zero to lags-1 uses the first samples-lags+1 origins. For
 * this range of positive shifts the last origin plus the lag is inside the
 * history, so padding to the next power of two covering the history suffices.
 * The zero-lag sum is computed directly in squared atomic dipole units.
 * @return Whether all requested sums were added successfully.
 */
bool accumulate_dipole_autocorrelation_sums(const CartesianDipole *dipoles, size_t samples,
                                            double *lag_sums, size_t lags) {
    if (lags == 0 || lags > samples) return false;

    size_t nfft = 2;
    while (nfft < samples && nfft <= SIZE_MAX / 2) {
        nfft *= 2;
    }
    if (nfft < samples || nfft > SIZE_MAX / 3 / sizeof(double)) return false;

    double *const workspace = calloc(3 * nfft, sizeof(double));
    if (!workspace) return false;

    double *const delayed = workspace;
    double *const starting = workspace + nfft;
    double *const cross_spectrum = workspace + 2 * nfft;
    const size_t origins = samples - lags + 1;
    double zero_lag = 0.;
    bool result = false;
    for (size_t component = 0; component < 3; ++component) {
        for (size_t i = 0; i < samples; ++i) {
            delayed[i] = dipoles[i].component[component];
        }
        for (size_t i = 0; i < origins; ++i) {
            zero_lag += delayed[i] * delayed[i];
        }
        memcpy(starting, delayed, origins * sizeof(double));
        memset(starting + origins, 0, (nfft - origins) * sizeof(double));
        memset(delayed + samples, 0, (nfft - samples) * sizeof(double));
        if (gsl_fft_real_radix2_transform(starting, 1, nfft) != GSL_SUCCESS ||
            gsl_fft_real_radix2_transform(delayed, 1, nfft) != GSL_SUCCESS) {
            goto done;
        }
        multiply_real_fft_by_conjugate(delayed, starting, nfft);
        for (size_t i = 0; i < nfft; ++i) {
            cross_spectrum[i] += delayed[i];
        }
    }

    if (gsl_fft_halfcomplex_radix2_inverse(cross_spectrum, 1, nfft) != GSL_SUCCESS) {
        goto done;
    }
    cross_spectrum[0] = zero_lag;
    for (size_t lag = 0; lag < lags; ++lag) {
        cross_spectrum[lag] += lag_sums[lag];
        if (!isfinite(cross_spectrum[lag])) goto done;
    }
    memcpy(lag_sums, cross_spectrum, lags * sizeof(double));
    result = true;

done:
    free(workspace);
    return result;
}

/**
 * @brief Normalize pooled rotor-bath dipole sums by their shared zero-lag value.
 *
 * The resulting correlation is dimensionless and starts at one. The caller
 * supplies an accumulator over completed histories.
 */
bool normalize_correlation_by_zero_lag(double *lag_sums, size_t lags) {
    if (lags == 0 || !(lag_sums[0] > 0.) || !isfinite(lag_sums[0])) return false;
    const double zero_lag = lag_sums[0];
    for (size_t lag = 0; lag < lags; ++lag) {
        lag_sums[lag] /= zero_lag;
        if (!isfinite(lag_sums[lag])) return false;
    }
    return true;
}
