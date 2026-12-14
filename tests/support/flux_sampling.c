#include "hawaii.h"

#include <fenv.h>
#include <float.h>

/** @brief Verify exponential collision waiting times across the range of double. */
int test_flux_sampling(int argc, char **argv) {
    UNUSED(argc);
    UNUSED(argv);

    const uint32_t seed = 314159;
    mt_seed32(seed);
    const double uniform = generate_open_uniform();

    mt_seed32(seed);
    if (generate_exponential_wait(0.) != 0.) {
        fprintf(stderr, "Zero mean must disable the exponential wait\n");
        return 1;
    }

    const double mean = 3.5;
    const double wait = generate_exponential_wait(mean);
    const double probability = -expm1(-wait / mean);
    if (!(fabs(probability - uniform) <= 8. * DBL_EPSILON)) {
        fprintf(stderr, "Exponential CDF %.17g differs from the seeded draw %.17g\n", probability,
                uniform);
        return 1;
    }

    mt_seed32(seed);
    const int invalid_wait_flags = FE_OVERFLOW | FE_DIVBYZERO | FE_INVALID;
    feclearexcept(invalid_wait_flags);
    bool saturated = false;
    for (int i = 0; i < 256; ++i) {
        const double extreme_wait = generate_exponential_wait(DBL_MAX);
        if (!(extreme_wait > 0.) || !isfinite(extreme_wait)) {
            fprintf(stderr, "The wait at DBL_MAX must stay finite and positive\n");
            return 1;
        }
        saturated |= extreme_wait == DBL_MAX;

        const double tiny_wait = generate_exponential_wait(DBL_TRUE_MIN);
        if (!(tiny_wait > 0.) || !isfinite(tiny_wait)) {
            fprintf(stderr, "The wait at DBL_TRUE_MIN must stay finite and positive\n");
            return 1;
        }
    }
    if (!saturated || fetestexcept(invalid_wait_flags)) {
        fprintf(stderr, "Unrepresentable exponential waits must saturate without overflow\n");
        return 1;
    }

    return 0;
}
