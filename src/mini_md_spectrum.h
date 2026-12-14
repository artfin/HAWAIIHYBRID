#ifndef MINI_MD_SPECTRUM_H_
#define MINI_MD_SPECTRUM_H_

#include <stdbool.h>
#include <stddef.h>
#include <stdio.h>

#define MINI_MD_SPECTRAL_BLOCKS_FILENAME "rotor-bath-blocks.bin"

/** @brief Count independent jackknife groups with at least two histories per group. */
size_t mini_md_spectral_block_count(size_t histories);

/** @brief Return the owned path for the run's aggregate block sums. */
char *mini_md_spectral_block_path(const char *directory);

/** @brief Write the versioned header of a block-major binary correlation-sum file. */
bool mini_md_write_spectral_block_header(FILE *file, size_t histories, size_t lags, double step,
                                         double temperature, double inertia, double distortion);

/** @brief Write the usable checkpoint groups from the planned round-robin accumulators. */
bool mini_md_write_spectral_block_data(FILE *file, size_t histories, size_t lags,
                                       double *const *groups, size_t planned_groups);

/** @brief Compute one-sided dipole density and rotational widths, with block errors if present. */
bool mini_md_process_spectrum(const char *input_path, const char *spectrum_path,
                              const char *width_path, double upper_wavenumber, size_t max_j);

#endif
