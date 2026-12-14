#define _GNU_SOURCE
#include "mini_md_spectrum.h"
#include "file_utils.h"
#include "hawaii.h"

#include <float.h>
#include <gsl/gsl_fft_real.h>
#include <stdint.h>
#include <unistd.h>

enum { MAX_BLOCKS = 16, MIN_FFT_LENGTH = 1 << 19 };
static const char block_magic[] = "# HAWAIIHYBRID ROTOR_BATH_BLOCK_SUMS 1\n";
static const uint32_t byte_order = UINT32_C(0x01020304);

typedef struct {
    size_t histories, lags, blocks;
    double step, temperature, inertia, distortion;
    double *sums;
} RotorBathCorrelation;

typedef struct {
    size_t length, frequencies;
    double step_cm, frequency_step;
    double *fft, *weights;
} CosineTransform;

typedef struct {
    double position, height, width;
    size_t peak;
} LineProfile;

typedef struct {
    double weight, mean, m2;
    size_t count;
} WeightedJackknife;

typedef struct {
    double center;
    LineProfile full;
    WeightedJackknife error;
} LineResult;

size_t mini_md_spectral_block_count(size_t histories) {
    if (histories < 4) return 0;
    return histories / 2 < MAX_BLOCKS ? histories / 2 : MAX_BLOCKS;
}

char *mini_md_spectral_block_path(const char *directory) {
    char *path = NULL;
    if (asprintf(&path, "%s/%s", directory ? directory : ".", MINI_MD_SPECTRAL_BLOCKS_FILENAME) < 0)
        hawaii_fatal("Cannot allocate rotor-bath block output path");
    return path;
}

bool mini_md_write_spectral_block_header(FILE *file, size_t histories, size_t lags, double step,
                                         double temperature, double inertia, double distortion) {
    const size_t blocks = mini_md_spectral_block_count(histories);
    return fprintf(file, "%s%zu %zu %zu %.17g %.17g %.17g %.17g\n", block_magic, histories, lags,
                   blocks, step, temperature, inertia, distortion) >= 0 &&
           fwrite(&byte_order, sizeof(byte_order), 1, file) == 1;
}

/**
 * @brief Pool incomplete groups for early checkpoints without retaining individual histories.
 *
 * The occupied groups are a prefix of the round-robin assignment. Until there
 * are two histories in each planned group, keep the filled pairs and combine
 * the remaining singletons. Fold a trailing singleton into the last group.
 */
bool mini_md_write_spectral_block_data(FILE *file, size_t histories, size_t lags,
                                       double *const *groups, size_t planned_groups) {
    const size_t count = mini_md_spectral_block_count(histories);
    if (!count) return true;
    if (count > planned_groups || lags > SIZE_MAX / sizeof(double)) return false;
    const size_t occupied = histories < planned_groups ? histories : planned_groups;
    const size_t paired = histories >= 2 * planned_groups ? planned_groups
                          : histories > planned_groups    ? histories - planned_groups
                                                          : 0;
    double *merged = count < planned_groups ? malloc(lags * sizeof(*merged)) : NULL;
    if (count < planned_groups && !merged) return false;
    bool success = true;
    for (size_t group = 0; success && group < count; ++group) {
        const size_t first = group < paired ? group : paired + 2 * (group - paired);
        const size_t end = group + 1 == count ? occupied : first + (group < paired ? 1 : 2);
        const double *sums = groups[first];
        if (end > first + 1) {
            memcpy(merged, sums, lags * sizeof(*merged));
            for (size_t source = first + 1; source < end; ++source) {
                for (size_t lag = 0; lag < lags; ++lag) {
                    merged[lag] += groups[source][lag];
                }
            }
            sums = merged;
        }
        success = sums[0] > 0. && fwrite(sums, sizeof(*sums), lags, file) == lags;
    }
    free(merged);
    return success;
}

/** @brief Load and validate a block-major table of unnormalized dipole lag sums. */
static bool read_blocks(FILE *file, RotorBathCorrelation *input) {
    char header[512];
    uint32_t order = 0;
    if (!fgets(header, sizeof(header), file) ||
        sscanf(header, "%zu %zu %zu %lf %lf %lf %lf", &input->histories, &input->lags,
               &input->blocks, &input->step, &input->temperature, &input->inertia,
               &input->distortion) != 7 ||
        fread(&order, sizeof(order), 1, file) != 1 || order != byte_order || input->blocks < 2 ||
        input->blocks > MAX_BLOCKS || input->histories / 2 < input->blocks || input->lags < 2 ||
        input->lags > SIZE_MAX / sizeof(double) / input->blocks)
        return false;

    const size_t size = input->lags * input->blocks;
    input->sums = malloc(size * sizeof(*input->sums));
    if (!input->sums) return false;
    if (fread(input->sums, sizeof(*input->sums), size, file) != size || fgetc(file) != EOF ||
        ferror(file))
        return false;
    for (size_t j = 0; j < input->blocks; ++j) {
        if (!(input->sums[j * input->lags] > 0.)) return false;
    }
    for (size_t i = 0; i < size; ++i) {
        if (!isfinite(input->sums[i])) return false;
    }
    return true;
}

/** @brief Read the ordinary two-column rotor-bath CF and validate its exact time grid. */
static bool read_pooled_cf(const char *path, RotorBathCorrelation *input) {
    CFnc cf = {0};
    String_Builder header = {0};
    const bool read = read_correlation_function(path, &header, &cf);
    const char *metadata = header.items ? strstr(header.items, "# ROTOR_BATH_GRID ") : NULL;
    const char *length =
        header.items ? strstr(header.items, "# MAXIMUM TRAJECTORY LENGTH: ") : NULL;
    size_t expected_lags = 0;
    bool valid = read && metadata &&
                 sscanf(metadata, "# ROTOR_BATH_GRID %lf %lf %lf %lf", &input->step,
                        &input->inertia, &input->distortion, &input->temperature) == 4 &&
                 length &&
                 sscanf(length, "# MAXIMUM TRAJECTORY LENGTH: %zu", &expected_lags) == 1 &&
                 cf.len == expected_lags && isfinite(input->step) && input->step > 0. &&
                 cf.len >= 2 && cf.ntraj >= 1. && cf.ntraj < (double)SIZE_MAX && cf.data[0] == 1.;
    for (size_t i = 0; valid && i < cf.len; ++i) {
        const double time = input->step * i;
        valid = isfinite(time) && isfinite(cf.t[i]) && isfinite(cf.data[i]) &&
                fabs(cf.t[i] - time) <= 8. * DBL_EPSILON * fabs(time);
    }
    if (valid) {
        input->histories = (size_t)cf.ntraj;
        input->lags = cf.len;
        input->sums = cf.data;
        cf.data = NULL;
    }
    free_cfnc(cf);
    sb_free(&header);
    return valid;
}

/** @brief Select between the aggregate block file and the standard pooled rotor-bath CF. */
static bool read_spectrum_input(const char *path, RotorBathCorrelation *input) {
    FILE *file = fopen(path, "rb");
    if (!file) return false;
    char line[128];
    const bool header = fgets(line, sizeof(line), file) && line[0] == '#';
    const bool binary = header && strcmp(line, block_magic) == 0;
    const bool valid_blocks = binary && read_blocks(file, input);
    const bool closed = fclose(file) == 0;
    const bool read = closed && header && (binary ? valid_blocks : read_pooled_cf(path, input));
    return read && isfinite(input->step) && input->step > 0. && isfinite(input->inertia) &&
           input->inertia > 0. && isfinite(input->temperature) && input->temperature > 0. &&
           isfinite(input->distortion);
}

/** @brief Prepare the one-sided frequency grid and the fixed cosine tail window. */
static bool prepare_transform(CosineTransform *transform, size_t lags, double step, double upper) {
    size_t length = MIN_FFT_LENGTH;
    while (length / 2 < lags - 1) {
        if (length > SIZE_MAX / 2) return false;
        length *= 2;
    }
    if (length > SIZE_MAX / sizeof(double)) return false;
    const double step_cm = step * ATU * LightSpeed_cm;
    const double frequency_step = 1. / (step_cm * (double)length);
    if (!(frequency_step > 0.) || !isfinite(frequency_step) || !isfinite(step_cm)) return false;
    const size_t highest =
        upper / frequency_step < length / 2 ? (size_t)floor(upper / frequency_step) : length / 2;
    *transform = (CosineTransform){.length = length,
                                   .frequencies = highest + 1,
                                   .step_cm = step_cm,
                                   .frequency_step = frequency_step,
                                   .fft = malloc(length * sizeof(double)),
                                   .weights = malloc(lags * sizeof(double))};
    if (!transform->fft || !transform->weights) return false;
    transform->weights[0] = 0.5;
    for (size_t i = 1; i < lags; ++i) {
        const double fraction = (double)i / (double)(lags - 1);
        transform->weights[i] =
            fraction <= 0.75 ? 1. : 0.5 * (1. + cos(M_PI * (4. * fraction - 3.)));
    }
    return true;
}

/** @brief Transform the windowed linear interpolant into one-sided density in cm. */
static bool transform_lags(CosineTransform *transform, const double *sums, size_t lags) {
    const double scale = 4. * transform->step_cm / sums[0];
    if (!(scale > 0.) || !isfinite(scale)) return false;
    for (size_t i = 0; i < lags; ++i) {
        transform->fft[i] = transform->weights[i] * sums[i];
    }
    memset(transform->fft + lags, 0, (transform->length - lags) * sizeof(double));
    if (gsl_fft_real_radix2_transform(transform->fft, 1, transform->length) != 0) return false;
    for (size_t i = 0; i < transform->frequencies; ++i) {
        const double angle = M_PI * (double)i / (double)transform->length;
        const double sinc = i ? sin(angle) / angle : 1.;
        transform->fft[i] *= scale * sinc * sinc;
        if (!isfinite(transform->fft[i])) return false;
    }
    return true;
}

/** @brief Sort doubles for a robust estimate of the sideband background. */
static int compare_doubles(const void *first, const void *second) {
    const double a = *(const double *)first, b = *(const double *)second;
    return (a > b) - (a < b);
}

/** @brief Take the median on a contiguous frequency interval. */
static double spectral_median(const double *source, size_t count, double *scratch) {
    memcpy(scratch, source, count * sizeof(*scratch));
    qsort(scratch, count, sizeof(*scratch), compare_doubles);
    return 0.5 * scratch[(count - 1) / 2] + 0.5 * scratch[count / 2];
}

/** @brief Linearly interpolate a half-height crossing between consecutive bins. */
static double crossing(double step, size_t bin, double a, double b, double level) {
    return ((double)bin + (a == b ? 0.5 : (level - a) / (b - a))) * step;
}

/** @brief Find the peak and half-height crossings above a linear sideband background. */
static LineProfile fit_line(const double *spectrum, size_t count, double step, double center,
                            double *scratch) {
    const LineProfile missing = {.position = NAN, .height = NAN, .width = NAN};
    if (!isfinite(center) || center < 1.9 || center + 1.9 > (count - 1) * step) return missing;
    const size_t first = (size_t)ceil((center - 1.9) / step);
    const size_t left_end = (size_t)floor((center - 1.55) / step);
    const size_t right_start = (size_t)ceil((center + 1.55) / step);
    const size_t last = (size_t)floor((center + 1.9) / step);
    if (first > left_end || right_start > last) return missing;
    const double left = spectral_median(spectrum + first, left_end - first + 1, scratch);
    const double right = spectral_median(spectrum + right_start, last - right_start + 1, scratch);
    const double left_middle = 0.5 * ((double)first + left_end);
    const double right_middle = 0.5 * ((double)right_start + last);
    const double slope = (right - left) / (right_middle - left_middle);
    const size_t search_start = (size_t)ceil((center - 0.30) / step);
    const size_t search_end = (size_t)floor((center + 0.30) / step);
    if (search_start > search_end || search_start <= first || search_end >= last) return missing;
    size_t peak = search_start - first;
    for (size_t i = first; i <= last; ++i) {
        const size_t k = i - first;
        scratch[k] = spectrum[i] - left - slope * ((double)i - left_middle);
        if (i >= search_start && i <= search_end && scratch[k] > scratch[peak]) peak = k;
    }
    const double before = scratch[peak - 1], middle = scratch[peak], after = scratch[peak + 1];
    const double bend = before - 2. * middle + after;
    if (!(bend < 0.)) return missing;
    const double offset = (before - after) / (2. * bend);
    const double height = middle - 0.5 * bend * offset * offset;
    if (!(height > 0.) || fabs(offset) > 1.) return missing;
    LineProfile result = {.position = ((double)(first + peak) + offset) * step,
                          .height = height,
                          .width = NAN,
                          .peak = first + peak};
    const double half = 0.5 * height;
    if (middle <= half) return result;
    size_t lo = peak, hi = peak;
    while (lo > 0 && scratch[lo] > half) {
        --lo;
    }
    while (hi < last - first && scratch[hi] > half) {
        ++hi;
    }
    if (scratch[lo] > half || scratch[hi] > half) return result;
    const double xmin = crossing(step, first + lo, scratch[lo], scratch[lo + 1], half);
    const double xmax = crossing(step, first + hi - 1, scratch[hi - 1], scratch[hi], half);
    result.width = 0.5 * (xmax - xmin);
    return result;
}

/** @brief Accumulate a weighted jackknife pseudovalue without storing replicate spectra. */
static void accumulate_pseudovalue(WeightedJackknife *error, double value, double weight) {
    const double delta = value - error->mean;
    error->weight += weight;
    error->mean += weight / error->weight * delta;
    error->m2 += weight * delta * (value - error->mean);
    ++error->count;
}

/** @brief Publish the total spectrum and widths with errors from the available block replicates. */
static bool write_spectrum_tables(const char *spectrum_path, const char *width_path,
                                  const RotorBathCorrelation *input, const CosineTransform *grid,
                                  const double *spectrum, const double *variance,
                                  const LineResult *lines, size_t max_j) {
    char *spectrum_temp = NULL, *width_temp = NULL;
    FILE *sf = file_open_temporary_output(spectrum_path, &spectrum_temp);
    FILE *widths = sf ? file_open_temporary_output(width_path, &width_temp) : NULL;
    bool success = sf && widths;
    const size_t blocks = input->blocks;
    const double divisor = blocks >= 2 ? (double)(blocks - 1) : NAN;
    if (success) {
        success = fprintf(sf,
                          "# histories = %zu\n# jackknife_blocks = %zu\n# lag_step_au = %.17g\n"
                          "# lag_points = %zu\n# wavenumber_cm-1 S_plus_cm SE_cm\n",
                          input->histories, blocks, input->step, input->lags) >= 0 &&
                  fprintf(widths,
                          "# histories = %zu\n# jackknife_blocks = %zu\n"
                          "# J center_cm-1 peak_cm-1 HWHM_cm-1 HWHM_SE_cm-1 "
                          "peak_over_SE valid_width_replicates\n",
                          input->histories, blocks) >= 0;
    }
    for (size_t i = 0; success && i < grid->frequencies; ++i) {
        success = fprintf(sf, "%.17g %.17g %.17g\n", i * grid->frequency_step, spectrum[i],
                          sqrt(variance[i] / divisor)) >= 0;
    }
    for (size_t j = 0; success && j <= max_j; ++j) {
        const LineResult *line = &lines[j];
        const double se =
            line->error.count == blocks ? sqrt(fmax(0., line->error.m2) / divisor) : NAN;
        const double spectrum_error = sqrt(variance[line->full.peak] / divisor);
        const double snr = spectrum_error > 0. ? line->full.height / spectrum_error : NAN;
        success = fprintf(widths, "%zu %.17g %.17g %.17g %.17g %.17g %zu\n", j, line->center,
                          line->full.position, line->full.width, se, snr, line->error.count) >= 0;
    }
    if (sf && fclose(sf) != 0) success = false;
    if (widths && fclose(widths) != 0) success = false;
    if (success)
        success = file_check_output_path(spectrum_path) && file_check_output_path(width_path) &&
                  rename(spectrum_temp, spectrum_path) == 0 && rename(width_temp, width_path) == 0;
    if (spectrum_temp) unlink(spectrum_temp);
    if (width_temp) unlink(width_temp);
    free(spectrum_temp);
    free(width_temp);
    return success;
}

bool mini_md_process_spectrum(const char *input_path, const char *spectrum_path,
                              const char *width_path, double upper_wavenumber, size_t max_j) {
    RotorBathCorrelation input = {0};
    CosineTransform transform = {0};
    double *total = NULL, *spectrum = NULL, *variance = NULL, *scratch = NULL;
    LineResult *lines = NULL;
    bool success = false;
    if (!(upper_wavenumber > 0.) || !isfinite(upper_wavenumber) ||
        max_j >= SIZE_MAX / sizeof(*lines))
        return false;
    if (!read_spectrum_input(input_path, &input) ||
        !prepare_transform(&transform, input.lags, input.step, upper_wavenumber))
        goto done;

    const size_t bins = transform.frequencies;
    total = calloc(input.lags, sizeof(*total));
    spectrum = malloc(bins * sizeof(*spectrum));
    variance = calloc(bins, sizeof(*variance));
    scratch = malloc(bins * sizeof(*scratch));
    lines = calloc(max_j + 1, sizeof(*lines));
    if (!total || !spectrum || !variance || !scratch || !lines) goto done;

    const size_t source_count = input.blocks ? input.blocks : 1;
    for (size_t block = 0; block < source_count; ++block) {
        for (size_t lag = 0; lag < input.lags; ++lag) {
            total[lag] += input.sums[block * input.lags + lag];
        }
    }
    if (!transform_lags(&transform, total, input.lags)) goto done;
    memcpy(spectrum, transform.fft, bins * sizeof(*spectrum));
    const double rotation_constant = HTOCM / (2. * input.inertia);
    for (size_t j = 0; j <= max_j; ++j) {
        const double kappa = (double)(j + 1);
        lines[j].center = (2. * rotation_constant - 4. * input.distortion * kappa * kappa) * kappa;
        lines[j].full =
            fit_line(spectrum, bins, transform.frequency_step, lines[j].center, scratch);
    }
    for (size_t block = 0; block < input.blocks; ++block) {
        const double *lags = input.sums + block * input.lags;
        const double weight = lags[0] / total[0];
        if (!(weight > 0. && weight < 1.) || !transform_lags(&transform, lags, input.lags))
            goto done;
        // For a linear statistic the weighted delete-group pseudovalue is the spectrum of
        // the omitted group. Construct the deletion only for the nonlinear linewidth fit.
        for (size_t i = 0; i < bins; ++i) {
            const double group = transform.fft[i], delta = group - spectrum[i];
            variance[i] += weight * delta * delta;
            transform.fft[i] = spectrum[i] - weight / (1. - weight) * delta;
        }
        for (size_t j = 0; j <= max_j; ++j) {
            LineResult *line = &lines[j];
            if (!isfinite(line->full.width)) continue;
            const LineProfile deletion =
                fit_line(transform.fft, bins, transform.frequency_step, line->center, scratch);
            if (!isfinite(deletion.width)) continue;
            const double pseudovalue =
                deletion.width + (line->full.width - deletion.width) / weight;
            accumulate_pseudovalue(&line->error, pseudovalue, weight);
        }
    }
    success = write_spectrum_tables(spectrum_path, width_path, &input, &transform, spectrum,
                                    variance, lines, max_j);
done:
    if (!success) ERROR("Cannot process rotor-bath spectrum from '%s'\n", input_path);
    free(input.sums);
    free(transform.fft);
    free(transform.weights);
    free(total);
    free(spectrum);
    free(variance);
    free(scratch);
    free(lines);
    return success;
}
