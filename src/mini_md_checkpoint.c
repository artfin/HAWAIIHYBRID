#define _GNU_SOURCE
#include "mini_md_checkpoint.h"
#include "mini_md_spectrum.h"

enum {
    CF_FILE,
    BLOCK_FILE,
    FIRST_DIAGNOSTIC,
    FILE_COUNT = FIRST_DIAGNOSTIC + MINI_MD_DIAGNOSTIC_FILE_COUNT
};

static const char cf_filename[] = "rotor-bath.cf";

/** @brief Use the established filename of each member inside the snapshot. */
static const char *checkpoint_filename(size_t index) {
    if (index == CF_FILE) return cf_filename;
    if (index == BLOCK_FILE) return MINI_MD_SPECTRAL_BLOCKS_FILENAME;
    return MINI_MD_DIAGNOSTIC_FILES[index - FIRST_DIAGNOSTIC];
}

Checkpoint *mini_md_create_checkpoint(const char *directory, const char *correlation_path) {
    CheckpointFile files[FILE_COUNT];
    char *paths[FILE_COUNT] = {0};
    for (size_t i = 0; i < FILE_COUNT; ++i) {
        const char *filename = checkpoint_filename(i);
        files[i] = (CheckpointFile){.filename = filename, .alias = correlation_path};
        if (i == CF_FILE && correlation_path) continue;
        if (asprintf(&paths[i], "%s/%s", directory ? directory : ".", filename) < 0)
            hawaii_fatal("Cannot allocate Mini-MD checkpoint output path");
        files[i].alias = paths[i];
    }
    Checkpoint *checkpoint =
        checkpoint_create(directory, MINI_MD_CHECKPOINT_SELECTOR, "Mini-MD", files, FILE_COUNT);
    for (size_t i = 0; i < FILE_COUNT; ++i) {
        free(paths[i]);
    }
    return checkpoint;
}

/** @brief Write the standard block-sum table in the unexposed checkpoint directory. */
static bool write_blocks(const char *directory, const CalcParams *params, CFnc correlation,
                         double distortion, double *const *groups, size_t planned_groups) {
    FILE *file = checkpoint_open_file(directory, MINI_MD_SPECTRAL_BLOCKS_FILENAME);
    if (!file) return false;
    const bool success =
        mini_md_write_spectral_block_header(file, (size_t)correlation.ntraj, correlation.len,
                                            params->sampling_time, correlation.Temperature,
                                            params->rotor_bath_rigid_inertia, distortion) &&
        mini_md_write_spectral_block_data(file, (size_t)correlation.ntraj, correlation.len, groups,
                                          planned_groups);
    return fclose(file) == 0 && success;
}

/** @brief Save the CF in the format read by the driver and spectral processing. */
static bool write_correlation(const char *directory, const CalcParams *params, CFnc correlation,
                              double distortion) {
    FILE *file = checkpoint_open_file(directory, cf_filename);
    if (!file) return false;
    const bool saved_suppression = _print0_suppress_info;
    _print0_suppress_info = true;
    const bool success =
        write_rotor_bath_correlation_ext(file, correlation, params, distortion) >= 0 &&
        !ferror(file);
    _print0_suppress_info = saved_suppression;
    return fclose(file) == 0 && success;
}

bool mini_md_write_checkpoint(Checkpoint *checkpoint, CFnc correlation, const CalcParams *params,
                              double distortion, const MiniMdDiagnostics *diagnostics,
                              double *const *groups, size_t planned_groups) {
    char *snapshot = checkpoint_start(checkpoint);
    if (!snapshot) return false;
    if (mini_md_write_diagnostics(diagnostics, params->sampling_time, (size_t)correlation.ntraj,
                                  snapshot) &&
        write_blocks(snapshot, params, correlation, distortion, groups, planned_groups) &&
        write_correlation(snapshot, params, correlation, distortion)) {
        return checkpoint_publish(checkpoint, snapshot);
    }
    const int error = errno;
    checkpoint_discard(checkpoint, snapshot);
    errno = error;
    return false;
}
