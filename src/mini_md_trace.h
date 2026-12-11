#ifndef MINI_MD_TRACE_H_
#define MINI_MD_TRACE_H_

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>

#include "file_sha256.h"
#include "hawaii.h"

struct MiniMdBathEnergy;

enum { MINI_MD_TRACE_COLUMNS = 9 };

typedef struct {
    FILE *data;
    int lock_fd;
    const char *path;
    char *metadata_path;
    size_t records;
} MiniMdTrace;

typedef struct {
    const char *path;
    char sha256[FILE_SHA256_HEX_SIZE];
} DriverFileIdentity;

/** @brief Fingerprints of the executable, configuration, and model libraries. */
typedef struct DriverRunIdentity {
    const char *git_commit;
    char executable_sha256[FILE_SHA256_HEX_SIZE];
    DriverFileIdentity configuration;
    DriverFileIdentity potential;
    DriverFileIdentity dipole;
} DriverRunIdentity;

typedef struct {
    const CalcParams *params;
    const DriverRunIdentity *identity; ///< Optional provenance supplied by the caller.
    const Monomer *rotor;
    const struct MiniMdBathEnergy *energy;
    double number_density;
    double initial_inertia;
    double initial_kappa;
    size_t seed;
    size_t steps;
    size_t first_entry;
    size_t entered;
    size_t peak;
    uint64_t entrance_fingerprint;
    size_t hazard_intervals;
    double integrated_hazard;
    double kinetic_temperature;
} MiniMdMetadata;

void mini_md_sample_lab_dipole(MoleculeSystem *ms, double entry_radius,
                               double row[MINI_MD_TRACE_COLUMNS]);
MiniMdTrace mini_md_open_trace(const char *path);
void mini_md_write_trace_row(MiniMdTrace *trace, const double row[MINI_MD_TRACE_COLUMNS]);
void mini_md_finish_trace(MiniMdTrace *trace, const MiniMdMetadata *metadata);

#endif
