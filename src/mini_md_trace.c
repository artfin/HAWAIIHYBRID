#define _GNU_SOURCE

#include "mini_md_trace.h"
#include "mini_md_bath.h"
#include "rotor_atom_orbits.h"

#include <errno.h>
#include <fcntl.h>
#include <float.h>
#include <inttypes.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <sys/file.h>
#include <sys/stat.h>
#include <unistd.h>

_Static_assert(sizeof(double) == 8 && FLT_RADIX == 2 && DBL_MANT_DIG == 53 && DBL_MAX_EXP == 1024,
               "Mini-MD trace records require IEEE binary64 doubles");

/**
 * @brief Assemble one laboratory dipole record from the current mini-MD phase point.
 *
 * The reserved columns in the binary record are zero.
 * @param[in,out] ms Molecular state at the sampling point.
 * @param[in] entry_radius Radius in bohr for counting atoms inside the entry surface.
 * @param[out] row Nine columns of the mini-MD trace.
 */
void mini_md_sample_lab_dipole(MoleculeSystem *ms, double entry_radius,
                               double row[MINI_MD_TRACE_COLUMNS]) {
    const size_t count = linear_atoms_count(ms);
    size_t inner = 0;
    for (size_t i = 1; i <= count; ++i) {
        inner += molecule_system_orbit(ms, i)[IR] < entry_radius;
    }
    row[0] = rotor_j(ms);
    row[1] = (double)count;
    row[2] = (double)inner;

    double dipole[3];
    extract_q_and_write_into_ms(ms);
    dipole_1(ms->intermediate_q, dipole);
    for (size_t j = 0; j < 3; ++j) {
        row[3 + 2 * j] = dipole[j];
        row[4 + 2 * j] = 0.;
    }
}

/** @brief Append the mini-MD metadata or temporary-file suffix to an output path. */
static char *trace_path_with_suffix(const char *path, const char *suffix) {
    char *result = NULL;
    if (asprintf(&result, "%s%s", path, suffix) < 0) {
        hawaii_fatal("Cannot allocate mini-MD output path for %s", path);
    }
    return result;
}

/**
 * @brief Open the existing mini-MD binary format and invalidate stale metadata.
 *
 * Serialize writers to the same binary file before truncating it. Retain a
 * descriptor for the lock until the new metadata is published after fclose.
 */
MiniMdTrace mini_md_open_trace(const char *path) {
    char *metadata_path = trace_path_with_suffix(path, ".json");
    int fd = open(path, O_WRONLY | O_CREAT | O_CLOEXEC, 0666);
    if (fd < 0) {
        hawaii_fatal("Cannot open stationary trace %s: %s", path, strerror(errno));
    }
    int locked;
    do {
        locked = flock(fd, LOCK_EX);
    } while (locked != 0 && errno == EINTR);
    if (locked != 0) {
        hawaii_fatal("Cannot lock stationary trace %s: %s", path, strerror(errno));
    }
    if (unlink(metadata_path) != 0 && errno != ENOENT) {
        hawaii_fatal("Cannot replace mini-MD metadata %s: %s", metadata_path, strerror(errno));
    }
    if (ftruncate(fd, 0) != 0) {
        hawaii_fatal("Cannot truncate stationary trace %s: %s", path, strerror(errno));
    }
    int data_fd = fcntl(fd, F_DUPFD_CLOEXEC, 3);
    FILE *data = data_fd < 0 ? NULL : fdopen(data_fd, "wb");
    if (!data) {
        hawaii_fatal("Cannot open the stationary trace stream %s: %s", path, strerror(errno));
    }
    return (MiniMdTrace){.data = data, .lock_fd = fd, .path = path, .metadata_path = metadata_path};
}

/**
 * @brief Append one native binary64 mini-MD observation and count committed rows.
 *
 * Keep the nine-double layout required by existing offline correlation readers.
 */
void mini_md_write_trace_row(MiniMdTrace *trace, const double row[MINI_MD_TRACE_COLUMNS]) {
    if (fwrite(row, sizeof(double), MINI_MD_TRACE_COLUMNS, trace->data) != MINI_MD_TRACE_COLUMNS) {
        hawaii_fatal("Cannot write stationary trace %s: %s", trace->path, strerror(errno));
    }
    ++trace->records;
}

/** @brief Write a quoted UTF-8 string or JSON null for an absent value. */
static void json_string(FILE *out, const char *value) {
    if (value == NULL) {
        fputs("null", out);
        return;
    }
    fputc('"', out);
    for (const unsigned char *p = (const unsigned char *)value; *p; ++p) {
        if (*p == '"' || *p == '\\') {
            fputc('\\', out);
            fputc(*p, out);
        } else if (*p < 0x20) {
            fprintf(out, "\\u%04x", (unsigned)*p);
        } else {
            fputc(*p, out);
        }
    }
    fputc('"', out);
}

/** @brief Emit one pathname and SHA-256 identity in the mini-MD metadata schema. */
static void json_file_identity(FILE *out, const DriverFileIdentity *file) {
    fputs("{\"path\": ", out);
    json_string(out, file->path);
    fprintf(out, ", \"sha256\": \"%s\"}", file->sha256);
}

/**
 * @brief Serialize version 1 of the mini-MD metadata next to the confirmed binary trace.
 *
 * Retain the legacy column offsets and expose the unit and frame of the open
 * system energy balance explicitly for offline readers.
 */
static void write_metadata(FILE *out, const MiniMdTrace *trace, const MiniMdMetadata *metadata,
                           const char *trace_sha256, double residual) {
    const CalcParams *params = metadata->params;
    const MiniMdBathEnergy *energy = metadata->energy;
    const DriverRunIdentity unknown = {.git_commit = "unknown"};
    const DriverRunIdentity *identity = metadata->identity ? metadata->identity : &unknown;
    const Monomer *rotor = metadata->rotor;
    const uint16_t endian_probe = 1;
    const char *byte_order = *(const unsigned char *)&endian_probe ? "little" : "big";
    const char *basename = strrchr(trace->path, '/');

    fputs("{\n  \"schema_version\": 1,\n  \"mode\": \"ROTOR_BATH_DYNAMICS\",\n"
          "  \"trace\": {\n    \"file\": ",
          out);
    json_string(out, basename ? basename + 1 : trace->path);
    fprintf(out,
            ",\n    \"sha256\": \"%s\",\n    \"dtype\": \"float64\",\n"
            "    \"byte_order\": \"%s\",\n    \"bytes_per_record\": %zu,\n"
            "    \"records\": %zu,\n    \"time_origin_au\": 0,\n"
            "    \"grid_step_au\": %.17g,\n    \"stride\": 1,\n    \"sample_step_au\": %.17g,\n"
            "    \"grid_steps\": %zu,\n    \"dipole_frame\": \"laboratory\",\n"
            "    \"columns\": [\"angular_momentum\", \"active_atoms\", \"inner_atoms\", "
            "\"mu_x\", \"reserved_x\", \"mu_y\", \"reserved_y\", \"mu_z\", \"reserved_z\"],\n"
            "    \"column_units\": [\"hbar\", \"count\", \"count\", \"e a0\", \"unused\", "
            "\"e a0\", \"unused\", \"e a0\", \"unused\"]\n  },\n",
            trace_sha256, byte_order, MINI_MD_TRACE_COLUMNS * sizeof(double), trace->records,
            params->sampling_time, params->sampling_time, metadata->steps);

    fprintf(out,
            "  \"dynamics\": {\n    \"rng\": \"mtwist_mt19937\",\n    \"seed\": %zu,\n"
            "    \"initial_kappa\": %.17g,\n    \"requantized\": true,\n"
            "    \"rigid_inertia_au\": %.17g,\n    \"initial_effective_inertia_au\": %.17g,\n"
            "    \"distortion_cm_inverse\": %.17g,\n    \"torque_limit_hartree\": %.17g,\n"
            "    \"torque_cache_steps\": %zu,\n    \"cvode_tolerance\": %.17g\n  },\n",
            metadata->seed, metadata->initial_kappa, params->rotor_bath_rigid_inertia,
            metadata->initial_inertia, rotor->DJ, rotor->torque_limit, rotor->torque_cache_len,
            params->cvode_tolerance);

    fprintf(out,
            "  \"reservoir\": {\n    \"inflow\": \"conditional\",\n    \"temperature_K\": %.17g,\n"
            "    \"pressure_bar\": %.17g,\n    \"number_density_bohr_inverse_cubed\": %.17g,\n"
            "    \"molecule_mass_au\": %.17g,\n    \"atom_mass_au\": %.17g,\n"
            "    \"entry_radius_bohr\": %.17g,\n    \"escape_radius_bohr\": %.17g,\n"
            "    \"entered\": %zu,\n    \"peak_active_atoms\": %zu,\n    \"first_entry_step\": ",
            params->rotor_bath_temperature, params->rotor_bath_pressure_bar,
            metadata->number_density, params->rotor_bath_molecule_mass,
            params->rotor_bath_atom_mass, params->R0, params->rotor_bath_escape_radius,
            metadata->entered, metadata->peak);
    if (metadata->entered) {
        fprintf(out, "%zu", metadata->first_entry);
    } else {
        fputs("null", out);
    }
    fprintf(out, ",\n    \"entrance_fingerprint\": \"%016" PRIx64 "\"",
            metadata->entrance_fingerprint);
    fprintf(out,
            ",\n    \"integrated_hazard\": %.17g,\n    \"hazard_intervals\": %zu,\n"
            "    \"molecule_kinetic_temperature_K\": ",
            metadata->integrated_hazard, metadata->hazard_intervals);
    if (metadata->hazard_intervals) {
        fprintf(out, "%.17g", metadata->kinetic_temperature);
    } else {
        fputs("null", out);
    }
    fputs("\n  },\n", out);

    fprintf(out,
            "  \"energy\": {\n    \"frame\": \"active_com\",\n    \"units\": \"hartree\",\n"
            "    \"initial\": %.17g,\n    \"final\": %.17g,\n    \"drift\": %.17g,\n"
            "    \"max_segment_drift\": %.17g,\n    \"entry_change\": %.17g,\n"
            "    \"exit_change\": %.17g,\n    \"projection_change\": %.17g,\n"
            "    \"max_projection_change\": %.17g,\n    \"residual\": %.17g\n  },\n",
            energy->initial, energy->current, energy->drift, energy->max_segment_drift,
            energy->entry_change, energy->exit_change, energy->projection_change,
            energy->max_projection_change, residual);

    fputs("  \"provenance\": {\n    \"git_commit\": ", out);
    json_string(out, identity->git_commit);
    fprintf(out, ",\n    \"driver_sha256\": \"%s\",\n    \"configuration\": ",
            identity->executable_sha256);
    json_file_identity(out, &identity->configuration);
    fputs(",\n    \"potential\": ", out);
    json_file_identity(out, &identity->potential);
    fputs(",\n    \"dipole\": ", out);
    json_file_identity(out, &identity->dipole);
    fputs("\n  }\n}\n", out);
}

/**
 * @brief Check that the mini-MD sidecar contains only finite numeric fields.
 *
 * Reject failed diagnostics before JSON publication. Undefined diagnostic
 * temperatures are handled by the schema using null.
 */
static void validate_metadata(const MiniMdMetadata *metadata, double residual) {
    const CalcParams *params = metadata->params;
    const MiniMdBathEnergy *energy = metadata->energy;
    const double values[] = {params->sampling_time,
                             metadata->number_density,
                             metadata->integrated_hazard,
                             metadata->kinetic_temperature,
                             energy->initial,
                             energy->current,
                             energy->drift,
                             energy->max_segment_drift,
                             energy->entry_change,
                             energy->exit_change,
                             energy->projection_change,
                             energy->max_projection_change,
                             residual};
    for (size_t i = 0; i < sizeof(values) / sizeof(values[0]); ++i) {
        if (!isfinite(values[i])) {
            hawaii_fatal("Nonfinite mini-MD metadata or energy balance");
        }
    }
}

/**
 * @brief Close the mini-MD trace before atomically publishing its JSON sidecar.
 *
 * Build the sidecar in the output directory. The final metadata name is visible
 * only after a successful trace close and metadata write.
 */
void mini_md_finish_trace(MiniMdTrace *trace, const MiniMdMetadata *metadata) {
    const CalcParams *params = metadata->params;
    if (fclose(trace->data) != 0) {
        hawaii_fatal("Cannot close stationary trace %s: %s", trace->path, strerror(errno));
    }
    if (trace->records != metadata->steps + 1) {
        hawaii_fatal("Unexpected record count in stationary trace %s", trace->path);
    }
    char trace_sha256[FILE_SHA256_HEX_SIZE];
    compute_file_sha256(trace->path, trace_sha256);

    const MiniMdBathEnergy *energy = metadata->energy;
    const double residual = mini_md_bath_energy_residual(energy);
    validate_metadata(metadata, residual);

    char *temporary = trace_path_with_suffix(trace->metadata_path, ".tmp.XXXXXX");
    int fd = mkstemp(temporary);
    if (fd < 0) {
        hawaii_fatal("Cannot create mini-MD metadata %s: %s", temporary, strerror(errno));
    }
    FILE *out = fdopen(fd, "w");
    if (!out) {
        int error = errno;
        close(fd);
        unlink(temporary);
        hawaii_fatal("Cannot open mini-MD metadata %s: %s", temporary, strerror(error));
    }
    write_metadata(out, trace, metadata, trace_sha256, residual);
    bool write_failed = ferror(out);
    int close_status = fclose(out);
    if (write_failed || close_status) {
        unlink(temporary);
        hawaii_fatal("Cannot write mini-MD metadata %s", trace->metadata_path);
    }
    if (rename(temporary, trace->metadata_path) != 0) {
        int error = errno;
        unlink(temporary);
        hawaii_fatal("Cannot publish mini-MD metadata %s: %s", trace->metadata_path,
                     strerror(error));
    }

    printf("# STATIONARY_RESERVOIR conditional=1 integrated_hazard=%.17g intervals=%zu "
           "co_kinetic_temperature_K=%.17g\n",
           metadata->integrated_hazard, metadata->hazard_intervals, metadata->kinetic_temperature);
    printf("# STATIONARY_ENERGY frame=active_com units=hartree initial=%.17g final=%.17g "
           "drift=%.17g max_segment_drift=%.17g entry_change=%.17g exit_change=%.17g "
           "projection_change=%.17g max_projection_change=%.17g residual=%.17g\n",
           energy->initial, energy->current, energy->drift, energy->max_segment_drift,
           energy->entry_change, energy->exit_change, energy->projection_change,
           energy->max_projection_change, residual);
    printf("# STATIONARY_TRACE seed=%zu j0=%.17g step=%.17g stride=1 points=%zu "
           "first=%zu entered=%zu peak=%zu temperature=%.17g classical=0 lab=1 checksum=%" PRIu64
           "\n",
           metadata->seed, metadata->initial_kappa, params->sampling_time, trace->records,
           metadata->first_entry, metadata->entered, metadata->peak, params->rotor_bath_temperature,
           metadata->entrance_fingerprint);
    close(trace->lock_fd);
    free(temporary);
    free(trace->metadata_path);
}
