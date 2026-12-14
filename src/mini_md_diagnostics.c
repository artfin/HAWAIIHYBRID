#define _GNU_SOURCE
#include "mini_md_diagnostics.h"
#include "rotor_atom_orbits.h"

#include <inttypes.h>
#include <limits.h>
#include <unistd.h>

enum { ACTIVE_ATOMS, INNER_ATOMS, COM_ENERGY, LAB_ENERGY, MOMENT_COUNT };
enum { NUM_HISTORIES, MULTI_ACTIVE, MULTI_INNER, ENTERED, DEPARTED, COUNT_COLUMNS };
enum {
    ENTRY_ENERGY,
    EXIT_ENERGY,
    PROJECTION_ENERGY,
    INTEGRATION_DRIFT,
    P_X,
    P_Y,
    P_Z,
    P_SQUARED,
    TRANSFER_X,
    TRANSFER_Y,
    TRANSFER_Z,
    P_RESIDUAL_SQUARED,
    SUM_COLUMNS
};

typedef struct {
    uint64_t counts[COUNT_COLUMNS];
    double mean[MOMENT_COUNT], m2[MOMENT_COUNT];
    double sums[SUM_COLUMNS];
    double max_energy_residual;
} DiagnosticPoint;

typedef struct {
    uint64_t active, inside;
} PopulationBin;
static_assert(sizeof(PopulationBin) == 2 * sizeof(uint64_t), "");

struct MiniMdDiagnostics {
    size_t points;
    DiagnosticPoint *grid;
    PopulationBin *histogram;
    size_t bins, capacity;
};

enum { COUNT_FILE, ENERGY_FILE, MOMENTUM_FILE, ACTIVE_HIST_FILE, INSIDE_HIST_FILE, FILE_COUNT };

static_assert((int)FILE_COUNT == MINI_MD_DIAGNOSTIC_FILE_COUNT, "");
const char *const MINI_MD_DIAGNOSTIC_FILES[FILE_COUNT] = {
    "ar-count.dat", "energy.dat", "momentum.dat", "ar-active-hist.dat", "ar-inside-hist.dat",
};

typedef struct {
    char *path, *temporary;
    FILE *stream;
} DiagnosticFile;

/** @brief Build a diagnostic path in the same directory as the run log. */
static char *diagnostic_path(const char *directory, size_t file) {
    char *path = NULL;
    if (asprintf(&path, "%s/%s", directory ? directory : ".", MINI_MD_DIAGNOSTIC_FILES[file]) < 0)
        hawaii_fatal("Cannot allocate rotor-bath diagnostic path");
    return path;
}

bool mini_md_reserve_diagnostics(FileOutputs *outputs, const char *directory) {
    for (size_t i = 0; i < FILE_COUNT; ++i) {
        char *path = diagnostic_path(directory, i);
        const bool reserved = file_outputs_reserve(outputs, path, false);
        free(path);
        if (!reserved) return false;
    }
    return true;
}

MiniMdDiagnostics *mini_md_create_diagnostics(size_t points, bool participates) {
    if (points > SIZE_MAX / sizeof(DiagnosticPoint))
        hawaii_fatal("Rotor-bath diagnostic grid size overflows");
    MiniMdDiagnostics *diagnostics = calloc(1, sizeof(*diagnostics));
    if (!diagnostics) hawaii_fatal("Cannot allocate rotor-bath diagnostics");
    diagnostics->points = points;
    if (participates) {
        diagnostics->grid = calloc(points, sizeof(*diagnostics->grid));
        if (!diagnostics->grid) hawaii_fatal("Cannot allocate rotor-bath diagnostic grid");
    }
    return diagnostics;
}

/** @brief Extend the integer population histogram, initializing new bins to zero. */
static void reserve_bins(MiniMdDiagnostics *diagnostics, size_t bins) {
    if (bins <= diagnostics->capacity) return;
    const size_t capacity = bins <= SIZE_MAX / sizeof(PopulationBin) / 2 ? 2 * bins : bins;
    diagnostics->histogram =
        atom_bath_grow(diagnostics->histogram, capacity, sizeof(*diagnostics->histogram));
    memset(diagnostics->histogram + diagnostics->capacity, 0,
           (capacity - diagnostics->capacity) * sizeof(*diagnostics->histogram));
    diagnostics->capacity = capacity;
}

void mini_md_observe_diagnostics(MiniMdDiagnostics *diagnostics, size_t node,
                                 const MiniMdBath *bath, size_t entered, OrbitalVector initial_p,
                                 bool production) {
    MoleculeSystem *ms = bath->trajectory.ms;
    const MiniMdBathEnergy *energy = &bath->energy;
    const size_t active = linear_atoms_count(ms);
    size_t inside = 0;
    for (size_t i = 1; i <= active; ++i) {
        inside += molecule_system_orbit(ms, i)[IR] < bath->params->R0;
    }
    const OrbitalVector momentum = mini_md_total_momentum(bath);
    const OrbitalVector transfer = bath->momentum_transfer;
    const OrbitalVector residual =
        vector3_subtract(vector3_subtract(momentum, initial_p), transfer);
    const double lab_energy = energy->current + 0.5 * vector3_dot(momentum, bath->centre_velocity);
    const double energy_residual = mini_md_bath_energy_residual(energy);
    const double values[MOMENT_COUNT] = {
        [ACTIVE_ATOMS] = (double)active,
        [INNER_ATOMS] = (double)inside,
        [COM_ENERGY] = energy->current,
        [LAB_ENERGY] = lab_energy,
    };
    const double sums[SUM_COLUMNS] = {
        [ENTRY_ENERGY] = energy->entry_change,
        [EXIT_ENERGY] = energy->exit_change,
        [PROJECTION_ENERGY] = energy->projection_change,
        [INTEGRATION_DRIFT] = energy->drift,
        [P_X] = momentum.x,
        [P_Y] = momentum.y,
        [P_Z] = momentum.z,
        [P_SQUARED] = vector3_dot(momentum, momentum),
        [TRANSFER_X] = transfer.x,
        [TRANSFER_Y] = transfer.y,
        [TRANSFER_Z] = transfer.z,
        [P_RESIDUAL_SQUARED] = vector3_dot(residual, residual),
    };
    DiagnosticPoint *point = &diagnostics->grid[node];
    const double n = (double)++point->counts[NUM_HISTORIES];
    point->counts[MULTI_ACTIVE] += active >= 2;
    point->counts[MULTI_INNER] += inside >= 2;
    point->counts[ENTERED] += entered;
    point->counts[DEPARTED] += bath->departed;
    for (size_t i = 0; i < MOMENT_COUNT; ++i) {
        const double delta = values[i] - point->mean[i];
        point->mean[i] += delta / n;
        point->m2[i] += delta * (values[i] - point->mean[i]);
    }
    for (size_t i = 0; i < SUM_COLUMNS; ++i) {
        point->sums[i] += sums[i];
    }
    point->max_energy_residual = fmax(point->max_energy_residual, fabs(energy_residual));
    if (production) {
        if (diagnostics->bins < active + 1) diagnostics->bins = active + 1;
        reserve_bins(diagnostics, diagnostics->bins);
        ++diagnostics->histogram[active].active;
        ++diagnostics->histogram[inside].inside;
    }
}

/** @brief Combine rank-local means and centered sums of squares for each accepted node. */
static void merge_points(const DiagnosticPoint *left, DiagnosticPoint *right, size_t length) {
    for (size_t k = 0; k < length; ++k, ++left, ++right) {
        const uint64_t a = left->counts[NUM_HISTORIES], b = right->counts[NUM_HISTORIES];
        if (!a) continue;
        if (!b) {
            *right = *left;
            continue;
        }
        const double left_fraction = (double)a / (double)(a + b);
        for (size_t i = 0; i < MOMENT_COUNT; ++i) {
            const double delta = left->mean[i] - right->mean[i];
            right->mean[i] += left_fraction * delta;
            right->m2[i] += left->m2[i] + (double)b * left_fraction * delta * delta;
        }
        for (size_t i = 0; i < SUM_COLUMNS; ++i) {
            right->sums[i] += left->sums[i];
        }
        for (size_t i = 0; i < COUNT_COLUMNS; ++i) {
            right->counts[i] += left->counts[i];
        }
        right->max_energy_residual = fmax(right->max_energy_residual, left->max_energy_residual);
    }
}

void mini_md_reset_diagnostics(MiniMdDiagnostics *diagnostics) {
    memset(diagnostics->grid, 0, diagnostics->points * sizeof(*diagnostics->grid));
    if (diagnostics->bins)
        memset(diagnostics->histogram, 0, diagnostics->bins * sizeof(*diagnostics->histogram));
    diagnostics->bins = 0;
}

enum { POINT_CHUNK = 4096 };

void mini_md_send_diagnostics(const MiniMdDiagnostics *diagnostics, int tag) {
    const uint64_t bins = diagnostics->bins;
    if (bins > INT_MAX / 2) hawaii_fatal("Rotor-bath population histogram exceeds MPI range");
    MPI_Send(&bins, 1, MPI_UINT64_T, 0, tag, MPI_COMM_WORLD);
    // The same executable defines the in-memory layout on all participating ranks.
    for (size_t offset = 0; offset < diagnostics->points; offset += POINT_CHUNK) {
        const size_t remaining = diagnostics->points - offset;
        const size_t count = remaining < POINT_CHUNK ? remaining : POINT_CHUNK;
        MPI_Send(diagnostics->grid + offset, (int)(count * sizeof(*diagnostics->grid)), MPI_BYTE, 0,
                 tag, MPI_COMM_WORLD);
    }
    MPI_Send(diagnostics->histogram, 2 * (int)bins, MPI_UINT64_T, 0, tag, MPI_COMM_WORLD);
}

void mini_md_receive_diagnostics(MiniMdDiagnostics *diagnostics, int worker, int tag) {
    uint64_t bins = 0;
    MPI_Recv(&bins, 1, MPI_UINT64_T, worker, tag, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
    if (bins > INT_MAX / 2) hawaii_fatal("Rotor-bath population histogram exceeds MPI range");
    DiagnosticPoint *buffer = atom_bath_grow(NULL, POINT_CHUNK, sizeof(*buffer));
    for (size_t offset = 0; offset < diagnostics->points; offset += POINT_CHUNK) {
        const size_t remaining = diagnostics->points - offset;
        const size_t count = remaining < POINT_CHUNK ? remaining : POINT_CHUNK;
        MPI_Recv(buffer, (int)(count * sizeof(*buffer)), MPI_BYTE, worker, tag, MPI_COMM_WORLD,
                 MPI_STATUS_IGNORE);
        merge_points(buffer, diagnostics->grid + offset, count);
    }
    free(buffer);

    PopulationBin *histogram = bins ? atom_bath_grow(NULL, (size_t)bins, sizeof(*histogram)) : NULL;
    MPI_Recv(histogram, 2 * (int)bins, MPI_UINT64_T, worker, tag, MPI_COMM_WORLD,
             MPI_STATUS_IGNORE);
    if (bins > diagnostics->bins) diagnostics->bins = (size_t)bins;
    reserve_bins(diagnostics, diagnostics->bins);
    for (size_t i = 0; i < bins; ++i) {
        diagnostics->histogram[i].active += histogram[i].active;
        diagnostics->histogram[i].inside += histogram[i].inside;
    }
    free(histogram);
}

/** @brief Report standard error of an ensemble mean when two histories contribute. */
static double mean_error(double m2, double count) {
    return count > 1. ? sqrt(fmax(0., m2) / count / (count - 1.)) : NAN;
}

/** @brief Write one assembled time node to each of the three diagnostic tables. */
static bool write_grid_row(const DiagnosticFile *files, const DiagnosticPoint *point, double t) {
    const uint64_t n = point->counts[NUM_HISTORIES];
    const double count = (double)n;
    const double *mean = point->mean, *m2 = point->m2, *s = point->sums;
    return fprintf(files[COUNT_FILE].stream,
                   "%.17g %" PRIu64 " %.17g %.17g %.17g %.17g %.17g %.17g %" PRIu64 " %" PRIu64
                   "\n",
                   t, n, mean[ACTIVE_ATOMS], mean_error(m2[ACTIVE_ATOMS], count), mean[INNER_ATOMS],
                   mean_error(m2[INNER_ATOMS], count), point->counts[MULTI_ACTIVE] / count,
                   point->counts[MULTI_INNER] / count, point->counts[ENTERED],
                   point->counts[DEPARTED]) >= 0 &&
           fprintf(files[ENERGY_FILE].stream,
                   "%.17g %" PRIu64 " %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g\n", t,
                   n, mean[COM_ENERGY], mean_error(m2[COM_ENERGY], count), mean[LAB_ENERGY],
                   mean_error(m2[LAB_ENERGY], count), s[ENTRY_ENERGY] / count,
                   s[EXIT_ENERGY] / count, s[PROJECTION_ENERGY] / count,
                   s[INTEGRATION_DRIFT] / count, point->max_energy_residual) >= 0 &&
           fprintf(files[MOMENTUM_FILE].stream,
                   "%.17g %" PRIu64 " %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g\n", t, n,
                   s[P_X] / count, s[P_Y] / count, s[P_Z] / count, sqrt(s[P_SQUARED] / count),
                   s[TRANSFER_X] / count, s[TRANSFER_Y] / count, s[TRANSFER_Z] / count,
                   sqrt(s[P_RESIDUAL_SQUARED] / count)) >= 0;
}

/** @brief Write left bin edges and normalized frequencies after pooling production counts. */
static bool write_histograms(const DiagnosticFile *files, const PopulationBin *bins, size_t size) {
    uint64_t total = 0, inside_total = 0;
    for (size_t i = 0; i < size; ++i) {
        total += bins[i].active;
        inside_total += bins[i].inside;
    }
    if (!total || total != inside_total) return false;
    FILE *active = files[ACTIVE_HIST_FILE].stream, *inside = files[INSIDE_HIST_FILE].stream;
    if (fprintf(active, "# count = %" PRIu64 "\n", total) < 0 ||
        fprintf(inside, "# count = %" PRIu64 "\n", total) < 0)
        return false;
    for (size_t i = 0; i < size; ++i) {
        if (fprintf(active, "%zu %.17g\n", i, (double)bins[i].active / (double)total) < 0 ||
            fprintf(inside, "%zu %.17g\n", i, (double)bins[i].inside / (double)total) < 0)
            return false;
    }
    return true;
}

/** @brief Open temporary siblings and identify each table's columns and sampling phase. */
static bool open_tables(DiagnosticFile *files, const char *directory, double step) {
    static const char *const columns[FILE_COUNT] = {
        "time_au histories mean_active se_active mean_inside se_inside "
        "fraction_active_ge2 fraction_inside_ge2 cumulative_entered cumulative_departed",
        "time_au histories mean_H_com_Eh se_H_com_Eh mean_E_lab_Eh se_E_lab_Eh "
        "mean_entry_change_Eh mean_exit_change_Eh mean_projection_change_Eh "
        "mean_integration_drift_Eh max_abs_residual_Eh",
        "time_au histories mean_Px_au mean_Py_au mean_Pz_au rms_P_au "
        "mean_transfer_x_au mean_transfer_y_au mean_transfer_z_au rms_residual_au",
        "active_count_bin_left probability",
        "inside_count_bin_left probability",
    };
    for (size_t i = 0; i < FILE_COUNT; ++i) {
        files[i].path = diagnostic_path(directory, i);
        files[i].stream = file_open_temporary_output(files[i].path, &files[i].temporary);
        if (!files[i].stream) return false;
        if (fprintf(files[i].stream,
                    "# %s\n# SAMPLING_TIME = %.17g au\n"
                    "# after departures, before arrivals; %s\n",
                    columns[i], step,
                    i < ACTIVE_HIST_FILE ? "including burn-in" : "after burn-in") < 0)
            return false;
    }
    return true;
}

/** @brief Close every stream and publish the completed tables, removing unused temporaries. */
static bool publish_tables(DiagnosticFile *files, bool success) {
    for (size_t i = 0; i < FILE_COUNT; ++i) {
        if (files[i].stream && fclose(files[i].stream) != 0) success = false;
    }
    for (size_t i = 0; success && i < FILE_COUNT; ++i) {
        success = file_check_output_path(files[i].path);
    }
    for (size_t i = 0; i < FILE_COUNT; ++i) {
        if (success && rename(files[i].temporary, files[i].path) != 0) success = false;
        if (files[i].temporary) unlink(files[i].temporary);
        free(files[i].temporary);
        free(files[i].path);
    }
    return success;
}

bool mini_md_write_diagnostics(const MiniMdDiagnostics *diagnostics, double step, size_t histories,
                               const char *directory) {
    DiagnosticFile files[FILE_COUNT] = {0};
    bool success = open_tables(files, directory, step);
    for (size_t i = 0; success && i < diagnostics->points; ++i) {
        const DiagnosticPoint *point = &diagnostics->grid[i];
        success =
            point->counts[NUM_HISTORIES] == histories && write_grid_row(files, point, i * step);
    }
    if (success) success = write_histograms(files, diagnostics->histogram, diagnostics->bins);
    return publish_tables(files, success);
}

void mini_md_free_diagnostics(MiniMdDiagnostics *diagnostics) {
    free(diagnostics->histogram);
    free(diagnostics->grid);
    free(diagnostics);
}
