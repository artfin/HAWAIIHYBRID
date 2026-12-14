#include "mini_md_burn_in.h"

enum {
    INITIAL_WINDOW_BATCHES = 16,
    MIN_ERROR_GROUPS = 8,
    MIN_ROTATIONAL_TRANSITIONS = 4,
};

enum BurnInObservable {
    SCALED_J_SQUARED,
    J_BELOW_HALF_THERMAL,
    J_BELOW_THERMAL,
    J_BELOW_ONE_AND_HALF_THERMAL,
    J_BELOW_TWICE_THERMAL,
    LOG_ACTIVE_ATOMS,
    EMPTY_BATH,
    MULTIPLE_ATOMS,
    SCALED_SPEED_SQUARED,
    ROTATION_CORRELATION,
    ENCOUNTER_CORRELATION,
    BURN_IN_OBSERVABLES,
};

static_assert((int)BURN_IN_OBSERVABLES == MINI_MD_BURN_IN_OBSERVABLES, "");

static const char *const observable_names[BURN_IN_OBSERVABLES] = {
    "j2_over_2IkT",
    "p_j_below_half_thermal",
    "p_j_below_thermal",
    "p_j_below_one_and_half_thermal",
    "p_j_below_twice_thermal",
    "log_active",
    "p_empty",
    "p_multiple",
    "v2_over_3kT_M",
    "rotation_correlation",
    "encounter_correlation",
};

typedef struct {
    double mean[BURN_IN_OBSERVABLES];
    size_t rises, falls;
} BurnInBatch;

typedef struct {
    BurnInBatch batch;
    double mean_variance[BURN_IN_OBSERVABLES];
} BurnInWindow;

typedef struct {
    double upper_difference;
    double widest_interval;
    size_t observable;
    bool has_transitions;
} WindowComparison;

struct MiniMdBurnIn {
    double thermal_j;
    double thermal_speed_squared;
    double tolerance;
    double previous_j_bin;
    size_t rotation_lag, encounter_lag;
    size_t dipole_ring_length;
    OrbitalVector *dipole_ring;
    BurnInBatch active_batch;
    size_t samples_in_batch, batch_size;
    BurnInBatch *batches;
    size_t batch_count, batch_capacity;
    size_t window_size, next_check;
    bool confirming;
    bool probing;
};

/** @brief Convert a characteristic time in grid intervals to a positive diagnostic lag. */
static size_t limited_lag(double intervals, size_t max_lag) {
    return intervals >= max_lag ? max_lag : (size_t)fmax(1., ceil(intervals));
}

/**
 * @brief Set up the online rotor-bath estimator before taking its first observation.
 *
 * A base batch spans a nominal thermal encounter time. The two diagnostic lags
 * span a quarter of a thermal rotation and one encounter time, capped at the
 * correlation grid's maximum lag. The arrival rate sets a time scale for grouping
 * data. The dynamics continue to use the conditional reservoir.
 * @param[in] latest_origin Last possible first production sample on the integration grid.
 */
MiniMdBurnIn *mini_md_create_burn_in(const CalcParams *params, const RotorBathGrid *grid,
                                     size_t latest_origin) {
    const double inertia = params->rotor_bath_rigid_inertia;
    const double thermal_j = sqrt(2. * inertia * grid->thermal_energy);
    const double thermal_speed_squared = 3. * grid->sigma_molecule * grid->sigma_molecule;
    const double sigma_relative = hypot(grid->sigma_molecule, grid->sigma_atom);
    const double arrivals_per_step =
        grid->exposure * mean_maxwell_relative_speed(0., sigma_relative);
    if (!(thermal_j > 0.) || !isfinite(thermal_j) || !(thermal_speed_squared > 0.) ||
        !isfinite(thermal_speed_squared) || !(arrivals_per_step > 0.) ||
        !isfinite(arrivals_per_step)) {
        hawaii_fatal("Cannot estimate automatic rotor-bath burn-in time scales");
    }

    const double encounter_steps = 1. / arrivals_per_step;
    const size_t rotation_lag =
        limited_lag((M_PI / 2.) * (inertia / thermal_j) / params->sampling_time, grid->max_lag);
    const size_t encounter_lag = limited_lag(encounter_steps, grid->max_lag);
    const size_t longest_lag = rotation_lag > encounter_lag ? rotation_lag : encounter_lag;
    const double batch_steps = fmax(1., ceil(encounter_steps));
    if (latest_origin <= longest_lag ||
        batch_steps > (latest_origin - longest_lag) /
                          (MINI_MD_BURN_IN_PROBE_WINDOWS * INITIAL_WINDOW_BATCHES)) {
        hawaii_fatal("Insufficient time for automatic rotor-bath burn-in windows before CF lags");
    }

    MiniMdBurnIn *burn_in = atom_bath_grow(NULL, 1, sizeof(*burn_in));
    const size_t batch_size = (size_t)batch_steps;
    const size_t capacity = (latest_origin - longest_lag) / batch_size;
    *burn_in =
        (MiniMdBurnIn){.thermal_j = thermal_j,
                       .thermal_speed_squared = thermal_speed_squared,
                       .tolerance = params->rotor_bath_cf_burn_in_tolerance,
                       .rotation_lag = rotation_lag,
                       .encounter_lag = encounter_lag,
                       .dipole_ring_length = longest_lag + 1,
                       .dipole_ring = atom_bath_grow(NULL, longest_lag + 1, sizeof(OrbitalVector)),
                       .batch_size = batch_size,
                       .batches = atom_bath_grow(NULL, capacity, sizeof(BurnInBatch)),
                       .batch_capacity = capacity,
                       .window_size = INITIAL_WINDOW_BATCHES,
                       .next_check = 2 * INITIAL_WINDOW_BATCHES};
    MINI_MD_HISTORY_SUMMARY(
        "# ROTOR_BATH_BURN_IN_SETUP batch_samples=%zu rotation_lag=%zu encounter_lag=%zu "
        "tolerance=%.6g\n",
        batch_size, rotation_lag, encounter_lag, burn_in->tolerance);
    return burn_in;
}

/** @brief Average the observables and count transitions over a complete window. */
static BurnInBatch mean_window(const BurnInBatch *batches, size_t count) {
    BurnInBatch summary = {0};
    for (size_t i = 0; i < count; ++i) {
        summary.rises += batches[i].rises;
        summary.falls += batches[i].falls;
        for (size_t j = 0; j < BURN_IN_OBSERVABLES; ++j) {
            summary.mean[j] += batches[i].mean[j];
        }
    }
    for (size_t j = 0; j < BURN_IN_OBSERVABLES; ++j) {
        summary.mean[j] /= count;
    }
    return summary;
}

/**
 * @brief Estimate the uncertainty of one history's window mean across block sizes.
 *
 * Use the largest variance of the mean from consecutive groups of one, two,
 * four, and more batches while at least eight group means remain. This lets
 * positive serial correlation increase the error used by the comparison.
 */
static BurnInWindow summarize_window(const BurnInBatch *batches, size_t count) {
    BurnInWindow summary = {.batch = mean_window(batches, count)};
    for (size_t width = 1; count / width >= MIN_ERROR_GROUPS; width *= 2) {
        const size_t groups = count / width;
        double square_deviations[BURN_IN_OBSERVABLES] = {0};
        for (size_t start = 0; start < count; start += width) {
            double sum[BURN_IN_OBSERVABLES] = {0};
            for (size_t i = start; i < start + width; ++i) {
                for (size_t j = 0; j < BURN_IN_OBSERVABLES; ++j) {
                    sum[j] += batches[i].mean[j];
                }
            }
            for (size_t j = 0; j < BURN_IN_OBSERVABLES; ++j) {
                const double difference = sum[j] / width - summary.batch.mean[j];
                square_deviations[j] += difference * difference;
            }
        }
        for (size_t j = 0; j < BURN_IN_OBSERVABLES; ++j) {
            const double variance = square_deviations[j] / ((double)groups * (groups - 1));
            summary.mean_variance[j] = fmax(summary.mean_variance[j], variance);
        }
    }
    return summary;
}

/**
 * @brief Plan an independent pilot ensemble for a multi-history run at positive pressure.
 *
 * Unit-scale differences need about (4/tolerance)^2 independent histories to put
 * a two-standard-error interval within half the tolerance. The measured pilot
 * uncertainty, not this planning estimate, determines acceptance.
 */
size_t mini_md_burn_in_pilot_count(const CalcParams *params) {
    const size_t histories = params->total_trajectories;
    if (params->rotor_bath_pressure_bar <= 0. || histories < MIN_ERROR_GROUPS) return 0;
    const double target_scale = 4. / params->rotor_bath_cf_burn_in_tolerance;
    const double desired = ceil(target_scale * target_scale);
    return desired >= histories ? histories : (size_t)fmax(MIN_ERROR_GROUPS, desired);
}

/** @brief Reset the collector and return the prefix length for three complete pilot windows. */
size_t mini_md_begin_burn_in_probe(MiniMdBurnIn *burn_in) {
    burn_in->probing = true;
    burn_in->batch_count = 0;
    burn_in->samples_in_batch = 0;
    burn_in->active_batch = (BurnInBatch){0};
    return burn_in->dipole_ring_length - 1 +
           MINI_MD_BURN_IN_PROBE_WINDOWS * burn_in->window_size * burn_in->batch_size;
}

/** @brief Add one pilot's matched differences for all three pairs of adjacent-time windows. */
void mini_md_add_burn_in_probe(const MiniMdBurnIn *burn_in, MiniMdBurnInPilot *pilot) {
    const size_t size = burn_in->window_size;
    assert(burn_in->batch_count == MINI_MD_BURN_IN_PROBE_WINDOWS * size);
    BurnInBatch windows[MINI_MD_BURN_IN_PROBE_WINDOWS];
    for (size_t w = 0; w < MINI_MD_BURN_IN_PROBE_WINDOWS; ++w) {
        windows[w] = mean_window(burn_in->batches + w * size, size);
        pilot->transitions[w][0] += windows[w].rises;
        pilot->transitions[w][1] += windows[w].falls;
    }
    size_t pair = 0;
    for (size_t later = 1; later < MINI_MD_BURN_IN_PROBE_WINDOWS; ++later) {
        for (size_t earlier = 0; earlier < later; ++earlier, ++pair) {
            for (size_t j = 0; j < BURN_IN_OBSERVABLES; ++j) {
                const double delta = windows[later].mean[j] - windows[earlier].mean[j];
                pilot->differences[pair][j] += delta;
                pilot->squares[pair][j] += delta * delta;
            }
        }
    }
}

/**
 * @brief Test the pooled pilot's paired mean differences and rotational mixing.
 *
 * The variances are across independent histories. Pairing each difference
 * inside a history accounts for covariance between its windows.
 */
bool mini_md_burn_in_pilot_agrees(const MiniMdBurnIn *burn_in, const MiniMdBurnInPilot *pilot,
                                  size_t histories) {
    assert(histories >= MIN_ERROR_GROUPS);
    bool transitions = true;
    for (size_t w = 0; w < MINI_MD_BURN_IN_PROBE_WINDOWS; ++w) {
        const uint64_t rises = pilot->transitions[w][0], falls = pilot->transitions[w][1];
        transitions &=
            rises && falls && rises + falls >= MIN_ROTATIONAL_TRANSITIONS * (uint64_t)histories;
    }
    double upper = 0.;
    const char *limiting = observable_names[0];
    for (size_t pair = 0; pair < MINI_MD_BURN_IN_PROBE_PAIRS; ++pair) {
        for (size_t j = 0; j < BURN_IN_OBSERVABLES; ++j) {
            const double sum = pilot->differences[pair][j];
            const double squares = pilot->squares[pair][j];
            if (!isfinite(sum) || !isfinite(squares))
                hawaii_fatal("Nonfinite uncertainty in rotor-bath burn-in pilot");
            const double variance =
                fmax(0., squares - sum * (sum / histories)) / ((double)histories * (histories - 1));
            const double bound = fabs(sum / histories) + 2. * sqrt(variance);
            if (bound > upper) {
                upper = bound;
                limiting = observable_names[j];
            }
        }
    }
    const bool agrees = transitions && upper <= burn_in->tolerance;
    PRINT0("  Ensemble burn-in check: %zu pilot histories, %zu samples per window, "
           "upper difference %.6g (%s), tolerance %.6g, status=%s\n",
           histories, burn_in->window_size * burn_in->batch_size, upper, limiting,
           burn_in->tolerance,
           agrees        ? "confirmed"
           : transitions ? "unresolved"
                         : "few_transitions");
    return agrees;
}

/** @brief Widen the pilot windows, reserving the full correlation lag grid. */
bool mini_md_grow_burn_in_probe(MiniMdBurnIn *burn_in) {
    const size_t limit = burn_in->batch_capacity / MINI_MD_BURN_IN_PROBE_WINDOWS;
    const size_t size = burn_in->window_size;
    if (size == limit) return false;
    burn_in->window_size = size > limit / 2 ? limit : 2 * size;
    return true;
}

/** @brief Require repeated rotational transitions in both directions during a window. */
static bool window_has_transitions(const BurnInWindow *window) {
    return window->batch.rises && window->batch.falls &&
           window->batch.rises + window->batch.falls >= MIN_ROTATIONAL_TRANSITIONS;
}

/** @brief Update the largest estimated difference and its two-standard-error margin. */
static void compare_windows(const BurnInWindow *earlier, const BurnInWindow *later,
                            WindowComparison *comparison) {
    comparison->has_transitions &= window_has_transitions(earlier) && window_has_transitions(later);
    for (size_t j = 0; j < BURN_IN_OBSERVABLES; ++j) {
        const double difference = fabs(later->batch.mean[j] - earlier->batch.mean[j]);
        const double half_width = 2. * sqrt(later->mean_variance[j] + earlier->mean_variance[j]);
        if (!isfinite(difference) || !isfinite(half_width))
            hawaii_fatal("Nonfinite uncertainty in rotor-bath burn-in window");
        comparison->widest_interval = fmax(comparison->widest_interval, half_width);
        if (difference + half_width > comparison->upper_difference) {
            comparison->upper_difference = difference + half_width;
            comparison->observable = j;
        }
    }
}

/**
 * @brief Test adjacent windows and confirm agreement in an additional complete window.
 *
 * Double the number of batches when transitions or precision are insufficient
 * and a larger comparison and its confirmation fit in the remaining history.
 */
static bool check_windows(MiniMdBurnIn *burn_in, size_t step) {
    const size_t count = burn_in->batch_count;
    const size_t size = burn_in->window_size;
    const BurnInWindow later = summarize_window(burn_in->batches + count - size, size);
    const BurnInWindow earlier = summarize_window(burn_in->batches + count - 2 * size, size);
    WindowComparison comparison = {.has_transitions = true};
    compare_windows(&earlier, &later, &comparison);
    if (burn_in->confirming) {
        const BurnInWindow reference = summarize_window(burn_in->batches + count - 3 * size, size);
        compare_windows(&reference, &later, &comparison);
    }
    const bool agrees =
        comparison.has_transitions && comparison.upper_difference <= burn_in->tolerance;
    const bool confirmed = agrees && burn_in->confirming;
    const char *status = "difference";
    if (confirmed) {
        status = "confirmed";
    } else if (agrees) {
        status = "checking";
    } else if (!comparison.has_transitions) {
        status = "few_transitions";
    } else if (comparison.widest_interval >= burn_in->tolerance) {
        status = "uncertain";
    }
    MINI_MD_HISTORY_SUMMARY(
        "# ROTOR_BATH_BURN_IN_WINDOW end_step=%zu window_samples=%zu rises=%zu falls=%zu "
        "status=%s upper_difference=%.6g limiting=%s max_half_width=%.6g",
        step, size * burn_in->batch_size, later.batch.rises, later.batch.falls, status,
        comparison.upper_difference, observable_names[comparison.observable],
        comparison.widest_interval);
    for (size_t j = 0; j < BURN_IN_OBSERVABLES; ++j) {
        MINI_MD_HISTORY_SUMMARY(" %s=%.6g", observable_names[j], later.batch.mean[j]);
    }
    MINI_MD_HISTORY_SUMMARY("\n");

    burn_in->confirming = agrees;
    burn_in->next_check = count + size;
    const bool needs_more_data =
        !comparison.has_transitions || comparison.widest_interval >= burn_in->tolerance;
    const size_t doubled = 2 * size;
    if (needs_more_data && doubled <= burn_in->batch_capacity / 3) {
        const size_t next = burn_in->next_check > 2 * doubled ? burn_in->next_check : 2 * doubled;
        if (next <= burn_in->batch_capacity - doubled) {
            burn_in->window_size = doubled;
            burn_in->next_check = next;
        }
    }
    return confirmed;
}

/**
 * @brief Collect one phase point into online mini-MD burn-in diagnostics.
 *
 * The dipole is in atomic units. Its unit direction gives the normalized
 * permanent-dipole products at the two diagnostic lags. Changes of the nearest
 * rotational bin use a 0.75 hbar threshold to suppress oscillations at a
 * bin edge. Samples arrive in order starting at grid point zero.
 * @return True at the last sample of the control window that confirms the cutoff.
 */
bool mini_md_observe_burn_in(MiniMdBurnIn *burn_in, size_t step, double j, size_t active_atoms,
                             OrbitalVector velocity, const CartesianDipole *dipole) {
    const OrbitalVector d = {dipole->component[0], dipole->component[1], dipole->component[2]};
    const double norm = hypot(hypot(d.x, d.y), d.z);
    if (!(norm > 0.) || !isfinite(norm)) hawaii_fatal("Invalid dipole during rotor-bath burn-in");
    const OrbitalVector direction = {d.x / norm, d.y / norm, d.z / norm};
    const size_t ring_length = burn_in->dipole_ring_length;
    burn_in->dipole_ring[step % ring_length] = direction;
    if (step < ring_length - 1) return false;

    BurnInBatch *batch = &burn_in->active_batch;
    if (step == ring_length - 1) burn_in->previous_j_bin = round(j);
    if (fabs(j - burn_in->previous_j_bin) >= 0.75) {
        if (j > burn_in->previous_j_bin)
            ++batch->rises;
        else
            ++batch->falls;
        burn_in->previous_j_bin = round(j);
    }
    const double scaled_j = j / burn_in->thermal_j;
    const double values[BURN_IN_OBSERVABLES] = {
        [SCALED_J_SQUARED] = scaled_j * scaled_j,
        [J_BELOW_HALF_THERMAL] = scaled_j < 0.5,
        [J_BELOW_THERMAL] = scaled_j < 1.,
        [J_BELOW_ONE_AND_HALF_THERMAL] = scaled_j < 1.5,
        [J_BELOW_TWICE_THERMAL] = scaled_j < 2.,
        [LOG_ACTIVE_ATOMS] = log1p(active_atoms),
        [EMPTY_BATH] = active_atoms == 0,
        [MULTIPLE_ATOMS] = active_atoms >= 2,
        [SCALED_SPEED_SQUARED] = vector3_dot(velocity, velocity) / burn_in->thermal_speed_squared,
        [ROTATION_CORRELATION] = vector3_dot(
            direction, burn_in->dipole_ring[(step - burn_in->rotation_lag) % ring_length]),
        [ENCOUNTER_CORRELATION] = vector3_dot(
            direction, burn_in->dipole_ring[(step - burn_in->encounter_lag) % ring_length]),
    };
    for (size_t i = 0; i < BURN_IN_OBSERVABLES; ++i) {
        batch->mean[i] += values[i];
        if (!isfinite(batch->mean[i])) hawaii_fatal("Nonfinite rotor-bath burn-in statistic");
    }
    if (++burn_in->samples_in_batch < burn_in->batch_size) return false;

    for (size_t i = 0; i < BURN_IN_OBSERVABLES; ++i) {
        batch->mean[i] /= burn_in->batch_size;
    }
    assert(burn_in->batch_count < burn_in->batch_capacity);
    burn_in->batches[burn_in->batch_count++] = *batch;
    *batch = (BurnInBatch){0};
    burn_in->samples_in_batch = 0;
    return !burn_in->probing && burn_in->batch_count == burn_in->next_check &&
           check_windows(burn_in, step);
}

/** @brief Release temporary rotor-bath burn-in statistics. */
void mini_md_free_burn_in(MiniMdBurnIn *burn_in) {
    free(burn_in->batches);
    free(burn_in->dipole_ring);
    free(burn_in);
}
