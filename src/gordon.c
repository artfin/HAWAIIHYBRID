#include "gordon.h"

#include "gordon_scattering.h"
#include "flux.h"
#include "vector3.h"

#include <inttypes.h>

/** @brief Locate the outgoing zero of R - R0 on the native pair trajectory. */
static double outer_crossing(Array state, const void *data) {
    const CalcParams *params = data;
    return state.data[IR] - params->R0;
}

typedef struct {
    double sigma;
    size_t j;
    GordonLineStats *stats;
    OrbitalVector initial_axis, initial_total;
    double initial_l[3], initial_energy, elapsed;
    int cvode_status;
} GordonEncounter;

/** @brief Prepare a native pair for one fixed-J scattering draw in atomic units. */
static void sample_pair(Trajectory *traj, const CalcParams *params, void *data) {
    const GordonEncounter *encounter = data;
    MoleculeSystem *ms = traj->ms;
    const double impact = params->impact_parameter_max * sqrt(mt_drand());
    const double speed = sample_flux_weighted_speed(encounter->sigma);

    // Global isotropy allows the incidence direction and impact plane to be fixed.
    const double flight_to_closest =
        set_incoming_pair_orbit(ms->intermolecular_qp, ms->mu, params->R0, impact, speed,
                                (OrbitalVector){1., 0., 0.}, 0., M_PI / 2.);
    sample_rotor_at_fixed_j(&ms->m1, (double)encounter->j + 1.);
    // Use the same free closest-approach phase when checking a different sphere radius.
    rotate_free_linear_rotor(&ms->m1, -flight_to_closest);
}

/** @brief Return the space-fixed molecular axis as a Cartesian unit vector. */
static OrbitalVector rotor_axis(const Monomer *rotor) {
    return vector3_radial_unit(rotor->qp[IPHI], rotor->qp[ITHETA]);
}

/** @brief Measure the native pair's total angular momentum in units of hbar. */
static OrbitalVector total_angular_momentum(MoleculeSystem *ms, const double rotor_j[3]) {
    double orbital_j[3];
    j_orbital(ms, orbital_j);
    return (OrbitalVector){rotor_j[0] + orbital_j[0], rotor_j[1] + orbital_j[1],
                           rotor_j[2] + orbital_j[2]};
}

/** @brief Include every draw and the allowed loss range for unresolved outcomes. */
static void add_loss(GordonLineStats *stats, double midpoint, double radius, size_t outcome) {
    stats->sums[GORDON_LOSS] += midpoint;
    stats->sums[GORDON_LOSS_SQUARED] += midpoint * midpoint;
    stats->sums[GORDON_LOSS_RADIUS] += radius;
    ++stats->counts[outcome];
}

/**
 * @brief Propagate a Gordon encounter to the outgoing sphere or its time horizon.
 *
 * Resume CVODE on the same trajectory when it reaches its per-call step limit
 * with forward progress. Preserve the entry quantities needed by the optical
 * weight. Return READY even for an unresolved encounter so its allowed loss
 * interval enters the mean.
 */
static int propagate_gordon_encounter(Trajectory *traj, const CalcParams *params, bool first,
                                      void *data) {
    GordonEncounter *encounter = data;
    MoleculeSystem *ms = traj->ms;
    if (first) {
        const int status = trajectory_set_event(traj, outer_crossing, params, 1);
        if (status < 0) return status;
    }

    encounter->initial_axis = rotor_axis(&ms->m1);
    j_monomer(&ms->m1, encounter->initial_l);
    const double *l = encounter->initial_l;
    flux_record_angular_momentum(&ms->m1.jini_histogram,
                                 vector3_norm((OrbitalVector){l[0], l[1], l[2]}));
    encounter->initial_total = total_angular_momentum(ms, encounter->initial_l);
    encounter->initial_energy = Hamiltonian(ms);
    encounter->elapsed = 0.;
    double previous_time;
    do {
        previous_time = encounter->elapsed;
        encounter->cvode_status = make_step(traj, traj->stop_time, &encounter->elapsed);
    } while (encounter->cvode_status == CV_TOO_MUCH_WORK && isfinite(encounter->elapsed) &&
             encounter->elapsed > previous_time);
    return FLUX_ENCOUNTER_READY;
}

/** @brief Include an optical loss or its allowed interval in the Gordon estimate. */
static void accumulate_gordon_encounter(Trajectory *traj, const CalcParams *params, void *data) {
    (void)params;
    const GordonEncounter *encounter = data;
    MoleculeSystem *ms = traj->ms;
    GordonLineStats *stats = encounter->stats;
    if (encounter->cvode_status != CV_ROOT_RETURN) {
        const size_t outcome = encounter->cvode_status < 0 ? GORDON_SOLVER_ERROR : GORDON_TIMEOUT;
        add_loss(stats, 1., 1., outcome);
        return;
    }

    const OrbitalVector final_axis = rotor_axis(&ms->m1);
    double final_l[3];
    j_monomer(&ms->m1, final_l);
    flux_record_angular_momentum(&ms->m1.jfin_histogram,
                                 vector3_norm((OrbitalVector){final_l[0], final_l[1], final_l[2]}));
    const OrbitalVector final_total = total_angular_momentum(ms, final_l);
    const double energy_error = fabs(Hamiltonian(ms) - encounter->initial_energy);
    const double momentum_error =
        vector3_norm(vector3_subtract(final_total, encounter->initial_total));
    if (!isfinite(energy_error) || !isfinite(momentum_error)) {
        add_loss(stats, 1., 1., GORDON_SOLVER_ERROR);
        return;
    }
    stats->maxima[GORDON_ENERGY_ERROR] = fmax(stats->maxima[GORDON_ENERGY_ERROR], energy_error);
    stats->maxima[GORDON_MOMENTUM_ERROR] =
        fmax(stats->maxima[GORDON_MOMENTUM_ERROR], momentum_error);

    const OrbitalVector initial_axis = encounter->initial_axis;
    const double e0[3] = {initial_axis.x, initial_axis.y, initial_axis.z};
    const double e1[3] = {final_axis.x, final_axis.y, final_axis.z};
    GordonScattering result;
    const GordonScatteringStatus phase_status = gordon_scattering(
        e0, e1, encounter->initial_l, final_l, ms->m1.II[0], encounter->elapsed, &result);
    if (phase_status == GORDON_SCATTERING_OK) {
        add_loss(stats, result.weight, 0., GORDON_CLOSED);
    } else if (phase_status == GORDON_SCATTERING_UNDEFINED_PHASE) {
        const double half_range = .5 * (result.weight_upper - result.weight_lower);
        add_loss(stats, result.weight, half_range, GORDON_PHASE_ERROR);
    } else {
        add_loss(stats, 1., 1., GORDON_PHASE_ERROR);
    }
}

/**
 * @brief Run the FLUX encounter loop for one Gordon rotational line R(j).
 *
 * Each included contribution is an optical loss or the midpoint of its allowed interval.
 * @return A negative status when solver setup fails.
 */
int gordon_sample_collisions(Trajectory *traj, const CalcParams *params, double sigma, size_t j,
                             size_t samples, GordonLineStats *stats) {
    static const FluxEncounterOps ops = {
        .sample = sample_pair,
        .propagate = propagate_gordon_encounter,
        .accumulate = accumulate_gordon_encounter,
    };
    GordonEncounter encounter = {.sigma = sigma, .j = j, .stats = stats};
    return flux_collect(traj, params, &ops, &encounter, samples);
}

/**
 * @brief Report the Gordon-specific model and encounter settings.
 * @param stop_time Integration horizon in atomic time units.
 * @param mean_speed Mean thermal relative speed in atomic units.
 */
void gordon_log_settings(const CalcParams *params, double stop_time, double mean_speed) {
    PRINT0("  Theory: Gordon (1966), Eq. (2.14)\n"
           "  Rotational phase: Ivanov and Buzykin (2013), Appendix A\n"
           "  Initial rotor angular momentum: (J + 1) hbar\n"
           "  Relative speeds: flux-weighted Maxwell distribution\n");
    PRINT0("  Buffer pressure: %.9g Torr\n"
           "  Maximum impact parameter: %.9g bohr\n"
           "  Encounter time limit: %.9g a.u.\n"
           "  Thermal mean relative speed: %.9g m/s\n",
           params->gordon_pressure_torr, params->impact_parameter_max, stop_time,
           mean_speed * ALU / ATU);
}

/**
 * @brief Label the columns and gas conditions of a Gordon linewidth table.
 * @param temperature Gas temperature in kelvin.
 * @param pressure_torr Partial pressure of the atomic buffer gas in Torr.
 * @return Nonzero on a write failure.
 */
int gordon_write_header(FILE *output, double temperature, double pressure_torr) {
    return fprintf(output,
                   "# Gordon linewidths at T = %.12g K, buffer pressure = %.12g Torr\n"
                   "# J_lower  HWHM (cm^-1)\n",
                   temperature, pressure_torr) < 0;
}

/**
 * @brief Write J and the Gordon HWHM in cm⁻¹ and log the estimator diagnostics.
 *
 * The width uses the midpoint of each unresolved outcome interval. The log reports
 * the Monte Carlo standard error and the half-range due to unresolved draws separately.
 * A full optical-loss interval [0, 2] for the ensemble prevents publication.
 * @param temperature Gas temperature in kelvin.
 * @return Nonzero for an unconstrained estimate or a write failure.
 */
int gordon_write_line(FILE *output, const CalcParams *params, double temperature, double mean_speed,
                      size_t j, const GordonLineStats *stats) {
    const uint64_t attempts = stats->counts[GORDON_CLOSED] + stats->counts[GORDON_TIMEOUT] +
                              stats->counts[GORDON_SOLVER_ERROR] +
                              stats->counts[GORDON_PHASE_ERROR];
    const double count = (double)attempts;
    const double mean = stats->sums[GORDON_LOSS] / count;
    const double variance = fmax(0., stats->sums[GORDON_LOSS_SQUARED] / count - mean * mean);
    const double standard_error = sqrt(variance / (count - 1.));
    const double unresolved_radius = stats->sums[GORDON_LOSS_RADIUS] / count;

    const double area = M_PI * params->impact_parameter_max * params->impact_parameter_max;
    const double area_angstrom2 = area * BohrToAng * BohrToAng;
    const double rate_m3_s = area * mean_speed * ALU * ALU * ALU / ATU;
    const double density_atm = 101325. / (Boltzmann * temperature);
    const double coefficient_scale = density_atm * rate_m3_s / (2. * M_PI * LightSpeed_cm);
    const double width_scale = coefficient_scale * params->gordon_pressure_torr / 760.;

    PRINT0("  Contributions: %" PRIu64 " (resolved %" PRIu64 ", timeouts %" PRIu64
           ", solver failures %" PRIu64 ", phase unresolved %" PRIu64 ")\n",
           attempts, stats->counts[GORDON_CLOSED], stats->counts[GORDON_TIMEOUT],
           stats->counts[GORDON_SOLVER_ERROR], stats->counts[GORDON_PHASE_ERROR]);

    // Each draw's optical-loss half-range is at most one. An average of one
    // leaves the mean entirely unconstrained.
    if (unresolved_radius >= 1.) {
        ERROR("Gordon R(%zu) has no constrained optical weights.\n", j);
        PRINT0("  HWHM bounds: [0, %.6g] cm^-1\n", 2. * width_scale);
        return 1;
    }

    const double width = width_scale * mean;
    if (fprintf(output, "%zu %.12g\n", j, width) < 0) return 1;

    PRINT0("  HWHM: %.6g cm^-1 (Monte Carlo SE %.3g, unresolved half-range %.3g)\n", width,
           width_scale * standard_error, width_scale * unresolved_radius);
    PRINT0("  Optical cross section: %.6g A^2, rate coefficient: %.6g cm^3/s\n"
           "  Broadening coefficient: %.6g cm^-1/atm\n",
           area_angstrom2 * mean, rate_m3_s * 1e6 * mean, coefficient_scale * mean);
    PRINT0("  Maximum endpoint changes: energy %.3g hartree, total angular momentum %.3g hbar\n",
           stats->maxima[GORDON_ENERGY_ERROR], stats->maxima[GORDON_MOMENTUM_ERROR]);
    return 0;
}
