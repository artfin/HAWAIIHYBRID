#include "mini_md_reservoir.h"

#include <inttypes.h>
#include <limits.h>

enum {
    THERMAL_RADIAL_CELLS = 512,
    THERMAL_COSINE_CELLS = 128,
    THERMAL_CELLS = THERMAL_RADIAL_CELLS * THERMAL_COSINE_CELLS,
};

OrbitalVector mini_md_draw_maxwell_velocity(double sigma) {
    const double x = generate_normal(sigma);
    const double y = generate_normal(sigma);
    const double z = generate_normal(sigma);
    return (OrbitalVector){x, y, z};
}

/** @brief Cubed radius at a radial cell edge, for integrating and sampling volume. */
static double thermal_radius_cubed(const MiniMdThermalFill *fill, size_t edge) {
    const double radius = fill->inner_radius + edge * fill->radial_step;
    return radius * radius * radius;
}

MiniMdThermalFill mini_md_prepare_thermal_fill(const CalcParams *params, double density,
                                               double thermal_energy) {
    if (density == 0.) return (MiniMdThermalFill){0};

    MiniMdThermalFill fill = {
        .inner_radius = params->sampler_Rmin,
        .radial_step = (params->R0 - params->sampler_Rmin) / THERMAL_RADIAL_CELLS,
        .cumulative_weight = atom_bath_grow(NULL, THERMAL_CELLS, sizeof(double)),
    };
    const double cosine_step = 2. / THERMAL_COSINE_CELLS;
    double cumulative = 0.;
    for (size_t ir = 0; ir < THERMAL_RADIAL_CELLS; ++ir) {
        const double lower = thermal_radius_cubed(&fill, ir);
        const double upper = thermal_radius_cubed(&fill, ir + 1);
        const double cell_volume = (2. * M_PI / 3.) * (upper - lower) * cosine_step;
        const double radius = cbrt(lower + (upper - lower) / 2.);
        for (size_t ic = 0; ic < THERMAL_COSINE_CELLS; ++ic) {
            const double cosine = -1. + (ic + 0.5) * cosine_step;
            // Pair PES arguments Phi, Theta, R, phi_CO, theta_CO with the rotor along z.
            double q[] = {0., acos(cosine), radius, 0., 0.};
            const double weight = cell_volume * exp(-pes(q) / thermal_energy);
            if (!isfinite(weight)) {
                hawaii_fatal(
                    "Nonfinite rotor-bath thermal weight at R=%.17g bohr, cos(gamma)=%.17g. "
                    "Check the PES domain and SAMPLER_RMIN",
                    radius, cosine);
            }
            cumulative += weight;
            fill.cumulative_weight[ir * THERMAL_COSINE_CELLS + ic] = cumulative;
        }
    }
    fill.mean_atoms = density * cumulative;
    if (!(fill.mean_atoms >= 0.) || !isfinite(fill.mean_atoms) || fill.mean_atoms >= INT_MAX) {
        hawaii_fatal("Invalid mean initial rotor-bath population: %.17g", fill.mean_atoms);
    }
    return fill;
}

/** @brief Draw a spatial cell according to its Boltzmann-weighted volume. */
static size_t draw_initial_atom_cell(const MiniMdThermalFill *fill) {
    const double total = fill->cumulative_weight[THERMAL_CELLS - 1];
    const double draw = fmin(mt_drand() * total, nextafter(total, 0.));
    size_t lower = 0, upper = THERMAL_CELLS;
    while (lower < upper) {
        const size_t middle = lower + (upper - lower) / 2;
        if (draw < fill->cumulative_weight[middle]) {
            upper = middle;
        } else {
            lower = middle + 1;
        }
    }
    return lower;
}

void mini_md_draw_initial_atoms(MiniMdBath *bath, const MiniMdThermalFill *fill,
                                double sigma_atom) {
    if (fill->mean_atoms == 0.) return;

    MoleculeSystem *ms = bath->trajectory.ms;
    assert(linear_atoms_count(ms) == 0);
    const OrbitalVector molecule_velocity = bath->centre_velocity;
    OrbitalVector axis, polar, azimuthal;
    vector3_spherical_basis(ms->m1.qp[IPHI], ms->m1.qp[ITHETA], &axis, &polar, &azimuthal);

    // Count a Poisson population by unit-rate exponential gaps over the mean exposure.
    double remaining = fill->mean_atoms;
    while (remaining > 0.) {
        remaining += log(generate_open_uniform());
        if (remaining <= 0.) break;

        const size_t cell = draw_initial_atom_cell(fill);
        const size_t ir = cell / THERMAL_COSINE_CELLS, ic = cell % THERMAL_COSINE_CELLS;
        const double lower = thermal_radius_cubed(fill, ir);
        const double upper = thermal_radius_cubed(fill, ir + 1);
        const double radius = cbrt(lower + (upper - lower) * mt_drand());
        const double cosine = -1. + (ic + generate_open_uniform()) * (2. / THERMAL_COSINE_CELLS);
        const double sine = sqrt((1. - cosine) * (1. + cosine));
        const double azimuth = 2. * M_PI * mt_drand();
        const OrbitalVector transverse =
            vector3_add(vector3_scale(cos(azimuth), polar), vector3_scale(sin(azimuth), azimuthal));
        const OrbitalVector direction =
            vector3_add(vector3_scale(cosine, axis), vector3_scale(sine, transverse));
        const OrbitalVector atom_velocity = mini_md_draw_maxwell_velocity(sigma_atom);
        const OrbitalVector momentum =
            vector3_scale(ms->mu, vector3_subtract(atom_velocity, molecule_velocity));
        double orbit[ATOM_ORBIT_QP];
        set_atom_pair_orbit(orbit, radius, direction, momentum);
        add_atom_in_lab(ms, orbit, &bath->centre_velocity);
    }
}

/**
 * @brief Sample a flux-weighted entrance at the current molecule velocity.
 *
 * Conditional mini-MD draws the atom from a mixture with weight
 * \f$(|\mathbf v|+|\mathbf V|) f_{\rm Ar}(\mathbf v)\f$ and accepts with
 * \f$|\mathbf v-\mathbf V|/(|\mathbf v|+|\mathbf V|)\f$. This gives the
 * relative-velocity law for crossings of the impact disk.
 */
static void draw_conditional_entry(const MiniMdBath *bath, OrbitalVector molecule_velocity,
                                   double sigma, double mean_speed, double orbit[ATOM_ORBIT_QP]) {
    const double molecule_speed = vector3_norm(molecule_velocity);
    OrbitalVector relative_velocity;
    double relative_speed;
    for (;;) {
        OrbitalVector atom;
        double atom_speed;
        /* Proposal proportional to (|v| + |V|) f_Ar(v). */
        if ((mean_speed + molecule_speed) * mt_drand() < molecule_speed) {
            atom = mini_md_draw_maxwell_velocity(sigma);
            atom_speed = vector3_norm(atom);
        } else {
            atom_speed = sample_flux_weighted_speed(sigma);
            const double phi = 2. * M_PI * mt_drand();
            const double theta = acos(2. * generate_open_uniform() - 1.);
            atom = vector3_scale(atom_speed, vector3_radial_unit(phi, theta));
        }
        relative_velocity = vector3_subtract(atom, molecule_velocity);
        relative_speed = vector3_norm(relative_velocity);
        if ((atom_speed + molecule_speed) * mt_drand() < relative_speed) {
            break;
        }
    }

    const OrbitalVector direction = {relative_velocity.x / relative_speed,
                                     relative_velocity.y / relative_speed,
                                     relative_velocity.z / relative_speed};
    const double radius = bath->params->R0;
    const double impact = radius * sqrt(mt_drand());
    const double phi = atan2(direction.y, direction.x);
    const double psi = 2. * M_PI * mt_drand();
    set_incoming_pair_orbit(orbit, bath->trajectory.ms->mu, radius, impact, relative_speed,
                            direction, phi, psi);
}

MiniMdArrivalClock mini_md_start_arrival_clock(const MiniMdBath *bath, const RotorBathGrid *grid) {
    MoleculeSystem *ms = bath->trajectory.ms;
    MiniMdArrivalClock clock = {.next = grid->horizon,
                                .first_entry = grid->horizon,
                                .peak = linear_atoms_count(ms),
                                .velocity = linear_atoms_lab_velocity(ms, bath->centre_velocity)};
    const double speed = sqrt(vector3_dot(clock.velocity, clock.velocity));
    clock.previous_increment =
        grid->exposure * mean_maxwell_relative_speed(speed, grid->sigma_atom);
    clock.hazard = -log(generate_open_uniform());
    return clock;
}

/**
 * @brief Advance the conditional mini-MD hazard on the time grid.
 *
 * Integrate the rate from the molecule's gas-frame speed by the trapezoidal
 * rule. A threshold crossing schedules an entrance at the current grid point.
 */
static void advance_arrival_clock(const MiniMdBath *bath, const RotorBathGrid *grid,
                                  MiniMdArrivalClock *clock, size_t step) {
    if (!step || step == grid->horizon) {
        return;
    }
    clock->velocity = linear_atoms_lab_velocity(bath->trajectory.ms, bath->centre_velocity);
    const double speed_squared = vector3_dot(clock->velocity, clock->velocity);
    const double increment =
        grid->exposure * mean_maxwell_relative_speed(sqrt(speed_squared), grid->sigma_atom);
    const double interval = (clock->previous_increment + increment) / 2.;
    clock->integrated_hazard += interval;
    clock->velocity_squared_sum += speed_squared;
    clock->previous_increment = increment;
    clock->hazard -= interval;
    if (clock->hazard <= 0.) {
        clock->next = step;
    }
}

/**
 * @brief Update the mini-MD reservoir and insert atoms due at one grid point.
 *
 * Called after sampling the dipole. Update the arrival clock using the
 * molecule velocity at this point and process all entrances due here in order.
 */
void mini_md_process_arrivals(MiniMdBath *bath, const RotorBathGrid *grid,
                              MiniMdArrivalClock *clock, size_t step) {
    advance_arrival_clock(bath, grid, clock, step);
    while (clock->next == step && step < grid->horizon) {
        double orbit[ATOM_ORBIT_QP];
        draw_conditional_entry(bath, clock->velocity, grid->sigma_atom, grid->mean_atom_speed,
                               orbit);
        if (step < clock->first_entry) {
            clock->first_entry = step;
        }
        clock->fingerprint += atom_entrance_fingerprint(orbit, step);
        mini_md_enter_atom(bath, orbit);
        ++clock->entered;
        const size_t count = linear_atoms_count(bath->trajectory.ms);
        if (count > clock->peak) {
            clock->peak = count;
        }
        // Carry surplus integrated intensity through multiple entrances at this grid point.
        clock->hazard -= log(generate_open_uniform());
        clock->next = clock->hazard <= 0. ? step : grid->horizon;
    }
}

/**
 * @brief Report the arrival diagnostics of a completed mini-MD history.
 *
 * Summarize arrivals and the molecular kinetic temperature in kelvin over the
 * sampled intervals. Write detailed statistics to the project log.
 */
void mini_md_report_arrival_statistics(const MiniMdBath *bath, const RotorBathGrid *grid,
                                       const MiniMdArrivalClock *clock) {
    const size_t intervals = grid->horizon - 1;
    double kinetic_temperature = 0.;
    if (intervals) {
        kinetic_temperature = kBinv_Hartree * bath->params->rotor_bath_molecule_mass *
                              clock->velocity_squared_sum / (3. * intervals);
    }
    if (!isfinite(clock->integrated_hazard) || !isfinite(kinetic_temperature)) {
        hawaii_fatal("Nonfinite mini-MD reservoir statistics");
    }
    MINI_MD_HISTORY_SUMMARY("  Bath arrivals = %zu, peak active atoms = %zu\n", clock->entered,
                            clock->peak);
    if (intervals) {
        MINI_MD_HISTORY_SUMMARY("  Rotor kinetic temperature = %.3g K\n", kinetic_temperature);
    }
    LOG_TO_FILE("# STATIONARY_RESERVOIR conditional=1 integrated_hazard=%.17g intervals=%zu "
                "co_kinetic_temperature_K=%.17g\n",
                clock->integrated_hazard, intervals, kinetic_temperature);
    LOG_TO_FILE("# ROTOR_BATH_HISTORY first=%zu entered=%zu peak=%zu checksum=%" PRIu64 "\n",
                clock->first_entry, clock->entered, clock->peak, clock->fingerprint);
}
