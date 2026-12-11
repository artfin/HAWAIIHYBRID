#include "mini_md_reservoir.h"

/**
 * @brief Draw a laboratory velocity from the Maxwell gas distribution.
 *
 * Conditional mini-MD uses this for the initial molecule and for the unweighted
 * part of the atom proposal.
 */
static OrbitalVector maxwell_velocity(double sigma) {
    const double x = generate_normal(sigma);
    const double y = generate_normal(sigma);
    const double z = generate_normal(sigma);
    return (OrbitalVector){x, y, z};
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
            atom = maxwell_velocity(sigma);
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

/**
 * @brief Initialize the conditional reservoir with a thermal molecule.
 *
 * Use the gas-frame velocity and the first unit-exponential arrival threshold.
 */
MiniMdArrivalClock mini_md_start_arrival_clock(MiniMdBath *bath, const RotorBathGrid *grid) {
    MiniMdArrivalClock clock = {.next = grid->horizon, .first_entry = grid->horizon};
    bath->centre_velocity = maxwell_velocity(grid->sigma_molecule);
    clock.velocity = bath->centre_velocity;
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
 * @brief Transfer the mini-MD arrival diagnostics to the trace metadata.
 *
 * Report the integrated conditional hazard and the molecule kinetic
 * temperature in kelvin over the sampled intervals.
 */
void mini_md_collect_arrival_statistics(const RotorBathGrid *grid, const MiniMdArrivalClock *clock,
                                        MiniMdMetadata *metadata) {
    const CalcParams *params = metadata->params;
    metadata->first_entry = clock->first_entry;
    metadata->entered = clock->entered;
    metadata->peak = clock->peak;
    metadata->entrance_fingerprint = clock->fingerprint;
    const size_t intervals = grid->horizon - 1;
    metadata->hazard_intervals = intervals;
    metadata->integrated_hazard = clock->integrated_hazard;
    if (intervals) {
        metadata->kinetic_temperature = kBinv_Hartree * params->rotor_bath_molecule_mass *
                                        clock->velocity_squared_sum / (3. * intervals);
    }
}
