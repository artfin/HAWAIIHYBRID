#include "mini_md_bath.h"
#include "rotor_atom_orbits.h"

/**
 * @brief Sample the mini-MD Hamiltonian at the current active phase point.
 *
 * Return the change from the previous observation so the caller can attribute it
 * to propagation or a membership event.
 */
static double observe_mini_md_energy(MiniMdBath *bath) {
    const double energy = Hamiltonian(bath->trajectory.ms);
    if (!isfinite(energy)) {
        hawaii_fatal("Nonfinite mini-MD Hamiltonian at %.17g au", bath->time);
    }
    const double change = energy - bath->energy.current;
    bath->energy.current = energy;
    return change;
}

/**
 * @brief Start the requantized mini-MD bath with a free rotor.
 *
 * The first atom entrance initializes the pair solver at the event time.
 * Record the initial free-rotor energy.
 * @param[in,out] ms Requantized linear rotor and atom with the initial rotor phase point.
 * @param[in] params Rotor-bath settings borrowed for the lifetime of the bath.
 * @param[in] time Initial bath time in atomic units.
 */
MiniMdBath mini_md_init_bath(MoleculeSystem *ms, const CalcParams *params, double time) {
    assert(ms->m1.t == LINEAR_MOLECULE_REQ_INTEGER);
    linear_atoms_init(ms, params->rotor_bath_molecule_mass, params->rotor_bath_atom_mass);

    MiniMdBath bath = {.trajectory = init_trajectory_state(ms, params->cvode_tolerance),
                       .params = params,
                       .time = time};
    bath.trajectory.check_energy_conservation = false;
    observe_mini_md_energy(&bath);
    bath.energy.initial = bath.energy.current;
    return bath;
}

/** @brief Release the bath integrators and escape workspace. */
void mini_md_free_bath(MiniMdBath *bath) {
    free_trajectory(&bath->trajectory);
    free(bath->radial_momenta);
    free(bath->leaving);
    *bath = (MiniMdBath){0};
}

/**
 * @brief Insert an atom and restart the solver from the transformed phase point.
 *
 * Start a new fixed-composition energy segment.
 * @param[in] orbit Incoming atom's isolated-pair canonical coordinates in atomic units.
 */
void mini_md_enter_atom(MiniMdBath *bath, const double orbit[ORBITAL_QP_SIZE]) {
    MoleculeSystem *ms = bath->trajectory.ms;
    if (linear_atoms_count(ms) == 0) {
        Monomer *co = &ms->m1;
        memset(co->torque_cache, 0, co->torque_cache_len * sizeof(double));
        co->req_switch_counter = 0;
        bath->torque_step = 0;
        co->apply_requantization = true;
    }

    add_atom_in_lab(ms, orbit, &bath->centre_velocity);
    bath->energy.entry_change += observe_mini_md_energy(bath);
    bath->energy.segment_drift = 0.;
    check_cvode_status(reset_trajectory_from_system(&bath->trajectory, bath->time),
                       "CVODE at atom entrance");
}

bool mini_md_project_rotor(MiniMdBath *bath) {
    Monomer *co = &bath->trajectory.ms->m1;
    if (!co->apply_requantization) {
        return false;
    }

    const double before = monomer_kinetic_energy(co);
    monomer_apply_requantization(co);
    const double kappa = find_closest_integer(rotor_j(bath->trajectory.ms));
    const double inertia =
        rotor_effective_inertia(bath->params->rotor_bath_rigid_inertia, co->DJ, kappa);
    co->II[0] = inertia;
    co->II[1] = inertia;

    const double jump = monomer_kinetic_energy(co) - before;
    MiniMdBathEnergy *energy = &bath->energy;
    energy->current += jump;
    energy->projection_change += jump;
    energy->max_projection_change = fmax(energy->max_projection_change, fabs(jump));
    return true;
}

/**
 * @brief Evaluate the reference angles' pair gradient for a mini-MD event.
 *
 * The packed q is from the current molecular state. Both torque decisions use
 * this evaluation independently of the last RHS call.
 */
static void reference_pair_gradient(double *q, double gradient[2]) {
    double derivatives[(ATOM_ORBIT_QP + LINEAR_ROTOR_QP) / 2];
    dpes(q, derivatives);
    gradient[0] = derivatives[ATOM_ORBIT_QP / 2];
    gradient[1] = derivatives[ATOM_ORBIT_QP / 2 + 1];
}

void mini_md_sample_torque(MiniMdBath *bath) {
    MoleculeSystem *ms = bath->trajectory.ms;
    double total[2] = {0};
    for (size_t i = 1; i < ms->monomer_count; ++i) {
        double q[(ATOM_ORBIT_QP + LINEAR_ROTOR_QP) / 2];
        double gradient[2];
        extract_orbit_pair_q(ms, i, q);
        reference_pair_gradient(q, gradient);
        total[0] += gradient[0];
        total[1] += gradient[1];
    }
    memcpy(ms->m1.dVdq, total, sizeof(total));
    check_if_requantization_should_be_applied_to_monomer(&ms->m1, bath->torque_step++);
}

/** @brief Record the Hamiltonian change from one continuous mini-MD step. */
static void record_mini_md_drift(MiniMdBath *bath) {
    const double drift = observe_mini_md_energy(bath);
    MiniMdBathEnergy *energy = &bath->energy;
    energy->drift += drift;
    energy->segment_drift += drift;
    energy->max_segment_drift = fmax(energy->max_segment_drift, fabs(energy->segment_drift));
}

/**
 * @brief Advance the rotor-bath state to the next sampling or collision time.
 *
 * Rotate an isolated rotor analytically. With active atoms use the selected
 * CVODE solver, then apply the collision model's energy and torque rules.
 * Process entrances and departures separately at the returned time.
 * @param[in] tout Next sample time in atomic units.
 * @param[in] stop_time Time bound for CVODE in atomic units, typically the next entrance.
 */
void mini_md_advance_bath(MiniMdBath *bath, double tout, double stop_time) {
    if (linear_atoms_count(bath->trajectory.ms) == 0) {
        rotate_free_linear_rotor(&bath->trajectory.ms->m1, tout - bath->time);
        bath->time = tout;
        record_mini_md_drift(bath);
        return;
    }

    bath->trajectory.stop_time = stop_time;
    double actual = bath->time;
    const int status = make_step(&bath->trajectory, tout, &actual);
    if (status < 0) {
        hawaii_fatal("CVODE returned %d at %.17g au with %zu active atoms", status, actual,
                     linear_atoms_count(bath->trajectory.ms));
    }
    if (fabs(actual - tout) > 1e-7) {
        hawaii_fatal("CVODE missed the prescribed time");
    }
    bath->time = tout;

    record_mini_md_drift(bath);
    const bool projected = mini_md_project_rotor(bath);
    if (projected) {
        check_cvode_status(reset_trajectory_from_system(&bath->trajectory, actual),
                           "CVODE after projection");
    }

    mini_md_sample_torque(bath);
}

/**
 * @brief Test an outgoing orbit using its radial energy, pair potential and torque.
 *
 * Evaluate the gradient at the accepted phase point.
 */
static bool atom_can_escape(MoleculeSystem *ms, size_t index, double radial_momentum) {
    if (radial_momentum <= 0.) {
        return false;
    }

    Monomer co = ms->m1;
    double q[(ATOM_ORBIT_QP + LINEAR_ROTOR_QP) / 2];
    extract_orbit_pair_q(ms, index, q);
    const double radial_energy = radial_momentum * radial_momentum / (2. * ms->mu);
    if (!(fabs(pes(q)) < 1e-4 * radial_energy)) {
        return false;
    }

    double gradient[2];
    reference_pair_gradient(q, gradient);
    co.dVdq = gradient;
    return torque_monomer(&co) < co.torque_limit;
}

/**
 * @brief Remove outgoing atoms that meet the escape criterion and restart the survivors.
 *
 * Account for the exit energy and project the rotor when it becomes free.
 */
void mini_md_depart_atoms(MiniMdBath *bath) {
    MoleculeSystem *ms = bath->trajectory.ms;
    const size_t count = linear_atoms_count(ms);
    const double escape_radius = bath->params->rotor_bath_escape_radius;
    bool outside = false;
    for (size_t i = 1; i <= count; ++i) {
        outside |= molecule_system_orbit(ms, i)[IR] >= escape_radius;
    }
    if (!outside) {
        return;
    }

    if (count > 1 && count > bath->escape_capacity) {
        if (count > SIZE_MAX / 2) {
            hawaii_fatal("Atom escape workspace overflow");
        }
        const size_t capacity = 2 * count;
        bath->radial_momenta =
            atom_bath_grow(bath->radial_momenta, capacity, sizeof(*bath->radial_momenta));
        bath->leaving = atom_bath_grow(bath->leaving, capacity, sizeof(*bath->leaving));
        bath->escape_capacity = capacity;
    }

    double single_radial = 0.;
    double *radial = count == 1 ? &single_radial : bath->radial_momenta;
    atom_radial_momenta(ms, radial);
    bool single_leaving = false;
    bool *leaving = count == 1 ? &single_leaving : bath->leaving;
    size_t exits = 0;
    for (size_t i = 0; i < count; ++i) {
        const double *orbit = molecule_system_orbit(ms, i + 1);
        leaving[i] = orbit[IR] >= escape_radius && atom_can_escape(ms, i + 1, radial[i]);
        exits += leaving[i];
    }
    if (!exits) {
        return;
    }

    remove_atoms_in_lab(ms, leaving, &bath->centre_velocity);
    bath->energy.exit_change += observe_mini_md_energy(bath);
    bath->energy.segment_drift = 0.;
    if (exits == count) {
        ms->m1.apply_requantization = true;
        mini_md_project_rotor(bath);
    }
    if (exits < count) {
        check_cvode_status(reset_trajectory_from_system(&bath->trajectory, bath->time),
                           "CVODE at atom exit");
    }
}

/** @brief Compute the unaccounted energy change of the active mini-MD system. */
double mini_md_bath_energy_residual(const MiniMdBathEnergy *energy) {
    return energy->current - energy->initial -
           (energy->drift + energy->entry_change + energy->exit_change + energy->projection_change);
}
