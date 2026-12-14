#define _GNU_SOURCE

#include "dipole_correlation.h"
#include "mini_md_bath.h"
#include "mini_md_burn_in.h"
#include "rotor_atom_orbits.h"

enum { TEST_ATOMS = 9 };
static const double inertia = 57080.;

/**
 * @brief Check the mini-MD carrier frequency against adjacent rotor energies.
 *
 * Test several R-branch lines and the rigid and zero-angular-momentum limits.
 */
int test_rotor_distortion(int argc, char **argv) {
    UNUSED(argc);
    UNUSED(argv);
    const double rigid_inertia = II_CO, distortion = D_CO;
    const double b = Planck / (8. * M_PI * M_PI * rigid_inertia * AMU * ALU * ALU * LightSpeed_cm);
    const int lines[] = {0, 1, 10, 20, 30};
    for (size_t i = 0; i < sizeof(lines) / sizeof(lines[0]); ++i) {
        double kappa = lines[i] + 1.;
        double lower = (kappa - 1.) * kappa, upper = kappa * (kappa + 1.);
        double expected =
            (b * upper - distortion * upper * upper) - (b * lower - distortion * lower * lower);
        double effective_inertia = rotor_effective_inertia(rigid_inertia, distortion, kappa);
        double actual = 2. * b * kappa * rigid_inertia / effective_inertia;
        if (fabs(actual - expected) > 1e-11) {
            hawaii_fatal("Incorrect distorted free frequency for R(%d): %.15g versus %.15g",
                         lines[i], actual, expected);
        }
    }
    if (rotor_effective_inertia(rigid_inertia, distortion, 0.) != rigid_inertia ||
        rotor_effective_inertia(rigid_inertia, 0., 20.) != rigid_inertia) {
        hawaii_fatal("Distortion changed the zero-angular-momentum or rigid limit");
    }
    puts("Verified centrifugal distortion against the free-rotor energy differences.");
    return 0;
}

/**
 * @brief Supply a smooth anisotropic PES for fixed mini-MD test configurations.
 *
 * The model gives both radial and angular derivatives for the reference checks.
 */
static double potential(double *q) {
    return .001 * exp(-q[2] / 10.) *
           (cos(q[1]) * cos(q[4]) + sin(q[1]) * sin(q[4]) * cos(q[0] - q[3]));
}

/**
 * @brief Evaluate the analytic gradient of the fixed-state mini-MD test PES.
 *
 * Use this in the production RHS for comparison against finite differences.
 */
static void gradient(double *q, double *dV) {
    double weight = .001 * exp(-q[2] / 10.);
    double s1 = sin(q[1]), s2 = sin(q[4]), c1 = cos(q[1]), c2 = cos(q[4]);
    double ca = cos(q[0] - q[3]);
    dV[0] = -weight * s1 * s2 * sin(q[0] - q[3]);
    dV[1] = weight * (-s1 * c2 + c1 * s2 * ca);
    dV[2] = -potential(q) / 10.;
    dV[3] = -dV[0];
    dV[4] = weight * (-c1 * s2 + s1 * c2 * ca);
}

/**
 * @brief Independently convert orbit momenta for the mini-MD checks.
 *
 * Use explicit components to verify the production momentum transformation
 * and the active Hamiltonian.
 */
static void cartesian_p(const double *y, double p[3]) {
    double r = y[IR], azimuth = y[IPHI], polar = y[ITHETA];
    double a = y[IPTHETA] / r, b = y[IPPHI] / (r * sin(polar));
    double planar = y[IPR] * sin(polar) + a * cos(polar);
    p[0] = planar * cos(azimuth) - b * sin(azimuth);
    p[1] = planar * sin(azimuth) + b * cos(azimuth);
    p[2] = y[IPR] * cos(polar) - a * sin(polar);
}

/**
 * @brief Compute a reference Hamiltonian for the fixed mini-MD state.
 *
 * Finite differences of this independent energy check the shared canonical RHS.
 */
static double total_energy(const double *y, size_t count, double molecule_mass, double atom_mass) {
    const double *rotor = y + ATOM_ORBIT_QP * count;
    double s = sin(rotor[ITHETA]);
    double energy =
        (rotor[IPTHETA] * rotor[IPTHETA] + rotor[IPPHI] * rotor[IPPHI] / (s * s)) / (2. * inertia);
    double momentum_sum[3] = {0};
    for (size_t i = 0; i < count; ++i) {
        const double *orbit = y + ATOM_ORBIT_QP * i;
        double p[3],
            coordinates[] = {orbit[IPHI], orbit[ITHETA], orbit[IR], rotor[IPHI], rotor[ITHETA]};
        cartesian_p(orbit, p);
        for (size_t k = 0; k < 3; ++k) {
            momentum_sum[k] += p[k];
            energy += p[k] * p[k] / (2. * atom_mass);
        }
        energy += potential(coordinates);
    }
    for (size_t k = 0; k < 3; ++k) {
        energy += momentum_sum[k] * momentum_sum[k] / (2. * molecule_mass);
    }
    return energy;
}

/**
 * @brief Compare the shared mini-MD RHS with numerical Hamiltonian derivatives.
 *
 * Verify the native pair rates in the one-atom limit and check the energy at
 * each active occupancy.
 */
static double check_rhs(MoleculeSystem *ms, double molecule_mass, double atom_mass) {
    size_t size = molecule_system_qp_size(ms), count = linear_atoms_count(ms);
    N_Vector qp = make_vector(size), dy = make_vector(size);
    double *values = N_VGetArrayPointer(qp), *deriv = N_VGetArrayPointer(dy);
    get_qp_from_ms(ms, &(Array){.data = values, .n = size});
    const double expected_energy = total_energy(values, count, molecule_mass, atom_mass);
    const double actual_energy = Hamiltonian(ms);
    if (!isfinite(actual_energy) || fabs(actual_energy - expected_energy) > 1e-12) {
        hawaii_fatal("Incorrect active Hamiltonian for %zu atoms: %.17g versus %.17g", count,
                     actual_energy, expected_energy);
    }
    if (rhs(0., qp, dy, ms)) {
        hawaii_fatal("Cannot evaluate the shared rhs");
    }
    if (count == 1) {
        double pair_rates[ATOM_ORBIT_QP + LINEAR_ROTOR_QP];
        rhsIntermolecular(ms, pair_rates);
        rhsMonomer(&ms->m1, pair_rates + ATOM_ORBIT_QP);
        rhsMonomer(&ms->m2, pair_rates + size);
        if (memcmp(deriv, pair_rates, sizeof(pair_rates))) {
            hawaii_fatal("The shared rhs changed the native pair rates");
        }
    }
    double maximum = 0.;
    for (size_t i = 0; i < size; ++i) {
        double original = values[i], h = 1e-4 * fmax(1., fabs(original));
        values[i] = original + 2 * h;
        double p2 = total_energy(values, count, molecule_mass, atom_mass);
        values[i] = original + h;
        double p1 = total_energy(values, count, molecule_mass, atom_mass);
        values[i] = original - h;
        double m1 = total_energy(values, count, molecule_mass, atom_mass);
        values[i] = original - 2 * h;
        double m2 = total_energy(values, count, molecule_mass, atom_mass);
        values[i] = original;
        double numerical = (-p2 + 8 * p1 - 8 * m1 + m2) / (12 * h);
        double analytic = i % 2 ? deriv[i - 1] : -deriv[i + 1];
        if (!isfinite(analytic) || !isfinite(numerical)) {
            hawaii_fatal("Nonfinite Hamiltonian derivative");
        }
        maximum = fmax(maximum, fabs(numerical - analytic));
    }
    if (maximum > 1e-10) {
        hawaii_fatal("Hamilton's equations differ by %.17g", maximum);
    }
    N_VDestroy(qp);
    N_VDestroy(dy);
    return maximum;
}

/**
 * @brief Check pair momenta before and after mini-MD membership changes.
 *
 * The Cartesian comparison verifies that changing the active centre of mass
 * preserves each retained relative velocity.
 */
static double check_pair_momenta(MoleculeSystem *system, double reference[][ATOM_ORBIT_QP],
                                 double mu, double molecule_mass, double atom_mass) {
    const size_t count = linear_atoms_count(system);
    double momenta[TEST_ATOMS][3], radial[TEST_ATOMS], sum[3] = {0};
    for (size_t i = 0; i < count; ++i) {
        cartesian_p(molecule_system_orbit(system, i + 1), momenta[i]);
        for (size_t k = 0; k < 3; ++k) {
            sum[k] += momenta[i][k];
        }
    }
    atom_radial_momenta(system, radial);
    double maximum = 0.;
    for (size_t i = 0; i < count; ++i) {
        const double *qp = molecule_system_orbit(system, i + 1);
        double pair_p[3];
        cartesian_p(reference[i], pair_p);
        if (reference[i][IPHI] != qp[IPHI] || reference[i][ITHETA] != qp[ITHETA] ||
            reference[i][IR] != qp[IR]) {
            hawaii_fatal("Membership change moved a retained atom");
        }
        for (size_t k = 0; k < 3; ++k) {
            double pair_component =
                (mu / atom_mass) * momenta[i][k] + (mu / molecule_mass) * sum[k];
            if (!isfinite(pair_component)) {
                hawaii_fatal("Nonfinite canonical impulse after membership change");
            }
            maximum = fmax(maximum, fabs(pair_p[k] - pair_component));
        }
        if (!isfinite(radial[i])) {
            hawaii_fatal("Nonfinite radial pair momentum");
        }
        maximum = fmax(maximum, fabs(radial[i] - reference[i][IPR]));
    }
    if (maximum > 1e-12) {
        hawaii_fatal("Membership change altered the pair momentum by %.17g", maximum);
    }
    return maximum;
}

/**
 * @brief Test fixed mini-MD phase points with a specified molecule and atom mass.
 *
 * Cover the empty bath, native pair, and multiple active atoms, including
 * promotion of a surviving orbit.
 */
static void check_mass_pair(double molecule_mass, double atom_mass, MonomerType type) {
    const double mu = molecule_mass * atom_mass / (molecule_mass + atom_mass);
    Monomer molecule = {.t = type, .II = {inertia, inertia, 0.}, .torque_cache_len = 4};
    Monomer atom = {.t = ATOM};
    MoleculeSystem pair = init_ms_from_monomers(mu, &molecule, &atom, 246711);
    const double rotor[] = {-0.1, 0.81, 0.93, -1.72};
    memcpy(pair.m1.qp, rotor, sizeof(rotor));
    linear_atoms_init(&pair, molecule_mass, atom_mass);
    double max_rhs = check_rhs(&pair, molecule_mass, atom_mass), max_pair_momentum = 0.;
    double reference[TEST_ATOMS][ATOM_ORBIT_QP];
    for (size_t i = 0; i < TEST_ATOMS; ++i) {
        const double entry[] = {0.7 + .17 * i, .19 + i,     1.1 + .062 * i,
                                6. - i,        9. + .4 * i, -9. + .8 * i};
        memcpy(reference[i], entry, sizeof(entry));
        add_atom(&pair, entry);
        if (memcmp(pair.m1.qp, rotor, sizeof(rotor))) {
            hawaii_fatal("Atom entrance changed the rotor");
        }
        max_pair_momentum = fmax(
            max_pair_momentum, check_pair_momenta(&pair, reference, mu, molecule_mass, atom_mass));
        max_rhs = fmax(max_rhs, check_rhs(&pair, molecule_mass, atom_mass));
    }
    remove_atom(&pair, 4);
    memmove(reference[4], reference[5], (TEST_ATOMS - 5) * sizeof(*reference));
    if (linear_atoms_count(&pair) != TEST_ATOMS - 1) {
        hawaii_fatal("Incorrect count after remove_atom");
    }
    max_pair_momentum =
        fmax(max_pair_momentum, check_pair_momenta(&pair, reference, mu, molecule_mass, atom_mass));
    const bool leaving[] = {true, false, true, false, true, false, true, true};
    remove_atoms(&pair, leaving);
    size_t kept = 0;
    for (size_t i = 0; i < TEST_ATOMS - 1; ++i) {
        if (!leaving[i]) {
            memcpy(reference[kept], reference[i], sizeof(*reference));
            ++kept;
        }
    }
    if (linear_atoms_count(&pair) != kept) {
        hawaii_fatal("Incorrect count after remove_atoms");
    }
    while (linear_atoms_count(&pair)) {
        max_pair_momentum = fmax(
            max_pair_momentum, check_pair_momenta(&pair, reference, mu, molecule_mass, atom_mass));
        if (memcmp(pair.m1.qp, rotor, sizeof(rotor))) {
            hawaii_fatal("Atom exit changed the rotor");
        }
        max_rhs = fmax(max_rhs, check_rhs(&pair, molecule_mass, atom_mass));
        remove_atom(&pair, linear_atoms_count(&pair) - 1);
    }
    max_rhs = fmax(max_rhs, check_rhs(&pair, molecule_mass, atom_mass));
    free_ms(&pair);
    printf("Verified shared rhs for N=0..%d, M=%g, m=%g. Hamiltonian error %.3g, pair momentum "
           "error %.3g\n",
           TEST_ATOMS, molecule_mass, atom_mass, max_rhs, max_pair_momentum);
}

static double zero_potential(double *q) {
    UNUSED(q);
    return 0.;
}

static void zero_gradient(double *q, double *dVdq) {
    UNUSED(q);
    memset(dVdq, 0, (ATOM_ORBIT_QP + LINEAR_ROTOR_QP) / 2 * sizeof(double));
}

/**
 * @brief Exercise mini-MD solver stepping after the first active atom escapes.
 *
 * The surviving atom must move to the native pair slot and continue propagation.
 */
static void check_m2_departure(void) {
    const double mu = m_CO * m_Ar / (m_CO + m_Ar);
    const CalcParams params = {.R0 = 40.,
                               .rotor_bath_molecule_mass = m_CO,
                               .rotor_bath_atom_mass = m_Ar,
                               .rotor_bath_rigid_inertia = inertia,
                               .sampling_time = .5,
                               .cvode_tolerance = 1e-10};
    Monomer co = {.t = LINEAR_MOLECULE_REQ_INTEGER,
                  .II = {inertia, inertia, 0.},
                  .torque_limit = 1e-6,
                  .torque_cache_len = 4};
    Monomer ar = {.t = ATOM};
    MoleculeSystem system = init_ms_from_monomers(mu, &co, &ar, 246711);
    const double rotor[] = {.2, 2., M_PI / 2, 0.};
    memcpy(system.m1.qp, rotor, sizeof(rotor));
    MiniMdBath bath = mini_md_init_bath(&system, &params, 0.);

    const double outgoing[ATOM_ORBIT_QP] = {.4, .8, 1.2, .6, 70., 24.};
    const double survivor[ATOM_ORBIT_QP] = {.9, .3, 1.4, .1, 30., -12.};
    mini_md_enter_atom(&bath, outgoing);
    const void *pair_solver = bath.trajectory.cvode_mem;
    double sampled_orbit[ATOM_ORBIT_QP];
    const double sigma = sqrt(300. / (kBinv_Hartree * mu));
    sample_incoming_pair_orbit(sampled_orbit, mu, params.R0, sigma);
    if (memcmp(system.intermolecular_qp, outgoing, sizeof(outgoing))) {
        hawaii_fatal("Sampling an entry overwrote the active m2 orbit");
    }
    mini_md_enter_atom(&bath, survivor);
    if (system.monomer_count != 3 || bath.trajectory.DIM != 16 ||
        bath.trajectory.cvode_mem == pair_solver) {
        hawaii_fatal("Adding the second Ar did not select a distinct 16-coordinate solver");
    }

    /* Mark the second Ar's monomer slot so moving only the orbit cannot pass. */
    system.extra[0].monomer.initial_j = 7.;
    mini_md_advance_bath(&bath, .5, 2.);
    double p_outgoing[3], p_survivor[3], survivor_qp[ATOM_ORBIT_QP], rotor_at_exit[LINEAR_ROTOR_QP];
    memcpy(survivor_qp, system.extra[0].qp, sizeof(survivor_qp));
    memcpy(rotor_at_exit, system.m1.qp, sizeof(rotor_at_exit));
    cartesian_p(system.intermolecular_qp, p_outgoing);
    cartesian_p(survivor_qp, p_survivor);

    mini_md_depart_atoms(&bath);
    if (system.monomer_count != 2 || molecule_system_qp_size(&system) != 10 ||
        system.m2.index != 2 || system.m2.t != ATOM || system.m2.mass != m_Ar ||
        system.m2.initial_j != 7.) {
        hawaii_fatal("The surviving Ar was not promoted into m2");
    }
    for (size_t k = 0; k < ATOM_ORBIT_QP; k += 2) {
        if (system.intermolecular_qp[k] != survivor_qp[k]) {
            hawaii_fatal("Promoting m2 moved the surviving Ar");
        }
    }
    if (memcmp(rotor_at_exit, system.m1.qp, sizeof(rotor_at_exit))) {
        hawaii_fatal("Removing m2 changed the CO phase point");
    }
    double p[3];
    cartesian_p(system.intermolecular_qp, p);
    for (size_t k = 0; k < 3; ++k) {
        double expected = p_survivor[k] + m_Ar / (m_CO + m_Ar) * p_outgoing[k];
        if (fabs(p[k] - expected) > 1e-12) {
            hawaii_fatal("Incorrect centre-of-mass momentum after removing m2");
        }
    }

    double state[ATOM_ORBIT_QP + LINEAR_ROTOR_QP], resumed_at;
    Array qp = {.data = state, .n = ATOM_ORBIT_QP + LINEAR_ROTOR_QP};
    get_qp_from_ms(&system, &qp);
    if (bath.trajectory.cvode_mem != pair_solver || bath.trajectory.DIM != qp.n ||
        CVodeGetCurrentTime(bath.trajectory.cvode_mem, &resumed_at) || resumed_at != bath.time ||
        memcmp(state, N_VGetArrayPointer(bath.trajectory.y), sizeof(state))) {
        hawaii_fatal("The cached pair solver did not restart at the m2 exit");
    }

    MoleculeSystem native = init_ms_from_monomers(mu, &co, &ar, 246711);
    native.m1.apply_requantization = system.m1.apply_requantization;
    native.m1.II[0] = native.m1.II[1] = system.m1.II[0];
    put_qp_into_ms(&native, qp);
    Trajectory pair = init_trajectory(&native, params.cvode_tolerance);
    pair.E0 = Hamiltonian(&native);
    if (CVodeReInit(pair.cvode_mem, resumed_at, pair.y) || CVodeSetStopTime(pair.cvode_mem, 2.) ||
        make_step(&pair, 1., &resumed_at)) {
        hawaii_fatal("Cannot advance the reference pair after the m2 exit");
    }
    mini_md_advance_bath(&bath, 1., 2.);
    get_qp_from_ms(&system, &qp);
    for (size_t k = 0; k < qp.n; ++k) {
        if (fabs(state[k] - NV_Ith_S(pair.y, k)) > 1e-12) {
            hawaii_fatal("The first step after removing m2 differs from the native pair");
        }
    }

    free_trajectory(&pair);
    free_ms(&native);
    mini_md_free_bath(&bath);
    free_ms(&system);
    printf("Verified N=2 -> 1 by removing m2: survivor, canonical momenta, and CVODE restart.\n");
}

/**
 * @brief Assert continuity of the molecule velocity across a mini-MD event.
 *
 * The conditional reservoir depends on this gas-frame velocity.
 */
static void assert_lab_velocity(MoleculeSystem *ms, OrbitalVector centre, OrbitalVector expected) {
    const OrbitalVector velocity = linear_atoms_lab_velocity(ms, centre);
    if (fabs(velocity.x - expected.x) > 1e-17 || fabs(velocity.y - expected.y) > 1e-17 ||
        fabs(velocity.z - expected.z) > 1e-17) {
        hawaii_fatal("Adding or removing Ar changed the molecule's laboratory velocity");
    }
}

/**
 * @brief Verify mini-MD laboratory velocities through fixed membership changes.
 *
 * Exercise the centre-velocity updates used by the conditional reservoir.
 */
static void check_lab_frame(void) {
    const double mu = m_CO * m_Ar / (m_CO + m_Ar);
    Monomer co = {.t = LINEAR_MOLECULE, .II = {inertia, inertia, 0.}};
    Monomer ar = {.t = ATOM};
    MoleculeSystem ms = init_ms_from_monomers(mu, &co, &ar, 97123);
    linear_atoms_init(&ms, m_CO, m_Ar);
    const OrbitalVector initial = {1.2e-4, -1.6e-4, 0.4e-4};
    OrbitalVector centre = initial;
    const double entry_a[ATOM_ORBIT_QP] = {.4, .8, 1.2, .6, 40., -24.};
    const double entry_b[ATOM_ORBIT_QP] = {.9, .3, 1.4, .1, 40., -12.};
    add_atom_in_lab(&ms, entry_a, &centre);
    assert_lab_velocity(&ms, centre, initial);
    add_atom_in_lab(&ms, entry_b, &centre);
    assert_lab_velocity(&ms, centre, initial);
    remove_atoms_in_lab(&ms, (const bool[]){true, false}, &centre);
    assert_lab_velocity(&ms, centre, initial);
    remove_atoms_in_lab(&ms, (const bool[]){true}, &centre);
    if (linear_atoms_count(&ms) != 0) {
        hawaii_fatal("The active set should be empty");
    }
    assert_lab_velocity(&ms, centre, initial);
    free_ms(&ms);
    printf("Verified CO laboratory velocity through two entrances and the last exit.\n");
}

/**
 * @brief Supply the local energy of the fixed mini-MD exit probe.
 *
 * The PES is zero at the test geometry while its angular gradient can be large.
 */
static double exit_probe_potential(double *q) {
    const double x = q[4] - 1.;
    return 1e-5 * (x * x - .04);
}

/**
 * @brief Supply the current angular gradient for the mini-MD torque probe.
 *
 * A nonzero gradient at the accepted phase point detects reuse of stale derivatives.
 */
static void exit_probe_gradient(double *q, double *dV) {
    memset(dV, 0, 5 * sizeof(*dV));
    dV[4] = 2e-5 * (q[4] - 1.);
}

/**
 * @brief Construct a requantized mini-MD rotor for fixed phase-point checks.
 *
 * Use a prescribed polar angle and the inertia of bin 2 so the reference
 * torque and the starting carrier bin are known.
 */
static MoleculeSystem fixed_probe_system(const CalcParams *params, double momentum) {
    const double mu = m_CO * m_Ar / (m_CO + m_Ar);
    const double effective = rotor_effective_inertia(params->rotor_bath_rigid_inertia, D_CO, 2.);
    Monomer co = {.t = LINEAR_MOLECULE_REQ_INTEGER,
                  .II = {effective, effective, 0.},
                  .DJ = D_CO,
                  .torque_limit = 5e-7,
                  .torque_cache_len = 1};
    Monomer ar = {.t = ATOM};
    MoleculeSystem ms = init_ms_from_monomers(mu, &co, &ar, 246711);
    ms.m1.qp[IPHI] = .2;
    ms.m1.qp[ITHETA] = 1.2;
    ms.m1.qp[IPPHI] = 0.;
    ms.m1.qp[IPTHETA] = momentum;
    return ms;
}

/**
 * @brief Verify that mini-MD event decisions use the accepted phase point.
 *
 * Supply stale zero gradients and test the individual escape torque and total
 * rotor projection torque with one and two active atoms.
 */
static void check_current_torques(const CalcParams *params) {
    pes = exit_probe_potential;
    dpes = exit_probe_gradient;
    const double far[ATOM_ORBIT_QP] = {.3, 0., 1.1, 0., params->R0, 8.};
    const double near[ATOM_ORBIT_QP] = {.3, 0., 1.1, 0., 8., 2.};

    for (size_t count = 1; count <= 2; ++count) {
        MoleculeSystem ms = fixed_probe_system(params, 2.);
        MiniMdBath bath = mini_md_init_bath(&ms, params, 0.);
        mini_md_enter_atom(&bath, far);
        if (count == 2) {
            mini_md_enter_atom(&bath, near);
        }

        memset(ms.m1.dVdq, 0, 2 * sizeof(double));
        ms.m1.apply_requantization = true;
        mini_md_depart_atoms(&bath);
        if (linear_atoms_count(&ms) != count) {
            hawaii_fatal("Escape used a stale torque for %zu active atoms", count);
        }

        mini_md_sample_torque(&bath);
        if (ms.m1.apply_requantization || fabs(ms.m1.torque_cache[0] - count * 4e-6) > 1e-15) {
            hawaii_fatal("Projection criterion used a stale aggregate torque");
        }

        mini_md_free_bath(&bath);
        free_ms(&ms);
    }
    puts(
        "Verified current-state torque for the exit and projection criteria at one and two atoms.");
}

/**
 * @brief Verify independent mini-MD escape and fixed-state energy bookkeeping.
 *
 * Exercise escape at the shared boundary with the projection flag disabled,
 * promotion of a survivor, and separate energy jumps for last escape and
 * free-rotor projection.
 */
static void check_escape_and_energy(const CalcParams *params) {
    pes = zero_potential;
    dpes = zero_gradient;
    MoleculeSystem ms = fixed_probe_system(params, 2.6);
    MiniMdBath bath = mini_md_init_bath(&ms, params, 2.);
    const double far[ATOM_ORBIT_QP] = {.3, 0., 1.1, 0., params->R0, 8.};
    const double near[ATOM_ORBIT_QP] = {.3, 0., 1.1, 0., 8., 2.};
    const double initial = Hamiltonian(&ms);
    mini_md_enter_atom(&bath, far);
    mini_md_enter_atom(&bath, near);
    double two_atoms = Hamiltonian(&ms);
    if (fabs(bath.energy.entry_change - (two_atoms - initial)) > 1e-15) {
        hawaii_fatal("Incorrect mini-MD entry energy balance");
    }

    ms.m1.apply_requantization = false;
    mini_md_depart_atoms(&bath);
    if (linear_atoms_count(&ms) != 1 || ms.intermolecular_qp[IR] != 8. ||
        ms.m1.apply_requantization || ms.m1.qp[IPTHETA] != 2.6) {
        hawaii_fatal("An overlapping Ar exit changed the rotor or retained the wrong atom");
    }

    double restarted_time;
    if (CVodeGetCurrentTime(bath.trajectory.cvode_mem, &restarted_time) ||
        restarted_time != bath.time) {
        hawaii_fatal("Mini-MD pair solver did not restart at the active event time");
    }

    /* Changing only R leaves the zero-PES, purely radial test energy unchanged. */
    ms.intermolecular_qp[IR] = params->R0;
    const double before_projection = monomer_kinetic_energy(&ms.m1);
    mini_md_depart_atoms(&bath);
    const double final = Hamiltonian(&ms);
    const double expected_inertia =
        rotor_effective_inertia(params->rotor_bath_rigid_inertia, D_CO, 3.);
    if (linear_atoms_count(&ms) != 0 || !ms.m1.apply_requantization ||
        ms.m1.II[0] != expected_inertia || ms.m1.II[1] != expected_inertia ||
        fabs(ms.m1.qp[IPTHETA] - 3.) > 1e-15) {
        hawaii_fatal("The final Ar exit did not produce a consistent free rotor");
    }

    const MiniMdBathEnergy *energy = &bath.energy;
    const double balance = energy->entry_change + energy->exit_change + energy->projection_change;
    if (fabs(energy->exit_change - (before_projection - two_atoms)) > 1e-15 ||
        fabs(energy->projection_change - (final - before_projection)) > 1e-15 ||
        fabs(final - initial - balance) > 1e-15 || fabs(energy->current - final) > 1e-15 ||
        energy->drift != 0.) {
        hawaii_fatal("The open mini-MD energy ledger did not separate exit and projection");
    }

    /* The pair solver is still cached after the last atom departs. */
    Monomer expected = ms.m1;
    double free_qp[LINEAR_ROTOR_QP];
    memcpy(free_qp, ms.m1.qp, sizeof(free_qp));
    expected.qp = free_qp;
    const double tout = bath.time + params->sampling_time;
    rotate_free_linear_rotor(&expected, tout - bath.time);
    mini_md_advance_bath(&bath, tout, tout);
    double solver_time;
    if (bath.time != tout || memcmp(ms.m1.qp, free_qp, sizeof(free_qp)) ||
        CVodeGetCurrentTime(bath.trajectory.cvode_mem, &solver_time) ||
        solver_time != restarted_time) {
        hawaii_fatal(
            "The rotor did not rotate freely with the pair solver idle after the last exit");
    }

    mini_md_free_bath(&bath);
    free_ms(&ms);
    puts("Verified Ar escape, CVODE reset, energy balance, and free rotation after the last exit.");
}

/**
 * @brief Verify the mini-MD inertia update across carrier bins.
 *
 * Hold the projection flag enabled so this case detects updates that depend
 * incorrectly on a flag transition.
 */
static void check_projection_bin(const CalcParams *params) {
    MoleculeSystem ms = fixed_probe_system(params, 2.6);
    MiniMdBath bath = mini_md_init_bath(&ms, params, 0.);
    double before = Hamiltonian(&ms);
    ms.m1.apply_requantization = true;
    const double expected_inertia =
        rotor_effective_inertia(params->rotor_bath_rigid_inertia, D_CO, 3.);
    if (!mini_md_project_rotor(&bath) || ms.m1.II[0] != expected_inertia ||
        ms.m1.II[1] != expected_inertia) {
        hawaii_fatal("An already-enabled projection retained the inertia of the previous bin");
    }

    if (fabs(bath.energy.projection_change - (Hamiltonian(&ms) - before)) > 1e-15) {
        hawaii_fatal("Incorrect inertia-change contribution to the projection energy");
    }
    mini_md_free_bath(&bath);
    free_ms(&ms);
    puts("Verified inertia update on a bin change with the projection flag already enabled.");
}

/**
 * @brief Compare a sampled entrance's impact parameter with its Cartesian geometry.
 */
static void check_sampled_impact(const CalcParams *params, double thermal_energy) {
    const double mu = m_CO * m_Ar / (m_CO + m_Ar);
    const double sigma = sqrt(thermal_energy / mu);
    mt_seed32(392011);
    const double expected = params->R0 * sqrt(mt_drand());
    mt_seed32(392011);
    double orbit[ATOM_ORBIT_QP];
    const double impact = sample_incoming_pair_orbit(orbit, mu, params->R0, sigma);
    double p[3];
    cartesian_p(orbit, p);
    const Vector3 momentum = {p[0], p[1], p[2]};
    const Vector3 position =
        vector3_scale(orbit[IR], vector3_radial_unit(orbit[IPHI], orbit[ITHETA]));
    const double geometric =
        vector3_norm(vector3_cross(position, momentum)) / vector3_norm(momentum);
    if (impact != expected || fabs(impact - geometric) > 1e-12) {
        hawaii_fatal("The incoming orbit does not match its sampled impact parameter");
    }
    puts("Verified the sampled impact parameter and the reconstructed entrance geometry.");
}

/**
 * @brief Verify the thermal mini-MD population before propagation at zero pair potential.
 *
 * The Gibbs integral reduces to the volume of the sampling shell. Choose the
 * density for a unit Poisson mean and check the sampled occupancy statistics.
 */
static void check_thermal_fill(const CalcParams *params, double thermal_energy) {
    const double volume = (4. * M_PI / 3.) * (pow(params->R0, 3.) - pow(params->sampler_Rmin, 3.));
    const MiniMdThermalFill fill =
        mini_md_prepare_thermal_fill(params, 1. / volume, thermal_energy);
    if (fabs(fill.mean_atoms - 1.) > 1e-12) {
        hawaii_fatal("The zero-PES thermal fill disagrees with the analytic shell volume");
    }

    MoleculeSystem ms = fixed_probe_system(params, 2.);
    mt_seed32(927101);
    const double sigma = sqrt(thermal_energy / m_Ar);
    enum { HISTORIES = 2048 };
    size_t total = 0, empty = 0, multiple = 0;
    for (size_t history = 0; history < HISTORIES; ++history) {
        MiniMdBath bath = mini_md_init_bath(&ms, params, 0.);
        mini_md_draw_initial_atoms(&bath, &fill, sigma);
        const size_t count = linear_atoms_count(&ms);
        total += count;
        empty += count == 0;
        multiple += count >= 2;
        mini_md_free_bath(&bath);
    }
    free_ms(&ms);
    free(fill.cumulative_weight);

    const double empty_probability = exp(-1.);
    const double multiple_probability = 1. - 2. * empty_probability;
    const struct {
        const char *description;
        double measured, expected, variance;
    } statistics[] = {
        {"mean", (double)total / HISTORIES, 1., 1.},
        {"empty fraction", (double)empty / HISTORIES, empty_probability,
         empty_probability * (1. - empty_probability)},
        {"multiple-atom fraction", (double)multiple / HISTORIES, multiple_probability,
         multiple_probability * (1. - multiple_probability)},
    };
    for (size_t i = 0; i < sizeof(statistics) / sizeof(statistics[0]); ++i) {
        const double tolerance = 5. * sqrt(statistics[i].variance / HISTORIES);
        if (fabs(statistics[i].measured - statistics[i].expected) > tolerance) {
            hawaii_fatal("Thermal fill %s %.6f differs from Poisson expectation %.6f",
                         statistics[i].description, statistics[i].measured, statistics[i].expected);
        }
    }
    puts("Verified the zero-PES Gibbs shell volume and the Poisson thermal population.");
}

/** @brief Compare the pooled rotor-bath FFT estimator with direct sums at fixed origins. */
static void check_dipole_autocorrelation(void) {
    enum { HISTORIES = 2, SAMPLES = 7, LAGS = 4 };
    const CartesianDipole dipoles[HISTORIES][SAMPLES] = {
        {{{1., 2., 0.}},
         {{2., -1., 1.}},
         {{0., 0., -1.}},
         {{4., -1., 2.}},
         {{-5., 3., 7.}},
         {{6., 2., 0.}},
         {{1., 9., -8.}}},
        {{{2., 0., 1.}},
         {{0., 1., -2.}},
         {{3., 0., 0.}},
         {{-1., 2., 3.}},
         {{3., -2., 3.}},
         {{0., 3., 0.}},
         {{2., 10., -1.}}},
    };
    double sums[LAGS] = {0.};
    double direct[LAGS] = {0.};
    for (size_t history = 0; history < HISTORIES; ++history) {
        if (!accumulate_dipole_autocorrelation_sums(dipoles[history], SAMPLES, sums, LAGS)) {
            hawaii_fatal("Cannot accumulate test dipole sums");
        }
        for (size_t lag = 0; lag < LAGS; ++lag) {
            for (size_t i = 0; i <= SAMPLES - LAGS; ++i) {
                for (size_t axis = 0; axis < 3; ++axis) {
                    direct[lag] += dipoles[history][i].component[axis] *
                                   dipoles[history][i + lag].component[axis];
                }
            }
            if (fabs(sums[lag] - direct[lag]) > 1e-12) {
                hawaii_fatal("Rotor-bath FFT disagrees with direct dipole sums at lag %zu", lag);
            }
        }
    }
    if (!normalize_correlation_by_zero_lag(sums, LAGS) || sums[0] != 1.) {
        hawaii_fatal("Rotor-bath normalized correlation must start at one");
    }
    for (size_t lag = 1; lag < LAGS; ++lag) {
        if (fabs(sums[lag] - direct[lag] / direct[0]) > 1e-14) {
            hawaii_fatal("Rotor-bath normalization disagrees with the pooled direct sums");
        }
    }
    puts("Verified the fixed-origin dipole FFT and pooled zero-lag normalization.");
}

/** @brief Exercise automatic rotor-bath burn-in with deterministic diagnostic windows. */
static void check_online_burn_in(void) {
    const CalcParams params = {.sampling_time = 1.,
                               .rotor_bath_rigid_inertia = 10.,
                               .rotor_bath_cf_burn_in_tolerance = .25};
    const RotorBathGrid grid = {
        .max_lag = 8, .thermal_energy = 5., .sigma_molecule = 1., .sigma_atom = 1., .exposure = 1.};
    const CartesianDipole vectors[] = {
        {{1., 0., 0.}}, {{0., 1., 0.}}, {{-1., 0., 0.}}, {{0., -1., 0.}}};

    /* This grid has a two-sample diagnostic lag and one sample per base batch. */
    enum { FIRST_OBSERVATION = 2, WINDOW_SAMPLES = 16 };
    enum {
        BASE_CONFIRMATION = FIRST_OBSERVATION + 3 * WINDOW_SAMPLES - 1,
        SHIFTED_CONFIRMATION = FIRST_OBSERVATION + 5 * WINDOW_SAMPLES - 1,
        DOUBLED_CONFIRMATION = FIRST_OBSERVATION + 6 * WINDOW_SAMPLES - 1,
    };
    enum BurnInFixture {
        STATIONARY,
        FIXED_J,
        BIN_EDGE_JITTER,
        SHIFTED_HOLDOUT,
        VELOCITY_DRIFT,
        LATE_TRANSITIONS,
        SERIAL_VELOCITY_NOISE,
    };
    const struct {
        enum BurnInFixture fixture;
        const char *description;
        size_t latest_origin;
        size_t expected_confirmation;
    } cases[] = {
        {STATIONARY, "stationary mixing at the deadline", BASE_CONFIRMATION + 1, BASE_CONFIRMATION},
        {FIXED_J, "fixed-J plateau", 128, SIZE_MAX},
        {BIN_EDGE_JITTER, "rotational bin-edge jitter", 128, SIZE_MAX},
        {SHIFTED_HOLDOUT, "a shifted confirmation window", 128, SHIFTED_CONFIRMATION},
        {VELOCITY_DRIFT, "persistent velocity drift", 128, SIZE_MAX},
        {LATE_TRANSITIONS, "window growth after missed transitions", DOUBLED_CONFIRMATION + 1,
         DOUBLED_CONFIRMATION},
        {SERIAL_VELOCITY_NOISE, "window growth for serial uncertainty", DOUBLED_CONFIRMATION + 1,
         DOUBLED_CONFIRMATION},
    };
    for (size_t i = 0; i < sizeof(cases) / sizeof(cases[0]); ++i) {
        MiniMdBurnIn *burn_in = mini_md_create_burn_in(&params, &grid, cases[i].latest_origin);
        size_t confirmed = SIZE_MAX;
        for (size_t k = 0; k < cases[i].latest_origin; ++k) {
            const size_t sample = k < FIRST_OBSERVATION ? 0 : k - FIRST_OBSERVATION;
            const size_t window = sample / WINDOW_SAMPLES;
            double j = 1. + k % 2;
            size_t active = 1;
            OrbitalVector velocity = {1., 1., 1.};
            switch (cases[i].fixture) {
                case STATIONARY:
                    break;
                case FIXED_J:
                    j = 1.;
                    break;
                case BIN_EDGE_JITTER:
                    j = k % 2 ? 1.55 : 1.45;
                    break;
                case SHIFTED_HOLDOUT:
                    /* The first and third log occupancies differ beyond tolerance. */
                    active = 3 + (window < 2 ? window : 2);
                    break;
                case VELOCITY_DRIFT:
                    velocity = (OrbitalVector){sqrt(3. * (1. + window)), 0., 0.};
                    break;
                case LATE_TRANSITIONS:
                    if (window == 0) j = 1.;
                    break;
                case SERIAL_VELOCITY_NOISE: {
                    /* Pairs of equal speeds widen the interval while preserving the mean. */
                    const double deviation = (sample / 2) % 2 ? .25 : -.25;
                    velocity = (OrbitalVector){sqrt(3. * (1. + deviation)), 0., 0.};
                    break;
                }
            }
            if (mini_md_observe_burn_in(burn_in, k, j, active, velocity, &vectors[k % 4])) {
                confirmed = k;
                break;
            }
        }
        mini_md_free_burn_in(burn_in);
        if (confirmed != cases[i].expected_confirmation) {
            if (confirmed == SIZE_MAX) {
                hawaii_fatal("Rotor-bath burn-in never confirmed for %s", cases[i].description);
            }
            if (cases[i].expected_confirmation == SIZE_MAX) {
                hawaii_fatal("Rotor-bath burn-in falsely confirmed at step %zu for %s", confirmed,
                             cases[i].description);
            }
            hawaii_fatal("Rotor-bath burn-in confirmed at step %zu for %s, expected step %zu",
                         confirmed, cases[i].description, cases[i].expected_confirmation);
        }
    }
    puts("Verified rotor-bath burn-in confirmation, drift rejection, and window growth.");
}

/** @brief Check common burn-in with paired histories, including drift and a trapped rotor. */
static void check_ensemble_burn_in(void) {
    enum { PILOTS = 8, FIRST_OBSERVATION = 2, WINDOW_SAMPLES = 16 };
    const CalcParams params = {.sampling_time = 1.,
                               .rotor_bath_rigid_inertia = 10.,
                               .rotor_bath_pressure_bar = 1.,
                               .rotor_bath_cf_burn_in_tolerance = .25,
                               .total_trajectories = PILOTS};
    const RotorBathGrid grid = {
        .max_lag = 8, .thermal_energy = 5., .sigma_molecule = 1., .sigma_atom = 1., .exposure = 1.};
    const CartesianDipole dipole = {{1., 0., 0.}};
    assert(mini_md_burn_in_pilot_count(&params) == PILOTS);
    enum BurnInFixture { STATIONARY, DRIFTING, TRAPPED };
    for (int fixture = STATIONARY; fixture <= TRAPPED; ++fixture) {
        MiniMdBurnIn *burn_in = mini_md_create_burn_in(&params, &grid, 128);
        MiniMdBurnInPilot pilot = {0};
        for (size_t history = 0; history < PILOTS; ++history) {
            const size_t samples = mini_md_begin_burn_in_probe(burn_in);
            assert(samples == FIRST_OBSERVATION + 3 * WINDOW_SAMPLES);
            for (size_t k = 0; k < samples; ++k) {
                const size_t sample = k < FIRST_OBSERVATION ? 0 : k - FIRST_OBSERVATION;
                const double drift = fixture == DRIFTING ? .5 * (sample / WINDOW_SAMPLES) : 0.;
                const double j = fixture == TRAPPED ? 1. : 1. + k % 2;
                // Large differences between histories cancel in the matched window comparisons.
                const OrbitalVector velocity = {sqrt(3. * (1. + history + drift)), 0., 0.};
                mini_md_observe_burn_in(burn_in, k, j, 1, velocity, &dipole);
            }
            mini_md_add_burn_in_probe(burn_in, &pilot);
        }
        if (mini_md_burn_in_pilot_agrees(burn_in, &pilot, PILOTS) != (fixture == STATIONARY))
            hawaii_fatal("Rotor-bath ensemble burn-in returned the wrong result for fixture %d",
                         fixture);
        if (!mini_md_grow_burn_in_probe(burn_in) ||
            mini_md_begin_burn_in_probe(burn_in) != FIRST_OBSERVATION + 6 * WINDOW_SAMPLES ||
            !mini_md_grow_burn_in_probe(burn_in) || mini_md_begin_burn_in_probe(burn_in) != 128 ||
            mini_md_grow_burn_in_probe(burn_in)) {
            hawaii_fatal("Rotor-bath ensemble windows did not respect the last possible origin");
        }
        mini_md_free_burn_in(burn_in);
    }
    puts("Verified matched pilot-window comparisons and the last permissible common origin.");
}

/**
 * @brief Run mini-MD regressions without numerical propagation.
 *
 * Check energy, forces, membership changes, and reservoir geometry independent
 * of the trajectory solver's stepping error.
 */
int test_linear_atoms_static(int argc, char **argv) {
    UNUSED(argc);
    UNUSED(argv);
    pes = potential;
    dpes = gradient;
    check_mass_pair(m_CO, m_Ar, LINEAR_MOLECULE_REQ_INTEGER);
    check_mass_pair(m_N2, m_He, LINEAR_MOLECULE);
    check_lab_frame();

    const CalcParams params = {.R0 = 40.,
                               .rotor_bath_molecule_mass = m_CO,
                               .rotor_bath_atom_mass = m_Ar,
                               .rotor_bath_rigid_inertia = inertia,
                               .sampling_time = 200.,
                               .sampler_Rmin = 3.,
                               .cvode_tolerance = 1e-8};
    check_current_torques(&params);
    check_escape_and_energy(&params);
    check_projection_bin(&params);
    const double thermal_energy = 297. / kBinv_Hartree;
    check_sampled_impact(&params, thermal_energy);
    check_thermal_fill(&params, thermal_energy);
    return 0;
}

/**
 * @brief Run the static and propagation regressions for mini-MD.
 *
 * Include the dynamic escape check only when explicitly running this suite.
 */
int test_linear_atoms(int argc, char **argv) {
    int status = test_linear_atoms_static(argc, argv);
    if (status) {
        return status;
    }
    pes = zero_potential;
    dpes = zero_gradient;
    check_m2_departure();
    check_dipole_autocorrelation();
    check_online_burn_in();
    check_ensemble_burn_in();
    return 0;
}
