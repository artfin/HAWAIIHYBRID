#include "gordon.h"

/** @brief Supply a zero interaction for the free CO-Ar encounter. */
static double zero_potential(double *coordinates) {
    UNUSED(coordinates);
    return 0.;
}

/** @brief Fill the gradients for the three orbital and two linear-rotor coordinates. */
static void zero_gradient(double *coordinates, double *gradient) {
    UNUSED(coordinates);
    memset(gradient, 0, 5 * sizeof *gradient);
}

/** @brief Integrate the same seeded free R(1) encounter to the requested horizon in a.u. */
static GordonLineStats integrate_free_encounter(double stop_time, long step_limit, long *steps,
                                                int *root_direction) {
    const double inertia = II_CO;
    const double mu = m_CO * m_Ar / (m_CO + m_Ar);
    const double sigma = sqrt(297. / (kBinv_Hartree * mu));
    const CalcParams params = {.R0 = 40., .impact_parameter_max = 22.6767134955};
    Monomer co = {.t = LINEAR_MOLECULE, .II = {inertia, inertia, 0.}};
    Monomer ar = {.t = ATOM};
    MoleculeSystem system = init_ms_from_monomers_with_resolved_seed(mu, &co, &ar, 20261212);
    Trajectory trajectory = init_trajectory_state(&system, 1e-11);
    trajectory.mxsteps = step_limit;
    trajectory.stop_time = stop_time;
    trajectory.check_energy_conservation = false;

    GordonLineStats stats = {0};
    if (gordon_sample_collisions(&trajectory, &params, sigma, 1, 1, &stats) != CV_SUCCESS ||
        CVodeGetNumSteps(trajectory.cvode_mem, steps) != CV_SUCCESS ||
        CVodeGetRootInfo(trajectory.cvode_mem, root_direction) != CV_SUCCESS) {
        hawaii_fatal("Cannot integrate the Gordon free encounter to %.12g a.u.", stop_time);
    }
    free_trajectory(&trajectory);
    free_ms(&system);
    return stats;
}

/** @brief Verify that narrower phase bounds can define a linewidth without exact losses. */
static bool write_bounded_phase_line(void) {
    const CalcParams params = {.impact_parameter_max = 20., .gordon_pressure_torr = 748.};
    // Losses 0.75 and 1.25 with half-range 0.125 each.
    const GordonLineStats stats = {
        .sums = {[GORDON_LOSS] = 2., [GORDON_LOSS_SQUARED] = 2.125, [GORDON_LOSS_RADIUS] = .25},
        .counts = {[GORDON_PHASE_ERROR] = 2}};
    FILE *output = tmpfile();
    if (!output) return false;
    size_t j;
    double width;
    const bool success = gordon_write_line(output, &params, 297., 3e-4, 1, &stats) == 0 &&
                         fseek(output, 0, SEEK_SET) == 0 &&
                         fscanf(output, "%zu %lf", &j, &width) == 2 && j == 1 && isfinite(width) &&
                         width > 0.;
    return fclose(output) == 0 && success;
}

/** @brief Check continued integration and distinguish full timeout from narrower phase bounds. */
int test_gordon_solver(int argc, char **argv) {
    UNUSED(argc);
    UNUSED(argv);
    const pesPtr saved_pes = pes;
    const dpesPtr saved_dpes = dpes;
    pes = zero_potential;
    dpes = zero_gradient;

    const long step_limit = 256;
    long completed_steps, timed_out_steps;
    int completed_root, timed_out_root;
    const GordonLineStats completed =
        integrate_free_encounter(5e6, step_limit, &completed_steps, &completed_root);
    const GordonLineStats timed_out =
        integrate_free_encounter(1., step_limit, &timed_out_steps, &timed_out_root);
    pes = saved_pes;
    dpes = saved_dpes;

    // A crossed free encounter can retain a narrow phase bound from integration drift.
    const uint64_t crossed = completed.counts[GORDON_CLOSED] + completed.counts[GORDON_PHASE_ERROR];
    const double loss_bound =
        fabs(completed.sums[GORDON_LOSS]) + completed.sums[GORDON_LOSS_RADIUS];
    if (completed_root != 1 || completed_steps <= step_limit || crossed != 1 ||
        completed.counts[GORDON_SOLVER_ERROR] != 0 || completed.counts[GORDON_TIMEOUT] != 0 ||
        !(loss_bound < 1e-7)) {
        fprintf(stderr,
                "Gordon free encounter did not close across the CVODE step limit "
                "(root=%d steps=%ld)\n",
                completed_root, completed_steps);
        return 1;
    }
    if (timed_out_root != 0 || timed_out.counts[GORDON_TIMEOUT] != 1 ||
        timed_out.counts[GORDON_CLOSED] != 0 || timed_out.counts[GORDON_SOLVER_ERROR] != 0 ||
        timed_out.counts[GORDON_PHASE_ERROR] != 0 || timed_out.sums[GORDON_LOSS] != 1. ||
        timed_out.sums[GORDON_LOSS_RADIUS] != 1.) {
        fprintf(stderr, "Gordon encounter did not retain the timeout loss interval [0, 2]\n");
        return 1;
    }
    if (!write_bounded_phase_line()) {
        fprintf(stderr, "Gordon did not write a linewidth with narrower phase bounds\n");
        return 1;
    }
    printf("Gordon free encounter reached its outgoing root after %ld steps (limit %ld per call); "
           "timeout retained its loss interval.\n",
           completed_steps, step_limit);
    return 0;
}
