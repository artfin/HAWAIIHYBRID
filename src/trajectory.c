#include "trajectory.h"

#include <limits.h>

#define TOLERANCE_FACTOR 1000

/** @brief Report a failed CVODE operation. */
void check_cvode_status(int status, const char *operation) {
    if (status < 0) hawaii_fatal("%s returned %d", operation, status);
}

/** @brief CVODE and its dimension-dependent resources, owned by one trajectory. */
typedef struct TrajectorySolver {
    size_t dimension;
    N_Vector y, abstol, ic;
    SUNMatrix A;
    SUNLinearSolver LS;
    void *cvode_mem;
    Array temp_qp;
    MoleculeSystem *system;
    TrajectoryEvent event;
    const void *event_data;
    struct TrajectorySolver *next;
} TrajectorySolver;

/** @brief Forward the solver's phase point to the shared molecular RHS. */
static int solver_rhs(realtype time, N_Vector state, N_Vector derivative, void *data) {
    TrajectorySolver *solver = data;
    return rhs(time, state, derivative, solver->system);
}

/** @brief Evaluate a configured event on the solver's interpolated phase point. */
static int solver_event(realtype time, N_Vector state, realtype *values, void *data) {
    (void)time;
    const TrajectorySolver *solver = data;
    const Array phase_point = {.data = N_VGetArrayPointer(state), .n = solver->dimension};
    values[0] = solver->event(phase_point, solver->event_data);
    return isfinite(values[0]) ? 0 : -1;
}

/** @brief Set the scalar and vector tolerances for one cached solver. */
static void set_solver_tolerance(TrajectorySolver *solver, realtype tolerance) {
    N_VConst(tolerance, solver->abstol);
    const int status = CVodeSVtolerances(solver->cvode_mem, tolerance, solver->abstol);
    if (status < 0) {
        fprintf(stderr, "ERROR: CVodeSVtolerances -- unrecoverable error\n");
        exit(1);
    }
}

/** @brief Select the cached solver whose handles the trajectory uses for the next step. */
static void use_trajectory_solver(Trajectory *traj, const TrajectorySolver *solver) {
    traj->DIM = solver->dimension;
    traj->y = solver->y;
    traj->abstol = solver->abstol;
    traj->ic = solver->ic;
    traj->A = solver->A;
    traj->LS = solver->LS;
    traj->cvode_mem = solver->cvode_mem;
    traj->temp_qp = solver->temp_qp;
}

/**
 * @brief Allocate a CVODE solver for a new canonical dimension and select it.
 *
 * Start from the current molecular state at the supplied time in atomic units.
 */
static void add_trajectory_solver(Trajectory *traj, size_t dimension, double time) {
    if (dimension == 0 || dimension > INT_MAX) {
        hawaii_fatal("Canonical state exceeds the CVODE vector dimension");
    }
    const int dim = (int)dimension;
    TrajectorySolver *solver = malloc(sizeof(*solver));
    if (!solver) {
        hawaii_fatal("Cannot allocate trajectory solver");
    }

    solver->dimension = dimension;
    solver->system = traj->ms;
    solver->event = NULL;
    solver->event_data = NULL;
    solver->y = make_vector(dim);
    solver->abstol = make_vector(dim);
    solver->cvode_mem = CVodeCreate(CV_BDF);
    assert(solver->cvode_mem != NULL);

    solver->temp_qp = create_array(dimension);
    get_qp_from_ms(traj->ms, &solver->temp_qp);
    memcpy(N_VGetArrayPointer(solver->y), solver->temp_qp.data, dimension * sizeof(double));

    solver->ic = make_vector(dim);
    for (size_t i = 0; i < dimension; ++i) {
        NV_Ith_S(solver->ic, i) = solver->temp_qp.data[i];
    }

    check_cvode_status(CVodeInit(solver->cvode_mem, solver_rhs, time, solver->y), "CVodeInit");
    solver->A = SUNDenseMatrix(dim, dim);
    assert(solver->A != NULL);
    solver->LS = SUNDenseLinearSolver(solver->y, solver->A);
    assert(solver->LS != NULL);
    check_cvode_status(CVDlsSetLinearSolver(solver->cvode_mem, solver->LS, solver->A),
                       "CVDlsSetLinearSolver");

    set_solver_tolerance(solver, traj->reltol);
    CVodeSetMaxNumSteps(solver->cvode_mem, traj->mxsteps);
    CVodeSetMaxHnilWarns(solver->cvode_mem, -1);
    check_cvode_status(CVodeSetUserData(solver->cvode_mem, solver), "CVodeSetUserData");

    solver->next = traj->solvers;
    traj->solvers = solver;
    use_trajectory_solver(traj, solver);
}

/** @brief Select a previously allocated solver with the requested canonical dimension. */
static bool use_cached_solver(Trajectory *traj, size_t dimension) {
    for (const TrajectorySolver *solver = traj->solvers; solver; solver = solver->next) {
        if (solver->dimension == dimension) {
            use_trajectory_solver(traj, solver);
            return true;
        }
    }
    return false;
}

/**
 * @brief Initialize the trajectory state for a solver selected on first reset.
 *
 * The caller installs the canonical phase point before calling
 * reset_trajectory_from_system at the start of integration.
 */
Trajectory init_trajectory_state(MoleculeSystem *ms, double reltol) {
    return (Trajectory){.ms = ms,
                        .mxsteps = 50000,
                        .reltol = reltol,
                        .stop_time = INFINITY,
                        .check_energy_conservation = true};
}

/** @brief Apply the native pair projection to the configured reference monomer. */
static bool project_pair_rotor(MoleculeSystem *ms) {
    assert(!ms->m2.apply_requantization);
    return monomer_apply_requantization(&ms->m1);
}

/** @brief Create a native pair trajectory and initialize its solver at time zero. */
Trajectory init_trajectory(MoleculeSystem *ms, double reltol) {
    Trajectory traj = init_trajectory_state(ms, reltol);
    traj.project_step = project_pair_rotor;
    add_trajectory_solver(&traj, ms->QP_SIZE, 0.);
    return traj;
}

/**
 * @brief Select a solver for the current state and reload its canonical phase point.
 *
 * The canonical dimension can change. CVODE is initialized the first time
 * a dimension is used and reinitialized from the present state on later visits.
 * @param[in] time Restart time in atomic units.
 * @return CVODE's restart status.
 */
int reset_trajectory_from_system(Trajectory *traj, double time) {
    const size_t dimension = molecule_system_qp_size(traj->ms);
    if ((traj->cvode_mem == NULL || dimension != traj->DIM) &&
        !use_cached_solver(traj, dimension)) {
        add_trajectory_solver(traj, dimension, time);
        return CV_SUCCESS;
    }

    Array state = {.data = N_VGetArrayPointer(traj->y), .n = traj->DIM};
    get_qp_from_ms(traj->ms, &state);
    return CVodeReInit(traj->cvode_mem, time, traj->y);
}

/**
 * @brief Track one zero crossing on the currently selected trajectory solver.
 *
 * A successful event is returned by make_step as CV_ROOT_RETURN with the
 * interpolated state. The callback and its context remain set after a reset
 * of that solver. The caller owns the context and selects the event direction
 * (-1 for decreasing, +1 for increasing, 0 for either).
 */
int trajectory_set_event(Trajectory *traj, TrajectoryEvent event, const void *data, int direction) {
    if (!event || direction < -1 || direction > 1) return CV_ILL_INPUT;
    for (TrajectorySolver *solver = traj->solvers; solver; solver = solver->next) {
        if (solver->cvode_mem == traj->cvode_mem) {
            int status = CVodeRootInit(solver->cvode_mem, 1, solver_event);
            if (status < 0) return status;
            solver->event = event;
            solver->event_data = data;
            return CVodeSetRootDirection(solver->cvode_mem, &direction);
        }
    }
    return CV_MEM_NULL;
}

/** @brief Release all CVODE solver instances owned by the trajectory. */
void free_trajectory(Trajectory *traj) {
    while (traj->solvers) {
        TrajectorySolver *solver = traj->solvers;
        traj->solvers = solver->next;
        CVodeFree(&solver->cvode_mem);
        SUNLinSolFree(solver->LS);
        SUNMatDestroy(solver->A);
        N_VDestroy(solver->y);
        N_VDestroy(solver->abstol);
        N_VDestroy(solver->ic);
        free_array(&solver->temp_qp);
        free(solver);
    }
    *traj = (Trajectory){0};
}

/** @brief Project a configured linear monomer onto its angular momentum lattice. */
bool monomer_apply_requantization(Monomer *m) {
    if (!m->apply_requantization) return false;
    if (m->t == LINEAR_MOLECULE_REQ_INTEGER || m->t == LINEAR_MOLECULE_REQ_HALFINTEGER) {
        double j[3];
        j_monomer(m, j);
        double length = sqrt(j[0] * j[0] + j[1] * j[1] + j[2] * j[2]);
        double nearest = m->t == LINEAR_MOLECULE_REQ_INTEGER ? find_closest_integer(length)
                                                             : find_closest_half_integer(length);
        double scale = length > 1e-15 ? nearest / length : 0.;
        m->qp[IPPHI] *= scale;
        m->qp[IPTHETA] *= scale;
    }
    return true;
}

/** @brief Project the reference rotor and synchronize the native pair solver state. */
bool trajectory_apply_requantization(Trajectory *traj) {
    if (!project_pair_rotor(traj->ms)) {
        return false;
    }

    get_qp_from_ms(traj->ms, &traj->temp_qp);
    memcpy(N_VGetArrayPointer(traj->y), traj->temp_qp.data, traj->DIM * sizeof(double));
    return true;
}

/** @brief Restart the current solver at time zero with its current state. */
void trajectory_reinit(Trajectory *traj) {
    CVodeReInit(traj->cvode_mem, 0.0, traj->y);
}

/**
 * @brief Advance the configured CVODE trajectory and copy out its phase point.
 *
 * Restart the solver if the configured step projection changes the state.
 * @param[in] tout Requested time in atomic units.
 * @param[out] t Returned time in atomic units.
 * @return CVODE's step status or a restart error.
 */
int make_step(Trajectory *traj, double tout, double *t) {
    if (!traj->cvode_mem) {
        return CV_MEM_NULL;
    }

    if (isfinite(traj->stop_time)) {
        const int status = CVodeSetStopTime(traj->cvode_mem, traj->stop_time);
        if (status < 0) return status;
    }

    const int status = CVode(traj->cvode_mem, tout, traj->y, t, CV_NORMAL);

    /* The RHS can leave the phase point at an internal solver stage. */
    put_qp_into_ms(traj->ms, (Array){.data = N_VGetArrayPointer(traj->y), .n = traj->DIM});

    if (traj->project_step && traj->project_step(traj->ms)) {
        const int restart_status = reset_trajectory_from_system(traj, *t);
        if (status >= 0 && restart_status < 0) return restart_status;
    }

    if (traj->check_energy_conservation) {
        traj->E_last = Hamiltonian(traj->ms);
        const double abserr = fabs(traj->E_last - traj->E0);
        if (abserr > TOLERANCE_FACTOR * traj->reltol) {
            printf("WARNING: the change of energy (%.5e) during trajectory propagation "
                   "exceeded desired tolerance (%.5e)\n",
                   abserr, traj->reltol);

            printf("The starting initial condition is: ");
            for (size_t i = 0; i < traj->DIM; ++i) {
                printf("%.10e ", NV_Ith_S(traj->ic, i));
            }
            printf("\n");
        }
    }

    if (status >= 0 && traj->step_observer != NULL) {
        traj->step_observer(traj, *t, traj->step_observer_data);
    }

    return status;
}

/** @brief Set a read-only observer of successful steps returned by @ref make_step. */
void trajectory_set_step_observer(Trajectory *traj,
                                  void (*observer)(const Trajectory *traj, double t,
                                                   void *user_data),
                                  void *user_data) {
    assert(traj != NULL);
    traj->step_observer = observer;
    traj->step_observer_data = user_data;
}

/** @brief Load the pair phase point at time zero and record its initial energy. */
void set_initial_condition(Trajectory *traj, Array qp) {
    assert(qp.n == traj->DIM);
    memcpy(N_VGetArrayPointer(traj->y), qp.data, qp.n * sizeof(double));
    CVodeReInit(traj->cvode_mem, 0.0, traj->y);

    for (size_t i = 0; i < qp.n; ++i) {
        NV_Ith_S(traj->ic, i) = qp.data[i];
    }

    put_qp_into_ms(traj->ms, (Array){.data = N_VGetArrayPointer(traj->y), .n = traj->DIM});
    traj->E0 = Hamiltonian(traj->ms);
}

/** @brief Allocate a serial SUNDIALS vector with the given canonical dimension. */
N_Vector make_vector(int size) {
    N_Vector nv = N_VNew_Serial(size);
    assert(nv != NULL);

    return nv;
}

/** @brief Update the tolerance for current and future solver dimensions. */
void set_tolerance(Trajectory *traj, double tolerance) {
    traj->reltol = tolerance;
    for (TrajectorySolver *solver = traj->solvers; solver; solver = solver->next) {
        set_solver_tolerance(solver, traj->reltol);
    }
}

/** @brief Restart the current CVODE solver at the supplied time in atomic units. */
void reinit_trajectory(Trajectory *traj, double t) {
    CVodeReInit(traj->cvode_mem, t, traj->y);
}

/*
 *  Copyright (C) 2026 A.Finenko & D.Chistikov
 *  Distributed under the GNU General Public License, version 3
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program. If not, see <http://www.gnu.org/licenses/>.
 */
