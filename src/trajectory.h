#ifndef TRAJECTORY_H_
#define TRAJECTORY_H_

#include <stdlib.h>
#include <assert.h>
#include <string.h>

#include "array.h"
#include "hawaii.h"

#include <cvode/cvode.h>
#include <nvector/nvector_serial.h>
#include <sunmatrix/sunmatrix_dense.h>
#include <sunlinsol/sunlinsol_dense.h>
#include <cvode/cvode_direct.h>
#include <sundials/sundials_types.h>

#ifdef __cplusplus
extern "C" {
#endif

extern int rhs(realtype t, N_Vector y, N_Vector ydot, void *user_data);

struct TrajectorySolver;

typedef struct Trajectory {
    size_t DIM;                       ///< Canonical dimension of the current solver.
    struct TrajectorySolver *solvers; ///< Owns the CVODE resources for each dimension.
    size_t mxsteps;                   ///< Maximum number of internal time steps for the solver.
    N_Vector y;                       ///< Phase-space vector borrowed from the current solver.
    N_Vector abstol;                  ///< Absolute tolerance for each variable in the ODE system.
    realtype reltol;                  ///< Relative tolerance for the ODE solver.
    SUNMatrix A;                      ///< Matrix structure for storing jacobian information.
    SUNLinearSolver LS;               ///< Linear solver object for the ODE system.
    void *cvode_mem;                  ///< CVODE memory borrowed from the current solver.
    //
    Array temp_qp;      ///< Temporary storage array for coordinates and momenta during trajectory
                        ///< propagation.
    MoleculeSystem *ms; ///< Pointer to MoleculeSystem.
    N_Vector ic;        ///< Initial conditions for the trajectory.
    // -- energy conservation
    bool check_energy_conservation; ///< Flag indicating whether to monitor energy conservation
                                    ///< during trajectory propagation.
    double E0;     ///< Initial total energy of the system (used for conservation checks).
    double E_last; ///< Energy value from the last computed step (for tracking changes in energy).
    bool (*project_step)(MoleculeSystem *ms); ///< Optional projection of the integrated state.
    void (*step_observer)(const struct Trajectory *traj, double t, void *user_data);
    void *step_observer_data;

    double stop_time; ///< Optional CVODE stop time in atomic units.
} Trajectory;

Trajectory init_trajectory_state(MoleculeSystem *ms, double reltol);
Trajectory init_trajectory(MoleculeSystem *ms, double reltol);
int reset_trajectory_from_system(Trajectory *traj, double time);
void check_cvode_status(int status, const char *operation);
void free_trajectory(Trajectory *traj);

bool monomer_apply_requantization(Monomer *monomer);
bool trajectory_apply_requantization(Trajectory *traj);
void trajectory_reinit(Trajectory *traj);
int make_step(Trajectory *traj, double tout, double *t);

typedef double (*TrajectoryEvent)(Array state, const void *data);
int trajectory_set_event(Trajectory *traj, TrajectoryEvent event, const void *data, int direction);

void set_initial_condition(Trajectory *traj, Array qp);
N_Vector make_vector(int size);
void set_tolerance(Trajectory *traj, double tolerance);
void trajectory_set_step_observer(Trajectory *traj,
                                  void (*observer)(const Trajectory *traj, double t,
                                                   void *user_data),
                                  void *user_data);

void reinit_trajectory(Trajectory *traj, double t);

#ifdef __cplusplus
}
#endif

#endif // TRAJECTORY_H_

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
