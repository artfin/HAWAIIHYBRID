#ifndef MINI_MD_BATH_H_
#define MINI_MD_BATH_H_

#include "trajectory.h"

#ifdef __cplusplus
extern "C" {
#endif

/** @brief Energy changes of an open mini-MD history in Hartree in the active COM frame. */
typedef struct MiniMdBathEnergy {
    double initial;
    double current;
    double drift;         ///< Sum of changes during continuous propagation.
    double segment_drift; ///< Continuous change since the last membership event.
    double max_segment_drift;
    double entry_change;
    double exit_change;
    double projection_change;
    double max_projection_change;
} MiniMdBathEnergy;

/** @brief State of the active mini-MD bath and its integrators. */
typedef struct {
    Trajectory trajectory;
    const CalcParams *params;      ///< Borrowed rotor-bath settings.
    double time;                   ///< Current bath time in atomic units.
    OrbitalVector centre_velocity; ///< Active centre-of-mass velocity in the gas frame.
    MiniMdBathEnergy energy;
    size_t torque_step; ///< Steps in the current torque history.
    double *radial_momenta;
    bool *leaving;
    size_t escape_capacity;
} MiniMdBath;

MiniMdBath mini_md_init_bath(MoleculeSystem *ms, const CalcParams *params, double time);
void mini_md_free_bath(MiniMdBath *bath);
void mini_md_advance_bath(MiniMdBath *bath, double tout, double stop_time);
void mini_md_enter_atom(MiniMdBath *bath, const double orbit[ORBITAL_QP_SIZE]);
void mini_md_depart_atoms(MiniMdBath *bath);

/**
 * @brief Sample the total torque and update the bath rotor's projection flag.
 *
 * Evaluate pair gradients at the accepted phase point to drive the hysteresis.
 */
void mini_md_sample_torque(MiniMdBath *bath);

/**
 * @brief Apply the enabled mini-MD rotor projection and update its inertia.
 *
 * Record the rotational energy jump at fixed geometry. Return true when the
 * caller needs to restart an active solver.
 */
bool mini_md_project_rotor(MiniMdBath *bath);
double mini_md_bath_energy_residual(const MiniMdBathEnergy *energy);

#ifdef __cplusplus
}
#endif

#endif
