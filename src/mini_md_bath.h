#ifndef MINI_MD_BATH_H_
#define MINI_MD_BATH_H_

#include "trajectory.h"

/** @brief Mirror a history summary on rank zero or append it to a worker's report. */
#define MINI_MD_HISTORY_SUMMARY(...)                                                               \
    do {                                                                                           \
        if (_wrank == 0) {                                                                         \
            PRINT0(__VA_ARGS__);                                                                   \
        } else {                                                                                   \
            LOG_TO_FILE(__VA_ARGS__);                                                              \
        }                                                                                          \
    } while (0)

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
    OrbitalVector momentum_transfer; ///< Sum of incoming minus outgoing gas-frame momenta.
    size_t departed;                 ///< Number of atoms removed since time zero.
    size_t torque_step; ///< Steps in the current torque history.
    double *radial_momenta;
    bool *leaving;
    size_t escape_capacity;
} MiniMdBath;

MiniMdBath mini_md_init_bath(MoleculeSystem *ms, const CalcParams *params, double time);
/**
 * @brief Set the energy and torque baseline after thermal filling at time zero.
 *
 * For an occupied bath initialize CVODE once from the complete phase point.
 * An empty initial bath is ready for free rotation after mini_md_init_bath.
 */
void mini_md_finish_initial_fill(MiniMdBath *bath);
void mini_md_free_bath(MiniMdBath *bath);
void mini_md_advance_bath(MiniMdBath *bath, double tout, double stop_time);
void mini_md_enter_atom(MiniMdBath *bath, const double orbit[ORBITAL_QP_SIZE]);
void mini_md_depart_atoms(MiniMdBath *bath);
/** @brief Gas-frame linear momentum of the active set in atomic units. */
OrbitalVector mini_md_total_momentum(const MiniMdBath *bath);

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
void mini_md_report_energy(const MiniMdBath *bath);

#ifdef __cplusplus
}
#endif

#endif
