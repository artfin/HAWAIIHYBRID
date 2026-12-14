#include "flux.h"

/** @brief Assign a share of a FLUX ensemble to one block or worker, retaining the remainder. */
size_t flux_quota(size_t total, size_t groups, size_t index) {
    assert(groups > 0 && index < groups);
    return total / groups + (index < total % groups);
}

/**
 * @brief Run independent encounters until the FLUX observable has the requested contributions.
 *
 * The selected observable supplies initial conditions, the propagation policy, and the
 * accumulation. Each trial starts at time zero. Propagation returns READY for a usable
 * contribution, RETRY for a discarded trial, or a negative status for a setup failure.
 * @param[in] params Fixed settings passed to each observable callback.
 * @return Zero after accumulating total contributions, or a negative solver status.
 */
int flux_collect(Trajectory *traj, const CalcParams *params, const FluxEncounterOps *ops,
                 void *data, size_t total) {
    for (size_t included = 0; included < total;) {
        ops->sample(traj, params, data);
        const bool first = traj->cvode_mem == NULL;
        int status = reset_trajectory_from_system(traj, 0.);
        if (status < 0) return status;

        status = ops->propagate(traj, params, first, data);
        if (status < 0) return status;
        if (status == FLUX_ENCOUNTER_RETRY) continue;

        assert(status == FLUX_ENCOUNTER_READY);
        ops->accumulate(traj, params, data);
        ++included;
    }
    return CV_SUCCESS;
}
