#ifndef FLUX_H_
#define FLUX_H_

#include "trajectory.h"

enum { FLUX_ENCOUNTER_READY = 0, FLUX_ENCOUNTER_RETRY = 1 };

typedef struct {
    void (*sample)(Trajectory *traj, const CalcParams *params, void *data);
    int (*propagate)(Trajectory *traj, const CalcParams *params, bool first, void *data);
    void (*accumulate)(Trajectory *traj, const CalcParams *params, void *data);
} FluxEncounterOps;

size_t flux_quota(size_t total, size_t groups, size_t index);
int flux_collect(Trajectory *traj, const CalcParams *params, const FluxEncounterOps *ops,
                 void *data, size_t total);

void flux_record_angular_momentum(gsl_histogram **histogram, double magnitude);

#endif
