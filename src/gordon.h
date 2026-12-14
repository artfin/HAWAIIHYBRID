#ifndef GORDON_H_
#define GORDON_H_

#include <stdint.h>

#define GORDON_CHECKPOINT_SELECTOR "gordon-checkpoint"

#include "trajectory.h"

enum { GORDON_LOSS, GORDON_LOSS_SQUARED, GORDON_LOSS_RADIUS, GORDON_SUM_COUNT };
enum { GORDON_ENERGY_ERROR, GORDON_MOMENTUM_ERROR, GORDON_MAX_COUNT };
enum { GORDON_CLOSED, GORDON_TIMEOUT, GORDON_SOLVER_ERROR, GORDON_PHASE_ERROR, GORDON_COUNT };

typedef struct {
    double sums[GORDON_SUM_COUNT];
    double maxima[GORDON_MAX_COUNT];
    uint64_t counts[GORDON_COUNT];
} GordonLineStats;

int gordon_sample_collisions(Trajectory *traj, const CalcParams *params, double sigma, size_t j,
                             size_t samples, GordonLineStats *stats);
void gordon_log_settings(const CalcParams *params, double stop_time, double mean_speed);
int gordon_write_header(FILE *output, double temperature, double pressure_torr);
int gordon_write_line(FILE *output, const CalcParams *params, double temperature, double mean_speed,
                      size_t j, const GordonLineStats *stats);

#endif
