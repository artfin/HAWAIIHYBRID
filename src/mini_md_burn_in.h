#ifndef MINI_MD_BURN_IN_H_
#define MINI_MD_BURN_IN_H_

#include "dipole_correlation.h"
#include "mini_md_reservoir.h"

typedef struct MiniMdBurnIn MiniMdBurnIn;

enum {
    MINI_MD_BURN_IN_PROBE_WINDOWS = 3,
    MINI_MD_BURN_IN_PROBE_PAIRS =
        MINI_MD_BURN_IN_PROBE_WINDOWS * (MINI_MD_BURN_IN_PROBE_WINDOWS - 1) / 2,
    MINI_MD_BURN_IN_OBSERVABLES = 11,
};

/** @brief Sufficient statistics of paired window differences across independent pilot histories. */
typedef struct {
    double differences[MINI_MD_BURN_IN_PROBE_PAIRS][MINI_MD_BURN_IN_OBSERVABLES];
    double squares[MINI_MD_BURN_IN_PROBE_PAIRS][MINI_MD_BURN_IN_OBSERVABLES];
    uint64_t transitions[MINI_MD_BURN_IN_PROBE_WINDOWS][2];
} MiniMdBurnInPilot;

MiniMdBurnIn *mini_md_create_burn_in(const CalcParams *params, const RotorBathGrid *grid,
                                     size_t latest_origin);
size_t mini_md_burn_in_pilot_count(const CalcParams *params);
size_t mini_md_begin_burn_in_probe(MiniMdBurnIn *burn_in);
void mini_md_add_burn_in_probe(const MiniMdBurnIn *burn_in, MiniMdBurnInPilot *pilot);
bool mini_md_burn_in_pilot_agrees(const MiniMdBurnIn *burn_in, const MiniMdBurnInPilot *pilot,
                                  size_t histories);
bool mini_md_grow_burn_in_probe(MiniMdBurnIn *burn_in);
bool mini_md_observe_burn_in(MiniMdBurnIn *burn_in, size_t step, double j, size_t active_atoms,
                             OrbitalVector velocity, const CartesianDipole *dipole);
void mini_md_free_burn_in(MiniMdBurnIn *burn_in);

#endif
