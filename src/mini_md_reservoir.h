#ifndef MINI_MD_RESERVOIR_H_
#define MINI_MD_RESERVOIR_H_

#include "rotor_atom_orbits.h"
#include "mini_md_bath.h"
#include "mini_md_trace.h"

typedef struct {
    size_t horizon;
    double sigma_molecule, sigma_atom, mean_atom_speed, exposure;
} RotorBathGrid;

/** @brief Reservoir event state and statistics for one mini-MD history. */
typedef struct {
    size_t next;
    size_t first_entry;
    size_t entered;
    size_t peak;
    uint64_t fingerprint;
    OrbitalVector velocity;
    double hazard, previous_increment, integrated_hazard, velocity_squared_sum;
} MiniMdArrivalClock;

MiniMdArrivalClock mini_md_start_arrival_clock(MiniMdBath *bath, const RotorBathGrid *grid);
void mini_md_process_arrivals(MiniMdBath *bath, const RotorBathGrid *grid,
                              MiniMdArrivalClock *clock, size_t step);
void mini_md_collect_arrival_statistics(const RotorBathGrid *grid, const MiniMdArrivalClock *clock,
                                        MiniMdMetadata *metadata);

#endif
