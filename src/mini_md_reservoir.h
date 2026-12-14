#ifndef MINI_MD_RESERVOIR_H_
#define MINI_MD_RESERVOIR_H_

#include "rotor_atom_orbits.h"
#include "mini_md_bath.h"

typedef struct {
    size_t horizon, max_lag;
    double thermal_energy; ///< k_B T in Hartree.
    double sigma_molecule, sigma_atom, mean_atom_speed, exposure;
} RotorBathGrid;

/** @brief Gibbs weights for an initial volume sample conditioned on the rotor axis. */
typedef struct {
    double inner_radius, radial_step; ///< Radial grid in bohr.
    double mean_atoms;
    double *cumulative_weight; ///< Owned table of cumulative Boltzmann-weighted volumes.
} MiniMdThermalFill;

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

/**
 * @brief Prepare the initial volume distribution for all histories of a thermal start.
 * @param[in] params Calculation settings with a valid radial sampling interval.
 * @param[in] density Ar reservoir number density in inverse cubic bohr.
 * @param[in] thermal_energy Thermal energy k_B T in Hartree.
 * @return Gibbs weights and Poisson mean. The caller frees cumulative_weight.
 */
MiniMdThermalFill mini_md_prepare_thermal_fill(const CalcParams *params, double density,
                                               double thermal_energy);

/**
 * @brief Draw an initial Poisson population with volume Maxwell velocities.
 * @param[in,out] bath Empty bath with an initialized CO phase and gas-frame velocity.
 * @param[in] fill Initial Gibbs distribution prepared for the calculation.
 * @param[in] sigma_atom Cartesian velocity deviation in atomic units.
 */
void mini_md_draw_initial_atoms(MiniMdBath *bath, const MiniMdThermalFill *fill, double sigma_atom);

/** @brief Draw an unweighted Maxwell velocity in the gas frame in atomic units. */
OrbitalVector mini_md_draw_maxwell_velocity(double sigma);

/** @brief Initialize the hazard from the gas-frame CO velocity in the prepared bath. */
MiniMdArrivalClock mini_md_start_arrival_clock(const MiniMdBath *bath, const RotorBathGrid *grid);
void mini_md_process_arrivals(MiniMdBath *bath, const RotorBathGrid *grid,
                              MiniMdArrivalClock *clock, size_t step);
void mini_md_report_arrival_statistics(const MiniMdBath *bath, const RotorBathGrid *grid,
                                       const MiniMdArrivalClock *clock);

#endif
