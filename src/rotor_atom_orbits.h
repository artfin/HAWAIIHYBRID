#ifndef ROTOR_ATOM_ORBITS_H_
#define ROTOR_ATOM_ORBITS_H_

#include <stdint.h>

#include "hawaii.h"

#ifdef __cplusplus
extern "C" {
#endif

enum { ATOM_ORBIT_QP = ORBITAL_QP_SIZE, LINEAR_ROTOR_QP = 4 };

void *atom_bath_grow(void *previous, size_t count, size_t size);
uint64_t atom_entrance_fingerprint(const double orbit[ATOM_ORBIT_QP], size_t step);

/**
 * @brief Populate an isolated-pair orbit for an atom initially inside the rotor bath.
 * @param[out] orbit Canonical phase point ordered by Phi, Theta and R.
 * @param[in] radius Atom's distance from the molecule in bohr.
 * @param[in] direction Unit vector from the molecule to the atom in the gas frame.
 * @param[in] momentum Reduced mass times the relative velocity in atomic units.
 */
void set_atom_pair_orbit(double orbit[ATOM_ORBIT_QP], double radius, OrbitalVector direction,
                         OrbitalVector momentum);

/**
 * @brief Initialize the empty mini-MD bath around a configured linear molecule.
 *
 * Install the mixed kinetic term for the multi-atom mode. MoleculeSystem owns
 * the monomer and orbit storage, including unused capacity.
 *
 * @param[in,out] ms Configured linear molecule and atom pair.
 * @param[in] molecule_mass Mass of the reference molecule in atomic units.
 * @param[in] atom_mass Mass of an incoming atom in atomic units.
 */
void linear_atoms_init(MoleculeSystem *ms, double molecule_mass, double atom_mass);

/**
 * @brief Empty the mini-MD active set after the last atom departs.
 *
 * Retain the reference rotor and the native atom slot for the next entrance.
 */
void linear_atoms_clear(MoleculeSystem *ms);

/** @brief Return the number of active atoms. */
size_t linear_atoms_count(const MoleculeSystem *ms);

/**
 * @brief Insert a mini-MD atom using only active centre-of-mass coordinates.
 *
 * The averaged-flux comparison needs only the transformed canonical momenta.
 * @param[in,out] ms Molecular system with the active atoms.
 * @param[in] orbit Entrance phase point in isolated-pair canonical coordinates.
 */
void add_atom(MoleculeSystem *ms, const double orbit[ATOM_ORBIT_QP]);

/**
 * @brief Remove one mini-MD atom by active index.
 *
 * Rebase the retained momenta for single-atom removal and phase-point tests.
 * @param[in,out] ms Molecular system with the active atoms.
 * @param[in] atom Zero-based atom index. Atom 0 occupies \c m2.
 */
void remove_atom(MoleculeSystem *ms, size_t atom);

/**
 * @brief Remove selected mini-MD atoms using only active centre-of-mass coordinates.
 *
 * The averaged-flux comparison needs only the transformed canonical momenta.
 * @param[in,out] ms Molecular system with the active atoms.
 * @param[in] leaving Removal mask in zero-based atom order.
 */
void remove_atoms(MoleculeSystem *ms, const bool *leaving);

/**
 * @brief Compute the reference molecule's velocity for the conditional mini-MD flux.
 *
 * The instantaneous gas-frame velocity sets both the arrival intensity and
 * the distribution of incoming velocities.
 * @param[in] ms Molecular system with the active atoms.
 * @param[in] centre_velocity Active centre-of-mass velocity in the gas rest frame.
 * @return Reference molecule velocity in atomic units.
 */
OrbitalVector linear_atoms_lab_velocity(MoleculeSystem *ms, OrbitalVector centre_velocity);

/**
 * @brief Insert a mini-MD atom and transform its orbit and the retained orbits.
 *
 * Update the gas-frame centre velocity when supplied by the conditional
 * reservoir so that the molecule's laboratory velocity is preserved.
 */
void add_atom_in_lab(MoleculeSystem *ms, const double orbit[ATOM_ORBIT_QP],
                     OrbitalVector *centre_velocity);

/**
 * @brief Remove escaping mini-MD atoms and rebase the retained phase points.
 *
 * Update the gas-frame centre velocity when supplied by the conditional
 * reservoir so that the molecule's laboratory velocity is preserved.
 */
void remove_atoms_in_lab(MoleculeSystem *ms, const bool *leaving, OrbitalVector *centre_velocity);

/**
 * @brief Compute the radial momenta for the mini-MD escape criterion.
 *
 * Use the molecule--atom relative radial speed even when the active
 * centre-of-mass dynamics couples several atoms.
 * @param[in,out] ms Molecular system whose orbit workspaces are reused.
 * @param[out] momenta Radial momenta in zero-based atom order.
 */
void atom_radial_momenta(MoleculeSystem *ms, double *momenta);

#ifdef __cplusplus
}
#endif

#endif
