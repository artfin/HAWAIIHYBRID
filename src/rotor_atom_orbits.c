#include "rotor_atom_orbits.h"

#include <float.h>
#include <limits.h>
#include <stdint.h>

static void add_kinetic_coupling(MoleculeSystem *ms, const double *qp, double *deriv);

/** @brief Grow an atom-bath array with a checked allocation size. */
void *atom_bath_grow(void *previous, size_t count, size_t size) {
    if (count > SIZE_MAX / size) {
        hawaii_fatal("atom trajectory storage overflow");
    }

    void *result = realloc(previous, count * size);
    if (!result) {
        hawaii_fatal("Cannot allocate atom trajectory storage");
    }
    return result;
}

/**
 * @brief Fold an atom's entrance orbit and its grid index into a fingerprint.
 *
 * The run log uses this value to compare the sampled sequence between runs.
 */
uint64_t atom_entrance_fingerprint(const double orbit[ATOM_ORBIT_QP], size_t step) {
    uint64_t checksum = (uint64_t)step;
    for (size_t i = 0; i < ATOM_ORBIT_QP; ++i) {
        uint64_t bits;
        memcpy(&bits, orbit + i, sizeof(bits));
        checksum = (checksum ^ bits) * UINT64_C(1099511628211);
    }
    return checksum;
}

/**
 * @brief Express a Cartesian boost in the mini-MD orbit's canonical momenta.
 *
 * The retained positions and rotor phase stay fixed when an atom enters or
 * leaves the active centre of mass.
 */
static void shift_orbital_momentum(double *qp, OrbitalVector shift) {
    OrbitalVector er, et, ep;
    vector3_spherical_basis(qp[IPHI], qp[ITHETA], &er, &et, &ep);
    qp[IPR] += vector3_dot(er, shift);
    qp[IPTHETA] += qp[IR] * vector3_dot(et, shift);
    qp[IPPHI] += qp[IR] * sin(qp[ITHETA]) * vector3_dot(ep, shift);
}

void set_atom_pair_orbit(double orbit[ATOM_ORBIT_QP], double radius, OrbitalVector direction,
                         OrbitalVector momentum) {
    memset(orbit, 0, ATOM_ORBIT_QP * sizeof(*orbit));
    vector3_spherical_angles(direction, &orbit[IPHI], &orbit[ITHETA]);
    orbit[IR] = radius;
    shift_orbital_momentum(orbit, momentum);
}

/**
 * @brief Sum the momenta of the other atoms for each mini-MD orbit.
 *
 * Prefix and suffix sums give linear cost in the number of atoms.
 */
static void sum_other_momenta(MoleculeSystem *ms) {
    OrbitalVector prefix = {0}, suffix = {0};
    for (size_t i = 1; i < ms->monomer_count; ++i) {
        OrbitWorkspace *work = molecule_system_orbit_work(ms, i);
        work->other_momentum = prefix;
        prefix = vector3_add(prefix, work->momentum.p);
    }
    for (size_t i = ms->monomer_count - 1; i > 0; --i) {
        OrbitWorkspace *work = molecule_system_orbit_work(ms, i);
        work->other_momentum = vector3_add(work->other_momentum, suffix);
        suffix = vector3_add(work->momentum.p, suffix);
    }
}

void linear_atoms_init(MoleculeSystem *ms, double molecule_mass, double atom_mass) {
    if (!(molecule_mass > 0.) || !(atom_mass > 0.) || !isfinite(molecule_mass) ||
        !isfinite(atom_mass)) {
        hawaii_fatal("Expected positive finite molecule and atom masses");
    }
    const double smaller = fmin(molecule_mass, atom_mass);
    const double mu = smaller / (1. + smaller / fmax(molecule_mass, atom_mass));
    if (!ms || ms->monomer_count != 2 || ms->add_kinetic_coupling || ms->m2.t != ATOM ||
        ms->QP_SIZE != ATOM_ORBIT_QP + LINEAR_ROTOR_QP || !(ms->mu > 0.) || !isfinite(ms->mu) ||
        fabs(ms->mu - mu) > 8 * DBL_EPSILON * mu) {
        hawaii_fatal("Expected a linear molecule + atom pair with matching reduced mass");
    }
    ms->m1.mass = molecule_mass;
    ms->m2.mass = atom_mass;
    ms->add_kinetic_coupling = add_kinetic_coupling;
    ms->monomer_count = 1;
}

void linear_atoms_clear(MoleculeSystem *ms) {
    for (size_t i = 2; i < ms->monomer_count; ++i) {
        free_monomer(&ms->extra[i - 2].monomer);
    }
    ms->monomer_count = 1;
}

size_t linear_atoms_count(const MoleculeSystem *ms) {
    return ms->monomer_count - 1;
}

void atom_radial_momenta(MoleculeSystem *ms, double *momenta) {
    if (ms->monomer_count == 2) {
        momenta[0] = ms->intermolecular_qp[IPR];
        return;
    }
    for (size_t i = 1; i < ms->monomer_count; ++i) {
        orbit_cartesian_momentum(molecule_system_orbit(ms, i),
                                 &molecule_system_orbit_work(ms, i)->momentum);
    }
    sum_other_momenta(ms);
    const double mu_over_mass = ms->mu / ms->m1.mass;
    for (size_t i = 1; i < ms->monomer_count; ++i) {
        const OrbitWorkspace *work = molecule_system_orbit_work(ms, i);
        /* Project P_i + (mu/M) sum_{j != i} P_j onto the radial basis vector. */
        momenta[i - 1] = molecule_system_orbit(ms, i)[IPR] +
                         mu_over_mass * vector3_dot(work->momentum.dp[2], work->other_momentum);
    }
}

OrbitalVector linear_atoms_lab_velocity(MoleculeSystem *ms, OrbitalVector centre_velocity) {
    OrbitalVector sum = {0};
    for (size_t i = 1; i < ms->monomer_count; ++i) {
        sum = vector3_add(sum, orbit_cartesian_momentum(molecule_system_orbit(ms, i), NULL));
    }
    return vector3_subtract(centre_velocity, vector3_scale(1. / ms->m1.mass, sum));
}

void add_atom_in_lab(MoleculeSystem *ms, const double qp[ATOM_ORBIT_QP],
                     OrbitalVector *centre_velocity) {
    assert(ms->add_kinetic_coupling);
    const double m = ms->m2.mass, M = ms->m1.mass;
    if (ms->monomer_count == 1) {
        if (centre_velocity) {
            OrbitalVector pair_p = orbit_cartesian_momentum(qp, NULL);
            *centre_velocity =
                vector3_add(*centre_velocity, vector3_scale(m / (ms->mu * (M + m)), pair_p));
        }
        memmove(ms->intermolecular_qp, qp, sizeof(ms->intermolecular_qp));
        ms->m2_orbit_work = (OrbitWorkspace){0};
        ms->monomer_count = 2;
        return;
    }

    if (ms->monomer_count >= INT_MAX) {
        hawaii_fatal("Too many active atoms");
    }
    OrbitingMonomer incoming = {
        .monomer = {.index = (int)ms->monomer_count + 1, .t = ATOM, .mass = ms->m2.mass}};
    memcpy(incoming.qp, qp, sizeof(incoming.qp));
    const size_t extra_count = ms->monomer_count - 2;
    if (extra_count == ms->extra_capacity) {
        if (ms->extra_capacity > SIZE_MAX / 2 / sizeof(*ms->extra)) {
            hawaii_fatal("Too many active atoms");
        }
        size_t capacity = ms->extra_capacity ? 2 * ms->extra_capacity : 2;
        OrbitingMonomer *extra = realloc(ms->extra, capacity * sizeof(*extra));
        if (!extra) {
            hawaii_fatal("Cannot grow atom orbit storage");
        }
        ms->extra = extra;
        ms->extra_capacity = capacity;
    }

    OrbitalVector sum = {0};
    for (size_t i = 1; i < ms->monomer_count; ++i) {
        sum = vector3_add(sum, orbit_cartesian_momentum(molecule_system_orbit(ms, i), NULL));
    }
    OrbitalVector pair_p = orbit_cartesian_momentum(incoming.qp, NULL);
    /* Undo the isolated-pair centre-of-mass reduction for the incoming atom.
     * The molecule has momentum -sum in the old centre of mass.
     */
    OrbitalVector incoming_p =
        vector3_subtract(vector3_scale(m / ms->mu, pair_p), vector3_scale(m / M, sum));
    const double total_mass = M + ms->monomer_count * m;
    if (centre_velocity) {
        *centre_velocity =
            vector3_add(*centre_velocity, vector3_scale(1. / total_mass, incoming_p));
    }
    OrbitalVector shift = vector3_scale(-m / total_mass, incoming_p);
    for (size_t i = 1; i < ms->monomer_count; ++i) {
        shift_orbital_momentum(molecule_system_orbit(ms, i), shift);
    }
    shift_orbital_momentum(incoming.qp, vector3_subtract(vector3_add(incoming_p, shift), pair_p));
    ms->extra[extra_count] = incoming;
    ++ms->monomer_count;
}

void add_atom(MoleculeSystem *ms, const double qp[ATOM_ORBIT_QP]) {
    add_atom_in_lab(ms, qp, NULL);
}

/**
 * @brief Delete one or more active atoms in a mini-MD membership event.
 *
 * Rebase the remaining momenta and, in the conditional reservoir mode, the
 * laboratory centre velocity. Compact the active set while moving each orbit
 * with its owner.
 */
static void remove_atom_set(MoleculeSystem *ms, size_t atom, const bool *leaving,
                            OrbitalVector *centre_velocity) {
    const size_t count = linear_atoms_count(ms);
    size_t kept = 0;
    OrbitalVector outgoing = {0};
    for (size_t i = 1; i < ms->monomer_count; ++i) {
        if (leaving ? leaving[i - 1] : i - 1 == atom) {
            outgoing =
                vector3_add(outgoing, orbit_cartesian_momentum(molecule_system_orbit(ms, i), NULL));
        } else {
            ++kept;
        }
    }
    if (kept == count) {
        return;
    }
    const double m = ms->m2.mass;
    const double kept_mass = ms->m1.mass + kept * m;
    if (centre_velocity) {
        *centre_velocity =
            vector3_subtract(*centre_velocity, vector3_scale(1. / kept_mass, outgoing));
    }
    if (!kept) {
        linear_atoms_clear(ms);
        return;
    }

    /* The remaining system has total momentum -outgoing in the old frame. */
    OrbitalVector shift = vector3_scale(m / kept_mass, outgoing);
    size_t next = 1;
    for (size_t i = 1; i < ms->monomer_count; ++i) {
        Monomer *monomer = molecule_system_monomer(ms, i);
        if (leaving ? leaving[i - 1] : i - 1 == atom) {
            free_monomer(monomer);
            continue;
        }
        double *qp = molecule_system_orbit(ms, i);
        shift_orbital_momentum(qp, shift);
        if (next != i) {
            /* Move the monomer and its orbit together, including promotion into m2. */
            Monomer *destination = molecule_system_monomer(ms, next);
            *destination = *monomer;
            destination->index = (int)next + 1;
            *monomer = (Monomer){0};
            memcpy(molecule_system_orbit(ms, next), qp, ATOM_ORBIT_QP * sizeof(double));
            *molecule_system_orbit_work(ms, next) = *molecule_system_orbit_work(ms, i);
        }
        ++next;
    }
    ms->monomer_count = kept + 1;
}

void remove_atom(MoleculeSystem *ms, size_t atom) {
    assert(atom < linear_atoms_count(ms));
    remove_atom_set(ms, atom, NULL, NULL);
}

void remove_atoms_in_lab(MoleculeSystem *ms, const bool *leaving, OrbitalVector *centre_velocity) {
    assert(leaving || !linear_atoms_count(ms));
    remove_atom_set(ms, SIZE_MAX, leaving, centre_velocity);
}

void remove_atoms(MoleculeSystem *ms, const bool *leaving) {
    remove_atoms_in_lab(ms, leaving, NULL);
}

/**
 * @brief Add the mixed kinetic term to the multi-atom mini-MD equations.
 *
 * The mixed term is \f$\sum_{i<j}\mathbf{P}_i\cdot\mathbf{P}_j/M\f$, where
 * \f$M\f$ is the reference molecule's mass.
 */
static void add_kinetic_coupling(MoleculeSystem *ms, const double *qp, double *deriv) {
    const double inverse_mass = 1. / ms->m1.mass;
    for (size_t i = 1; i < ms->monomer_count; ++i) {
        orbit_cartesian_momentum(qp + ATOM_ORBIT_QP * (i - 1),
                                 &molecule_system_orbit_work(ms, i)->momentum);
    }
    sum_other_momenta(ms);
    for (size_t i = 1; i < ms->monomer_count; ++i) {
        const OrbitWorkspace *work = molecule_system_orbit_work(ms, i);
        double *rate = deriv + ATOM_ORBIT_QP * (i - 1);
        for (size_t k = 0; k < 3; ++k) {
            rate[2 * k] += inverse_mass * vector3_dot(work->other_momentum, work->momentum.dp[k]);
            rate[2 * k + 1] -=
                inverse_mass * vector3_dot(work->other_momentum, work->momentum.dq[k]);
        }
    }
}
