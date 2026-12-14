#ifndef HAWAII_GORDON_SCATTERING_H
#define HAWAII_GORDON_SCATTERING_H

#ifdef __cplusplus
extern "C" {
#endif

typedef enum {
    GORDON_SCATTERING_OK,
    GORDON_SCATTERING_INVALID_INPUT,
    GORDON_SCATTERING_UNDEFINED_PHASE
} GordonScatteringStatus;

typedef struct {
    double weight;
    double phase;
    double elastic_probability;
    double reorientation_factor;
    double weight_lower;
    double weight_upper;
} GordonScattering;

/** @brief Evaluate Gordon's dipolar impact weight from laboratory-frame rotor endpoints.
 *
 * The axes are directed unit vectors along the rotor, angular momenta and time
 * are in atomic units, and the inertia is constant. The elastic probability is
 * Gordon (1966), Eq. (2.14). The phase minimizes the absolute value over
 * admissible Appendix A revolutions (Ivanov and Buzykin, 2013) on both rays
 * of the plane intersection. If the cross product of the unit plane normals
 * has length at most sqrt(DBL_EPSILON), its direction is treated as unresolved
 * because normalization would amplify roundoff.
 *
 * A vanishing phase coefficient leaves the phase unused (NaN). With no
 * resolved nodal switch, the bounds allow a switch at any time during the
 * encounter, or any phase if the near-antiparallel plane rotation is ambiguous.
 * GORDON_SCATTERING_UNDEFINED_PHASE returns a NaN phase and the midpoint of the bounds.
 */
GordonScatteringStatus gordon_scattering(const double initial_axis[3], const double final_axis[3],
                                         const double initial_l[3], const double final_l[3],
                                         double inertia, double time, GordonScattering *out);

#ifdef __cplusplus
}
#endif

#endif
