#include "gordon_scattering.h"

#include "vector3.h"

#include <float.h>
#include <stddef.h>

static const double pi = 3.14159265358979323846;
static const double two_pi = 6.28318530717958647692;

/** @brief Find the signed angle from one rotor direction to another about a unit normal. */
static double directed_angle(Vector3 from, Vector3 to, Vector3 normal) {
    return atan2(vector3_dot(normal, vector3_cross(from, to)), vector3_dot(from, to));
}

/** @brief Express a directed angle as a nonnegative arc. */
static double positive_arc(double angle) {
    return angle < 0. ? angle + two_pi : angle;
}

/** @brief Find the minimum absolute phase over allowed Appendix A revolutions. */
static double node_phase(double theta, double capital_theta, double initial_rotation,
                         double final_rotation) {
    double best = NAN;
    const double ratio = final_rotation / initial_rotation;

    for (double initial_arc = theta; initial_arc < initial_rotation; initial_arc += two_pi) {
        const double remaining_rotation = (initial_rotation - initial_arc) * ratio;
        const double max_n = fmax(0., ceil(remaining_rotation / two_pi) - 1.);
        const double closest_n =
            fmax(0., fmin(max_n, round((remaining_rotation - capital_theta) / two_pi)));
        const double phase = fma(closest_n, two_pi, capital_theta - remaining_rotation);
        if (isnan(best) || fabs(phase) < fabs(best)) best = phase;
        if (best == 0.) break;
    }

    return best;
}

/** @brief Transport a dipole by the shortest plane rotation without normalizing the node. */
static Vector3 transport_axis(Vector3 dipole, Vector3 normal_cross, Vector3 normal_sum) {
    const Vector3 tilt = vector3_cross(normal_cross, dipole);
    const double one_plus_cos_alpha = .5 * vector3_dot(normal_sum, normal_sum);
    return vector3_add(vector3_add(dipole, tilt),
                       vector3_scale(1. / one_plus_cos_alpha, vector3_cross(normal_cross, tilt)));
}

/** @brief Evaluate a phase loss in a form accurate for weak collisions. */
static double add_phase_loss(double base_loss, double phase_coefficient, double phase) {
    const double sin_half = sin(.5 * phase);
    return base_loss + 2. * phase_coefficient * sin_half * sin_half;
}

/** @brief Bound phase loss over the admissible reference switch times. */
static void bound_phase_loss(double base_loss, double phase_coefficient, double midpoint,
                             double halfspan, GordonScattering *out) {
    const double center = fabs(remainder(midpoint, two_pi));
    out->weight_lower = add_phase_loss(base_loss, phase_coefficient, fmax(0., center - halfspan));
    out->weight_upper = add_phase_loss(base_loss, phase_coefficient, fmin(pi, center + halfspan));
    out->weight = .5 * (out->weight_lower + out->weight_upper);
}

/** @brief Evaluate the elastic, reorientation and phase contributions to one impact weight. */
GordonScatteringStatus gordon_scattering(const double initial_axis[3], const double final_axis[3],
                                         const double initial_l[3], const double final_l[3],
                                         double inertia, double time, GordonScattering *out) {
    if (!initial_axis || !final_axis || !initial_l || !final_l || !out)
        return GORDON_SCATTERING_INVALID_INPUT;
    if (!isfinite(inertia) || !(inertia > 0.) || !isfinite(time) || !(time > 0.))
        return GORDON_SCATTERING_INVALID_INPUT;

    const Vector3 li = {initial_l[0], initial_l[1], initial_l[2]};
    const Vector3 lf = {final_l[0], final_l[1], final_l[2]};
    const double li_norm = vector3_norm(li);
    const double lf_norm = vector3_norm(lf);
    if (!isfinite(li_norm) || !isfinite(lf_norm) || !(li_norm > 0.))
        return GORDON_SCATTERING_INVALID_INPUT;

    const double inelastic_probability = fmin(1., fabs(lf_norm - li_norm));
    out->elastic_probability = 1. - inelastic_probability;
    out->phase = NAN;
    out->reorientation_factor = NAN;
    if (out->elastic_probability == 0.) {
        out->weight = out->weight_lower = out->weight_upper = 1.;
        return GORDON_SCATTERING_OK;
    }
    if (!(lf_norm > 0.)) return GORDON_SCATTERING_INVALID_INPUT;

    const Vector3 earlier_normal = vector3_scale(1. / li_norm, li);
    const Vector3 later_normal = vector3_scale(1. / lf_norm, lf);
    const Vector3 normal_difference = vector3_subtract(earlier_normal, later_normal);
    const double sin_half_squared =
        fmin(1., .25 * vector3_dot(normal_difference, normal_difference));
    out->reorientation_factor = 1. - sin_half_squared;
    const double phase_coefficient = out->elastic_probability * out->reorientation_factor;
    const double base_loss = inelastic_probability + out->elastic_probability * sin_half_squared;
    if (phase_coefficient == 0.) {
        out->weight = out->weight_lower = out->weight_upper = base_loss;
        return GORDON_SCATTERING_OK;
    }

    const Vector3 ei = {initial_axis[0], initial_axis[1], initial_axis[2]};
    const Vector3 ef = {final_axis[0], final_axis[1], final_axis[2]};
    const double ei_norm = vector3_norm(ei);
    const double ef_norm = vector3_norm(ef);
    if (!isfinite(ei_norm) || !(ei_norm > 0.) || !isfinite(ef_norm) || !(ef_norm > 0.))
        return GORDON_SCATTERING_INVALID_INPUT;

    const double initial_rotation = li_norm / inertia * time;
    const double final_rotation = lf_norm / inertia * time;
    if (!isfinite(initial_rotation) || !(initial_rotation > 0.) || !isfinite(final_rotation) ||
        !(final_rotation > 0.) || fmax(initial_rotation, final_rotation) > 1. / DBL_EPSILON)
        return GORDON_SCATTERING_INVALID_INPUT;

    const Vector3 line = vector3_cross(earlier_normal, later_normal);
    const double sin_alpha = vector3_norm(line);
    // Normalizing the cross product amplifies roundoff by 1 / sin(alpha).
    const double node_tolerance = sqrt(DBL_EPSILON);
    if (sin_alpha > node_tolerance) {
        const Vector3 node = vector3_scale(1. / sin_alpha, line);
        const Vector3 rays[] = {node, vector3_scale(-1., node)};
        for (size_t ray = 0; ray < sizeof(rays) / sizeof(rays[0]); ++ray) {
            const double theta = directed_angle(ei, rays[ray], earlier_normal);
            const double capital_theta = directed_angle(rays[ray], ef, later_normal);
            const double phase = node_phase(positive_arc(theta), positive_arc(capital_theta),
                                            initial_rotation, final_rotation);
            if (isnan(out->phase) || fabs(phase) < fabs(out->phase)) out->phase = phase;
        }
        if (isfinite(out->phase)) {
            out->weight = add_phase_loss(base_loss, phase_coefficient, out->phase);
            out->weight_lower = out->weight_upper = out->weight;
            return GORDON_SCATTERING_OK;
        }
    } else if (vector3_dot(earlier_normal, later_normal) < 0.) {
        // The shortest rotation is ill-conditioned here, but its weight is O(DBL_EPSILON).
        bound_phase_loss(base_loss, phase_coefficient, 0., pi, out);
        return GORDON_SCATTERING_UNDEFINED_PHASE;
    }

    const Vector3 normal_sum = vector3_add(earlier_normal, later_normal);
    const Vector3 transported = transport_axis(ei, line, normal_sum);
    const double midpoint =
        directed_angle(transported, ef, later_normal) - .5 * initial_rotation - .5 * final_rotation;
    const double halfspan = .5 * fabs(initial_rotation - final_rotation);
    if (halfspan <= 32. * DBL_EPSILON * fmax(initial_rotation, final_rotation)) {
        out->phase = remainder(midpoint, two_pi);
        out->weight = add_phase_loss(base_loss, phase_coefficient, out->phase);
        out->weight_lower = out->weight_upper = out->weight;
        return GORDON_SCATTERING_OK;
    }

    bound_phase_loss(base_loss, phase_coefficient, midpoint, halfspan, out);
    return GORDON_SCATTERING_UNDEFINED_PHASE;
}
