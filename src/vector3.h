#ifndef HAWAII_VECTOR3_H
#define HAWAII_VECTOR3_H

#include <math.h>

typedef struct {
    double x, y, z;
} Vector3;

static inline Vector3 vector3_add(Vector3 a, Vector3 b) {
    Vector3 result = {a.x + b.x, a.y + b.y, a.z + b.z};
    return result;
}

static inline Vector3 vector3_subtract(Vector3 a, Vector3 b) {
    Vector3 result = {a.x - b.x, a.y - b.y, a.z - b.z};
    return result;
}

static inline Vector3 vector3_scale(double factor, Vector3 v) {
    Vector3 result = {factor * v.x, factor * v.y, factor * v.z};
    return result;
}

static inline double vector3_dot(Vector3 a, Vector3 b) {
    return a.x * b.x + a.y * b.y + a.z * b.z;
}

static inline Vector3 vector3_cross(Vector3 a, Vector3 b) {
    Vector3 result = {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
    return result;
}

static inline double vector3_norm(Vector3 v) {
    return sqrt(vector3_dot(v, v));
}

static inline Vector3 vector3_radial_unit(double phi, double theta) {
    Vector3 result = {sin(theta) * cos(phi), sin(theta) * sin(phi), cos(theta)};
    return result;
}

static inline Vector3 vector3_azimuthal_unit(double phi) {
    Vector3 result = {-sin(phi), cos(phi), 0.};
    return result;
}

static inline void vector3_spherical_basis(double phi, double theta, Vector3 *er, Vector3 *et,
                                           Vector3 *ep) {
    *er = vector3_radial_unit(phi, theta);
    *ep = vector3_azimuthal_unit(phi);
    *et = vector3_cross(*ep, *er);
}

static inline void vector3_spherical_angles(Vector3 v, double *phi, double *theta) {
    *phi = atan2(v.y, v.x);
    *theta = atan2(hypot(v.x, v.y), v.z);
}

#endif
