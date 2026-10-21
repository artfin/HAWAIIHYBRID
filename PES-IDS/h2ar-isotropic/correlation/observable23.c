/* Translation-only H2-Ar (lambda,L)=(2,3), atomic units.
 * ABI: ATOM/ATOM, q = {Phi, Theta, R}. The three outputs are auxiliary
 * rank-3 harmonic channels, NOT the Cartesian molecular dipole vector.
 * Isotropic averaging gives <d(0).d(t)> = A23(R0) A23(Rt) P3(Rhat0.Rhatt).
 * The potential and radial amplitude are the same as the Barbera campaign.
 */
#include <math.h>
#include "../surface.h"
#include "ai_pes_h2ar_leroy.h"

double pes_lab(double *q)
{
    return h2ar_v0(q[2]);
}

void dpes_lab(double *q, double *d)
{
    double dr, dtheta;
    dpes_h2ar(q[2], acos(1.0 / sqrt(3.0)), &dr, &dtheta);
    /* ATOM/ATOM supplies exactly THREE gradient slots. */
    d[0] = 0.0;
    d[1] = 0.0;
    d[2] = dr;
}

void dipole_lab(double *q, double out[3])
{
    const double phi = q[0], theta = q[1], r = q[2];
    const double z = cos(theta), s = sin(theta);
    /* Direct A23 evaluation avoids evaluating unused radial components. */
    const double a23 = (.0013837353901667760697 * exp((-.041*r-.930)*r+7.056)
                       + 15.933135378826102222 / pow(r,4)) / sqrt(3.0);
    const double scale = sqrt(7.0 / 3.0) * a23;
    const double c31 = -sqrt(3.0 / 8.0) * (5*z*z-1) * s;
    out[0] = scale * (5*z*z*z-3*z) / 2.0;
    out[1] = scale * c31 * cos(phi);
    out[2] = scale * c31 * sin(phi);
}
