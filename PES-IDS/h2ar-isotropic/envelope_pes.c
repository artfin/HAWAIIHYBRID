/* Isotropic relative-translation PES: q=(Phi,Theta,R), exactly three derivatives.
 * Use this adapter with ATOM/ATOM envelope inputs; hawaii_pes.c has the distinct
 * five-coordinate molecular ABI needed by Cartesian rotor calculations.
 */
#include "surface.h"
#include "ai_pes_h2ar_leroy.h"

double pes_lab(double *q) { return h2ar_v0(q[2]); }

void dpes_lab(double *q, double *out)
{
    double dr, dt;
    dpes_h2ar(q[2], acos(1.0/sqrt(3.0)), &dr, &dt);
    out[0] = out[1] = 0.0;
    out[2] = dr;
}
