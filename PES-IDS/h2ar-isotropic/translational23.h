#ifndef H2AR_TRANSLATIONAL23_H
#define H2AR_TRANSLATIONAL23_H
#include "surface.h"
#include <stddef.h>
#include <gsl/gsl_sf_legendre.h>

/* Real Racah-normalized rank-3 harmonics, ordered 0,1c,1s,2c,2s,3c,3s.
 * Sum_m A_m(Ra) A_m(Rb) = radial(Ra) radial(Rb) P_3(Rhat_a.Rhat_b).
 * Consequently their equal-time squared norm is exactly the angular norm
 * A23^2 used by the PIMC insertions. HAWAII q=(Phi,Theta,R,phi,theta).
 * The rotor coordinates q[3:5] deliberately do not enter this observable.
 */
static inline void h2ar_translational23(const double *q,double out[7]) {
    double A[4],dA[4];
    h2ar_radial(q[2],20,A,dA);
    const double x=cos(q[1]),factor=A[2]*sqrt(4*M_PI/7);
    out[0]=factor*gsl_sf_legendre_sphPlm(3,0,x);
    for(int m=1;m<=3;m++) {
        double p=sqrt(2.0)*factor*gsl_sf_legendre_sphPlm(3,m,x);
        out[2*m-1]=p*cos(m*q[0]);
        out[2*m]=p*sin(m*q[0]);
    }
}
#endif
