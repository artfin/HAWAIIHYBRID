#ifndef H2AR_TRANSLATIONAL_COMPONENTS_H
#define H2AR_TRANSLATIONAL_COMPONENTS_H
#include "surface.h"
#include <stddef.h>
#include <gsl/gsl_sf_legendre.h>
/* Index 0,1,2,3 denotes (lambda,L)=(0,1),(2,1),(2,3),(4,5).
 * A includes the angular norm used by PIMC. Real Racah harmonics give
 * sum_a T_a(R)T_a(R')=A(R)A(R')P_L(Rhat.Rhat'). Rotor coordinates are unused.
 * The 21 tail continuation is identical to the existing PIMC model.
 */
static inline int h2ar_component_L(int component) {
    const int L[4]={1,1,3,5};return L[component];
}
static inline void h2ar_translational_component(const double *q,int component,double *out) {
    const int L=h2ar_component_L(component);
    double A[4],dA[4];h2ar_radial(q[2],20,A,dA);
    double factor=A[component]*sqrt(4*M_PI/(2*L+1)),x=cos(q[1]);
    out[0]=factor*gsl_sf_legendre_sphPlm(L,0,x);
    for(int m=1;m<=L;m++) {
        double p=sqrt(2.0)*factor*gsl_sf_legendre_sphPlm(L,m,x);
        out[2*m-1]=p*cos(m*q[0]);out[2*m]=p*sin(m*q[0]);
    }
}
#endif
