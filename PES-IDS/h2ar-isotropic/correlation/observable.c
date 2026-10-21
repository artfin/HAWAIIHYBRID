/* Isotropic translational correlation adapter for components 01,21,23,45.
 * q={Phi,Theta,R}; exactly three auxiliary harmonic channels, not a
 * molecular Cartesian dipole. Haar averaging gives A(R0)A(Rt)P_L(n0.nt).
 * The complete real tensor has 2L+1 channels; the three-channel estimator
 * below is unbiased under the isotropic ensemble and has extra variance.
 */
#include <math.h>
#include "../surface.h"
#include "ai_pes_h2ar_leroy.h"
#ifndef COMPONENT_INDEX
#error Compile with COMPONENT_INDEX=0,1,2,3
#endif
#if COMPONENT_INDEX < 0 || COMPONENT_INDEX > 3
#error Invalid component index
#endif
static const int ranks[4]={1,1,3,5};
double pes_lab(double *q) {return h2ar_v0(q[2]);}
void dpes_lab(double *q,double *d) {
 double dr,dt; dpes_h2ar(q[2],acos(1.0/sqrt(3.0)),&dr,&dt);
 d[0]=d[1]=0.;d[2]=dr;
}
/* Exported only for deterministic verification. */
void radial_value(double r,double *out) {
 double a[4],da[4];h2ar_radial(r,20.,a,da);
 out[0]=a[COMPONENT_INDEX];out[1]=da[COMPONENT_INDEX];
}
void dipole_lab(double *q,double out[3]) {
 const double z=cos(q[1]),s=sin(q[1]);
 const int L=ranks[COMPONENT_INDEX];
 double p,dp,a[2];radial_value(q[2],a);
 if(L==1) {p=z;dp=1.;}
 else if(L==3) {p=(5*z*z*z-3*z)/2.;dp=(15*z*z-3)/2.;}
 else {p=(63*pow(z,5)-70*pow(z,3)+15*z)/8.;dp=(315*pow(z,4)-210*z*z+15)/8.;}
 const double scale=sqrt((2.*L+1)/3.)*a[0];
 const double c1=-sqrt(2./(L*(L+1)))*s*dp;
 out[0]=scale*p;out[1]=scale*c1*cos(q[0]);out[2]=scale*c1*sin(q[0]);
}
