/* HAWAII flux-based ABI: q = (Phi,Theta,R,phi_H2,theta_H2). */
#include "surface.h"
#include "ai_pes_h2ar_leroy.h"
double pes_lab(double *q) { return h2ar_v0(q[2]); }
void dpes_lab(double *q,double *d) {
    double dr,dt;
    dpes_h2ar(q[2],acos(1/sqrt(3.0)),&dr,&dt);
    for(int k=0;k<5;k++) d[k]=0;
    d[2]=dr;
}
