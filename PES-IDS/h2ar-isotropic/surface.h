#ifndef H2AR_SURFACE_H
#define H2AR_SURFACE_H
#include <math.h>

/* Atomic units; constants match the copied HAWAIIHYBRID input. */
#define H2AR_HARTREE_CM 219474.63136320
#define H2AR_KB (1.380649e-23/4.3597447222071e-18)
#define H2AR_MH (1.007825032241*1822.888485332)
#define H2AR_MAR (39.9623831237*1822.888485332)
#define H2AR_MU (2*H2AR_MH*H2AR_MAR/(2*H2AR_MH+H2AR_MAR))
#define H2AR_LAMBDA (1/(2*H2AR_MU))
#define H2AR_B_CM (H2AR_HARTREE_CM/(H2AR_MH*1.401130*1.401130))
#define H2AR_C0 (0.00361479637/(4*3.14159265358979323846))
/* Preserve the existing Barbera reporting conversion separately from PES units. */
#define H2AR_C1 (H2AR_C0*219474.63)

#ifdef __cplusplus
extern "C" {
#endif
double pes_h2ar(double R,double theta);
#ifdef __cplusplus
}
#endif

static inline double h2ar_v0(double r) {
    /* The source PES is affine in cos(theta)^2. This is its exact P0 projection. */
    return pes_h2ar(r,acos(1/sqrt(3.0)));
}

/* A contains the angular norm: <|mu_a|^2>_orientations = A_a^2.
 * Extracted algebraically from the copied Cartesian Meyer implementation.
 * 21's exp(+.032 R^2-1.959 R+10.602) is a finite-range fit.
 * Above tail21, continue its logarithm linearly with matching value/slope.
 * tail21 must be below the spurious minimum at 1.959/.064 bohr.
 */
static inline void h2ar_radial(double r,double tail21,double A[4],double dA[4]) {
    double e=exp((-.094*r-.760)*r+7.944);
    A[0]=.0033444*e-278.846/pow(r,7);
    dA[0]=.0033444*e*(-.188*r-.760)+7*278.846/pow(r,8);
    double x=fmin(r,tail21),s=.064*x-1.959;
    e=exp((.032*x-1.959)*x+10.602+s*(r-x));
    A[1]=.0021221688716970664302/sqrt(2.0)*e;
    dA[1]=s*A[1];
    e=exp((-.041*r-.930)*r+7.056);
    A[2]=(.0013837353901667760697*e+15.933135378826102222/pow(r,4))/sqrt(3.0);
    dA[2]=(.0013837353901667760697*e*(-.082*r-.930)-4*15.933135378826102222/pow(r,5))/sqrt(3.0);
    e=exp((-.057*r-.892)*r+7.404);
    A[3]=(.00025960749218772558374*e+22.642424340162870464/pow(r,6))/sqrt(5.0);
    dA[3]=(.00025960749218772558374*e*(-.114*r-.892)-6*22.642424340162870464/pow(r,7))/sqrt(5.0);
}

/* The eight independent insertions are M0 and translational M1 per component.
 * Rotational M1 follows exactly from B*lambda*(lambda+1)*M0. */
static inline void h2ar_insertions(double r,double tail21,double f[8]) {
    const int L[4]={1,1,3,5};
    double A[4],dA[4]; h2ar_radial(r,tail21,A,dA);
    for(int a=0;a<4;++a) {
        f[2*a]=A[a]*A[a];
        f[2*a+1]=H2AR_LAMBDA*(dA[a]*dA[a]+L[a]*(L[a]+1)*A[a]*A[a]/(r*r));
    }
}
#endif
