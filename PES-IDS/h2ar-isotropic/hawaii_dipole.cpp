/* Same angular tensors as the copied Meyer implementation, with the radial
 * functions (including the C1 continuation of 21) used by Barbera PIMC.
 * Evaluate tensors at a fixed radius to avoid cancellation in extracting 45
 * at large R and the unphysical upturn of the original 21 radial fit.
 * COMPONENT: 0=01, 1=21, 2=23, 3=45, 4=total.
 */
#include "surface.h"
#include "vendor/ai_ids_h2ar_meyer.hpp"
#include <array>
#ifndef COMPONENT
#define COMPONENT 4
#endif
using V=Eigen::Vector3d;
static AI_IDS_h2_ar_meyer meyer;
static double reference[4];
extern "C" void dipole_init(bool) {
    meyer.init(); double derivative[4];
    h2ar_radial(6,20,reference,derivative);
}
extern "C" void dipole_lab(double *q,double *out) {
    std::vector<double> angular={6,q[0],q[1],q[3],q[4]};
    double A[4],dA[4]; h2ar_radial(q[2],20,A,dA);
    V result=V::Zero();
    if constexpr(COMPONENT==0) result=meyer.dipole_vector_01(angular)*A[0]/reference[0];
    if constexpr(COMPONENT==1) result=meyer.dipole_vector_21(angular)*A[1]/reference[1];
    if constexpr(COMPONENT==2) result=meyer.dipole_vector_23(angular)*A[2]/reference[2];
    if constexpr(COMPONENT>=3) {
        std::array<V,4> v={meyer.dipole_vector_01(angular),meyer.dipole_vector_21(angular),meyer.dipole_vector_23(angular),V::Zero()};
        v[3]=meyer.dipole_vector(angular)-v[0]-v[1]-v[2];
        if constexpr(COMPONENT==3) result=v[3]*A[3]/reference[3];
        if constexpr(COMPONENT==4) for(int a=0;a<4;a++) result+=v[a]*A[a]/reference[a];
    }
    for(int k=0;k<3;k++) out[k]=result[k];
}
