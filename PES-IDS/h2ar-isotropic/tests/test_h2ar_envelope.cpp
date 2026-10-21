#include "translational23.h"
#include "vendor/ai_ids_h2ar_meyer.hpp"
#include <gsl/gsl_integration.h>
#include <cstdio>
#include <cstdlib>
#include <algorithm>
#include <Eigen/Geometry>
using V=Eigen::Vector3d;
static double dot7(double *a,double *b) {double v=0;for(int k=0;k<7;k++)v+=a[k]*b[k];return v;}
static void xyz_tensor(V r,double *a) {
    double q[]={atan2(r.y(),r.x()),acos(r.z()/r.norm()),r.norm(),0,0};
    h2ar_translational23(q,a);
}
extern "C" int test_h2ar_envelope(int, char **) {
    AI_IDS_h2_ar_meyer meyer;meyer.init();
    auto gl=gsl_integration_glfixed_table_alloc(8);
    double addition=0,physical=0,gradient=0,rotating=0;
    for(int n=0;n<30;n++) {
        double qa[]={.31*n,.08+.095*n,4.+.3*n,.27,.72};
        double qb[]={.23+.49*n,.1+.071*n,5.+.2*n,.27,.72};
        double a[7],b[7],A[4],dA[4],B[4],dB[4];
        h2ar_translational23(qa,a);h2ar_translational23(qb,b);
        h2ar_radial(qa[2],20,A,dA);h2ar_radial(qb[2],20,B,dB);
        double z=cos(qa[1])*cos(qb[1])+sin(qa[1])*sin(qb[1])*cos(qa[0]-qb[0]);
        double expected=A[2]*B[2]*(5*z*z*z-3*z)/2;
        addition=std::max(addition,fabs(dot7(a,b)-expected)/fabs(A[2]*B[2]));
        addition=std::max(addition,fabs(dot7(a,a)/(A[2]*A[2])-1));
        /* Independent average of the original Cartesian dipole over H2
         * orientations: validates the tensor normalization and unequal-time
         * angular contraction, not only the spherical-harmonic identity. */
        double avg=0;
        for(int i=0;i<8;i++) {
            double x,w;gsl_integration_glfixed_point(-1,1,i,&x,&w,gl);
            for(int j=0;j<16;j++) {
                double phi=2*M_PI*j/16,theta=acos(x);
                auto u=meyer.dipole_vector_23({qa[2],qa[0],qa[1],phi,theta});
                auto v=meyer.dipole_vector_23({qb[2],qb[0],qb[1],phi,theta});
                avg+=w*u.dot(v)/32;
            }
        }
        physical=std::max(physical,fabs(avg-dot7(a,b))/fabs(A[2]*B[2]));
        V r(qa[2]*sin(qa[1])*cos(qa[0]),qa[2]*sin(qa[1])*sin(qa[0]),qa[2]*cos(qa[1]));
        double norm=0,h=1e-5;
        for(int k=0;k<3;k++) {
            V plus=r,minus=r;plus[k]+=h;minus[k]-=h;
            double ap[7],am[7];xyz_tensor(plus,ap);xyz_tensor(minus,am);
            for(int m=0;m<7;m++)norm+=pow((ap[m]-am[m])/(2*h),2);
        }
        double exact=dA[2]*dA[2]+12*A[2]*A[2]/(qa[2]*qa[2]);
        gradient=std::max(gradient,fabs(norm/exact-1));
        qa[3]+=2;qa[4]+=1;double rotated[7];h2ar_translational23(qa,rotated);
        for(int k=0;k<7;k++)if(a[k]!=rotated[k])return 1;
    }
    /* Rotate a pair of DIFFERENT H2 orientations uniformly together.
     * This tests the rank-2 rotational factor, beyond the frozen-axis check:
     * <mu23(Ra,Ua).mu23(Rb,Ub)>SO(3) = A(Ra) A(Rb) P3(Ra.Rb) P2(Ua.Ub).
     * The translational directions are held fixed during this rotor average.
     */
    for(int n=0;n<5;n++) {
        double qa[]={.2+.31*n,.4+.2*n,5.+.3*n,0,0};
        double qb[]={1.3+.17*n,.7+.12*n,6.+.2*n,0,0};
        double a[7],b[7],A[4],dA[4],B[4],dB[4];
        h2ar_translational23(qa,a);h2ar_translational23(qb,b);
        h2ar_radial(qa[2],20,A,dA);h2ar_radial(qb[2],20,B,dB);
        double angle=.05+.31*n,avg=0;
        V u0(0,0,1),ut(sin(angle),0,cos(angle));
        for(int i=0;i<8;i++) {
            double x,w;gsl_integration_glfixed_point(-1,1,i,&x,&w,gl);
            for(int j=0;j<16;j++)for(int k=0;k<16;k++) {
                Eigen::Matrix3d rotation=(Eigen::AngleAxisd(2*M_PI*j/16,V::UnitZ())*
                    Eigen::AngleAxisd(acos(x),V::UnitY())*
                    Eigen::AngleAxisd(2*M_PI*k/16,V::UnitZ())).toRotationMatrix();
                V ua=rotation*ut,ub=rotation*u0;
                auto mu_a=meyer.dipole_vector_23({qa[2],qa[0],qa[1],atan2(ua.y(),ua.x()),acos(std::clamp(ua.z(),-1.,1.))});
                auto mu_b=meyer.dipole_vector_23({qb[2],qb[0],qb[1],atan2(ub.y(),ub.x()),acos(std::clamp(ub.z(),-1.,1.))});
                avg+=w*mu_a.dot(mu_b)/(2*16*16);
            }
        }
        double expected=dot7(a,b)*(3*cos(angle)*cos(angle)-1)/2;
        rotating=std::max(rotating,fabs(avg-expected)/fabs(A[2]*B[2]));
    }
    gsl_integration_glfixed_table_free(gl);
    printf("{\"addition_theorem_error\":%.12g,\"Meyer_angular_average_error\":%.12g,\"gradient_insertion_relative_error\":%.12g,\"rotating_H2_factorization_error\":%.12g}\n",addition,physical,gradient,rotating);
    return addition>1e-12||physical>1e-11||gradient>1e-7||rotating>1e-11;
}
