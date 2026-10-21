#include "translational_components.h"
#include "translational23.h"
#include "vendor/ai_ids_h2ar_meyer.hpp"
#include <gsl/gsl_integration.h>
#include <cstdio>
#include <algorithm>
using V=Eigen::Vector3d;
static V dip(AI_IDS_h2_ar_meyer &m,int c,std::vector<double> q) {
    if(c==0)return m.dipole_vector_01(q);
    if(c==1)return m.dipole_vector_21(q);
    if(c==2)return m.dipole_vector_23(q);
    return m.dipole_vector(q)-m.dipole_vector_01(q)-m.dipole_vector_21(q)-m.dipole_vector_23(q);
}
static void tensor(V r,int c,double *a) {
    double q[]={atan2(r.y(),r.x()),acos(r.z()/r.norm()),r.norm(),0,0};
    h2ar_translational_component(q,c,a);
}
extern "C" int test_h2ar_components(int, char **) {
    AI_IDS_h2_ar_meyer m;m.init();auto gl=gsl_integration_glfixed_table_alloc(10);
    double angular=0,addition=0,gradient=0,cross=0,regression=0;
    for(int n=0;n<16;n++) {
        double qa[]={.21*n,.12+.15*n,4.5+.45*n,0,0};
        double qb[]={.71+.39*n,.31+.1*n,5.+.4*n,0,0};
        double A[4],da[4],B[4],db[4],a[4][11],b[4][11],expected[4];
        h2ar_radial(qa[2],20,A,da);h2ar_radial(qb[2],20,B,db);
        double z=cos(qa[1])*cos(qb[1])+sin(qa[1])*sin(qb[1])*cos(qa[0]-qb[0]);
        for(int c=0;c<4;c++) {
            int L=h2ar_component_L(c);h2ar_translational_component(qa,c,a[c]);h2ar_translational_component(qb,c,b[c]);
            double dot=0,norm=0;for(int k=0;k<2*L+1;k++){dot+=a[c][k]*b[c][k];norm+=a[c][k]*a[c][k];}
            expected[c]=dot;
            addition=std::max(addition,fabs(dot-A[c]*B[c]*gsl_sf_legendre_Pl(L,z))/fabs(A[c]*B[c]));
            addition=std::max(addition,fabs(norm/(A[c]*A[c])-1));
            V r(qa[2]*sin(qa[1])*cos(qa[0]),qa[2]*sin(qa[1])*sin(qa[0]),qa[2]*cos(qa[1]));
            double sum=0,h=1e-5;
            for(int k=0;k<3;k++) {V plus=r,minus=r;plus[k]+=h;minus[k]-=h;double ap[11],am[11];tensor(plus,c,ap);tensor(minus,c,am);for(int j=0;j<2*L+1;j++)sum+=pow((ap[j]-am[j])/(2*h),2);}
            double exact=da[c]*da[c]+L*(L+1)*A[c]*A[c]/(qa[2]*qa[2]);gradient=std::max(gradient,fabs(sum/exact-1));
        }
        double old[7];h2ar_translational23(qa,old);for(int k=0;k<7;k++)regression=std::max(regression,fabs(old[k]-a[2][k]));
        double avg[4][4]={};
        for(int i=0;i<10;i++) {double x,w;gsl_integration_glfixed_point(-1,1,i,&x,&w,gl);
            for(int j=0;j<20;j++) {double phi=2*M_PI*j/20,theta=acos(x);V u[4],v[4];
                for(int c=0;c<4;c++){u[c]=dip(m,c,{qa[2],qa[0],qa[1],phi,theta});v[c]=dip(m,c,{qb[2],qb[0],qb[1],phi,theta});}
                for(int c=0;c<4;c++)for(int d=0;d<4;d++)avg[c][d]+=w*u[c].dot(v[d])/40;
            }
        }
        for(int c=0;c<4;c++)for(int d=0;d<4;d++) {
            double err=fabs(avg[c][d]-(c==d?expected[c]:0))/fabs(A[c]*B[d]);
            if(c==d)angular=std::max(angular,err);else cross=std::max(cross,err);
        }
    }
    gsl_integration_glfixed_table_free(gl);
    printf("{\"addition\":%.12g,\"Cartesian_Meyer\":%.12g,\"cross_components\":%.12g,\"gradient\":%.12g,\"regression23\":%.12g}\n",addition,angular,cross,gradient,regression);
    return addition>1e-12||angular>1e-10||cross>1e-10||gradient>1e-7||regression>1e-16;
}
