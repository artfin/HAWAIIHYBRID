#include "surface.h"
#include "vendor/ai_ids_h2ar_meyer.hpp"
#include <dlfcn.h>
#include <cstdio>
#include <cstdlib>
#include <string>
using V=Eigen::Vector3d;
extern "C" int test_h2ar_hawaii(int argc,char **argv) {
    if(argc!=2) return 2;
    AI_IDS_h2_ar_meyer original; original.init();
    using Dip=void(*)(double*,double*);
    Dip dips[5];
    for(int a=0;a<5;a++) {
        auto path=std::string(argv[1])+"/hawaii_dipole_"+std::to_string(a)+".so";
        void *h=dlopen(path.c_str(),RTLD_NOW|RTLD_LOCAL);
        if(!h) { puts(dlerror()); return 1; }
        ((void(*)(bool))dlsym(h,"dipole_init"))(false);
        dips[a]=(Dip)dlsym(h,"dipole_lab");
    }
    double worst=0;
    for(double r:{4.,5.,6.,8.,12.,18.}) for(int n=1;n<24;n++) {
        double q[]={.17*n,.08*n,r,.23*n,.11*n};
        std::vector<double> p={r,q[0],q[1],q[3],q[4]};
        V v[5]={original.dipole_vector_01(p),original.dipole_vector_21(p),original.dipole_vector_23(p),V::Zero(),original.dipole_vector(p)};
        v[3]=v[4]-v[0]-v[1]-v[2];
        double A[4],dA[4];h2ar_radial(r,20,A,dA);
        V sum=V::Zero(),total;
        for(int a=0;a<5;a++) {
            double o[3];dips[a](q,o);V actual(o[0],o[1],o[2]);
            double err=(actual-v[a]).norm()/(a<4?fabs(A[a]):v[a].norm());
            worst=fmax(worst,err);
            if(err>1e-9) return 1;
            if(a<4) sum+=actual; else total=actual;
        }
        if((sum-total).norm()>1e-14) return 1;
    }
    void *h=dlopen((std::string(argv[1])+"/hawaii_pes.so").c_str(),RTLD_NOW);
    if(!h) return 1;
    auto pes=(double(*)(double*))dlsym(h,"pes_lab");
    auto grad=(Dip)dlsym(h,"dpes_lab");
    double force_error=0;
    for(double r:{3.,4.,6.,8.,12.,20.,40.}) {
        double q[]={.31,.82,r,.51,1.17},d[5];grad(q,d);
        for(int k=0;k<5;k++) {
            q[k]+=1e-5;double vp=pes(q);q[k]-=2e-5;double vm=pes(q);q[k]+=1e-5;
            double error=fabs((vp-vm)/2e-5-d[k])/fmax(fabs(d[k]),1e-15);
            force_error=fmax(force_error,error); if(error>1e-6) return 1;
        }
    }
    printf("{\"dipole_max_relative_error\":%.10g,\"force_max_relative_error\":%.10g,\"status\":\"passed\"}\n",worst,force_error);
    return 0;
}
