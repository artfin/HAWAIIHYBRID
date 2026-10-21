// Native migration of the isotropic correlation validation. Independent radial
// formulas and GSL quadrature are deliberately separate from the model headers.
#include "regression.hpp"
#include <dlfcn.h>
#include <functional>
#include <iomanip>
#include <gsl/gsl_errno.h>
#include <gsl/gsl_integration.h>
#include <gsl/gsl_sf_gamma.h>
#include <gsl/gsl_sf_legendre.h>
#include <Eigen/Geometry>
using namespace regression;
namespace {
using V=Eigen::Vector3d;
using Pair=std::array<double,2>;
Pair radial(int c,double r) {
    if(c==0){double e=exp((-.094*r-.760)*r+7.944);return {.0033444*e-278.846/pow(r,7),.0033444*e*(-.188*r-.760)+7*278.846/pow(r,8)};}
    if(c==1){double x=std::min(r,20.),s=.064*x-1.959,a=.0021221688716970664302/sqrt(2)*exp((.032*x-1.959)*x+10.602+s*(r-x));return {a,s*a};}
    if(c==2){double e=.0013837353901667760697*exp((-.041*r-.930)*r+7.056);return {(e+15.933135378826102222/pow(r,4))/sqrt(3),(e*(-.082*r-.930)-4*15.933135378826102222/pow(r,5))/sqrt(3)};}
    double e=.00025960749218772558374*exp((-.057*r-.892)*r+7.404);return {(e+22.642424340162870464/pow(r,6))/sqrt(5),(e*(-.114*r-.892)-6*22.642424340162870464/pow(r,7))/sqrt(5)};
}
struct Library {
    void *h;
    explicit Library(const fs::path &p):h(dlopen(p.c_str(),RTLD_NOW|RTLD_LOCAL)){require(h!=nullptr,"Cannot load "+p.string());}
    ~Library(){dlclose(h);}
    template<class T>T symbol(const char *name){auto p=dlsym(h,name);require(p!=nullptr,std::string("Missing symbol ")+name);return reinterpret_cast<T>(p);}
};
double integral(const std::function<double(double)> &fn,double a,double b,double atol,double rtol=3e-13,double split=0) {
    auto workspace=gsl_integration_workspace_alloc(1000);require(workspace,"GSL allocation failed");
    gsl_function f;f.function=[](double x,void *p){return (*static_cast<const std::function<double(double)>*>(p))(x);};f.params=const_cast<void*>(static_cast<const void*>(&fn));
    double result,error;int status;
    if(split>a && split<b){double points[]={a,split,b};status=gsl_integration_qagp(&f,points,3,atol,rtol,1000,workspace,&result,&error);}
    else status=gsl_integration_qag(&f,a,b,atol,rtol,1000,GSL_INTEG_GAUSS61,workspace,&result,&error);
    gsl_integration_workspace_free(workspace);
    require(status==0 && std::isfinite(result),"Numerical control quadrature failed: "+std::string(gsl_strerror(status)));return result;
}
struct State {double ppf,c0,m0,m2,curvature,cf,boundary,var,se;};
void emit(std::ostream &o,const State &s) {
    o<<"{\"partial_partition_function_ratio_bohr3\":"<<s.ppf<<",\"C0_raw_atomic\":"<<s.c0<<",\"M0_HAWAII\":"<<s.m0<<",\"M2_HAWAII\":"<<s.m2<<",\"expected_curvature_M2_HAWAII\":"<<s.curvature<<",\"expected_cf_file_C0\":"<<s.cf<<",\"finite_shell_curvature_correction_M2\":"<<s.boundary<<",\"relative_C0_variance_coefficient\":"<<s.var<<",\"predicted_relative_C0_SE\":"<<s.se<<"}";
}
}
extern "C" int test_model_correlation(int,char **) {
    gsl_set_error_handler_off();auto root=fs::current_path(),work=workspace("model-correlation");
    const char *names[]={"01","21","23","45"};const int ranks[]={1,1,3,5};
    auto gl=gsl_integration_glfixed_table_alloc(12);require(gl,"GSL allocation failed");
    for(int c=0;c<4;++c) {
        int L=ranks[c];Library lib(root/"build/h2ar-isotropic"/(std::string("observable_")+names[c]+".so"));
        auto pes=lib.symbol<double(*)(double*)>("pes_lab");auto grad=lib.symbol<void(*)(double*,double*)>("dpes_lab");
        auto dip=lib.symbol<void(*)(double*,double*)>("dipole_lab");auto rad=lib.symbol<void(*)(double,double*)>("radial_value");
        auto potential=[&](double r){double q[]={.3,1.,r};return pes(q);};
        auto channels=[&](V n) -> V {double q[]={atan2(n.y(),n.x()),acos(std::clamp(n.z(),-1.,1.)),8.},out[3];dip(q,out);return V(out[0],out[1],out[2])/radial(c,8.)[0];};
        for(double r:{3.,4.5,5.5,6.8,8.,12.,19.999,20.,20.001,40.,100.}) {
            double q[]={.37,1.1,r};
            for(auto callback:{grad,dip}) {
                double out[]={1234.,0.,0.,0.,5678.,9012.};callback(q,out+1);
                require(out[0]==1234 && out[4]==5678 && out[5]==9012,"Model callback buffer overwrite");
                require(q[0]==.37 && q[1]==1.1 && q[2]==r,"Model callback changed input");
                for(int k=1;k<=3;++k)require(std::isfinite(out[k]),"Nonfinite model output");
            }
            double d[3];grad(q,d);double central=(potential(r+1e-5)-potential(r-1e-5))/2e-5;
            require(d[0]==0 && d[1]==0 && std::abs(d[2]-central)<2e-10+2e-7*std::abs(central),"PES derivative mismatch");
            Pair a;rad(r,a.data());auto expected=radial(c,r);
            for(int k=0;k<2;++k)require(std::abs(a[k]-expected[k])<=1e-30+1e-13*std::abs(expected[k]),"Independent radial formula mismatch");
            double rd=(radial(c,r+1e-5)[0]-radial(c,r-1e-5)[0])/2e-5;
            require(std::abs(rd-a[1])<3e-7*std::max(std::abs(a[1]),1e-30),"Radial derivative mismatch");
        }
        // Compare exported channels with independent associated Legendre functions.
        for(int i=0;i<53;++i) {
            double t=.001+(M_PI-.002)*i/52,p=.03+(2*M_PI-.06)*i/52,z=cos(t);
            V n(sin(t)*cos(p),sin(t)*sin(p),z);
            V expected(gsl_sf_legendre_Pl(L,z),sqrt(2./(L*(L+1)))*gsl_sf_legendre_Plm(L,1,z)*cos(p),sqrt(2./(L*(L+1)))*gsl_sf_legendre_Plm(L,1,z)*sin(p));
            expected*=sqrt((2.*L+1)/3.);
            require((channels(n)-expected).cwiseAbs().maxCoeff()<2e-12,"Angular coefficients mismatch");
        }
        // Integrate simultaneous rotations of pairs over SO(3), including
        // parallel, antiparallel, orthogonal, and general directions.
        const V left[]={V(.2,-.4,.7),V(0,0,1),V(0,0,1),V(1,0,0),V(.3,.6,-.2)};
        const V right[]={V(.5,.2,-.3),V(0,0,1),V(0,0,-1),V(0,1,0),V(-.2,.5,.8)};
        for(int n=0;n<5;++n) {
            V a=left[n].normalized(),b=right[n].normalized();double avg=0;
            for(int i=0;i<12;++i) {
                double z,w;gsl_integration_glfixed_point(-1,1,i,&z,&w,gl);
                for(int j=0;j<24;++j)for(int k=0;k<24;++k) {
                    Eigen::Matrix3d rotation=(Eigen::AngleAxisd(M_PI*j/12,V::UnitZ())*Eigen::AngleAxisd(acos(z),V::UnitY())*Eigen::AngleAxisd(M_PI*k/12,V::UnitZ())).toRotationMatrix();
                    avg+=w*channels(rotation*a).dot(channels(rotation*b))/(2*24*24);
                }
            }
            require(std::abs(avg-gsl_sf_legendre_Pl(L,a.dot(b)))<2e-12,"Haar averaged angular identity failed");
        }
        auto norm=[&](double z){return (2.*L+1)/3*(pow(gsl_sf_legendre_Pl(L,z),2)+2./(L*(L+1))*pow(gsl_sf_legendre_Plm(L,1,z),2));};
        require(std::abs(integral(norm,-1,1,1e-14)/2-1)<1e-12,"Angular normalization failed");
        double fourth=integral([&](double z){return pow(norm(z),2);},-1,1,1e-14)/2;
        for(int iso=0;iso<2;++iso) {
            double T=iso?164.:195.,mu=iso?6670.57290835349:3497.876977089061,kt=1.380649e-23/4.3597447222071e-18*T;
            auto weight=[&](double r){return 4*M_PI*r*r*exp(-potential(r)/kt);};
            double lo=5,hi=7;require(potential(lo)*potential(hi)<0,"Potential zero not bracketed");
            for(int i=0;i<48;++i){double mid=(lo+hi)/2;if(potential(lo)*potential(mid)>0)lo=mid;else hi=mid;}
            double zero=(lo+hi)/2;State states[3];
            // Integrate ALL, BOUND, and FREE_AND_METASTABLE independently;
            // incomplete gamma factors select the appropriate momentum sector.
            for(int state=0;state<3;++state) {
                auto fraction=[&](double r,double p){double x=std::max(0.,-potential(r)/kt);return state==0?1.:state==1?gsl_sf_gamma_inc_P(p,x):gsl_sf_gamma_inc_Q(p,x);};
                auto integrate=[&](const std::function<double(double)> &f,double atol){return integral(f,3,20,atol,3e-13,zero);};
                double ppf=integrate([&](double r){return weight(r)*fraction(r,1.5);},1e-9);
                double c0=integrate([&](double r){return weight(r)*fraction(r,1.5)*pow(radial(c,r)[0],2);},1e-20);
                double dot2=integrate([&](double r){auto a=radial(c,r);return weight(r)*kt/mu*(a[1]*a[1]+L*(L+1)*a[0]*a[0]/(r*r))*fraction(r,2.5);},1e-25);
                auto flux=[&](double r){auto a=radial(c,r);return weight(r)*kt/mu*a[0]*a[1]*fraction(r,2.5);};
                double boundary=flux(3)-flux(20),a4=integrate([&](double r){return weight(r)*fraction(r,1.5)*pow(radial(c,r)[0],4);},1e-28);
                double var=fourth*a4*ppf/(c0*c0)-1;require(var>=0 && std::isfinite(var),"Invalid variance control");
                states[state]={ppf,c0,.00361479637/(4*M_PI)*c0,13856114.29344114*dot2,13856114.29344114*(dot2+boundary),c0*pow(5.29177210903e-11,3),13856114.29344114*boundary,var,sqrt(var/(state==1?100000:2000000))};
            }
            for(auto member:{&State::ppf,&State::m0,&State::m2,&State::curvature})
                require(std::abs((states[1].*member+states[2].*member)/(states[0].*member)-1)<1e-10,"Sector controls do not sum to ALL");
            double tail=integral([&](double r){return weight(r)*pow(radial(c,r)[0],2);},20,1000,1e-21,1e-10);
            std::ostringstream out;out<<std::setprecision(17)<<"{\"passed\":true,\"isotope\":\""<<(iso?"D2":"H2")<<"\",\"temperature_K\":"<<T<<",\"reduced_mass_au\":"<<mu<<",\"component\":\""<<names[c]<<"\",\"L\":"<<L<<",\"lambda_rank\":"<<(names[c][0]-'0')<<",\"tail21_bohr\":20,\"rmin_bohr\":3,\"rmax_bohr\":20,\"angular_fourth_moment\":"<<fourth<<",\"states\":{\"ALL\":";emit(out,states[0]);out<<",\"BOUND\":";emit(out,states[1]);out<<",\"FREE_AND_METASTABLE\":";emit(out,states[2]);out<<"},\"omitted_classical_M0_fraction\":"<<tail/(tail+states[0].c0)<<",\"bound_fraction_M0\":"<<states[1].m0/states[0].m0<<"}\n";
            write(work/(std::string(iso?"D2_":"H2_")+names[c]+".json"),out.str());
        }
        printf("PASS isotropic correlation component %s\n",names[c]);fflush(stdout);
    }
    gsl_integration_glfixed_table_free(gl);return 0;
}
