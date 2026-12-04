#include "nmz.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define REQUIRE(x) do {if(!(x)){fprintf(stderr,"NMZ control failed at %s:%d: %s\n",__FILE__,__LINE__,#x);return 1;}}while(0)
static double phase_control(double t) {
    return t<=1?2*(sin(t)-t)+(1-t)*(cos(t)-1):2*(sin(1)-1)+(t-1)*(cos(1)-1);
}
static NmzCorrelation *control(size_t lags,size_t blocks,double dt) {
    NmzCorrelation *c=nmz_create(1,lags,blocks,dt);if(!c)return NULL;
    c->temperature=300;c->radius=c->escape_radius=40;c->omega[1]=.7;c->omega[2]=-.7;
    c->s0[1]=c->s0[2]=.5;c->population[1]=c->population[2]=1;strcpy(c->provenance,"analytic_control");return c;
}
int test_nmz_controls(int argc,char **argv) {
    (void)argc;(void)argv;
    NmzCorrelation *c=control(81,2,.05);REQUIRE(c);
    for(size_t block=0;block<2;++block)for(int sign=-1;sign<=1;sign+=2){NmzHistory h={0};
        for(int k=0;k<=200;++k){double t=k/200.,phase=.7*t+sign*t,d[]={cos(phase),sin(phase),0},L[]={0,0,1};REQUIRE(nmz_history_add(&h,t,d,L,1/.7,1));}
        c->counts[block*6]++;REQUIRE(nmz_accumulate(c,block,&h,1,0));nmz_history_free(&h);
    }
    for(size_t l=0;l<c->lags;++l){double a=creal(c->q[l*9+4]);REQUIRE(fabs(a-phase_control(l*.05))<4e-6);REQUIRE(fabs(cimag(c->q[l*9+4]))<1e-12);}
    REQUIRE(cabs(c->q[4])==0);
    FILE *f=tmpfile();REQUIRE(f);REQUIRE(nmz_write(f,c));rewind(f);NmzCorrelation *roundtrip=nmz_read(f);REQUIRE(roundtrip);REQUIRE(memcmp(roundtrip->q,c->q,2*81*9*sizeof(NmzComplex))==0);REQUIRE(!strcmp(roundtrip->provenance,c->provenance));fclose(f);nmz_free(roundtrip);
    f=tmpfile();REQUIRE(f);fputs("HAWAII_NMZ 2 au scattering connected_origin_raw\n",f);rewind(f);REQUIRE(!nmz_read(f));fclose(f);
    c->counts[2]=1;REQUIRE(!nmz_memory(c,50));c->counts[2]=0;
    NmzMemory *m=nmz_memory(c,50);REQUIRE(m);
    REQUIRE(cabs(nmz_sigma(m,0,1,1,0,.7)-(1-cos(1)))<2e-6);
    /* Independent Simpson quadrature of k(t)=(1-t)cos(t), not a'' of stored a. */
    NmzComplex z=.03-.4*I,expected=0;
    for(int k=0;k<=10000;++k){double t=k/10000.;expected+=(k==0||k==10000?1:k%2?4:2)*cexp(-z*t)*(1-t)*cos(t)/30000.;}
    REQUIRE(cabs(nmz_sigma(m,0,1,1,z,.7)-expected)<3e-4);
    nmz_memory_free(m);nmz_free(c);
    /* Helicity sign and exact incoming/outgoing continuation, including a
       polar angular momentum axis and both channel binning choices. */
    for(int bins=0;bins<2;++bins){c=control(81,1,.05);NmzHistory h={0};
        for(int k=0;k<=20;++k){double t=k*.05,d[]={cos(.7*t),sin(.7*t),0},L[]={0,0,1};REQUIRE(nmz_history_add(&h,t,d,L,1/.7,1));}
        REQUIRE(cabs(h.samples[1].d[0]-cexp(-I*.7*.05)/2)<1e-15);
        c->counts[0]=1;REQUIRE(nmz_accumulate(c,0,&h,1,bins));for(size_t i=0;i<81*9;++i)REQUIRE(cabs(c->q[i])<1e-12);
        nmz_history_free(&h);nmz_free(c);
    }
    {NmzHistory h={0};double d[]={0,0,1},L[]={0,0,0};REQUIRE(nmz_history_add(&h,0,d,L,1,1));REQUIRE(nmz_history_add(&h,1,d,L,1,1));c=control(21,1,.1);c->counts[0]=1;REQUIRE(nmz_accumulate(c,0,&h,1,0));for(size_t i=0;i<21*9;++i)REQUIRE(cabs(c->q[i])<1e-12);nmz_free(c);nmz_history_free(&h);}
    /* A bin-changing encounter retains ordered transfer and conjugate
       channels; nearest and triangular partitions reconstruct the dipole. */
    for(int bins=0;bins<2;++bins){
        c=nmz_create(2,21,1,.1);REQUIRE(c);c->omega[1]=1;c->omega[2]=2;c->omega[3]=-1;c->omega[4]=-2;
        NmzHistory h={0};
        for(int k=0;k<=200;++k){double t=k/200.,j=1+t,phase=t+t*t/2,d[]={cos(phase),sin(phase),0},L[]={0,0,j};REQUIRE(nmz_history_add(&h,t,d,L,1,0));}
        c->counts[0]=1;REQUIRE(nmz_accumulate(c,0,&h,1,bins));REQUIRE(cabs(c->q[20*25+2*5+1])>.1);REQUIRE(c->counts[5]==1);REQUIRE(c->incoming[1]==1&&c->outgoing[2]==1);
        for(size_t l=0;l<c->lags;++l){NmzComplex positive=c->q[l*25+2*5+1],negative=c->q[l*25+4*5+3];REQUIRE(cabs(positive-conj(negative))<1e-12);}
        nmz_history_free(&h);nmz_free(c);
    }
    /* Exponential memory, plus instantaneous shift with sign convention. */
    c=control(2001,2,.01);
    for(size_t b=0;b<2;++b){c->counts[6*b]=c->counts[6*b+1]=1;for(size_t l=0;l<c->lags;++l){double t=l*c->dt;c->q[(b*c->lags+l)*9+4]=-.5*.4*(t-1+exp(-t))-.5*I*.2*t;}}
    m=nmz_memory(c,1500);REQUIRE(m);
    for(int k=0;k<5;++k){NmzComplex zc=.03-I*k*.3;REQUIRE(cabs(nmz_sigma(m,0,1,1,zc,.7)-(.4/(1+zc)+I*.2))<4e-6);}
    nmz_memory_free(m);nmz_free(c);
    /* Noncommuting static covariance: F1=(C1-F0*S1)*inverse(S0). */
    NmzComplex S0[]={2,1,1,3},S1[]={.2,.3,.1,.4},F0[]={1,.7*I,.2,2},C1[]={.3,.2*I,.4,.1},F1[4],check[4];
    REQUIRE(nmz_static_normalize(2,C1,F0,S1,S0,F1));
    for(int i=0;i<2;++i)for(int j=0;j<2;++j){check[i*2+j]=0;for(int k=0;k<2;++k)check[i*2+j]+=F1[i*2+k]*S0[k*2+j]+F0[i*2+k]*S1[k*2+j];REQUIRE(cabs(check[i*2+j]-C1[i*2+j])<1e-14);}
    /* Different-carrier matrix inverse expansion must return a constant
       noncommuting instantaneous generator for every complex frequency. */
    c=nmz_create(2,401,2,.01);REQUIRE(c);c->temperature=300;c->radius=c->escape_radius=40;
    c->omega[1]=.7;c->omega[2]=1.1;c->omega[3]=-.7;c->omega[4]=-1.1;
    for(int i=1;i<5;++i)c->s0[i]=1;
    NmzComplex M[]={.3+.1*I,.07+.02*I,-.04,.5-.2*I};
    for(int b=0;b<2;++b){c->counts[b*6]=c->counts[b*6+1]=1;for(size_t l=0;l<c->lags;++l){double t=l*c->dt;for(size_t i=1;i<=2;++i)for(size_t j=1;j<=2;++j){double w=c->omega[i]-c->omega[j];c->q[(b*c->lags+l)*25+i*5+j]=i==j?-M[(i-1)*2+j-1]*t:M[(i-1)*2+j-1]*(1-cexp(I*w*t))/(I*w);}}}
    m=nmz_memory(c,250);REQUIRE(m);for(size_t i=1;i<=2;++i)for(size_t j=1;j<=2;++j)REQUIRE(cabs(nmz_sigma(m,0,i,j,.03-.2*I,.7)-M[(i-1)*2+j-1])<1e-12);
    nmz_memory_free(m);nmz_free(c);
    /* Lorentzian area, shift sign, half heights and whole-block jackknife. */
    c=control(101,3,200);double density=nmz_density(1,300),jac=nmz_frequency_jacobian();NmzComplex rate=jac/density*(.1+I*.03);
    for(size_t b=0;b<3;++b){c->counts[b*6]=c->counts[b*6+1]=1;c->incoming[b*3+1]=1;for(size_t l=0;l<c->lags;++l)c->q[(b*c->lags+l)*9+4]=-.5*rate*l*c->dt;}
    m=nmz_memory(c,70);REQUIRE(m);NmzSpectrum *sp=nmz_spectrum(m,1,1,-10,10,20001,1e-6,0,0);REQUIRE(sp);
    REQUIRE(fabs(sp->peak-.03)<1e-9);REQUIRE(fabs(sp->right-sp->left-.200002)<3e-6);REQUIRE(fabs(sp->area-.993634)<1e-6);REQUIRE(sp->peak_stderr<1e-12);
    nmz_spectrum_free(sp);nmz_memory_free(m);nmz_free(c);
    REQUIRE(fabs(nmz_density(1,300)/3.57765832e-6-1)<1e-9);
    /* Folded normal sphere rate vs independently integrated Maxwell speed. */
    double folded=0,speed=0;for(int i=0;i<200000;++i){double v=(i+.5)*10/200000.;folded+=v*sqrt(2/3.141592653589793)*exp(-v*v/2)*10/200000.;speed+=v*v*v*sqrt(2/3.141592653589793)*exp(-v*v/2)*10/200000.;}REQUIRE(fabs(2*folded-speed)<1e-9);
    puts("NMZ: origin, free/static tails, matrix ordering, memory, spectrum, units and I/O controls passed");return 0;
}
#ifdef NMZ_TEST_MAIN
int main(void){return test_nmz_controls(0,NULL);}
#endif
