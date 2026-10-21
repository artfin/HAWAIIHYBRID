/* Rank-3 envelope controls through unmodified HAWAII phase-space integration.
 * ATOM/ATOM removes the decoupled rotor from the phase space, NOT the tensor
 * angular dependence. The seven tensor channels are integrated in 3 groups.
 */
#define USE_MPI
#include "hawaii.h"
#include "hep_hawaii.h"
#include "translational_components.h"
static int group,component;
static double v0(double *q) {return h2ar_v0(q[2]);}
static void tensor_group(double *q,double *out) {
    double t[11]; h2ar_translational_component(q,component,t);
    for(int k=0;k<3;k++)out[k]=(3*group+k<2*h2ar_component_L(component)+1)?t[3*group+k]:0;
}
int main(int argc,char **argv) {
    MPI_Init(&argc,&argv);INIT_WRANK;INIT_WSIZE;
    if(argc!=5){if(!_wrank)fprintf(stderr,"phase_control all|nonnegative group points iterations\n");MPI_Abort(MPI_COMM_WORLD,2);}
    const char *name=getenv("H2AR_COMPONENT");
    const char *names[4]={"01","21","23","45"};component=-1;
    for(int c=0;c<4;c++)if(name && strcmp(name,names[c])==0)component=c;
    assert(component>=0);
    group=atoi(argv[2]);size_t points=strtoull(argv[3],NULL,10),iterations=strtoull(argv[4],NULL,10);
    assert(group>=0&&3*group<2*h2ar_component_L(component)+1&&points>0&&iterations>1);
    int all=!strcmp(argv[1],"all");assert(all||!strcmp(argv[1],"nonnegative"));
    double mass=2*m_D*m_Ar/(2*m_D+m_Ar),T=164.;
    pes=v0;dipole_1=tensor_group;dipole_2=tensor_group;
    MoleculeSystem ms=init_ms(mass,ATOM,ATOM,NULL,NULL,164203);
    CalcParams params={0};params.ps=all?PAIR_STATE_ALL:PAIR_STATE_FREE_AND_METASTABLE;
    params.sampler_Rmin=3.;params.sampler_Rmax=40.;params.pair_symmetry_factor=1.;
    double pf=analytic_full_partition_function_by_V(&ms,T);
    for(int n=0;n<=2;n+=2) {
        double mean,err; c_mpi_perform_integration(&ms,n==0?INTEGRAND_M0:INTEGRAND_M2,&params,T,iterations,points,&mean,&err);
        double factor=(n==0?ZeroCoeff:SecondCoeff)/pf;
        if(!_wrank)printf("RESULT {\"state\":\"%s\",\"group\":%d,\"moment\":%d,\"mean\":%.17g,\"stderr\":%.17g,\"mass_au\":%.17g,\"rmax\":40,\"points_per_iteration\":%zu,\"iterations\":%zu}\n",argv[1],group,n,mean*factor,err*factor,mass,points,iterations);
        fflush(stdout);
    }
    free_ms(&ms);MPI_Finalize();return 0;
}
