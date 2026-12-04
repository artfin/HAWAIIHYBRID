/* Analysis only: scalar dilute-limit HWHM coefficients and pressure checks.
 * Reuse native response and weighted block jackknife without trajectory changes. */
#include "../../src/nmz_response.c"
int main(int argc,char **argv) {
    if(argc!=4){fprintf(stderr,"usage: %s connected.nmz tail_begin output_dir\n",argv[0]);return 2;}
    FILE *in=fopen(argv[1],"r");if(!in){perror(argv[1]);return 2;}
    NmzCorrelation *c=nmz_read(in);fclose(in);
    NmzMemory *m=c?nmz_memory(c,strtoul(argv[2],NULL,10)):NULL;
    if(!m){fprintf(stderr,"Invalid or incomplete correlation\n");return 2;}
    double *rep=calloc(c->blocks,sizeof(double));if(!rep)return 2;
    char path[4096];
    snprintf(path,sizeof(path),"%s/coefficients.dat",argv[3]);FILE *co=fopen(path,"w");
    snprintf(path,sizeof(path),"%s/pressure-checks.dat",argv[3]);FILE *pr=fopen(path,"w");
    if(!co||!pr){perror(argv[3]);return 2;}
    fprintf(co,"# J_lower gamma_HWHM_cm-1_atm-1 gamma_SE temperature_K\n");
    fprintf(pr,"# J_lower pressure_atm finite_HWHM_over_p finite_SE impact_HWHM_over_p impact_SE analytic_gamma finite_minus_impact paired_SE\n");
    double rho_atm=nmz_density(1.01325,c->temperature),jac=nmz_frequency_jacobian();
    const double pressures[]={.01,.1,.3,753.1/760.,1.};
    for(size_t j=0;j<=10;++j){
        size_t k=j+1;
        double gamma=rho_atm*creal(nmz_sigma(m,0,k,k,0,c->omega[k]))/jac;
        for(size_t e=1;e<=c->blocks;++e)rep[e-1]=rho_atm*creal(nmz_sigma(m,e,k,k,0,c->omega[k]))/jac;
        fprintf(co,"%zu %.17g %.17g %.17g\n",j,gamma,jackknife(rep,gamma,c),c->temperature);fflush(co);
        for(size_t q=0;q<sizeof(pressures)/sizeof(*pressures);++q){
            double p=pressures[q],eps=1e-8*p;
            NmzSpectrum *s[2];double val[2],se[2];
            double *r[2]={calloc(c->blocks,sizeof(double)),calloc(c->blocks,sizeof(double))};
            if(!r[0]||!r[1])return 2;
            for(int mode=0;mode<2;++mode){
                s[mode]=nmz_spectrum(m,k,p*1.01325,-.5*p,.5*p,4001,eps,mode,0);
                if(!s[mode])return 2;
                val[mode]=((s[mode]->right-s[mode]->left)/2-eps)/p;
                for(size_t b=0;b<c->blocks;++b){
                    double peak,left,right,area,min;
                    measures(s[mode]->points,s[mode]->frequency,s[mode]->replicates+b*s[mode]->points,&peak,&left,&right,&area,&min);
                    r[mode][b]=((right-left)/2-eps)/p;
                }
                se[mode]=jackknife(r[mode],val[mode],c);
            }
            for(size_t b=0;b<c->blocks;++b)rep[b]=r[0][b]-r[1][b];
            fprintf(pr,"%zu %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g\n",j,p,val[0],se[0],val[1],se[1],gamma,val[0]-val[1],jackknife(rep,val[0]-val[1],c));fflush(pr);
            for(int mode=0;mode<2;++mode){nmz_spectrum_free(s[mode]);free(r[mode]);}
        }
    }
    fclose(co);fclose(pr);free(rep);nmz_memory_free(m);nmz_free(c);return 0;
}
