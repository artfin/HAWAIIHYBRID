/* Analysis-only executable: reuse the exact engine response, feature extraction,
 * and weighted jackknife in one translation unit. No trajectory resampling. */
#include "../../src/nmz_response.c"
#include <sys/stat.h>
static FILE *metrics, *contrasts;
static const char *outdir;
static NmzSpectrum *evaluate(const NmzMemory *m, size_t k, double pressure,
                            int impact, int matrix, size_t points, double eps,
                            double lo, double hi, const char *label, double *widths) {
    NmzSpectrum *s=nmz_spectrum(m,k,pressure,lo,hi,points,eps,impact,matrix);
    if(!s){fprintf(stderr,"Cannot construct %s\n",label);exit(2);}
    for(size_t b=0;b<s->blocks;++b) {
        double peak,left,right,area,min;
        measures(s->points,s->frequency,s->replicates+b*s->points,&peak,&left,&right,&area,&min);
        widths[b]=right-left;
    }
    double width=s->right-s->left,se=jackknife(widths,width,m->correlation);
    fprintf(metrics,"%s %zu %.17g %.17g %.17g %.17g %.17g %.17g %.17g\n",
            label,k,pressure,s->peak,s->peak_stderr,width,se,s->area,s->minimum);
    fflush(metrics);
    char path[4096];snprintf(path,sizeof(path),"%s/%s.txt",outdir,label);
    FILE *f=fopen(path,"w");if(!f||!nmz_spectrum_write(f,s)||fclose(f)){perror(path);exit(2);}
    return s;
}
int main(int argc,char **argv) {
    if(argc!=5&&argc!=6){fprintf(stderr,"usage: %s connected.nmz tail_begin output_dir mode(0=selected,1=extras,2=R0-R10) [pressure_bar]\n",argv[0]);return 2;}
    int mode=atoi(argv[4]);
    double pressure=argc==6?strtod(argv[5],NULL):1.0;
    if(mode<0||mode>2||!isfinite(pressure)||pressure<=0){fprintf(stderr,"Invalid mode or pressure\n");return 2;}
    FILE *f=fopen(argv[1],"r");if(!f){perror(argv[1]);return 2;}
    NmzCorrelation *c=nmz_read(f);fclose(f);
    if(!c){fprintf(stderr,"Invalid correlation\n");return 2;}
    NmzMemory *m=nmz_memory(c,strtoul(argv[2],NULL,10));
    if(!m){fprintf(stderr,"Incomplete ensemble or invalid tail fit\n");return 2;}
    outdir=argv[3];char path[4096];
    snprintf(path,sizeof(path),"%s/metrics.txt",outdir);metrics=fopen(path,"w");
    snprintf(path,sizeof(path),"%s/contrasts.txt",outdir);contrasts=fopen(path,"w");
    if(!metrics||!contrasts){perror(outdir);return 2;}
    fprintf(metrics,"# label kappa pressure_bar peak peak_SE FWHM FWHM_SE area minimum\n");
    fprintf(contrasts,"# kappa finite_minus_impact_FWHM paired_jackknife_SE\n");
    double *a=calloc(c->blocks,sizeof(double)),*b=calloc(c->blocks,sizeof(double)),*d=calloc(c->blocks,sizeof(double));
    size_t channels[]={1,2,6,11};char label[128];
    for(size_t j=0;j<(mode==2?11:4);++j){
        size_t k=mode==2?j+1:channels[j];
        snprintf(label,sizeof(label),"R%zu-finite",k-1);
        NmzSpectrum *sf=evaluate(m,k,pressure,0,0,2001,1e-5,-.5,.5,label,a);
        snprintf(label,sizeof(label),"R%zu-impact",k-1);
        NmzSpectrum *si=evaluate(m,k,pressure,1,0,2001,1e-5,-.5,.5,label,b);
        for(size_t e=0;e<c->blocks;++e)d[e]=a[e]-b[e];
        double delta=(sf->right-sf->left)-(si->right-si->left);
        fprintf(contrasts,"%zu %.17g %.17g\n",k,delta,jackknife(d,delta,c));fflush(contrasts);
        nmz_spectrum_free(sf);nmz_spectrum_free(si);
        if(mode==1){
            snprintf(label,sizeof(label),"R%zu-wide",k-1);
            nmz_spectrum_free(evaluate(m,k,pressure,0,0,8001,1e-5,-20,20,label,a));
            if(k<=2){
                snprintf(label,sizeof(label),"R%zu-finegrid",k-1);
                nmz_spectrum_free(evaluate(m,k,pressure,0,0,4001,1e-5,-.5,.5,label,a));
                snprintf(label,sizeof(label),"R%zu-eps1e6",k-1);
                nmz_spectrum_free(evaluate(m,k,pressure,0,0,2001,1e-6,-.5,.5,label,a));
                snprintf(label,sizeof(label),"R%zu-scalar201",k-1);
                nmz_spectrum_free(evaluate(m,k,pressure,0,0,201,1e-5,-.5,.5,label,a));
                snprintf(label,sizeof(label),"R%zu-matrix201",k-1);
                nmz_spectrum_free(evaluate(m,k,pressure,0,1,201,1e-5,-.5,.5,label,b));
            }
        }
    }
    fclose(metrics);fclose(contrasts);free(a);free(b);free(d);nmz_memory_free(m);nmz_free(c);
    return 0;
}
