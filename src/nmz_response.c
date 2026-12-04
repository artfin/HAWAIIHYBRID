#include "nmz.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <float.h>
#define NMZ_PI 3.14159265358979323846
static size_t nn(const NmzCorrelation *c) {
    return c->channels*c->channels;
}
double nmz_frequency_jacobian(void) {
    return 2*NMZ_PI*29979245800.0*2.4188843265864e-17;
}
double nmz_density(double bar,double T) {
    return bar*1e5/(1.380649e-23*T)*pow(5.29177210903e-11,3);
}
/* estimate zero: pooled; estimate b+1: delete statistical block b. */
static NmzComplex value(const NmzCorrelation *c,size_t e,size_t l,size_t i,size_t j) {
    NmzComplex v=0;
    uint64_t count=0;
    for(size_t b=0;b<c->blocks;++b)if(e!=b+1) {
        v+=c->q[(b*c->lags+l)*nn(c)+i*c->channels+j];
        count+=c->counts[6*b+1];
    }
    return count&&c->s0[j]>0?v/(count*c->s0[j]):0;
}
NmzMemory *nmz_memory(const NmzCorrelation *source,size_t begin) {
    if(!source||begin<1||begin>=source->lags||source->lags-begin<3)return NULL;
    for(size_t b=0;b<source->blocks;++b)if(!source->counts[6*b+1]||source->counts[6*b+2]||source->counts[6*b+3])return NULL;
    NmzMemory *m=calloc(1,sizeof(*m));
    if(!m)return NULL;
    m->correlation=nmz_clone(source);
    m->tail_begin=begin;
    size_t len=(source->blocks+1)*nn(source);
    m->c0=calloc(len,sizeof(NmzComplex));
    m->c1=calloc(len,sizeof(NmzComplex));
    m->tail_rms=calloc(len,sizeof(double));
    if(!m->correlation||!m->c0||!m->c1||!m->tail_rms) {
        nmz_memory_free(m);
        return NULL;
    }
    const NmzCorrelation *c=m->correlation;
    size_t n=c->channels,N=c->lags-begin;
    for(size_t e=0;e<=c->blocks;++e)for(size_t i=0;i<n;++i)for(size_t j=0;j<n;++j) {
        size_t index=e*nn(c)+i*n+j;
        double dw=c->omega[i]-c->omega[j];
        NmzComplex y=0,xy=0,xmean=0;
        double variance=0;
        for(size_t l=begin;l<c->lags;++l) {
            double t=l*c->dt;
            NmzComplex x=i==j?t:cexp(I*dw*t);
            xmean+=x;
            y+=value(c,e,l,i,j);
        }
        xmean/=N;
        y/=N;
        for(size_t l=begin;l<c->lags;++l) {
            double t=l*c->dt;
            NmzComplex x=(i==j?t:cexp(I*dw*t))-xmean;
            variance+=creal(x*conj(x));
            xy+=conj(x)*(value(c,e,l,i,j)-y);
        }
        if(variance<DBL_MIN) {
            if(c->s0[j]>0&&c->s0[i]>0) {
                nmz_memory_free(m);
                return NULL;
            }
            continue;
        }
        m->c1[index]=xy/variance;
        m->c0[index]=y-m->c1[index]*xmean;
        for(size_t l=begin;l<c->lags;++l) {
            NmzComplex r=value(c,e,l,i,j)-m->c0[index]-m->c1[index]*(i==j?l*c->dt:cexp(I*dw*l*c->dt));
            m->tail_rms[index]+=creal(r*conj(r))/N;
        }
        m->tail_rms[index]=sqrt(m->tail_rms[index]);
    }
    return m;
}
void nmz_memory_free(NmzMemory *m) {
    if(m) {
        nmz_free(m->correlation);
        free(m->c0);
        free(m->c1);
        free(m->tail_rms);
        free(m);
    }
}
/* Exact transform of the piecewise-linear residual; stable near z=0. */
static NmzComplex integrate_segment(NmzComplex z,double t,double dt,NmzComplex a,NmzComplex b) {
    NmzComplex u=z*dt,A,B;
    if(cabs(u)<0.02) {
        A=0;
        B=0;
        NmzComplex term=1;
        for(int k=0;k<12;++k) {
            A+=term/(k+1);
            B+=term/(k+2);
            term*=-u/(k+1);
        }
    }
    else {
        NmzComplex E=cexp(-u);
        A=(1-E)/u;
        B=(1-(1+u)*E)/(u*u);
    }
    return dt*cexp(-z*t)*(a*A+(b-a)*B);
}
NmzComplex nmz_sigma(const NmzMemory *m,size_t e,size_t i,size_t j,NmzComplex z,double reference) {
    const NmzCorrelation *c=m->correlation;
    size_t ix=e*nn(c)+i*c->channels+j;
    if(e>c->blocks||i>=c->channels||j>=c->channels)return NAN;
    NmzComplex zi=z+I*(c->omega[i]-reference),zj=z+I*(c->omega[j]-reference),a=m->c0[ix],b=m->c1[ix];
    double dw=c->omega[i]-c->omega[j];
    NmzComplex integral=0,previous=value(c,e,0,i,j)-a-(i==j?0:b);
    for(size_t l=1;l<c->lags;++l) {
        double t=l*c->dt;
        NmzComplex residual=value(c,e,l,i,j)-a-b*(i==j?t:cexp(I*dw*t));
        integral+=integrate_segment(zi,t-c->dt,c->dt,previous,residual);
        previous=residual;
    }
    return i==j?-b-zi*a-zi*zi*integral:-zj*a-zi*b-zi*zj*integral;
}
int nmz_inverse(size_t n,const NmzComplex *a,NmzComplex *inverse) {
    if(!n||n>256)return 0;
    NmzComplex *w=malloc(n*n*sizeof(*w));
    if(!w)return 0;
    memcpy(w,a,n*n*sizeof(*w));
    memset(inverse,0,n*n*sizeof(*inverse));
    for(size_t i=0;i<n;++i)inverse[i*n+i]=1;
    for(size_t k=0;k<n;++k) {
        size_t p=k;
        for(size_t i=k+1;i<n;++i)if(cabs(w[i*n+k])>cabs(w[p*n+k]))p=i;
        if(!isfinite(cabs(w[p*n+k]))||cabs(w[p*n+k])<DBL_MIN) {
            free(w);
            return 0;
        }
        for(size_t j=0;j<n;++j) {
            NmzComplex tmp=w[k*n+j];
            w[k*n+j]=w[p*n+j];
            w[p*n+j]=tmp;
            tmp=inverse[k*n+j];
            inverse[k*n+j]=inverse[p*n+j];
            inverse[p*n+j]=tmp;
        }
        NmzComplex pivot=w[k*n+k];
        for(size_t j=0;j<n;++j) {
            w[k*n+j]/=pivot;
            inverse[k*n+j]/=pivot;
        }
        for(size_t i=0;i<n;++i)if(i!=k) {
            NmzComplex f=w[i*n+k];
            for(size_t j=0;j<n;++j) {
                w[i*n+j]-=f*w[k*n+j];
                inverse[i*n+j]-=f*inverse[k*n+j];
            }
        }
    }
    free(w);
    return 1;
}
int nmz_static_normalize(size_t n,const NmzComplex *c1,const NmzComplex *f0,const NmzComplex *s1,const NmzComplex *s0,NmzComplex *f1) {
    NmzComplex *inv=malloc(n*n*sizeof(*inv));
    if(!inv)return 0;
    if(!nmz_inverse(n,s0,inv)) {
        free(inv);
        return 0;
    }
    for(size_t i=0;i<n;++i)for(size_t j=0;j<n;++j) {
        f1[i*n+j]=0;
        for(size_t k=0;k<n;++k) {
            NmzComplex x=c1[i*n+k];
            for(size_t l=0;l<n;++l)x-=f0[i*n+l]*s1[l*n+k];
            f1[i*n+j]+=x*inv[k*n+j];
        }
    }
    free(inv);
    return 1;
}
static void measures(size_t n,const double *x,const double *y,double *peak,double *left,double *right,double *area,double *minimum) {
    size_t k=0;
    *area=0;
    *minimum=y[0];
    for(size_t i=1;i<n;++i) {
        if(y[i]>y[k])k=i;
        *minimum=fmin(*minimum,y[i]);
        *area+=(x[i]-x[i-1])*(y[i]+y[i-1])/2;
    }
    *peak=x[k];
    *left=NAN;
    *right=NAN;
    if(k==0||k+1==n||y[k]<=0) {
        *peak=NAN;
        return;
    }
    double half=y[k]/2;
    for(size_t i=k;i>0;--i)if(y[i-1]<=half) {
        *left=x[i-1]+(half-y[i-1])/(y[i]-y[i-1])*(x[i]-x[i-1]);
        break;
    }
    for(size_t i=k;i+1<n;++i)if(y[i+1]<=half) {
        *right=x[i]+(half-y[i])/(y[i+1]-y[i])*(x[i+1]-x[i]);
        break;
    }
    double denom=y[k-1]-2*y[k]+y[k+1];
    if(denom<0)*peak+=0.5*(y[k-1]-y[k+1])/denom*(x[k+1]-x[k]);
}
/* Delete-group pseudovalues, with actual group sizes. Equal groups reduce
 * to the usual (B-1)/B sum of squared leave-one-block deviations. */
static double jackknife(const double *x,double pooled,const NmzCorrelation *c) {
    size_t b=c->blocks;
    if(b<2||!isfinite(pooled))return NAN;
    double total=0,mean=0,var=0;
    for(size_t i=0;i<b;++i)total+=c->counts[6*i+1];
    for(size_t i=0;i<b;++i) {
        if(!isfinite(x[i]))return NAN;
        double h=c->counts[6*i+1]/total;
        mean+=pooled-(1-h)*x[i];
    }
    for(size_t i=0;i<b;++i) {
        double h=c->counts[6*i+1]/total,pseudo=(pooled-(1-h)*x[i])/h;
        var+=h*(pseudo-mean)*(pseudo-mean);
    }
    return sqrt(var/(b-1));
}
NmzSpectrum *nmz_spectrum(const NmzMemory *m,size_t channel,double pressure,double lo,double hi,size_t points,double eps,int impact,int matrix) {
    const NmzCorrelation *c=m->correlation;
    if(channel<1||channel>c->kmax||!isfinite(pressure)||pressure<=0||!isfinite(eps)||eps<=0||!isfinite(lo)||!isfinite(hi)||hi<=lo||points<3||points>1000000||c->temperature<=0)return NULL;
    NmzSpectrum *s=calloc(1,sizeof(*s));
    if(!s)return NULL;
    s->points=points;
    s->blocks=c->blocks;
    s->channel=channel;
    s->impact=impact;
    s->matrix=matrix;
    s->density=nmz_density(pressure,c->temperature);
    s->epsilon=eps;
    s->frequency=calloc(points,sizeof(double));
    s->value=calloc(points,sizeof(double));
    s->stderr=calloc(points,sizeof(double));
    s->memory=calloc(points,sizeof(NmzComplex));
    s->replicates=calloc(points*c->blocks,sizeof(double));
    size_t n=2*c->kmax;
    NmzComplex *a=malloc(n*n*sizeof(*a)),*inv=malloc(n*n*sizeof(*inv));
    double *peaks=malloc(3*c->blocks*sizeof(double));
    if(!s->frequency||!s->value||!s->stderr||!s->memory||!s->replicates||!a||!inv||!peaks) {
        free(a);
        free(inv);
        free(peaks);
        nmz_spectrum_free(s);
        return NULL;
    }
    double jac=nmz_frequency_jacobian(),ref=c->omega[channel];
    for(size_t e=0;e<=c->blocks;++e) {
        if(e&&c->blocks==1)break;
        double *y=e?s->replicates+(e-1)*points:s->value;
        for(size_t f=0;f<points;++f) {
            double delta=lo+(hi-lo)*f/(points-1);
            s->frequency[f]=delta;
            NmzComplex z=eps*jac-I*delta*jac,h=nmz_sigma(m,e,channel,channel,impact?0:z,ref),g;
            if(!matrix)g=1/(z+s->density*h);
            else {
                for(size_t i=0;i<n;++i)for(size_t j=0;j<n;++j)a[i*n+j]=s->density*nmz_sigma(m,e,i+1,j+1,impact?0:z,ref)+(i==j?z+I*(c->omega[i+1]-ref):0);
                if(!nmz_inverse(n,a,inv)) {
                    free(a);
                    free(inv);
                    free(peaks);
                    nmz_spectrum_free(s);
                    return NULL;
                }
                g=inv[(channel-1)*n+channel-1];
            }
            y[f]=jac*creal(g)/NMZ_PI;
            if(!isfinite(y[f])) {
                free(a);
                free(inv);
                free(peaks);
                nmz_spectrum_free(s);
                return NULL;
            }
            if(!e)s->memory[f]=h;
        }
        double area,min;
        if(e)measures(points,s->frequency,y,peaks+e-1,peaks+c->blocks+e-1,peaks+2*c->blocks+e-1,&area,&min);
        else measures(points,s->frequency,y,&s->peak,&s->left,&s->right,&s->area,&s->minimum);
    }
    double *v=malloc(c->blocks*sizeof(double));
    if(!v) {
        free(a);
        free(inv);
        free(peaks);
        nmz_spectrum_free(s);
        return NULL;
    }
    for(size_t f=0;f<points;++f) {
        for(size_t b=0;b<c->blocks;++b)v[b]=s->replicates[b*points+f];
        s->stderr[f]=jackknife(v,s->value[f],c);
    }
    s->peak_stderr=jackknife(peaks,s->peak,c);
    s->left_stderr=jackknife(peaks+c->blocks,s->left,c);
    s->right_stderr=jackknife(peaks+2*c->blocks,s->right,c);
    double count=0;
    for(size_t b=0;b<c->blocks;++b) {
        s->incoming+=c->incoming[b*c->channels+channel];
        s->outgoing+=c->outgoing[b*c->channels+channel];
        s->binary_occupancy+=c->occupancy[b];
        count+=c->counts[6*b+1];
    }
    s->binary_occupancy*=s->density/count;
    if(!s->incoming&&!s->outgoing)  {
        s->peak=s->left=s->right=NAN;
        s->peak_stderr=s->left_stderr=s->right_stderr=NAN;
        for(size_t f=0;f<points;++f)s->stderr[f]=NAN;
    }
    free(v);
    free(a);
    free(inv);
    free(peaks);
    return s;
}
void nmz_spectrum_free(NmzSpectrum *s) {
    if(s) {
        free(s->frequency);
        free(s->value);
        free(s->stderr);
        free(s->replicates);
        free(s->memory);
        free(s);
    }
}
int nmz_spectrum_write(FILE *f,const NmzSpectrum *s) {
    if(!f||!s)return 0;
    fprintf(f,"# HAWAII_NMZ_SPECTRUM 1 scattering kappa=%zu matrix=%d impact=%d density_bohr^-3=%.17g epsilon_cm^-1=%.17g\n",s->channel,s->matrix,s->impact,s->density,s->epsilon);
    fprintf(f,"# sampled_incoming=%llu sampled_outgoing=%llu binary_occupancy=%.17g; missing channel samples => undefined widths/uncertainties\n",(unsigned long long)s->incoming,(unsigned long long)s->outgoing,s->binary_occupancy);
    fprintf(f,"# peak left_half right_half area_in_grid minimum: %.17g %.17g %.17g %.17g %.17g\n# jackknife_SE_peak_left_right: %.17g %.17g %.17g\n",s->peak,s->left,s->right,s->area,s->minimum,s->peak_stderr,s->left_stderr,s->right_stderr);
    fprintf(f,"# detuning_cm^-1 profile_per_cm^-1 jackknife_SE memory_re_bohr^3/atu memory_im_bohr^3/atu\n");
    for(size_t i=0;i<s->points;++i)fprintf(f,"%.17g %.17g %.17g %.17g %.17g\n",s->frequency[i],s->value[i],s->stderr[i],creal(s->memory[i]),cimag(s->memory[i]));
    return !ferror(f);
}
int nmz_memory_write(FILE *f,const NmzMemory *m) {
    if(!f||!m)return 0;
    const NmzCorrelation *c=m->correlation;
    fprintf(f,"# HAWAII_NMZ_MEMORY 1 tail_begin=%zu\n# estimate row col tail_c0_re tail_c0_im tail_c1_re tail_c1_im residual_RMS\n",m->tail_begin);
    for(size_t e=0;e<=c->blocks;++e)for(size_t i=0;i<c->channels;++i)for(size_t j=0;j<c->channels;++j) {
        size_t x=e*nn(c)+i*c->channels+j;
        fprintf(f,"%zu %zu %zu %.17g %.17g %.17g %.17g %.17g\n",e,i,j,creal(m->c0[x]),cimag(m->c0[x]),creal(m->c1[x]),cimag(m->c1[x]),m->tail_rms[x]);
    }
    return !ferror(f);
}
