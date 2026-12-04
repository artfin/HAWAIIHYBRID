#include "nmz.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <limits.h>
static size_t cells(const NmzCorrelation *c)  {
    return c->channels*c->channels;
}
NmzCorrelation *nmz_create(size_t k,size_t l,size_t b,double dt)  {
    if(!k || k>128 || l<3 || !b || b>10000 || !isfinite(dt) || dt<=0) return NULL;
    size_t n=2*k+1;
    /* Bound allocations from malformed/untrusted files (512 MiB raw sums). */
    if(l>((size_t)1<<29)/sizeof(NmzComplex)/n/n/b)return NULL;
    if(l>SIZE_MAX/n/n/b/sizeof(NmzComplex)) return NULL;
    NmzCorrelation *c=calloc(1,sizeof(*c));
    if(!c) return NULL;
    c->kmax=k;
    c->channels=n;
    c->lags=l;
    c->blocks=b;
    c->dt=dt;
    c->omega=calloc(n,sizeof(double));
    c->population=calloc(n,sizeof(double));
    c->s0=calloc(n,sizeof(double));
    c->q=calloc(b*l*n*n,sizeof(NmzComplex));
    c->s1=calloc(b*n*n,sizeof(NmzComplex));
    c->incoming=calloc(b*n,sizeof(uint64_t));
    c->outgoing=calloc(b*n,sizeof(uint64_t));
    c->occupancy=calloc(b,sizeof(double));
    c->counts=calloc(b*6,sizeof(uint64_t));
    c->flux=calloc(b,sizeof(double));
    c->residence=calloc(b,sizeof(double));
    c->balance=calloc(b*n,sizeof(double));
    if(!c->incoming||!c->outgoing||!c->occupancy||!c->omega||!c->population||!c->s0||!c->q||!c->s1||!c->counts||!c->flux||!c->residence||!c->balance) {
        nmz_free(c);
        return NULL;
    }
    return c;
}
void nmz_free(NmzCorrelation *c)  {
    if(!c)return;
    free(c->incoming);
    free(c->outgoing);
    free(c->occupancy);
    free(c->omega);
    free(c->population);
    free(c->s0);
    free(c->q);
    free(c->s1);
    free(c->counts);
    free(c->flux);
    free(c->residence);
    free(c->balance);
    free(c);
}
NmzCorrelation *nmz_clone(const NmzCorrelation *c)  {
    NmzCorrelation *d=nmz_create(c->kmax,c->lags,c->blocks,c->dt);
    if(!d)return NULL;
    d->temperature=c->temperature;
    d->radius=c->radius;
    d->escape_radius=c->escape_radius;
    memcpy(d->provenance,c->provenance,sizeof(c->provenance));
#define COPY(field,count) memcpy(d->field,c->field,(count)*sizeof(*c->field))
    COPY(incoming,c->blocks*c->channels);
    COPY(outgoing,c->blocks*c->channels);
    COPY(occupancy,c->blocks);
    COPY(omega,c->channels);
    COPY(population,c->channels);
    COPY(s0,c->channels);
    COPY(q,c->blocks*c->lags*cells(c));
    COPY(s1,c->blocks*cells(c));
    COPY(counts,c->blocks*6);
    COPY(flux,c->blocks);
    COPY(residence,c->blocks);
    COPY(balance,c->blocks*c->channels);
#undef COPY
    return d;
}
void nmz_history_free(NmzHistory *h) {
    free(h->samples);
    memset(h,0,sizeof(*h));
}
int nmz_history_add(NmzHistory *h,double t,const double d[3],const double L[3],double inertia,int req) {
    double j=hypot(hypot(L[0],L[1]),L[2]);
    if(!isfinite(t)||!isfinite(j)||!isfinite(inertia)||inertia<=0 ||(h->count&&t<=h->samples[h->count-1].t))return 0;
    for(int a=0;a<3;++a)if(!isfinite(d[a]))return 0;
    if(h->count==h->capacity) {
        size_t cap=h->capacity?h->capacity*2:256;
        void *p=realloc(h->samples,cap*sizeof(*h->samples));
        if(!p)return 0;
        h->samples=p;
        h->capacity=cap;
    }
    NmzSample *s=&h->samples[h->count++];
    s->t=t;
    s->angular_momentum=j;
    s->inertia=inertia;
    s->requantized=req;
    for(int a=0;a<3;++a) {
        int b=(a+1)%3,c=(a+2)%3;
        s->d[a]=j>1e-12?0.5*(d[a]+I*(L[b]*d[c]-L[c]*d[b])/j):d[a];
    }
    return 1;
}
/* Interpolation in a local rotating frame is exact for free rotation and
 * converges to the stored interacting history as the sample spacing decreases. */
static NmzSample at(const NmzHistory *h,double t) {
    const NmzSample *a=h->samples,*b=a+h->count-1;
    NmzSample s;
    if(t<=a->t||t>=b->t) {
        s=t<=a->t?*a:*b;
        double w=s.angular_momentum/s.inertia;
        for(int x=0;x<3;++x)s.d[x]*=cexp(-I*w*(t-s.t));
        s.t=t;
        return s;
    }
    size_t lo=0,hi=h->count-1;
    while(hi-lo>1) {
        size_t mid=(lo+hi)/2;
        if(h->samples[mid].t>t)hi=mid;
        else lo=mid;
    }
    a=&h->samples[lo];
    b=&h->samples[hi];
    double u=(t-a->t)/(b->t-a->t),w=0.5*(a->angular_momentum/a->inertia+b->angular_momentum/b->inertia);
    s=*a;
    s.t=t;
    s.angular_momentum=(1-u)*a->angular_momentum+u*b->angular_momentum;
    s.inertia=(1-u)*a->inertia+u*b->inertia;
    for(int x=0;x<3;++x)s.d[x]=cexp(-I*w*(t-a->t))*((1-u)*a->d[x]+u*cexp(I*w*(b->t-a->t))*b->d[x]);
    return s;
}
typedef struct  {
    size_t index;
    NmzComplex d[3];
}
Part;
static size_t parts(const NmzCorrelation *c,const NmzSample *s,int triangular,Part p[4]) {
    double j=s->angular_momentum;
    if(j<1e-12) {
        p[0].index=0;
        memcpy(p[0].d,s->d,sizeof(s->d));
        return 1;
    }
    size_t k=(size_t)floor(j+(triangular?0:0.5)),n=0;
    for(int b=0;b<(triangular?2:1);++b) {
        size_t bin=k+b;
        double w=triangular?(b?j-k:1-(j-k)):1;
        /* Unsapped bin zero is a static projection of the real dipole. */
        if(!w||bin>c->kmax)continue;
        if(bin==0) {
            p[n].index=0;
            for(int a=0;a<3;++a)p[n].d[a]=w*2*creal(s->d[a]);
            ++n;
            continue;
        }
        for(int sign=0;sign<2;++sign) {
            p[n].index=bin+sign*c->kmax;
            for(int a=0;a<3;++a)p[n].d[a]=w*(sign?conj(s->d[a]):s->d[a]);
            ++n;
        }
    }
    return n;
}
static NmzComplex dot(const Part *a,const Part *b) {
    NmzComplex v=0;
    for(int x=0;x<3;++x)v+=a->d[x]*conj(b->d[x]);
    return v;
}
static void product(NmzCorrelation *c,NmzComplex *out,const NmzSample *s,const NmzSample *u,double lag,double weight,int triangular) {
    Part a[4],b[4];
    size_t na=parts(c,s,triangular,a),nb=parts(c,u,triangular,b),n=c->channels;
    for(size_t i=0;i<nb;++i)for(size_t j=0;j<na;++j)out[b[i].index*n+a[j].index]+=weight*cexp(I*c->omega[b[i].index]*lag)*dot(&b[i],&a[j]);
    for(size_t i=0;i<na;++i)for(size_t j=0;j<na;++j)out[a[i].index*n+a[j].index]-=weight*dot(&a[i],&a[j]);
}
static NmzComplex exp_integral(double w,double a,double b) {
    double x=w*(b-a)/2;
    return (b-a)*(fabs(x)<1e-10?1:sin(x)/x)*cexp(I*w*(a+b)/2);
}
int nmz_accumulate(NmzCorrelation *c,size_t block,const NmzHistory *h,double flux,int triangular) {
    if(block>=c->blocks||h->count<2||h->samples[0].t!=0||!isfinite(flux)||flux<0)return 0;
    size_t n=c->channels,nn=cells(c);
    double T=h->samples[h->count-1].t;
    NmzSample first=h->samples[0],last=h->samples[h->count-1];
    /* Asymptotes must actually be snapped and match the advertised carrier. */
    for(int e=0;e<2;++e) {
        NmzSample *s=e?&last:&first;
        size_t k=(size_t)llround(s->angular_momentum);
        if(k>c->kmax||fabs(s->angular_momentum-k)>1e-6||(k&&fabs(s->angular_momentum/s->inertia-c->omega[k])>1e-8*fabs(c->omega[k])))return 0;
    }
    for(size_t k=0;k<h->count;++k)if(h->samples[k].angular_momentum>c->kmax+0.5)c->counts[6*block+4]++;
    if(llround(first.angular_momentum)!=llround(last.angular_momentum))c->counts[6*block+5]++;
    for(size_t l=1;l<c->lags;++l) {
        double t=l*c->dt;
        NmzComplex *out=c->q+(block*c->lags+l)*nn;
        /* Origin intervals with at least one endpoint in the encounter. A
                 * merged grid splits at every stored knot and every shifted knot. */
        double s=-t;
        size_t a=0,b=0;
        while(s<T) {
            if(t>T && s>=T-t && s<0) {
                s=0;
                continue;
            }
            /* exact free/free bridge below */
            while(a<h->count&&h->samples[a].t<=s+1e-9)++a;
            while(b<h->count&&h->samples[b].t-t<=s+1e-9)++b;
            double end=T;
            if(a<h->count)end=fmin(end,h->samples[a].t);
            if(b<h->count)end=fmin(end,h->samples[b].t-t);
            if(t>T&&s<T-t)end=fmin(end,T-t);
            if(end<=s) return 0;
            /* two-point Gauss rule avoids bin-boundary endpoint ambiguity */
            double mid=(s+end)/2,half=(end-s)/2;
            for(int sign=-1;sign<=1;sign+=2) {
                double x=mid+sign*half/sqrt(3.0);
                NmzSample v=at(h,x),u=at(h,x+t);
                product(c,out,&v,&u,t,flux*half,triangular);
            }
            s=end;
        }
        if(t>T) {
            Part a[4],b[4];
            size_t na=parts(c,&first,triangular,a),nb=parts(c,&last,triangular,b);
            for(size_t i=0;i<nb;++i)for(size_t j=0;j<na;++j) {
                double wi=c->omega[b[i].index],wj=c->omega[a[j].index];
                out[b[i].index*n+a[j].index]+=flux*cexp(I*wi*T)*dot(&b[i],&a[j])*exp_integral(wj-wi,T-t,0);
            }
            for(size_t i=0;i<na;++i)for(size_t j=0;j<na;++j)out[a[i].index*n+a[j].index]-=flux*dot(&a[i],&a[j])*exp_integral(c->omega[a[j].index]-c->omega[a[i].index],T-t,0);
        }
    }
    /* Finite encounter static excess and outgoing-minus-incoming flux. These
         * are stationarity diagnostics; no equilibrium/bound-sector claim. */
    Part incoming[4],outgoing[4];
    size_t ni=parts(c,&first,triangular,incoming),no=parts(c,&last,triangular,outgoing);
    for(size_t i=0;i<ni;++i)c->balance[block*n+incoming[i].index]-=flux*creal(dot(incoming+i,incoming+i));
    for(size_t i=0;i<no;++i)c->balance[block*n+outgoing[i].index]+=flux*creal(dot(outgoing+i,outgoing+i));
    for(size_t k=0;k+1<h->count;++k) {
        double x=(h->samples[k].t+h->samples[k+1].t)/2,w=flux*(h->samples[k+1].t-h->samples[k].t);
        NmzSample v=at(h,x);
        Part p[4];
        size_t np=parts(c,&v,triangular,p);
        for(size_t i=0;i<np;++i)for(size_t j=0;j<np;++j)c->s1[block*nn+p[i].index*n+p[j].index]+=w*dot(p+i,p+j);
        for(size_t i=0;i<ni;++i)for(size_t j=0;j<ni;++j)c->s1[block*nn+incoming[i].index*n+incoming[j].index]-=w*dot(incoming+i,incoming+j)*cexp(I*(c->omega[incoming[j].index]-c->omega[incoming[i].index])*x);
    }
    for(size_t i=0;i<ni;++i)c->incoming[block*n+incoming[i].index]++;
    for(size_t i=0;i<no;++i)c->outgoing[block*n+outgoing[i].index]++;
    c->occupancy[block]+=flux*T;
    c->counts[block*6+1]++;
    c->flux[block]+=flux;
    c->residence[block]+=T;
    return 1;
}
/* Strict, versioned, whitespace-delimited text; all columns in atomic units. */
int nmz_write(FILE *f,const NmzCorrelation *c) {
    if(!f||!c)return 0;
    fprintf(f,"HAWAII_NMZ 1 au scattering connected_origin_raw\n%zu %zu %zu %.17g %.17g %.17g %.17g\n%s\n",c->kmax,c->lags,c->blocks,c->dt,c->temperature,c->radius,c->escape_radius,c->provenance);
    for(size_t i=0;i<c->channels;++i)fprintf(f,"%.17g %.17g %.17g\n",c->omega[i],c->population[i],c->s0[i]);
    for(size_t b=0;b<c->blocks;++b) {
        for(int k=0;k<6;++k)fprintf(f,"%llu ",(unsigned long long)c->counts[b*6+k]);
        fprintf(f,"%.17g %.17g %.17g\n",c->flux[b],c->residence[b],c->occupancy[b]);
    }
    for(size_t i=0;i<c->blocks*c->channels;++i)fprintf(f,"%.17g %llu %llu\n",c->balance[i],(unsigned long long)c->incoming[i],(unsigned long long)c->outgoing[i]);
    for(size_t i=0;i<c->blocks*cells(c);++i)fprintf(f,"%.17g %.17g\n",creal(c->s1[i]),cimag(c->s1[i]));
    for(size_t i=0;i<c->blocks*c->lags*cells(c);++i)fprintf(f,"%.17g %.17g\n",creal(c->q[i]),cimag(c->q[i]));
    return !ferror(f);
}
NmzCorrelation *nmz_read(FILE *f) {
    char header[128];
    size_t k,l,b;
    double dt,temp,r,escape;
    NmzCorrelation *c=NULL;
    if(!f||!fgets(header,sizeof(header),f)||strcmp(header,"HAWAII_NMZ 1 au scattering connected_origin_raw\n"))return NULL;
    if(fscanf(f,"%zu %zu %zu %lf %lf %lf %lf\n",&k,&l,&b,&dt,&temp,&r,&escape)!=7)return NULL;
    c=nmz_create(k,l,b,dt);
    if(!c)return NULL;
    c->temperature=temp;
    c->radius=r;
    c->escape_radius=escape;
    if(!isfinite(temp)||temp<=0||!isfinite(r)||r<=0||!isfinite(escape)||escape<r)goto fail;
    if(!fgets(c->provenance,sizeof(c->provenance),f)||!strchr(c->provenance,'\n'))goto fail;
    c->provenance[strcspn(c->provenance,"\n")]=0;
    for(size_t i=0;i<c->channels;++i) {
        if(fscanf(f,"%lf %lf %lf",c->omega+i,c->population+i,c->s0+i)!=3||!isfinite(c->omega[i])||!isfinite(c->population[i])||c->population[i]<0||!isfinite(c->s0[i])||c->s0[i]<0)goto fail;
    }
    for(size_t j=0;j<b;++j) {
        for(int i=0;i<6;++i) {
            unsigned long long v;
            if(fscanf(f,"%llu",&v)!=1)goto fail;
            c->counts[j*6+i]=v;
        }
        if(fscanf(f,"%lf %lf %lf",c->flux+j,c->residence+j,c->occupancy+j)!=3||!isfinite(c->occupancy[j])||c->occupancy[j]<0||!isfinite(c->flux[j])||!isfinite(c->residence[j])||c->flux[j]<0||c->residence[j]<0)goto fail;
        if(c->counts[j*6]!=c->counts[j*6+1]+c->counts[j*6+2]+c->counts[j*6+3])goto fail;
    }
    for(size_t i=0;i<b*c->channels;++i) {
        unsigned long long in,out;
        if(fscanf(f,"%lf %llu %llu",c->balance+i,&in,&out)!=3||!isfinite(c->balance[i]))goto fail;
        c->incoming[i]=in;
        c->outgoing[i]=out;
    }
    for(int field=0;field<2;++field) {
        NmzComplex *p=field?c->q:c->s1;
        size_t len=b*cells(c)*(field?l:1);
        for(size_t i=0;i<len;++i) {
            double re,im;
            if(fscanf(f,"%lf %lf",&re,&im)!=2||!isfinite(re)||!isfinite(im))goto fail;
            p[i]=re+I*im;
        }
    }
    for(size_t j=0;j<b;++j)for(size_t i=0;i<cells(c);++i)if(cabs(c->q[j*l*cells(c)+i])!=0)goto fail;
    {
        char extra;
        if(fscanf(f," %c",&extra)==1)goto fail;
    }
    return c;
    fail:nmz_free(c);
    return NULL;
}
