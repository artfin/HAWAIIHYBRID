#include <math.h>
double pes_lab(double *q) { (void)q; return 0; }
void dpes_lab(double *q,double *gradient) {
    (void)q;
    for(int i=0;i<5;++i)gradient[i]=NAN;
}
