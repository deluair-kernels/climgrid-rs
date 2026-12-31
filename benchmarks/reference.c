#include <stdint.h>
#include <stdio.h>
#include <math.h>
#include <time.h>

enum { NX=53, NY=25, NT=2920, N=NX*NY };
typedef struct { size_t index; double area; } Entry;
static double air[NT*N], result[NT*NY];
static Entry entries[N];
static size_t offsets[NY+1];

static double now(void) {
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return t.tv_sec + t.tv_nsec * 1e-9;
}

static void kernel(const double *restrict x, const Entry *restrict w,
                   const size_t *restrict ptr, double *restrict out) {
    for (size_t t=0; t<NT; ++t) {
        for (size_t j=0; j<NY; ++j) {
            double total=0, area=0;
            for (size_t k=ptr[j]; k<ptr[j+1]; ++k) {
                double v=x[t*N+w[k].index];
                if (isfinite(v)) {
                    area += w[k].area;
                    total += w[k].area * (v>30.);
                }
            }
            out[t*NY+j]=area>0 ? total/area : NAN;
        }
    }
}

int main(int argc, char **argv) {
    if (argc != 3) return 1;
    FILE *f=fopen(argv[1],"rb");
    if (!f) return 1;
    for (size_t i=0; i<N; ++i) {
        entries[i].index=i;
        if (fread(&entries[i].area,8,1,f)!=1) return 1;
    }
    for (size_t j=0; j<=NY; ++j) offsets[j]=j*NX;
    if (fread(air,8,NT*N,f)!=NT*N) return 1;
    fclose(f);
    for (int run=0; run<11; ++run) {
        double start=now();
        kernel(air,entries,offsets,result);
        __asm__ volatile("" : : "r"(result) : "memory");
        double elapsed=now()-start;
        if (run>=2) printf("%.12f\n",elapsed);
    }
    f=fopen(argv[2],"wb");
    if (!f || fwrite(result,8,NT*NY,f)!=NT*NY) return 1;
    return fclose(f);
}
