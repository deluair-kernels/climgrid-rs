#define _POSIX_C_SOURCE 200809L
#include <float.h>
#include <math.h>
#include <pthread.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

enum { NX = 53, NY = 25, NT = 2920, SIZE = NX * NY * NT, DAYS = NT / 4 };
static double air[SIZE], low[SIZE / 4], high[SIZE / 4], result[NT * NY];
typedef struct {
    int first, last, metric;
} Task;

static double now(void) {
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return t.tv_sec + t.tv_nsec * 1e-9;
}

static inline double above(double lo, double hi, double k) {
    if (hi <= k) return 0.;
    double d = (lo + hi) * .5 - k;
    if (lo >= k) return d;
    double a = (hi - lo) * .5;
    double c = -d / a;
    double theta = acos(c < -1. ? -1. : c > 1. ? 1. : c);
    double t2 = theta * theta;
    double arc = theta < 1e-3
        ? a * theta * t2 * (1./3. + t2 * (t2/840. - 1./30.))
        : d * theta + sqrt((hi-k) * (k-lo));
    return arc / 3.14159265358979323846;
}

static inline double gdd(double x, double y) {
    if (y <= 10.) return 0.;
    if (x >= 30.) return 20.;
    if (y <= 30.) return above(x, y, 10.);
    if (x >= 10.) return 20. - above(-y, -x, -30.);
    return above(x, y, 10.) - above(x, y, 30.);
}

enum { ND = 5 };
static double weights[ND][NY];
static int first[ND], last[ND];

static void remap(const Task *task) {
    for (int t = task->first; t < task->last; t++) {
        for (int band = 0; band < ND; band++) {
            double area = 0., weighted = 0.;
            for (int j = first[band]; j < last[band]; j++) {
                const double *row = air + (t * NY + j) * NX;
                double sums[4] = {0};
                unsigned valid = 0;
                int i = 0;
                for (; i + 4 <= NX; i += 4) {
                    for (int k = 0; k < 4; k++) {
                        double v = row[i + k];
                        valid += isfinite(v);
                        sums[k] += isfinite(v) ? v : 0.;
                    }
                }
                double sum = (sums[0] + sums[1]) + (sums[2] + sums[3]);
                for (; i < NX; i++) {
                    if (isfinite(row[i])) {
                        sum += row[i];
                        valid++;
                    }
                }
                area += valid * weights[band][j];
                weighted += sum * weights[band][j];
            }
            result[t * ND + band] = area > 0. ? weighted / area : NAN;
        }
    }
}

// Each latitude band has a common positive area factor, which cancels.
static void *kernel(void *arg) {
    const Task *task = arg;
    if (task->metric == 2) {
        remap(task);
        return NULL;
    }
    for (int j = task->first * NY; j < task->last * NY; j++) {
        unsigned valid = 0;
        double sum = 0.;
        if (task->metric == 1) {
            for (int i = j * NX; i < (j + 1) * NX; i++) {
                double x = low[i], y = high[i];
                if ((x <= y) & (x > -INFINITY) & (y < INFINITY)) {
                    sum += gdd(x, y);
                    valid++;
                }
            }
        } else {
            unsigned hits = 0;
            for (int i = j * NX; i < (j + 1) * NX; i++) {
                double x = air[i];
                valid += fabs(x) <= DBL_MAX;
                hits += (x > 30.) & (x < INFINITY);
            }
            sum = hits;
        }
        result[j] = valid ? sum / valid : NAN;
    }
    return NULL;
}

int main(void) {
    FILE *f = fopen("input.bin", "rb");
    if (!f || fread(air, 8, SIZE, f) != SIZE ||
        fread(low, 8, SIZE/4, f) != SIZE/4 ||
        fread(high, 8, SIZE/4, f) != SIZE/4 || fclose(f)) return 1;
    f = fopen("weights.bin", "rb");
    if (!f || fread(weights, 8, ND * NY, f) != ND * NY || fclose(f)) return 1;
    for (int b = 0; b < ND; b++) {
        first[b] = NY;
        for (int j = 0; j < NY; j++) {
            if (weights[b][j] > 0.) {
                if (first[b] == NY) first[b] = j;
                last[b] = j + 1;
            }
        }
    }
    const char *names[] = {"exceed", "gdd", "remap"};
    for (int metric = 0; metric < 3; metric++) {
        const char *name = names[metric];
        const int frames = metric == 1 ? DAYS : NT;
        const size_t count = frames * (metric == 2 ? ND : NY);
        for (int n = 1; n <= 8; n *= 8) {
            Task tasks[8];
            pthread_t threads[8];
            int block = (frames + n - 1) / n;
            for (int i = 0; i < n; i++) {
                int end = (i + 1) * block;
                tasks[i] = (Task){i * block, end < frames ? end : frames, metric};
            }
            for (int run = 0; run < 11; run++) {
                double start = now();
                if (n == 1) {
                    kernel(tasks);
                } else {
                    for (int i = 1; i < n; i++)
                        if (pthread_create(&threads[i], NULL, kernel, &tasks[i])) return 1;
                    kernel(tasks);
                    for (int i = 1; i < n; i++)
                        if (pthread_join(threads[i], NULL)) return 1;
                }
                __asm__ volatile("" : : "r"(result) : "memory");
                double elapsed = now() - start;
                if (run >= 2) printf("%s %d %.12f\n", name, n, elapsed);
            }
            char path[64];
            snprintf(path, sizeof path, "clang-%s-%d.bin", name, n);
            f = fopen(path, "wb");
            if (!f || fwrite(result, 8, count, f) != count || fclose(f)) return 1;
        }
    }
    return 0;
}
