/* Exact C implementation of gollischlab recreateBinaryWhiteNoiseStimulus.cpp
 * Generates binary {-1, +1} white noise stimulus directly into a raw int8 file.
 * Usage: ./gen_wn <xstixels> <ystixels> <nframes> <seed> <out_path>
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>

#define IA 16807L
#define IM 2147483647L
#define AM (1.0 / IM)
#define IQ 127773L
#define IR 2836L
#define NTAB 32
#define NDIV (1 + (IM - 1) / NTAB)
#define EPS 1.2e-7
#define RNMX (1.0 - EPS)

static double ran1(long *idum) {
    int j;
    long k;
    static long iy = 0;
    static long iv[NTAB];
    double temp;
    if (*idum <= 0 || !iy) {
        if (-(*idum) < 1) *idum = 1;
        else *idum = -(*idum);
        for (j = NTAB + 7; j >= 0; j--) {
            k = (*idum) / IQ;
            *idum = IA * (*idum - k * IQ) - IR * k;
            if (*idum < 0) *idum += IM;
            if (j < NTAB) iv[j] = *idum;
        }
        iy = iv[0];
    }
    k = (*idum) / IQ;
    *idum = IA * (*idum - k * IQ) - IR * k;
    if (*idum < 0) *idum += IM;
    j = iy / NDIV;
    iy = iv[j];
    iv[j] = *idum;
    if ((temp = AM * iy) > RNMX) return RNMX;
    return temp;
}

int main(int argc, char **argv) {
    if (argc != 6) {
        fprintf(stderr, "Usage: %s nx ny nframes seed out_path\n", argv[0]);
        return 1;
    }
    int nx = atoi(argv[1]);
    int ny = atoi(argv[2]);
    int nf = atoi(argv[3]);
    long seed = atol(argv[4]);
    if (seed > 0) seed = -seed;
    FILE *fp = fopen(argv[5], "wb");
    if (!fp) { perror("fopen"); return 1; }
    size_t frame_sz = (size_t)nx * (size_t)ny;
    int8_t *buf = (int8_t *)malloc(frame_sz);
    if (!buf) { perror("malloc"); return 1; }
    for (int n = 0; n < nf; n++) {
        /* Matches MATLAB layout stimulus(y, x, n): x outer, y inner */
        for (int x = 0; x < nx; x++) {
            for (int y = 0; y < ny; y++) {
                buf[y * nx + x] = (ran1(&seed) < 0.5) ? -1 : 1;
            }
        }
        fwrite(buf, 1, frame_sz, fp);
    }
    free(buf);
    fclose(fp);
    return 0;
}
