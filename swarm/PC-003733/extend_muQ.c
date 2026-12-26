#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include "njl_core.c"

/* Extend an existing quark_*.bin table with negative muQ values:
   [-360, -320, -280, -240, -200, -160, -140] MeV
   so 2SC reaches Y_Q <= 0 and the CFL <-> 2SC boundary at muQ ~ -160..-220 is completely resolved!
   Warm-starts from the muQ = -120 slice of the existing .bin file and merges sorted by muQ.
*/
int main(int argc, char **argv) {
    if (argc < 6) {
        fprintf(stderr, "Usage: %s <HK|RKH> <sharp|rg_min> <H_over_G> <in.bin> <out.bin> [lam=10] [nf=10 nm=14 nc=14]\n", argv[0]);
        return 1;
    }
    const char *model = argv[1];
    const char *sc_str = argv[2];
    double HG = atof(argv[3]);
    const char *in_path = argv[4];
    const char *out_path = argv[5];
    double lam = (argc >= 7) ? atof(argv[6]) : 10.0;
    int nf = (argc >= 8) ? atoi(argv[7]) : 10;
    int nm = (argc >= 9) ? atoi(argv[8]) : 14;
    int nc = (argc >= 10) ? atoi(argv[9]) : 14;

    double Lp, mud, ms, GL2, KL5;
    if (strcmp(model, "HK") == 0) { Lp = 631.4; mud = 5.5; ms = 135.7; GL2 = 1.835; KL5 = 9.29; }
    else { Lp = 602.3; mud = 5.5; ms = 140.7; GL2 = 1.835; KL5 = 12.36; }
    int scheme = (strcmp(sc_str, "sharp") == 0) ? 0 : 1;

    FILE *fin = fopen(in_path, "rb");
    if (!fin) { perror(in_path); return 1; }
    int hdr[4];
    if (fread(hdr, sizeof(int), 4, fin) != 4) return 1;
    int nT = hdr[0], nmuq = hdr[1], nmuQ_old = hdr[2], nbranch = hdr[3];
    double Om_vac;
    if (fread(&Om_vac, sizeof(double), 1, fin) != 1) return 1;
    double *T_arr = (double *)malloc(nT * sizeof(double));
    double *muq_arr = (double *)malloc(nmuq * sizeof(double));
    double *muQ_old = (double *)malloc(nmuQ_old * sizeof(double));
    size_t sz_old = (size_t)nT * nmuq * nmuQ_old * nbranch * 14;
    double *d_old = (double *)malloc(sz_old * sizeof(double));
    if (fread(T_arr, sizeof(double), nT, fin) != (size_t)nT) return 1;
    if (fread(muq_arr, sizeof(double), nmuq, fin) != (size_t)nmuq) return 1;
    if (fread(muQ_old, sizeof(double), nmuQ_old, fin) != (size_t)nmuQ_old) return 1;
    if (fread(d_old, sizeof(double), sz_old, fin) != sz_old) return 1;
    fclose(fin);

    /* Extra negative muQ values in descending order (warm-start outward from -120 -> -360) */
    static const double extra_desc[7] = {-140.0, -160.0, -200.0, -240.0, -280.0, -320.0, -360.0};
    int n_ext = 7;
    int nmuQ_new = n_ext + nmuQ_old;
    double *muQ_new = (double *)malloc(nmuQ_new * sizeof(double));
    for (int i = 0; i < n_ext; i++) muQ_new[i] = extra_desc[n_ext - 1 - i]; /* -360 .. -140 */
    for (int i = 0; i < nmuQ_old; i++) muQ_new[n_ext + i] = muQ_old[i];

    size_t sz_new = (size_t)nT * nmuq * nmuQ_new * nbranch * 14;
    double *d_new = (double *)calloc(sz_new, sizeof(double));
    /* Copy old slices into [n_ext .. nmuQ_new-1] */
    for (int iT = 0; iT < nT; iT++) {
        for (int iq = 0; iq < nmuq; iq++) {
            for (int iQ = 0; iQ < nmuQ_old; iQ++) {
                double *src = &d_old[((((size_t)iT * nmuq + iq) * nmuQ_old + iQ) * nbranch) * 14];
                double *dst = &d_new[((((size_t)iT * nmuq + iq) * nmuQ_new + (n_ext + iQ)) * nbranch) * 14];
                memcpy(dst, src, (size_t)nbranch * 14 * sizeof(double));
            }
        }
    }

    clock_t t0 = clock();
    double dg = (HG < 1.2) ? 100.0 : 190.0;
    fprintf(stderr, "Extending %s -> %s: %dx%dx%d -> %dx%dx%d (nbranch=%d, scheme=%s, lam=%.1f)\n",
            in_path, out_path, nT, nmuq, nmuQ_old, nT, nmuq, nmuQ_new, nbranch, sc_str, lam);

    for (int iT = 0; iT < nT; iT++) {
        double T = T_arr[iT];
        /* For each iq from high->low, sweep extra_desc from -140 down to -360 */
        for (int iq = nmuq - 1; iq >= 0; iq--) {
            double muq = muq_arr[iq];
            double x_nqm[3] = {25.0, 25.0, 300.0};
            double x_2sc[5] = {25.0, 25.0, 350.0, dg, -20.0};
            double x_cfl[8] = {25.0, 25.0, 240.0, dg*0.85, dg*0.85, dg*1.0, 0.0, -15.0};
            /* Seed from existing muQ_old[0] = -120 slice at same (iT, iq) */
            double *s0 = &d_new[((((size_t)iT * nmuq + iq) * nmuQ_new + n_ext) * nbranch + 0) * 14];
            if (s0[13] > 0.5 && s0[12] < 1e-3) { x_nqm[0]=s0[4]; x_nqm[1]=s0[5]; x_nqm[2]=s0[6]; }
            int has_2sc = 0, has_cfl = 0;
            if (nbranch >= 3) {
                double *s1 = &d_new[((((size_t)iT * nmuq + iq) * nmuQ_new + n_ext) * nbranch + 1) * 14];
                if (s1[13] > 0.5 && s1[12] < 1e-2 && s1[9] > 5.0) {
                    x_2sc[0]=s1[4]; x_2sc[1]=s1[5]; x_2sc[2]=s1[6]; x_2sc[3]=s1[9]; x_2sc[4]=s1[11]; has_2sc = 1;
                }
                double *s2 = &d_new[((((size_t)iT * nmuq + iq) * nmuQ_new + n_ext) * nbranch + 2) * 14];
                if (s2[13] > 0.5 && s2[12] < 1e-2 && s2[7] > 5.0 && s2[8] > 5.0 && s2[9] > 5.0) {
                    x_cfl[0]=s2[4]; x_cfl[1]=s2[5]; x_cfl[2]=s2[6];
                    x_cfl[3]=s2[7]; x_cfl[4]=s2[8]; x_cfl[5]=s2[9];
                    x_cfl[6]=s2[10]; x_cfl[7]=s2[11]; has_cfl = 1;
                }
            }
            for (int ie = 0; ie < n_ext; ie++) {
                double muQ = extra_desc[ie];
                int iQ = n_ext - 1 - ie;
                /* NQM */
                {
                    double *dst = &d_new[((((size_t)iT * nmuq + iq) * nmuQ_new + iQ) * nbranch + 0) * 14];
                    int ok = njl_solve(0, 1, Lp, mud, ms, GL2, KL5, HG, lam, scheme, muq, muQ, T,
                                       nf, nm, nc, 1e-8, 30, x_nqm, dst);
                    if (!ok || dst[12] > 1e-4) {
                        double x1[3] = {300.0, 300.0, 500.0}, tmp[14];
                        int ok1 = njl_solve(0, 1, Lp, mud, ms, GL2, KL5, HG, lam, scheme, muq, muQ, T,
                                            nf, nm, nc, 1e-8, 35, x1, tmp);
                        if (ok1 || tmp[12] < dst[12]) memcpy(dst, tmp, 14*sizeof(double));
                    }
                    if (dst[13] > 0.5 && dst[12] < 1e-4) { x_nqm[0]=dst[4]; x_nqm[1]=dst[5]; x_nqm[2]=dst[6]; }
                    dst[0] -= Om_vac;
                }
                if (nbranch < 3) continue;

                /* 2SC (skip hopeless low-muq points where 2SC vanished at -120 and muq < 280) */
                {
                    double *dst = &d_new[((((size_t)iT * nmuq + iq) * nmuQ_new + iQ) * nbranch + 1) * 14];
                    if (has_2sc || muq >= 275.0) {
                        njl_solve(1, 1, Lp, mud, ms, GL2, KL5, HG, lam, scheme, muq, muQ, T,
                                  nf, nm, nc, 1e-7, 20, x_2sc, dst);
                        if ((!(dst[13] > 0.5) || dst[12] > 1e-3) && muq >= 295.0) {
                            /* retry with alternate initial gap/mass */
                            double x1[5] = {15.0, 15.0, 420.0, dg*0.8, -20.0}, tmp[14];
                            njl_solve(1, 1, Lp, mud, ms, GL2, KL5, HG, lam, scheme, muq, muQ, T,
                                      nf, nm, nc, 1e-7, 25, x1, tmp);
                            if (tmp[12] < dst[12]) memcpy(dst, tmp, 14*sizeof(double));
                        }
                        if (dst[13] > 0.5 && dst[12] < 1e-3 && dst[9] > 5.0) {
                            x_2sc[0]=dst[4]; x_2sc[1]=dst[5]; x_2sc[2]=dst[6]; x_2sc[3]=dst[9]; x_2sc[4]=dst[11];
                            has_2sc = 1;
                        } else {
                            has_2sc = 0;
                        }
                        dst[0] -= Om_vac;
                    } else {
                        dst[0] = 1e30; dst[12] = 999.0; dst[13] = 0.0;
                    }
                }

                /* CFL: solve when muQ >= -245 and CFL was active (or muq >= 320), else mark inactive */
                {
                    double *dst = &d_new[((((size_t)iT * nmuq + iq) * nmuQ_new + iQ) * nbranch + 2) * 14];
                    if (muQ >= -245.0 && (has_cfl || muq >= 335.0) && T <= 92.0) {
                        njl_solve(2, 1, Lp, mud, ms, GL2, KL5, HG, lam, scheme, muq, muQ, T,
                                  nf, nm, nc, 1e-6, 12, x_cfl, dst);
                        if (dst[13] > 0.5 && dst[12] < 1e-3 && dst[7] > 5.0 && dst[8] > 5.0 && dst[9] > 5.0) {
                            x_cfl[0]=dst[4]; x_cfl[1]=dst[5]; x_cfl[2]=dst[6];
                            x_cfl[3]=dst[7]; x_cfl[4]=dst[8]; x_cfl[5]=dst[9];
                            x_cfl[6]=dst[10]; x_cfl[7]=dst[11];
                            has_cfl = 1;
                        } else {
                            has_cfl = 0;
                        }
                        dst[0] -= Om_vac;
                    } else {
                        dst[0] = 1e30; dst[12] = 999.0; dst[13] = 0.0;
                    }
                }
            }
        }
        fprintf(stderr, "  iT=%2d/%d (T=%5.1f) elapsed=%.1fs\n", iT+1, nT, T, (double)(clock()-t0)/CLOCKS_PER_SEC);
    }

    FILE *fout = fopen(out_path, "wb");
    int nhdr[4] = {nT, nmuq, nmuQ_new, nbranch};
    fwrite(nhdr, sizeof(int), 4, fout);
    fwrite(&Om_vac, sizeof(double), 1, fout);
    fwrite(T_arr, sizeof(double), nT, fout);
    fwrite(muq_arr, sizeof(double), nmuq, fout);
    fwrite(muQ_new, sizeof(double), nmuQ_new, fout);
    fwrite(d_new, sizeof(double), sz_new, fout);
    fclose(fout);
    fprintf(stderr, "Wrote %s in %.1fs\n", out_path, (double)(clock()-t0)/CLOCKS_PER_SEC);
    free(T_arr); free(muq_arr); free(muQ_old); free(muQ_new); free(d_old); free(d_new);
    return 0;
}
