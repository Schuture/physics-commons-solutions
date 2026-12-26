#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include "njl_core.c"

/* Fast, warm-started 3D NJL branch table builder.
   Grid: nT=13 (0..100 MeV), nmuq=19 (240..492 MeV, step 14), nmuQ=15 (-45..+235 MeV, step 20).
   Stores branches (0=NQM, 1=2SC, 2=CFL), each 14 doubles: [Om-Om_vac, s, nq, nQ, M0..2, D0..2, mu3, mu8, res, ok].
*/
int main(int argc, char **argv) {
    if (argc < 5) {
        fprintf(stderr, "Usage: %s <HK|RKH> <sharp|rg_min> <H_over_G> <out.bin> [lam=10] [nf=10 nm=14 nc=14] [coarse=0|1]\n", argv[0]);
        return 1;
    }
    const char *model = argv[1];
    const char *sc_str = argv[2];
    double HG = atof(argv[3]);
    const char *out_path = argv[4];
    double lam = (argc >= 6) ? atof(argv[5]) : 10.0;
    int nf = (argc >= 7) ? atoi(argv[6]) : 10;
    int nm = (argc >= 8) ? atoi(argv[7]) : 14;
    int nc = (argc >= 9) ? atoi(argv[8]) : 14;
    int grid_mode = (argc >= 10) ? atoi(argv[9]) : 0; /* 0=standard 13x19x15, 1=fine 21x27x21 */

    double Lp, mud, ms, GL2, KL5;
    if (strcmp(model, "HK") == 0) { Lp = 631.4; mud = 5.5; ms = 135.7; GL2 = 1.835; KL5 = 9.29; }
    else { Lp = 602.3; mud = 5.5; ms = 140.7; GL2 = 1.835; KL5 = 12.36; }
    int scheme = (strcmp(sc_str, "sharp") == 0) ? 0 : 1;

    static const double T_std[13] = {0., 2., 5., 10., 20., 30., 40., 50., 60., 70., 80., 90., 100.};
    static const double T_fin[21] = {0., 2., 5., 10., 15., 20., 25., 30., 35., 40., 45., 50., 55., 60., 65., 70., 75., 80., 85., 90., 100.};
    const double *T_arr = (grid_mode == 1) ? T_fin : T_std;
    int nT = (grid_mode == 1) ? 21 : 13;
    int nmuq = (grid_mode == 1) ? 27 : 19;
    int nmuQ = (grid_mode == 1) ? 21 : 15;
    double muq_arr[32], muQ_arr[32];
    for (int i = 0; i < nmuq; i++) muq_arr[i] = 240.0 + ((grid_mode == 1) ? 10.0 : 14.0) * i;
    for (int j = 0; j < nmuQ; j++) muQ_arr[j] = -120.0 + ((grid_mode == 1) ? 14.0 : 20.0) * j; /* -120 .. +160 MeV */

    int nbranch = (HG > 0.0) ? 3 : 1;
    size_t total = (size_t)nT * nmuq * nmuQ * nbranch * 14;
    double *data = (double *)calloc(total, sizeof(double));
    if (!data) return 1;

    double vac_init[3] = {340.0, 340.0, 530.0}, vac_out[14];
    njl_solve(0, 1, Lp, mud, ms, GL2, KL5, 0.0, lam, scheme, 0.0, 0.0, 0.0, 32, 36, 36, 1e-11, 60, vac_init, vac_out);
    double Om_vac = vac_out[0];
    fprintf(stderr, "Model=%s %s H/G=%.3f lam=%.1f grid=%dx%dx%d q=(%d,%d,%d) Om_vac=%.8e\n",
            model, sc_str, HG, lam, nT, nmuq, nmuQ, nf, nm, nc, Om_vac);

    clock_t t0 = clock();
    double dg = (HG < 1.2) ? 100.0 : 190.0;

    /* Build muQ solve order starting nearest to 0 outward (best warm-start for CFL/2SC!) */
    int q_order[32];
    int i0 = 0;
    for (int j = 0; j < nmuQ; j++) if (fabs(muQ_arr[j]) < fabs(muQ_arr[i0])) i0 = j;
    int qo_len = 0;
    q_order[qo_len++] = i0;
    for (int off = 1; off < nmuQ; off++) {
        if (i0 + off < nmuQ) q_order[qo_len++] = i0 + off;
        if (i0 - off >= 0)   q_order[qo_len++] = i0 - off;
    }

    for (int iT = 0; iT < nT; iT++) {
        double T = T_arr[iT];
        double prev_nqm[32][3], prev_2sc[32][6], prev_cfl[32][8];
        int has_prev[32][3];
        memset(has_prev, 0, sizeof(has_prev));

        for (int iq = nmuq - 1; iq >= 0; iq--) {
            double muq = muq_arr[iq];
            for (int oj = 0; oj < nmuQ; oj++) {
                int iQ = q_order[oj];
                int iQ_nb = (oj == 0) ? -1 : ((iQ > i0) ? (iQ - 1) : (iQ + 1));
                double muQ = muQ_arr[iQ];
                /* NQM */
                {
                    double x0[3] = {25.0, 25.0, 300.0};
                    if (has_prev[iQ][0]) memcpy(x0, prev_nqm[iQ], sizeof(x0));
                    else if (iQ_nb >= 0 && has_prev[iQ_nb][0]) memcpy(x0, prev_nqm[iQ_nb], sizeof(x0));
                    double *dst = &data[((((size_t)iT * nmuq + iq) * nmuQ + iQ) * nbranch + 0) * 14];
                    int ok = njl_solve(0, 1, Lp, mud, ms, GL2, KL5, HG, lam, scheme, muq, muQ, T,
                                       nf, nm, nc, 1e-8, 30, x0, dst);
                    if (!ok || dst[12] > 1e-4) {
                        double x1[3] = {300.0, 300.0, 500.0}, tmp[14];
                        int ok1 = njl_solve(0, 1, Lp, mud, ms, GL2, KL5, HG, lam, scheme, muq, muQ, T,
                                            nf, nm, nc, 1e-8, 35, x1, tmp);
                        if (ok1 || tmp[12] < dst[12]) memcpy(dst, tmp, 14*sizeof(double));
                    }
                    if (dst[13] > 0.5 && dst[12] < 1e-4) {
                        prev_nqm[iQ][0]=dst[4]; prev_nqm[iQ][1]=dst[5]; prev_nqm[iQ][2]=dst[6];
                        has_prev[iQ][0]=1;
                    }
                    dst[0] -= Om_vac;
                }
                if (nbranch < 3) continue;

                /* 2SC (dim=5: M0,M1,M2,D3,mu8; mu3=0 exact by SU(2)_rg!) */
                {
                    double x0[5] = {25.0, 25.0, 350.0, dg, -20.0};
                    if (has_prev[iQ][1]) memcpy(x0, prev_2sc[iQ], sizeof(x0));
                    else if (iQ_nb >= 0 && has_prev[iQ_nb][1]) memcpy(x0, prev_2sc[iQ_nb], sizeof(x0));
                    double *dst = &data[((((size_t)iT * nmuq + iq) * nmuQ + iQ) * nbranch + 1) * 14];
                    njl_solve(1, 1, Lp, mud, ms, GL2, KL5, HG, lam, scheme, muq, muQ, T,
                              nf, nm, nc, 1e-7, 20, x0, dst);
                    if (dst[13] > 0.5 && dst[12] < 1e-3 && dst[9] > 5.0) {
                        prev_2sc[iQ][0]=dst[4]; prev_2sc[iQ][1]=dst[5]; prev_2sc[iQ][2]=dst[6];
                        prev_2sc[iQ][3]=dst[9]; prev_2sc[iQ][4]=dst[11];
                        has_prev[iQ][1]=1;
                    }
                    dst[0] -= Om_vac;
                }

                /* CFL: exact T=0 lock shortcut for |muQ| <= 105 MeV! */
                if (muQ <= 140.0 && muQ >= -120.0) {
                    double *dst = &data[((((size_t)iT * nmuq + iq) * nmuQ + iQ) * nbranch + 2) * 14];
                    if (T <= 1e-8 && iQ_nb >= 0 && fabs(muQ) <= 105.0) {
                        double *prv = &data[((((size_t)iT * nmuq + iq) * nmuQ + iQ_nb) * nbranch + 2) * 14];
                        if (prv[13] > 0.5 && fabs(prv[3]) < 1.0 && prv[7] > 50.0) {
                            memcpy(dst, prv, 14*sizeof(double));
                            continue;
                        }
                    }
                    double x0[8] = {25.0, 25.0, 240.0, dg*0.85, dg*0.85, dg*1.0, 0.0, -15.0};
                    if (has_prev[iQ][2]) memcpy(x0, prev_cfl[iQ], sizeof(x0));
                    else if (iQ_nb >= 0 && has_prev[iQ_nb][2]) memcpy(x0, prev_cfl[iQ_nb], sizeof(x0));
                    njl_solve(2, 1, Lp, mud, ms, GL2, KL5, HG, lam, scheme, muq, muQ, T,
                              nf, nm, nc, 1e-6, 12, x0, dst);
                    if (dst[13] > 0.5 && dst[12] < 1e-3 && dst[7] > 5.0 && dst[8] > 5.0 && dst[9] > 5.0) {
                        prev_cfl[iQ][0]=dst[4]; prev_cfl[iQ][1]=dst[5]; prev_cfl[iQ][2]=dst[6];
                        prev_cfl[iQ][3]=dst[7]; prev_cfl[iQ][4]=dst[8]; prev_cfl[iQ][5]=dst[9];
                        prev_cfl[iQ][6]=dst[10]; prev_cfl[iQ][7]=dst[11];
                        has_prev[iQ][2]=1;
                    }
                    dst[0] -= Om_vac;
                }
            }
        }
        fprintf(stderr, "  iT=%2d/%d (T=%5.1f) elapsed=%.1fs\n", iT+1, nT, T, (double)(clock()-t0)/CLOCKS_PER_SEC);
    }
    FILE *fp = fopen(out_path, "wb");
    int hdr[4] = {nT, nmuq, nmuQ, nbranch};
    fwrite(hdr, sizeof(int), 4, fp);
    fwrite(&Om_vac, sizeof(double), 1, fp);
    fwrite(T_arr, sizeof(double), nT, fp);
    fwrite(muq_arr, sizeof(double), nmuq, fp);
    fwrite(muQ_arr, sizeof(double), nmuQ, fp);
    fwrite(data, sizeof(double), total, fp);
    fclose(fp);
    free(data);
    fprintf(stderr, "Wrote %s in %.1fs\n", out_path, (double)(clock()-t0)/CLOCKS_PER_SEC);
    return 0;
}
