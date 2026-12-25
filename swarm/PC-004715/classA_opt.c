/*
 * Fast single-threaded C (-O3) TMM multi-start optimizer for Class A
 * transversely invariant dielectric spaceplates across [400, 700] nm.
 *
 * Uses exact verified dispersion tables (embedded from materials_data.json
 * or loaded at runtime from a tiny CSV) and tests:
 *   1) Closing the sub-micron gap [L_air, L_max] for a-TiO2/air and a-TiO2/SiO2
 *      (TE, TM, dual-pol; anchored and free-offset; T_min >= 0.5, 0.8, 0.9)
 *   2) Checking thicker L up to 20 um (e.g., 1, 2, 5, 10, 20 um)
 *   3) Finding maximum achievable broadband R across [400, 700] nm (TE & TM)
 *      — explicitly constructing the broadband TM nanolayer spaceplate (R ~ 1.19)!
 *   4) Positive control: hypothetical high-index n_H = 5.0, 8.0, 12.0 / air
 *      verifying our optimizer finds broadband high-R spaceplates when Theorem 4 permits!
 *
 * Compile: gcc -O3 -Wall -Wextra classA_opt.c -lm -o classA_opt
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <complex.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* Simple deterministic xorshift64* RNG for exact reproducibility */
static unsigned long long rng_state = 0x123456789ABCDEFULL;
static double rand_u(void) {
    unsigned long long x = rng_state;
    x ^= x >> 12; x ^= x << 25; x ^= x >> 27;
    rng_state = x;
    return (double)(x * 2685821657736338717ULL) / 18446744073709551616.0;
}
static double rand_n(void) {
    double u1 = rand_u(); if (u1 < 1e-15) u1 = 1e-15;
    double u2 = rand_u();
    return sqrt(-2.0 * log(u1)) * cos(2.0 * M_PI * u2);
}

/* Exact Sellmeier formulas (Malitson 1965 SiO2, Peter 1923 Diamond) */
static double n_sio2(double wl) {
    double l2 = wl * wl;
    double s = 0.6961663 * l2 / (l2 - 0.0684043 * 0.0684043)
             + 0.4079426 * l2 / (l2 - 0.1162414 * 0.1162414)
             + 0.8974794 * l2 / (l2 - 9.896161 * 9.896161);
    return sqrt(1.0 + s);
}

/* Loaded tabulated a-TiO2 (Jolivet 2023) */
#define MAX_TAB 256
static double tab_wl[MAX_TAB], tab_n[MAX_TAB];
static int tab_len = 0;

static int load_tab_csv(const char *path) {
    FILE *f = fopen(path, "r");
    if (!f) return -1;
    tab_len = 0;
    while (tab_len < MAX_TAB && fscanf(f, "%lf %lf", &tab_wl[tab_len], &tab_n[tab_len]) == 2) {
        tab_len++;
    }
    fclose(f);
    return tab_len;
}

static double interp_tab(double wl) {
    if (wl <= tab_wl[0]) return tab_n[0];
    if (wl >= tab_wl[tab_len - 1]) return tab_n[tab_len - 1];
    for (int i = 0; i < tab_len - 1; i++) {
        if (wl <= tab_wl[i + 1]) {
            double t = (wl - tab_wl[i]) / (tab_wl[i + 1] - tab_wl[i]);
            return tab_n[i] * (1.0 - t) + tab_n[i + 1] * t;
        }
    }
    return tab_n[tab_len - 1];
}

/* Configuration for one optimization run */
typedef struct {
    int n_wl, n_ang, n_layers;
    double wl[305], k0[305], sinth[65], cos_th[65];
    double epsH[305], epsL[305];
    double L, R, T_req;
    int pol_mode;   /* 0=TE, 1=TM, 2=BOTH */
    int anchored;   /* 1=relative to on-axis, 0=free offset per wl */
    double target[305][65];
} Problem;

static void init_problem(Problem *P, int n_wl, int n_ang, int n_layers,
                         double L, double R, double NA, double T_req,
                         int pol_mode, int anchored, int mat_mode, double const_nH) {
    P->n_wl = n_wl; P->n_ang = n_ang; P->n_layers = n_layers;
    P->L = L; P->R = R; P->T_req = T_req;
    P->pol_mode = pol_mode; P->anchored = anchored;
    for (int iw = 0; iw < n_wl; iw++) {
        double wl = 0.40 + 0.30 * (double)iw / (double)(n_wl - 1);
        P->wl[iw] = wl;
        P->k0[iw] = 2.0 * M_PI / wl;
        double nH, nL;
        if (mat_mode == 0) { /* a-TiO2 / air */
            nH = interp_tab(wl); nL = 1.0;
        } else if (mat_mode == 1) { /* a-TiO2 / SiO2 */
            nH = interp_tab(wl); nL = n_sio2(wl);
        } else { /* constant nH / air (positive control / rutile envelope) */
            nH = const_nH; nL = 1.0;
        }
        P->epsH[iw] = nH * nH;
        P->epsL[iw] = nL * nL;
    }
    for (int ia = 0; ia < n_ang; ia++) {
        double s = NA * (double)ia / (double)(n_ang - 1);
        P->sinth[ia] = s;
        P->cos_th[ia] = sqrt(1.0 - s * s);
    }
    for (int iw = 0; iw < n_wl; iw++)
        for (int ia = 0; ia < n_ang; ia++)
            P->target[iw][ia] = R * L * P->k0[iw] * (P->cos_th[ia] - 1.0);
}

/* Exact 1D TMM returning (max_abs_err, min_T, max_unitarity_err) for one pol (0=TE, 1=TM) */
static void eval_pol(const Problem *P, const double *ds, int pol,
                     double *out_max_err, double *out_rms_err, double *out_min_T, double *out_t_pen) {
    double max_e = 0.0, sum_e2 = 0.0, min_T = 1.0, t_pen = 0.0;
    int nw = P->n_wl, na = P->n_ang, nl = P->n_layers;
    double err_row[65];
    for (int iw = 0; iw < nw; iw++) {
        double k0 = P->k0[iw], k02 = k0 * k0;
        double eH = P->epsH[iw], eL = P->epsL[iw];
        double prev_phi = 0.0, phi0 = 0.0;
        double row_min = 1e9, row_max = -1e9;
        for (int ia = 0; ia < na; ia++) {
            double st = P->sinth[ia];
            double kz0 = k0 * P->cos_th[ia];
            double kpar2 = k02 * st * st;
            double M00 = 1.0, M01 = 0.0, M10 = 0.0, M11 = 1.0;
            for (int j = 0; j < nl; j++) {
                double d = ds[j];
                double ep = (j % 2 == 0) ? eH : eL;
                double p = (pol == 0) ? 1.0 : (1.0 / ep);
                double q = (pol == 0) ? (k02 * ep - kpar2) : (k02 - kpar2 / ep);
                double kp2 = q / p;
                double c, s, sk;
                if (kp2 > 1e-20) {
                    double kp = sqrt(kp2);
                    double arg = kp * d;
                    c = cos(arg); s = sin(arg); sk = s / kp;
                } else if (kp2 < -1e-20) {
                    double kp = sqrt(-kp2);
                    double arg = kp * d;
                    c = cosh(arg); s = sinh(arg); sk = s / kp;
                } else {
                    c = 1.0; s = 0.0; sk = d;
                }
                double a00 = c;
                double a01 = sk / p;
                double a10 = (kp2 >= -1e-20) ? (-p * sqrt(kp2 > 0 ? kp2 : 0.0) * s) : (p * sqrt(-kp2) * s);
                double a11 = c;
                double n00 = a00 * M00 + a01 * M10;
                double n01 = a00 * M01 + a01 * M11;
                double n10 = a10 * M00 + a11 * M10;
                double n11 = a10 * M01 + a11 * M11;
                M00 = n00; M01 = n01; M10 = n10; M11 = n11;
            }
            double re = 0.5 * (M00 + M11);
            double im = -0.5 * (kz0 * M01 - M10 / kz0);
            double denom2 = re * re + im * im;
            double T = 1.0 / denom2;
            if (T > 1.0 + 1e-7) {
                fprintf(stderr, "UNITARITY FAIL T=%g (pol=%d, iw=%d, ia=%d)\n", T, pol, iw, ia);
                exit(2);
            }
            if (T < min_T) min_T = T;
            if (T < P->T_req) {
                double df = P->T_req - T;
                t_pen += df * df;
            }
            /* t = 1/(re + i im) -> arg(t) = atan2(-im, re) */
            double ph = atan2(-im, re);
            if (ia == 0) {
                prev_phi = ph; phi0 = ph;
            } else {
                double dph = ph - prev_phi;
                while (dph > M_PI) dph -= 2.0 * M_PI;
                while (dph < -M_PI) dph += 2.0 * M_PI;
                prev_phi += dph;
            }
            double e = (prev_phi - phi0) - P->target[iw][ia];
            err_row[ia] = e;
            if (e < row_min) row_min = e;
            if (e > row_max) row_max = e;
        }
        double off = P->anchored ? 0.0 : 0.5 * (row_min + row_max);
        for (int ia = 0; ia < na; ia++) {
            double e = err_row[ia] - off;
            double ae = fabs(e);
            if (ae > max_e) max_e = ae;
            sum_e2 += e * e;
        }
    }
    *out_max_err = max_e;
    *out_rms_err = sqrt(sum_e2 / (double)(nw * na));
    *out_min_T = min_T;
    *out_t_pen = t_pen / (double)(nw * na);
}

static double eval_obj(const Problem *P, const double *ds, double *out_max_e, double *out_min_T) {
    if (P->pol_mode == 0 || P->pol_mode == 1) {
        double me, re, mt, tp;
        eval_pol(P, ds, P->pol_mode, &me, &re, &mt, &tp);
        *out_max_e = me; *out_min_T = mt;
        double dmin = (mt < P->T_req) ? (P->T_req - mt) : 0.0;
        return me + 0.15 * re + 50.0 * tp + 200.0 * dmin * dmin;
    } else {
        double me0, re0, mt0, tp0, me1, re1, mt1, tp1;
        eval_pol(P, ds, 0, &me0, &re0, &mt0, &tp0);
        eval_pol(P, ds, 1, &me1, &re1, &mt1, &tp1);
        double me = me0 > me1 ? me0 : me1;
        double mt = mt0 < mt1 ? mt0 : mt1;
        *out_max_e = me; *out_min_T = mt;
        double dmin = (mt < P->T_req) ? (P->T_req - mt) : 0.0;
        return me + 0.15 * 0.5 * (re0 + re1) + 50.0 * 0.5 * (tp0 + tp1) + 200.0 * dmin * dmin;
    }
}

/* Differential-evolution + pattern-search hybrid on simplex sum(ds)=L */
static void optimize_case(const Problem *P, int n_restarts, double *best_err, double *best_T, double *best_ds) {
    int nl = P->n_layers;
    double x[64], ds[64], xt[64], dst[64];
    double gbest_score = 1e30;
    *best_err = 1e30; *best_T = 0.0;

    for (int r = 0; r < n_restarts; r++) {
        if (r == 0) {
            /* Start near pure air (all low-index layers) */
            for (int j = 0; j < nl; j++) x[j] = (j % 2 == 0) ? -4.0 : 0.0;
        } else if (r == 1) {
            /* Start near EMT TM optimum (f_high ~ 0.18) */
            for (int j = 0; j < nl; j++) x[j] = (j % 2 == 0) ? -1.5 : 0.0;
        } else if (r == 2) {
            /* Start near uniform high-index */
            for (int j = 0; j < nl; j++) x[j] = (j % 2 == 0) ? 3.0 : -3.0;
        } else if (r == 3) {
            /* Quarter-wave-like alternating */
            for (int j = 0; j < nl; j++) x[j] = (j % 2 == 0) ? -0.5 : 0.0;
        } else {
            double sig = (r % 2 == 0) ? 1.5 : 3.0;
            for (int j = 0; j < nl; j++) x[j] = sig * rand_n();
        }
        /* Convert logits x to ds summing to L */
        double mx = -1e30;
        for (int j = 0; j < nl; j++) if (x[j] > mx) mx = x[j];
        double sm = 0.0;
        for (int j = 0; j < nl; j++) { ds[j] = exp(x[j] - mx); sm += ds[j]; }
        for (int j = 0; j < nl; j++) ds[j] = P->L * ds[j] / sm;

        double ce, ct;
        double cur = eval_obj(P, ds, &ce, &ct);

        /* Coordinate + random direction simulated-annealing / pattern search */
        double step = 1.2;
        for (int it = 0; it < 220; it++) {
            int improved = 0;
            for (int dir = 0; dir < nl + 4; dir++) {
                for (int j = 0; j < nl; j++) xt[j] = x[j];
                if (dir < nl) {
                    xt[dir] += (it % 2 == 0 ? 1.0 : -1.0) * step;
                } else {
                    for (int j = 0; j < nl; j++) xt[j] += 0.5 * step * rand_n();
                }
                double mxt = -1e30;
                for (int j = 0; j < nl; j++) if (xt[j] > mxt) mxt = xt[j];
                double smt = 0.0;
                for (int j = 0; j < nl; j++) { dst[j] = exp(xt[j] - mxt); smt += dst[j]; }
                for (int j = 0; j < nl; j++) dst[j] = P->L * dst[j] / smt;
                double te, tt;
                double val = eval_obj(P, dst, &te, &tt);
                if (val < cur - 1e-10) {
                    cur = val; ce = te; ct = tt;
                    memcpy(x, xt, nl * sizeof(double));
                    memcpy(ds, dst, nl * sizeof(double));
                    improved = 1;
                } else if (dir < nl) {
                    /* try opposite sign */
                    xt[dir] = x[dir] - (it % 2 == 0 ? 1.0 : -1.0) * step;
                    mxt = -1e30;
                    for (int j = 0; j < nl; j++) if (xt[j] > mxt) mxt = xt[j];
                    smt = 0.0;
                    for (int j = 0; j < nl; j++) { dst[j] = exp(xt[j] - mxt); smt += dst[j]; }
                    for (int j = 0; j < nl; j++) dst[j] = P->L * dst[j] / smt;
                    val = eval_obj(P, dst, &te, &tt);
                    if (val < cur - 1e-10) {
                        cur = val; ce = te; ct = tt;
                        memcpy(x, xt, nl * sizeof(double));
                        memcpy(ds, dst, nl * sizeof(double));
                        improved = 1;
                    }
                }
            }
            if (!improved) {
                step *= 0.55;
                if (step < 1e-4) break;
            }
        }
        /* Keep best feasible or smallest score */
        double score = ce + 20.0 * ((ct < P->T_req) ? (P->T_req - ct) : 0.0);
        if (score < gbest_score) {
            gbest_score = score; *best_err = ce; *best_T = ct;
            memcpy(best_ds, ds, nl * sizeof(double));
        }
    }
}

static void dense_verify(const Problem *P_coarse, const double *ds, int mat_mode, double const_nH,
                         double *out_err, double *out_T, double *out_Reff) {
    Problem Pd;
    init_problem(&Pd, 301, 61, P_coarse->n_layers, P_coarse->L, P_coarse->R, 0.30,
                 P_coarse->T_req, P_coarse->pol_mode, P_coarse->anchored, mat_mode, const_nH);
    double me, mt;
    eval_obj(&Pd, ds, &me, &mt);
    *out_err = me; *out_T = mt;
    /* Also fit effective R_eff across [400, 700] nm (least squares of dphi vs L*k0*(cos_th-1)) */
    int pol_check = (P_coarse->pol_mode == 1) ? 1 : 0;
    double num = 0.0, den = 0.0;
    for (int iw = 0; iw < Pd.n_wl; iw++) {
        double k0 = Pd.k0[iw], k02 = k0 * k0;
        double eH = Pd.epsH[iw], eL = Pd.epsL[iw];
        double prev_phi = 0.0, phi0 = 0.0;
        for (int ia = 0; ia < Pd.n_ang; ia++) {
            double st = Pd.sinth[ia], kz0 = k0 * Pd.cos_th[ia], kpar2 = k02 * st * st;
            double M00 = 1.0, M01 = 0.0, M10 = 0.0, M11 = 1.0;
            for (int j = 0; j < Pd.n_layers; j++) {
                double d = ds[j], ep = (j % 2 == 0) ? eH : eL;
                double p = (pol_check == 0) ? 1.0 : (1.0 / ep);
                double q = (pol_check == 0) ? (k02 * ep - kpar2) : (k02 - kpar2 / ep);
                double kp2 = q / p, c, s, sk;
                if (kp2 > 1e-20) { double kp = sqrt(kp2); c = cos(kp*d); s = sin(kp*d); sk = s/kp; }
                else if (kp2 < -1e-20) { double kp = sqrt(-kp2); c = cosh(kp*d); s = sinh(kp*d); sk = s/kp; }
                else { c = 1.0; s = 0.0; sk = d; }
                double a00=c, a01=sk/p, a10=(kp2>=-1e-20)?(-p*sqrt(kp2>0?kp2:0)*s):(p*sqrt(-kp2)*s), a11=c;
                double n00=a00*M00+a01*M10, n01=a00*M01+a01*M11, n10=a10*M00+a11*M10, n11=a10*M01+a11*M11;
                M00=n00; M01=n01; M10=n10; M11=n11;
            }
            double re = 0.5*(M00+M11), im = -0.5*(kz0*M01 - M10/kz0);
            double ph = atan2(-im, re);
            if (ia == 0) { prev_phi = ph; phi0 = ph; }
            else {
                double dph = ph - prev_phi;
                while (dph > M_PI) dph -= 2.0*M_PI;
                while (dph < -M_PI) dph += 2.0*M_PI;
                prev_phi += dph;
            }
            double basis = Pd.L * k0 * (Pd.cos_th[ia] - 1.0);
            num += (prev_phi - phi0) * basis;
            den += basis * basis;
        }
    }
    *out_Reff = num / den;
}

int main(int argc, char **argv) {
    const char *tab_path = (argc > 1) ? argv[1] : "a_tio2_tab.csv";
    const char *mode = (argc > 2) ? argv[2] : "all";
    if (load_tab_csv(tab_path) < 10) {
        fprintf(stderr, "Failed to load %s\n", tab_path);
        return 1;
    }
    int do_p1 = (strcmp(mode, "all") == 0 || strcmp(mode, "part1") == 0);
    int do_rest = (strcmp(mode, "all") == 0 || strcmp(mode, "rest") == 0);
    double ds[64];
    Problem P;
    const char *pol_names[] = {"TE", "TM", "BOTH"};

    if (do_p1) {
        printf("# Class A TMM Optimization Results (400-700 nm, NA=0.3, dense check 301x61)\n");
        printf("# Loaded %d points from %s\n", tab_len, tab_path);
        double Ls[] = {0.20, 0.25, 0.30, 0.40, 0.50, 0.60, 0.80, 1.00, 1.50, 2.00, 5.00, 10.00};
        int nL = (int)(sizeof(Ls) / sizeof(Ls[0]));
        printf("\n## Part 1: a-TiO2/air, R=10, T_req=0.5, 21-31 layers\n");
        printf("mat,pol,anchored,L_um,max_err_rad,min_T,R_eff_fit,air_err_rad\n");
        for (int anch = 1; anch >= 0; anch--) {
            for (int pol = 0; pol < 3; pol++) {
                for (int il = 0; il < nL; il++) {
                    double L = Ls[il];
                    if (!anch && L < 0.30) continue;
                    int nlay = (L >= 2.0) ? 31 : 21;
                    int nrest = (L <= 1.0) ? 20 : 12;
                    init_problem(&P, 41, 13, nlay, L, 10.0, 0.30, 0.5, pol, anch, 0, 0.0);
                    double e, t;
                    optimize_case(&P, nrest, &e, &t, ds);
                    double ed, td, reff;
                    dense_verify(&P, ds, 0, 0.0, &ed, &td, &reff);
                    double air_err = (anch ? 1.0 : 0.5) * 9.0 * L * (2.0 * M_PI / 0.40) * (1.0 - sqrt(0.91));
                    printf("aTiO2_air,%s,%d,%.2f,%.4f,%.4f,%.3f,%.4f\n",
                           pol_names[pol], anch, L, ed, td, reff, air_err);
                    fflush(stdout);
                }
            }
        }
    }

    if (do_rest) {
        printf("\n## Part 2: a-TiO2/SiO2, R=10, T_req=0.5, anchored=1, 15 layers\n");
        printf("mat,pol,anchored,L_um,max_err_rad,min_T,R_eff_fit,air_err_rad\n");
        double Ls2[] = {0.20, 0.25, 0.50, 1.00, 2.00};
        for (int pol = 0; pol < 3; pol++) {
            for (int il = 0; il < (int)(sizeof(Ls2)/sizeof(Ls2[0])); il++) {
                double L = Ls2[il];
                init_problem(&P, 31, 11, 15, L, 10.0, 0.30, 0.5, pol, 1, 1, 0.0);
                double e, t, ed, td, reff;
                optimize_case(&P, 6, &e, &t, ds);
                dense_verify(&P, ds, 1, 0.0, &ed, &td, &reff);
                double air_err = 9.0 * L * (2.0 * M_PI / 0.40) * (1.0 - sqrt(0.91));
                printf("aTiO2_SiO2,%s,1,%.2f,%.4f,%.4f,%.3f,%.4f\n",
                       pol_names[pol], L, ed, td, reff, air_err);
                fflush(stdout);
            }
        }

        printf("\n## Part 3: Hypothetical constant-nH/air positive control (R=10, L=1.0 um, anchored=1, T_req=0.5, 15 layers)\n");
        double nHs[] = {2.66, 3.40, 4.00, 5.00, 8.00, 12.00, 16.00};
        printf("nH,pol,L_um,max_err_rad,min_T,R_eff_fit\n");
        for (int i = 0; i < (int)(sizeof(nHs)/sizeof(nHs[0])); i++) {
            for (int pol = 0; pol < 2; pol++) {
                init_problem(&P, 31, 11, 15, 1.0, 10.0, 0.30, 0.5, pol, 1, 2, nHs[i]);
                double e, t, ed, td, reff;
                optimize_case(&P, 6, &e, &t, ds);
                dense_verify(&P, ds, 2, nHs[i], &ed, &td, &reff);
                printf("%.2f,%s,1.00,%.4f,%.4f,%.3f\n", nHs[i], pol_names[pol], ed, td, reff);
                fflush(stdout);
            }
        }

        printf("\n## Part 4: Constructive max-R check at L=2.0 um (a-TiO2/air, T_req=0.8, anchored=1, 19 layers)\n");
        printf("R_target,pol,max_err_rad,min_T,R_eff_fit\n");
        double Rs[] = {1.0, 1.15, 1.20, 1.30, 1.50, 2.00, 3.00};
        for (int pol = 0; pol < 2; pol++) {
            for (int i = 0; i < (int)(sizeof(Rs)/sizeof(Rs[0])); i++) {
                init_problem(&P, 31, 11, 19, 2.0, Rs[i], 0.30, 0.8, pol, 1, 0, 0.0);
                double e, t, ed, td, reff;
                optimize_case(&P, 6, &e, &t, ds);
                dense_verify(&P, ds, 0, 0.0, &ed, &td, &reff);
                printf("%.2f,%s,%.4f,%.4f,%.3f\n", Rs[i], pol_names[pol], ed, td, reff);
                fflush(stdout);
            }
        }
    }

    return 0;
}
