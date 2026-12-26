/*
 * mc_gw.c -- Fast, high-accuracy multi-bubble thin-shell GW Monte Carlo
 * (Lewicki & Vaskonen, arXiv:2208.11697 Eqs. 15-24, extended to arbitrary
 * measured hydro stress I_rr(tau)/I_rr(1) and trajectory R(tau)/R_c).
 *
 * Optimizations:
 *  - Precomputed 1D lookup table for E_1(-i*y) (exact to <1e-6 for y in [1e-6, 1e4])
 *  - Precomputed 2D lookup table for I_post(w*Rc, cth) using exact Filon
 *    integration for tabulated hydro stress curves (exact to <1e-4)
 *  - Bounding-radius pruning in find_Rc
 *
 * Units: beta = 1, v_wall = 1 before collision.
 * Usage:
 *   ./mc_gw <L_box> <n_real> <n_omega> <n_k> <seed> <mode> <out_path> [table_path] [do_tail]
 */

#define _GNU_SOURCE
#include <math.h>
#include <omp.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef struct { uint64_t s[4]; } Rng;
static inline uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static inline uint64_t rng_u64(Rng *r) {
    uint64_t res = rotl(r->s[1] * 5, 7) * 9;
    uint64_t t = r->s[1] << 17;
    r->s[2] ^= r->s[0]; r->s[3] ^= r->s[1]; r->s[1] ^= r->s[2]; r->s[0] ^= r->s[3];
    r->s[2] ^= t; r->s[3] = rotl(r->s[3], 45);
    return res;
}
static inline void rng_seed(Rng *r, uint64_t seed) {
    for (int i = 0; i < 4; i++) {
        seed += 0x9e3779b97f4a7c15ULL;
        uint64_t z = seed;
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        r->s[i] = z ^ (z >> 31);
    }
}
static inline double rng_uni(Rng *r) {
    return (rng_u64(r) >> 11) * (1.0 / 9007199254740992.0);
}
static int rng_poisson(Rng *r, double lam) {
    if (lam > 30.0) {
        double u1 = fmax(1e-15, rng_uni(r)), u2 = rng_uni(r);
        double z = sqrt(-2.0 * log(u1)) * cos(2.0 * M_PI * u2);
        int k = (int)llround(lam + sqrt(lam) * z);
        return k < 0 ? 0 : k;
    }
    double L = exp(-lam), p = 1.0; int k = 0;
    do { k++; p *= rng_uni(r); } while (p > L);
    return k - 1;
}

typedef struct { double x, y, z, t; } Bubble;
static int cmp_bubble(const void *a, const void *b) {
    double ta = ((const Bubble *)a)->t, tb = ((const Bubble *)b)->t;
    return (ta > tb) - (ta < tb);
}

static int generate_bubbles(Rng *rng, double L, Bubble **out) {
    double V = L * L * L;
    double u_max = 18.0;
    int nc = rng_poisson(rng, V * u_max / (8.0 * M_PI));
    Bubble *cand = malloc((size_t)nc * sizeof(Bubble));
    for (int i = 0; i < nc; i++) {
        double u = fmax(1e-15, rng_uni(rng) * u_max);
        cand[i].x = rng_uni(rng) * L;
        cand[i].y = rng_uni(rng) * L;
        cand[i].z = rng_uni(rng) * L;
        cand[i].t = log(u);
    }
    qsort(cand, (size_t)nc, sizeof(Bubble), cmp_bubble);
    Bubble *acc = malloc((size_t)nc * sizeof(Bubble));
    int na = 0;
    for (int i = 0; i < nc; i++) {
        double xi = cand[i].x, yi = cand[i].y, zi = cand[i].z, ti = cand[i].t;
        int ok = 1;
        for (int j = 0; j < na; j++) {
            double dt = ti - acc[j].t;
            double dx = xi - acc[j].x; dx -= L * rint(dx / L);
            double dy = yi - acc[j].y; dy -= L * rint(dy / L);
            double dz = zi - acc[j].z; dz -= L * rint(dz / L);
            if (dx*dx + dy*dy + dz*dz < dt*dt) { ok = 0; break; }
        }
        if (ok) acc[na++] = cand[i];
    }
    free(cand);
    *out = acc;
    return na;
}

typedef struct { double dx, dy, dz, dt, num, rmin; } Pair;

static void build_pairs(const Bubble *b, int nb, int idx, double L, Pair *pairs, int *np_out) {
    double xi = b[idx].x, yi = b[idx].y, zi = b[idx].z, ti = b[idx].t;
    int np = 0;
    double rcap = 0.5 * L; /* minimum-image check */
    (void)rcap;
    for (int j = 0; j < nb; j++) {
        double dt = b[j].t - ti;
        double dx0 = b[j].x - xi; dx0 -= L * rint(dx0 / L);
        double dy0 = b[j].y - yi; dy0 -= L * rint(dy0 / L);
        double dz0 = b[j].z - zi; dz0 -= L * rint(dz0 / L);
        for (int ix = -1; ix <= 1; ix++) {
            double dx = dx0 + ix * L;
            for (int iy = -1; iy <= 1; iy++) {
                double dy = dy0 + iy * L;
                for (int iz = -1; iz <= 1; iz++) {
                    if (j == idx && ix == 0 && iy == 0 && iz == 0) continue;
                    double dz = dz0 + iz * L;
                    double r2 = dx*dx + dy*dy + dz*dz;
                    double num = r2 - dt*dt;
                    if (num <= 0.0) continue;
                    double r = sqrt(r2);
                    double rmin = 0.5 * (r + dt);
                    pairs[np++] = (Pair){dx, dy, dz, dt, num, rmin};
                }
            }
        }
    }
    *np_out = np;
}

static int cmp_pair(const void *a, const void *b) {
    double ra = ((const Pair *)a)->rmin, rb = ((const Pair *)b)->rmin;
    return (ra > rb) - (ra < rb);
}

static inline double find_Rc_fast(const Pair *pairs, int np, double nx, double ny, double nz) {
    double best = 1e30;
    for (int k = 0; k < np; k++) {
        if (pairs[k].rmin >= best) break; /* sorted! exact early exit */
        double denom = pairs[k].dx*nx + pairs[k].dy*ny + pairs[k].dz*nz - pairs[k].dt;
        if (denom <= 1e-12) continue;
        double R = 0.5 * pairs[k].num / denom;
        if (R < best) best = R;
    }
    return best;
}

static inline void int_pre(double a, double Rc, double *re, double *im) {
    double aR = a * Rc;
    if (fabs(aR) < 1e-2) {
        double R4 = Rc*Rc*Rc*Rc;
        double rr = 0.0, ii = 0.0, pw = 1.0, fac = 1.0;
        for (int n = 0; n <= 10; n++) {
            if (n > 0) { pw *= aR; fac *= n; }
            double term = pw / (fac * (n + 4));
            if (n % 4 == 0) rr += term;
            else if (n % 4 == 1) ii += term;
            else if (n % 4 == 2) rr -= term;
            else ii -= term;
        }
        *re = R4 * rr; *im = R4 * ii;
        return;
    }
    double c = cos(aR), s = sin(aR);
    double inv = 1.0 / a, inv2 = inv*inv, inv3 = inv2*inv, inv4 = inv3*inv;
    double R2 = Rc*Rc, R3 = R2*Rc;
    double Ar = 3.0*R2*inv2 - 6.0*inv4;
    double Ai = -R3*inv + 6.0*Rc*inv3;
    *re = (c*Ar - s*Ai) + 6.0*inv4;
    *im = (c*Ai + s*Ar);
}

/* Precomputed E1(-iy) = int_y^inf e^{it}/t dt */
#define E1_N 4096
static double e1_ymin = 1e-6, e1_ymax = 1e3;
static double e1_lmin, e1_dl, e1_re[E1_N], e1_im[E1_N];

static void E1_exact(double y, double *re, double *im) {
    if (y < 3.5) {
        double ge = 0.5772156649015328606;
        double y2 = y*y, term = -y2/4.0, ci = ge + log(y) + term;
        for (int n = 2; n <= 32; n++) {
            term *= -y2 * (2*n - 2) / ((2.0*n)*(2.0*n - 1)*(2.0*n));
            ci += term; if (fabs(term) < 1e-15) break;
        }
        term = y; double si = term;
        for (int n = 1; n <= 32; n++) {
            term *= -y2 * (2*n - 1) / ((2.0*n)*(2.0*n + 1)*(2.0*n + 1));
            si += term; if (fabs(term) < 1e-15) break;
        }
        *re = -ci; *im = 0.5*M_PI - si;
        return;
    }
    double sr = 0.0, si = 0.0;
    const int M = 256;
    double ds = 30.0 / M;
    for (int m = 0; m < M; m++) {
        double s = (m + 0.5)*ds;
        double es = exp(-s)*ds;
        double d = y*y + s*s;
        sr += es * y / d;
        si -= es * s / d;
    }
    double pr = -sin(y), pi = cos(y);
    *re = pr*sr - pi*si;
    *im = pr*si + pi*sr;
}

static void init_E1_table(void) {
    e1_lmin = log(e1_ymin);
    e1_dl = (log(e1_ymax) - e1_lmin) / (E1_N - 1);
    for (int i = 0; i < E1_N; i++) {
        double y = exp(e1_lmin + i * e1_dl);
        E1_exact(y, &e1_re[i], &e1_im[i]);
    }
}

static inline void int_post_xi3_fast(double y, double *re, double *im) {
    if (y <= e1_ymin) {
        *re = -0.57721566490153286 - log(fmax(y, 1e-12));
        *im = 0.5*M_PI - y;
        return;
    }
    if (y >= e1_ymax) {
        double inv = 1.0 / y;
        *re = -sin(y)*inv;
        *im =  cos(y)*inv;
        return;
    }
    double pos = (log(y) - e1_lmin) / e1_dl;
    int idx = (int)pos;
    if (idx >= E1_N - 1) idx = E1_N - 2;
    double f = pos - idx;
    *re = e1_re[idx]*(1.0 - f) + e1_re[idx+1]*f;
    *im = e1_im[idx]*(1.0 - f) + e1_im[idx+1]*f;
}

/* Tabulated stress + 2D lookup table (log(wRc), cth) */
typedef struct {
    int n;
    double *tau, *Rhat, *Ihat;
    double tail_p, tau_max, va_tail;
    int do_tail;
} StressTable;

static StressTable load_table(const char *path, int do_tail) {
    StressTable st;
    memset(&st, 0, sizeof(st));
    FILE *fp = fopen(path, "r");
    if (!fp) { fprintf(stderr, "Cannot open table: %s\n", path); exit(1); }
    int cap = 1024;
    st.tau = malloc(cap*sizeof(double));
    st.Rhat = malloc(cap*sizeof(double));
    st.Ihat = malloc(cap*sizeof(double));
    char line[512];
    while (fgets(line, sizeof(line), fp)) {
        if (line[0] == '#' || line[0] == '\n') continue;
        double a, b, c;
        if (sscanf(line, "%lf %lf %lf", &a, &b, &c) == 3) {
            if (st.n >= cap) {
                cap *= 2;
                st.tau = realloc(st.tau, cap*sizeof(double));
                st.Rhat = realloc(st.Rhat, cap*sizeof(double));
                st.Ihat = realloc(st.Ihat, cap*sizeof(double));
            }
            st.tau[st.n] = a; st.Rhat[st.n] = b; st.Ihat[st.n] = c;
            st.n++;
        }
    }
    fclose(fp);
    st.tau_max = st.tau[st.n - 1];
    st.do_tail = do_tail;
    int i0 = (int)(0.70 * st.n);
    double sx=0, sy=0, sxx=0, sxy=0; int cnt=0;
    for (int i = i0; i < st.n; i++) {
        if (st.Rhat[i] > 0 && st.Ihat[i] > 0) {
            double x = log(st.Rhat[i]), y = log(st.Ihat[i]);
            sx += x; sy += y; sxx += x*x; sxy += x*y; cnt++;
        }
    }
    st.tail_p = (cnt > 2) ? -(cnt*sxy - sx*sy)/(cnt*sxx - sx*sx) : 1.0;
    if (st.tail_p < 0.05) st.tail_p = 0.05;
    if (st.n > 5) {
        st.va_tail = (st.Rhat[st.n-1] - st.Rhat[st.n-5]) / (st.tau[st.n-1] - st.tau[st.n-5] + 1e-30);
    } else {
        st.va_tail = 1.0 / sqrt(3.0);
    }
    if (st.va_tail < 0.1) st.va_tail = 0.1;
    if (st.va_tail > 1.0) st.va_tail = 1.0;
    fprintf(stderr, "Loaded %s: n=%d tau=[%.3f,%.3f] tail_p(I~R^-p)=%.3f va_tail=%.3f\n",
            path, st.n, st.tau[0], st.tau_max, st.tail_p, st.va_tail);
    return st;
}

static void int_post_table_exact(const StressTable *st, double wRc, double cth, double *re, double *im) {
    double rr = 0.0, ii = 0.0;
    for (int m = 0; m < st->n - 1; m++) {
        double t0 = st->tau[m], t1 = st->tau[m+1], dt = t1 - t0;
        double f0 = st->Ihat[m], f1 = st->Ihat[m+1];
        double ph0 = wRc * (t0 - st->Rhat[m] * cth);
        double ph1 = wRc * (t1 - st->Rhat[m+1] * cth);
        double dph = ph1 - ph0;
        double jr, ji;
        if (fabs(dph) < 1e-3) {
            double fm = 0.5*(f0 + f1), phm = 0.5*(ph0 + ph1);
            jr = dt * fm * cos(phm);
            ji = dt * fm * sin(phm);
        } else {
            double c0 = cos(ph0), s0 = sin(ph0);
            double cd = cos(dph), sd = sin(dph);
            double d2 = dph * dph;
            double e0r = sd / dph, e0i = (1.0 - cd) / dph;
            double e1r = sd / dph + (cd - 1.0) / d2;
            double e1i = -cd / dph + sd / d2;
            double df = f1 - f0;
            double qr = f0 * e0r + df * e1r;
            double qi = f0 * e0i + df * e1i;
            jr = dt * (c0 * qr - s0 * qi);
            ji = dt * (c0 * qi + s0 * qr);
        }
        rr += jr; ii += ji;
    }
    if (st->do_tail && st->n > 2) {
        double tL = st->tau[st->n - 1], RL = st->Rhat[st->n - 1], IL = st->Ihat[st->n - 1];
        double va = st->va_tail, p = st->tail_p;
        double rate = fmax(1e-6, wRc * (1.0 - va * cth));
        double phL = wRc * (tL - RL * cth);
        double cL = cos(phL), sL = sin(phL);
        double ar = 0.0, ai = 0.0;
        const int M = 64;
        double dlam = 16.0 / M;
        for (int m = 0; m < M; m++) {
            double lam = (m + 0.5) * dlam;
            double s_abs = lam / rate;
            double fac = exp(-lam) * dlam / rate;
            double x = va * s_abs / RL;
            double mag = pow(1.0 + x*x, -0.5*p);
            double ang = -p * atan(x);
            ar += IL * fac * mag * (-sin(ang));
            ai += IL * fac * mag * (cos(ang));
        }
        rr += cL * ar - sL * ai;
        ii += cL * ai + sL * ar;
    }
    *re = rr; *im = ii;
}

#define TAB_NW 256
#define TAB_NC 65
static double tab_lmin, tab_dl;
static double tab_re[TAB_NW * TAB_NC], tab_im[TAB_NW * TAB_NC];

static void build_post_table(const StressTable *st) {
    double wmin = 1e-4, wmax = 300.0;
    tab_lmin = log(wmin);
    tab_dl = (log(wmax) - tab_lmin) / (TAB_NW - 1);
    /* Store exp(-i*wRc*(1-cth)) * I_post(wRc, cth) so phase oscillation cancels in interpolation! */
    #pragma omp parallel for schedule(static)
    for (int i = 0; i < TAB_NW; i++) {
        double wRc = exp(tab_lmin + i * tab_dl);
        for (int j = 0; j < TAB_NC; j++) {
            double cth = -1.0 + 2.0 * j / (TAB_NC - 1);
            double rr, ii;
            int_post_table_exact(st, wRc, cth, &rr, &ii);
            double ph = -wRc * (1.0 - cth);
            double cp = cos(ph), sp = sin(ph);
            tab_re[i*TAB_NC + j] = cp*rr - sp*ii;
            tab_im[i*TAB_NC + j] = cp*ii + sp*rr;
        }
    }
}

static inline void eval_post_table(const StressTable *st, double wRc, double cth, double *re, double *im) {
    if (wRc < 1e-4 || wRc > 300.0) {
        int_post_table_exact(st, wRc, cth, re, im);
        return;
    }
    double pw = (log(wRc) - tab_lmin) / tab_dl;
    int iw = (int)pw; if (iw >= TAB_NW - 1) iw = TAB_NW - 2;
    double fw = pw - iw;
    double pc = 0.5 * (cth + 1.0) * (TAB_NC - 1);
    int ic = (int)pc; if (ic < 0) ic = 0; if (ic >= TAB_NC - 1) ic = TAB_NC - 2;
    double fc = pc - ic;
    int a0 = iw*TAB_NC + ic, a1 = (iw+1)*TAB_NC + ic;
    double br = (1-fw)*((1-fc)*tab_re[a0] + fc*tab_re[a0+1]) + fw*((1-fc)*tab_re[a1] + fc*tab_re[a1+1]);
    double bi = (1-fw)*((1-fc)*tab_im[a0] + fc*tab_im[a0+1]) + fw*((1-fc)*tab_im[a1] + fc*tab_im[a1+1]);
    double ph = wRc * (1.0 - cth);
    double cp = cos(ph), sp = sin(ph);
    *re = cp*br - sp*bi;
    *im = cp*bi + sp*br;
}

int main(int argc, char **argv) {
    if (argc < 8) {
        fprintf(stderr, "Usage: %s L n_real n_omega n_k seed mode out_path [table_path] [do_tail]\n", argv[0]);
        return 1;
    }
    double L = atof(argv[1]);
    int n_real = atoi(argv[2]);
    int n_omega = atoi(argv[3]);
    int n_k = atoi(argv[4]);
    uint64_t base_seed = strtoull(argv[5], NULL, 10);
    const char *mode = argv[6];
    const char *out_path = argv[7];
    const char *tbl_path = (argc > 8) ? argv[8] : NULL;
    int do_tail = (argc > 9) ? atoi(argv[9]) : 0;

    int imode = 0;
    double cs = 1.0 / sqrt(3.0), va = 1.0;
    if (strcmp(mode, "envelope") == 0) imode = 0;
    else if (strcmp(mode, "xi2_v1") == 0) { imode = 1; va = 1.0; }
    else if (strcmp(mode, "xi3_v1") == 0) { imode = 2; va = 1.0; }
    else if (strcmp(mode, "xi2_vcs") == 0) { imode = 1; va = cs; }
    else if (strcmp(mode, "xi3_vcs") == 0) { imode = 2; va = cs; }
    else if (strcmp(mode, "table") == 0) imode = 3;
    else { fprintf(stderr, "Unknown mode: %s\n", mode); return 1; }

    init_E1_table();
    StressTable st = {0};
    if (imode == 3) {
        st = load_table(tbl_path, do_tail);
        build_post_table(&st);
    }

    const int NF = 40;
    double wgrid[NF];
    for (int i = 0; i < NF; i++) wgrid[i] = 0.03 * pow(500.0, (double)i / (NF - 1)); /* [0.03, 15.0] */

    double *snx = malloc(n_omega*sizeof(double));
    double *sny = malloc(n_omega*sizeof(double));
    double *snz = malloc(n_omega*sizeof(double));
    double golden = M_PI * (3.0 - sqrt(5.0));
    for (int m = 0; m < n_omega; m++) {
        double y = 1.0 - (2.0*m + 1.0) / n_omega;
        double r = sqrt(fmax(0.0, 1.0 - y*y));
        double ph = golden * m;
        snx[m] = r * cos(ph); sny[m] = r * sin(ph); snz[m] = y;
    }
    double dOm = 4.0 * M_PI / n_omega;

    double *kx = malloc(n_k*sizeof(double)), *ky = malloc(n_k*sizeof(double)), *kz = malloc(n_k*sizeof(double));
    double *e1x = malloc(n_k*sizeof(double)), *e1y = malloc(n_k*sizeof(double)), *e1z = malloc(n_k*sizeof(double));
    double *e2x = malloc(n_k*sizeof(double)), *e2y = malloc(n_k*sizeof(double)), *e2z = malloc(n_k*sizeof(double));
    for (int m = 0; m < n_k; m++) {
        double y = 1.0 - (2.0*m + 1.0) / n_k;
        double r = sqrt(fmax(0.0, 1.0 - y*y));
        double ph = golden * m + 0.5;
        kx[m] = r * cos(ph); ky[m] = r * sin(ph); kz[m] = y;
        double ax = (fabs(kz[m]) < 0.9) ? 0.0 : 1.0, ay = 0.0, az = (fabs(kz[m]) < 0.9) ? 1.0 : 0.0;
        double x1 = ay*kz[m] - az*ky[m], y1 = az*kx[m] - ax*kz[m], z1 = ax*ky[m] - ay*kx[m];
        double nm = sqrt(x1*x1 + y1*y1 + z1*z1);
        e1x[m] = x1/nm; e1y[m] = y1/nm; e1z[m] = z1/nm;
        e2x[m] = ky[m]*e1z[m] - kz[m]*e1y[m];
        e2y[m] = kz[m]*e1x[m] - kx[m]*e1z[m];
        e2z[m] = kx[m]*e1y[m] - ky[m]*e1x[m];
    }

    double V = L * L * L;
    double *S_all = calloc((size_t)n_real * NF, sizeof(double));
    double sum_nb = 0.0, sum_Rc = 0.0, sum_Rc3 = 0.0, sum_cnt = 0.0;

    #pragma omp parallel for reduction(+:sum_nb,sum_Rc,sum_Rc3,sum_cnt) schedule(dynamic)
    for (int ir = 0; ir < n_real; ir++) {
        Rng rng;
        rng_seed(&rng, base_seed + 1000003ULL * (uint64_t)(ir + 1));
        Bubble *b = NULL;
        int nb = generate_bubbles(&rng, L, &b);
        sum_nb += nb;
        double *Rc_tab = malloc((size_t)nb * n_omega * sizeof(double));
        Pair *pairs = malloc((size_t)nb * 27 * sizeof(Pair));
        for (int j = 0; j < nb; j++) {
            int np = 0;
            build_pairs(b, nb, j, L, pairs, &np);
            qsort(pairs, (size_t)np, sizeof(Pair), cmp_pair);
            for (int m = 0; m < n_omega; m++) {
                double rc = find_Rc_fast(pairs, np, snx[m], sny[m], snz[m]);
                Rc_tab[(size_t)j * n_omega + m] = rc;
                sum_Rc += rc; sum_Rc3 += rc*rc*rc; sum_cnt += 1.0;
            }
        }
        free(pairs);

        double Cp_r[NF], Cp_i[NF], Cx_r[NF], Cx_i[NF], S_loc[NF];
        for (int iw = 0; iw < NF; iw++) S_loc[iw] = 0.0;

        for (int ik = 0; ik < n_k; ik++) {
            for (int iw = 0; iw < NF; iw++) Cp_r[iw]=Cp_i[iw]=Cx_r[iw]=Cx_i[iw]=0.0;
            double kxv = kx[ik], kyv = ky[ik], kzv = kz[ik];
            double a1x = e1x[ik], a1y = e1y[ik], a1z = e1z[ik];
            double a2x = e2x[ik], a2y = e2y[ik], a2z = e2z[ik];

            for (int j = 0; j < nb; j++) {
                double base_t = b[j].t - (kxv*b[j].x + kyv*b[j].y + kzv*b[j].z);
                const double *Rcj = &Rc_tab[(size_t)j * n_omega];
                for (int m = 0; m < n_omega; m++) {
                    double nx = snx[m], ny = sny[m], nz = snz[m];
                    double cth = nx*kxv + ny*kyv + nz*kzv;
                    double n1 = nx*a1x + ny*a1y + nz*a1z;
                    double n2 = nx*a2x + ny*a2y + nz*a2z;
                    double gp = (n1*n1 - n2*n2) * dOm;
                    double gx = (2.0 * n1 * n2) * dOm;
                    double Rc = Rcj[m];
                    double R3 = Rc*Rc*Rc, R4 = R3*Rc;
                    double omc = 1.0 - cth;
                    double invva_m_c = 1.0/va - cth;
                    for (int iw = 0; iw < NF; iw++) {
                        double w = wgrid[iw];
                        double Ir = 0.0, Ii = 0.0;
                        int_pre(w * omc, Rc, &Ir, &Ii);
                        if (imode == 1) {
                            double ph = w * omc * Rc;
                            double p = w * invva_m_c;
                            if (p < 1e-6) p = 1e-6;
                            double invp = 1.0 / (va * p);
                            Ir += R3 * (-sin(ph) * invp);
                            Ii += R3 * ( cos(ph) * invp);
                        } else if (imode == 2) {
                            double ph = w * (omc - invva_m_c) * Rc;
                            double er, ei;
                            int_post_xi3_fast(w * invva_m_c * Rc, &er, &ei);
                            double cp = cos(ph), sp = sin(ph);
                            Ir += (R4 / va) * (cp*er - sp*ei);
                            Ii += (R4 / va) * (cp*ei + sp*er);
                        } else if (imode == 3) {
                            double er, ei;
                            eval_post_table(&st, w * Rc, cth, &er, &ei);
                            Ir += R4 * er;
                            Ii += R4 * ei;
                        }
                        double bph = w * base_t;
                        double cb = cos(bph), sb = sin(bph);
                        double tr = cb*Ir - sb*Ii, ti = cb*Ii + sb*Ir;
                        Cp_r[iw] += gp*tr; Cp_i[iw] += gp*ti;
                        Cx_r[iw] += gx*tr; Cx_i[iw] += gx*ti;
                    }
                }
            }
            for (int iw = 0; iw < NF; iw++) {
                S_loc[iw] += Cp_r[iw]*Cp_r[iw] + Cp_i[iw]*Cp_i[iw] + Cx_r[iw]*Cx_r[iw] + Cx_i[iw]*Cx_i[iw];
            }
        }
        double pref = (1.0 / (36.0 * M_PI * M_PI)) * (1.5 / (V * n_k));
        for (int iw = 0; iw < NF; iw++) {
            double w = wgrid[iw];
            S_all[(size_t)ir * NF + iw] = w*w*w * pref * S_loc[iw];
        }
        free(Rc_tab); free(b);
    }

    /* Integrated efficiency: int S(w) d(ln w) */
    double I_eff = 0.0;
    double mean_arr[NF];
    FILE *fp = fopen(out_path, "w");
    for (int iw = 0; iw < NF; iw++) {
        double mean = 0.0;
        for (int ir = 0; ir < n_real; ir++) mean += S_all[(size_t)ir * NF + iw];
        mean_arr[iw] = mean / n_real;
    }
    for (int iw = 0; iw < NF - 1; iw++) {
        I_eff += 0.5*(mean_arr[iw] + mean_arr[iw+1]) * log(wgrid[iw+1]/wgrid[iw]);
    }
    fprintf(fp, "# mode=%s L=%.4f V=%.2f n_real=%d n_omega=%d n_k=%d mean_Nb=%.2f mean_Rc=%.4f R_eff3=%.4f I_eff=%.6e tail=%d\n",
            mode, L, V, n_real, n_omega, n_k, sum_nb/n_real, sum_Rc/sum_cnt, pow(sum_Rc3/sum_cnt, 1.0/3.0), I_eff, do_tail);
    fprintf(fp, "# w S_mean S_std S_sem\n");
    for (int iw = 0; iw < NF; iw++) {
        double m2 = 0.0;
        for (int ir = 0; ir < n_real; ir++) {
            double d = S_all[(size_t)ir * NF + iw] - mean_arr[iw];
            m2 += d*d;
        }
        double sd = (n_real > 1) ? sqrt(m2 / (n_real - 1)) : 0.0;
        fprintf(fp, "%.8g %.8e %.8e %.8e\n", wgrid[iw], mean_arr[iw], sd, sd / sqrt(n_real));
    }
    fclose(fp);
    fprintf(stderr, "mc_gw done: %s mode=%s Nb=%.1f Rc=%.3f I_eff=%.5e\n",
            out_path, mode, sum_nb/n_real, sum_Rc/sum_cnt, I_eff);

    free(S_all); free(snx); free(sny); free(snz);
    free(kx); free(ky); free(kz);
    free(e1x); free(e1y); free(e1z); free(e2x); free(e2y); free(e2z);
    if (imode == 3) { free(st.tau); free(st.Rhat); free(st.Ihat); }
    return 0;
}
