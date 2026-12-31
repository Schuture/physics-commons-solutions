/*
 * mc_gw.c -- Fast, high-accuracy multi-bubble thin-shell GW Monte Carlo
 * (Lewicki & Vaskonen, arXiv:2208.11697 Eqs. 15-24, extended to arbitrary
 * measured hydro stress I_rr(tau)/I_rr(1) and trajectory R(tau)/R_c).
 *
 * Key numerical improvements over v1:
 *  - Phase-demodulated 1D lookup table for D(y) = exp(-i*y)*E_1(-i*y) with
 *    high-order Simpson contour quadrature (accurate to <1e-6 for y in [1e-6, 1e4]),
 *    eliminating oscillatory interpolation error at large y.
 *  - High-accuracy 2D lookup table (256 x 65) for phase-demodulated I_post(w*Rc, cth)
 *    with exact Filon quadrature + 128-panel Simpson Laplace-rotated tail.
 *  - Shared single sincos(aR) and hoisted base-phase rotation per bubble; zero log()
 *    or redundant trig calls inside the frequency loop.
 *  - Supports both single-mode and paired multi-mode (`batch`) execution on identical
 *    bubble realizations, with optional per-realization output (`*.real.dat`) for
 *    exact bootstrap and paired-difference uncertainty quantification.
 *  - Supports both Fibonacci k-directions (n_k > 0) and cube-face normal k-directions
 *    (n_k = -6, matching arXiv:2012.07826 / arXiv:2208.11697).
 *
 * Units: beta = 1, v_wall = 1 before collision.
 * Usage:
 *   Single mode:
 *     ./mc_gw <L_box> <n_real> <n_omega> <n_k> <seed> <mode> <out_path> [table_path] [do_tail]
 *   Batch mode (identical bubble realizations across all specs):
 *     ./mc_gw <L_box> <n_real> <n_omega> <n_k> <seed> batch <out_prefix> <spec1> [spec2 ...]
 *     where each <spec> is:
 *       name:envelope | name:xi2_v1 | name:xi3_v1 | name:xi2_vcs | name:xi3_vcs
 *       | name:table:<table_path>:<do_tail>
 *     Outputs <out_prefix>_<name>.dat and <out_prefix>_<name>.real.dat (per-realization matrix).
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
    Bubble *cand = malloc((size_t)(nc > 0 ? nc : 1) * sizeof(Bubble));
    for (int i = 0; i < nc; i++) {
        double u = fmax(1e-15, rng_uni(rng) * u_max);
        cand[i].x = rng_uni(rng) * L;
        cand[i].y = rng_uni(rng) * L;
        cand[i].z = rng_uni(rng) * L;
        cand[i].t = log(u);
    }
    qsort(cand, (size_t)nc, sizeof(Bubble), cmp_bubble);
    Bubble *acc = malloc((size_t)(nc > 0 ? nc : 1) * sizeof(Bubble));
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
        if (pairs[k].rmin >= best) break;
        double denom = pairs[k].dx*nx + pairs[k].dy*ny + pairs[k].dz*nz - pairs[k].dt;
        if (denom <= 1e-12) continue;
        double R = 0.5 * pairs[k].num / denom;
        if (R < best) best = R;
    }
    return best;
}

static inline void int_pre_cs(double inv_a, double Rc, double aR, double c, double s, double *re, double *im) {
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
    double inv2 = inv_a*inv_a, inv3 = inv2*inv_a, inv4 = inv2*inv2;
    double R2 = Rc*Rc, R3 = R2*Rc;
    double Ar = 3.0*R2*inv2 - 6.0*inv4;
    double Ai = -R3*inv_a + 6.0*Rc*inv3;
    *re = (c*Ar - s*Ai) + 6.0*inv4;
    *im = (c*Ai + s*Ar);
}

/* Phase-demodulated D(y) = exp(-i*y) * E1(-i*y), smooth for all y > 0 */
#define E1_N 4096
static double e1_ymin = 1e-6, e1_ymax = 1e4;
static double e1_lmin, e1_inv_dl, e1_re[E1_N], e1_im[E1_N];

static void E1_exact(double y, double *re, double *im) {
    if (y < 4.0) {
        double ge = 0.5772156649015328606;
        double y2 = y*y, term = -y2/4.0, ci = ge + log(y) + term;
        for (int n = 2; n <= 40; n++) {
            term *= -y2 * (2*n - 2) / ((2.0*n)*(2.0*n - 1)*(2.0*n));
            ci += term; if (fabs(term) < 1e-16) break;
        }
        term = y; double si = term;
        for (int n = 1; n <= 40; n++) {
            term *= -y2 * (2*n - 1) / ((2.0*n)*(2.0*n + 1)*(2.0*n + 1));
            si += term; if (fabs(term) < 1e-16) break;
        }
        *re = -ci; *im = 0.5*M_PI - si;
        return;
    }
    double sr = 0.0, si = 0.0;
    const int M = 1024;
    double ds = 40.0 / M;
    for (int m = 0; m <= M; m++) {
        double s = m * ds;
        double wt = (m == 0 || m == M) ? 1.0 : ((m % 2 == 1) ? 4.0 : 2.0);
        double es = (wt * ds / 3.0) * exp(-s);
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
    double dl = (log(e1_ymax) - e1_lmin) / (E1_N - 1);
    e1_inv_dl = 1.0 / dl;
    for (int i = 0; i < E1_N; i++) {
        double y = exp(e1_lmin + i * dl);
        double er, ei;
        E1_exact(y, &er, &ei);
        double c = cos(y), s = sin(y);
        e1_re[i] = c*er + s*ei;
        e1_im[i] = c*ei - s*er;
    }
}

/* Evaluates D(y) = exp(-i*y)*E1(-i*y), so exp(i*ph)*E1(-i*y) = exp(i*(ph+y))*D(y) = exp(i*aR)*D(y)! */
static inline void eval_D_xi3(double y, double log_y, double *dr, double *di) {
    if (y <= e1_ymin) {
        double er = -0.57721566490153286 - (y > 1e-12 ? log_y : -27.631021115928547);
        double ei = 0.5*M_PI - y;
        /* exp(-iy) ~ 1 - iy for y <= 1e-6 */
        *dr = er + y * ei;
        *di = ei - y * er;
        return;
    }
    if (y >= e1_ymax) {
        double inv = 1.0 / y, inv2 = inv*inv;
        *dr = inv2 * (1.0 - 6.0*inv2);
        *di = inv  * (1.0 - 2.0*inv2);
        return;
    }
    double pos = (log_y - e1_lmin) * e1_inv_dl;
    int idx = (int)pos;
    if (idx >= E1_N - 1) idx = E1_N - 2;
    double f = pos - idx;
    *dr = e1_re[idx]*(1.0 - f) + e1_re[idx+1]*f;
    *di = e1_im[idx]*(1.0 - f) + e1_im[idx+1]*f;
}

/* Tabulated stress + high-res 2D lookup table (log(wRc), cth) */
#define TAB_NW 256
#define TAB_NC 65
typedef struct {
    int n;
    double *tau, *Rhat, *Ihat;
    double tail_p, tau_max, va_tail;
    int do_tail;
    double tab_lmin, tab_inv_dl;
    double *tab_re, *tab_im;
} StressTable;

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
        const int M = 128;
        double dlam = 24.0 / M;
        for (int m = 0; m <= M; m++) {
            double lam = m * dlam;
            double wt = (m == 0 || m == M) ? 1.0 : ((m % 2 == 1) ? 4.0 : 2.0);
            double s_abs = lam / rate;
            double fac = (wt * dlam / 3.0) * exp(-lam) / rate;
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

static StressTable load_and_build_table(const char *path, int do_tail) {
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

    double wmin = 1e-4, wmax = 500.0;
    st.tab_lmin = log(wmin);
    double dl = (log(wmax) - st.tab_lmin) / (TAB_NW - 1);
    st.tab_inv_dl = 1.0 / dl;
    st.tab_re = malloc((size_t)TAB_NW * TAB_NC * sizeof(double));
    st.tab_im = malloc((size_t)TAB_NW * TAB_NC * sizeof(double));
    #pragma omp parallel for schedule(static)
    for (int i = 0; i < TAB_NW; i++) {
        double wRc = exp(st.tab_lmin + i * dl);
        for (int j = 0; j < TAB_NC; j++) {
            double cth = -1.0 + 2.0 * j / (TAB_NC - 1);
            double rr, ii;
            int_post_table_exact(&st, wRc, cth, &rr, &ii);
            double ph = -wRc * (1.0 - cth);
            double cp = cos(ph), sp = sin(ph);
            st.tab_re[i*TAB_NC + j] = cp*rr - sp*ii;
            st.tab_im[i*TAB_NC + j] = cp*ii + sp*rr;
        }
    }
    return st;
}

static inline void eval_post_table_cs(const StressTable *st, double wRc, double log_wRc,
                                      double cth, int ic, double fc, double c_aR, double s_aR, double *re, double *im) {
    if (wRc < 1e-4 || wRc > 500.0) {
        int_post_table_exact(st, wRc, cth, re, im);
        return;
    }
    double pw = (log_wRc - st->tab_lmin) * st->tab_inv_dl;
    int iw = (int)pw; if (iw >= TAB_NW - 1) iw = TAB_NW - 2;
    double fw = pw - iw;
    int a0 = iw*TAB_NC + ic, a1 = (iw+1)*TAB_NC + ic;
    double omfc = 1.0 - fc;
    double br = (1.0-fw)*(omfc*st->tab_re[a0] + fc*st->tab_re[a0+1]) + fw*(omfc*st->tab_re[a1] + fc*st->tab_re[a1+1]);
    double bi = (1.0-fw)*(omfc*st->tab_im[a0] + fc*st->tab_im[a0+1]) + fw*(omfc*st->tab_im[a1] + fc*st->tab_im[a1+1]);
    *re = c_aR*br - s_aR*bi;
    *im = c_aR*bi + s_aR*br;
}

typedef struct {
    char name[128];
    char mode_str[32];
    char out_path[512];
    char real_path[512];
    int imode; /* 0=env, 1=xi2, 2=xi3, 3=table */
    double va;
    int do_tail;
    StressTable st;
} ModeSpec;

static void parse_single_mode(ModeSpec *ms, const char *mode, const char *out_path, const char *tbl_path, int do_tail) {
    memset(ms, 0, sizeof(*ms));
    snprintf(ms->name, sizeof(ms->name), "%s", mode);
    snprintf(ms->mode_str, sizeof(ms->mode_str), "%s", mode);
    snprintf(ms->out_path, sizeof(ms->out_path), "%s", out_path);
    size_t oplen = strlen(out_path);
    if (oplen > 4 && strcmp(out_path + oplen - 4, ".dat") == 0) {
        snprintf(ms->real_path, sizeof(ms->real_path), "%.*s.real.dat", (int)(oplen - 4), out_path);
    } else {
        snprintf(ms->real_path, sizeof(ms->real_path), "%s.real.dat", out_path);
    }
    double cs = 1.0 / sqrt(3.0);
    ms->va = 1.0;
    ms->do_tail = do_tail;
    if (strcmp(mode, "envelope") == 0) ms->imode = 0;
    else if (strcmp(mode, "xi2_v1") == 0) { ms->imode = 1; ms->va = 1.0; }
    else if (strcmp(mode, "xi3_v1") == 0) { ms->imode = 2; ms->va = 1.0; }
    else if (strcmp(mode, "xi2_vcs") == 0) { ms->imode = 1; ms->va = cs; }
    else if (strcmp(mode, "xi3_vcs") == 0) { ms->imode = 2; ms->va = cs; }
    else if (strcmp(mode, "table") == 0) {
        ms->imode = 3;
        ms->st = load_and_build_table(tbl_path, do_tail);
    } else {
        fprintf(stderr, "Unknown mode: %s\n", mode); exit(1);
    }
}

static void parse_batch_spec(ModeSpec *ms, const char *prefix, const char *spec) {
    char buf[1024];
    snprintf(buf, sizeof(buf), "%s", spec);
    char *p1 = strchr(buf, ':');
    if (!p1) { fprintf(stderr, "Bad batch spec (need name:mode...): %s\n", spec); exit(1); }
    *p1 = '\0';
    const char *name = buf;
    char *rest = p1 + 1;
    char out_path[512];
    snprintf(out_path, sizeof(out_path), "%.350s_%.120s.dat", prefix, name);
    if (strncmp(rest, "table:", 6) == 0) {
        char *tpath = rest + 6;
        char *p2 = strrchr(tpath, ':');
        int do_tail = 1;
        if (p2) { *p2 = '\0'; do_tail = atoi(p2 + 1); }
        parse_single_mode(ms, "table", out_path, tpath, do_tail);
        snprintf(ms->name, sizeof(ms->name), "%.120s", name);
    } else {
        parse_single_mode(ms, rest, out_path, NULL, 0);
        snprintf(ms->name, sizeof(ms->name), "%.120s", name);
    }
}

int main(int argc, char **argv) {
    if (argc < 8) {
        fprintf(stderr, "Usage: %s L n_real n_omega n_k seed mode out_path [table_path] [do_tail]\n", argv[0]);
        fprintf(stderr, "   or: %s L n_real n_omega n_k seed batch out_prefix spec1 [spec2 ...]\n", argv[0]);
        return 1;
    }
    double L = atof(argv[1]);
    int n_real = atoi(argv[2]);
    int n_omega = atoi(argv[3]);
    int n_k_arg = atoi(argv[4]);
    uint64_t base_seed = strtoull(argv[5], NULL, 10);
    const char *mode_arg = argv[6];

    init_E1_table();

    int n_modes = 0;
    ModeSpec *modes = NULL;
    int dump_real = 0;
    if (strcmp(mode_arg, "batch") == 0) {
        const char *prefix = argv[7];
        n_modes = argc - 8;
        if (n_modes <= 0) { fprintf(stderr, "No batch specs given\n"); return 1; }
        modes = calloc((size_t)n_modes, sizeof(ModeSpec));
        for (int im = 0; im < n_modes; im++) {
            parse_batch_spec(&modes[im], prefix, argv[8 + im]);
        }
        dump_real = 1;
    } else {
        n_modes = 1;
        modes = calloc(1, sizeof(ModeSpec));
        const char *out_path = argv[7];
        const char *tbl_path = (argc > 8) ? argv[8] : NULL;
        int do_tail = (argc > 9) ? atoi(argv[9]) : 0;
        parse_single_mode(&modes[0], mode_arg, out_path, tbl_path, do_tail);
        dump_real = (argc > 10) ? atoi(argv[10]) : 0;
    }

    const int NF = 36;
    double wgrid[NF], log_w[NF], inv_w[NF];
    for (int i = 0; i < NF; i++) {
        wgrid[i] = 0.03 * pow(18.0 / 0.03, (double)i / (NF - 1)); /* [0.03, 18.0] */
        log_w[i] = log(wgrid[i]);
        inv_w[i] = 1.0 / wgrid[i];
    }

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

    int use_cube6 = (n_k_arg == -6);
    int n_k = use_cube6 ? 6 : n_k_arg;
    double *kx = malloc(n_k*sizeof(double)), *ky = malloc(n_k*sizeof(double)), *kz = malloc(n_k*sizeof(double));
    double *e1x = malloc(n_k*sizeof(double)), *e1y = malloc(n_k*sizeof(double)), *e1z = malloc(n_k*sizeof(double));
    double *e2x = malloc(n_k*sizeof(double)), *e2y = malloc(n_k*sizeof(double)), *e2z = malloc(n_k*sizeof(double));
    if (use_cube6) {
        double dirs[6][3] = {{1,0,0},{-1,0,0},{0,1,0},{0,-1,0},{0,0,1},{0,0,-1}};
        for (int m = 0; m < 6; m++) {
            kx[m]=dirs[m][0]; ky[m]=dirs[m][1]; kz[m]=dirs[m][2];
            double ax = (fabs(kz[m]) < 0.9) ? 0.0 : 1.0, ay = 0.0, az = (fabs(kz[m]) < 0.9) ? 1.0 : 0.0;
            double x1 = ay*kz[m] - az*ky[m], y1 = az*kx[m] - ax*kz[m], z1 = ax*ky[m] - ay*kx[m];
            double nm = sqrt(x1*x1 + y1*y1 + z1*z1);
            e1x[m]=x1/nm; e1y[m]=y1/nm; e1z[m]=z1/nm;
            e2x[m]=ky[m]*e1z[m]-kz[m]*e1y[m]; e2y[m]=kz[m]*e1x[m]-kx[m]*e1z[m]; e2z[m]=kx[m]*e1y[m]-ky[m]*e1x[m];
        }
    } else {
        for (int m = 0; m < n_k; m++) {
            double y = 1.0 - (2.0*m + 1.0) / n_k;
            double r = sqrt(fmax(0.0, 1.0 - y*y));
            double ph = golden * m + 0.5;
            kx[m] = r * cos(ph); ky[m] = r * sin(ph); kz[m] = y;
            double ax = (fabs(kz[m]) < 0.9) ? 0.0 : 1.0, ay = 0.0, az = (fabs(kz[m]) < 0.9) ? 1.0 : 0.0;
            double x1 = ay*kz[m] - az*ky[m], y1 = az*kx[m] - ax*kz[m], z1 = ax*ky[m] - ay*kx[m];
            double nm = sqrt(x1*x1 + y1*y1 + z1*z1);
            e1x[m]=x1/nm; e1y[m]=y1/nm; e1z[m]=z1/nm;
            e2x[m]=ky[m]*e1z[m]-kz[m]*e1y[m]; e2y[m]=kz[m]*e1x[m]-kx[m]*e1z[m]; e2z[m]=kx[m]*e1y[m]-ky[m]*e1x[m];
        }
    }

    double V = L * L * L;
    double *S_all = calloc((size_t)n_modes * n_real * NF, sizeof(double));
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

        size_t msize = (size_t)n_modes * NF;
        double *Cp_r = malloc(msize * sizeof(double));
        double *Cp_i = malloc(msize * sizeof(double));
        double *Cx_r = malloc(msize * sizeof(double));
        double *Cx_i = malloc(msize * sizeof(double));
        double *bp_r = malloc(msize * sizeof(double));
        double *bp_i = malloc(msize * sizeof(double));
        double *bx_r = malloc(msize * sizeof(double));
        double *bx_i = malloc(msize * sizeof(double));
        double *S_loc = calloc(msize, sizeof(double));

        for (int ik = 0; ik < n_k; ik++) {
            memset(Cp_r, 0, msize * sizeof(double));
            memset(Cp_i, 0, msize * sizeof(double));
            memset(Cx_r, 0, msize * sizeof(double));
            memset(Cx_i, 0, msize * sizeof(double));
            double kxv = kx[ik], kyv = ky[ik], kzv = kz[ik];
            double a1x = e1x[ik], a1y = e1y[ik], a1z = e1z[ik];
            double a2x = e2x[ik], a2y = e2y[ik], a2z = e2z[ik];

            for (int j = 0; j < nb; j++) {
                memset(bp_r, 0, msize * sizeof(double));
                memset(bp_i, 0, msize * sizeof(double));
                memset(bx_r, 0, msize * sizeof(double));
                memset(bx_i, 0, msize * sizeof(double));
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
                    double inv_omc = (omc > 1e-12) ? (1.0 / omc) : 1e12;
                    double omc_Rc = omc * Rc;
                    double log_Rc = log(fmax(Rc, 1e-30));
                    double log_omc_Rc = log(fmax(omc_Rc, 1e-30));
                    double invcs_m_c = sqrt(3.0) - cth;
                    double inv_cs_va = sqrt(3.0) / invcs_m_c; /* 1 / (cs * (1/cs - cth)) */
                    double log_cs_Rc = log(fmax(invcs_m_c * Rc, 1e-30));
                    double pc = 0.5 * (cth + 1.0) * (TAB_NC - 1);
                    int ic = (int)pc; if (ic < 0) ic = 0; if (ic >= TAB_NC - 1) ic = TAB_NC - 2;
                    double fc = pc - ic;

                    for (int iw = 0; iw < NF; iw++) {
                        double w = wgrid[iw], iw_inv = inv_w[iw];
                        double aR = w * omc_Rc;
                        double s_aR, c_aR;
                        sincos(aR, &s_aR, &c_aR);
                        double pre_r, pre_i;
                        int_pre_cs(iw_inv * inv_omc, Rc, aR, c_aR, s_aR, &pre_r, &pre_i);

                        for (int im = 0; im < n_modes; im++) {
                            double Ir = pre_r, Ii = pre_i;
                            int mtype = modes[im].imode;
                            if (mtype == 1) {
                                double va = modes[im].va;
                                double invp;
                                if (va > 0.9) {
                                    double p = w * omc;
                                    invp = (p > 1e-6) ? (iw_inv * inv_omc) : 1e6;
                                } else {
                                    invp = iw_inv * inv_cs_va;
                                }
                                Ir += R3 * (-s_aR * invp);
                                Ii += R3 * ( c_aR * invp);
                            } else if (mtype == 2) {
                                double va = modes[im].va;
                                double y, ly;
                                if (va > 0.9) {
                                    y = aR; ly = log_w[iw] + log_omc_Rc;
                                } else {
                                    y = w * invcs_m_c * Rc; ly = log_w[iw] + log_cs_Rc;
                                }
                                double dr, di;
                                eval_D_xi3(y, ly, &dr, &di);
                                double scale = R4 / va;
                                Ir += scale * (c_aR * dr - s_aR * di);
                                Ii += scale * (c_aR * di + s_aR * dr);
                            } else if (mtype == 3) {
                                double er, ei;
                                eval_post_table_cs(&modes[im].st, w * Rc, log_w[iw] + log_Rc, cth, ic, fc, c_aR, s_aR, &er, &ei);
                                Ir += R4 * er;
                                Ii += R4 * ei;
                            }
                            size_t idx = (size_t)im * NF + iw;
                            bp_r[idx] += gp * Ir; bp_i[idx] += gp * Ii;
                            bx_r[idx] += gx * Ir; bx_i[idx] += gx * Ii;
                        }
                    }
                }
                double base_t = b[j].t - (kxv*b[j].x + kyv*b[j].y + kzv*b[j].z);
                for (int iw = 0; iw < NF; iw++) {
                    double bph = wgrid[iw] * base_t;
                    double sb, cb;
                    sincos(bph, &sb, &cb);
                    for (int im = 0; im < n_modes; im++) {
                        size_t idx = (size_t)im * NF + iw;
                        Cp_r[idx] += cb*bp_r[idx] - sb*bp_i[idx];
                        Cp_i[idx] += cb*bp_i[idx] + sb*bp_r[idx];
                        Cx_r[idx] += cb*bx_r[idx] - sb*bx_i[idx];
                        Cx_i[idx] += cb*bx_i[idx] + sb*bx_r[idx];
                    }
                }
            }
            for (size_t idx = 0; idx < msize; idx++) {
                S_loc[idx] += Cp_r[idx]*Cp_r[idx] + Cp_i[idx]*Cp_i[idx] + Cx_r[idx]*Cx_r[idx] + Cx_i[idx]*Cx_i[idx];
            }
        }

        double pref = (1.0 / (36.0 * M_PI * M_PI)) * (1.5 / (V * n_k));
        for (int im = 0; im < n_modes; im++) {
            for (int iw = 0; iw < NF; iw++) {
                double w = wgrid[iw];
                S_all[((size_t)im * n_real + ir) * NF + iw] = w*w*w * pref * S_loc[(size_t)im * NF + iw];
            }
        }
        free(Cp_r); free(Cp_i); free(Cx_r); free(Cx_i);
        free(bp_r); free(bp_i); free(bx_r); free(bx_i); free(S_loc);
        free(Rc_tab); free(b);
    }

    for (int im = 0; im < n_modes; im++) {
        double mean_arr[NF], I_eff = 0.0;
        for (int iw = 0; iw < NF; iw++) {
            double mean = 0.0;
            for (int ir = 0; ir < n_real; ir++) mean += S_all[((size_t)im * n_real + ir) * NF + iw];
            mean_arr[iw] = mean / n_real;
        }
        for (int iw = 0; iw < NF - 1; iw++) {
            I_eff += 0.5*(mean_arr[iw] + mean_arr[iw+1]) * log(wgrid[iw+1]/wgrid[iw]);
        }
        FILE *fp = fopen(modes[im].out_path, "w");
        fprintf(fp, "# mode=%s name=%s L=%.4f V=%.2f n_real=%d n_omega=%d n_k=%d kgrid=%s seed=%llu mean_Nb=%.2f mean_Rc=%.4f R_eff3=%.4f I_eff=%.6e tail=%d\n",
                modes[im].mode_str, modes[im].name, L, V, n_real, n_omega, n_k, use_cube6 ? "cube6" : "fib",
                (unsigned long long)base_seed, sum_nb/n_real, sum_Rc/sum_cnt, pow(sum_Rc3/sum_cnt, 1.0/3.0), I_eff, modes[im].do_tail);
        fprintf(fp, "# w S_mean S_std S_sem\n");
        for (int iw = 0; iw < NF; iw++) {
            double m2 = 0.0;
            for (int ir = 0; ir < n_real; ir++) {
                double d = S_all[((size_t)im * n_real + ir) * NF + iw] - mean_arr[iw];
                m2 += d*d;
            }
            double sd = (n_real > 1) ? sqrt(m2 / (n_real - 1)) : 0.0;
            fprintf(fp, "%.8g %.8e %.8e %.8e\n", wgrid[iw], mean_arr[iw], sd, sd / sqrt(n_real));
        }
        fclose(fp);
        if (dump_real) {
            FILE *fr = fopen(modes[im].real_path, "w");
            fprintf(fr, "# per-realization S(w): rows=n_real(%d), cols=NF(%d)\n# w:", n_real, NF);
            for (int iw = 0; iw < NF; iw++) fprintf(fr, " %.8g", wgrid[iw]);
            fprintf(fr, "\n");
            for (int ir = 0; ir < n_real; ir++) {
                for (int iw = 0; iw < NF; iw++) {
                    fprintf(fr, "%s%.8e", iw ? " " : "", S_all[((size_t)im * n_real + ir) * NF + iw]);
                }
                fprintf(fr, "\n");
            }
            fclose(fr);
        }
        fprintf(stderr, "mc_gw done: %s mode=%s Nb=%.1f Rc=%.3f I_eff=%.5e\n",
                modes[im].out_path, modes[im].mode_str, sum_nb/n_real, sum_Rc/sum_cnt, I_eff);
    }

    for (int im = 0; im < n_modes; im++) {
        if (modes[im].imode == 3) {
            free(modes[im].st.tau); free(modes[im].st.Rhat); free(modes[im].st.Ihat);
            free(modes[im].st.tab_re); free(modes[im].st.tab_im);
        }
    }
    free(modes); free(S_all); free(snx); free(sny); free(snz);
    free(kx); free(ky); free(kz);
    free(e1x); free(e1y); free(e1z); free(e2x); free(e2y); free(e2z);
    return 0;
}
