/*
 * aqs_x1.c - Fast 2D/3D AQS first-plastic-event strain threshold simulator
 *
 * Supports:
 *   DIM=2 or DIM=3 (compile-time -DDIM=2 or -DDIM=3)
 *   pot=0: IPL (r^-12, polydisperse P(s)~s^-3, s_min/s_max=0.45, non-add eps=0.2,
 *               C2-smooth polynomial cutoff at r_c = 1.25 * s_ij; ref arXiv:1806.09134)
 *   pot=1: LJ_SMOOTH (Kob-Andersen binary LJ with C2-smooth cutoff r_c = 2.5 * s_ij;
 *                     2D: 65:35 rho=1.2, 3D: 80:20 rho=1.2)
 *   pot=2: LJ_FS (Kob-Andersen binary LJ, force-shifted C1 cutoff r_c = 2.5 * s_ij;
 *                 ref Toxvaerd-Dyre / Shang-Guan-Barrat arXiv:1908.08820)
 *   pot=3: HARM (polydisperse harmonic repulsive spheres u=0.5*(1-r/s)^2,
 *                same P(s) & non-add eps=0.2, rho set via --rho)
 *   pot=4: HERTZ (polydisperse Hertzian repulsive spheres u=0.4*(1-r/s)^2.5,
 *                 same P(s) & non-add eps=0.2, rho set via --rho)
 *   pot=5: IPL_ADD (additive polydisperse r^-12, no non-additivity)
 *
 * Preparation:
 *   - Swap MC + displacement MC (for pot=0,3,4,5) or displacement MC / NVT Langevin MD (for pot=1,2)
 *   - FIRE2 quench from T_p followed by L-BFGS polish to max|F| < ftol (default 1e-11)
 *
 * First-event detection:
 *   - Adaptive forward AQS continuation from gamma=0 with Lees-Edwards PBC
 *   - Non-affine predictor extrapolation
 *   - Multi-trigger detection: dissipated work, negative stress change, max non-affine
 *     displacement jump, and periodic return-to-gamma_k irreversibility test
 *   - Bisection pinpointing of x1 using return-to-gamma_lo irreversibility check
 *   - Output per sample: x1, e_is, press, sig0, dU_drop, dsig_drop, dr_max, dr_l2,
 *     pr_inv (= N*PR), irrev0_dU, irrev0_dr, n_steps, mc_acc, swap_acc,
 *     and optional eig/fold profile (--eig-check)
 *
 * Compile:
 *   gcc -O3 -march=native -DDIM=2 aqs_x1.c -lm -o aqs_x1_2d
 *   gcc -O3 -march=native -DDIM=3 aqs_x1.c -lm -o aqs_x1_3d
 */

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>

#ifndef DIM
#define DIM 2
#endif

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* Deterministic xoshiro256** PRNG */
static uint64_t rng_s[4];

static inline uint64_t rotl(const uint64_t x, int k) {
    return (x << k) | (x >> (64 - k));
}

static uint64_t splitmix64(uint64_t *x) {
    uint64_t z = (*x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

static void rng_seed(uint64_t seed) {
    uint64_t x = seed + 0x123456789abcdef0ULL;
    for (int i = 0; i < 4; i++) rng_s[i] = splitmix64(&x);
}

static inline uint64_t rng_u64(void) {
    const uint64_t res = rotl(rng_s[1] * 5, 7) * 9;
    const uint64_t t = rng_s[1] << 17;
    rng_s[2] ^= rng_s[0];
    rng_s[3] ^= rng_s[1];
    rng_s[1] ^= rng_s[2];
    rng_s[0] ^= rng_s[3];
    rng_s[2] ^= t;
    rng_s[3] = rotl(rng_s[3], 45);
    return res;
}

static inline double rng_u01(void) {
    return (rng_u64() >> 11) * (1.0 / 9007199254740992.0);
}

static double rng_gauss(void) {
    static int has = 0;
    static double spare = 0.0;
    if (has) { has = 0; return spare; }
    double u, v, s;
    do {
        u = 2.0 * rng_u01() - 1.0;
        v = 2.0 * rng_u01() - 1.0;
        s = u * u + v * v;
    } while (s >= 1.0 || s == 0.0);
    double m = sqrt(-2.0 * log(s) / s);
    spare = v * m;
    has = 1;
    return u * m;
}

/* Global simulation parameters */
typedef struct {
    int N;
    int pot;          /* 0=IPL, 1=LJ_SMOOTH, 2=LJ_FS, 3=HARM, 4=HERTZ, 5=IPL_ADD */
    double rho;
    double L, invL, V;
    double Tp;
    int mc_sweeps;
    int swap_mode;    /* 0=off, 1=20% swap */
    int use_md;       /* 1=Langevin NVT equilibration */
    double md_dt;
    int md_steps;
    double ftol;
    double h0;        /* initial strain step */
    double x_est;     /* expected scale (used for h_min etc.) */
    double h_min;
    double x_max;
    double back_tol_dr;
    double back_tol_dU;
    int check_every;  /* periodic return-to-gamma_k check interval */
    double eps_nonadd;
    double rc_factor;
    double max_gamma_cell;
    double max_rc;
    double max_sig;
    int use_cell;
    int eig_check;
    int both_dirs;
    int self_test;
    int samples;
    int seed_base;
    int lbfgs_m;
    int fire_max;
    int lbfgs_max;
    int dump_hist_bins;
    int zero_sig0;    /* optional: relax box tilt gamma to sig_xy = 0 before starting */
    double g_off;
    int mc_disp_init;
    double diag_dU_work;
    double btol_rel;
    int eig_k;
    int print_mode;
    int mc_fast;      /* 1=Verlet-list fast Swap+Disp MC at gamma=0 */
    int pre_eq;       /* 0=none, 1=hot pre-equilibration, 2=cold-start check */
    double dsig_max;  /* 0=unrestricted swap, >0=cap |si-sj|<=dsig_max */
    int eq_diag;      /* 1=output equilibration trajectory (e_liq, e_is, Fs) */
} Params;

/* Potential constants for IPL (r_c = 1.25 * s) and LJ (r_c = 2.5 * s) */
static double ipl_xc, ipl_c0, ipl_c2, ipl_c4;
static double lj_xc, lj_c0, lj_c2, lj_c4, lj_uc, lj_fc;
/* Binary KA params */
static double ka_sig[2][2] = {{1.0, 0.8}, {0.8, 0.88}};
static double ka_eps[2][2] = {{1.0, 1.5}, {1.5, 0.5}};
static double ka_frac_A = (DIM == 2) ? 0.65 : 0.80;

static void init_pot_consts(const Params *p) {
    /* IPL: u(x) = x^-12 + c0 + c2*x^2 + c4*x^4 */
    double xc = p->rc_factor;
    ipl_xc = xc;
    double xm2 = 1.0 / (xc * xc);
    double xm12 = xm2*xm2*xm2*xm2*xm2*xm2;
    double xm14 = xm12 * xm2;
    double xm16 = xm14 * xm2;
    ipl_c4 = -21.0 * xm16;
    ipl_c2 =  48.0 * xm14;
    ipl_c0 = -28.0 * xm12;

    /* LJ: u(x) = 4*(x^-12 - x^-6) + c0 + c2*x^2 + c4*x^4
     * Let a(x) = 4*(x^-12 - x^-6)
     * a'(x) = 4*(-12 x^-13 + 6 x^-7)
     * a''(x) = 4*(156 x^-14 - 42 x^-8)
     * 2 c2 + 4 c4 xc^2 = -a'(xc)/xc = 4*(12 xc^-14 - 6 xc^-8)
     * 2 c2 + 12 c4 xc^2 = -a''(xc) = 4*(-156 xc^-14 + 42 xc^-8)
     * => 8 c4 xc^2 = 4*(-168 xc^-14 + 48 xc^-8) => c4 = -84 xc^-16 + 24 xc^-10
     * => 2 c2 = 4*(12 xc^-14 - 6 xc^-8) - 4 c4 xc^2 = 4*(96 xc^-14 - 30 xc^-8) => c2 = 192 xc^-14 - 60 xc^-8
     * => c0 = -a(xc) - c2 xc^2 - c4 xc^4 = -4*(xc^-12 - xc^-6) - (192-84) xc^-12 - (-60+24) xc^-6
     *       = -112 xc^-12 + 40 xc^-6
     */
    double lxc = (p->pot == 1 || p->pot == 2) ? p->rc_factor : 2.5;
    lj_xc = lxc;
    double lm2 = 1.0 / (lxc * lxc);
    double lm6 = lm2 * lm2 * lm2;
    double lm8 = lm6 * lm2;
    double lm10 = lm8 * lm2;
    double lm12 = lm6 * lm6;
    double lm14 = lm12 * lm2;
    double lm16 = lm14 * lm2;
    lj_c4 = -84.0 * lm16 + 24.0 * lm10;
    lj_c2 = 192.0 * lm14 - 60.0 * lm8;
    lj_c0 = -112.0 * lm12 + 40.0 * lm6;

    /* Force-shifted LJ: u_fs(x) = a(x) - a(xc) - (x - xc)*a'(xc) */
    lj_uc = 4.0 * (lm12 - lm6);
    lj_fc = 4.0 * (-12.0 * lm12 + 6.0 * lm6) / lxc; /* a'(xc) */
}

/* Pair interaction: given r^2, sig_ij, eps_ij, returns u, sets fp = (du/dr)/r */
static inline double pair_eval(int pot, double r2, double sig, double eps, double *fp_out) {
    double rc;
    if (pot == 0 || pot == 5) {
        rc = ipl_xc * sig;
        if (r2 >= rc * rc) { *fp_out = 0.0; return 0.0; }
        double is2 = 1.0 / (sig * sig);
        double x2 = r2 * is2;
        double ix2 = 1.0 / x2;
        double ix6 = ix2 * ix2 * ix2;
        double ix12 = ix6 * ix6;
        double u = ix12 + ipl_c0 + ipl_c2 * x2 + ipl_c4 * x2 * x2;
        /* (du/dr)/r = (2/s^2) * du/d(x^2) = (2/s^2) * (-6 ix14 + c2 + 2 c4 x2) */
        *fp_out = (2.0 * is2) * (-6.0 * ix12 * ix2 + ipl_c2 + 2.0 * ipl_c4 * x2);
        return u;
    } else if (pot == 1) {
        rc = lj_xc * sig;
        if (r2 >= rc * rc) { *fp_out = 0.0; return 0.0; }
        double is2 = 1.0 / (sig * sig);
        double x2 = r2 * is2;
        double ix2 = 1.0 / x2;
        double ix6 = ix2 * ix2 * ix2;
        double ix12 = ix6 * ix6;
        double u = eps * (4.0 * (ix12 - ix6) + lj_c0 + lj_c2 * x2 + lj_c4 * x2 * x2);
        *fp_out = (2.0 * eps * is2) * (4.0 * (-6.0 * ix12 + 3.0 * ix6) * ix2 + lj_c2 + 2.0 * lj_c4 * x2);
        return u;
    } else if (pot == 2) {
        rc = lj_xc * sig;
        if (r2 >= rc * rc) { *fp_out = 0.0; return 0.0; }
        double r = sqrt(r2);
        double x = r / sig;
        double ix = 1.0 / x;
        double ix2 = ix * ix;
        double ix6 = ix2 * ix2 * ix2;
        double ix12 = ix6 * ix6;
        double u = eps * (4.0 * (ix12 - ix6) - lj_uc - (x - lj_xc) * lj_fc);
        double dudx = 4.0 * (-12.0 * ix12 + 6.0 * ix6) * ix - lj_fc;
        *fp_out = eps * dudx / (sig * r);
        return u;
    } else if (pot == 3) {
        if (r2 >= sig * sig) { *fp_out = 0.0; return 0.0; }
        double r = sqrt(r2);
        double is = 1.0 / sig;
        double d = 1.0 - r * is;
        *fp_out = -d * is / r;
        return 0.5 * d * d;
    } else { /* pot == 4: Hertzian */
        if (r2 >= sig * sig) { *fp_out = 0.0; return 0.0; }
        double r = sqrt(r2);
        double is = 1.0 / sig;
        double d = 1.0 - r * is;
        double sd = sqrt(d);
        *fp_out = -d * sd * is / r;
        return 0.4 * d * d * sd;
    }
}

/* Also second derivative d^2u/dr^2 for exact Hessian */
static inline void pair_eval_2(int pot, double r2, double sig, double eps,
                               double *u_out, double *du_r, double *d2u) {
    double rc;
    if (pot == 0 || pot == 5) {
        rc = ipl_xc * sig;
        if (r2 >= rc * rc) { *u_out = 0; *du_r = 0; *d2u = 0; return; }
        double is2 = 1.0 / (sig * sig);
        double x2 = r2 * is2;
        double ix2 = 1.0 / x2;
        double ix6 = ix2 * ix2 * ix2;
        double ix12 = ix6 * ix6;
        double ix14 = ix12 * ix2;
        *u_out = ix12 + ipl_c0 + ipl_c2 * x2 + ipl_c4 * x2 * x2;
        *du_r = (2.0 * is2) * (-6.0 * ix14 + ipl_c2 + 2.0 * ipl_c4 * x2);
        *d2u = is2 * (156.0 * ix14 + 2.0 * ipl_c2 + 12.0 * ipl_c4 * x2);
    } else if (pot == 1) {
        rc = lj_xc * sig;
        if (r2 >= rc * rc) { *u_out = 0; *du_r = 0; *d2u = 0; return; }
        double is2 = 1.0 / (sig * sig);
        double x2 = r2 * is2;
        double ix2 = 1.0 / x2;
        double ix6 = ix2 * ix2 * ix2;
        double ix8 = ix6 * ix2;
        double ix12 = ix6 * ix6;
        double ix14 = ix12 * ix2;
        *u_out = eps * (4.0 * (ix12 - ix6) + lj_c0 + lj_c2 * x2 + lj_c4 * x2 * x2);
        *du_r = (2.0 * eps * is2) * (4.0 * (-6.0 * ix14 + 3.0 * ix8) + lj_c2 + 2.0 * lj_c4 * x2);
        *d2u = (eps * is2) * (4.0 * (156.0 * ix14 - 42.0 * ix8) + 2.0 * lj_c2 + 12.0 * lj_c4 * x2);
    } else if (pot == 2) {
        rc = lj_xc * sig;
        if (r2 >= rc * rc) { *u_out = 0; *du_r = 0; *d2u = 0; return; }
        double r = sqrt(r2);
        double x = r / sig;
        double ix = 1.0 / x;
        double ix2 = ix * ix;
        double ix6 = ix2 * ix2 * ix2;
        double ix8 = ix6 * ix2;
        double ix12 = ix6 * ix6;
        double ix14 = ix12 * ix2;
        *u_out = eps * (4.0 * (ix12 - ix6) - lj_uc - (x - lj_xc) * lj_fc);
        double dudx = 4.0 * (-12.0 * ix12 + 6.0 * ix6) * ix - lj_fc;
        *du_r = eps * dudx / (sig * r);
        *d2u = eps * (4.0 * (156.0 * ix14 - 42.0 * ix8)) / (sig * sig);
    } else if (pot == 3) {
        if (r2 >= sig * sig) { *u_out = 0; *du_r = 0; *d2u = 0; return; }
        double r = sqrt(r2);
        double is = 1.0 / sig;
        double d = 1.0 - r * is;
        *u_out = 0.5 * d * d;
        *du_r = -d * is / r;
        *d2u = is * is;
    } else {
        if (r2 >= sig * sig) { *u_out = 0; *du_r = 0; *d2u = 0; return; }
        double r = sqrt(r2);
        double is = 1.0 / sig;
        double d = 1.0 - r * is;
        double sd = sqrt(d);
        *u_out = 0.4 * d * d * sd;
        *du_r = -d * sd * is / r;
        *d2u = 1.5 * sd * is * is;
    }
}

/* Third derivative d^3u/dr^3 for cubic mode calculation */
static inline double pair_d3u(int pot, double r2, double sig, double eps) {
    if (pot == 0 || pot == 5) {
        double rc = ipl_xc * sig;
        if (r2 >= rc * rc) return 0.0;
        double is = 1.0 / sig;
        double x = sqrt(r2) * is;
        double ix = 1.0 / x;
        double ix2 = ix * ix;
        double ix6 = ix2 * ix2 * ix2;
        double ix15 = ix6 * ix6 * ix2 * ix;
        return (is*is*is) * (-2184.0 * ix15 + 24.0 * ipl_c4 * x);
    } else if (pot == 1) {
        double rc = lj_xc * sig;
        if (r2 >= rc * rc) return 0.0;
        double is = 1.0 / sig;
        double x = sqrt(r2) * is;
        double ix = 1.0 / x;
        double ix2 = ix * ix;
        double ix6 = ix2 * ix2 * ix2;
        double ix9 = ix6 * ix2 * ix;
        double ix15 = ix6 * ix9;
        return eps * (is*is*is) * (4.0 * (-2184.0 * ix15 + 336.0 * ix9) + 24.0 * lj_c4 * x);
    } else if (pot == 2) {
        double rc = lj_xc * sig;
        if (r2 >= rc * rc) return 0.0;
        double is = 1.0 / sig;
        double x = sqrt(r2) * is;
        double ix = 1.0 / x;
        double ix2 = ix * ix;
        double ix6 = ix2 * ix2 * ix2;
        double ix9 = ix6 * ix2 * ix;
        double ix15 = ix6 * ix9;
        return eps * (is*is*is) * (4.0 * (-2184.0 * ix15 + 336.0 * ix9));
    } else if (pot == 3) {
        return 0.0;
    } else {
        if (r2 >= sig * sig) return 0.0;
        double is = 1.0 / sig;
        double d = 1.0 - sqrt(r2) * is;
        return -0.75 / sqrt(d) * is * is * is;
    }
}

/* State and cell list */
typedef struct {
    int N;
    double *r;      /* DIM * N */
    double *f;      /* DIM * N */
    double *sig;    /* N (diameters for polydisperse) */
    int *type;      /* N (0 or 1 for binary) */
    double gamma;
    double U;
    double sxy;     /* shear stress (1/V) dU/dgamma */
    double press;   /* pressure */
    double muA;     /* Born shear modulus */
    /* Cell list in sheared coordinates s_x = (x - gamma*y)/L, s_y = y/L */
    int nc;
    int ncells;
    int *head;
    int *next;
    /* Sparse neighbor/pair cache for fast Hessian-vec / L-BFGS */
    int npairs;
    int pair_cap;
    int *pi, *pj;
    double *p_sig, *p_eps;
    double *p_dr;   /* DIM * npairs */
    double *p_r2;
    double *p_du_r;
    double *p_d2u;
    int *p_sy;
    double *p_d3u;
    /* Fast Verlet neighbor list (j > i) */
    int nl_valid;
    int nl_np;
    int nl_cap;
    int *nl_i, *nl_j;
    double *nl_sig, *nl_eps, *nl_rc2;
    double *nl_rref;
    double nl_gamma_ref;
    double nl_skin;
    /* Preallocated L-BFGS workspace */
    int lbfgs_m_alloc;
    double *lb_S, *lb_Y, *lb_rho, *lb_a, *lb_q, *lb_d, *lb_r0, *lb_g0;
    /* Profiling counters */
    long n_fcalls;
    long n_nl_builds;
    long n_fire_fb;
    long n_lbfgs_it;
    /* Temp buffers for minimizers */
    double *v;
    double *r_save, *r_prev, *r_lo, *r_mid, *r_hi, *r_back, *r_tmp, *dr_na;
    double *f_tmp;
} State;

static void state_alloc(State *s, int N) {
    memset(s, 0, sizeof(*s));
    s->N = N;
    s->r = (double*)calloc((size_t)DIM * N, sizeof(double));
    s->f = (double*)calloc((size_t)DIM * N, sizeof(double));
    s->sig = (double*)calloc(N, sizeof(double));
    s->type = (int*)calloc(N, sizeof(int));
    s->v = (double*)calloc((size_t)DIM * N, sizeof(double));
    s->r_save = (double*)calloc((size_t)DIM * N, sizeof(double));
    s->r_prev = (double*)calloc((size_t)DIM * N, sizeof(double));
    s->r_lo = (double*)calloc((size_t)DIM * N, sizeof(double));
    s->r_mid = (double*)calloc((size_t)DIM * N, sizeof(double));
    s->r_hi = (double*)calloc((size_t)DIM * N, sizeof(double));
    s->r_back = (double*)calloc((size_t)DIM * N, sizeof(double));
    s->r_tmp = (double*)calloc((size_t)DIM * N, sizeof(double));
    s->dr_na = (double*)calloc((size_t)DIM * N, sizeof(double));
    s->f_tmp = (double*)calloc((size_t)DIM * N, sizeof(double));
    s->next = (int*)calloc(N, sizeof(int));
}

static void state_free(State *s) {
    free(s->r); free(s->f); free(s->sig); free(s->type); free(s->v);
    free(s->r_save); free(s->r_prev); free(s->r_lo); free(s->r_mid);
    free(s->r_hi); free(s->r_back); free(s->r_tmp); free(s->dr_na); free(s->f_tmp);
    free(s->head); free(s->next);
    free(s->pi); free(s->pj); free(s->p_sig); free(s->p_eps);
    free(s->p_dr); free(s->p_r2); free(s->p_du_r); free(s->p_d2u); free(s->p_d3u);
    free(s->p_sy);
    free(s->nl_i); free(s->nl_j); free(s->nl_sig); free(s->nl_eps); free(s->nl_rc2); free(s->nl_rref);
    free(s->lb_S); free(s->lb_Y); free(s->lb_rho); free(s->lb_a);
    free(s->lb_q); free(s->lb_d); free(s->lb_r0); free(s->lb_g0);
}

static void setup_cells(State *s, Params *p) {
    double rc_eff = p->max_rc * (1.0 + p->max_gamma_cell);
    int nc = (int)floor(p->L / rc_eff);
    if (nc < 3) {
        p->use_cell = 0;
        s->nc = 1;
        s->ncells = 1;
        free(s->head);
        s->head = (int*)malloc(sizeof(int));
    } else {
        p->use_cell = 1;
        s->nc = nc;
#if DIM == 2
        s->ncells = nc * nc;
#else
        s->ncells = nc * nc * nc;
#endif
        free(s->head);
        s->head = (int*)malloc((size_t)s->ncells * sizeof(int));
    }
    (void)0;
}

static inline void pair_params(const Params *p, const State *s, int i, int j,
                               double *sig_ij, double *eps_ij) {
    if (p->pot == 1 || p->pot == 2) {
        int ti = s->type[i], tj = s->type[j];
        *sig_ij = ka_sig[ti][tj];
        *eps_ij = ka_eps[ti][tj];
    } else {
        double si = s->sig[i], sj = s->sig[j];
        *sig_ij = 0.5 * (si + sj) * (1.0 - p->eps_nonadd * fabs(si - sj));
        *eps_ij = 1.0;
    }
}

/* Wrap coordinates into Lees-Edwards primary cell [0, L)^DIM */
static inline void wrap_pos(double *r, double L, double invL, double gamma) {
    double sy = floor(r[1] * invL);
    r[1] -= sy * L;
    r[0] -= sy * gamma * L;
    r[0] -= floor(r[0] * invL) * L;
#if DIM == 3
    r[2] -= floor(r[2] * invL) * L;
#endif
}

/* Minimum image displacement r_j - r_i under Lees-Edwards PBC */
static inline void min_image(const double *ri, const double *rj,
                             double L, double invL, double gamma, double *dr) {
    double dy = rj[1] - ri[1];
    double sy = rint(dy * invL);
    dy -= sy * L;
    double dx = rj[0] - ri[0] - sy * gamma * L;
    dx -= rint(dx * invL) * L;
    dr[0] = dx;
    dr[1] = dy;
#if DIM == 3
    double dz = rj[2] - ri[2];
    dz -= rint(dz * invL) * L;
    dr[2] = dz;
#endif
}

static inline int cell_idx(const double *ri, const Params *p, const State *s, double gamma) {
    double L = p->L, invL = p->invL;
    int nc = s->nc;
    double y = ri[1] - floor(ri[1] * invL) * L;
    double sx = (ri[0] - gamma * y) * invL;
    sx -= floor(sx);
    double sy = y * invL;
    int cx = (int)(sx * nc);
    int cy = (int)(sy * nc);
    if (cx >= nc) cx = nc - 1;
    if (cx < 0) cx = 0;
    if (cy >= nc) cy = nc - 1;
    if (cy < 0) cy = 0;
#if DIM == 2
    return cy * nc + cx;
#else
    double sz = ri[2] * invL;
    sz -= floor(sz);
    int cz = (int)(sz * nc);
    if (cz >= nc) cz = nc - 1;
    if (cz < 0) cz = 0;
    return (cz * nc + cy) * nc + cx;
#endif
}

static void build_cells(State *s, const Params *p) {
    if (!p->use_cell) return;
    int ncells = s->ncells, N = s->N;
    double gamma = s->gamma;
    for (int c = 0; c < ncells; c++) s->head[c] = -1;
    for (int i = 0; i < N; i++) {
        int c = cell_idx(&s->r[DIM * i], p, s, gamma);
        s->next[i] = s->head[c];
        s->head[c] = i;
    }
}

/* Fast Verlet neighbor list builder (exact for Lees-Edwards PBC) */
static void build_verlet(State *s, const Params *p) {
    int N = s->N;
    double L = p->L, invL = p->invL, gamma = s->gamma;
    double skin = s->nl_skin;
    double rlist = p->max_rc + skin;
    double rlist2 = rlist * rlist;
    if (!s->nl_rref) s->nl_rref = (double*)malloc((size_t)DIM * N * sizeof(double));
    /* Do NOT mutate s->r here (preserves unwrapped differences in L-BFGS!). */
    memcpy(s->nl_rref, s->r, (size_t)DIM * N * sizeof(double));
    s->nl_gamma_ref = gamma;
    s->nl_np = 0;
    if (s->nl_cap == 0) {
        int cap = N * ((DIM == 2) ? 20 : 60);
        if (cap < 512) cap = 512;
        s->nl_cap = cap;
        s->nl_i = (int*)malloc(cap * sizeof(int));
        s->nl_j = (int*)malloc(cap * sizeof(int));
        s->nl_sig = (double*)malloc(cap * sizeof(double));
        s->nl_eps = (double*)malloc(cap * sizeof(double));
        s->nl_rc2 = (double*)malloc(cap * sizeof(double));
    }

    int use_nl_cell = 0;
    int nc = 0;
    double rc_eff = rlist * (1.0 + fabs(gamma) + 0.05);
    if ((int)floor(L / rc_eff) >= 3) {
        use_nl_cell = 1;
        nc = (int)floor(L / rc_eff);
        int ncells = (DIM == 2) ? nc * nc : nc * nc * nc;
        if (ncells != s->ncells) {
            s->nc = nc;
            s->ncells = ncells;
            free(s->head);
            s->head = (int*)malloc((size_t)ncells * sizeof(int));
        }
        for (int c = 0; c < ncells; c++) s->head[c] = -1;
        for (int i = 0; i < N; i++) {
            double ri_w[DIM];
            for (int d = 0; d < DIM; d++) ri_w[d] = s->r[DIM*i + d];
            wrap_pos(ri_w, L, invL, gamma);
            double y = ri_w[1];
            double sx = (ri_w[0] - gamma * y) * invL; sx -= floor(sx);
            double sy = y * invL;
            int cx = (int)(sx * nc); if (cx >= nc) cx = nc - 1;
            if (cx < 0) cx = 0;
            int cy = (int)(sy * nc); if (cy >= nc) cy = nc - 1;
            if (cy < 0) cy = 0;
#if DIM == 2
            int c = cy * nc + cx;
#else
            double sz = ri_w[2] * invL; sz -= floor(sz);
            int cz = (int)(sz * nc); if (cz >= nc) cz = nc - 1;
            if (cz < 0) cz = 0;
            int c = (cz * nc + cy) * nc + cx;
#endif
            s->next[i] = s->head[c];
            s->head[c] = i;
        }
    }

    double rc_fac = (p->pot == 3 || p->pot == 4) ? 1.0 : p->rc_factor;
    if (!use_nl_cell) {
        for (int i = 0; i < N; i++) {
            const double *ri = &s->r[DIM*i];
            for (int j = i + 1; j < N; j++) {
                double dr[DIM];
                min_image(ri, &s->r[DIM*j], L, invL, gamma, dr);
                double r2 = dr[0]*dr[0] + dr[1]*dr[1];
#if DIM == 3
                r2 += dr[2]*dr[2];
#endif
                if (r2 >= rlist2) continue;
                double sig, eps;
                pair_params(p, s, i, j, &sig, &eps);
                double rc_ij = rc_fac * sig + skin;
                if (r2 >= rc_ij * rc_ij) continue;
                if (s->nl_np >= s->nl_cap) {
                    int ncap = s->nl_cap * 2;
                    s->nl_i = (int*)realloc(s->nl_i, ncap * sizeof(int));
                    s->nl_j = (int*)realloc(s->nl_j, ncap * sizeof(int));
                    s->nl_sig = (double*)realloc(s->nl_sig, ncap * sizeof(double));
                    s->nl_eps = (double*)realloc(s->nl_eps, ncap * sizeof(double));
                    s->nl_rc2 = (double*)realloc(s->nl_rc2, ncap * sizeof(double));
                    s->nl_cap = ncap;
                }
                int k = s->nl_np++;
                s->nl_i[k] = i; s->nl_j[k] = j;
                s->nl_sig[k] = sig; s->nl_eps[k] = eps;
                s->nl_rc2[k] = (rc_fac * sig) * (rc_fac * sig);
            }
        }
    } else {
        int ncells = s->ncells;
        for (int c0 = 0; c0 < ncells; c0++) {
#if DIM == 2
            int cx = c0 % nc, cy = c0 / nc;
            for (int i = s->head[c0]; i != -1; i = s->next[i]) {
                const double *ri = &s->r[2*i];
                for (int dyc = -1; dyc <= 1; dyc++) {
                    int ny = cy + dyc; if (ny < 0) ny += nc; else if (ny >= nc) ny -= nc;
                    for (int dxc = -1; dxc <= 1; dxc++) {
                        int nx = cx + dxc; if (nx < 0) nx += nc; else if (nx >= nc) nx -= nc;
                        int c1 = ny * nc + nx;
                        for (int j = s->head[c1]; j != -1; j = s->next[j]) {
                            if (j <= i) continue;
                            double dr[2];
                            min_image(ri, &s->r[2*j], L, invL, gamma, dr);
                            double r2 = dr[0]*dr[0] + dr[1]*dr[1];
                            if (r2 >= rlist2) continue;
                            double sig, eps;
                            pair_params(p, s, i, j, &sig, &eps);
                            double rc_ij = rc_fac * sig + skin;
                            if (r2 >= rc_ij * rc_ij) continue;
                            if (s->nl_np >= s->nl_cap) {
                                int ncap = s->nl_cap * 2;
                                s->nl_i = (int*)realloc(s->nl_i, ncap * sizeof(int));
                                s->nl_j = (int*)realloc(s->nl_j, ncap * sizeof(int));
                                s->nl_sig = (double*)realloc(s->nl_sig, ncap * sizeof(double));
                                s->nl_eps = (double*)realloc(s->nl_eps, ncap * sizeof(double));
                                s->nl_rc2 = (double*)realloc(s->nl_rc2, ncap * sizeof(double));
                                s->nl_cap = ncap;
                            }
                            int k = s->nl_np++;
                            s->nl_i[k] = i; s->nl_j[k] = j;
                            s->nl_sig[k] = sig; s->nl_eps[k] = eps;
                            s->nl_rc2[k] = (rc_fac * sig) * (rc_fac * sig);
                        }
                    }
                }
            }
#else
            int cx = c0 % nc, cy = (c0 / nc) % nc, cz = c0 / (nc * nc);
            for (int i = s->head[c0]; i != -1; i = s->next[i]) {
                const double *ri = &s->r[3*i];
                for (int dzc = -1; dzc <= 1; dzc++) {
                    int nz = cz + dzc; if (nz < 0) nz += nc; else if (nz >= nc) nz -= nc;
                    for (int dyc = -1; dyc <= 1; dyc++) {
                        int ny = cy + dyc; if (ny < 0) ny += nc; else if (ny >= nc) ny -= nc;
                        for (int dxc = -1; dxc <= 1; dxc++) {
                            int nx = cx + dxc; if (nx < 0) nx += nc; else if (nx >= nc) nx -= nc;
                            int c1 = (nz * nc + ny) * nc + nx;
                            for (int j = s->head[c1]; j != -1; j = s->next[j]) {
                                if (j <= i) continue;
                                double dr[3];
                                min_image(ri, &s->r[3*j], L, invL, gamma, dr);
                                double r2 = dr[0]*dr[0] + dr[1]*dr[1] + dr[2]*dr[2];
                                if (r2 >= rlist2) continue;
                                double sig, eps;
                                pair_params(p, s, i, j, &sig, &eps);
                                double rc_ij = rc_fac * sig + skin;
                                if (r2 >= rc_ij * rc_ij) continue;
                                if (s->nl_np >= s->nl_cap) {
                                    int ncap = s->nl_cap * 2;
                                    s->nl_i = (int*)realloc(s->nl_i, ncap * sizeof(int));
                                    s->nl_j = (int*)realloc(s->nl_j, ncap * sizeof(int));
                                    s->nl_sig = (double*)realloc(s->nl_sig, ncap * sizeof(double));
                                    s->nl_eps = (double*)realloc(s->nl_eps, ncap * sizeof(double));
                                    s->nl_rc2 = (double*)realloc(s->nl_rc2, ncap * sizeof(double));
                                    s->nl_cap = ncap;
                                }
                                int k = s->nl_np++;
                                s->nl_i[k] = i; s->nl_j[k] = j;
                                s->nl_sig[k] = sig; s->nl_eps[k] = eps;
                                s->nl_rc2[k] = (rc_fac * sig) * (rc_fac * sig);
                            }
                        }
                    }
                }
            }
#endif
        }
    }
    s->nl_valid = 1;
    s->n_nl_builds++;
}

static inline int need_verlet_rebuild(const State *s, const Params *p) {
    if (!s->nl_valid) return 1;
    double dg = fabs(s->gamma - s->nl_gamma_ref);
    double dg_shift = dg * p->L;
    if (dg_shift >= s->nl_skin) return 1;
    double lim = 0.49 * (s->nl_skin - dg_shift);
    double lim2 = lim * lim;
    const double *r = s->r, *rr = s->nl_rref;
    int N = s->N;
    for (int i = 0; i < N; i++) {
        double dx = r[DIM*i] - rr[DIM*i];
        double dy = r[DIM*i+1] - rr[DIM*i+1];
        double d2 = dx*dx + dy*dy;
#if DIM == 3
        double dz = r[DIM*i+2] - rr[DIM*i+2];
        d2 += dz*dz;
#endif
        if (d2 > lim2) return 1;
    }
    return 0;
}

/* Compute U, forces, shear stress sxy, pressure press using fast Verlet list. */
static void compute_forces(State *s, const Params *p, int compute_stress) {
    int N = s->N, pot = p->pot;
    double L = p->L, hL = 0.5 * L, gamma = s->gamma, gL = gamma * L;
    double *r = s->r, *f = s->f;
    s->n_fcalls++;

    if (s->nl_skin <= 0.0) s->nl_skin = (pot == 1 || pot == 2) ? 0.45 : 0.35;
    if (need_verlet_rebuild(s, p)) {
        /* Safe fallback if r jumped wildly across box */
        build_verlet(s, p);
    }

    for (int i = 0; i < DIM * N; i++) f[i] = 0.0;
    double U = 0.0, sxy_sum = 0.0, vir_sum = 0.0;
    int np = s->nl_np;
    const int *ni = s->nl_i, *nj = s->nl_j;
    const double *nsig = s->nl_sig, *neps = s->nl_eps, *nrc2 = s->nl_rc2;

    if (!p->use_cell) {
        /* Even without cells, Verlet list is super fast; just check branch-wrapped min_image */
    }

    for (int k = 0; k < np; k++) {
        int i = ni[k], j = nj[k];
        double dy = r[DIM*j + 1] - r[DIM*i + 1];
        double dx = r[DIM*j] - r[DIM*i];
        while (dy > hL) { dy -= L; dx -= gL; }
        while (dy < -hL) { dy += L; dx += gL; }
        while (dx > hL) dx -= L;
        while (dx < -hL) dx += L;
        double r2 = dx*dx + dy*dy;
#if DIM == 3
        double dz = r[DIM*j + 2] - r[DIM*i + 2];
        while (dz > hL) dz -= L;
        while (dz < -hL) dz += L;
        r2 += dz*dz;
#endif
        if (r2 >= nrc2[k]) continue;
        double fp;
        double u = pair_eval(pot, r2, nsig[k], neps[k], &fp);
        U += u;
        double fx = fp * dx, fy = fp * dy;
        f[DIM*i] += fx;   f[DIM*j] -= fx;
        f[DIM*i+1] += fy; f[DIM*j+1] -= fy;
#if DIM == 3
        double fz = fp * dz;
        f[DIM*i+2] += fz; f[DIM*j+2] -= fz;
#endif
        if (compute_stress) {
            sxy_sum += fp * dx * dy;
            vir_sum -= fp * r2;
        }
    }
    s->U = U;
    if (compute_stress) {
        s->sxy = sxy_sum / p->V;
        s->press = vir_sum / (DIM * p->V);
    }
}

/* Brute-force exact O(N^2) force calculation strictly for self-test verification */
static void compute_forces_exact(State *s, const Params *p, int compute_stress) {
    int N = s->N, pot = p->pot;
    double L = p->L, invL = p->invL, gamma = s->gamma;
    double *r = s->r, *f = s->f;
    for (int i = 0; i < DIM * N; i++) f[i] = 0.0;
    double U = 0.0, sxy_sum = 0.0, vir_sum = 0.0;
    for (int i = 0; i < N; i++) {
        const double *ri = &r[DIM * i];
        for (int j = i + 1; j < N; j++) {
            double dr[DIM];
            min_image(ri, &r[DIM * j], L, invL, gamma, dr);
            double r2 = dr[0]*dr[0] + dr[1]*dr[1];
#if DIM == 3
            r2 += dr[2]*dr[2];
#endif
            if (r2 >= p->max_rc * p->max_rc) continue;
            double sig, eps, fp;
            pair_params(p, s, i, j, &sig, &eps);
            double u = pair_eval(pot, r2, sig, eps, &fp);
            if (fp != 0.0 || u != 0.0) {
                U += u;
                for (int d = 0; d < DIM; d++) {
                    double fd = fp * dr[d];
                    f[DIM*i + d] += fd;
                    f[DIM*j + d] -= fd;
                }
                if (compute_stress) {
                    sxy_sum += fp * dr[0] * dr[1];
                    vir_sum -= fp * r2;
                }
            }
        }
    }
    s->U = U;
    if (compute_stress) {
        s->sxy = sxy_sum / p->V;
        s->press = vir_sum / (DIM * p->V);
    }
}

/* Single particle energy for Metropolis MC */
static double particle_energy(const State *s, const Params *p, int i, const double *ri, double si, int ti) {
    int N = s->N, pot = p->pot;
    double L = p->L, invL = p->invL, gamma = s->gamma;
    const double *r = s->r;
    double E = 0.0;
    if (!p->use_cell) {
        for (int j = 0; j < N; j++) {
            if (j == i) continue;
            double dr[DIM];
            min_image(ri, &r[DIM * j], L, invL, gamma, dr);
            double r2 = dr[0]*dr[0] + dr[1]*dr[1];
#if DIM == 3
            r2 += dr[2]*dr[2];
#endif
            if (r2 >= p->max_rc * p->max_rc) continue;
            double sig, eps, fp;
            if (pot == 1 || pot == 2) {
                sig = ka_sig[ti][s->type[j]];
                eps = ka_eps[ti][s->type[j]];
            } else {
                double sj = s->sig[j];
                sig = 0.5 * (si + sj) * (1.0 - p->eps_nonadd * fabs(si - sj));
                eps = 1.0;
            }
            E += pair_eval(pot, r2, sig, eps, &fp);
        }
    } else {
        int nc = s->nc;
        double y = ri[1] - floor(ri[1] * invL) * L;
        double sx = (ri[0] - gamma * y) * invL; sx -= floor(sx);
        double sy = y * invL;
        int cx = (int)(sx * nc); if (cx >= nc) cx = nc - 1; if (cx < 0) cx = 0;
        int cy = (int)(sy * nc); if (cy >= nc) cy = nc - 1; if (cy < 0) cy = 0;
#if DIM == 2
        for (int dyc = -1; dyc <= 1; dyc++) {
            int ny = cy + dyc; if (ny < 0) ny += nc; else if (ny >= nc) ny -= nc;
            for (int dxc = -1; dxc <= 1; dxc++) {
                int nx = cx + dxc; if (nx < 0) nx += nc; else if (nx >= nc) nx -= nc;
                int c = ny * nc + nx;
                for (int j = s->head[c]; j != -1; j = s->next[j]) {
                    if (j == i) continue;
                    double dr[2];
                    min_image(ri, &r[2 * j], L, invL, gamma, dr);
                    double r2 = dr[0]*dr[0] + dr[1]*dr[1];
                    if (r2 >= p->max_rc * p->max_rc) continue;
                    double sig, eps, fp;
                    if (pot == 1 || pot == 2) {
                        sig = ka_sig[ti][s->type[j]];
                        eps = ka_eps[ti][s->type[j]];
                    } else {
                        double sj = s->sig[j];
                        sig = 0.5 * (si + sj) * (1.0 - p->eps_nonadd * fabs(si - sj));
                        eps = 1.0;
                    }
                    E += pair_eval(pot, r2, sig, eps, &fp);
                }
            }
        }
#else
        double sz = ri[2] * invL; sz -= floor(sz);
        int cz = (int)(sz * nc); if (cz >= nc) cz = nc - 1; if (cz < 0) cz = 0;
        for (int dzc = -1; dzc <= 1; dzc++) {
            int nz = cz + dzc; if (nz < 0) nz += nc; else if (nz >= nc) nz -= nc;
            for (int dyc = -1; dyc <= 1; dyc++) {
                int ny = cy + dyc; if (ny < 0) ny += nc; else if (ny >= nc) ny -= nc;
                for (int dxc = -1; dxc <= 1; dxc++) {
                    int nx = cx + dxc; if (nx < 0) nx += nc; else if (nx >= nc) nx -= nc;
                    int c = (nz * nc + ny) * nc + nx;
                    for (int j = s->head[c]; j != -1; j = s->next[j]) {
                        if (j == i) continue;
                        double dr[3];
                        min_image(ri, &r[3 * j], L, invL, gamma, dr);
                        double r2 = dr[0]*dr[0] + dr[1]*dr[1] + dr[2]*dr[2];
                        if (r2 >= p->max_rc * p->max_rc) continue;
                        double sig, eps, fp;
                        if (pot == 1 || pot == 2) {
                            sig = ka_sig[ti][s->type[j]];
                            eps = ka_eps[ti][s->type[j]];
                        } else {
                            double sj = s->sig[j];
                            sig = 0.5 * (si + sj) * (1.0 - p->eps_nonadd * fabs(si - sj));
                            eps = 1.0;
                        }
                        E += pair_eval(pot, r2, sig, eps, &fp);
                    }
                }
            }
        }
#endif
    }
    return E;
}

/* Remove particle i from cell c and insert into cell cnew */
static void cell_move(State *s, int i, int c_old, int c_new) {
    if (c_old == c_new) return;
    int *p = &s->head[c_old];
    while (*p != i && *p != -1) p = &s->next[*p];
    if (*p == i) *p = s->next[i];
    s->next[i] = s->head[c_new];
    s->head[c_new] = i;
}

/* Initialize diameters / types and random positions */
static void init_config(State *s, const Params *p) {
    int N = s->N;
    s->gamma = 0.0;
    if (p->pot == 1 || p->pot == 2) {
        int nA = (int)llround(ka_frac_A * N);
        for (int i = 0; i < N; i++) {
            s->type[i] = (i < nA) ? 0 : 1;
            s->sig[i] = (i < nA) ? 1.0 : 0.88;
        }
    } else {
        /* P(s) ~ s^-3 on [s_min, s_max], s_min/s_max = 0.45, mean = 1.0 */
        double r = 0.45;
        double smin = 0.5 * (1.0 + r); /* 0.725 */
        double smax = smin / r;        /* 1.6111111... */
        double inv_smin2 = 1.0 / (smin * smin);
        double inv_smax2 = 1.0 / (smax * smax);
        for (int i = 0; i < N; i++) {
            double u = rng_u01();
            double inv_s2 = inv_smin2 - u * (inv_smin2 - inv_smax2);
            s->sig[i] = 1.0 / sqrt(inv_s2);
            s->type[i] = 0;
        }
        /* Shuffle diameters randomly */
        for (int i = N - 1; i > 0; i--) {
            int j = (int)(rng_u64() % (uint64_t)(i + 1));
            double tmp = s->sig[i]; s->sig[i] = s->sig[j]; s->sig[j] = tmp;
        }
    }
    /* Random positions (slightly relaxed via soft-push MC to remove overlaps) */
    for (int i = 0; i < DIM * N; i++) s->r[i] = rng_u01() * p->L;
    build_cells(s, p);
}

/* Force-norm helper (infinity norm and L2 norm) */
static double force_max(const State *s) {
    double fm = 0.0;
    int nd = DIM * s->N;
    for (int i = 0; i < nd; i++) {
        double a = fabs(s->f[i]);
        if (a > fm) fm = a;
    }
    return fm;
}

static void remove_com_force(State *s) {
    int N = s->N;
    double fc[DIM] = {0};
    for (int i = 0; i < N; i++)
        for (int d = 0; d < DIM; d++) fc[d] += s->f[DIM*i + d];
    for (int d = 0; d < DIM; d++) fc[d] /= N;
    for (int i = 0; i < N; i++)
        for (int d = 0; d < DIM; d++) s->f[DIM*i + d] -= fc[d];
}

/* FIRE2 minimizer (Guenole et al. 2020 - fixed v=0 startup!) */
static int minimize_fire2(State *s, const Params *p, double ftol, int max_iter) {
    int N = s->N, nd = DIM * N;
    double dt = 0.01, dt_max = 0.1, dt_min = 1e-6;
    double alpha = 0.25, alpha0 = 0.25;
    double f_inc = 1.1, f_dec = 0.5, f_alpha = 0.99;
    int n_pos = 0, n_neg = 0;
    int n_delay = 5;

    for (int i = 0; i < nd; i++) s->v[i] = 0.0;
    compute_forces(s, p, 0);
    remove_com_force(s);

    for (int it = 0; it < max_iter; it++) {
        double fm = force_max(s);
        if (fm < ftol) {
            compute_forces(s, p, 1);
            return it;
        }
        /* Semi-implicit velocity update FIRST so v is non-zero even at it=0 */
        double P = 0.0, f2 = 0.0, v2 = 0.0;
        double max_dr = 0.0;
        for (int i = 0; i < nd; i++) {
            double fi = s->f[i];
            double vi = s->v[i] + dt * fi;
            s->v[i] = vi;
            P += fi * vi;
            f2 += fi * fi;
            v2 += vi * vi;
            double dr = fabs(dt * vi);
            if (dr > max_dr) max_dr = dr;
        }
        if (P > 0.0) {
            n_pos++;
            n_neg = 0;
            if (n_pos > n_delay) {
                dt = fmin(dt * f_inc, dt_max);
                alpha *= f_alpha;
            }
            double scale = (f2 > 0.0) ? sqrt(v2 / f2) : 0.0;
            double cap = (max_dr > 0.05) ? (0.05 / max_dr) : 1.0;
            for (int i = 0; i < nd; i++) {
                double vi = (1.0 - alpha) * s->v[i] + alpha * scale * s->f[i];
                s->v[i] = vi * cap;
                s->r[i] += dt * s->v[i];
            }
        } else {
            n_pos = 0;
            n_neg++;
            for (int i = 0; i < nd; i++) s->r[i] -= 0.5 * dt * s->v[i];
            for (int i = 0; i < nd; i++) s->v[i] = 0.0;
            dt = fmax(dt * f_dec, dt_min);
            alpha = alpha0;
            if (n_neg > 500) {
                compute_forces(s, p, 1);
                return it;
            }
        }
        compute_forces(s, p, 0);
        remove_com_force(s);
    }
    compute_forces(s, p, 1);
    return max_iter;
}

/* L-BFGS minimizer with preallocated workspace (superlinear polish) */
static int minimize_lbfgs(State *s, const Params *p, double ftol, int max_iter) {
    int N = s->N, nd = DIM * N;
    int m = p->lbfgs_m;
    if (s->lbfgs_m_alloc != m) {
        free(s->lb_S); free(s->lb_Y); free(s->lb_rho); free(s->lb_a);
        free(s->lb_q); free(s->lb_d); free(s->lb_r0); free(s->lb_g0);
        s->lb_S = (double*)malloc((size_t)m * nd * sizeof(double));
        s->lb_Y = (double*)malloc((size_t)m * nd * sizeof(double));
        s->lb_rho = (double*)malloc((size_t)m * sizeof(double));
        s->lb_a = (double*)malloc((size_t)m * sizeof(double));
        s->lb_q = (double*)malloc((size_t)nd * sizeof(double));
        s->lb_d = (double*)malloc((size_t)nd * sizeof(double));
        s->lb_r0 = (double*)malloc((size_t)nd * sizeof(double));
        s->lb_g0 = (double*)malloc((size_t)nd * sizeof(double));
        s->lbfgs_m_alloc = m;
    }
    double *S_buf = s->lb_S, *Y_buf = s->lb_Y, *rho = s->lb_rho, *a_buf = s->lb_a;
    double *q = s->lb_q, *d = s->lb_d, *r0 = s->lb_r0, *g0 = s->lb_g0;

    compute_forces(s, p, 0);
    remove_com_force(s);
    double U0 = s->U;

    int k = 0, head = 0, filled = 0;
    int it = 0;
    for (it = 0; it < max_iter; it++) {
        double fm = force_max(s);
        if (fm < ftol) break;
        s->n_lbfgs_it++;

        for (int i = 0; i < nd; i++) q[i] = -s->f[i];
        for (int j = 0; j < filled; j++) {
            int idx = (head - 1 - j + m) % m;
            double *sj = S_buf + (size_t)idx * nd;
            double *yj = Y_buf + (size_t)idx * nd;
            double dot = 0.0;
            for (int i = 0; i < nd; i++) dot += sj[i] * q[i];
            double aj = rho[idx] * dot;
            a_buf[idx] = aj;
            for (int i = 0; i < nd; i++) q[i] -= aj * yj[i];
        }
        double h0 = 0.02;
        if (filled > 0) {
            int last = (head - 1 + m) % m;
            double *sl = S_buf + (size_t)last * nd;
            double *yl = Y_buf + (size_t)last * nd;
            double sy = 0.0, yy = 0.0;
            for (int i = 0; i < nd; i++) { sy += sl[i] * yl[i]; yy += yl[i] * yl[i]; }
            if (yy > 1e-30 && sy > 0.0) h0 = sy / yy;
        }
        if (h0 > 5.0) h0 = 5.0;
        if (h0 < 1e-5) h0 = 1e-5;
        for (int i = 0; i < nd; i++) d[i] = h0 * q[i];
        for (int j = filled - 1; j >= 0; j--) {
            int idx = (head - 1 - j + m) % m;
            double *sj = S_buf + (size_t)idx * nd;
            double *yj = Y_buf + (size_t)idx * nd;
            double dot = 0.0;
            for (int i = 0; i < nd; i++) dot += yj[i] * d[i];
            double b = rho[idx] * dot;
            double coef = a_buf[idx] - b;
            for (int i = 0; i < nd; i++) d[i] += sj[i] * coef;
        }
        double dg = 0.0, maxd = 0.0;
        for (int i = 0; i < nd; i++) {
            d[i] = -d[i];
            dg += d[i] * (-s->f[i]);
            double ad = fabs(d[i]);
            if (ad > maxd) maxd = ad;
        }
        if (dg >= 0.0) {
            filled = 0; head = 0;
            dg = 0.0; maxd = 0.0;
            for (int i = 0; i < nd; i++) {
                d[i] = 0.02 * s->f[i];
                dg += d[i] * (-s->f[i]);
                double ad = fabs(d[i]);
                if (ad > maxd) maxd = ad;
            }
        }
        double step = 1.0;
        if (maxd > 0.08) step = 0.08 / maxd;

        memcpy(r0, s->r, (size_t)nd * sizeof(double));
        for (int i = 0; i < nd; i++) g0[i] = -s->f[i];
        U0 = s->U;

        int ok = 0;
        double f2_0 = 0.0;
        for (int i = 0; i < nd; i++) f2_0 += g0[i] * g0[i];
        double u_eps = 1e-13 * (1.0 + fabs(U0));
        for (int ls = 0; ls < 16; ls++) {
            for (int i = 0; i < nd; i++) s->r[i] = r0[i] + step * d[i];
            compute_forces(s, p, 0);
            remove_com_force(s);
            if (s->U <= U0 + 1e-4 * step * dg) {
                ok = 1;
                break;
            }
            if (s->U <= U0 + 10.0 * u_eps) {
                double f2_n = 0.0;
                for (int i = 0; i < nd; i++) f2_n += s->f[i] * s->f[i];
                if (f2_n < 0.99 * f2_0 || force_max(s) < 0.95 * fm) {
                    ok = 1;
                    break;
                }
            }
            step *= 0.5;
        }
        if (!ok) {
            memcpy(s->r, r0, (size_t)nd * sizeof(double));
            compute_forces(s, p, 0);
            remove_com_force(s);
            if (filled == 0) break;
            filled = 0; head = 0;
            continue;
        }
        double *sk = S_buf + (size_t)head * nd;
        double *yk = Y_buf + (size_t)head * nd;
        double sy = 0.0;
        for (int i = 0; i < nd; i++) {
            sk[i] = s->r[i] - r0[i];
            yk[i] = -s->f[i] - g0[i];
            sy += sk[i] * yk[i];
        }
        if (sy > 1e-24) {
            rho[head] = 1.0 / sy;
            head = (head + 1) % m;
            if (filled < m) filled++;
        } else {
            filled = 0; head = 0;
        }
        k++;
    }
    compute_forces(s, p, 1);
    return it;
}

/* Full quench: FIRE2 then L-BFGS, with extra fallback if needed */
static int minimize_quench(State *s, const Params *p, double ftol) {
    for (int i = 0; i < s->N; i++) wrap_pos(&s->r[DIM*i], p->L, p->invL, s->gamma);
    s->nl_valid = 0;
    int it1 = minimize_fire2(s, p, fmax(ftol * 1e6, 1e-4), p->fire_max);
    int it2 = minimize_lbfgs(s, p, ftol, p->lbfgs_max);
    double fm = force_max(s);
    if (fm > ftol) {
        s->n_fire_fb++;
        it1 += minimize_fire2(s, p, ftol, p->fire_max);
        if (force_max(s) > ftol) it2 += minimize_lbfgs(s, p, ftol, p->lbfgs_max);
    }
    return it1 + it2;
}

/* Fast elastic branch minimization: L-BFGS first, FIRE2 fallback if needed */
static int minimize_branch(State *s, const Params *p, double ftol) {
    for (int i = 0; i < s->N; i++) wrap_pos(&s->r[DIM*i], p->L, p->invL, s->gamma);
    int it = minimize_lbfgs(s, p, ftol, p->lbfgs_max);
    if (force_max(s) > ftol) {
        s->n_fire_fb++;
        it += minimize_fire2(s, p, fmax(ftol * 1e5, 1e-5), p->fire_max / 2);
        it += minimize_lbfgs(s, p, ftol, p->lbfgs_max);
    }
    if (force_max(s) > ftol) {
        s->n_fire_fb++;
        it += minimize_fire2(s, p, ftol, p->fire_max);
    }
    return it;
}

/* Swap + Displacement MC equilibration */
static void run_mc(State *s, const Params *p, double *disp_acc_out, double *swap_acc_out) {
    int N = s->N;
    double L = p->L, invL = p->invL, beta = 1.0 / p->Tp;
    /* Adaptive step size tuned lightly */
    double delta = (p->pot == 1 || p->pot == 2) ? 0.12 : 0.18;
    if (p->Tp < 0.2) delta *= 0.6;
    if (p->Tp > 0.6) delta *= 1.3;
    /* Warm-up wrap */
    for (int i = 0; i < N; i++) wrap_pos(&s->r[DIM*i], L, invL, s->gamma);
    build_cells(s, p);

    long long disp_try = 0, disp_acc = 0, swap_try = 0, swap_acc = 0;
    int total_sweeps = p->mc_sweeps;
    for (int sw = 0; sw < total_sweeps; sw++) {
        long long sw_d_try = 0, sw_d_acc = 0;
        for (int mv = 0; mv < N; mv++) {
            int do_swap = p->swap_mode && (p->pot != 1 && p->pot != 2) && (rng_u01() < 0.20);
            if (!do_swap) {
                int i = (int)(rng_u64() % (uint64_t)N);
                double *ri = &s->r[DIM*i];
                double r_old[DIM], r_new[DIM];
                for (int d = 0; d < DIM; d++) {
                    r_old[d] = ri[d];
                    r_new[d] = ri[d] + delta * (2.0 * rng_u01() - 1.0);
                }
                wrap_pos(r_new, L, invL, s->gamma);
                double e_old = particle_energy(s, p, i, r_old, s->sig[i], s->type[i]);
                double e_new = particle_energy(s, p, i, r_new, s->sig[i], s->type[i]);
                double dE = e_new - e_old;
                disp_try++; sw_d_try++;
                if (dE <= 0.0 || rng_u01() < exp(-beta * dE)) {
                    int c_old = p->use_cell ? cell_idx(r_old, p, s, s->gamma) : 0;
                    int c_new = p->use_cell ? cell_idx(r_new, p, s, s->gamma) : 0;
                    for (int d = 0; d < DIM; d++) ri[d] = r_new[d];
                    if (p->use_cell) cell_move(s, i, c_old, c_new);
                    disp_acc++; sw_d_acc++;
                }
            } else {
                int i = (int)(rng_u64() % (uint64_t)N);
                int j = (int)(rng_u64() % (uint64_t)N);
                if (i == j) continue;
                double si = s->sig[i], sj = s->sig[j];
                if (fabs(si - sj) > 0.20) continue; /* restricted swap for high acceptance */
                double e_old = particle_energy(s, p, i, &s->r[DIM*i], si, 0)
                             + particle_energy(s, p, j, &s->r[DIM*j], sj, 0);
                /* Subtract double-counted ij pair energy */
                double dr[DIM];
                min_image(&s->r[DIM*i], &s->r[DIM*j], L, invL, s->gamma, dr);
                double r2 = dr[0]*dr[0] + dr[1]*dr[1];
#if DIM == 3
                r2 += dr[2]*dr[2];
#endif
                double sig_ij = 0.5 * (si + sj) * (1.0 - p->eps_nonadd * fabs(si - sj));
                double fp;
                double e_ij = pair_eval(p->pot, r2, sig_ij, 1.0, &fp);
                e_old -= e_ij;
                /* Swap diameters temporarily */
                s->sig[i] = sj; s->sig[j] = si;
                double e_new = particle_energy(s, p, i, &s->r[DIM*i], sj, 0)
                             + particle_energy(s, p, j, &s->r[DIM*j], si, 0) - e_ij;
                double dE = e_new - e_old;
                swap_try++;
                if (dE <= 0.0 || rng_u01() < exp(-beta * dE)) {
                    swap_acc++;
                } else {
                    s->sig[i] = si; s->sig[j] = sj;
                }
            }
        }
        /* Adjust displacement delta during first 20% of sweeps */
        if (sw < total_sweeps / 5 && sw_d_try > 0) {
            double acc = (double)sw_d_acc / sw_d_try;
            if (acc > 0.50) delta = fmin(delta * 1.15, 0.45 * p->L);
            else if (acc < 0.30) delta = fmax(delta * 0.85, 1e-4);
        }
    }
    *disp_acc_out = disp_try ? (double)disp_acc / disp_try : 0.0;
    *swap_acc_out = swap_try ? (double)swap_acc / swap_try : 0.0;
}

/* Fast Verlet-list Swap + Displacement MC at gamma=0 (exact detailed balance after warmup) */
typedef struct {
    int N;
    int max_deg;
    int *deg;
    int *nbr;
    double *rref;
    double skin;
    double rlist2;
    double half_skin2;
    long n_builds;
} MCNList;

static void mcnl_init(MCNList *nl, int N, double max_rc, double skin) {
    nl->N = N;
    nl->max_deg = (DIM == 2) ? 64 : 192;
    nl->deg = (int*)calloc(N, sizeof(int));
    nl->nbr = (int*)malloc((size_t)N * nl->max_deg * sizeof(int));
    nl->rref = (double*)malloc((size_t)DIM * N * sizeof(double));
    nl->skin = skin;
    nl->rlist2 = (max_rc + skin) * (max_rc + skin);
    nl->half_skin2 = (0.48 * skin) * (0.48 * skin);
    nl->n_builds = 0;
}

static void mcnl_free(MCNList *nl) {
    free(nl->deg); free(nl->nbr); free(nl->rref);
}

static void mcnl_grow(MCNList *nl) {
    int old_deg = nl->max_deg;
    int new_deg = old_deg * 2;
    int *nb2 = (int*)malloc((size_t)nl->N * new_deg * sizeof(int));
    for (int i = 0; i < nl->N; i++) {
        memcpy(nb2 + (size_t)i * new_deg, nl->nbr + (size_t)i * old_deg, (size_t)nl->deg[i] * sizeof(int));
    }
    free(nl->nbr);
    nl->nbr = nb2;
    nl->max_deg = new_deg;
}

static inline void mcnl_add_pair(MCNList *nl, int i, int j) {
    if (nl->deg[i] >= nl->max_deg || nl->deg[j] >= nl->max_deg) mcnl_grow(nl);
    nl->nbr[(size_t)i * nl->max_deg + nl->deg[i]++] = j;
    nl->nbr[(size_t)j * nl->max_deg + nl->deg[j]++] = i;
}

static void mcnl_build(MCNList *nl, State *s, const Params *p) {
    int N = s->N;
    double L = p->L, hL = 0.5 * L, invL = p->invL;
    double rl2 = nl->rlist2;
    for (int i = 0; i < N; i++) {
        double *ri = &s->r[DIM*i];
        for (int d = 0; d < DIM; d++) {
            if (ri[d] >= L || ri[d] < 0.0) ri[d] -= floor(ri[d] * invL) * L;
            nl->rref[DIM*i + d] = ri[d];
        }
        nl->deg[i] = 0;
    }
    double rlist = p->max_rc + nl->skin;
    int nc = (int)floor(L / (rlist * 1.01));
    if (nc < 3) {
        for (int i = 0; i < N; i++) {
            const double *ri = &s->r[DIM*i];
            for (int j = i + 1; j < N; j++) {
                double dx = s->r[DIM*j] - ri[0]; if (dx > hL) dx -= L; else if (dx < -hL) dx += L;
                double dy = s->r[DIM*j+1] - ri[1]; if (dy > hL) dy -= L; else if (dy < -hL) dy += L;
                double r2 = dx*dx + dy*dy;
#if DIM == 3
                double dz = s->r[DIM*j+2] - ri[2]; if (dz > hL) dz -= L; else if (dz < -hL) dz += L;
                r2 += dz*dz;
#endif
                if (r2 < rl2) mcnl_add_pair(nl, i, j);
            }
        }
    } else {
        int ncells = (DIM == 2) ? nc * nc : nc * nc * nc;
        if (ncells != s->ncells) {
            s->nc = nc; s->ncells = ncells;
            free(s->head); s->head = (int*)malloc((size_t)ncells * sizeof(int));
        }
        for (int c = 0; c < ncells; c++) s->head[c] = -1;
        double scale = nc * invL;
        for (int i = 0; i < N; i++) {
            int cx = (int)(s->r[DIM*i] * scale); if (cx >= nc) cx = nc - 1; if (cx < 0) cx = 0;
            int cy = (int)(s->r[DIM*i+1] * scale); if (cy >= nc) cy = nc - 1; if (cy < 0) cy = 0;
#if DIM == 2
            int c = cy * nc + cx;
#else
            int cz = (int)(s->r[DIM*i+2] * scale); if (cz >= nc) cz = nc - 1; if (cz < 0) cz = 0;
            int c = (cz * nc + cy) * nc + cx;
#endif
            s->next[i] = s->head[c]; s->head[c] = i;
        }
        for (int c0 = 0; c0 < ncells; c0++) {
#if DIM == 2
            int cx = c0 % nc, cy = c0 / nc;
            for (int i = s->head[c0]; i != -1; i = s->next[i]) {
                const double *ri = &s->r[2*i];
                for (int dyc = -1; dyc <= 1; dyc++) {
                    int ny = cy + dyc; if (ny < 0) ny += nc; else if (ny >= nc) ny -= nc;
                    int row = ny * nc;
                    for (int dxc = -1; dxc <= 1; dxc++) {
                        int nx = cx + dxc; if (nx < 0) nx += nc; else if (nx >= nc) nx -= nc;
                        for (int j = s->head[row + nx]; j != -1; j = s->next[j]) {
                            if (j <= i) continue;
                            double dx = s->r[2*j] - ri[0]; if (dx > hL) dx -= L; else if (dx < -hL) dx += L;
                            double dy = s->r[2*j+1] - ri[1]; if (dy > hL) dy -= L; else if (dy < -hL) dy += L;
                            if (dx*dx + dy*dy < rl2) mcnl_add_pair(nl, i, j);
                        }
                    }
                }
            }
#else
            int cx = c0 % nc, cy = (c0 / nc) % nc, cz = c0 / (nc * nc);
            for (int i = s->head[c0]; i != -1; i = s->next[i]) {
                const double *ri = &s->r[3*i];
                for (int dzc = -1; dzc <= 1; dzc++) {
                    int nz = cz + dzc; if (nz < 0) nz += nc; else if (nz >= nc) nz -= nc;
                    for (int dyc = -1; dyc <= 1; dyc++) {
                        int ny = cy + dyc; if (ny < 0) ny += nc; else if (ny >= nc) ny -= nc;
                        for (int dxc = -1; dxc <= 1; dxc++) {
                            int nx = cx + dxc; if (nx < 0) nx += nc; else if (nx >= nc) nx -= nc;
                            int c1 = (nz * nc + ny) * nc + nx;
                            for (int j = s->head[c1]; j != -1; j = s->next[j]) {
                                if (j <= i) continue;
                                double dx = s->r[3*j] - ri[0]; if (dx > hL) dx -= L; else if (dx < -hL) dx += L;
                                double dy = s->r[3*j+1] - ri[1]; if (dy > hL) dy -= L; else if (dy < -hL) dy += L;
                                double dz = s->r[3*j+2] - ri[2]; if (dz > hL) dz -= L; else if (dz < -hL) dz += L;
                                if (dx*dx + dy*dy + dz*dz < rl2) mcnl_add_pair(nl, i, j);
                            }
                        }
                    }
                }
            }
#endif
        }
    }
    nl->n_builds++;
}

static inline double particle_energy_mcnl(const MCNList *nl, const State *s, const Params *p,
                                          int i, const double *ri, double si, int ti) {
    int pot = p->pot;
    double L = p->L, hL = 0.5 * L, eps_na = p->eps_nonadd;
    const double *r = s->r, *sig = s->sig;
    const int *nb = nl->nbr + (size_t)i * nl->max_deg;
    int deg = nl->deg[i];
    double E = 0.0;
    if (pot == 0 || pot == 5) {
        double xc2 = ipl_xc * ipl_xc;
        double rc_i_max = 0.5 * (si + p->max_sig) * ipl_xc;
        double rc_i_max2 = rc_i_max * rc_i_max;
        for (int k = 0; k < deg; k++) {
            int j = nb[k];
            double dx = r[DIM*j] - ri[0]; if (dx > hL) dx -= L; else if (dx < -hL) dx += L;
            double dy = r[DIM*j+1] - ri[1]; if (dy > hL) dy -= L; else if (dy < -hL) dy += L;
            double r2 = dx*dx + dy*dy;
#if DIM == 3
            double dz = r[DIM*j+2] - ri[2]; if (dz > hL) dz -= L; else if (dz < -hL) dz += L;
            r2 += dz*dz;
#endif
            if (r2 >= rc_i_max2) continue;
            double sj = sig[j];
            double dsig = si - sj; if (dsig < 0.0) dsig = -dsig;
            double sij = 0.5 * (si + sj) * (1.0 - eps_na * dsig);
            double x2 = r2 / (sij * sij);
            if (x2 >= xc2) continue;
            double ix2 = 1.0 / x2;
            double ix6 = ix2 * ix2 * ix2;
            E += ix6 * ix6 + ipl_c0 + (ipl_c2 + ipl_c4 * x2) * x2;
        }
    } else {
        double max_rc2 = p->max_rc * p->max_rc;
        for (int k = 0; k < deg; k++) {
            int j = nb[k];
            double dx = r[DIM*j] - ri[0]; if (dx > hL) dx -= L; else if (dx < -hL) dx += L;
            double dy = r[DIM*j+1] - ri[1]; if (dy > hL) dy -= L; else if (dy < -hL) dy += L;
            double r2 = dx*dx + dy*dy;
#if DIM == 3
            double dz = r[DIM*j+2] - ri[2]; if (dz > hL) dz -= L; else if (dz < -hL) dz += L;
            r2 += dz*dz;
#endif
            if (r2 >= max_rc2) continue;
            double sij, eps, fp;
            if (pot == 1 || pot == 2) {
                sij = ka_sig[ti][s->type[j]]; eps = ka_eps[ti][s->type[j]];
            } else {
                double sj = sig[j];
                sij = 0.5 * (si + sj) * (1.0 - eps_na * fabs(si - sj)); eps = 1.0;
            }
            E += pair_eval(pot, r2, sij, eps, &fp);
        }
    }
    return E;
}

static void run_mc_mcnl_sweeps(MCNList *nl, State *s, const Params *p, double Tp_run,
                               int nsweeps, double *delta_io, int adapt_sweeps,
                               double dsig_max, long long *disp_try, long long *disp_acc,
                               long long *swap_try, long long *swap_acc) {
    int N = s->N;
    double L = p->L, hL = 0.5 * L, beta = 1.0 / Tp_run;
    double delta = *delta_io;
    double hs2 = nl->half_skin2;
    int allow_swap = p->swap_mode && (p->pot != 1 && p->pot != 2);
    for (int sw = 0; sw < nsweeps; sw++) {
        long long sw_dt = 0, sw_da = 0;
        for (int mv = 0; mv < N; mv++) {
            int do_swap = allow_swap && (rng_u01() < 0.20);
            if (!do_swap) {
                int i = (int)(rng_u64() % (uint64_t)N);
                double *ri = &s->r[DIM*i];
                double r_old[DIM], r_new[DIM];
                for (int d = 0; d < DIM; d++) {
                    r_old[d] = ri[d];
                    r_new[d] = ri[d] + delta * (2.0 * rng_u01() - 1.0);
                    if (r_new[d] >= L) r_new[d] -= L;
                    else if (r_new[d] < 0.0) r_new[d] += L;
                }
                double e_old = particle_energy_mcnl(nl, s, p, i, r_old, s->sig[i], s->type[i]);
                double e_new = particle_energy_mcnl(nl, s, p, i, r_new, s->sig[i], s->type[i]);
                double dE = e_new - e_old;
                (*disp_try)++; sw_dt++;
                if (dE <= 0.0 || rng_u01() < exp(-beta * dE)) {
                    for (int d = 0; d < DIM; d++) ri[d] = r_new[d];
                    (*disp_acc)++; sw_da++;
                    double dx = ri[0] - nl->rref[DIM*i]; if (dx > hL) dx -= L; else if (dx < -hL) dx += L;
                    double dy = ri[1] - nl->rref[DIM*i+1]; if (dy > hL) dy -= L; else if (dy < -hL) dy += L;
                    double d2 = dx*dx + dy*dy;
#if DIM == 3
                    double dz = ri[2] - nl->rref[DIM*i+2]; if (dz > hL) dz -= L; else if (dz < -hL) dz += L;
                    d2 += dz*dz;
#endif
                    if (d2 > hs2) mcnl_build(nl, s, p);
                }
            } else {
                int i = (int)(rng_u64() % (uint64_t)N);
                int j = (int)(rng_u64() % (uint64_t)N);
                if (i == j) continue;
                double si = s->sig[i], sj = s->sig[j];
                if (dsig_max > 0.0 && fabs(si - sj) > dsig_max) continue;
                double dx = s->r[DIM*j] - s->r[DIM*i]; if (dx > hL) dx -= L; else if (dx < -hL) dx += L;
                double dy = s->r[DIM*j+1] - s->r[DIM*i+1]; if (dy > hL) dy -= L; else if (dy < -hL) dy += L;
                double r2 = dx*dx + dy*dy;
#if DIM == 3
                double dz = s->r[DIM*j+2] - s->r[DIM*i+2]; if (dz > hL) dz -= L; else if (dz < -hL) dz += L;
                r2 += dz*dz;
#endif
                double sig_ij = 0.5 * (si + sj) * (1.0 - p->eps_nonadd * fabs(si - sj));
                double fp;
                double e_ij = pair_eval(p->pot, r2, sig_ij, 1.0, &fp);
                double e_old = particle_energy_mcnl(nl, s, p, i, &s->r[DIM*i], si, 0)
                             + particle_energy_mcnl(nl, s, p, j, &s->r[DIM*j], sj, 0) - e_ij;
                s->sig[i] = sj; s->sig[j] = si;
                double e_new = particle_energy_mcnl(nl, s, p, i, &s->r[DIM*i], sj, 0)
                             + particle_energy_mcnl(nl, s, p, j, &s->r[DIM*j], si, 0) - e_ij;
                double dE = e_new - e_old;
                (*swap_try)++;
                if (dE <= 0.0 || rng_u01() < exp(-beta * dE)) {
                    (*swap_acc)++;
                } else {
                    s->sig[i] = si; s->sig[j] = sj;
                }
            }
        }
        if (sw < adapt_sweeps && sw_dt > 0) {
            double acc = (double)sw_da / sw_dt;
            if (acc > 0.50) delta = fmin(delta * 1.15, 0.45 * p->L);
            else if (acc < 0.30) delta = fmax(delta * 0.85, 1e-4);
        }
    }
    *delta_io = delta;
}

static void run_mc_fast(State *s, const Params *p, double *disp_acc_out, double *swap_acc_out) {
    double skin = (p->Tp < 0.2) ? 0.65 : 0.85;
    MCNList nl;
    mcnl_init(&nl, s->N, p->max_rc, skin);
    mcnl_build(&nl, s, p);
    long long dt = 0, da = 0, st = 0, sa = 0;
    if (p->pre_eq == 1) {
        double dh = 0.25;
        run_mc_mcnl_sweeps(&nl, s, p, fmax(2.0, p->Tp), 300, &dh, 300, p->dsig_max, &dt, &da, &st, &sa);
        if (p->Tp < 0.20) {
            double dm = 0.14;
            run_mc_mcnl_sweeps(&nl, s, p, 0.14, 1000, &dm, 300, p->dsig_max, &dt, &da, &st, &sa);
        }
    } else if (p->pre_eq == 2) {
        /* Cold start (below Tp=0.08) for equilibration bracketing */
        double dh = 0.25;
        run_mc_mcnl_sweeps(&nl, s, p, 2.0, 300, &dh, 300, p->dsig_max, &dt, &da, &st, &sa);
        double dm = 0.14;
        run_mc_mcnl_sweeps(&nl, s, p, 0.14, 1000, &dm, 300, p->dsig_max, &dt, &da, &st, &sa);
        double dc = 0.08;
        run_mc_mcnl_sweeps(&nl, s, p, 0.05, 25000, &dc, 500, p->dsig_max, &dt, &da, &st, &sa);
    }
    dt = 0; da = 0; st = 0; sa = 0;
    double delta = (p->Tp < 0.2) ? 0.09 : 0.18;
    int adapt_n = (p->mc_sweeps < 2500) ? (p->mc_sweeps / 5) : 500;
    run_mc_mcnl_sweeps(&nl, s, p, p->Tp, p->mc_sweeps, &delta, adapt_n, p->dsig_max, &dt, &da, &st, &sa);
    *disp_acc_out = dt ? (double)da / dt : 0.0;
    *swap_acc_out = st ? (double)sa / st : 0.0;
    mcnl_free(&nl);
}

static double calc_Fs_g0(const double *r0, const double *r1, int N, double L, double qval) {
    double hL = 0.5 * L;
    double mean[DIM] = {0};
    double *dr = (double*)malloc((size_t)DIM * N * sizeof(double));
    for (int i = 0; i < N; i++) {
        for (int d = 0; d < DIM; d++) {
            double a = r1[DIM*i + d] - r0[DIM*i + d];
            if (a > hL) a -= L; else if (a < -hL) a += L;
            dr[DIM*i + d] = a; mean[d] += a;
        }
    }
    for (int d = 0; d < DIM; d++) mean[d] /= N;
    double sum = 0.0;
    for (int i = 0; i < N; i++) {
        for (int d = 0; d < DIM; d++) sum += cos(qval * (dr[DIM*i + d] - mean[d]));
    }
    free(dr);
    return sum / (DIM * N);
}

/* Optional NVT Langevin MD equilibration (very fast for KA-LJ in 2D/3D) */
static void run_langevin_md(State *s, const Params *p) {
    int N = s->N, nd = DIM * N;
    double dt = p->md_dt;
    double damp = 1.0; /* friction gamma_L = 1.0 */
    double c1 = exp(-damp * dt);
    double c2 = sqrt((1.0 - c1 * c1) * p->Tp);
    double sqT = sqrt(p->Tp);
    for (int i = 0; i < N; i++) wrap_pos(&s->r[DIM*i], p->L, p->invL, s->gamma);
    for (int i = 0; i < nd; i++) s->v[i] = sqT * rng_gauss();
    /* Soft push if random initial config has huge LJ overlaps */
    for (int push = 0; push < p->mc_disp_init; push++) {
        compute_forces(s, p, 0);
        double fm = force_max(s);
        if (fm < 50.0) break;
        double scale = 0.02 / fmax(fm, 1.0);
        for (int i = 0; i < nd; i++) s->r[i] += scale * s->f[i];
        for (int i = 0; i < N; i++) wrap_pos(&s->r[DIM*i], p->L, p->invL, s->gamma);
    }
    /* BAOAB integrator */
    compute_forces(s, p, 0);
    for (int st = 0; st < p->md_steps; st++) {
        for (int i = 0; i < nd; i++) s->v[i] += 0.5 * dt * s->f[i];
        for (int i = 0; i < nd; i++) s->r[i] += 0.5 * dt * s->v[i];
        for (int i = 0; i < nd; i++) s->v[i] = c1 * s->v[i] + c2 * rng_gauss();
        for (int i = 0; i < nd; i++) s->r[i] += 0.5 * dt * s->v[i];
        /* Keep periodic wrapping every 50 steps so cells stay tight */
        if ((st & 63) == 0) {
            for (int i = 0; i < N; i++) wrap_pos(&s->r[DIM*i], p->L, p->invL, s->gamma);
        }
        compute_forces(s, p, 0);
        for (int i = 0; i < nd; i++) s->v[i] += 0.5 * dt * s->f[i];
    }
    for (int i = 0; i < N; i++) wrap_pos(&s->r[DIM*i], p->L, p->invL, s->gamma);
}

/* Apply affine simple shear delta_gamma to positions (leaving wrapped consistency to min_image) */
static inline void affine_shear(double *r, int N, double dg) {
    for (int i = 0; i < N; i++) r[DIM*i] += dg * r[DIM*i + 1];
}

/* Displacement metrics between r_a and r_b after removing affine shear dg and COM drift */
static void disp_metrics(const double *ra, const double *rb, int N,
                         double L, double invL, double gamma_b, double dg,
                         double *dr_max_out, double *dr_l2_out, double *pr_inv_out) {
    /* First compute raw min-image displacement rb - (ra + affine(dg)) */
    double mean[DIM] = {0};
    double dr_tmp_buf[DIM];
    double *dx_all = (double*)malloc((size_t)DIM * N * sizeof(double));
    for (int i = 0; i < N; i++) {
        double rai[DIM];
        for (int d = 0; d < DIM; d++) rai[d] = ra[DIM*i + d];
        rai[0] += dg * rai[1];
        min_image(rai, &rb[DIM*i], L, invL, gamma_b, dr_tmp_buf);
        for (int d = 0; d < DIM; d++) {
            dx_all[DIM*i + d] = dr_tmp_buf[d];
            mean[d] += dr_tmp_buf[d];
        }
    }
    for (int d = 0; d < DIM; d++) mean[d] /= N;
    double dmax2 = 0.0, s2 = 0.0, s4 = 0.0;
    for (int i = 0; i < N; i++) {
        double q2 = 0.0;
        for (int d = 0; d < DIM; d++) {
            double v = dx_all[DIM*i + d] - mean[d];
            q2 += v * v;
        }
        if (q2 > dmax2) dmax2 = q2;
        s2 += q2;
        s4 += q2 * q2;
    }
    free(dx_all);
    *dr_max_out = sqrt(dmax2);
    *dr_l2_out = sqrt(s2);
    *pr_inv_out = (s4 > 1e-36) ? (s2 * s2) / s4 : (double)N; /* effective number of participating particles */
}

/* Sparse pair list for exact Hessian-vector products and cubic mode analysis */
static void build_hessian_pairs(State *s, const Params *p, int need_d3) {
    int N = s->N, pot = p->pot;
    double L = p->L, invL = p->invL, gamma = s->gamma;
    const double *r = s->r;
    s->npairs = 0;
    double muA_sum = 0.0;

    if (s->pair_cap == 0) {
        int cap = N * ((DIM == 2) ? 8 : 20);
        if (cap < 256) cap = 256;
        s->pair_cap = cap;
        s->pi = (int*)malloc(cap * sizeof(int));
        s->pj = (int*)malloc(cap * sizeof(int));
        s->p_sig = (double*)malloc(cap * sizeof(double));
        s->p_eps = (double*)malloc(cap * sizeof(double));
        s->p_dr = (double*)malloc((size_t)DIM * cap * sizeof(double));
        s->p_r2 = (double*)malloc(cap * sizeof(double));
        s->p_du_r = (double*)malloc(cap * sizeof(double));
        s->p_d2u = (double*)malloc(cap * sizeof(double));
        s->p_d3u = (double*)malloc(cap * sizeof(double));
        s->p_sy = (int*)malloc(cap * sizeof(int));
    }

    build_cells(s, p);
    int nc = s->nc;
    int max_i = N;
    for (int i = 0; i < max_i; i++) {
        const double *ri = &r[DIM*i];
        int cx0 = 0, cy0 = 0, cz0 = 0;
        if (p->use_cell) {
            double y = ri[1] - floor(ri[1] * invL) * L;
            double sx = (ri[0] - gamma * y) * invL; sx -= floor(sx);
            double sy = y * invL;
            cx0 = (int)(sx * nc); if (cx0 >= nc) cx0 = nc - 1; if (cx0 < 0) cx0 = 0;
            cy0 = (int)(sy * nc); if (cy0 >= nc) cy0 = nc - 1; if (cy0 < 0) cy0 = 0;
#if DIM == 3
            double sz = ri[2] * invL; sz -= floor(sz);
            cz0 = (int)(sz * nc); if (cz0 >= nc) cz0 = nc - 1; if (cz0 < 0) cz0 = 0;
#endif
        }
        int dlo = p->use_cell ? -1 : 0;
        int dhi = p->use_cell ?  1 : 0;
#if DIM == 2
        for (int dyc = dlo; dyc <= dhi; dyc++) {
            int ny = (cy0 + dyc + nc) % nc;
            for (int dxc = dlo; dxc <= dhi; dxc++) {
                int nx = (cx0 + dxc + nc) % nc;
                int j_start = p->use_cell ? s->head[ny * nc + nx] : (i + 1);
                for (int j = j_start; j != -1; j = p->use_cell ? s->next[j] : ((j + 1 < N) ? j + 1 : -1)) {
                    if (j <= i) continue;
                    double dr[2];
                    min_image(ri, &r[2*j], L, invL, gamma, dr);
                    double r2 = dr[0]*dr[0] + dr[1]*dr[1];
                    if (r2 >= p->max_rc * p->max_rc) continue;
                    double sig, eps, u, du_r, d2u;
                    pair_params(p, s, i, j, &sig, &eps);
                    pair_eval_2(pot, r2, sig, eps, &u, &du_r, &d2u);
                    if (du_r == 0.0 && d2u == 0.0) continue;
                    if (s->npairs >= s->pair_cap) {
                        int ncap = s->pair_cap * 2;
                        s->pi = (int*)realloc(s->pi, ncap * sizeof(int));
                        s->pj = (int*)realloc(s->pj, ncap * sizeof(int));
                        s->p_sig = (double*)realloc(s->p_sig, ncap * sizeof(double));
                        s->p_eps = (double*)realloc(s->p_eps, ncap * sizeof(double));
                        s->p_dr = (double*)realloc(s->p_dr, (size_t)2 * ncap * sizeof(double));
                        s->p_r2 = (double*)realloc(s->p_r2, ncap * sizeof(double));
                        s->p_du_r = (double*)realloc(s->p_du_r, ncap * sizeof(double));
                        s->p_d2u = (double*)realloc(s->p_d2u, ncap * sizeof(double));
                        s->p_d3u = (double*)realloc(s->p_d3u, ncap * sizeof(double));
                        s->p_sy = (int*)realloc(s->p_sy, ncap * sizeof(int));
                        s->pair_cap = ncap;
                    }
                    int k = s->npairs++;
                    s->pi[k] = i; s->pj[k] = j;
                    s->p_sig[k] = sig; s->p_eps[k] = eps;
                    s->p_dr[2*k] = dr[0]; s->p_dr[2*k+1] = dr[1];
                    s->p_r2[k] = r2; s->p_du_r[k] = du_r; s->p_d2u[k] = d2u;
                    s->p_d3u[k] = need_d3 ? pair_d3u(pot, r2, sig, eps) : 0.0;
                    double dy_raw = r[2*j+1] - ri[1];
                    s->p_sy[k] = (int)rint(dy_raw * invL);
                    muA_sum += (d2u - du_r) * (dr[0]*dr[0]*dr[1]*dr[1]) / r2 + du_r * dr[1]*dr[1];
                }
            }
        }
#else
        for (int dzc = dlo; dzc <= dhi; dzc++) {
            int nz = (cz0 + dzc + nc) % nc;
            for (int dyc = dlo; dyc <= dhi; dyc++) {
                int ny = (cy0 + dyc + nc) % nc;
                for (int dxc = dlo; dxc <= dhi; dxc++) {
                    int nx = (cx0 + dxc + nc) % nc;
                    int j_start = p->use_cell ? s->head[(nz * nc + ny) * nc + nx] : (i + 1);
                    for (int j = j_start; j != -1; j = p->use_cell ? s->next[j] : ((j + 1 < N) ? j + 1 : -1)) {
                        if (j <= i) continue;
                        double dr[3];
                        min_image(ri, &r[3*j], L, invL, gamma, dr);
                        double r2 = dr[0]*dr[0] + dr[1]*dr[1] + dr[2]*dr[2];
                        if (r2 >= p->max_rc * p->max_rc) continue;
                        double sig, eps, u, du_r, d2u;
                        pair_params(p, s, i, j, &sig, &eps);
                        pair_eval_2(pot, r2, sig, eps, &u, &du_r, &d2u);
                        if (du_r == 0.0 && d2u == 0.0) continue;
                        if (s->npairs >= s->pair_cap) {
                            int ncap = s->pair_cap * 2;
                            s->pi = (int*)realloc(s->pi, ncap * sizeof(int));
                            s->pj = (int*)realloc(s->pj, ncap * sizeof(int));
                            s->p_sig = (double*)realloc(s->p_sig, ncap * sizeof(double));
                            s->p_eps = (double*)realloc(s->p_eps, ncap * sizeof(double));
                            s->p_dr = (double*)realloc(s->p_dr, (size_t)3 * ncap * sizeof(double));
                            s->p_r2 = (double*)realloc(s->p_r2, ncap * sizeof(double));
                            s->p_du_r = (double*)realloc(s->p_du_r, ncap * sizeof(double));
                            s->p_d2u = (double*)realloc(s->p_d2u, ncap * sizeof(double));
                            s->p_d3u = (double*)realloc(s->p_d3u, ncap * sizeof(double));
                            s->p_sy = (int*)realloc(s->p_sy, ncap * sizeof(int));
                            s->pair_cap = ncap;
                        }
                        int k = s->npairs++;
                        s->pi[k] = i; s->pj[k] = j;
                        s->p_sig[k] = sig; s->p_eps[k] = eps;
                        s->p_dr[3*k] = dr[0]; s->p_dr[3*k+1] = dr[1]; s->p_dr[3*k+2] = dr[2];
                        s->p_r2[k] = r2; s->p_du_r[k] = du_r; s->p_d2u[k] = d2u;
                        s->p_d3u[k] = need_d3 ? pair_d3u(pot, r2, sig, eps) : 0.0;
                        double dy_raw = r[3*j+1] - ri[1];
                        s->p_sy[k] = (int)rint(dy_raw * invL);
                        muA_sum += (d2u - du_r) * (dr[0]*dr[0]*dr[1]*dr[1]) / r2 + du_r * dr[1]*dr[1];
                    }
                }
            }
        }
#endif
    }
    s->muA = muA_sum / p->V;
}

/* y = H * x (removing translational zero modes) */
static void hess_matvec(const State *s, const double *x, double *y) {
    int N = s->N, nd = DIM * N;
    for (int i = 0; i < nd; i++) y[i] = 0.0;
    for (int k = 0; k < s->npairs; k++) {
        int i = s->pi[k], j = s->pj[k];
        double r2 = s->p_r2[k];
        double du_r = s->p_du_r[k];
        double c = (s->p_d2u[k] - du_r) / r2;
        const double *dr = &s->p_dr[DIM*k];
        double dx[DIM];
        double dot = 0.0;
        for (int d = 0; d < DIM; d++) {
            dx[d] = x[DIM*j + d] - x[DIM*i + d];
            dot += dr[d] * dx[d];
        }
        /* Pair contribution to H_ij * (x_j - x_i) = -(c*(dr.dx)*dr + du_r*dx) on i, + on j */
        for (int d = 0; d < DIM; d++) {
            double fd = c * dot * dr[d] + du_r * dx[d];
            y[DIM*i + d] -= fd;
            y[DIM*j + d] += fd;
        }
    }
}

/* Project out uniform translations */
static void proj_zero_modes(double *v, int N) {
    double m[DIM] = {0};
    for (int i = 0; i < N; i++)
        for (int d = 0; d < DIM; d++) m[d] += v[DIM*i + d];
    for (int d = 0; d < DIM; d++) m[d] /= N;
    for (int i = 0; i < N; i++)
        for (int d = 0; d < DIM; d++) v[DIM*i + d] -= m[d];
}

/* Shifted Lanczos for smallest non-trivial eigenvalue & eigenvector of H.
 * Uses full reorthogonalization against previous Lanczos vectors. */
static double lowest_eig_lanczos(const State *s, double *eigvec, int max_k) {
    int N = s->N, nd = DIM * N;
    int K = (max_k < nd - DIM) ? max_k : (nd - DIM);
    if (K < 2) K = 2;
    double *V = (double*)malloc((size_t)(K + 1) * nd * sizeof(double));
    double *alpha = (double*)calloc(K, sizeof(double));
    double *beta = (double*)calloc(K + 1, sizeof(double));
    double *w = (double*)malloc((size_t)nd * sizeof(double));

    double *v0 = V;
    double nrm = 0.0;
    for (int i = 0; i < nd; i++) v0[i] = rng_gauss();
    proj_zero_modes(v0, N);
    for (int i = 0; i < nd; i++) nrm += v0[i] * v0[i];
    nrm = sqrt(nrm);
    for (int i = 0; i < nd; i++) v0[i] /= nrm;

    int m = 0;
    for (int j = 0; j < K; j++) {
        double *vj = V + (size_t)j * nd;
        hess_matvec(s, vj, w);
        proj_zero_modes(w, N);
        if (j > 0) {
            double *vjm1 = V + (size_t)(j - 1) * nd;
            double bj = beta[j];
            for (int i = 0; i < nd; i++) w[i] -= bj * vjm1[i];
        }
        double aj = 0.0;
        for (int i = 0; i < nd; i++) aj += vj[i] * w[i];
        alpha[j] = aj;
        for (int i = 0; i < nd; i++) w[i] -= aj * vj[i];
        /* Full reorthogonalization (two passes for machine precision) */
        for (int pass = 0; pass < 2; pass++) {
            for (int t = 0; t <= j; t++) {
                double *vt = V + (size_t)t * nd;
                double dot = 0.0;
                for (int i = 0; i < nd; i++) dot += vt[i] * w[i];
                for (int i = 0; i < nd; i++) w[i] -= dot * vt[i];
            }
        }
        double bn = 0.0;
        for (int i = 0; i < nd; i++) bn += w[i] * w[i];
        bn = sqrt(bn);
        beta[j + 1] = bn;
        m = j + 1;
        if (bn < 1e-12) break;
        double *vjp1 = V + (size_t)(j + 1) * nd;
        for (int i = 0; i < nd; i++) vjp1[i] = w[i] / bn;
    }

    /* Symmetric tridiagonal QL algorithm for smallest eigenvalue + eigenvector */
    double *d = (double*)malloc((size_t)m * sizeof(double));
    double *e = (double*)malloc((size_t)m * sizeof(double));
    double *z = (double*)calloc((size_t)m * m, sizeof(double));
    for (int i = 0; i < m; i++) {
        d[i] = alpha[i];
        e[i] = (i < m - 1) ? beta[i + 1] : 0.0;
        z[(size_t)i * m + i] = 1.0;
    }
    for (int l = 0; l < m; l++) {
        int iter = 0;
        while (iter++ < 60) {
            int mm;
            for (mm = l; mm < m - 1; mm++) {
                double dd = fabs(d[mm]) + fabs(d[mm + 1]);
                if (fabs(e[mm]) <= 1e-14 * dd) break;
            }
            if (mm == l) break;
            double g = (d[l + 1] - d[l]) / (2.0 * e[l]);
            double rr = hypot(g, 1.0);
            g = d[mm] - d[l] + e[l] / (g + copysign(rr, g));
            double sc = 1.0, cc = 1.0, pp = 0.0;
            for (int i = mm - 1; i >= l; i--) {
                double ff = sc * e[i];
                double bb = cc * e[i];
                rr = hypot(ff, g);
                e[i + 1] = rr;
                if (rr == 0.0) {
                    d[i + 1] -= pp;
                    e[mm] = 0.0;
                    break;
                }
                sc = ff / rr;
                cc = g / rr;
                g = d[i + 1] - pp;
                rr = (d[i] - g) * sc + 2.0 * cc * bb;
                pp = sc * rr;
                d[i + 1] = g + pp;
                g = cc * rr - bb;
                for (int k = 0; k < m; k++) {
                    double t = z[(size_t)k * m + i + 1];
                    z[(size_t)k * m + i + 1] = sc * z[(size_t)k * m + i] + cc * t;
                    z[(size_t)k * m + i] = cc * z[(size_t)k * m + i] - sc * t;
                }
            }
            if (rr == 0.0 && mm > l) continue;
            d[l] -= pp;
            e[l] = g;
            e[mm] = 0.0;
        }
    }
    int best = 0;
    for (int i = 1; i < m; i++) if (d[i] < d[best]) best = i;
    double lam = d[best];
    if (eigvec) {
        for (int i = 0; i < nd; i++) eigvec[i] = 0.0;
        for (int j = 0; j < m; j++) {
            double c = z[(size_t)j * m + best];
            double *vj = V + (size_t)j * nd;
            for (int i = 0; i < nd; i++) eigvec[i] += c * vj[i];
        }
        proj_zero_modes(eigvec, N);
        double nn = 0.0;
        for (int i = 0; i < nd; i++) nn += eigvec[i] * eigvec[i];
        nn = sqrt(nn);
        if (nn > 0) for (int i = 0; i < nd; i++) eigvec[i] /= nn;
    }
    free(V); free(alpha); free(beta); free(w);
    free(d); free(e); free(z);
    return lam;
}

/* Compute cubic coefficient tau = U''' : v v v and affine strain-force coupling
 * kappa = (d^2 U / dgamma dr) . v, using analytical formulas. */
static void cubic_and_coupling(const State *s, const double *v, double *tau_out, double *kappa_out, double *pr_v_out) {
    double tau = 0.0, kappa = 0.0;
    for (int k = 0; k < s->npairs; k++) {
        int i = s->pi[k], j = s->pj[k];
        double r2 = s->p_r2[k];
        double r = sqrt(r2), ir = 1.0 / r, ir2 = 1.0 / r2;
        double u1_r = s->p_du_r[k];
        double u2 = s->p_d2u[k];
        double u3 = s->p_d3u[k];
        const double *dr = &s->p_dr[DIM*k];
        double dv[DIM];
        double dv2 = 0.0, dr_dv = 0.0;
        for (int d = 0; d < DIM; d++) {
            dv[d] = v[DIM*j + d] - v[DIM*i + d];
            dv2 += dv[d] * dv[d];
            dr_dv += dr[d] * dv[d];
        }
        double proj = dr_dv * ir;
        double perp2 = dv2 - proj * proj;
        /* Third directional derivative of u(r) along dv:
         * d r/ds = proj, d^2 r/ds^2 = perp2 / r
         * d^3 u/ds^3 = u3 * proj^3 + 3 * (u2 - u1) * proj * perp2 / r^2
         * where u1 = r * u1_r = du/dr */
        tau += u3 * proj * proj * proj + 3.0 * (u2 - u1_r) * proj * perp2 * ir;
        /* Affine strain derivative of r_ij: dr_affine/dgamma = (dr[1], 0, ...) */
        /* kappa = (d/dgamma)(du/dr_j) . dv = [(u2 - u1_r)/r^2 * (dr[0]*dr[1]) * dr + u1_r * (dr[1],0)] . dv */
        double c = (u2 - u1_r) * ir2;
        kappa += (c * dr[0] * dr[1] * dr_dv + u1_r * dr[1] * dv[0]);
    }
    double s2 = 0.0, s4 = 0.0;
    for (int i = 0; i < s->N; i++) {
        double q2 = 0.0;
        for (int d = 0; d < DIM; d++) q2 += v[DIM*i + d] * v[DIM*i + d];
        s2 += q2;
        s4 += q2 * q2;
    }
    *tau_out = tau;
    *kappa_out = kappa;
    *pr_v_out = (s4 > 1e-36) ? (s2 * s2) / s4 : (double)s->N;
}

/* Compute exact Hessian vector Xi = d^2 U / (dgamma dr) (for non-affine velocity / kappa_na) */
static void compute_Xi(const State *s, double *Xi) {
    int nd = DIM * s->N;
    for (int i = 0; i < nd; i++) Xi[i] = 0.0;
    for (int k = 0; k < s->npairs; k++) {
        int i = s->pi[k], j = s->pj[k];
        double r2 = s->p_r2[k];
        double u1_r = s->p_du_r[k];
        double u2 = s->p_d2u[k];
        const double *dr = &s->p_dr[DIM*k];
        double c = (u2 - u1_r) / r2;
        double xy = dr[0] * dr[1];
        for (int d = 0; d < DIM; d++) {
            double val = c * xy * dr[d] + ((d == 0) ? (u1_r * dr[1]) : 0.0);
            Xi[DIM*j + d] += val;
            Xi[DIM*i + d] -= val;
        }
    }
}

/* Check if stepping from (g_lo, r_lo) to g_hi and back to g_lo returns to r_lo */
static int test_irrev_between(State *s, const Params *p, double g_lo, const double *r_lo,
                              double g_hi, double *r_hi_out, double *U_hi_out, double *sig_hi_out,
                              double *d_back_out, double *dU_back_out, double *U_lo_ref) {
    int N = s->N, nd = DIM * N;
    double dg = g_hi - g_lo;
    memcpy(s->r, r_lo, (size_t)nd * sizeof(double));
    affine_shear(s->r, N, dg);
    s->gamma = g_hi;
    minimize_branch(s, p, p->ftol);
    if (r_hi_out) memcpy(r_hi_out, s->r, (size_t)nd * sizeof(double));
    if (U_hi_out) *U_hi_out = s->U;
    if (sig_hi_out) *sig_hi_out = s->sxy;

    /* Shear directly back to g_lo */
    affine_shear(s->r, N, -dg);
    s->gamma = g_lo;
    minimize_branch(s, p, p->ftol);

    double dmax, dl2, pr;
    disp_metrics(r_lo, s->r, N, p->L, p->invL, g_lo, 0.0, &dmax, &dl2, &pr);
    double dU = fabs(s->U - *U_lo_ref);
    if (d_back_out) *d_back_out = dmax;
    if (dU_back_out) *dU_back_out = dU;
    if (dmax > p->back_tol_dr || dU > p->back_tol_dU) return 1;
    /* Ambiguous band check: re-polish both directions with tighter tol */
    if (dmax > 0.1 * p->back_tol_dr || dU > 0.1 * p->back_tol_dU) {
        double ft = fmin(p->ftol * 0.1, 1e-12);
        minimize_branch(s, p, ft);
        disp_metrics(r_lo, s->r, N, p->L, p->invL, g_lo, 0.0, &dmax, &dl2, &pr);
        dU = fabs(s->U - *U_lo_ref);
        if (d_back_out) *d_back_out = dmax;
        if (dU_back_out) *dU_back_out = dU;
        if (dmax > p->back_tol_dr || dU > p->back_tol_dU) return 1;
    }
    return 0;
}

typedef struct {
    int found;
    double x1;
    double dU_drop;
    double dsig_drop;
    double dr_max;
    double dr_l2;
    double pr_inv;
    double irrev0_dU;
    double irrev0_dr;
    double d_back;
    double dU_back;
    int n_steps;
    int n_bisect;
    double bracket_w;
    int trigger_type; /* 1=work, 2=stress_drop, 3=dr_jump, 4=periodic_back, 5=step1_back */
    double dU_work;
} EventRes;

/* Find first irreversible plastic event starting from (0, r0) in direction sign (+1 or -1) */
static EventRes find_first_event(State *s, const Params *p, const double *r0, double U0, double sig0, int sign) {
    EventRes res;
    memset(&res, 0, sizeof(res));
    int N = s->N, nd = DIM * N;
    double sgn = (sign >= 0) ? 1.0 : -1.0;

    double g_off = p->g_off;
    double g_lo = 0.0, U_lo = U0, sig_lo = sig0;
    memcpy(s->r_lo, r0, (size_t)nd * sizeof(double));
    double h = p->h0;
    double prev_slope = 0.0;
    int have_prev = 0;
    int step = 0;
    double g_hi = 0.0, U_hi = 0.0, sig_hi = 0.0;
    int found_bracket = 0;

    while (g_lo < p->x_max && step < 20000) {
        step++;
        double g_try = g_lo + h;
        if (g_try > p->x_max) g_try = p->x_max;
        double dh = g_try - g_lo;

        /* Predict next position: affine shear + optional linear non-affine extrapolation */
        memcpy(s->r, s->r_lo, (size_t)nd * sizeof(double));
        affine_shear(s->r, N, sgn * dh);
        if (have_prev && p->h0 > 0) {
            double fac = dh;
            for (int i = 0; i < nd; i++) s->r[i] += s->dr_na[i] * fac;
        }
        s->gamma = g_off + sgn * g_try;
        minimize_branch(s, p, p->ftol);
        double U_try = s->U, sig_try = s->sxy;
        memcpy(s->r_tmp, s->r, (size_t)nd * sizeof(double));

        /* Compute triggers */
        double dmax, dl2, pr;
        disp_metrics(s->r_lo, s->r_tmp, N, p->L, p->invL, g_off + sgn * g_try, sgn * dh, &dmax, &dl2, &pr);
        double slope = dmax / dh;
        /* Positive dissipated work relative to trapezoidal integral */
        double work = 0.5 * p->V * sgn * (sig_lo + sig_try) * dh;
        double dW_diss = work - (U_try - U_lo);
        double dsig = sgn * (sig_try - sig_lo);

        int trig = 0;
        if (dW_diss > p->diag_dU_work) trig = 1;
        else if (dsig < -1e-12 && dh > 0) trig = 2; /* stress went DOWN on increasing strain */
        else if (dmax > 0.05 || (have_prev && slope > 4.0 * fmax(prev_slope, 0.5))) trig = 3;
        else if (step == 1) trig = 5;
        else if (p->check_every > 0 && (step % p->check_every == 0)) trig = 4;

        if (trig) {
            double d_back, dU_back;
            int irrev = test_irrev_between(s, p, g_off + sgn * g_lo, s->r_lo, g_off + sgn * g_try,
                                           s->r_hi, &U_hi, &sig_hi, &d_back, &dU_back, &U_lo);
            if (irrev) {
                g_hi = g_try;
                res.trigger_type = trig;
                res.d_back = d_back;
                res.dU_back = dU_back;
                res.dU_work = dW_diss;
                found_bracket = 1;
                break;
            }
            /* Not irreversible yet! If trigger was strong (stress drop or huge slope),
             * shrink step to stay tight near the fold. */
            if (trig <= 3 && h > p->h_min) {
                h = fmax(0.5 * h, p->h_min);
            }
        }

        /* Save non-affine velocity for predictor */
        double mean[DIM] = {0};
        for (int i = 0; i < N; i++) {
            double rli[DIM];
            for (int d = 0; d < DIM; d++) rli[d] = s->r_lo[DIM*i + d];
            rli[0] += sgn * dh * rli[1];
            double dr[DIM];
            min_image(rli, &s->r_tmp[DIM*i], p->L, p->invL, g_off + sgn * g_try, dr);
            for (int d = 0; d < DIM; d++) { s->dr_na[DIM*i + d] = dr[d] / dh; mean[d] += dr[d] / dh; }
        }
        for (int d = 0; d < DIM; d++) mean[d] /= N;
        for (int i = 0; i < N; i++)
            for (int d = 0; d < DIM; d++) s->dr_na[DIM*i + d] -= mean[d];
        prev_slope = have_prev ? (0.5 * prev_slope + 0.5 * slope) : slope;
        have_prev = 1;

        /* Advance safe state */
        g_lo = g_try; U_lo = U_try; sig_lo = sig_try;
        memcpy(s->r_lo, s->r_tmp, (size_t)nd * sizeof(double));
    }

    res.n_steps = step;
    if (!found_bracket) {
        res.found = 0;
        return res;
    }

    /* Fast bisection inside (g_lo, g_hi] down to relative tolerance btol_rel.
     * On intermediate midpoints, skip the return-to-g_lo quench if the forward
     * step already shows a huge unmistakable jump (dW_diss > 1e-3 or dsig < 0 or dr_max > 0.2).
     * Then ALWAYS verify true irreversibility on the final bracket (g_lo, g_hi]! */
    double btol = fmax(1e-9, p->btol_rel * g_hi);
    int nb = 0;
    while ((g_hi - g_lo) > btol && nb < 40) {
        nb++;
        double g_mid = 0.5 * (g_lo + g_hi);
        double dh_m = g_mid - g_lo;
        memcpy(s->r, s->r_lo, (size_t)nd * sizeof(double));
        affine_shear(s->r, N, sgn * dh_m);
        s->gamma = g_off + sgn * g_mid;
        minimize_branch(s, p, p->ftol);
        double U_mid = s->U, sig_mid = s->sxy;
        memcpy(s->r_mid, s->r, (size_t)nd * sizeof(double));

        double dmax_m, dl2_m, pr_m;
        disp_metrics(s->r_lo, s->r_mid, N, p->L, p->invL, g_off + sgn * g_mid, sgn * dh_m, &dmax_m, &dl2_m, &pr_m);
        double dW_m = 0.5 * p->V * sgn * (sig_lo + sig_mid) * dh_m - (U_mid - U_lo);
        double dsig_m = sgn * (sig_mid - sig_lo);
        (void)dsig_m;

        int irrev = 0;
        if (dW_m > 1e-2 || dmax_m > 0.35) {
            irrev = 1;
        } else {
            /* Return directly back to g_lo to check irreversibility */
            affine_shear(s->r, N, -sgn * dh_m);
            s->gamma = g_off + sgn * g_lo;
            minimize_branch(s, p, p->ftol);
            double db, dlb, prb;
            disp_metrics(s->r_lo, s->r, N, p->L, p->invL, g_off + sgn * g_lo, 0.0, &db, &dlb, &prb);
            double dUb = fabs(s->U - U_lo);
            if (db > p->back_tol_dr || dUb > p->back_tol_dU) irrev = 1;
            else if (db > 0.1 * p->back_tol_dr || dUb > 0.1 * p->back_tol_dU) {
                double ft = fmin(p->ftol * 0.1, 1e-11);
                minimize_branch(s, p, ft);
                disp_metrics(s->r_lo, s->r, N, p->L, p->invL, g_off + sgn * g_lo, 0.0, &db, &dlb, &prb);
                dUb = fabs(s->U - U_lo);
                if (db > p->back_tol_dr || dUb > p->back_tol_dU) irrev = 1;
            }
            if (irrev) { res.d_back = db; res.dU_back = dUb; }
        }
        if (irrev) {
            g_hi = g_mid; U_hi = U_mid; sig_hi = sig_mid;
            memcpy(s->r_hi, s->r_mid, (size_t)nd * sizeof(double));
        } else {
            g_lo = g_mid; U_lo = U_mid; sig_lo = sig_mid;
            memcpy(s->r_lo, s->r_mid, (size_t)nd * sizeof(double));
        }
    }
    /* Verify final bracket irreversibility at g_lo */
    {
        double dh_f = g_hi - g_lo;
        memcpy(s->r, s->r_hi, (size_t)nd * sizeof(double));
        affine_shear(s->r, N, -sgn * dh_f);
        s->gamma = g_off + sgn * g_lo;
        minimize_branch(s, p, p->ftol);
        double dlb, prb;
        disp_metrics(s->r_lo, s->r, N, p->L, p->invL, g_off + sgn * g_lo, 0.0, &res.d_back, &dlb, &prb);
        res.dU_back = fabs(s->U - U_lo);
    }

    res.found = 1;
    res.n_bisect = nb;
    res.x1 = 0.5 * (g_lo + g_hi);
    res.bracket_w = g_hi - g_lo;
    double dh = g_hi - g_lo;
    res.dU_drop = (U_lo + sgn * sig_lo * p->V * dh) - U_hi;
    res.dsig_drop = sgn * (sig_lo - sig_hi);
    disp_metrics(s->r_lo, s->r_hi, N, p->L, p->invL, g_off + sgn * g_hi, sgn * dh,
                 &res.dr_max, &res.dr_l2, &res.pr_inv);

    /* Unload from r_hi all the way back to gamma = g_off to check global irreversibility */
    if (g_lo == 0.0) {
        res.irrev0_dr = res.d_back;
        res.irrev0_dU = res.dU_back;
    } else {
        memcpy(s->r, s->r_hi, (size_t)nd * sizeof(double));
        affine_shear(s->r, N, -sgn * g_hi);
        s->gamma = g_off;
        minimize_branch(s, p, p->ftol);
        double pr0, dl20;
        disp_metrics(r0, s->r, N, p->L, p->invL, g_off, 0.0, &res.irrev0_dr, &dl20, &pr0);
        res.irrev0_dU = U0 - s->U;
    }
    return res;
}

/* Self-test: verify C2 potential smoothness, gradient vs FD, Hessian vs FD,
 * Lees-Edwards invariance, and cubic/kappa vs FD */
static int run_self_test(Params *p) {
    printf("# SELF-TEST DIM=%d pot=%d rho=%.4f rc_factor=%.4f\n", DIM, p->pot, p->rho, p->rc_factor);
    /* 1. Potential continuity at cutoff */
    double sig = 1.0, eps = 1.0;
    double xc = (p->pot == 0 || p->pot == 5) ? ipl_xc : ((p->pot == 1 || p->pot == 2) ? lj_xc : 1.0);
    double rm = xc * sig * (1.0 - 1e-6);
    double u, dur, d2u;
    pair_eval_2(p->pot, rm*rm, sig, eps, &u, &dur, &d2u);
    printf("# cutoff test r=rc*(1-1e-6): u=%.3e du/dr=%.3e d2u=%.3e\n", u, dur*rm, d2u);

    /* 2. Build small config and test gradient, stress, Hessian, tau, kappa */
    int N = 64;
    p->N = N;
    p->V = (double)N / p->rho;
    p->L = pow(p->V, 1.0 / DIM);
    p->invL = 1.0 / p->L;
    p->max_sig = (p->pot == 1 || p->pot == 2) ? 1.0 : 1.6112;
    p->max_rc = p->max_sig * ((p->pot == 3 || p->pot == 4) ? 1.0 : p->rc_factor);
    p->max_gamma_cell = 0.25;
    State s;
    state_alloc(&s, N);
    setup_cells(&s, p);
    rng_seed(42);
    init_config(&s, p);
    double dacc, sacc;
    int old_sw = p->mc_sweeps;
    p->mc_sweeps = 50; p->swap_mode = 1;
    run_mc(&s, p, &dacc, &sacc);
    p->mc_sweeps = old_sw;
    minimize_quench(&s, p, 1e-12);
    double fm = force_max(&s);
    double g_test = 0.03;
    affine_shear(s.r, N, g_test);
    s.gamma = g_test;
    compute_forces(&s, p, 1);
    double U_base = s.U;
    double fd_err = 0.0;
    double h = 1e-6;
    for (int i = 0; i < 10; i++) {
        int idx = (i * 7) % (DIM * N);
        double save = s.r[idx];
        double f_an = s.f[idx];
        s.r[idx] = save + h; compute_forces(&s, p, 0); double Up = s.U;
        s.r[idx] = save - h; compute_forces(&s, p, 0); double Um = s.U;
        s.r[idx] = save;
        double f_fd = -(Up - Um) / (2.0 * h);
        double err = fabs(f_an - f_fd) / (1.0 + fabs(f_an));
        if (err > fd_err) fd_err = err;
    }
    /* Stress vs dU/dgamma */
    compute_forces(&s, p, 1);
    double sxy_an = s.sxy;
    memcpy(s.r_save, s.r, (size_t)DIM * N * sizeof(double));
    double hg = 1e-6;
    affine_shear(s.r, N, hg); s.gamma = g_test + hg; compute_forces(&s, p, 0); double Up = s.U;
    memcpy(s.r, s.r_save, (size_t)DIM * N * sizeof(double));
    affine_shear(s.r, N, -hg); s.gamma = g_test - hg; compute_forces(&s, p, 0); double Um = s.U;
    memcpy(s.r, s.r_save, (size_t)DIM * N * sizeof(double));
    s.gamma = g_test; compute_forces(&s, p, 1);
    double sxy_fd = (Up - Um) / (2.0 * hg * p->V);
    double sxy_err = fabs(sxy_an - sxy_fd) / (1.0 + fabs(sxy_an));

    /* Verlet-list vs O(N^2) exact force check */
    double f_cell[192];
    memcpy(f_cell, s.f, (size_t)DIM * N * sizeof(double));
    compute_forces_exact(&s, p, 1);
    double cell_err = 0.0;
    for (int i = 0; i < DIM * N; i++) {
        double e = fabs(f_cell[i] - s.f[i]);
        if (e > cell_err) cell_err = e;
    }
    double U_cell_err = fabs(U_base - s.U);

    /* Hessian matvec vs finite difference of -force */
    build_hessian_pairs(&s, p, 1);
    double *vx = (double*)malloc((size_t)DIM * N * sizeof(double));
    double *hy = (double*)malloc((size_t)DIM * N * sizeof(double));
    for (int i = 0; i < DIM * N; i++) vx[i] = rng_gauss();
    proj_zero_modes(vx, N);
    double vn = 0.0; for (int i = 0; i < DIM * N; i++) vn += vx[i]*vx[i];
    vn = sqrt(vn); for (int i = 0; i < DIM * N; i++) vx[i] /= vn;
    hess_matvec(&s, vx, hy);
    memcpy(s.r_save, s.r, (size_t)DIM * N * sizeof(double));
    double hh = 1e-6;
    for (int i = 0; i < DIM * N; i++) s.r[i] = s.r_save[i] + hh * vx[i];
    compute_forces(&s, p, 0);
    double *fp_v = (double*)malloc((size_t)DIM * N * sizeof(double));
    memcpy(fp_v, s.f, (size_t)DIM * N * sizeof(double));
    for (int i = 0; i < DIM * N; i++) s.r[i] = s.r_save[i] - hh * vx[i];
    compute_forces(&s, p, 0);
    double hess_err = 0.0;
    for (int i = 0; i < DIM * N; i++) {
        double hfd = -(fp_v[i] - s.f[i]) / (2.0 * hh);
        double e = fabs(hy[i] - hfd) / (1.0 + fabs(hfd));
        if (e > hess_err) hess_err = e;
    }
    memcpy(s.r, s.r_save, (size_t)DIM * N * sizeof(double));

    /* Cubic coefficient tau and kappa vs FD along vx */
    double tau_an, kap_an, prv;
    cubic_and_coupling(&s, vx, &tau_an, &kap_an, &prv);
    double hd = 2e-4;
    for (int i = 0; i < DIM * N; i++) s.r[i] = s.r_save[i] + hd * vx[i];
    compute_forces(&s, p, 0); double Up1 = s.U;
    for (int i = 0; i < DIM * N; i++) s.r[i] = s.r_save[i] + 2*hd * vx[i];
    compute_forces(&s, p, 0); double Up2 = s.U;
    for (int i = 0; i < DIM * N; i++) s.r[i] = s.r_save[i] - hd * vx[i];
    compute_forces(&s, p, 0); double Um1 = s.U;
    for (int i = 0; i < DIM * N; i++) s.r[i] = s.r_save[i] - 2*hd * vx[i];
    compute_forces(&s, p, 0); double Um2 = s.U;
    double tau_fd = (Up2 - 2*Up1 + 2*Um1 - Um2) / (2.0 * hd * hd * hd);
    double tau_err = fabs(tau_an - tau_fd) / (1.0 + fabs(tau_fd));

    /* kappa vs d(-f.vx)/dgamma */
    memcpy(s.r, s.r_save, (size_t)DIM * N * sizeof(double));
    affine_shear(s.r, N, hg); s.gamma = g_test + hg; compute_forces(&s, p, 0);
    double dfp = 0.0; for (int i = 0; i < DIM * N; i++) dfp += (-s.f[i]) * vx[i];
    memcpy(s.r, s.r_save, (size_t)DIM * N * sizeof(double));
    affine_shear(s.r, N, -hg); s.gamma = g_test - hg; compute_forces(&s, p, 0);
    double dfm = 0.0; for (int i = 0; i < DIM * N; i++) dfm += (-s.f[i]) * vx[i];
    double kap_fd = (dfp - dfm) / (2.0 * hg);
    double kap_err = fabs(kap_an - kap_fd) / (1.0 + fabs(kap_fd));

    /* Eigenvalue check at quenched minimum */
    memcpy(s.r, s.r_save, (size_t)DIM * N * sizeof(double));
    s.gamma = 0.0; minimize_quench(&s, p, 1e-12);
    build_hessian_pairs(&s, p, 1);
    double lam0 = lowest_eig_lanczos(&s, vx, 80);

    /* Verify fast Verlet-MC particle energy matches particle_energy to machine precision */
    s.gamma = 0.0;
    build_cells(&s, p);
    MCNList mcnl_t;
    mcnl_init(&mcnl_t, N, p->max_rc, 0.55);
    mcnl_build(&mcnl_t, &s, p);
    double mcnl_err = 0.0;
    for (int i = 0; i < N; i++) {
        double e1 = particle_energy(&s, p, i, &s.r[DIM*i], s.sig[i], s.type[i]);
        double e2 = particle_energy_mcnl(&mcnl_t, &s, p, i, &s.r[DIM*i], s.sig[i], s.type[i]);
        double e = fabs(e1 - e2);
        if (e > mcnl_err) mcnl_err = e;
    }
    mcnl_free(&mcnl_t);

    printf("# grad_fd_err=%.3e sxy_fd_err=%.3e cell_f_err=%.3e cell_U_err=%.3e mcnl_err=%.3e\n",
           fd_err, sxy_err, cell_err, U_cell_err, mcnl_err);
    printf("# hess_fd_err=%.3e tau_fd_err=%.3e (an=%.4f fd=%.4f) kap_fd_err=%.3e (an=%.4f fd=%.4f)\n",
           hess_err, tau_err, tau_an, tau_fd, kap_err, kap_an, kap_fd);
    printf("# quench_fmax=%.3e lam0=%.6e muA=%.4f press=%.4f\n", fm, lam0, s.muA, s.press);

    free(vx); free(hy); free(fp_v);
    state_free(&s);
    int bad = (fd_err > 1e-6 || sxy_err > 1e-6 || cell_err > 1e-11 || mcnl_err > 1e-11 || hess_err > 1e-5 || tau_err > 1e-3 || kap_err > 1e-5);
    printf("# SELF-TEST %s\n", bad ? "FAILED" : "PASSED");
    return bad;
}

static void print_usage(void) {
    printf("Usage: aqs_x1 --N N --pot 0..5 --rho R --Tp T --samples M [opts]\n");
    printf("  --mc-sweeps K  --swap 0|1  --md 0|1 --md-dt DT --md-steps S\n");
    printf("  --h0 H  --hmin H  --xmax X  --ftol TOL  --check-every K\n");
    printf("  --seed S  --eig-check 0|1  --both-dirs 0|1  --zero-sig0 0|1  --self-test\n");
    printf("  --rc-factor R  --nonadd E  --back-dr D  --back-dU U  --work-tol W\n");
}

int main(int argc, char **argv) {
    Params p;
    memset(&p, 0, sizeof(p));
    p.N = 256; p.pot = 0; p.rho = (DIM == 2) ? 1.0 : 1.0;
    p.Tp = 0.5; p.mc_sweeps = 400; p.swap_mode = 1;
    p.use_md = 0; p.md_dt = 0.005; p.md_steps = 4000;
    p.ftol = 1e-11; p.h0 = 0.0; p.h_min = 0.0; p.x_max = 0.25;
    p.back_tol_dr = 1e-4; p.back_tol_dU = 1e-8;
    p.diag_dU_work = 1e-6;
    p.btol_rel = 5e-4;
    p.eig_k = 200;
    p.check_every = 5;
    p.eps_nonadd = 0.2; p.rc_factor = 1.25;
    p.max_gamma_cell = 0.25;
    p.samples = 100; p.seed_base = 1;
    p.lbfgs_m = 12; p.fire_max = 20000; p.lbfgs_max = 2000;
    p.mc_disp_init = 200;

    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "--N") && i+1 < argc) p.N = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--pot") && i+1 < argc) p.pot = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--rho") && i+1 < argc) p.rho = atof(argv[++i]);
        else if (!strcmp(argv[i], "--Tp") && i+1 < argc) p.Tp = atof(argv[++i]);
        else if (!strcmp(argv[i], "--samples") && i+1 < argc) p.samples = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--mc-sweeps") && i+1 < argc) p.mc_sweeps = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--swap") && i+1 < argc) p.swap_mode = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--md") && i+1 < argc) p.use_md = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--md-dt") && i+1 < argc) p.md_dt = atof(argv[++i]);
        else if (!strcmp(argv[i], "--md-steps") && i+1 < argc) p.md_steps = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--ftol") && i+1 < argc) p.ftol = atof(argv[++i]);
        else if (!strcmp(argv[i], "--h0") && i+1 < argc) p.h0 = atof(argv[++i]);
        else if (!strcmp(argv[i], "--hmin") && i+1 < argc) p.h_min = atof(argv[++i]);
        else if (!strcmp(argv[i], "--xmax") && i+1 < argc) p.x_max = atof(argv[++i]);
        else if (!strcmp(argv[i], "--check-every") && i+1 < argc) p.check_every = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--seed") && i+1 < argc) p.seed_base = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--eig-check") && i+1 < argc) p.eig_check = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--both-dirs") && i+1 < argc) p.both_dirs = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--zero-sig0") && i+1 < argc) p.zero_sig0 = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--rc-factor") && i+1 < argc) p.rc_factor = atof(argv[++i]);
        else if (!strcmp(argv[i], "--nonadd") && i+1 < argc) p.eps_nonadd = atof(argv[++i]);
        else if (!strcmp(argv[i], "--back-dr") && i+1 < argc) p.back_tol_dr = atof(argv[++i]);
        else if (!strcmp(argv[i], "--back-dU") && i+1 < argc) p.back_tol_dU = atof(argv[++i]);
        else if (!strcmp(argv[i], "--work-tol") && i+1 < argc) p.diag_dU_work = atof(argv[++i]);
        else if (!strcmp(argv[i], "--btol-rel") && i+1 < argc) p.btol_rel = atof(argv[++i]);
        else if (!strcmp(argv[i], "--lbfgs-m") && i+1 < argc) p.lbfgs_m = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--lbfgs-max") && i+1 < argc) p.lbfgs_max = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--eig-k") && i+1 < argc) p.eig_k = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--mc-fast") && i+1 < argc) p.mc_fast = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--pre-eq") && i+1 < argc) p.pre_eq = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--dsig-max") && i+1 < argc) p.dsig_max = atof(argv[++i]);
        else if (!strcmp(argv[i], "--eq-diag") && i+1 < argc) p.eq_diag = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--self-test")) p.self_test = 1;
        else if (!strcmp(argv[i], "--help")) { print_usage(); return 0; }
        else { fprintf(stderr, "Unknown arg: %s\n", argv[i]); return 1; }
    }

    if (p.pot == 1 || p.pot == 2) {
        if (p.rc_factor < 1.5) p.rc_factor = 2.5;
    }
    if (p.pot == 5) p.eps_nonadd = 0.0;
    if (p.pot == 3 || p.pot == 4) p.rc_factor = 1.0;

    init_pot_consts(&p);

    if (p.self_test) {
        return run_self_test(&p);
    }

    p.V = (double)p.N / p.rho;
    p.L = pow(p.V, 1.0 / DIM);
    p.invL = 1.0 / p.L;
    p.max_sig = (p.pot == 1 || p.pot == 2) ? 1.0 : (0.5 * (1.0 + 0.45) / 0.45);
    p.max_rc = p.max_sig * ((p.pot == 3 || p.pot == 4) ? 1.0 : p.rc_factor);
    if (p.h0 <= 0.0) {
        /* Default initial step scaled to ~0.08 * expected median x1 */
        p.h0 = 0.04 * pow((double)p.N / 256.0, -0.6);
        if (p.h0 > 0.02) p.h0 = 0.02;
    }
    if (p.h_min <= 0.0) p.h_min = p.h0 * 0.05;
    if (p.x_max < 20.0 * p.h0) p.x_max = fmin(0.4, 200.0 * p.h0);
    p.max_gamma_cell = p.x_max + 0.02;
    if (p.max_gamma_cell > 0.5) p.max_gamma_cell = 0.5;

    printf("# DIM=%d N=%d pot=%d rho=%.6f L=%.6f Tp=%.6f mc=%d swap=%d md=%d dt=%.5f md_steps=%d mc_fast=%d pre_eq=%d dsig_max=%.2f\n",
           DIM, p.N, p.pot, p.rho, p.L, p.Tp, p.mc_sweeps, p.swap_mode, p.use_md, p.md_dt, p.md_steps, p.mc_fast, p.pre_eq, p.dsig_max);
    printf("# ftol=%.2e h0=%.6e hmin=%.6e xmax=%.6f check_every=%d work_tol=%.2e back_dr=%.2e back_dU=%.2e rc=%.4f nonadd=%.3f\n",
           p.ftol, p.h0, p.h_min, p.x_max, p.check_every, p.diag_dU_work, p.back_tol_dr, p.back_tol_dU, p.rc_factor, p.eps_nonadd);
    if (p.eq_diag) {
        int all_t[] = {200, 500, 1000, 2000, 4000, 8000, 15000, 25000, 50000, 100000};
        int nt = 10;
        while (nt > 0 && all_t[nt-1] > p.mc_sweeps) nt--;
        if (nt == 0 || all_t[nt-1] < p.mc_sweeps) { all_t[nt++] = p.mc_sweeps; }
        double *eliq = (double*)calloc((size_t)nt * p.samples, sizeof(double));
        double *eis  = (double*)calloc((size_t)nt * p.samples, sizeof(double));
        double *Fs   = (double*)calloc((size_t)nt * p.samples, sizeof(double));
        double *rref = (double*)malloc((size_t)DIM * p.N * sizeof(double));
        State s, sq; state_alloc(&s, p.N); state_alloc(&sq, p.N);
        setup_cells(&s, &p); setup_cells(&sq, &p);
        double skin = (p.Tp < 0.2) ? 0.65 : 0.85;
        MCNList nl; mcnl_init(&nl, p.N, p.max_rc, skin);
        clock_t t0 = clock();
        for (int m = 0; m < p.samples; m++) {
            uint64_t sd = (uint64_t)p.seed_base * 1000003ULL + (uint64_t)m * 999983ULL + (uint64_t)p.N * 131ULL + (uint64_t)p.pot * 97ULL;
            rng_seed(sd);
            init_config(&s, &p);
            mcnl_build(&nl, &s, &p);
            long long dt=0, da=0, st=0, sa=0;
            if (p.pre_eq == 1) {
                double dh = 0.25;
                run_mc_mcnl_sweeps(&nl, &s, &p, fmax(2.0, p.Tp), 300, &dh, 300, p.dsig_max, &dt, &da, &st, &sa);
                if (p.Tp < 0.20) {
                    double dm = 0.14;
                    run_mc_mcnl_sweeps(&nl, &s, &p, 0.14, 1000, &dm, 300, p.dsig_max, &dt, &da, &st, &sa);
                }
            } else if (p.pre_eq == 2) {
                double dh = 0.25;
                run_mc_mcnl_sweeps(&nl, &s, &p, 2.0, 300, &dh, 300, p.dsig_max, &dt, &da, &st, &sa);
                double dm = 0.14;
                run_mc_mcnl_sweeps(&nl, &s, &p, 0.14, 1000, &dm, 300, p.dsig_max, &dt, &da, &st, &sa);
                double dc = 0.08;
                run_mc_mcnl_sweeps(&nl, &s, &p, 0.05, 25000, &dc, 500, p.dsig_max, &dt, &da, &st, &sa);
            }
            memcpy(rref, s.r, (size_t)DIM * p.N * sizeof(double));
            double delta = (p.Tp < 0.2) ? 0.09 : 0.18;
            int cur = 0;
            for (int ti = 0; ti < nt; ti++) {
                int chunk = all_t[ti] - cur;
                int adapt_n = (cur < 500) ? ((500 - cur < chunk) ? (500 - cur) : chunk) : 0;
                run_mc_mcnl_sweeps(&nl, &s, &p, p.Tp, chunk, &delta, adapt_n, p.dsig_max, &dt, &da, &st, &sa);
                cur = all_t[ti];
                memcpy(sq.r, s.r, (size_t)DIM * p.N * sizeof(double));
                memcpy(sq.sig, s.sig, (size_t)p.N * sizeof(double));
                memcpy(sq.type, s.type, (size_t)p.N * sizeof(int));
                sq.gamma = 0.0; sq.nl_valid = 0;
                compute_forces(&sq, &p, 0);
                eliq[ti*p.samples + m] = sq.U / p.N;
                minimize_quench(&sq, &p, p.ftol);
                compute_forces(&sq, &p, 0);
                eis[ti*p.samples + m] = sq.U / p.N;
                Fs[ti*p.samples + m] = calc_Fs_g0(rref, s.r, p.N, p.L, 2.0 * M_PI);
            }
        }
        printf("sweeps e_liq se_eliq e_is se_eis d_eis_prev se_deis Fs_2pi\n");
        for (int ti = 0; ti < nt; ti++) {
            double ml=0, mi=0, mf=0, sl=0, si=0, md=0, sd=0;
            for (int m = 0; m < p.samples; m++) { ml += eliq[ti*p.samples+m]; mi += eis[ti*p.samples+m]; mf += Fs[ti*p.samples+m]; }
            ml /= p.samples; mi /= p.samples; mf /= p.samples;
            for (int m = 0; m < p.samples; m++) {
                double dl = eliq[ti*p.samples+m]-ml; sl += dl*dl;
                double di = eis[ti*p.samples+m]-mi; si += di*di;
            }
            sl = (p.samples > 1) ? sqrt(sl/(p.samples*(p.samples-1))) : 0.0;
            si = (p.samples > 1) ? sqrt(si/(p.samples*(p.samples-1))) : 0.0;
            if (ti > 0) {
                for (int m = 0; m < p.samples; m++) md += eis[ti*p.samples+m] - eis[(ti-1)*p.samples+m];
                md /= p.samples;
                for (int m = 0; m < p.samples; m++) { double dd = (eis[ti*p.samples+m] - eis[(ti-1)*p.samples+m]) - md; sd += dd*dd; }
                sd = (p.samples > 1) ? sqrt(sd/(p.samples*(p.samples-1))) : 0.0;
            }
            printf("%d %.8f %.8f %.8f %.8f %.8f %.8f %.6f\n", all_t[ti], ml, sl, mi, si, md, sd, mf);
        }
        double elapsed = (double)(clock() - t0) / CLOCKS_PER_SEC;
        printf("# ELAPSED_SEC=%.3f SAMPLES=%d\n", elapsed, p.samples);
        mcnl_free(&nl); state_free(&s); state_free(&sq); free(eliq); free(eis); free(Fs); free(rref);
        return 0;
    }
    if (p.eig_check) {
        printf("sample dir found x1 e_is press sig0 dU_drop dsig_drop dr_max dr_l2 pr_inv irrev0_dU irrev0_dr d_back dU_back nsteps nbisect bw trig lam0 tau0 kap0 pr_v0 lam_90 lam_98 lam_995\n");
    } else {
        printf("sample dir found x1 e_is press sig0 dU_drop dsig_drop dr_max dr_l2 pr_inv irrev0_dU irrev0_dr d_back dU_back nsteps nbisect bw trig\n");
    }

    State s;
    state_alloc(&s, p.N);
    setup_cells(&s, &p);
    double *eigv = p.eig_check ? (double*)malloc((size_t)DIM * p.N * sizeof(double)) : NULL;
    clock_t t0 = clock();

    for (int m = 0; m < p.samples; m++) {
        uint64_t sd = (uint64_t)p.seed_base * 1000003ULL + (uint64_t)m * 999983ULL + (uint64_t)p.N * 131ULL + (uint64_t)p.pot * 97ULL;
        rng_seed(sd);
        init_config(&s, &p);
        double dacc = 0.0, sacc = 0.0;
        if (p.use_md) run_langevin_md(&s, &p);
        else if (p.mc_fast) run_mc_fast(&s, &p, &dacc, &sacc);
        else run_mc(&s, &p, &dacc, &sacc);
        s.nl_valid = 0;
        minimize_quench(&s, &p, p.ftol);
        for (int i = 0; i < p.N; i++) wrap_pos(&s.r[DIM*i], p.L, p.invL, 0.0);
        compute_forces(&s, &p, 1);

        /* Optional: relax box tilt gamma to zero initial shear stress (isotropic stress tensor) */
        p.g_off = 0.0;
        if (p.zero_sig0) {
            double gcur = 0.0;
            for (int z = 0; z < 25; z++) {
                if (fabs(s.sxy) < 1e-8) break;
                double dg = -s.sxy / 8.0;
                if (dg > 0.015) dg = 0.015;
                if (dg < -0.015) dg = -0.015;
                if (fabs(gcur + dg) > 0.12) break;
                affine_shear(s.r, p.N, dg);
                gcur += dg;
                s.gamma = gcur;
                minimize_branch(&s, &p, p.ftol);
                compute_forces(&s, &p, 1);
            }
            p.g_off = gcur;
            s.gamma = gcur;
        }

        double U0 = s.U, e_is = U0 / p.N, press0 = s.press, sig0 = s.sxy;
        memcpy(s.r_save, s.r, (size_t)DIM * p.N * sizeof(double));

        double lam0 = 0.0, tau0 = 0.0, kap0 = 0.0, prv0 = 0.0;
        if (p.eig_check) {
            build_hessian_pairs(&s, &p, 1);
            lam0 = lowest_eig_lanczos(&s, eigv, p.eig_k);
            cubic_and_coupling(&s, eigv, &tau0, &kap0, &prv0);
        }

        int ndir = p.both_dirs ? 2 : 1;
        for (int di = 0; di < ndir; di++) {
            int dir = (di == 0) ? 1 : -1;
            EventRes res = find_first_event(&s, &p, s.r_save, U0, sig0, dir);
            if (p.eig_check) {
                double lam_f[3] = {0, 0, 0};
                double fracs[3] = {0.90, 0.98, 0.995};
                if (res.found) {
                    for (int fi = 0; fi < 3; fi++) {
                        double gf = dir * fracs[fi] * res.x1;
                        memcpy(s.r, s.r_save, (size_t)DIM * p.N * sizeof(double));
                        /* Follow branch in 10 small steps for safety when far */
                        double gcur = p.g_off;
                        int nsub = 15;
                        for (int q = 1; q <= nsub; q++) {
                            double gn = p.g_off + gf * ((double)q / nsub);
                            affine_shear(s.r, p.N, gn - gcur);
                            s.gamma = gn;
                            minimize_branch(&s, &p, p.ftol);
                            gcur = gn;
                        }
                        build_hessian_pairs(&s, &p, 0);
                        lam_f[fi] = lowest_eig_lanczos(&s, NULL, p.eig_k);
                    }
                }
                printf("%d %d %d %.10e %.8f %.6f %.6e %.6e %.6e %.6e %.6e %.4f %.6e %.6e %.6e %.6e %d %d %.3e %d %.8e %.6e %.6e %.4f %.8e %.8e %.8e\n",
                       m, dir, res.found, res.x1, e_is, press0, sig0,
                       res.dU_drop, res.dsig_drop, res.dr_max, res.dr_l2, res.pr_inv,
                       res.irrev0_dU, res.irrev0_dr, res.d_back, res.dU_back,
                       res.n_steps, res.n_bisect, res.bracket_w, res.trigger_type,
                       lam0, tau0, kap0, prv0, lam_f[0], lam_f[1], lam_f[2]);
            } else {
                printf("%d %d %d %.10e %.8f %.6f %.6e %.6e %.6e %.6e %.6e %.4f %.6e %.6e %.6e %.6e %d %d %.3e %d\n",
                       m, dir, res.found, res.x1, e_is, press0, sig0,
                       res.dU_drop, res.dsig_drop, res.dr_max, res.dr_l2, res.pr_inv,
                       res.irrev0_dU, res.irrev0_dr, res.d_back, res.dU_back,
                       res.n_steps, res.n_bisect, res.bracket_w, res.trigger_type);
            }
            if ((m & 15) == 15) fflush(stdout);
        }
    }
    double elapsed = (double)(clock() - t0) / CLOCKS_PER_SEC;
    printf("# ELAPSED_SEC=%.3f SAMPLES=%d FCALLS=%ld NL_BUILDS=%ld LBFGS_IT=%ld FIRE_FB=%ld\n",
           elapsed, p.samples, s.n_fcalls, s.n_nl_builds, s.n_lbfgs_it, s.n_fire_fb);
    free(eigv);
    state_free(&s);
    return 0;
}
