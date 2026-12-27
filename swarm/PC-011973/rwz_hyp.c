/*
 * Hyperboloidal-compactified 1+1 Regge-Wheeler / Zerilli (RWZ) time-domain solver
 * in Schwarzschild spacetime (M = 1), extracting waves directly at future null infinity (Scri+)
 * as well as optional finite tortoise radii.
 *
 * Coordinates:
 *   For rho <= Rm:   r* = rho,  tau = t  (standard tortoise coordinates)
 *   For Rm < rho <= S:  u = (rho - Rm)/L,  L = S - Rm,  Omega(u) = 1 - u^p (p=8, C^7)
 *                       rstar(rho) = Rm + L * u / Omega(u)
 *                       tau = t - h(rstar),  dh/drstar = 1 - 1/J,  J = drstar/drho
 *   Exact identity everywhere:  tau - rho == t - r* (retarded time at Scri+ is u_ret = tau - S).
 *
 * PDE (after dividing by 1 - H^2 = (2J - 1)/J^2):
 *   d_tau Psi = Pi
 *   d_tau Pi  = -a_adv * d_rho Pi + a_diff * d_rho^2 Psi - a_damp * (Pi + d_rho Psi) - a_V * Psi + S_eff
 *
 * Usage:
 *   ./rwz_hyp free  l parity r0_g sig_g amp dt_cfl dr rmin Rm S tmax out.txt
 *   ./rwz_hyp src   l parity src_file sigma dt_cfl dr rmin Rm S tmax out.txt [obs_rstar1 obs_rstar2]
 *     where parity=0 even (Zerilli), parity=1 odd (Regge-Wheeler).
 *     src_file columns: t  rstar  F_re  F_im  G_re  G_im
 *       representing S(t, r*) = F(t)*delta_sigma(r*-r*p) + G(t)*d_{r*} delta_sigma(r*-r*p).
 *     (All trajectory points must lie in [rmin + 5*sigma, Rm - 5*sigma].)
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static double invert_rstar(double rs) {
    /* Solve r + 2 ln(r/2 - 1) = rs for r > 2 (M = 1) */
    double r;
    if (rs < -2.0) {
        /* r = 2 + eps, eps = 2 exp((rs - 2)/2) */
        double eps = 2.0 * exp(0.5 * (rs - 2.0));
        if (eps < 1e-15) return 2.0;
        r = 2.0 + eps;
        for (int k = 0; k < 20; k++) {
            double e = r - 2.0;
            double f = r + 2.0 * log(0.5 * e) - rs;
            double df = 1.0 + 2.0 / e;
            double step = f / df;
            r -= step;
            if (r <= 2.0) r = 2.0 + 0.5 * e;
            if (fabs(step) < 1e-15 * r) break;
        }
        return r;
    } else if (rs < 8.0) {
        r = (rs < 0.0) ? 2.5 : (rs + 2.0) * 0.8 + 2.0;
        if (r < 2.1) r = 2.1;
    } else {
        r = rs - 2.0 * log(0.5 * rs);
        if (r < 2.1) r = 2.1;
    }
    for (int k = 0; k < 30; k++) {
        double f = r + 2.0 * log(0.5 * r - 1.0) - rs;
        double df = r / (r - 2.0);
        double step = f / df;
        r -= step;
        if (r <= 2.0) r = 2.0 + 1e-12;
        if (fabs(step) < 1e-14 * r) break;
    }
    return r;
}

static double Vtilde_fn(double xi, int ell, int parity) {
    /* V(r) = xi^2 * Vtilde(xi), where xi = 1/r, M = 1 */
    double f = 1.0 - 2.0 * xi;
    if (f <= 0.0) return 0.0;
    if (parity == 1) {
        return f * ((double)(ell * (ell + 1)) - 6.0 * xi);
    } else {
        double n = 0.5 * (double)((ell - 1) * (ell + 2));
        double num = 2.0 * n * n * (n + 1.0)
                   + 6.0 * n * n * xi
                   + 18.0 * n * xi * xi
                   + 18.0 * xi * xi * xi;
        double den = n + 3.0 * xi;
        return f * num / (den * den);
    }
}

typedef struct {
    int N;
    double *t, *rs, *Fr, *Fi, *Gr, *Gi;
    double t0, t1, dt_s;
    int uniform;
} SrcTable;

static SrcTable load_src(const char *path) {
    SrcTable st;
    memset(&st, 0, sizeof(st));
    FILE *fp = fopen(path, "r");
    if (!fp) { fprintf(stderr, "Cannot open %s\n", path); exit(1); }
    int cap = 65536;
    st.t  = (double*)malloc(cap * sizeof(double));
    st.rs = (double*)malloc(cap * sizeof(double));
    st.Fr = (double*)malloc(cap * sizeof(double));
    st.Fi = (double*)malloc(cap * sizeof(double));
    st.Gr = (double*)malloc(cap * sizeof(double));
    st.Gi = (double*)malloc(cap * sizeof(double));
    char line[512];
    int n = 0;
    while (fgets(line, sizeof(line), fp)) {
        if (line[0] == '#' || line[0] == '\n') continue;
        double a, b, c, d, e, f;
        if (sscanf(line, "%lf %lf %lf %lf %lf %lf", &a, &b, &c, &d, &e, &f) == 6) {
            if (n >= cap) {
                cap *= 2;
                st.t  = (double*)realloc(st.t,  cap * sizeof(double));
                st.rs = (double*)realloc(st.rs, cap * sizeof(double));
                st.Fr = (double*)realloc(st.Fr, cap * sizeof(double));
                st.Fi = (double*)realloc(st.Fi, cap * sizeof(double));
                st.Gr = (double*)realloc(st.Gr, cap * sizeof(double));
                st.Gi = (double*)realloc(st.Gi, cap * sizeof(double));
            }
            st.t[n]=a; st.rs[n]=b; st.Fr[n]=c; st.Fi[n]=d; st.Gr[n]=e; st.Gi[n]=f;
            n++;
        }
    }
    fclose(fp);
    st.N = n;
    if (n < 2) { fprintf(stderr, "Source table too small\n"); exit(1); }
    st.t0 = st.t[0]; st.t1 = st.t[n-1];
    st.dt_s = st.t[1] - st.t[0];
    st.uniform = 1;
    for (int i = 1; i < n-1; i++) {
        if (fabs((st.t[i+1]-st.t[i]) - st.dt_s) > 1e-9 * (fabs(st.dt_s) + 1.0)) {
            st.uniform = 0; break;
        }
    }
    return st;
}

static int interp_src(const SrcTable *st, double t, double *rs, double *Fr, double *Fi, double *Gr, double *Gi) {
    if (t < st->t0 || t > st->t1) return 0;
    int i;
    if (st->uniform) {
        i = (int)((t - st->t0) / st->dt_s);
        if (i < 0) i = 0;
        if (i >= st->N - 1) i = st->N - 2;
    } else {
        int lo = 0, hi = st->N - 1;
        while (hi - lo > 1) {
            int mid = (lo + hi) >> 1;
            if (st->t[mid] <= t) lo = mid; else hi = mid;
        }
        i = lo;
    }
    /* Use 4-point Lagrange interpolation when possible for O(dt^4) smoothness */
    int i0 = i - 1;
    if (i0 < 0) i0 = 0;
    if (i0 + 3 >= st->N) i0 = st->N - 4;
    if (i0 >= 0 && st->N >= 4) {
        double x[4], w[4];
        for (int k = 0; k < 4; k++) x[k] = st->t[i0 + k];
        for (int k = 0; k < 4; k++) {
            w[k] = 1.0;
            for (int j = 0; j < 4; j++) if (j != k) w[k] *= (t - x[j]) / (x[k] - x[j]);
        }
        *rs = *Fr = *Fi = *Gr = *Gi = 0.0;
        for (int k = 0; k < 4; k++) {
            int idx = i0 + k;
            *rs += w[k] * st->rs[idx];
            *Fr += w[k] * st->Fr[idx];
            *Fi += w[k] * st->Fi[idx];
            *Gr += w[k] * st->Gr[idx];
            *Gi += w[k] * st->Gi[idx];
        }
    } else {
        double alpha = (t - st->t[i]) / (st->t[i+1] - st->t[i]);
        double b = 1.0 - alpha;
        *rs = b * st->rs[i] + alpha * st->rs[i+1];
        *Fr = b * st->Fr[i] + alpha * st->Fr[i+1];
        *Fi = b * st->Fi[i] + alpha * st->Fi[i+1];
        *Gr = b * st->Gr[i] + alpha * st->Gr[i+1];
        *Gi = b * st->Gi[i] + alpha * st->Gi[i+1];
    }
    return 1;
}

static inline double d1_4(const double *f, int i, int N, double inv_h) {
    if (i >= 2 && i <= N - 3)
        return (f[i-2] - 8.0*f[i-1] + 8.0*f[i+1] - f[i+2]) * (inv_h / 12.0);
    else if (i == 0)
        return (-25.0*f[0] + 48.0*f[1] - 36.0*f[2] + 16.0*f[3] - 3.0*f[4]) * (inv_h / 12.0);
    else if (i == 1)
        return (-3.0*f[0] - 10.0*f[1] + 18.0*f[2] - 6.0*f[3] + f[4]) * (inv_h / 12.0);
    else if (i == N - 2)
        return (-f[N-5] + 6.0*f[N-4] - 18.0*f[N-3] + 10.0*f[N-2] + 3.0*f[N-1]) * (inv_h / 12.0);
    else
        return (3.0*f[N-5] - 16.0*f[N-4] + 36.0*f[N-3] - 48.0*f[N-2] + 25.0*f[N-1]) * (inv_h / 12.0);
}

static inline double d2_4(const double *f, int i, int N, double inv_h2) {
    if (i >= 2 && i <= N - 3)
        return (-f[i-2] + 16.0*f[i-1] - 30.0*f[i] + 16.0*f[i+1] - f[i+2]) * (inv_h2 / 12.0);
    else if (i == 0)
        return (45.0*f[0] - 154.0*f[1] + 214.0*f[2] - 156.0*f[3] + 61.0*f[4] - 10.0*f[5]) * (inv_h2 / 12.0);
    else if (i == 1)
        return (10.0*f[0] - 15.0*f[1] - 4.0*f[2] + 14.0*f[3] - 6.0*f[4] + f[5]) * (inv_h2 / 12.0);
    else if (i == N - 2)
        return (f[N-6] - 6.0*f[N-5] + 14.0*f[N-4] - 4.0*f[N-3] - 15.0*f[N-2] + 10.0*f[N-1]) * (inv_h2 / 12.0);
    else
        return (-10.0*f[N-6] + 61.0*f[N-5] - 156.0*f[N-4] + 214.0*f[N-3] - 154.0*f[N-2] + 45.0*f[N-1]) * (inv_h2 / 12.0);
}

static inline double diss6(const double *p, int i) {
    return p[i-3] - 6.0*p[i-2] + 15.0*p[i-1] - 20.0*p[i] + 15.0*p[i+1] - 6.0*p[i+2] + p[i+3];
}

static inline double centered_d2_4(const double *f, int i, double inv_h2) {
    return (-f[i-2] + 16.0*f[i-1] - 30.0*f[i] + 16.0*f[i+1] - f[i+2]) * (inv_h2 / 12.0);
}

static inline double centered_d1_4(const double *f, int i, double inv_h) {
    return (f[i-2] - 8.0*f[i-1] + 8.0*f[i+1] - f[i+2]) * (inv_h / 12.0);
}

/* Global grid params */
static int G_N;
static double G_dr, G_inv_dr, G_inv_dr2, G_rmin, G_Rm, G_eps_ko;
static double *G_a_adv, *G_a_diff, *G_a_damp, *G_a_V;
static int G_has_src;
static SrcTable G_src;
static double G_sigma;
static int G_i_rm;

static void compute_rhs_comp(double tau, const double *restrict psi, const double *restrict pi,
                             double *restrict dpsi, double *restrict dpi, int is_imag) {
    int N = G_N;
    double inv_h = G_inv_dr, inv_h2 = G_inv_dr2;
    double ko = G_eps_ko * inv_h / 64.0;

    /* Split the stencils into uniform loops for single-core vectorization.
     * Points 0,1,2 and N-3,N-2,N-1 require special boundary/KO handling.
     * All grids here have G_i_rm >= 3, G_i_rm < N-3. */
    dpsi[0] = d1_4(psi, 0, N, inv_h);
    dpi[0]  = d1_4(pi,  0, N, inv_h);
    for (int i = 1; i < 3; i++) {
        dpsi[i] = pi[i];
        dpi[i] = d2_4(psi, i, N, inv_h2) - G_a_V[i] * psi[i];
    }
    for (int i = 3; i <= G_i_rm; i++) {
        dpsi[i] = pi[i] + ko * diss6(psi,i);
        dpi[i] = centered_d2_4(psi,i,inv_h2) - G_a_V[i] * psi[i] + ko * diss6(pi,i);
    }
    for (int i = G_i_rm+1; i <= N-4; i++) {
        dpsi[i] = pi[i] + ko * diss6(psi,i);
        dpi[i] = -G_a_adv[i] * centered_d1_4(pi,i,inv_h)
                + G_a_diff[i] * centered_d2_4(psi,i,inv_h2)
                - G_a_damp[i] * (pi[i] + centered_d1_4(psi,i,inv_h))
                - G_a_V[i] * psi[i] + ko * diss6(pi,i);
    }
    for (int i = N-3; i <= N-2; i++) {
        dpsi[i] = pi[i];
        dpi[i] = -G_a_adv[i] * d1_4(pi,i,N,inv_h)
                + G_a_diff[i] * d2_4(psi,i,N,inv_h2)
                - G_a_damp[i] * (pi[i] + d1_4(psi,i,N,inv_h))
                - G_a_V[i] * psi[i];
    }
    dpsi[N-1] = pi[N-1];
    dpi[N-1] = -d1_4(pi,N-1,N,inv_h) - G_a_V[N-1] * psi[N-1];

    if (G_has_src) {
        double rsp, Fr, Fi, Gr, Gi;
        if (interp_src(&G_src, tau, &rsp, &Fr, &Fi, &Gr, &Gi)) {
            double F = is_imag ? Fi : Fr;
            double G = is_imag ? Gi : Gr;
            double sig = G_sigma;
            double inv_s2 = 1.0 / (sig * sig);
            double norm = 1.0 / (sqrt(2.0 * M_PI) * sig);
            int ilo = (int)floor((rsp - 10.0 * sig - G_rmin) * inv_h);
            int ihi = (int)ceil ((rsp + 10.0 * sig - G_rmin) * inv_h);
            if (ilo < 1) ilo = 1;
            if (ihi > G_i_rm - 1) ihi = G_i_rm - 1;
            for (int i = ilo; i <= ihi; i++) {
                double dx = (G_rmin + i * G_dr) - rsp;
                double d = norm * exp(-0.5 * dx * dx * inv_s2);
                double dd = -dx * inv_s2 * d;
                dpi[i] += F * d + G * dd;
            }
        }
    }
}

static void rk4_step(double tau, double dt, double *psi, double *pi, int is_imag,
                     double *k1p, double *k1v, double *k2p, double *k2v,
                     double *k3p, double *k3v, double *k4p, double *k4v,
                     double *tp, double *tv) {
    int N = G_N;
    compute_rhs_comp(tau, psi, pi, k1p, k1v, is_imag);
    for (int i = 0; i < N; i++) { tp[i] = psi[i] + 0.5*dt*k1p[i]; tv[i] = pi[i] + 0.5*dt*k1v[i]; }
    compute_rhs_comp(tau + 0.5*dt, tp, tv, k2p, k2v, is_imag);
    for (int i = 0; i < N; i++) { tp[i] = psi[i] + 0.5*dt*k2p[i]; tv[i] = pi[i] + 0.5*dt*k2v[i]; }
    compute_rhs_comp(tau + 0.5*dt, tp, tv, k3p, k3v, is_imag);
    for (int i = 0; i < N; i++) { tp[i] = psi[i] + dt*k3p[i]; tv[i] = pi[i] + dt*k3v[i]; }
    compute_rhs_comp(tau + dt, tp, tv, k4p, k4v, is_imag);
    double c = dt / 6.0;
    for (int i = 0; i < N; i++) {
        psi[i] += c * (k1p[i] + 2.0*k2p[i] + 2.0*k3p[i] + k4p[i]);
        pi[i]  += c * (k1v[i] + 2.0*k2v[i] + 2.0*k3v[i] + k4v[i]);
    }
}

int main(int argc, char **argv) {
    if (argc < 12) {
        fprintf(stderr, "Usage error\n"); return 1;
    }
    int is_free = (strcmp(argv[1], "free") == 0);
    int is_freev = (strcmp(argv[1], "freev") == 0);
    int any_free = is_free || is_freev;
    int ell = atoi(argv[2]);
    int parity = atoi(argv[3]);
    double r0_g = 0, sig_g = 0, amp_g = 0;
    const char *src_path = NULL;
    if (any_free) {
        r0_g = atof(argv[4]); sig_g = atof(argv[5]); amp_g = atof(argv[6]);
    } else {
        src_path = argv[4]; G_sigma = atof(argv[5]);
    }
    int off = any_free ? 7 : 6;
    double cfl = atof(argv[off]);
    double dr  = atof(argv[off+1]);
    double rmin = atof(argv[off+2]);
    double Rm   = atof(argv[off+3]);
    double S    = atof(argv[off+4]);
    double tmax = atof(argv[off+5]);
    const char *out_path = argv[off+6];
    double out_every = 1.0;
    double obs1 = 1e9, obs2 = 1e9;
    if (argc > off + 7) out_every = atof(argv[off+7]);
    if (argc > off + 8) obs1 = atof(argv[off+8]);
    if (argc > off + 9) obs2 = atof(argv[off+9]);

    int N = (int)llround((S - rmin) / dr) + 1;
    dr = (S - rmin) / (N - 1);
    double L = S - Rm;
    double p_hyp = 8.0;

    G_N = N; G_dr = dr; G_inv_dr = 1.0 / dr; G_inv_dr2 = 1.0 / (dr * dr);
    G_rmin = rmin; G_Rm = Rm; G_eps_ko = 0.02;
    G_a_adv  = (double*)calloc(N, sizeof(double));
    G_a_diff = (double*)calloc(N, sizeof(double));
    G_a_damp = (double*)calloc(N, sizeof(double));
    G_a_V    = (double*)calloc(N, sizeof(double));
    G_i_rm = -1;

    for (int i = 0; i < N; i++) {
        double rho = rmin + i * dr;
        if (rho <= Rm + 1e-12) {
            G_i_rm = i;
            double r = invert_rstar(rho);
            double xi = 1.0 / r;
            G_a_adv[i] = 0.0;
            G_a_diff[i] = 1.0;
            G_a_damp[i] = 0.0;
            G_a_V[i] = xi * xi * Vtilde_fn(xi, ell, parity);
        } else {
            double u = (rho - Rm) / L;
            if (u > 1.0) u = 1.0;
            double upm1 = pow(u, p_hyp - 1.0);
            double up = upm1 * u;
            double Om = 1.0 - up;
            if (Om < 0.0) Om = 0.0;
            double Nm = 1.0 + (p_hyp - 1.0) * up;
            double D = 2.0 * Nm - Om * Om;
            G_a_adv[i]  = 2.0 * (Nm - Om * Om) / D;
            G_a_diff[i] = (Om * Om) / D;
            G_a_damp[i] = Om * p_hyp * upm1 * ((p_hyp + 1.0) + (p_hyp - 1.0) * up) / (L * Nm * D);
            if (Om > 1e-7) {
                double rs = Rm + L * u / Om;
                double r = invert_rstar(rs);
                double xi = 1.0 / r;
                double ratio = xi / Om;
                G_a_V[i] = (Nm * Nm / D) * ratio * ratio * Vtilde_fn(xi, ell, parity);
            } else {
                double ratio = 1.0 / (Om * Rm + L * u);
                double xi = Om * ratio;
                G_a_V[i] = (Nm * Nm / D) * ratio * ratio * Vtilde_fn(xi, ell, parity);
            }
        }
    }

    if (G_i_rm < 3 || G_i_rm >= N-3) {
        fprintf(stderr, "Invalid matching point for these stencils.\n");
        return 1;
    }
    int i_obs1 = -1, i_obs2 = -1;
    if (obs1 < S) i_obs1 = (int)llround((obs1 - rmin) / dr);
    if (obs2 < S) i_obs2 = (int)llround((obs2 - rmin) / dr);

    int do_imag = 0;
    if (!any_free) {
        G_has_src = 1;
        G_src = load_src(src_path);
        for (int i = 0; i < G_src.N; i++) {
            if (fabs(G_src.Fi[i]) > 0.0 || fabs(G_src.Gi[i]) > 0.0) { do_imag = 1; break; }
        }
    } else {
        G_has_src = 0;
    }

    double *psi_r = (double*)calloc(N, sizeof(double));
    double *pi_r  = (double*)calloc(N, sizeof(double));
    double *psi_i = (double*)calloc(N, sizeof(double));
    double *pi_i  = (double*)calloc(N, sizeof(double));

    if (any_free) {
        for (int i = 0; i < N; i++) {
            double rho = rmin + i * dr;
            if (rho <= Rm) {
                double d = (rho - r0_g) / sig_g;
                if (is_free) psi_r[i] = amp_g * exp(-0.5 * d * d);
                else          pi_r[i]  = amp_g * exp(-0.5 * d * d);
            }
        }
    }

    double *buf = (double*)malloc(10 * N * sizeof(double));
    double *k1p=buf, *k1v=buf+N, *k2p=buf+2*N, *k2v=buf+3*N, *k3p=buf+4*N, *k3v=buf+5*N, *k4p=buf+6*N, *k4v=buf+7*N, *tp=buf+8*N, *tv=buf+9*N;

    double dt = cfl * dr;
    int n_out = (int)llround(out_every / dt);
    if (n_out < 1) n_out = 1;
    dt = out_every / n_out;
    long nsteps = (long)llround(tmax / dt);

    FILE *fp = fopen(out_path, "w");
    if (!fp) { fprintf(stderr, "Cannot open output %s\n", out_path); return 1; }
    fprintf(fp, "# ell=%d parity=%d N=%d dr=%.8f dt=%.8f rmin=%.3f Rm=%.3f S=%.3f i_rm=%d sigma=%.6f\n",
            ell, parity, N, dr, dt, rmin, Rm, S, G_i_rm, G_sigma);
    fprintf(fp, "# tau  u_scri(=tau-S)  Psi_scri_re  Psi_scri_im  Pi_scri_re  Pi_scri_im");
    if (i_obs1 >= 0) fprintf(fp, "  Psi_obs1_re  Psi_obs1_im");
    if (i_obs2 >= 0) fprintf(fp, "  Psi_obs2_re  Psi_obs2_im");
    fprintf(fp, "\n");

    double tau = 0.0;
    for (long step = 0; step <= nsteps; step++) {
        if (step % n_out == 0) {
            if (!isfinite(psi_r[N-1]) || fabs(psi_r[N-1]) > 1e30) {
                fprintf(stderr, "BLOWUP at tau=%.3f\n", tau);
                fclose(fp); return 2;
            }
            fprintf(fp, "%.6f %.6f %.16e %.16e %.16e %.16e",
                    tau, tau - S, psi_r[N-1], psi_i[N-1], pi_r[N-1], pi_i[N-1]);
            if (i_obs1 >= 0) fprintf(fp, " %.16e %.16e", psi_r[i_obs1], psi_i[i_obs1]);
            if (i_obs2 >= 0) fprintf(fp, " %.16e %.16e", psi_r[i_obs2], psi_i[i_obs2]);
            fprintf(fp, "\n");
        }
        if (step == nsteps) break;
        rk4_step(tau, dt, psi_r, pi_r, 0, k1p,k1v,k2p,k2v,k3p,k3v,k4p,k4v,tp,tv);
        if (do_imag) {
            rk4_step(tau, dt, psi_i, pi_i, 1, k1p,k1v,k2p,k2v,k3p,k3v,k4p,k4v,tp,tv);
        }
        tau += dt;
    }
    fclose(fp);
    return 0;
}
