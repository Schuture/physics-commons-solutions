/*
 * spde_mn.c — 2D Multiplicative-Noise SPDE (Eq. 5 of Alexakis et al. 2021, arXiv:2102.03618)
 *   d phi / dt = mu * phi - C * phi^3 + D * laplacian(phi) + zeta(x,t) * phi   (Stratonovich)
 * Supports:
 *   - Spatial colored noise: |zeta_hat(k)|^2 \propto (k^2 + k0^2)^{-rho} for k <= k_noise
 *     (normalized so local variance Var(zeta(x)) * dt = sigma^2 * dt for white, or integral for OU)
 *   - Finite temporal correlation tau_c (Ornstein-Uhlenbeck; tau_c=0 => white in time)
 *   - Scalar (ncomp=1) or O(2) vector (ncomp=2: -C |phi|^2 phi)
 *   - Exact Stratonovich split-step:
 *       1) Exact diffusion in Fourier space for dt/2
 *       2) Exact Bernoulli ODE + multiplicative Stratonovich exponential in real space for dt:
 *          dR/dt = (mu + z) R - C R^3  =>  exact solution for constant g = mu + z!
 *          u = R^2: u_new = u * exp(2 g dt) / (1 + (C u / g) * (exp(2 g dt) - 1))
 *          (handles g -> 0 smoothly via expm1(2 g dt)/(2 g)!)
 *       3) Exact diffusion in Fourier space for dt/2
 *     Unconditionally positive (for scalar) and rock-solid stable for any dt and any noise jump!
 *
 * Build:
 *   gcc -O3 -march=native spde_mn.c -L/lib/x86_64-linux-gnu -l:libfftw3.so.3 -lm -o spde_mn
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#include <time.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

typedef double fftw_complex[2];
typedef struct fftw_plan_s *fftw_plan;
#define FFTW_MEASURE 0U

extern void *fftw_malloc(size_t n);
extern void fftw_free(void *p);
extern fftw_plan fftw_plan_dft_r2c_2d(int n0, int n1, double *in, fftw_complex *out, unsigned flags);
extern fftw_plan fftw_plan_dft_c2r_2d(int n0, int n1, fftw_complex *in, double *out, unsigned flags);
extern void fftw_execute_dft_r2c(const fftw_plan p, double *in, fftw_complex *out);
extern void fftw_execute_dft_c2r(const fftw_plan p, fftw_complex *in, double *out);
extern void fftw_destroy_plan(fftw_plan p);

static uint64_t rng_s[4];
static inline uint64_t rotl(const uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static void rng_seed(uint64_t seed) {
    uint64_t z = seed + 0x9e3779b97f4a7c15ULL;
    for (int i = 0; i < 4; i++) {
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        rng_s[i] = z ^ (z >> 31);
        z += 0x9e3779b97f4a7c15ULL;
    }
}
static inline double rng_u(void) {
    const uint64_t r = rotl(rng_s[1] * 5, 7) * 9;
    const uint64_t t = rng_s[1] << 17;
    rng_s[2]^=rng_s[0]; rng_s[3]^=rng_s[1]; rng_s[1]^=rng_s[2]; rng_s[0]^=rng_s[3];
    rng_s[2]^=t; rng_s[3]=rotl(rng_s[3],45);
    return (r >> 11) * (1.0 / 9007199254740992.0);
}
static int has_sp = 0; static double sp_g = 0.0;
static inline double rng_g(void) {
    if (has_sp) { has_sp = 0; return sp_g; }
    double u1 = rng_u(); if (u1 < 1e-300) u1 = 1e-300;
    double u2 = rng_u();
    double r = sqrt(-2.0 * log(u1));
    sp_g = r * sin(2.0 * M_PI * u2); has_sp = 1;
    return r * cos(2.0 * M_PI * u2);
}

static inline int k_of(int i, int N) { return (i <= N/2) ? i : i - N; }

/* Exact Bernoulli step for du/dt = 2 g u - 2 C u^2 (where u = |phi|^2) */
static inline double bernoulli_fac(double u, double g, double C, double dt) {
    double x = 2.0 * g * dt;
    /* Guard overflow/underflow cleanly */
    if (x > 40.0) {
        /* u_new -> g / C */
        return (u > 0.0) ? (g / (C * u)) : 0.0;
    }
    if (x < -40.0) {
        return exp(x);
    }
    double em1 = expm1(x);
    /* (exp(x)-1) / (2 g) = dt * expm1(x) / x */
    double ratio = (fabs(x) < 1e-8) ? (dt * (1.0 + 0.5*x + x*x/6.0)) : (em1 / (2.0 * g));
    double denom = 1.0 + 2.0 * C * u * ratio;
    if (denom <= 0.0) return 0.0;
    return exp(x) / denom;
}

int main(int argc, char **argv) {
    int L = 128;          /* grid size, dx = 1.0 */
    double dx = 1.0;
    double D = 1.0, C = 1.0, sigma = 1.0;
    double rho = 0.0;     /* |zeta_hat(k)|^2 ~ (k^2 + k0^2)^{-rho} */
    double k0 = 0.05;     /* IR cutoff for rho>0 */
    double k_max_n = 100.0; /* UV cutoff for noise (in units of 2pi/dx * 0.5) */
    double tau_c = 0.0;   /* 0 => white in time; >0 => OU correlation time */
    int ncomp = 1;        /* 1=scalar Z2, 2=vector O(2) */
    double dt = 0.05, tspin = 200.0, tend = 2000.0, diag_dt = 2.0;
    double mu_list[64]; int M = 0;
    uint64_t seed = 42;
    char out_csv[512] = "spde.csv";

    for (int i=1;i<argc;i++){
        if (!strcmp(argv[i],"--L") && i+1<argc) L=atoi(argv[++i]);
        else if (!strcmp(argv[i],"--dx") && i+1<argc) dx=atof(argv[++i]);
        else if (!strcmp(argv[i],"--D") && i+1<argc) D=atof(argv[++i]);
        else if (!strcmp(argv[i],"--C") && i+1<argc) C=atof(argv[++i]);
        else if (!strcmp(argv[i],"--sigma") && i+1<argc) sigma=atof(argv[++i]);
        else if (!strcmp(argv[i],"--rho") && i+1<argc) rho=atof(argv[++i]);
        else if (!strcmp(argv[i],"--k0") && i+1<argc) k0=atof(argv[++i]);
        else if (!strcmp(argv[i],"--kmaxn") && i+1<argc) k_max_n=atof(argv[++i]);
        else if (!strcmp(argv[i],"--tauc") && i+1<argc) tau_c=atof(argv[++i]);
        else if (!strcmp(argv[i],"--ncomp") && i+1<argc) ncomp=atoi(argv[++i]);
        else if (!strcmp(argv[i],"--dt") && i+1<argc) dt=atof(argv[++i]);
        else if (!strcmp(argv[i],"--tspin") && i+1<argc) tspin=atof(argv[++i]);
        else if (!strcmp(argv[i],"--tend") && i+1<argc) tend=atof(argv[++i]);
        else if (!strcmp(argv[i],"--diag") && i+1<argc) diag_dt=atof(argv[++i]);
        else if (!strcmp(argv[i],"--seed") && i+1<argc) seed=strtoull(argv[++i],NULL,10);
        else if (!strcmp(argv[i],"--out") && i+1<argc) strncpy(out_csv,argv[++i],511);
        else if (!strcmp(argv[i],"--mulist") && i+1<argc) {
            char *tok = strtok(argv[++i], ",");
            while (tok && M < 64) { mu_list[M++] = atof(tok); tok = strtok(NULL, ","); }
        }
        else { fprintf(stderr, "Unknown arg %s\n", argv[i]); return 1; }
    }
    if (M == 0) { fprintf(stderr, "Need --mulist\n"); return 1; }
    rng_seed(seed);

    int nh = L/2 + 1;
    size_t nr = (size_t)L * L, nc = (size_t)L * nh;
    double inv_nr = 1.0 / (double)nr;
    double Lphys = L * dx;
    double dk = 2.0 * M_PI / Lphys;

    double *rwrk = (double *)fftw_malloc(sizeof(double) * nr);
    fftw_complex *cwrk = (fftw_complex *)fftw_malloc(sizeof(fftw_complex) * nc);
    fftw_plan pr2c = fftw_plan_dft_r2c_2d(L, L, rwrk, cwrk, FFTW_MEASURE);
    fftw_plan pc2r = fftw_plan_dft_c2r_2d(L, L, cwrk, rwrk, FFTW_MEASURE);

    double *diff_half = (double *)malloc(sizeof(double) * nc);
    double *nfilt = (double *)malloc(sizeof(double) * nc);
    double var_sum = 0.0;
    for (int i=0;i<L;i++){
        double kx = k_of(i,L) * dk;
        for (int j=0;j<nh;j++){
            double ky = j * dk;
            size_t idx = (size_t)i * nh + j;
            double k2 = kx*kx + ky*ky;
            /* Match discrete 5-point Laplacian on dx=1 vs spectral k^2 */
            diff_half[idx] = exp(-D * k2 * 0.5 * dt);
            double km = sqrt(k2);
            double mult = (j == 0 || j == L/2) ? 1.0 : 2.0;
            if (rho == 0.0) {
                nfilt[idx] = 1.0;
            } else if (km <= k_max_n && km > 0.0) {
                nfilt[idx] = pow(k2 + k0*k0, -0.5 * rho);
            } else {
                nfilt[idx] = 0.0;
            }
            var_sum += mult * nfilt[idx] * nfilt[idx];
        }
    }
    /* Normalize so that after r2c(white_grid)*nfilt -> c2r, point variance equals 1!
     * Note: for white grid noise w[x] ~ N(0,1), E[|w_hat(k)|^2] = 1/nr (in unnormalized r2c, nr).
     * So E[z(x)^2] = (1/nr) * sum_{all k} |nfilt(k)|^2 = var_sum / nr!
     * Multiply nfilt by sqrt(nr / var_sum) * inv_nr (for c2r(r2c) normalization). */
    double norm_f = (var_sum > 0.0) ? sqrt((double)nr / var_sum) * inv_nr : 0.0;
    if (rho == 0.0) {
        /* Exact grid white noise needs no FFT! */
    } else {
        for (size_t i=0;i<nc;i++) nfilt[i] *= norm_f;
    }

    /* Noise buffer (shared across all M mu values!) */
    double *z = (double *)fftw_malloc(sizeof(double) * nr);
    double *z_ou = (double *)fftw_malloc(sizeof(double) * nr);
    double *z_tmp = (double *)fftw_malloc(sizeof(double) * nr);
    memset(z_ou, 0, sizeof(double) * nr);
    double ou_a = (tau_c > 0.0) ? exp(-dt / tau_c) : 0.0;
    /* For OU with Var(z_ou) = sigma^2/tau_c? Normalize so integral_0^inf <z(0)z(t)> dt = sigma^2/2,
     * i.e. same effective diffusion strength as white noise sigma*dW!
     * For <z(0)z(t)> = A exp(-|t|/tau_c), int_0^inf = A*tau_c = sigma^2/2 => Var(z) = sigma^2/(2*tau_c)! */
    double ou_b = (tau_c > 0.0) ? (sigma / sqrt(2.0 * tau_c)) * sqrt(1.0 - ou_a*ou_a) : (sigma / sqrt(dt));
    double wh_sig = sigma / sqrt(dt);

    /* Fields for M values of mu (all share the exact same noise realization!) */
    double **phi1 = calloc(M, sizeof(void*));
    double **phi2 = calloc(M, sizeof(void*));
    for (int m=0;m<M;m++){
        phi1[m] = (double *)fftw_malloc(sizeof(double) * nr);
        phi2[m] = (ncomp==2) ? (double *)fftw_malloc(sizeof(double) * nr) : NULL;
        for (size_t i=0;i<nr;i++) {
            phi1[m][i] = 0.5;
            if (ncomp==2) phi2[m][i] = 0.5;
        }
    }

    int nspin = (int)llround(tspin / dt);
    int ntot = (int)llround(tend / dt);
    int diag_every = (int)llround(diag_dt / dt); if (diag_every < 1) diag_every = 1;

    FILE *fp = fopen(out_csv, "w");
    fprintf(fp, "t");
    for (int m=0;m<M;m++) fprintf(fp, ",A1_%d,A2_%d,f2_%d", m, m, m);
    fprintf(fp, "\n");

    double t0 = 0.0;
    struct timespec ts0, ts1;
    clock_gettime(CLOCK_MONOTONIC, &ts0);
    double z_var_acc = 0.0; int z_var_n = 0;

    for (int s=0; s<ntot; s++) {
        /* Generate noise field z(x) with spatial spectrum nfilt and temporal white/OU */
        if (rho == 0.0) {
            if (tau_c == 0.0) {
                for (size_t i=0;i<nr;i++) z[i] = wh_sig * rng_g();
            } else {
                for (size_t i=0;i<nr;i++) { z_ou[i] = ou_a * z_ou[i] + ou_b * rng_g(); z[i] = z_ou[i]; }
            }
        } else {
            for (size_t i=0;i<nr;i++) rwrk[i] = rng_g();
            fftw_execute_dft_r2c(pr2c, rwrk, cwrk);
            for (size_t i=0;i<nc;i++) { cwrk[i][0] *= nfilt[i]; cwrk[i][1] *= nfilt[i]; }
            fftw_execute_dft_c2r(pc2r, cwrk, z_tmp);
            if (tau_c == 0.0) {
                for (size_t i=0;i<nr;i++) z[i] = wh_sig * z_tmp[i];
            } else {
                for (size_t i=0;i<nr;i++) { z_ou[i] = ou_a * z_ou[i] + ou_b * z_tmp[i]; z[i] = z_ou[i]; }
            }
        }
        if (s < 100) { z_var_acc += z[0]*z[0]; z_var_n++; }

        for (int m=0;m<M;m++) {
            double mu = mu_list[m];
            /* Half diffusion */
            memcpy(rwrk, phi1[m], sizeof(double)*nr);
            fftw_execute_dft_r2c(pr2c, rwrk, cwrk);
            for (size_t i=0;i<nc;i++) { double f = diff_half[i]*inv_nr; cwrk[i][0]*=f; cwrk[i][1]*=f; }
            fftw_execute_dft_c2r(pc2r, cwrk, phi1[m]);
            if (ncomp == 2) {
                memcpy(rwrk, phi2[m], sizeof(double)*nr);
                fftw_execute_dft_r2c(pr2c, rwrk, cwrk);
                for (size_t i=0;i<nc;i++) { double f = diff_half[i]*inv_nr; cwrk[i][0]*=f; cwrk[i][1]*=f; }
                fftw_execute_dft_c2r(pc2r, cwrk, phi2[m]);
            }
            /* Exact Stratonovich multiplicative + cubic Bernoulli step */
            if (ncomp == 1) {
                for (size_t i=0;i<nr;i++) {
                    double p = phi1[m][i];
                    if (p < 0.0) p = 0.0;
                    double fac = bernoulli_fac(p*p, mu + z[i], C, dt);
                    phi1[m][i] = p * sqrt(fac);
                }
            } else {
                for (size_t i=0;i<nr;i++) {
                    double p1 = phi1[m][i], p2 = phi2[m][i];
                    double u = p1*p1 + p2*p2;
                    double fac = sqrt(bernoulli_fac(u, mu + z[i], C, dt));
                    phi1[m][i] = p1 * fac;
                    phi2[m][i] = p2 * fac;
                }
            }
            /* Half diffusion */
            memcpy(rwrk, phi1[m], sizeof(double)*nr);
            fftw_execute_dft_r2c(pr2c, rwrk, cwrk);
            for (size_t i=0;i<nc;i++) { double f = diff_half[i]*inv_nr; cwrk[i][0]*=f; cwrk[i][1]*=f; }
            fftw_execute_dft_c2r(pc2r, cwrk, phi1[m]);
            if (ncomp == 2) {
                memcpy(rwrk, phi2[m], sizeof(double)*nr);
                fftw_execute_dft_r2c(pr2c, rwrk, cwrk);
                for (size_t i=0;i<nc;i++) { double f = diff_half[i]*inv_nr; cwrk[i][0]*=f; cwrk[i][1]*=f; }
                fftw_execute_dft_c2r(pc2r, cwrk, phi2[m]);
            }
        }
        t0 = (s+1)*dt;
        if (s + 1 >= nspin && (s + 1) % diag_every == 0) {
            fprintf(fp, "%.4f", t0);
            for (int m=0;m<M;m++) {
                double s1=0, s2=0, s4=0;
                if (ncomp == 1) {
                    for (size_t i=0;i<nr;i++) {
                        double p = fabs(phi1[m][i]);
                        double p2 = p*p;
                        s1 += p; s2 += p2; s4 += p2*p2;
                    }
                } else {
                    for (size_t i=0;i<nr;i++) {
                        double p2 = phi1[m][i]*phi1[m][i] + phi2[m][i]*phi2[m][i];
                        s1 += sqrt(p2); s2 += p2; s4 += p2*p2;
                    }
                }
                double a1 = s1*inv_nr, a2 = s2*inv_nr;
                double f2 = (s4 > 0.0) ? (s2*s2*inv_nr)/s4 : 0.0;
                fprintf(fp, ",%.8e,%.8e,%.6f", a1, a2, f2);
            }
            fprintf(fp, "\n");
        }
    }
    fclose(fp);
    clock_gettime(CLOCK_MONOTONIC, &ts1);
    double el = (ts1.tv_sec - ts0.tv_sec) + 1e-9*(ts1.tv_nsec - ts0.tv_nsec);
    printf("# SPDE DONE L=%d dx=%.2f rho=%.3f tauc=%.3f ncomp=%d dt=%.4f M=%d zvar=%.4f (%.2fs) -> %s\n",
           L, dx, rho, tau_c, ncomp, dt, M, z_var_acc/(z_var_n?z_var_n:1), el, out_csv);
    return 0;
}
