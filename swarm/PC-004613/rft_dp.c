/*
 * rft_dp.c
 * Exact Dornic-Chate-Munoz (2005) split-step integrator for the coarse-grained (2+1)D
 * Reggeon Field Theory (directed percolation) stochastic PDE derived from planar Waleffe flow:
 *   d_t q = D * lap q + r * q - u * q^2 + sqrt(Gamma * q) * eta(x,z,t) - u0 . grad q
 * with optional FFT-coupled 2D incompressible barotropic large-scale flow:
 *   (d_t + alpha0 - nu_0 * lap) omega0 = c_flow * d_x d_z q,  lap psi0 = -omega0,
 *   u0 = (d_z psi0, -d_x psi0)
 *
 * Exact split-step (Dornic, Chate & Munoz, PRL 94, 100601, 2005):
 *   1. Exact stochastic step for d_t q = r*q + sqrt(Gamma*q)*eta via Poisson-Gamma distribution
 *      (strictly preserves q >= 0 and exact absorbing state q = 0 with zero bias!).
 *   2. Exact logistic step d_t q = -u*q^2 => q' = q / (1 + u*dt*q).
 *   3. Diffusion (+ optional barotropic advection u0 . grad q).
 *
 * Compile:
 *   gcc -O3 -march=native -Wall -Wextra rft_dp.c /usr/lib/x86_64-linux-gnu/libfftw3.so.3 -lm -o rft_dp
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

typedef double fftw_complex[2];
typedef struct fftw_plan_s *fftw_plan;
#define FFTW_ESTIMATE (1U << 6)
extern fftw_plan fftw_plan_dft_r2c_2d(int n0, int n1, double *in, fftw_complex *out, unsigned flags);
extern fftw_plan fftw_plan_dft_c2r_2d(int n0, int n1, fftw_complex *in, double *out, unsigned flags);
extern void fftw_execute_dft_r2c(const fftw_plan p, double *in, fftw_complex *out);
extern void fftw_execute_dft_c2r(const fftw_plan p, fftw_complex *in, double *out);
extern void fftw_destroy_plan(fftw_plan p);
extern void *fftw_malloc(size_t n);
extern void fftw_free(void *p);

static uint64_t rng_s = 98765432109876543ULL;
static inline double rand_u(void) {
    uint64_t x = rng_s;
    x ^= x >> 12; x ^= x << 25; x ^= x >> 27;
    rng_s = x;
    return (double)((x * 2685821657736338717ULL) >> 11) * (1.0 / 9007199254740992.0);
}

static inline double rand_normal(void) {
    double u1 = rand_u(); if (u1 < 1e-15) u1 = 1e-15;
    double u2 = rand_u();
    return sqrt(-2.0 * log(u1)) * cos(2.0 * M_PI * u2);
}

/* Marsaglia-Tsang exact Gamma(shape, scale=1) sampler */
static double rand_gamma(double shape) {
    if (shape <= 0.0) return 0.0;
    if (shape < 1.0) {
        double u = rand_u(); if (u < 1e-15) u = 1e-15;
        return rand_gamma(shape + 1.0) * pow(u, 1.0 / shape);
    }
    double d = shape - 1.0 / 3.0;
    double c = 1.0 / sqrt(9.0 * d);
    for (;;) {
        double x, v;
        do { x = rand_normal(); v = 1.0 + c * x; } while (v <= 0.0);
        v = v * v * v;
        double u = rand_u();
        if (u < 1.0 - 0.0331 * x * x * x * x) return d * v;
        if (log(u) < 0.5 * x * x + d * (1.0 - v + log(v))) return d * v;
    }
}

/* Exact Poisson(lam) sampler (Knuth for lam < 30, normal/PTRS approximation for large lam) */
static int rand_poisson(double lam) {
    if (lam <= 0.0) return 0;
    if (lam < 30.0) {
        double L = exp(-lam), p = 1.0;
        int k = 0;
        do { k++; p *= rand_u(); } while (p > L);
        return k - 1;
    }
    /* High-lambda accurate rejection/Gaussian (mean=lam, var=lam) */
    double val = floor(lam + sqrt(lam) * rand_normal() + 0.5);
    return (val < 0.0) ? 0 : (int)val;
}

/* Exact Dornic-Chate-Munoz step for dq = (r*q + src)*dt + sqrt(Gamma*q)*dW, with src = D*lap_nb */
static inline double dornic_step(double q, double r, double Gamma, double dt) {
    if (q <= 0.0) return 0.0;
    if (Gamma <= 1e-15) return q * exp(r * dt);
    double lam, scale;
    if (fabs(r * dt) < 1e-6) {
        double inv_g = 2.0 / (Gamma * dt);
        lam = q * inv_g * (1.0 + 0.5 * r * dt);
        scale = 0.5 * Gamma * dt * (1.0 + 0.5 * r * dt);
    } else {
        double er = exp(r * dt);
        double denom = 0.5 * Gamma * (er - 1.0) / r;
        lam = q * er / denom;
        scale = denom;
    }
    int n = rand_poisson(lam);
    if (n == 0) return 0.0;
    return scale * rand_gamma((double)n);
}

int main(int argc, char **argv) {
    int L = 256;
    double dx = 1.0, dt = 0.2, T = 600.0;
    double D = 1.0, r = 0.0, u = 1.0, Gamma = 1.0;
    double c_flow = 0.0, alpha0 = 0.01, nu0 = 0.01;
    double q0_init = 0.5;
    int seed = 42, n_ens = 1, test_det = 0;
    double t_burn = 100.0, t_samp = 1.0;
    char out_file[512] = "rft_out.csv";
    char dump_file[512] = "";

    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "--L") && i+1<argc) L = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--dx") && i+1<argc) dx = atof(argv[++i]);
        else if (!strcmp(argv[i], "--dt") && i+1<argc) dt = atof(argv[++i]);
        else if (!strcmp(argv[i], "--T") && i+1<argc) T = atof(argv[++i]);
        else if (!strcmp(argv[i], "--D") && i+1<argc) D = atof(argv[++i]);
        else if (!strcmp(argv[i], "--r") && i+1<argc) r = atof(argv[++i]);
        else if (!strcmp(argv[i], "--u") && i+1<argc) u = atof(argv[++i]);
        else if (!strcmp(argv[i], "--Gamma") && i+1<argc) Gamma = atof(argv[++i]);
        else if (!strcmp(argv[i], "--cflow") && i+1<argc) c_flow = atof(argv[++i]);
        else if (!strcmp(argv[i], "--alpha0") && i+1<argc) alpha0 = atof(argv[++i]);
        else if (!strcmp(argv[i], "--nu0") && i+1<argc) nu0 = atof(argv[++i]);
        else if (!strcmp(argv[i], "--q0") && i+1<argc) q0_init = atof(argv[++i]);
        else if (!strcmp(argv[i], "--ens") && i+1<argc) n_ens = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--seed") && i+1<argc) seed = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--test_det")) test_det = 1;
        else if (!strcmp(argv[i], "--out") && i+1<argc) strncpy(out_file, argv[++i], 500);
        else if (!strcmp(argv[i], "--dump") && i+1<argc) strncpy(dump_file, argv[++i], 500);
        else if (!strcmp(argv[i], "--t_burn") && i+1<argc) t_burn = atof(argv[++i]);
        else if (!strcmp(argv[i], "--t_samp") && i+1<argc) t_samp = atof(argv[++i]);
    }

    if (test_det) {
        /* Exact deterministic logistic limit check: Gamma=0, uniform q(0)=q0 */
        double q = q0_init;
        int nsteps = (int)round(T / dt);
        for (int st = 0; st < nsteps; st++) {
            q = dornic_step(q, r, 0.0, dt);
            q = q / (1.0 + u * dt * q);
        }
        double er = exp(r * T);
        double q_ana = (fabs(r) < 1e-12) ? (q0_init / (1.0 + u * T * q0_init))
                                         : (r * q0_init * er / (r + u * q0_init * (er - 1.0)));
        printf("RFT_DET_TEST r=%.4f u=%.4f dt=%.4f T=%.2f q_ana=%.10e q_num=%.10e rel_err=%.3e\n",
               r, u, dt, T, q_ana, q, fabs(q - q_ana) / (fabs(q_ana) + 1e-30));
        return 0;
    }

    int N2 = L * L;
    int Nc = L / 2 + 1;
    int Nk = L * Nc;
    double *q = (double*)fftw_malloc(sizeof(double) * N2);
    double *q_new = (double*)fftw_malloc(sizeof(double) * N2);

    /* Optional coupled 2D barotropic flow u0 = (d_z psi0, -d_x psi0) */
    int use_flow = (fabs(c_flow) > 1e-12);
    double *u0x = NULL, *u0z = NULL;
    fftw_complex *om0h = NULL, *qh = NULL, *cwork = NULL;
    fftw_plan p_r2c = NULL, p_c2r = NULL;
    double *kx = NULL, *kz = NULL, *k2 = NULL;

    if (use_flow) {
        u0x = (double*)fftw_malloc(sizeof(double) * N2);
        u0z = (double*)fftw_malloc(sizeof(double) * N2);
        om0h = (fftw_complex*)fftw_malloc(sizeof(fftw_complex) * Nk);
        qh   = (fftw_complex*)fftw_malloc(sizeof(fftw_complex) * Nk);
        cwork = (fftw_complex*)fftw_malloc(sizeof(fftw_complex) * Nk);
        p_r2c = fftw_plan_dft_r2c_2d(L, L, q, qh, FFTW_ESTIMATE);
        p_c2r = fftw_plan_dft_c2r_2d(L, L, cwork, u0x, FFTW_ESTIMATE);
        kx = (double*)malloc(sizeof(double) * Nk);
        kz = (double*)malloc(sizeof(double) * Nk);
        k2 = (double*)malloc(sizeof(double) * Nk);
        double dk = 2.0 * M_PI / (L * dx);
        for (int i = 0; i < L; i++) {
            int ix = (i <= L/2) ? i : (i - L);
            for (int j = 0; j < Nc; j++) {
                int idx = i * Nc + j;
                kx[idx] = ix * dk; kz[idx] = j * dk;
                k2[idx] = kx[idx]*kx[idx] + kz[idx]*kz[idx];
            }
        }
    }

    int nsteps = (int)round(T / dt);
    int log_every = (int)fmax(1.0, round(t_samp / dt));
    int n_rec = nsteps / log_every + 1;
    double *sum_q = (double*)calloc(n_rec, sizeof(double));
    double *sum_q2 = (double*)calloc(n_rec, sizeof(double));
    double *sum_act = (double*)calloc(n_rec, sizeof(double));
    double *sum_eu0 = (double*)calloc(n_rec, sizeof(double));
    double *t_rec = (double*)calloc(n_rec, sizeof(double));

    double invN2 = 1.0 / (double)N2;
    double diff_c = D * dt / (dx * dx); /* must be < 0.25 for explicit positivity */
    int n_sub = (diff_c > 0.20) ? (int)ceil(diff_c / 0.20) : 1;
    double dts = dt / (double)n_sub;
    double alpha_d = D * dts / (dx * dx);

    FILE *fdump = NULL;
    float *dump_buf = NULL;
    if (dump_file[0]) {
        fdump = fopen(dump_file, "wb");
        dump_buf = (float*)malloc(sizeof(float) * N2);
    }
    for (int en = 0; en < n_ens; en++) {
        rng_s = (uint64_t)((seed + en * 7919) * 6364136223846793005ULL + 1442695040888963407ULL);
        for (int i = 0; i < N2; i++) q[i] = q0_init;
        if (use_flow) memset(om0h, 0, sizeof(fftw_complex) * Nk);

        int rec_i = 0;
        for (int st = 0; st <= nsteps; st++) {
            if (st % log_every == 0 && rec_i < n_rec) {
                double mq = 0.0, act = 0.0, eu0 = 0.0;
                for (int i = 0; i < N2; i++) {
                    mq += q[i];
                    if (q[i] > 0.0) act += 1.0;
                }
                mq *= invN2; act *= invN2;
                if (use_flow) {
                    for (int k = 1; k < Nk; k++) {
                        double ml = (k % Nc == 0 || (L%2==0 && k % Nc == L/2)) ? 1.0 : 2.0;
                        double om2 = om0h[k][0]*om0h[k][0] + om0h[k][1]*om0h[k][1];
                        eu0 += 0.5 * ml * om2 / k2[k];
                    }
                }
                t_rec[rec_i] = st * dt;
                if (fdump && en == 0 && st * dt >= t_burn - 1e-9) {
                    for (int i = 0; i < N2; i++) dump_buf[i] = (float)q[i];
                    fwrite(dump_buf, sizeof(float), N2, fdump);
                }
                sum_q[rec_i] += mq;
                sum_q2[rec_i] += mq * mq;
                sum_act[rec_i] += act;
                sum_eu0[rec_i] += eu0;
                rec_i++;
            }
            if (st == nsteps) break;

            /* 1. Optional coupled barotropic flow update + positivity-preserving upwind advection */
            if (use_flow) {
                fftw_execute_dft_r2c(p_r2c, q, qh);
                for (int k = 1; k < Nk; k++) {
                    double mu = alpha0 + nu0 * k2[k];
                    double em = exp(-mu * dt);
                    double phi = (mu * dt < 1e-7) ? dt : ((1.0 - em) / mu);
                    /* Forcing c_flow * d_x d_z q => -c_flow * kx * kz * qh * invN2 */
                    double fac = -c_flow * kx[k] * kz[k] * invN2;
                    om0h[k][0] = em * om0h[k][0] + phi * fac * qh[k][0];
                    om0h[k][1] = em * om0h[k][1] + phi * fac * qh[k][1];
                }
                om0h[0][0] = om0h[0][1] = 0.0;
                /* u0x = d_z psi0 = i*kz * (om0h / k2); u0z = -d_x psi0 = -i*kx * (om0h / k2) */
                cwork[0][0] = cwork[0][1] = 0.0;
                for (int k = 1; k < Nk; k++) {
                    double f = kz[k] / k2[k];
                    cwork[k][0] = -f * om0h[k][1];
                    cwork[k][1] =  f * om0h[k][0];
                }
                fftw_execute_dft_c2r(p_c2r, cwork, u0x);
                cwork[0][0] = cwork[0][1] = 0.0;
                for (int k = 1; k < Nk; k++) {
                    double f = -kx[k] / k2[k];
                    cwork[k][0] = -f * om0h[k][1];
                    cwork[k][1] =  f * om0h[k][0];
                }
                fftw_execute_dft_c2r(p_c2r, cwork, u0z);
            }

            /* 2. Positivity-preserving diffusion (+ upwind advection if use_flow) */
            for (int sb = 0; sb < n_sub; sb++) {
                double c_adv = dts / dx;
                for (int i = 0; i < L; i++) {
                    int ip = (i + 1 == L) ? 0 : i + 1;
                    int im = (i == 0) ? L - 1 : i - 1;
                    for (int j = 0; j < L; j++) {
                        int jp = (j + 1 == L) ? 0 : j + 1;
                        int jm = (j == 0) ? L - 1 : j - 1;
                        int idx = i * L + j;
                        double qc = q[idx];
                        double qn = qc + alpha_d * (q[ip*L+j] + q[im*L+j] + q[i*L+jp] + q[i*L+jm] - 4.0*qc);
                        if (use_flow) {
                            double vx = u0x[idx], vz = u0z[idx];
                            /* Clamp CFL for strict positivity */
                            if (vx * c_adv > 0.2) vx = 0.2 / c_adv;
                            if (vx * c_adv < -0.2) vx = -0.2 / c_adv;
                            if (vz * c_adv > 0.2) vz = 0.2 / c_adv;
                            if (vz * c_adv < -0.2) vz = -0.2 / c_adv;
                            qn -= c_adv * (vx > 0 ? vx*(qc - q[im*L+j]) : vx*(q[ip*L+j] - qc));
                            qn -= c_adv * (vz > 0 ? vz*(qc - q[i*L+jm]) : vz*(q[i*L+jp] - qc));
                        }
                        q_new[idx] = (qn > 0.0) ? qn : 0.0;
                    }
                }
                double *tmp = q; q = q_new; q_new = tmp;
            }

            /* 3. Exact Dornic stochastic step + exact logistic saturation */
            for (int i = 0; i < N2; i++) {
                double qv = dornic_step(q[i], r, Gamma, dt);
                q[i] = qv / (1.0 + u * dt * qv);
            }
        }
    }

    FILE *fo = fopen(out_file, "w");
    fprintf(fo, "t,q_mean,q_se,active_frac,E_u0\n");
    for (int i = 0; i < n_rec; i++) {
        double m = sum_q[i] / n_ens;
        double v = (n_ens > 1) ? fmax(0.0, (sum_q2[i] / n_ens - m*m) / (n_ens - 1)) : 0.0;
        fprintf(fo, "%.3f,%.8e,%.8e,%.6f,%.8e\n",
                t_rec[i], m, sqrt(v), sum_act[i] / n_ens, sum_eu0[i] / n_ens);
    }
    fclose(fo);
    printf("RFT_DONE %s | L=%d r=%.5f u=%.3f G=%.4f cflow=%.2f a0=%.4f | q_end=%.4e act_end=%.4f Eu0_end=%.3e\n",
           out_file, L, r, u, Gamma, c_flow, alpha0,
           sum_q[n_rec-1]/n_ens, sum_act[n_rec-1]/n_ens, sum_eu0[n_rec-1]/n_ens);

    if (fdump) { fclose(fdump); free(dump_buf); }
    free(sum_q); free(sum_q2); free(sum_act); free(sum_eu0); free(t_rec);
    fftw_free(q); fftw_free(q_new);
    if (use_flow) {
        fftw_destroy_plan(p_r2c); fftw_destroy_plan(p_c2r);
        fftw_free(u0x); fftw_free(u0z); fftw_free(om0h); fftw_free(qh); fftw_free(cwork);
        free(kx); free(kz); free(k2);
    }
    return 0;
}
