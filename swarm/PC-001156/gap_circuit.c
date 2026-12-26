/*
 * gap_circuit.c — High-speed exact RK4 + tangent-linear variational + stochastic
 * integrator for the 4-gap-gene Drosophila blastoderm circuit (Manu et al. 2009 /
 * Wu et al. 2015 / FlyEx) with matched-mean clamped-feedback counterfactual support.
 *
 * Compile: gcc -O3 -shared -fPIC -o libgapcircuit.so gap_circuit.c -lm
 */
#include <math.h>
#include <stdlib.h>
#include <string.h>

static inline double sigmoid_sqrt(double u) {
    return 0.5 * (u / sqrt(u * u + 1.0) + 1.0);
}

static inline double dsigmoid_sqrt(double u) {
    double s = u * u + 1.0;
    return 0.5 / (s * sqrt(s));
}

/* Compute RHS of nonlinear ODE on 4 x Nx grid (row-major: idx = g*Nx + i).
 * If Vref != NULL, uses M[g*4+b] to blend V[b] vs Vref[b].
 * diff_scale multiplies D[g] (e.g. (L0/L)^2 * (Nx/58.0)^2 for grid refinement).
 */
static void compute_rhs(
    int Nx,
    const double *R, const double *T, const double *M,
    const double *m_bcd, const double *E_cad, const double *E_tll,
    const double *h, const double *D, const double *lam,
    double diff_scale,
    const double *V, const double *Vref,
    const double *bcd, const double *cad, const double *tll,
    double *dV
) {
    double v_eff[4];
    for (int i = 0; i < Nx; i++) {
        double bi = bcd[i], ci = cad[i], ti = tll[i];
        for (int a = 0; a < 4; a++) {
            double u = h[a] + m_bcd[a] * bi + E_cad[a] * ci + E_tll[a] * ti;
            const double *Ta = T + 4 * a;
            const double *Ma = M + 4 * a;
            for (int b = 0; b < 4; b++) {
                double vb = (Vref != NULL)
                    ? (Ma[b] * V[b * Nx + i] + (1.0 - Ma[b]) * Vref[b * Nx + i])
                    : V[b * Nx + i];
                u += Ta[b] * vb;
            }
            double ga = sigmoid_sqrt(u);
            double va = V[a * Nx + i];
            double lap;
            if (Nx == 1) {
                lap = 0.0;
            } else if (i == 0) {
                lap = V[a * Nx + 1] - va;
            } else if (i == Nx - 1) {
                lap = V[a * Nx + Nx - 2] - va;
            } else {
                lap = V[a * Nx + i - 1] - 2.0 * va + V[a * Nx + i + 1];
            }
            dV[a * Nx + i] = R[a] * ga + (D[a] * diff_scale) * lap - lam[a] * va;
        }
    }
    (void)v_eff;
}

/* Nonlinear RK4 integration over n_steps of size dt.
 * cad_grid, tll_grid: shape (n_steps + 1, Nx)
 * cad_mid, tll_mid:   shape (n_steps, Nx)
 * Vref_grid, Vref_mid: optional (NULL if no clamping); shape (n_steps+1, 4*Nx) and (n_steps, 4*Nx)
 * save_steps: array of n_save step indices in [0..n_steps]
 * V_out: shape (n_save, 4*Nx)
 * If save_all_grid != NULL, writes V at every step (n_steps+1, 4*Nx) AND midpoints if save_all_mid != NULL.
 */
void integrate_nonlinear(
    int Nx, int n_steps, double dt, double diff_scale,
    const double *R, const double *T, const double *M,
    const double *m_bcd, const double *E_cad, const double *E_tll,
    const double *h, const double *D, const double *lam,
    const double *V0,
    const double *bcd,
    const double *cad_grid, const double *cad_mid,
    const double *tll_grid, const double *tll_mid,
    const double *Vref_grid, const double *Vref_mid,
    int n_save, const int *save_steps,
    double *V_out,
    double *save_all_grid, double *save_all_mid
) {
    int N = 4 * Nx;
    double *V  = (double *)malloc(N * sizeof(double));
    double *k1 = (double *)malloc(N * sizeof(double));
    double *k2 = (double *)malloc(N * sizeof(double));
    double *k3 = (double *)malloc(N * sizeof(double));
    double *k4 = (double *)malloc(N * sizeof(double));
    double *tmp = (double *)malloc(N * sizeof(double));
    memcpy(V, V0, N * sizeof(double));

    int next_save = 0;
    if (next_save < n_save && save_steps[next_save] == 0) {
        memcpy(V_out + next_save * N, V, N * sizeof(double));
        next_save++;
    }
    if (save_all_grid != NULL) {
        memcpy(save_all_grid, V, N * sizeof(double));
    }

    for (int s = 0; s < n_steps; s++) {
        const double *cg0 = cad_grid + s * Nx;
        const double *cm  = cad_mid  + s * Nx;
        const double *cg1 = cad_grid + (s + 1) * Nx;
        const double *tg0 = tll_grid + s * Nx;
        const double *tm  = tll_mid  + s * Nx;
        const double *tg1 = tll_grid + (s + 1) * Nx;
        const double *vr0 = (Vref_grid != NULL) ? (Vref_grid + s * N) : NULL;
        const double *vrm = (Vref_mid  != NULL) ? (Vref_mid  + s * N) : NULL;
        const double *vr1 = (Vref_grid != NULL) ? (Vref_grid + (s + 1) * N) : NULL;

        compute_rhs(Nx, R, T, M, m_bcd, E_cad, E_tll, h, D, lam, diff_scale, V, vr0, bcd, cg0, tg0, k1);
        for (int j = 0; j < N; j++) tmp[j] = V[j] + 0.5 * dt * k1[j];
        compute_rhs(Nx, R, T, M, m_bcd, E_cad, E_tll, h, D, lam, diff_scale, tmp, vrm, bcd, cm, tm, k2);
        if (save_all_mid != NULL) {
            /* Midpoint Hermite/RK2 state accurate to O(dt^2) for clamping reference */
            for (int j = 0; j < N; j++) save_all_mid[s * N + j] = V[j] + 0.5 * dt * k2[j];
        }
        for (int j = 0; j < N; j++) tmp[j] = V[j] + 0.5 * dt * k2[j];
        compute_rhs(Nx, R, T, M, m_bcd, E_cad, E_tll, h, D, lam, diff_scale, tmp, vrm, bcd, cm, tm, k3);
        for (int j = 0; j < N; j++) tmp[j] = V[j] + dt * k3[j];
        compute_rhs(Nx, R, T, M, m_bcd, E_cad, E_tll, h, D, lam, diff_scale, tmp, vr1, bcd, cg1, tg1, k4);
        for (int j = 0; j < N; j++) {
            V[j] += (dt / 6.0) * (k1[j] + 2.0 * k2[j] + 2.0 * k3[j] + k4[j]);
        }

        if (save_all_grid != NULL) {
            memcpy(save_all_grid + (s + 1) * N, V, N * sizeof(double));
        }
        while (next_save < n_save && save_steps[next_save] == s + 1) {
            memcpy(V_out + next_save * N, V, N * sizeof(double));
            next_save++;
        }
    }

    free(V); free(k1); free(k2); free(k3); free(k4); free(tmp);
}

/* Exact tangent-linear variational RK4 alongside precomputed base trajectory Vbase_grid, Vbase_mid.
 * Solves: ds/dt = J(Vbase, t; M) s + f(t), where:
 *   f_a = R_a g'(u_a) [m_a dB + E_{a,Cad} dC + E_{a,Tll} dT] + d_diff_scale * D_a * Lap(Vbase_a)
 * Setting M[a*4+b] = 1 (full), delta_{ab} (no cross-reg), or 0 (no gap feedback) gives exact Green's response!
 */
static void compute_tangent_rhs(
    int Nx,
    const double *R, const double *T, const double *M,
    const double *m_bcd, const double *E_cad, const double *E_tll,
    const double *h, const double *D, const double *lam,
    double diff_scale, double d_diff_scale,
    const double *Vb, const double *S,
    const double *bcd, const double *cad, const double *tll,
    const double *dbcd, const double *dcad, const double *dtll,
    double *dS
) {
    for (int i = 0; i < Nx; i++) {
        double bi = bcd[i], ci = cad[i], ti = tll[i];
        double dbi = (dbcd != NULL) ? dbcd[i] : 0.0;
        double dci = (dcad != NULL) ? dcad[i] : 0.0;
        double dti = (dtll != NULL) ? dtll[i] : 0.0;
        for (int a = 0; a < 4; a++) {
            double u = h[a] + m_bcd[a] * bi + E_cad[a] * ci + E_tll[a] * ti;
            double du = m_bcd[a] * dbi + E_cad[a] * dci + E_tll[a] * dti;
            const double *Ta = T + 4 * a;
            const double *Ma = M + 4 * a;
            for (int b = 0; b < 4; b++) {
                u  += Ta[b] * Vb[b * Nx + i];
                du += (Ma[b] * Ta[b]) * S[b * Nx + i];
            }
            double dga = dsigmoid_sqrt(u);
            double sa = S[a * Nx + i];
            double lap_s, lap_v;
            if (Nx == 1) {
                lap_s = 0.0; lap_v = 0.0;
            } else if (i == 0) {
                lap_s = S[a * Nx + 1] - sa;
                lap_v = Vb[a * Nx + 1] - Vb[a * Nx];
            } else if (i == Nx - 1) {
                lap_s = S[a * Nx + Nx - 2] - sa;
                lap_v = Vb[a * Nx + Nx - 2] - Vb[a * Nx + Nx - 1];
            } else {
                lap_s = S[a * Nx + i - 1] - 2.0 * sa + S[a * Nx + i + 1];
                lap_v = Vb[a * Nx + i - 1] - 2.0 * Vb[a * Nx + i] + Vb[a * Nx + i + 1];
            }
            dS[a * Nx + i] = R[a] * dga * du + (D[a] * diff_scale) * lap_s + (D[a] * d_diff_scale) * lap_v - lam[a] * sa;
        }
    }
}

void integrate_tangent(
    int Nx, int n_steps, double dt, double diff_scale, double d_diff_scale,
    const double *R, const double *T, const double *M,
    const double *m_bcd, const double *E_cad, const double *E_tll,
    const double *h, const double *D, const double *lam,
    const double *S0,
    const double *Vbase_grid, const double *Vbase_mid,
    const double *bcd, const double *cad_grid, const double *cad_mid,
    const double *tll_grid, const double *tll_mid,
    const double *dbcd, const double *dcad_grid, const double *dcad_mid,
    const double *dtll_grid, const double *dtll_mid,
    int n_save, const int *save_steps,
    double *S_out
) {
    int N = 4 * Nx;
    double *S  = (double *)malloc(N * sizeof(double));
    double *k1 = (double *)malloc(N * sizeof(double));
    double *k2 = (double *)malloc(N * sizeof(double));
    double *k3 = (double *)malloc(N * sizeof(double));
    double *k4 = (double *)malloc(N * sizeof(double));
    double *tmp = (double *)malloc(N * sizeof(double));
    memcpy(S, S0, N * sizeof(double));

    int next_save = 0;
    if (next_save < n_save && save_steps[next_save] == 0) {
        memcpy(S_out + next_save * N, S, N * sizeof(double));
        next_save++;
    }

    for (int s = 0; s < n_steps; s++) {
        const double *vb0 = Vbase_grid + s * N;
        const double *vbm = Vbase_mid  + s * N;
        const double *vb1 = Vbase_grid + (s + 1) * N;
        const double *cg0 = cad_grid + s * Nx;
        const double *cm  = cad_mid  + s * Nx;
        const double *cg1 = cad_grid + (s + 1) * Nx;
        const double *tg0 = tll_grid + s * Nx;
        const double *tm  = tll_mid  + s * Nx;
        const double *tg1 = tll_grid + (s + 1) * Nx;
        const double *dc0 = (dcad_grid != NULL) ? (dcad_grid + s * Nx) : NULL;
        const double *dcm = (dcad_mid  != NULL) ? (dcad_mid  + s * Nx) : NULL;
        const double *dc1 = (dcad_grid != NULL) ? (dcad_grid + (s + 1) * Nx) : NULL;
        const double *dt0 = (dtll_grid != NULL) ? (dtll_grid + s * Nx) : NULL;
        const double *dtm = (dtll_mid  != NULL) ? (dtll_mid  + s * Nx) : NULL;
        const double *dt1 = (dtll_grid != NULL) ? (dtll_grid + (s + 1) * Nx) : NULL;

        compute_tangent_rhs(Nx, R, T, M, m_bcd, E_cad, E_tll, h, D, lam, diff_scale, d_diff_scale, vb0, S, bcd, cg0, tg0, dbcd, dc0, dt0, k1);
        for (int j = 0; j < N; j++) tmp[j] = S[j] + 0.5 * dt * k1[j];
        compute_tangent_rhs(Nx, R, T, M, m_bcd, E_cad, E_tll, h, D, lam, diff_scale, d_diff_scale, vbm, tmp, bcd, cm, tm, dbcd, dcm, dtm, k2);
        for (int j = 0; j < N; j++) tmp[j] = S[j] + 0.5 * dt * k2[j];
        compute_tangent_rhs(Nx, R, T, M, m_bcd, E_cad, E_tll, h, D, lam, diff_scale, d_diff_scale, vbm, tmp, bcd, cm, tm, dbcd, dcm, dtm, k3);
        for (int j = 0; j < N; j++) tmp[j] = S[j] + dt * k3[j];
        compute_tangent_rhs(Nx, R, T, M, m_bcd, E_cad, E_tll, h, D, lam, diff_scale, d_diff_scale, vb1, tmp, bcd, cg1, tg1, dbcd, dc1, dt1, k4);
        for (int j = 0; j < N; j++) {
            S[j] += (dt / 6.0) * (k1[j] + 2.0 * k2[j] + 2.0 * k3[j] + k4[j]);
        }
        while (next_save < n_save && save_steps[next_save] == s + 1) {
            memcpy(S_out + next_save * N, S, N * sizeof(double));
            next_save++;
        }
    }

    free(S); free(k1); free(k2); free(k3); free(k4); free(tmp);
}

/* Compute exact finite-time propagator Phi(T_end, 0) column-by-column: (4*Nx) x (4*Nx). */
void compute_propagator(
    int Nx, int n_steps, double dt, double diff_scale,
    const double *R, const double *T, const double *M,
    const double *m_bcd, const double *E_cad, const double *E_tll,
    const double *h, const double *D, const double *lam,
    const double *Vbase_grid, const double *Vbase_mid,
    const double *bcd, const double *cad_grid, const double *cad_mid,
    const double *tll_grid, const double *tll_mid,
    double *Phi_out
) {
    int N = 4 * Nx;
    double *e0 = (double *)calloc(N, sizeof(double));
    int save_step = n_steps;
    for (int col = 0; col < N; col++) {
        e0[col] = 1.0;
        integrate_tangent(
            Nx, n_steps, dt, diff_scale, 0.0,
            R, T, M, m_bcd, E_cad, E_tll, h, D, lam,
            e0, Vbase_grid, Vbase_mid, bcd, cad_grid, cad_mid, tll_grid, tll_mid,
            NULL, NULL, NULL, NULL, NULL,
            1, &save_step, Phi_out + col * N
        );
        e0[col] = 0.0;
    }
    free(e0);
}

/* Stochastic Euler-Maruyama / Heun ensemble solver with intrinsic noise sigma_int (additive/multiplicative)
 * and embryo-specific Bcd, Cad, Tll, V0, diff_scale!
 * Runs n_em embryos in a tight C loop; returns final V_final (n_em, 4*Nx).
 * Deterministic when sigma_int == 0 (uses RK4!).
 */
static inline double randn_boxmuller(unsigned long long *state) {
    /* xorshift64* PRNG */
    unsigned long long x = *state;
    x ^= x >> 12; x ^= x << 25; x ^= x >> 27; *state = x;
    double u1 = ((x * 2685821657736338717ULL) >> 11) * (1.0 / 9007199254740992.0);
    x = *state;
    x ^= x >> 12; x ^= x << 25; x ^= x >> 27; *state = x;
    double u2 = ((x * 2685821657736338717ULL) >> 11) * (1.0 / 9007199254740992.0);
    if (u1 < 1e-15) u1 = 1e-15;
    return sqrt(-2.0 * log(u1)) * cos(6.28318530717958647692 * u2);
}

void simulate_ensemble(
    int n_em, int Nx, int n_steps, double dt,
    const double *R, const double *T, const double *M,
    const double *m_bcd, const double *E_cad, const double *E_tll,
    const double *h, const double *D, const double *lam,
    const double *diff_scales, /* length n_em */
    const double *V0_em,       /* (n_em, 4*Nx) */
    const double *bcd_em,      /* (n_em, Nx) */
    const double *cad_em_grid, /* (n_em, n_steps+1, Nx) */
    const double *cad_em_mid,  /* (n_em, n_steps, Nx) */
    const double *tll_em_grid, /* (n_em, n_steps+1, Nx) */
    const double *tll_em_mid,  /* (n_em, n_steps, Nx) */
    const double *Vref_grid,   /* NULL or (n_steps+1, 4*Nx) */
    const double *Vref_mid,    /* NULL or (n_steps, 4*Nx) */
    double sigma_int,          /* intrinsic transcriptional noise strength (0 = deterministic RK4) */
    unsigned long long seed,
    double *V_final_out        /* (n_em, 4*Nx) */
) {
    int N = 4 * Nx;
    int save_step = n_steps;
    unsigned long long rng = seed ? seed : 88172645463325252ULL;
    double *V = (double *)malloc(N * sizeof(double));
    double *k1 = (double *)malloc(N * sizeof(double));
    double sqrt_dt = sqrt(dt);

    for (int e = 0; e < n_em; e++) {
        const double *cg = cad_em_grid + (size_t)e * (n_steps + 1) * Nx;
        const double *cm = cad_em_mid  + (size_t)e * n_steps * Nx;
        const double *tg = tll_em_grid + (size_t)e * (n_steps + 1) * Nx;
        const double *tm = tll_em_mid  + (size_t)e * n_steps * Nx;
        const double *be = bcd_em + (size_t)e * Nx;
        const double *v0 = V0_em + (size_t)e * N;
        if (sigma_int <= 0.0) {
            integrate_nonlinear(
                Nx, n_steps, dt, diff_scales[e],
                R, T, M, m_bcd, E_cad, E_tll, h, D, lam,
                v0, be, cg, cm, tg, tm, Vref_grid, Vref_mid,
                1, &save_step, V_final_out + (size_t)e * N, NULL, NULL
            );
        } else {
            memcpy(V, v0, N * sizeof(double));
            for (int s = 0; s < n_steps; s++) {
                const double *vr0 = (Vref_grid != NULL) ? (Vref_grid + s * N) : NULL;
                compute_rhs(Nx, R, T, M, m_bcd, E_cad, E_tll, h, D, lam, diff_scales[e],
                            V, vr0, be, cg + s * Nx, tg + s * Nx, k1);
                for (int j = 0; j < N; j++) {
                    double vj = V[j] + dt * k1[j] + sigma_int * sqrt_dt * randn_boxmuller(&rng);
                    V[j] = (vj > 0.0) ? vj : 0.0;
                }
            }
            memcpy(V_final_out + (size_t)e * N, V, N * sizeof(double));
        }
    }
    free(V); free(k1);
}
