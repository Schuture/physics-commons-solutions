/*
 * droplet_1d.c — 1D spherically symmetric coupled scalar-fluid solver
 * (Hindmarsh et al. 1704.05871 / 1906.00480; Cutting et al. 2204.03396 eqs. 14-16)
 *
 * Units: T_c = 1, g_* = 106.75, a_0 = (pi^2/90)*g_*.
 * Potential (fixed M^2, l_w per 2204.03396 App. B):
 *   V_0(phi) = 0.5*M^2*phi^2 - (1/3)*mu*phi^3 + 0.25*lam*phi^4 + dV0
 *   a(phi)   = a_0 - dV0*(3*x^2 - 2*x^3) clamped to [a_0 - dV0, a_0], x = phi/phi_b
 *   V(phi,T) = V_0(phi) - (a(phi) - a_0)*T^4
 *
 * Conservative pure-radiation fluid variables:
 *   p_f = a(phi)*T^4, w_f = 4*p_f, E = (4*gamma^2 - 1)*p_f, Z = 4*gamma^2*p_f*v
 *   d_t phi = pi
 *   d_t pi  - (1/r^2) d_r(r^2 d_r phi) + V_0'(phi) - a'(phi)*T^4 = -eta*gamma*(pi + v*phi_r)
 *   d_t E   + (1/r^2) d_r(r^2 Z) = -a'(phi)*T^4*pi + eta*gamma*(pi + v*phi_r)*pi
 *   d_t Z   + (1/r^2) d_r(r^2 (Z*v + p_f)) = geom*p_f + a'(phi)*T^4*phi_r - eta*gamma*(pi + v*phi_r)*phi_r
 *
 * Total energy density E_tot = E + 0.5*pi^2 + 0.5*phi_r^2 + V_0(phi) is EXACTLY conserved
 * in the continuum; semi-implicit friction coupling preserves exact discrete exchange even for large eta!
 *
 * Compile: gcc -O3 -march=native -Wall -o droplet_1d droplet_1d.c -lm
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define CS   (0.57735026918962576451) /* 1/sqrt(3) */
#define CS2  (1.0 / 3.0)
#define G_STAR 106.75
#define A0   ((M_PI * M_PI / 90.0) * G_STAR)
#define P_FLOOR 1e-18

typedef struct {
    double M2, mu, lam, phi_b, dV0, lw, a0, ab;
    double Tn, eta;
} Params;

static inline double minmod(double a, double b) {
    if (a * b <= 0.0) return 0.0;
    return (fabs(a) < fabs(b)) ? a : b;
}

static void init_params_fixed_M2_lw(Params *P, double da_over_a, double M2, double lw, double alpha, double eta) {
    P->a0 = A0;
    P->dV0 = da_over_a * A0;
    P->ab = A0 - P->dV0;
    P->M2 = M2;
    P->lw = lw;
    double denom = 4.0 / (lw * lw) - M2;
    P->phi_b = sqrt(6.0 * P->dV0 / denom);
    P->mu = (3.0 * M2 + 12.0 * P->dV0 / (P->phi_b * P->phi_b)) / P->phi_b;
    P->lam = (2.0 * M2 + 12.0 * P->dV0 / (P->phi_b * P->phi_b)) / (P->phi_b * P->phi_b);
    P->Tn = pow(da_over_a / (3.0 * alpha), 0.25);
    P->eta = eta;
}

static void init_params_explicit(Params *P, double M2, double mu, double lam, double alpha, double eta) {
    P->a0 = A0;
    P->M2 = M2;
    P->mu = mu;
    P->lam = lam;
    double disc = mu * mu - 4.0 * M2 * lam;
    P->phi_b = (mu + sqrt(disc)) / (2.0 * lam);
    double pb = P->phi_b;
    P->dV0 = -(0.5 * M2 * pb * pb - (mu / 3.0) * pb * pb * pb + 0.25 * lam * pb * pb * pb * pb);
    P->ab = A0 - P->dV0;
    double Vpp = (M2 - 2.0 * mu * pb + 3.0 * lam * pb * pb) - 6.0 * P->dV0 / (pb * pb);
    P->lw = 2.0 / sqrt(Vpp);
    double da_over_a = P->dV0 / A0;
    P->Tn = pow(da_over_a / (3.0 * alpha), 0.25);
    P->eta = eta;
}

static inline double eval_a(const Params *P, double phi) {
    double x = phi / P->phi_b;
    if (x <= 0.0) return P->a0;
    if (x >= 1.0) return P->ab;
    return P->a0 - P->dV0 * (3.0 * x * x - 2.0 * x * x * x);
}

static inline double eval_da_dphi(const Params *P, double phi) {
    double x = phi / P->phi_b;
    if (x <= 0.0 || x >= 1.0) return 0.0;
    return -(6.0 * P->dV0 / P->phi_b) * x * (1.0 - x);
}

static inline double eval_V0(const Params *P, double phi) {
    return 0.5 * P->M2 * phi * phi - (P->mu / 3.0) * phi * phi * phi
         + 0.25 * P->lam * phi * phi * phi * phi + P->dV0;
}

static inline double eval_dV0(const Params *P, double phi) {
    return P->M2 * phi - P->mu * phi * phi + P->lam * phi * phi * phi;
}

/* Exact analytic primitive recovery for pure radiation (c_s^2 = 1/3) */
static inline void recover_prim(double E, double Z, double *p_out, double *v_out) {
    if (E < 3.0 * P_FLOOR) E = 3.0 * P_FLOOR;
    double bz = Z / E;
    const double bz_max = 1.0 - 1e-11;
    if (bz > bz_max) bz = bz_max;
    if (bz < -bz_max) bz = -bz_max;
    double v = 3.0 * bz / (2.0 + sqrt(4.0 - 3.0 * bz * bz));
    double p = (E - Z * v) / 3.0;
    if (p < P_FLOOR) p = P_FLOOR;
    *p_out = p;
    *v_out = v;
}

static inline void hlle_flux(double pL, double vL, double pR, double vR, double *FE, double *FZ) {
    double g2L = 1.0 / (1.0 - vL * vL);
    double g2R = 1.0 / (1.0 - vR * vR);
    double EL = (4.0 * g2L - 1.0) * pL;
    double ZL = 4.0 * g2L * pL * vL;
    double ER = (4.0 * g2R - 1.0) * pR;
    double ZR = 4.0 * g2R * pR * vR;

    double fEL = ZL, fZL = ZL * vL + pL;
    double fER = ZR, fZR = ZR * vR + pR;

    double lmL = (vL - CS) / (1.0 - vL * CS);
    double lpL = (vL + CS) / (1.0 + vL * CS);
    double lmR = (vR - CS) / (1.0 - vR * CS);
    double lpR = (vR + CS) / (1.0 + vR * CS);

    double sL = lmL < lmR ? lmL : lmR;
    if (sL > 0.0) sL = 0.0;
    double sR = lpL > lpR ? lpL : lpR;
    if (sR < 0.0) sR = 0.0;

    if (sL >= 0.0) {
        *FE = fEL; *FZ = fZL;
    } else if (sR <= 0.0) {
        *FE = fER; *FZ = fZR;
    } else {
        double inv = 1.0 / (sR - sL);
        *FE = (sR * fEL - sL * fER + sL * sR * (ER - EL)) * inv;
        *FZ = (sR * fZL - sL * fZR + sL * sR * (ZR - ZL)) * inv;
    }
}

typedef struct {
    int N;
    double dr;
    double *phi, *pi, *E, *Z;
    double *p, *v;
    double *phi1, *pi1, *E1, *Z1;
    double *dphi, *dpi, *dE, *dZ;
    double *FE, *FZ;
    double *r, *Vcell, *geom, *Aface;
    double *dp, *dv;
} State;

static void alloc_state(State *S, int N, double dr) {
    S->N = N;
    S->dr = dr;
    S->phi = calloc(N, sizeof(double));
    S->pi  = calloc(N, sizeof(double));
    S->E   = calloc(N, sizeof(double));
    S->Z   = calloc(N, sizeof(double));
    S->p   = calloc(N, sizeof(double));
    S->v   = calloc(N, sizeof(double));
    S->phi1 = calloc(N, sizeof(double));
    S->pi1  = calloc(N, sizeof(double));
    S->E1   = calloc(N, sizeof(double));
    S->Z1   = calloc(N, sizeof(double));
    S->dphi = calloc(N, sizeof(double));
    S->dpi  = calloc(N, sizeof(double));
    S->dE   = calloc(N, sizeof(double));
    S->dZ   = calloc(N, sizeof(double));
    S->FE   = calloc(N + 1, sizeof(double));
    S->FZ   = calloc(N + 1, sizeof(double));
    S->r     = calloc(N, sizeof(double));
    S->Vcell = calloc(N, sizeof(double));
    S->geom  = calloc(N, sizeof(double));
    S->Aface = calloc(N + 1, sizeof(double));
    S->dp    = calloc(N, sizeof(double));
    S->dv    = calloc(N, sizeof(double));
    for (int i = 0; i <= N; i++) {
        double rf = i * dr;
        S->Aface[i] = rf * rf;
    }
    for (int i = 0; i < N; i++) {
        double rL = i * dr, rR = (i + 1) * dr;
        S->r[i] = (i + 0.5) * dr;
        S->Vcell[i] = (rR * rR * rR - rL * rL * rL) / 3.0;
        S->geom[i] = (S->Aface[i + 1] - S->Aface[i]) / S->Vcell[i];
    }
}

static void free_state(State *S) {
    free(S->phi); free(S->pi); free(S->E); free(S->Z);
    free(S->p); free(S->v);
    free(S->phi1); free(S->pi1); free(S->E1); free(S->Z1);
    free(S->dphi); free(S->dpi); free(S->dE); free(S->dZ);
    free(S->FE); free(S->FZ);
    free(S->r); free(S->Vcell); free(S->geom); free(S->Aface);
    free(S->dp); free(S->dv);
}

static void compute_rhs(State *S, const Params *P,
                        const double *phi, const double *pi,
                        const double *E, const double *Z,
                        double *dphi, double *dpi, double *dE, double *dZ) {
    const int N = S->N;
    const double dr = S->dr;
    const double inv_dr = 1.0 / dr;

    for (int i = 0; i < N; i++) {
        recover_prim(E[i], Z[i], &S->p[i], &S->v[i]);
    }
    /* Minmod slopes (with symmetry BC at r=0: p_-1=p_0, v_-1=-v_0) */
    for (int i = 0; i < N; i++) {
        double pL = (i == 0) ? S->p[0] : S->p[i - 1];
        double pR = (i == N - 1) ? S->p[N - 1] : S->p[i + 1];
        double vL = (i == 0) ? -S->v[0] : S->v[i - 1];
        double vR = (i == N - 1) ? S->v[N - 1] : S->v[i + 1];
        S->dp[i] = minmod(S->p[i] - pL, pR - S->p[i]);
        S->dv[i] = minmod(S->v[i] - vL, vR - S->v[i]);
    }

    /* Reflective face at r = 0 */
    double p0_face = S->p[0] - 0.5 * S->dp[0];
    if (p0_face < P_FLOOR) p0_face = P_FLOOR;
    S->FE[0] = 0.0;
    S->FZ[0] = p0_face;

    /* Interior faces i = 1 .. N-1 */
    for (int i = 1; i < N; i++) {
        double pL = S->p[i - 1] + 0.5 * S->dp[i - 1];
        double vL = S->v[i - 1] + 0.5 * S->dv[i - 1];
        double pR = S->p[i] - 0.5 * S->dp[i];
        double vR = S->v[i] - 0.5 * S->dv[i];
        if (pL < P_FLOOR) pL = P_FLOOR;
        if (pR < P_FLOOR) pR = P_FLOOR;
        if (vL > 0.99999) vL = 0.99999;
        if (vL < -0.99999) vL = -0.99999;
        if (vR > 0.99999) vR = 0.99999;
        if (vR < -0.99999) vR = -0.99999;
        hlle_flux(pL, vL, pR, vR, &S->FE[i], &S->FZ[i]);
    }
    /* Zero-gradient outflow face at r = R_max */
    double pN = S->p[N - 1], vN = S->v[N - 1];
    double g2N = 1.0 / (1.0 - vN * vN);
    double ZN = 4.0 * g2N * pN * vN;
    S->FE[N] = ZN;
    S->FZ[N] = ZN * vN + pN;

    for (int i = 0; i < N; i++) {
        double phi_c = phi[i];
        double phi_L = (i == 0) ? phi[0] : phi[i - 1];
        double phi_R = (i == N - 1) ? phi[N - 1] : phi[i + 1];
        double grad_L = (phi_c - phi_L) * inv_dr;
        double grad_R = (phi_R - phi_c) * inv_dr;
        double lapl = (S->Aface[i + 1] * grad_R - S->Aface[i] * grad_L) / S->Vcell[i];
        double phi_r = 0.5 * (phi_R - phi_L) * inv_dr;
        if (i == 0) phi_r = (phi_R - phi_c) * inv_dr * 0.5; /* smooth at origin */

        double a = eval_a(P, phi_c);
        double ap = eval_da_dphi(P, phi_c);
        double T4 = S->p[i] / a;
        double dV0 = eval_dV0(P, phi_c);
        double dVdphi = dV0 - ap * T4;

        /* Friction handled semi-implicitly in step_ssp_rk2! So advection+potential RHS only: */
        dphi[i] = pi[i];
        dpi[i]  = lapl - dVdphi;
        dE[i]   = -(S->Aface[i + 1] * S->FE[i + 1] - S->Aface[i] * S->FE[i]) / S->Vcell[i] - ap * T4 * pi[i];
        dZ[i]   = -(S->Aface[i + 1] * S->FZ[i + 1] - S->Aface[i] * S->FZ[i]) / S->Vcell[i]
                  + S->geom[i] * S->p[i] + ap * T4 * phi_r;
    }
}

/* Exact semi-implicit local friction update (conserves total energy E + 0.5*pi^2 identically!) */
static void apply_friction(State *S, const Params *P, double dt) {
    if (P->eta <= 0.0) return;
    const int N = S->N;
    const double inv_dr = 1.0 / S->dr;
    for (int i = 0; i < N; i++) {
        double phi_L = (i == 0) ? S->phi[0] : S->phi[i - 1];
        double phi_R = (i == N - 1) ? S->phi[N - 1] : S->phi[i + 1];
        double phi_r = (i == 0) ? 0.5 * (phi_R - S->phi[0]) * inv_dr : 0.5 * (phi_R - phi_L) * inv_dr;
        if (fabs(phi_r) < 1e-14 && fabs(S->pi[i]) < 1e-14) continue;
        double p, v;
        recover_prim(S->E[i], S->Z[i], &p, &v);
        double gam = 1.0 / sqrt(1.0 - v * v);
        double c = P->eta * gam;
        /* Backward-Euler on pi: pi_new - pi_old = -dt * c * (pi_new + v*phi_r) */
        double pi_old = S->pi[i];
        double pi_new = (pi_old - dt * c * v * phi_r) / (1.0 + dt * c);
        double S_eff = c * (pi_new + v * phi_r);
        /* Exact energy conservation of scalar kinetic energy change:
         * 0.5*(pi_old^2 - pi_new^2) = 0.5*(pi_old+pi_new)*(pi_old-pi_new) = dt * S_eff * pi_mid!
         * Using pi_mid guarantees d(E + 0.5*pi^2) == 0 to machine precision! */
        double pi_mid = 0.5 * (pi_old + pi_new);
        S->pi[i] = pi_new;
        S->E[i] += dt * S_eff * pi_mid;
        S->Z[i] -= dt * S_eff * phi_r;
        if (S->E[i] < 3.0 * P_FLOOR) S->E[i] = 3.0 * P_FLOOR;
    }
}

static void step_strang(State *S, const Params *P, double dt) {
    const int N = S->N;
    apply_friction(S, P, 0.5 * dt);

    /* SSP-RK2 on scalar + hydro + a' T^4 coupling */
    compute_rhs(S, P, S->phi, S->pi, S->E, S->Z, S->dphi, S->dpi, S->dE, S->dZ);
    for (int i = 0; i < N; i++) {
        S->phi1[i] = S->phi[i] + dt * S->dphi[i];
        S->pi1[i]  = S->pi[i]  + dt * S->dpi[i];
        S->E1[i]   = S->E[i]   + dt * S->dE[i];
        S->Z1[i]   = S->Z[i]   + dt * S->dZ[i];
        if (S->E1[i] < 3.0 * P_FLOOR) S->E1[i] = 3.0 * P_FLOOR;
    }
    compute_rhs(S, P, S->phi1, S->pi1, S->E1, S->Z1, S->dphi, S->dpi, S->dE, S->dZ);
    for (int i = 0; i < N; i++) {
        S->phi[i] = 0.5 * (S->phi[i] + S->phi1[i] + dt * S->dphi[i]);
        S->pi[i]  = 0.5 * (S->pi[i]  + S->pi1[i]  + dt * S->dpi[i]);
        S->E[i]   = 0.5 * (S->E[i]   + S->E1[i]   + dt * S->dE[i]);
        S->Z[i]   = 0.5 * (S->Z[i]   + S->Z1[i]   + dt * S->dZ[i]);
        if (S->E[i] < 3.0 * P_FLOOR) S->E[i] = 3.0 * P_FLOOR;
    }

    apply_friction(S, P, 0.5 * dt);
}

static double thin_wall_sigma(const Params *P) {
    double disc = P->mu * P->mu - 4.0 * P->M2 * P->lam;
    if (disc < 0.0) disc = 0.0;
    double num = P->mu * P->mu + P->mu * sqrt(disc) - 2.0 * P->M2 * P->lam;
    return pow(num, 1.5) / (24.0 * pow(P->lam, 2.5));
}

static void init_bubble(State *S, const Params *P, double Rc_override) {
    double dV_Tn = P->dV0 * (1.0 - pow(P->Tn, 4));
    double Rc = (Rc_override > 0.0) ? Rc_override : (2.0 * thin_wall_sigma(P) / dV_Tn);
    if (Rc < 2.5 * P->lw) Rc = 2.5 * P->lw;
    double T4n = pow(P->Tn, 4);
    for (int i = 0; i < S->N; i++) {
        double r = S->r[i];
        S->phi[i] = P->phi_b * exp(-0.5 * (r * r) / (Rc * Rc));
        S->pi[i] = 0.0;
        double a = eval_a(P, S->phi[i]);
        double p = a * T4n;
        S->E[i] = 3.0 * p;
        S->Z[i] = 0.0;
    }
}

static void init_droplet(State *S, const Params *P, double Rd0) {
    double T4n = pow(P->Tn, 4);
    for (int i = 0; i < S->N; i++) {
        double r = S->r[i];
        S->phi[i] = 0.5 * P->phi_b * (1.0 - tanh((Rd0 - r) / P->lw));
        S->pi[i] = 0.0;
        double a = eval_a(P, S->phi[i]);
        double p = a * T4n;
        S->E[i] = 3.0 * p;
        S->Z[i] = 0.0;
    }
}

static double find_wall_r(const State *S, const Params *P) {
    double half = 0.5 * P->phi_b;
    for (int i = 0; i < S->N - 1; i++) {
        double a = S->phi[i] - half;
        double b = S->phi[i + 1] - half;
        if (a * b <= 0.0 && fabs(b - a) > 1e-14) {
            double frac = -a / (b - a);
            return S->r[i] + frac * S->dr;
        }
    }
    return -1.0;
}

static void diagnostics(const State *S, const Params *P, double *Etot_out, double *Ekin_out, double *vmax_out) {
    double Etot = 0.0, Ekin = 0.0, vmax = 0.0;
    const double inv_dr = 1.0 / S->dr;
    for (int i = 0; i < S->N; i++) {
        double p, v;
        recover_prim(S->E[i], S->Z[i], &p, &v);
        double g2 = 1.0 / (1.0 - v * v);
        double phi_L = (i == 0) ? S->phi[0] : S->phi[i - 1];
        double phi_R = (i == S->N - 1) ? S->phi[S->N - 1] : S->phi[i + 1];
        double phi_r = (i == 0) ? 0.5 * (phi_R - S->phi[0]) * inv_dr : 0.5 * (phi_R - phi_L) * inv_dr;
        double e_sc = 0.5 * S->pi[i] * S->pi[i] + 0.5 * phi_r * phi_r + eval_V0(P, S->phi[i]);
        Etot += (S->E[i] + e_sc) * S->Vcell[i];
        Ekin += 4.0 * p * g2 * v * v * S->Vcell[i];
        if (fabs(v) > vmax) vmax = fabs(v);
    }
    *Etot_out = Etot;
    *Ekin_out = Ekin;
    *vmax_out = vmax;
}

typedef struct {
    double vw_late;
    double K_final;
    double Etot0, Etot_fin, dE_rel;
    double t_end;
    double r_end;
    double vmax;
    double U_f_exp_shell;
    double T_plus_max;
    double r_sh_end;
} RunResult;

static RunResult run_sim(const Params *P, int is_droplet, int N, double dr, double dt,
                         double t_fin, double R0, int dump_every, const char *prof_path) {
    State S;
    alloc_state(&S, N, dr);
    if (is_droplet) init_droplet(&S, P, R0);
    else init_bubble(&S, P, R0);

    double eN = 3.0 * P->a0 * pow(P->Tn, 4) + P->dV0;
    double Etot0, Ekin0, vmax0;
    diagnostics(&S, P, &Etot0, &Ekin0, &vmax0);

    int steps = (int)ceil(t_fin / dt);
    int sample_every = (steps > 400) ? (steps / 400) : 1;

    /* For late-time velocity fit */
    int n_fit = 0;
    double sum_t = 0.0, sum_r = 0.0, sum_tt = 0.0, sum_tr = 0.0;
    double r_prev = find_wall_r(&S, P), t_prev = 0.0;
    double t_end = 0.0, r_end = r_prev;
    double K_final = 0.0, vmax_obs = 0.0;
    double T_plus_max = P->Tn, r_sh_end = 0.0;

    for (int s = 1; s <= steps; s++) {
        step_strang(&S, P, dt);
        double t = s * dt;
        if (s % sample_every == 0 || s == steps) {
            double rw = find_wall_r(&S, P);
            if (is_droplet) {
                if (rw < 0.0 || rw < 0.02 * R0) {
                    double Et, Ek, vm;
                    diagnostics(&S, P, &Et, &Ek, &vm);
                    double denom = (R0 * R0 * R0 / 3.0) * eN;
                    K_final = Ek / denom;
                    t_end = t;
                    r_end = (rw < 0.0) ? 0.0 : rw;
                    if (vm > vmax_obs) vmax_obs = vm;
                    break;
                }
                if (rw > 0.05 * R0 && rw < 0.30 * R0) {
                    sum_t += t; sum_r += rw; sum_tt += t * t; sum_tr += t * rw; n_fit++;
                }
            } else {
                /* Bubble: fit asymptotic wall velocity over second half of run (0.5*t_fin .. t_fin) */
                if (rw > 0.0 && t > 0.5 * t_fin && t < 0.98 * t_fin) {
                    sum_t += t; sum_r += rw; sum_tt += t * t; sum_tr += t * rw; n_fit++;
                }
                /* Stop early if wall or shock gets within 20 cells of outer boundary */
                if (rw > (N - 30) * dr) { t_end = t; r_end = rw; break; }
            }
            if (dump_every > 0 && (s % dump_every == 0)) {
                double Et, Ek, vm;
                diagnostics(&S, P, &Et, &Ek, &vm);
                printf("  t=%.1f rw=%.2f vm=%.4f dE=%.2e\n", t, rw, vm, (Et - Etot0) / Etot0);
            }
            r_prev = rw; t_prev = t; t_end = t; r_end = rw;
        }
    }
    (void)r_prev; (void)t_prev;

    double Et_fin, Ek_fin, vm_fin;
    diagnostics(&S, P, &Et_fin, &Ek_fin, &vm_fin);
    if (vm_fin > vmax_obs) vmax_obs = vm_fin;

    RunResult R;
    memset(&R, 0, sizeof(R));
    if (n_fit >= 4) {
        double denom = n_fit * sum_tt - sum_t * sum_t;
        R.vw_late = (fabs(denom) > 1e-12) ? ((n_fit * sum_tr - sum_t * sum_r) / denom) : 0.0;
    } else {
        R.vw_late = 0.0;
    }
    if (is_droplet) {
        if (K_final <= 0.0) {
            double r_lo = (r_end > 0.0) ? r_end : 0.0;
            double denom = ((R0 * R0 * R0 - r_lo * r_lo * r_lo) / 3.0) * eN;
            K_final = (denom > 0.0) ? Ek_fin / denom : 0.0;
        }
        R.K_final = K_final;
    } else {
        double r_b = (r_end > 0.0) ? r_end : 1.0;
        double denom = (r_b * r_b * r_b / 3.0) * eN;
        R.K_final = (denom > 0.0) ? Ek_fin / denom : 0.0;
        double denom_w = (r_b * r_b * r_b / 3.0) * (4.0 * P->a0 * pow(P->Tn, 4));
        R.U_f_exp_shell = (denom_w > 0.0) ? sqrt(Ek_fin / denom_w) : 0.0;
        /* Track max T right ahead of wall and shock radius */
        for (int i = 0; i < S.N; i++) {
            double p, v;
            recover_prim(S.E[i], S.Z[i], &p, &v);
            if (S.r[i] > r_b + 2.0 * P->lw) {
                double T = pow(p / eval_a(P, S.phi[i]), 0.25);
                if (T > T_plus_max) T_plus_max = T;
                if (fabs(v) > 1e-3 && S.r[i] > r_sh_end) r_sh_end = S.r[i];
            }
        }
        R.T_plus_max = T_plus_max;
        R.r_sh_end = r_sh_end;
    }
    R.Etot0 = Etot0;
    R.Etot_fin = Et_fin;
    R.dE_rel = (Et_fin - Etot0) / fabs(Etot0);
    R.t_end = t_end;
    R.r_end = r_end;
    R.vmax = vmax_obs;

    if (prof_path && prof_path[0]) {
        FILE *fp = fopen(prof_path, "w");
        if (fp) {
            fprintf(fp, "# r phi v T p\n");
            int stride = (S.N > 600) ? (S.N / 600) : 1;
            for (int i = 0; i < S.N; i += stride) {
                double p, v;
                recover_prim(S.E[i], S.Z[i], &p, &v);
                double T = pow(p / eval_a(P, S.phi[i]), 0.25);
                fprintf(fp, "%.4f %.6e %.6e %.6e %.6e\n", S.r[i], S.phi[i], v, T, p);
            }
            fclose(fp);
        }
    }

    free_state(&S);
    return R;
}

/* Shoot eta to match target asymptotic expanding-bubble wall speed vw_target */
static double shoot_eta(double da_over_a, int use_explicit, double M2_e, double mu_e, double lam_e,
                        double alpha, double vw_target, double dr, double dt, double t_bub,
                        double *eta_lo_hint, double *eta_hi_hint, RunResult *bub_out) {
    double eta_lo = (eta_lo_hint && *eta_lo_hint > 0.0) ? *eta_lo_hint : 0.1;
    double eta_hi = (eta_hi_hint && *eta_hi_hint > 0.0) ? *eta_hi_hint : 2.0;
    double r_max = t_bub * 0.98 + 400.0;
    int N = (int)ceil(r_max / dr);

    Params P;
    double f_lo = 0.0, f_hi = 0.0;
    RunResult rb;

    /* Expand bracket so f(eta_lo) > 0 (wall too fast) and f(eta_hi) < 0 (wall too slow) */
    for (int it = 0; it < 12; it++) {
        if (use_explicit) init_params_explicit(&P, M2_e, mu_e, lam_e, alpha, eta_lo);
        else init_params_fixed_M2_lw(&P, da_over_a, 0.0427, 5.23, alpha, eta_lo);
        rb = run_sim(&P, 0, N, dr, dt, t_bub, 0.0, 0, NULL);
        f_lo = rb.vw_late - vw_target;
        if (f_lo >= 0.0) break;
        eta_lo *= 0.5;
        if (eta_lo < 0.01) break;
    }
    for (int it = 0; it < 14; it++) {
        if (use_explicit) init_params_explicit(&P, M2_e, mu_e, lam_e, alpha, eta_hi);
        else init_params_fixed_M2_lw(&P, da_over_a, 0.0427, 5.23, alpha, eta_hi);
        rb = run_sim(&P, 0, N, dr, dt, t_bub, 0.0, 0, NULL);
        f_hi = rb.vw_late - vw_target;
        if (f_hi <= 0.0) break;
        eta_hi *= 1.8;
        if (eta_hi > 80.0) break;
    }
    if (f_lo * f_hi > 0.0) {
        if (bub_out) *bub_out = rb;
        return -1.0;
    }

    double eta_mid = 0.5 * (eta_lo + eta_hi);
    for (int it = 0; it < 10; it++) {
        eta_mid = 0.5 * (eta_lo + eta_hi);
        if (use_explicit) init_params_explicit(&P, M2_e, mu_e, lam_e, alpha, eta_mid);
        else init_params_fixed_M2_lw(&P, da_over_a, 0.0427, 5.23, alpha, eta_mid);
        rb = run_sim(&P, 0, N, dr, dt, t_bub, 0.0, 0, NULL);
        double fm = rb.vw_late - vw_target;
        if (fabs(fm) < 0.0025 || (eta_hi - eta_lo) / eta_mid < 0.01) break;
        if (fm > 0.0) eta_lo = eta_mid;
        else eta_hi = eta_mid;
    }
    if (bub_out) *bub_out = rb;
    return eta_mid;
}

int main(int argc, char **argv) {
    /* Modes:
     *   ./droplet_1d scan <out_csv> [Rd0] [dr] [dt]
     *   ./droplet_1d shoot_pair <da> <alpha> <vw> <dr> <dt> <t_bub> <Rd0> [run_drop:0|1] [t_drop_mult]
     *   ./droplet_1d single <mode:bubble|droplet> <da/a> <alpha> <eta> <R0> <dr> <dt> <t_fin> <N> [prof_out]
     *   ./droplet_1d validate <out_csv>
     *   ./droplet_1d check_2603 <out_csv>
     */
    if (argc < 2) {
        fprintf(stderr, "Usage: %s <scan|validate|single|check_2603> ...\n", argv[0]);
        return 1;
    }

    if (strcmp(argv[1], "single") == 0) {
        int is_drop = (strcmp(argv[2], "droplet") == 0);
        double da = atof(argv[3]);
        double alpha = atof(argv[4]);
        double eta = atof(argv[5]);
        double R0 = atof(argv[6]);
        double dr = atof(argv[7]);
        double dt = atof(argv[8]);
        double t_fin = atof(argv[9]);
        int N = atoi(argv[10]);
        const char *prof = (argc > 11) ? argv[11] : NULL;
        Params P;
        init_params_fixed_M2_lw(&P, da, 0.0427, 5.23, alpha, eta);
        printf("Params: da/a=%.4f alpha=%.4f Tn=%.4f phi_b=%.4f mu=%.4f lam=%.4f lw=%.4f eta=%.4f\n",
               da, alpha, P.Tn, P.phi_b, P.mu, P.lam, P.lw, eta);
        RunResult R = run_sim(&P, is_drop, N, dr, dt, t_fin, R0, (int)(t_fin / (5 * dt)), prof);
        printf("Result: vw_late=%.5f K=%.6f U_f_exp=%.5f T_p_max=%.4f r_sh=%.1f t_end=%.1f r_end=%.1f vmax=%.4f dE_rel=%.3e\n",
               R.vw_late, R.K_final, R.U_f_exp_shell, R.T_plus_max, R.r_sh_end, R.t_end, R.r_end, R.vmax, R.dE_rel);
        return 0;
    }

    if (strcmp(argv[1], "validate") == 0) {
        const char *out_csv = (argc > 2) ? argv[2] : "droplet_1d_validate.csv";
        FILE *fp = fopen(out_csv, "w");
        fprintf(fp, "vw_target,alpha,Tn,eta_ref,eta_shot,vw_bub,vw_drop_abs,vw_drop_ref,K_b,K_d,Kd_over_Kb,Kd_over_Kb_ref,dE_drop,Rd0,dr,dt\n");
        /* Validate against 2204.03396 Table 2 & Table 4 (da/a=0.0059, vw=0.24) */
        struct { double alpha, eta_ref, vw_d_ref, kd_ref; } t4[] = {
            {0.050, 1.2, 0.20, 1.3},
            {0.160, 1.8, 0.14, 1.0},
            {0.340, 5.1, 0.045, 0.76},
        };
        double dr = 1.0, dt = 0.25, Rd0 = 1000.0;
        for (int i = 0; i < 3; i++) {
            double alpha = t4[i].alpha;
            double lo = 0.5 * t4[i].eta_ref, hi = 1.5 * t4[i].eta_ref;
            RunResult rb;
            double eta = shoot_eta(0.0059, 0, 0, 0, 0, alpha, 0.24, dr, dt, 3000.0, &lo, &hi, &rb);
            /* Evaluate bubble at Rd0 radius for exact K_b(R_ref = R_d0)! */
            Params P;
            init_params_fixed_M2_lw(&P, 0.0059, 0.0427, 5.23, alpha, eta);
            double tb_ref = Rd0 / 0.24 * 1.15;
            int Nb = (int)ceil((tb_ref * 0.65 + 400.0) / dr);
            RunResult rb2 = run_sim(&P, 0, Nb, dr, dt, tb_ref, 0.0, 0, NULL);
            /* Ensure outgoing acoustic shell (speed c_s = 0.577) NEVER exits box during droplet collapse! */
            double t_drop_max = (alpha > 0.25) ? 26000.0 : 12000.0;
            int Nd = (int)ceil((Rd0 + 0.65 * t_drop_max + 200.0) / dr);
            RunResult rd = run_sim(&P, 1, Nd, dr, dt, t_drop_max, Rd0, 0, NULL);
            double ratio = (rb2.K_final > 0) ? rd.K_final / rb2.K_final : -1.0;
            printf("VAL a=%.3f eta=%.2f(ref %.2f) vw_b=%.3f |vw_d|=%.3f(ref %.3f) K_d/K_b=%.3f(ref %.2f) t_ev/Rd0=%.1f dE=%.2e\n",
                   alpha, eta, t4[i].eta_ref, rb2.vw_late, fabs(rd.vw_late), t4[i].vw_d_ref,
                   ratio, t4[i].kd_ref, rd.t_end / Rd0, rd.dE_rel);
            fprintf(fp, "0.24,%.3f,%.4f,%.2f,%.4f,%.4f,%.4f,%.3f,%.6f,%.6f,%.4f,%.2f,%.3e,%.0f,%.2f,%.2f\n",
                    alpha, P.Tn, t4[i].eta_ref, eta, rb2.vw_late, fabs(rd.vw_late), t4[i].vw_d_ref,
                    rb2.K_final, rd.K_final, ratio, t4[i].kd_ref, rd.dE_rel, Rd0, dr, dt);
            fflush(fp);
        }
        /* Validate vw=0.44 eta vs 1906.00480 Table 1 */
        struct { double alpha, eta_ref, uf_ref; } t1[] = {
            {0.050, 0.66, 0.061},
            {0.160, 0.94, 0.16},
            {0.340, 1.70, 0.30},
            {0.500, 3.50, 0.39},
        };
        for (int i = 0; i < 4; i++) {
            double lo = 0.5 * t1[i].eta_ref, hi = 1.5 * t1[i].eta_ref;
            RunResult rb;
            double eta = shoot_eta(0.0059, 0, 0, 0, 0, t1[i].alpha, 0.44, dr, dt, 2400.0, &lo, &hi, &rb);
            printf("VAL1906 vw=0.44 a=%.3f eta=%.3f(ref %.2f) vw_b=%.3f U_f=%.4f(ref %.3f) dE=%.2e\n",
                   t1[i].alpha, eta, t1[i].eta_ref, rb.vw_late, rb.U_f_exp_shell, t1[i].uf_ref, rb.dE_rel);
            fprintf(fp, "0.44,%.3f,%.4f,%.2f,%.4f,%.4f,0,0,%.6f,0,0,0,%.3e,0,%.2f,%.2f\n",
                    t1[i].alpha, pow(0.0059 / (3.0 * t1[i].alpha), 0.25), t1[i].eta_ref, eta,
                    rb.vw_late, rb.K_final, rb.dE_rel, dr, dt);
            fflush(fp);
        }
        fclose(fp);
        return 0;
    }

    if (strcmp(argv[1], "scan") == 0) {
        const char *out_csv = (argc > 2) ? argv[2] : "droplet_1d_scan.csv";
        double Rd0 = (argc > 3) ? atof(argv[3]) : 2000.0;
        double dr  = (argc > 4) ? atof(argv[4]) : 1.0;
        double dt  = (argc > 5) ? atof(argv[5]) : 0.25;
        FILE *fp = fopen(out_csv, "w");
        fprintf(fp, "vw_target,alpha,da_over_a,Tn,phi_b,mu,lam,eta_shot,vw_bub,vw_drop_abs,t_evap_over_Rd0,"
                    "K_b,K_d,Kd_over_Kb,U_f_exp,T_plus_max,r_sh_over_rb,dE_bub,dE_drop,Rd0,dr,dt\n");

        double vws[] = {0.24, 0.44, 0.56};
        double alphas[] = {0.05, 0.16, 0.34, 0.50};
        double das[] = {0.0059, 0.059, 0.10};

        for (int iv = 0; iv < 3; iv++) {
            double vw = vws[iv];
            for (int ia = 0; ia < 4; ia++) {
                double alpha = alphas[ia];
                /* Skip vw=0.24, alpha=0.50 (no deflagration solution!) */
                if (vw < 0.30 && alpha > 0.42) continue;
                for (int id = 0; id < 3; id++) {
                    double da = das[id];
                    if (da >= 3.0 * alpha) continue;
                    double t_bub = (vw < 0.30) ? 3500.0 : 2400.0;
                    double lo = 0.25, hi = 2.0;
                    if (vw < 0.30 && alpha < 0.25)  { lo = 0.4; hi = 3.5; }
                    if (vw < 0.30 && alpha >= 0.25) { lo = 2.0; hi = 12.0; }
                    if (vw > 0.30 && vw < 0.50 && alpha >= 0.45) { lo = 1.0; hi = 6.0; }
                    if (vw > 0.50) { lo = 0.15; hi = 2.5; }
                    RunResult rb_shoot;
                    double eta = shoot_eta(da, 0, 0, 0, 0, alpha, vw, dr, dt, t_bub, &lo, &hi, &rb_shoot);
                    if (eta < 0.0) {
                        printf("SCAN SKIP vw=%.2f a=%.2f da/a=%.4f (no eta bracket)\n", vw, alpha, da);
                        continue;
                    }
                    Params P;
                    init_params_fixed_M2_lw(&P, da, 0.0427, 5.23, alpha, eta);
                    /* Run bubble to approx R_b ~ Rd0 */
                    double tb2 = Rd0 / vw * 1.15;
                    if (tb2 > 10000.0) tb2 = 10000.0;
                    int Nb = (int)ceil((tb2 * 0.70 + 400.0) / dr);
                    RunResult rb = run_sim(&P, 0, Nb, dr, dt, tb2, 0.0, 0, NULL);
                    /* Run droplet from Rd0 with full box so outgoing sound wave stays inside! */
                    double td_max = Rd0 * ((alpha >= 0.30 && vw < 0.30) ? 26.0 : 12.0);
                    int Nd = (int)ceil((Rd0 + 0.65 * td_max + 200.0) / dr);
                    RunResult rd = run_sim(&P, 1, Nd, dr, dt, td_max, Rd0, 0, NULL);
                    double ratio = (rb.K_final > 0.0) ? (rd.K_final / rb.K_final) : -1.0;
                    double r_sh_rat = (rb.r_end > 0.0) ? (rb.r_sh_end / rb.r_end) : 0.0;
                    printf("vw=%.2f a=%.2f da/a=%.4f eta=%.3f vwb=%.3f |vwd|=%.3f tevap=%.1f Kb=%.5f Kd=%.5f Kd/Kb=%.3f dEd=%.2e\n",
                           vw, alpha, da, eta, rb.vw_late, fabs(rd.vw_late), rd.t_end / Rd0,
                           rb.K_final, rd.K_final, ratio, rd.dE_rel);
                    fprintf(fp, "%.2f,%.2f,%.4f,%.4f,%.4f,%.5f,%.5f,%.4f,%.4f,%.4f,%.3f,%.6f,%.6f,%.4f,%.4f,%.4f,%.4f,%.3e,%.3e,%.0f,%.2f,%.2f\n",
                            vw, alpha, da, P.Tn, P.phi_b, P.mu, P.lam, eta, rb.vw_late, fabs(rd.vw_late),
                            rd.t_end / Rd0, rb.K_final, rd.K_final, ratio, rb.U_f_exp_shell,
                            rb.T_plus_max, r_sh_rat, rb.dE_rel, rd.dE_rel, Rd0, dr, dt);
                    fflush(fp);
                }
            }
        }
        fclose(fp);
        return 0;
    }

    if (strcmp(argv[1], "shoot_pair") == 0) {
        /* ./droplet_1d shoot_pair <da> <alpha> <vw> <dr> <dt> <t_bub> <Rd0> [run_drop:0|1] [t_drop_mult] */
        double da = atof(argv[2]);
        double alpha = atof(argv[3]);
        double vw = atof(argv[4]);
        double dr = atof(argv[5]);
        double dt = atof(argv[6]);
        double t_bub = atof(argv[7]);
        double Rd0 = atof(argv[8]);
        int run_drop = (argc > 9) ? atoi(argv[9]) : 1;
        double td_mult = (argc > 10) ? atof(argv[10]) : ((alpha >= 0.30 && vw < 0.30) ? 26.0 : 12.0);
        double lo = 0.20, hi = 2.0;
        if (vw < 0.30 && alpha < 0.25)  { lo = 0.3; hi = 3.5; }
        if (vw < 0.30 && alpha >= 0.25) { lo = 2.0; hi = 14.0; }
        if (vw > 0.30 && vw < 0.50 && alpha >= 0.45) { lo = 1.0; hi = 6.0; }
        if (vw > 0.50) { lo = 0.10; hi = 2.5; }
        RunResult rb_s;
        double eta = shoot_eta(da, 0, 0, 0, 0, alpha, vw, dr, dt, t_bub, &lo, &hi, &rb_s);
        if (eta < 0.0) { printf("FAIL_ETA %.4f %.4f %.4f\n", vw, alpha, da); return 2; }
        Params P;
        init_params_fixed_M2_lw(&P, da, 0.0427, 5.23, alpha, eta);
        double tb2 = Rd0 / vw * 1.15;
        if (tb2 > 8000.0) tb2 = 8000.0;
        int Nb = (int)ceil((tb2 * 0.85 + 400.0) / dr);
        RunResult rb = run_sim(&P, 0, Nb, dr, dt, tb2, 0.0, 0, NULL);
        RunResult rd; memset(&rd, 0, sizeof(rd));
        double ratio = -1.0;
        if (run_drop) {
            double td_max = Rd0 * td_mult;
            int Nd = (int)ceil((Rd0 + 0.65 * td_max + 200.0) / dr);
            rd = run_sim(&P, 1, Nd, dr, dt, td_max, Rd0, 0, NULL);
            ratio = (rb.K_final > 0.0) ? (rd.K_final / rb.K_final) : -1.0;
        }
        double r_sh_rat = (rb.r_end > 0.0) ? (rb.r_sh_end / rb.r_end) : 0.0;
        printf("PAIR,%.2f,%.2f,%.4f,%.4f,%.4f,%.5f,%.5f,%.4f,%.4f,%.4f,%.3f,%.6f,%.6f,%.4f,%.4f,%.4f,%.4f,%.3e,%.3e,%.0f,%.2f,%.2f\n",
               vw, alpha, da, P.Tn, P.phi_b, P.mu, P.lam, eta, rb.vw_late, fabs(rd.vw_late),
               rd.t_end / Rd0, rb.K_final, rd.K_final, ratio, rb.U_f_exp_shell,
               rb.T_plus_max, r_sh_rat, rb.dE_rel, rd.dE_rel, Rd0, dr, dt);
        return 0;
    }

    if (strcmp(argv[1], "check_2603") == 0) {
        /* Side check with 2603.22397 Sec. 3.2 parameters: M^2=0.1662, mu=0.312, lam=0.0732 (da/a=0.060, lw=2.873) */
        const char *out_csv = (argc > 2) ? argv[2] : "droplet_1d_2603_check.csv";
        FILE *fp = fopen(out_csv, "w");
        fprintf(fp, "vw_target,alpha,M2,mu,lam,da_over_a,lw,eta_shot,vw_bub,vw_drop_abs,t_evap_over_Rd0,K_b,K_d,Kd_over_Kb,dE_drop\n");
        double Rd0 = 2000.0, dr = 0.5, dt = 0.125; /* finer dr for narrower lw=2.873! */
        double alphas[] = {0.05, 0.16, 0.34};
        for (int i = 0; i < 3; i++) {
            double alpha = alphas[i];
            double lo = 0.05, hi = 4.0;
            RunResult rb_s;
            double eta = shoot_eta(0.0, 1, 0.1662, 0.312, 0.0732, alpha, 0.24, dr, dt, 3000.0, &lo, &hi, &rb_s);
            if (eta < 0.0) continue;
            Params P;
            init_params_explicit(&P, 0.1662, 0.312, 0.0732, alpha, eta);
            int Nd = (int)ceil((Rd0 + 0.65 * (Rd0 * 26.0) + 200.0) / dr);
            RunResult rd = run_sim(&P, 1, Nd, dr, dt, Rd0 * 26.0, Rd0, 0, NULL);
            double ratio = (rb_s.K_final > 0.0) ? rd.K_final / rb_s.K_final : -1.0;
            printf("2603 vw=0.24 a=%.2f lw=%.3f eta=%.3f |vwd|=%.3f Kd/Kb=%.3f dE=%.2e\n",
                   alpha, P.lw, eta, fabs(rd.vw_late), ratio, rd.dE_rel);
            fprintf(fp, "0.24,%.2f,0.1662,0.312,0.0732,%.5f,%.4f,%.4f,%.4f,%.4f,%.3f,%.6f,%.6f,%.4f,%.3e\n",
                    alpha, P.dV0 / P.a0, P.lw, eta, rb_s.vw_late, fabs(rd.vw_late), rd.t_end / Rd0,
                    rb_s.K_final, rd.K_final, ratio, rd.dE_rel);
            fflush(fp);
        }
        fclose(fp);
        return 0;
    }

    fprintf(stderr, "Unknown mode: %s\n", argv[1]);
    return 1;
}
