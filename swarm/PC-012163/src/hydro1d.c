/*
 * hydro1d.c -- High-resolution shock-capturing (HRSC) 1D planar (d=1) and
 * spherical (d=3) relativistic barotropic Euler solver: p = c_s^2 * e.
 *
 * Conserved variables: E = T^{00} = w*(gamma^2 - q), M = T^{0r} = w*gamma^2*v
 * where q = c_s^2/(1+c_s^2), w = e + p = (1+c_s^2)*e, e = (1-q)*w.
 *
 * Spatial reconstruction: MUSCL (minmod, vanleer, mc) or WENO5-JS.
 * Riemann solvers: HLLE (exact relativistic acoustic speeds) or KT (LLF).
 * Time integration: SSP-RK3.
 *
 * Usage:
 *   ./hydro1d <mode> <alpha> <gamma_w> <cs2> <dx_over_Rc> <t_end_over_Rc>
 *             <cfl> <solver:hlle|kt> <recon:minmod|vanleer|mc|weno5>
 *             <out_prefix> [extra]
 */

#define _GNU_SOURCE
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef double real;

static real g_cs2 = 1.0 / 3.0;
static real g_cs  = 0.5773502691896257645;
static real g_q   = 0.25;
static real g_1mq = 0.75;
static real g_1pc = 4.0 / 3.0;

static void set_eos(real cs2) {
    g_cs2 = cs2;
    g_cs = sqrt(cs2);
    g_1pc = 1.0 + cs2;
    g_q = cs2 / (1.0 + cs2);
    g_1mq = 1.0 / (1.0 + cs2);
}

typedef struct { real E, M; } Cons;
typedef struct { real w, v; } Prim;

static inline Cons prim_to_cons(real w, real v) {
    real v2 = v * v;
    if (v2 >= 1.0 - 1e-15) v2 = 1.0 - 1e-15;
    real g2 = 1.0 / (1.0 - v2);
    Cons c;
    c.E = w * (g2 - g_q);
    c.M = w * g2 * v;
    return c;
}

static inline Prim cons_to_prim(real E, real M) {
    if (E < 1e-30) { Prim p = {1e-30, 0.0}; return p; }
    real absM = fabs(M);
    if (absM >= E * (1.0 - 1e-14)) absM = E * (1.0 - 1e-14);
    real mu = absM / E;
    real disc = 1.0 - 4.0 * g_q * g_1mq * mu * mu;
    if (disc < 0.0) disc = 0.0;
    real sq = sqrt(disc);
    real vmag = (2.0 * g_1mq * mu) / (1.0 + sq);
    if (vmag >= 1.0 - 1e-14) vmag = 1.0 - 1e-14;
    real v = (M >= 0.0) ? vmag : -vmag;
    real one_m_v2 = 1.0 - vmag * vmag;
    real g2 = 1.0 / one_m_v2;
    real E2mM2 = (E - absM) * (E + absM);
    real w;
    if (E2mM2 > 0.0 && vmag > 0.5) {
        real denom = (1.0 - 2.0 * g_q) * g2 + g_q * g_q;
        w = sqrt(E2mM2 / denom);
    } else {
        w = g_1pc * (E - M * v);
    }
    if (w < 1e-30) w = 1e-30;
    Prim p = {w, v};
    return p;
}

static inline Cons flux_of(real E, real M, real w, real v) {
    (void)E;
    Cons f;
    f.E = M;
    f.M = M * v + g_q * w;
    return f;
}

static inline void wave_speeds(real v, real *lam_m, real *lam_p) {
    *lam_m = (v - g_cs) / (1.0 - v * g_cs);
    *lam_p = (v + g_cs) / (1.0 + v * g_cs);
}

static inline real entropy_density(real w) {
    return pow(w > 1e-30 ? w : 1e-30, g_1mq);
}

static inline real minmod2(real a, real b) {
    if (a * b <= 0.0) return 0.0;
    return (fabs(a) < fabs(b)) ? a : b;
}
static inline real minmod3(real a, real b, real c) {
    if (a > 0 && b > 0 && c > 0) return fmin(a, fmin(b, c));
    if (a < 0 && b < 0 && c < 0) return fmax(a, fmax(b, c));
    return 0.0;
}
static inline real slope_lim(real dm, real dp, int rmode) {
    if (rmode == 0) return minmod2(dm, dp);
    if (rmode == 1) {
        if (dm * dp <= 0.0) return 0.0;
        return 2.0 * dm * dp / (dm + dp);
    }
    if (rmode == 2) return minmod3(0.5 * (dm + dp), 2.0 * dm, 2.0 * dp);
    return 0.0;
}

static inline real weno5_left(real vm2, real vm1, real v0, real vp1, real vp2) {
    const real eps = 1e-6;
    real b0 = (13.0/12.0)*(vm2 - 2.0*vm1 + v0)*(vm2 - 2.0*vm1 + v0)
            + 0.25*(vm2 - 4.0*vm1 + 3.0*v0)*(vm2 - 4.0*vm1 + 3.0*v0);
    real b1 = (13.0/12.0)*(vm1 - 2.0*v0 + vp1)*(vm1 - 2.0*v0 + vp1)
            + 0.25*(vm1 - vp1)*(vm1 - vp1);
    real b2 = (13.0/12.0)*(v0 - 2.0*vp1 + vp2)*(v0 - 2.0*vp1 + vp2)
            + 0.25*(3.0*v0 - 4.0*vp1 + vp2)*(3.0*v0 - 4.0*vp1 + vp2);
    real a0 = 0.1 / ((eps + b0)*(eps + b0));
    real a1 = 0.6 / ((eps + b1)*(eps + b1));
    real a2 = 0.3 / ((eps + b2)*(eps + b2));
    real inv = 1.0 / (a0 + a1 + a2);
    real p0 = (1.0/3.0)*vm2 - (7.0/6.0)*vm1 + (11.0/6.0)*v0;
    real p1 = -(1.0/6.0)*vm1 + (5.0/6.0)*v0 + (1.0/3.0)*vp1;
    real p2 = (1.0/3.0)*v0 + (5.0/6.0)*vp1 - (1.0/6.0)*vp2;
    return (a0*p0 + a1*p1 + a2*p2) * inv;
}

static inline Cons riemann_flux(Cons UL, Cons UR, int smode) {
    Prim PL = cons_to_prim(UL.E, UL.M);
    Prim PR = cons_to_prim(UR.E, UR.M);
    Cons FL = flux_of(UL.E, UL.M, PL.w, PL.v);
    Cons FR = flux_of(UR.E, UR.M, PR.w, PR.v);
    real lmL, lpL, lmR, lpR;
    wave_speeds(PL.v, &lmL, &lpL);
    wave_speeds(PR.v, &lmR, &lpR);
    Cons out;
    if (smode == 1) { /* KT / LLF */
        real a = fmax(fmax(fabs(lmL), fabs(lpL)), fmax(fabs(lmR), fabs(lpR)));
        out.E = 0.5*(FL.E + FR.E) - 0.5*a*(UR.E - UL.E);
        out.M = 0.5*(FL.M + FR.M) - 0.5*a*(UR.M - UL.M);
        return out;
    }
    /* HLLE */
    real sL = fmin(0.0, fmin(lmL, lmR));
    real sR = fmax(0.0, fmax(lpL, lpR));
    if (sL >= 0.0) return FL;
    if (sR <= 0.0) return FR;
    real inv = 1.0 / (sR - sL);
    out.E = (sR*FL.E - sL*FR.E + sL*sR*(UR.E - UL.E)) * inv;
    out.M = (sR*FL.M - sL*FR.M + sL*sR*(UR.M - UL.M)) * inv;
    return out;
}

typedef struct {
    int n;
    real *xi, *w, *v;
    real vw, vJ, vf, gf, wm, w0, xi_end, sigma_rel;
} DetProfile;

static DetProfile build_det_profile(real alpha, real gamma_w, real cs2, int d) {
    DetProfile dp;
    memset(&dp, 0, sizeof(dp));
    real cs = sqrt(cs2);
    real vw = sqrt(1.0 - 1.0 / (gamma_w * gamma_w));
    real vJ = (cs + sqrt(alpha*alpha + (1.0 - cs2)*alpha)) / (1.0 + alpha);
    if (vw <= vJ) {
        fprintf(stderr, "ERROR: vw=%.8f <= vJ=%.8f for alpha=%.2f gw=%.2f cs2=%.4f\n",
                vw, vJ, alpha, gamma_w, cs2);
        exit(2);
    }
    real B = (1.0 + alpha)*vw + (cs2 - alpha)/vw;
    real vm = 0.5*(B + sqrt(fmax(0.0, B*B - 4.0*cs2)));
    real vf = (vw - vm) / (1.0 - vw*vm);
    real gm2 = 1.0 / (1.0 - vm*vm);
    real wm = (gamma_w*gamma_w*vw) / (gm2*vm);
    dp.vw = vw; dp.vJ = vJ; dp.vf = vf;
    dp.gf = 1.0 / sqrt(1.0 - vf*vf);
    dp.wm = wm;

    if (d == 1) {
        real xi_p = (vf + cs) / (1.0 + vf*cs);
        int N = 4000;
        dp.n = N + 2;
        dp.xi = malloc(dp.n * sizeof(real));
        dp.w  = malloc(dp.n * sizeof(real));
        dp.v  = malloc(dp.n * sizeof(real));
        dp.xi[0] = cs;
        dp.v[0] = 0.0;
        real C = log(wm)/(1.0 + cs2) - atanh(vf)/cs;
        dp.w[0] = exp((1.0 + cs2) * C);
        for (int i = 1; i <= N; i++) {
            real xi = cs + (xi_p - cs) * ((real)i / N);
            real v = (xi - cs) / (1.0 - cs*xi);
            dp.xi[i] = xi;
            dp.v[i] = v;
            dp.w[i] = exp((1.0 + cs2) * (C + atanh(v)/cs));
        }
        dp.xi[N+1] = vw;
        dp.v[N+1] = vf;
        dp.w[N+1] = wm;
        dp.w0 = dp.w[0];
        dp.xi_end = cs;
        return dp;
    }

    int N = 40000;
    real *xi_t = malloc((N + 1) * sizeof(real));
    real *v_t  = malloc((N + 1) * sizeof(real));
    real *lnw_t = malloc((N + 1) * sizeof(real));
    real xi = vw, lnw = log(wm), v = vf;
    int count = 0;
    xi_t[0] = xi; v_t[0] = v; lnw_t[0] = lnw;
    for (int i = 1; i <= N; i++) {
        real s = (real)i / N;
        real u_cur = 0.5*(1.0 - cos(M_PI * s));
        real v_next = vf * (1.0 - u_cur);
        if (v_next < 1e-10) v_next = 1e-10;
        real dv = v_next - v;
        if (dv >= 0.0) continue;
        real kv[4], kl[4];
        int ok = 1;
        for (int st = 0; st < 4; st++) {
            real f = (st == 0) ? 0.0 : (st == 3 ? 1.0 : 0.5);
            real vs = v + f * dv;
            real xis = xi + (st == 0 ? 0.0 : f * dv * kv[st-1]);
            real omvx = 1.0 - vs * xis;
            real mu = (xis - vs) / omvx;
            if (mu <= cs || vs <= 1e-12) { ok = 0; break; }
            kv[st] = (xis / (real)(d - 1)) * (mu*mu/cs2 - 1.0) * omvx / (vs * (1.0 - vs*vs));
            kl[st] = ((1.0 + cs2) / cs2) * mu / (1.0 - vs*vs);
        }
        if (!ok) break;
        real xi_new = xi + (dv/6.0)*(kv[0] + 2*kv[1] + 2*kv[2] + kv[3]);
        real lnw_new = lnw + (dv/6.0)*(kl[0] + 2*kl[1] + 2*kl[2] + kl[3]);
        real mu_new = (xi_new - v_next) / (1.0 - v_next * xi_new);
        if (mu_new < cs) break;
        xi = xi_new; lnw = lnw_new; v = v_next;
        count++;
        xi_t[count] = xi; v_t[count] = v; lnw_t[count] = lnw;
    }
    dp.n = count + 1;
    dp.xi = malloc(dp.n * sizeof(real));
    dp.v  = malloc(dp.n * sizeof(real));
    dp.w  = malloc(dp.n * sizeof(real));
    for (int i = 0; i < dp.n; i++) {
        dp.xi[i] = xi_t[count - i];
        dp.v[i]  = v_t[count - i];
        dp.w[i]  = exp(lnw_t[count - i]);
    }
    dp.w0 = dp.w[0];
    dp.xi_end = dp.xi[0];
    free(xi_t); free(v_t); free(lnw_t);

    real sig = 0.0, ep = g_1mq;
    for (int i = 0; i < dp.n - 1; i++) {
        real dxi = dp.xi[i+1] - dp.xi[i];
        real e0 = dp.w[i]*(1.0/(1.0 - dp.v[i]*dp.v[i]) - g_q);
        real e1 = dp.w[i+1]*(1.0/(1.0 - dp.v[i+1]*dp.v[i+1]) - g_q);
        sig += 0.5 * ((e0 - ep) + (e1 - ep)) * dxi;
    }
    dp.sigma_rel = sig;
    return dp;
}

static void free_det_profile(DetProfile *dp) {
    free(dp->xi); free(dp->w); free(dp->v);
}

static Prim sample_det_profile(const DetProfile *dp, real xi, real w_amb) {
    Prim p;
    if (xi <= dp->xi_end) { p.w = dp->w0; p.v = 0.0; return p; }
    if (xi > dp->vw) { p.w = w_amb; p.v = 0.0; return p; }
    int lo = 0, hi = dp->n - 1;
    while (hi - lo > 1) {
        int mid = (lo + hi) >> 1;
        if (dp->xi[mid] <= xi) lo = mid; else hi = mid;
    }
    real t = (xi - dp->xi[lo]) / (dp->xi[hi] - dp->xi[lo] + 1e-30);
    p.w = dp->w[lo] * (1.0 - t) + dp->w[hi] * t;
    p.v = dp->v[lo] * (1.0 - t) + dp->v[hi] * t;
    return p;
}

static int g_ng = 3;

static void compute_rhs(const Cons *U, Cons *rhs, int N, real x0, real dx,
                        int d, int bc_L, int bc_R, int smode, int rmode,
                        real w_amb_R, real t_wall, real vw_wall, real alpha_wall) {
    int ng = g_ng;
    int Nt = N + 2*ng;
    static Cons *FL = NULL;
    static int FL_cap = 0;
    if (FL_cap < N + 1) {
        FL = realloc(FL, (N + 1) * sizeof(Cons));
        FL_cap = N + 1;
    }
    static real *pw = NULL, *pv = NULL, *plw = NULL, *pu = NULL;
    static int p_cap = 0;
    if (p_cap < Nt) {
        pw = realloc(pw, Nt * sizeof(real));
        pv = realloc(pv, Nt * sizeof(real));
        plw = realloc(plw, Nt * sizeof(real));
        pu = realloc(pu, Nt * sizeof(real));
        p_cap = Nt;
    }
    /* Causality skip: for outward spherical runs (d==3), nothing moves beyond r = t + margin */
    int N_act = N;
    if (d == 3 && x0 == 0.0 && alpha_wall >= 0.0) {
        int lim = (int)ceil((t_wall + 0.05) / dx) + 4;
        if (lim < N_act) N_act = lim;
    }
    for (int i = 0; i < N_act; i++) {
        Prim p = cons_to_prim(U[i].E, U[i].M);
        pw[i + ng] = p.w;
        pv[i + ng] = p.v;
        if (rmode != 4) {
            plw[i + ng] = log(p.w);
            real vv = p.v;
            if (vv > 1.0 - 1e-13) vv = 1.0 - 1e-13;
            if (vv < -1.0 + 1e-13) vv = -1.0 + 1e-13;
            pu[i + ng] = vv / sqrt(1.0 - vv*vv);
        }
    }
    for (int i = N_act; i < N && i < N_act + 8; i++) {
        pw[i + ng] = w_amb_R; pv[i + ng] = 0.0;
        if (rmode != 4) { plw[i + ng] = log(w_amb_R); pu[i + ng] = 0.0; }
    }
    for (int g = 1; g <= ng; g++) {
        if (bc_L == 1) {
            pw[ng - g] = pw[ng + g - 1]; pv[ng - g] = -pv[ng + g - 1];
            plw[ng - g] = plw[ng + g - 1]; pu[ng - g] = -pu[ng + g - 1];
        } else {
            pw[ng - g] = pw[ng]; pv[ng - g] = pv[ng];
            plw[ng - g] = plw[ng]; pu[ng - g] = pu[ng];
        }
        if (bc_R == 1) {
            pw[ng + N + g - 1] = pw[ng + N - g]; pv[ng + N + g - 1] = -pv[ng + N - g];
            plw[ng + N + g - 1] = plw[ng + N - g]; pu[ng + N + g - 1] = -pu[ng + N - g];
        } else if (bc_R == 2) {
            pw[ng + N + g - 1] = w_amb_R; pv[ng + N + g - 1] = 0.0;
            plw[ng + N + g - 1] = log(w_amb_R); pu[ng + N + g - 1] = 0.0;
        } else {
            pw[ng + N + g - 1] = pw[ng + N - 1]; pv[ng + N + g - 1] = pv[ng + N - 1];
            plw[ng + N + g - 1] = plw[ng + N - 1]; pu[ng + N + g - 1] = pu[ng + N - 1];
        }
    }

    for (int f = 0; f <= N_act; f++) {
        int iL = ng + f - 1;
        int iR = ng + f;
        real wL, vL, wR, vR;
        if (rmode == 4) {
            real wm = pw[iL-1], w0 = pw[iL], wp = pw[iR], wpp = pw[iR+1];
            real vm = pv[iL-1], v0 = pv[iL], vp = pv[iR], vpp = pv[iR+1];
            if (wm == w0 && w0 == wp && wp == wpp && vm == 0.0 && v0 == 0.0 && vp == 0.0 && vpp == 0.0) {
                FL[f].E = 0.0; FL[f].M = g_q * w0; continue;
            }
            wL = w0 + 0.5 * slope_lim(w0 - wm, wp - w0, 2);
            wR = wp - 0.5 * slope_lim(wp - w0, wpp - wp, 2);
            vL = v0 + 0.5 * slope_lim(v0 - vm, vp - v0, 2);
            vR = vp - 0.5 * slope_lim(vp - v0, vpp - vp, 2);
            if (wL < 1e-30) wL = 1e-30;
            if (wR < 1e-30) wR = 1e-30;
            if (vL > 1.0 - 1e-12) vL = 1.0 - 1e-12;
            if (vL < -1.0 + 1e-12) vL = -1.0 + 1e-12;
            if (vR > 1.0 - 1e-12) vR = 1.0 - 1e-12;
            if (vR < -1.0 + 1e-12) vR = -1.0 + 1e-12;
        } else if (rmode != 3) {
            if (pw[iL-1] == pw[iL] && pw[iL] == pw[iR] && pw[iR] == pw[iR+1] &&
                pv[iL-1] == 0.0 && pv[iL] == 0.0 && pv[iR] == 0.0 && pv[iR+1] == 0.0) {
                FL[f].E = 0.0; FL[f].M = g_q * pw[iL];
                continue;
            }
            real lw0 = plw[iL], lwp = plw[iR];
            wL = exp(lw0 + 0.5 * slope_lim(lw0 - plw[iL-1], lwp - lw0, rmode));
            wR = exp(lwp - 0.5 * slope_lim(lwp - lw0, plw[iR+1] - lwp, rmode));
            real u0 = pu[iL], up = pu[iR];
            real uL = u0 + 0.5 * slope_lim(u0 - pu[iL-1], up - u0, rmode);
            real uR = up - 0.5 * slope_lim(up - u0, pu[iR+1] - up, rmode);
            vL = uL / sqrt(1.0 + uL*uL);
            vR = uR / sqrt(1.0 + uR*uR);
        } else {
            wL = exp(weno5_left(plw[iL-2], plw[iL-1], plw[iL], plw[iR], plw[iR+1]));
            real uL = weno5_left(pu[iL-2], pu[iL-1], pu[iL], pu[iR], pu[iR+1]);
            vL = uL / sqrt(1.0 + uL*uL);
            wR = exp(weno5_left(plw[iR+2], plw[iR+1], plw[iR], plw[iL], plw[iL-1]));
            real uR = weno5_left(pu[iR+2], pu[iR+1], pu[iR], pu[iL], pu[iL-1]);
            vR = uR / sqrt(1.0 + uR*uR);
        }
        Cons UL = prim_to_cons(wL, vL);
        Cons UR = prim_to_cons(wR, vR);
        FL[f] = riemann_flux(UL, UR, smode);
    }

    real inv_dx = 1.0 / dx;
    for (int i = 0; i < N_act; i++) {
        if (d == 1) {
            rhs[i].E = -(FL[i+1].E - FL[i].E) * inv_dx;
            rhs[i].M = -(FL[i+1].M - FL[i].M) * inv_dx;
        } else {
            real rL = x0 + i * dx;
            real rR = rL + dx;
            real AL = rL * rL, AR = rR * rR;
            real invV = 3.0 / (rR*rR*rR - rL*rL*rL);
            real p_i = g_q * pw[i + ng];
            rhs[i].E = -(AR * FL[i+1].E - AL * FL[i].E) * invV;
            rhs[i].M = -(AR * FL[i+1].M - AL * FL[i].M) * invV + (AR - AL) * invV * p_i;
        }
        if (alpha_wall > 0.0) {
            real rL = x0 + i * dx;
            real rc = rL + 0.5 * dx;
            real r_wall = vw_wall * t_wall;
            real sig = 1.5 * dx;
            if (fabs(rc - r_wall) < 5.0 * sig) {
                real ev = alpha_wall * g_1mq * w_amb_R;
                real del = (1.0 / (sqrt(2.0 * M_PI) * sig)) * exp(-0.5 * (rc - r_wall)*(rc - r_wall)/(sig*sig));
                rhs[i].E += ev * vw_wall * del;
                rhs[i].M += ev * del;
            }
        }
    }
    for (int i = N_act; i < N; i++) { rhs[i].E = 0.0; rhs[i].M = 0.0; }
}

typedef struct {
    real Trr_peak, r_peak, v_peak, g_peak, w_peak;
    real Sigma_rr, I_rr, r_centroid;
    real E_tot, K_tot, S_tot, M_tot;
    real r_shock, fwhm;
} Obs;

static Obs measure(const Cons *U, int N, real x0, real dx, int d, real r_lo, real r_hi, real w_amb, int is_outward) {
    Obs o;
    memset(&o, 0, sizeof(o));
    real ep = g_1mq * w_amb;
    real sum_rTrr = 0.0;
    int i_peak = -1;
    /* First pass: totals + locate shock front (outermost point with |v|>0.02 or w>1.05*w_amb) */
    real global_Tmax = 0.0;
    for (int i = 0; i < N; i++) {
        real rL = x0 + i * dx;
        real rR = rL + dx;
        real rc = 0.5 * (rL + rR);
        if (rc < r_lo || rc > r_hi) continue;
        real dV = (d == 1) ? dx : (rR*rR*rR - rL*rL*rL) / 3.0;
        Prim p = cons_to_prim(U[i].E, U[i].M);
        real g2 = 1.0 / (1.0 - p.v*p.v);
        real gam = sqrt(g2);
        real Trr = p.w * g2 * p.v * p.v;
        o.E_tot += (U[i].E - ep) * dV;
        o.K_tot += Trr * dV;
        o.S_tot += (entropy_density(p.w) * gam - entropy_density(w_amb)) * dV;
        o.M_tot += U[i].M * dV;
        if (Trr > global_Tmax) global_Tmax = Trr;
    }
    o.r_shock = r_lo;
    for (int i = N - 1; i >= 0; i--) {
        real rc = x0 + (i + 0.5) * dx;
        if (rc < r_lo || rc > r_hi) continue;
        Prim p = cons_to_prim(U[i].E, U[i].M);
        if (fabs(p.v) > 0.02 || p.w > 1.05 * w_amb) {
            o.r_shock = rc;
            break;
        }
    }
    real shell_cut = is_outward ? (r_lo + 0.4 * (o.r_shock - r_lo)) : r_lo;
    if (shell_cut < r_lo) shell_cut = r_lo;
    /* Second pass: outward shell peak, Sigma_rr, I_rr, centroid */
    for (int i = 0; i < N; i++) {
        real rc = x0 + (i + 0.5) * dx;
        if (rc < shell_cut || rc > r_hi) continue;
        Prim p = cons_to_prim(U[i].E, U[i].M);
        real g2 = 1.0 / (1.0 - p.v*p.v);
        real gam = sqrt(g2);
        real Trr = p.w * g2 * p.v * p.v;
        o.Sigma_rr += Trr * dx;
        o.I_rr += Trr * ((d == 1) ? dx : rc*rc*dx);
        sum_rTrr += rc * Trr * dx;
        if (Trr > o.Trr_peak) {
            o.Trr_peak = Trr;
            o.r_peak = rc;
            o.v_peak = p.v;
            o.g_peak = gam;
            o.w_peak = p.w;
            i_peak = i;
        }
    }
    /* Recompute r_shock sharply from outward shell peak (5% threshold from outside) */
    if (o.Trr_peak > 1e-20) {
        for (int i = N - 1; i >= 0; i--) {
            real rc = x0 + (i + 0.5) * dx;
            if (rc < shell_cut || rc > r_hi) continue;
            Prim p = cons_to_prim(U[i].E, U[i].M);
            real Trr = p.w * p.v * p.v / (1.0 - p.v * p.v);
            if (Trr > 0.05 * o.Trr_peak) {
                o.r_shock = rc;
                break;
            }
        }
    }
    if (i_peak >= 0) {
        int iL = i_peak, iR = i_peak;
        real half = 0.5 * o.Trr_peak;
        while (iL > 0) {
            real rc = x0 + (iL + 0.5) * dx;
            if (rc < shell_cut) break;
            Prim p = cons_to_prim(U[iL].E, U[iL].M);
            if (p.w * p.v * p.v / (1.0 - p.v * p.v) < half) break;
            iL--;
        }
        while (iR < N - 1) {
            real rc = x0 + (iR + 0.5) * dx;
            if (rc > r_hi) break;
            Prim p = cons_to_prim(U[iR].E, U[iR].M);
            if (p.w * p.v * p.v / (1.0 - p.v * p.v) < half) break;
            iR++;
        }
        o.fwhm = (iR - iL) * dx;
    }
    o.r_centroid = (o.Sigma_rr > 1e-30) ? (sum_rTrr / o.Sigma_rr) : o.r_peak;
    return o;
}

static Obs measure_outgoing_swp(const Cons *U, int N, real x0, real dx, real t) {
    Obs o;
    memset(&o, 0, sizeof(o));
    /* Separate outgoing post-collision shell (v > 0) from ingoing shell (v < 0)
       and its r = 0 reflection (r ~ t - 2) using the smooth midpoint cut r >= max(0.4, t - 1). */
    real r_sep = fmax(0.4, t - 1.0);
    real sum_rTrr = 0.0;
    int i_peak = -1;
    for (int i = 0; i < N; i++) {
        real rc = x0 + (i + 0.5) * dx;
        if (rc < r_sep) continue;
        Prim p = cons_to_prim(U[i].E, U[i].M);
        if (p.v <= 0.0) continue;
        real g2 = 1.0 / (1.0 - p.v*p.v);
        real gam = sqrt(g2);
        real Trr = p.w * g2 * p.v * p.v;
        o.Sigma_rr += Trr * dx;
        o.I_rr += Trr * rc * rc * dx;
        sum_rTrr += rc * Trr * dx;
        if (Trr > o.Trr_peak) {
            o.Trr_peak = Trr; o.r_peak = rc; o.v_peak = p.v; o.g_peak = gam; o.w_peak = p.w;
            i_peak = i;
        }
    }
    o.r_centroid = (o.Sigma_rr > 1e-30) ? (sum_rTrr / o.Sigma_rr) : o.r_peak;
    o.r_shock = r_sep;
    if (i_peak >= 0) {
        int iL = i_peak, iR = i_peak;
        real half = 0.5 * o.Trr_peak;
        while (iL > 0) {
            real rc = x0 + (iL + 0.5) * dx;
            if (rc < r_sep) break;
            Prim p = cons_to_prim(U[iL].E, U[iL].M);
            if (p.v <= 0.0 || p.w * p.v * p.v / (1.0 - p.v*p.v) < half) break;
            iL--;
        }
        while (iR < N - 1) {
            Prim p = cons_to_prim(U[iR].E, U[iR].M);
            if (p.v <= 0.0 || p.w * p.v * p.v / (1.0 - p.v*p.v) < half) break;
            iR++;
        }
        o.fwhm = (iR - iL) * dx;
    }
    return o;
}

static void step_ssp_rk3(Cons *U, Cons *U1, Cons *U2, Cons *rhs, int N,
                         real x0, real dx, real dt, real t,
                         int d, int bc_L, int bc_R, int smode, int rmode,
                         real w_amb_R, real vw_wall, real alpha_wall) {
    compute_rhs(U, rhs, N, x0, dx, d, bc_L, bc_R, smode, rmode, w_amb_R, t, vw_wall, alpha_wall);
    for (int i = 0; i < N; i++) {
        U1[i].E = U[i].E + dt * rhs[i].E;
        U1[i].M = U[i].M + dt * rhs[i].M;
    }
    compute_rhs(U1, rhs, N, x0, dx, d, bc_L, bc_R, smode, rmode, w_amb_R, t + dt, vw_wall, alpha_wall);
    for (int i = 0; i < N; i++) {
        U2[i].E = 0.75 * U[i].E + 0.25 * (U1[i].E + dt * rhs[i].E);
        U2[i].M = 0.75 * U[i].M + 0.25 * (U1[i].M + dt * rhs[i].M);
    }
    compute_rhs(U2, rhs, N, x0, dx, d, bc_L, bc_R, smode, rmode, w_amb_R, t + 0.5*dt, vw_wall, alpha_wall);
    for (int i = 0; i < N; i++) {
        U[i].E = (1.0/3.0) * U[i].E + (2.0/3.0) * (U2[i].E + dt * rhs[i].E);
        U[i].M = (1.0/3.0) * U[i].M + (2.0/3.0) * (U2[i].M + dt * rhs[i].M);
    }
}

static void dump_profile(const char *path, const Cons *U, int N, real x0, real dx, real t, int stride) {
    FILE *fp = fopen(path, "w");
    if (!fp) return;
    fprintf(fp, "# t=%.10g N=%d dx=%.10g cs2=%.10g\n# x w v gamma Trr E M s\n", t, N, dx, g_cs2);
    for (int i = 0; i < N; i += stride) {
        real x = x0 + (i + 0.5) * dx;
        Prim p = cons_to_prim(U[i].E, U[i].M);
        real g2 = 1.0 / (1.0 - p.v*p.v);
        real gam = sqrt(g2);
        real Trr = p.w * g2 * p.v * p.v;
        fprintf(fp, "%.10g %.10g %.10g %.10g %.10g %.10g %.10g %.10g\n",
                x, p.w, p.v, gam, Trr, U[i].E, U[i].M, entropy_density(p.w));
    }
    fclose(fp);
}

int main(int argc, char **argv) {
    if (argc < 11) {
        fprintf(stderr, "Usage: %s mode alpha gamma_w cs2 dx t_end cfl solver recon out_prefix [extra]\n", argv[0]);
        return 1;
    }
    const char *mode  = argv[1];
    real alpha        = atof(argv[2]);
    real gamma_w      = atof(argv[3]);
    real cs2          = atof(argv[4]);
    real dx           = atof(argv[5]);
    real t_end        = atof(argv[6]);
    real cfl          = atof(argv[7]);
    const char *solv  = argv[8];
    const char *rec   = argv[9];
    const char *pref  = argv[10];
    real extra        = (argc > 11) ? atof(argv[11]) : 1.0;

    set_eos(cs2);
    int smode = (strcmp(solv, "kt") == 0) ? 1 : 0;
    int rmode = 2;
    if (strcmp(rec, "minmod") == 0) rmode = 0;
    else if (strcmp(rec, "vanleer") == 0) rmode = 1;
    else if (strcmp(rec, "mc") == 0) rmode = 2;
    else if (strcmp(rec, "weno5") == 0) rmode = 3;
    else if (strcmp(rec, "mc_fast") == 0) rmode = 4;

    int d = 1, bc_L = 0, bc_R = 0;
    real x0 = 0.0, L = 1.0, t0 = 0.0, w_amb = 1.0;
    real r_lo = 0.0, r_hi = 1.0;
    real vw_wall = 0.0, alpha_wall = 0.0;
    int sym_col = 0;
    DetProfile dp1 = {0}, dp2 = {0};

    if (strcmp(mode, "sod") == 0) {
        d = 1; bc_L = 0; bc_R = 0; x0 = 0.0; L = 1.0; t0 = 0.0; r_lo = 0.0; r_hi = 1.0;
    } else if (strcmp(mode, "single_sph_det") == 0) {
        d = 3; bc_L = 1; bc_R = 2; x0 = 0.0; t0 = 1.0;
        L = t_end + 0.3;
        r_lo = 0.0; r_hi = L;
        dp1 = build_det_profile(alpha, gamma_w, cs2, 3);
        vw_wall = dp1.vw;
        alpha_wall = alpha;
    } else if (strcmp(mode, "sph_ambient") == 0) {
        d = 3; bc_L = 1; bc_R = 2; x0 = 0.0; t0 = 1.0;
        L = t_end + 0.25;
        r_lo = 0.0; r_hi = L;
        dp1 = build_det_profile(alpha, gamma_w, cs2, 3);
    } else if (strcmp(mode, "sph_wake") == 0) {
        d = 3; bc_L = 1; bc_R = 2; x0 = 0.0; t0 = 1.0;
        L = t_end + 0.25;
        r_lo = 0.0; r_hi = L;
        dp1 = build_det_profile(alpha, gamma_w, cs2, 3);
        w_amb = dp1.w0;
    } else if (strcmp(mode, "planar_col") == 0) {
        d = 1; bc_L = 0; bc_R = 0; t0 = 1.0;
        real span = fmax(1.2, (t_end - t0) + 1.2);
        x0 = -span; L = 2.0 * span;
        r_lo = 0.0; r_hi = span;
        sym_col = 1;
        dp1 = build_det_profile(alpha, gamma_w, cs2, 1);
        dp2 = build_det_profile(alpha, gamma_w, cs2, 1);
        w_amb = dp1.w0;
    } else if (strcmp(mode, "planar_thin_col") == 0 || strcmp(mode, "planar_thin_asym") == 0) {
        d = 1; bc_L = 0; bc_R = 0; t0 = 1.0;
        real ratio = (strcmp(mode, "planar_thin_asym") == 0 && extra > 0.0) ? extra : 1.0;
        real span = fmax(1.5, (t_end - t0) + 1.15 * ratio + 0.2);
        x0 = -span; L = 2.0 * span;
        r_lo = 0.0; r_hi = span;
        sym_col = 1;
        dp1 = build_det_profile(alpha, gamma_w, cs2, 3);
        dp2 = build_det_profile(alpha, gamma_w, cs2, 3);
        w_amb = dp1.w0;
    } else if (strcmp(mode, "sph_wake_pulse") == 0) {
        d = 3; bc_L = 1; bc_R = 2; x0 = 0.0; t0 = 1.0;
        L = t_end + 0.5;
        r_lo = 0.0; r_hi = L;
        dp1 = build_det_profile(alpha, gamma_w, cs2, 3);
        w_amb = dp1.w0;
        alpha_wall = -1.0; /* disable causal upper-bound skip for incoming shell */
    } else {
        fprintf(stderr, "Unknown mode: %s\n", mode);
        return 1;
    }

    int N = (int)llround(L / dx);
    if (N < 100) N = 100;
    dx = L / N;
    if (N > 2000000) {
        fprintf(stderr, "Grid too large: N=%d\n", N);
        return 2;
    }

    Cons *U  = calloc(N, sizeof(Cons));
    Cons *U1 = calloc(N, sizeof(Cons));
    Cons *U2 = calloc(N, sizeof(Cons));
    Cons *rhs = calloc(N, sizeof(Cons));

    if (strcmp(mode, "sod") == 0) {
        for (int i = 0; i < N; i++) {
            real x = x0 + (i + 0.5) * dx;
            real w = (x < 0.5) ? g_1pc * 10.0 / g_cs2 : g_1pc * 1.0 / g_cs2;
            U[i] = prim_to_cons(w, 0.0);
        }
    } else if (strcmp(mode, "single_sph_det") == 0 || strcmp(mode, "sph_ambient") == 0) {
        for (int i = 0; i < N; i++) {
            real r = x0 + (i + 0.5) * dx;
            Prim p = sample_det_profile(&dp1, r, 1.0);
            U[i] = prim_to_cons(p.w, p.v);
        }
    } else if (strcmp(mode, "sph_wake") == 0) {
        for (int i = 0; i < N; i++) {
            real r = x0 + (i + 0.5) * dx;
            Prim p = (r <= dp1.vw) ? sample_det_profile(&dp1, r, dp1.w0) : (Prim){dp1.w0, 0.0};
            U[i] = prim_to_cons(p.w, p.v);
        }
    } else if (strcmp(mode, "planar_col") == 0 || strcmp(mode, "planar_thin_col") == 0 || strcmp(mode, "planar_thin_asym") == 0) {
        real ratio = (strcmp(mode, "planar_thin_asym") == 0 && extra > 0.0) ? extra : 1.0;
        for (int i = 0; i < N; i++) {
            real x = x0 + (i + 0.5) * dx;
            if (x < 0.0) {
                real xi = x + dp1.vw;
                Prim p = (xi >= 0.0 && xi <= dp1.vw) ? sample_det_profile(&dp1, xi, dp1.w0) : (Prim){dp1.w0, 0.0};
                U[i] = prim_to_cons(p.w, p.v);
            } else {
                real xi = (ratio * dp2.vw - x) / ratio;
                Prim p = (xi >= 0.0 && xi <= dp2.vw) ? sample_det_profile(&dp2, xi, dp2.w0) : (Prim){dp2.w0, 0.0};
                U[i] = prim_to_cons(p.w, -p.v);
            }
        }
    } else if (strcmp(mode, "sph_wake_pulse") == 0) {
        for (int i = 0; i < N; i++) {
            real r = x0 + (i + 0.5) * dx;
            if (r < dp1.vw) {
                Prim p = sample_det_profile(&dp1, r, dp1.w0);
                U[i] = prim_to_cons(p.w, p.v);
            } else {
                real xi = 2.0 * dp1.vw - r;
                Prim p = (xi >= 0.0 && xi <= dp1.vw) ? sample_det_profile(&dp1, xi, dp1.w0) : (Prim){dp1.w0, 0.0};
                U[i] = prim_to_cons(p.w, -p.v);
            }
        }
    }

    char ts_path[512];
    snprintf(ts_path, sizeof(ts_path), "%s.ts.dat", pref);
    FILE *fts = fopen(ts_path, "w");
    fprintf(fts, "# mode=%s alpha=%.6g gamma_w=%.6g cs2=%.6g dx=%.6g cfl=%.4g solver=%s recon=%s N=%d extra=%.4g\n",
            mode, alpha, gamma_w, cs2, dx, cfl, solv, rec, N, extra);
    if (dp1.n > 0) {
        fprintf(fts, "# vw=%.10f vJ=%.10f vf=%.10f gf=%.6f wm=%.6f w0=%.6f sigma=%.6f\n",
                dp1.vw, dp1.vJ, dp1.vf, dp1.gf, dp1.wm, dp1.w0, dp1.sigma_rel);
    }
    fprintf(fts, "# t Trr_peak r_peak v_peak g_peak w_peak Sigma_rr I_rr r_cent r_shock fwhm E_tot K_tot S_tot\n");

    real t = t0;
    real dt = cfl * dx;
    int step = 0;
    int out_every = (int)fmax(1.0, floor((t_end - t0) / (250.0 * dt)));
    real next_snap_t = t0;
    real snap_dt = (t_end - t0) / 5.0;
    int snap_idx = 0;
    int stride = (N > 2000) ? (N / 1500) : 1;

    int is_outward = (d == 3);
    Obs o0 = measure(U, N, x0, dx, d, r_lo, r_hi, w_amb, is_outward);
    Obs ofull0 = sym_col ? measure(U, N, x0, dx, d, x0, x0 + L, w_amb, 0) : o0;
    fprintf(fts, "%.10g %.10g %.10g %.10g %.10g %.10g %.10g %.10g %.10g %.10g %.10g %.10g %.10g %.10g\n",
            t, o0.Trr_peak, o0.r_peak, o0.v_peak, o0.g_peak, o0.w_peak,
            o0.Sigma_rr, o0.I_rr, o0.r_centroid, o0.r_shock, o0.fwhm,
            ofull0.E_tot, o0.K_tot, ofull0.S_tot);
    fflush(fts);

    char ppath[512];
    snprintf(ppath, sizeof(ppath), "%s.prof_%d.dat", pref, snap_idx++);
    dump_profile(ppath, U, N, x0, dx, t, stride);
    next_snap_t += snap_dt;

    int dump_swp_out = (strcmp(mode, "sph_wake_pulse") == 0);
    FILE *fswp = NULL;
    int out_every_early = (int)fmax(1.0, floor(0.002 / dt));
    if (dump_swp_out) {
        char sp[512];
        snprintf(sp, sizeof(sp), "%s.out.dat", pref);
        fswp = fopen(sp, "w");
        fprintf(fswp, "# mode=%s alpha=%.6g gamma_w=%.6g cs2=%.6g dx=%.6g outgoing_only=v>0,r>=max(0.4,t-1)\n",
                mode, alpha, gamma_w, cs2, dx);
        fprintf(fswp, "# t Trr_peak r_peak v_peak g_peak w_peak Sigma_rr I_rr r_cent r_sep fwhm\n");
        Obs oo0 = measure_outgoing_swp(U, N, x0, dx, t);
        fprintf(fswp, "%.10g %.10g %.10g %.10g %.10g %.10g %.10g %.10g %.10g %.10g %.10g\n",
                t, oo0.Trr_peak, oo0.r_peak, oo0.v_peak, oo0.g_peak, oo0.w_peak,
                oo0.Sigma_rr, oo0.I_rr, oo0.r_centroid, oo0.r_shock, oo0.fwhm);
    }

    int dump_asym = (strcmp(mode, "planar_thin_asym") == 0);
    FILE *fasym = NULL;
    if (dump_asym) {
        char ap[512];
        snprintf(ap, sizeof(ap), "%s.left.dat", pref);
        fasym = fopen(ap, "w");
        fprintf(fasym, "# t Trr_peak r_peak v_peak g_peak Sigma_rr r_shock fwhm\n");
    }

    while (t < t_end - 1e-12) {
        real dts = dt;
        if (t + dts > t_end) dts = t_end - t;
        step_ssp_rk3(U, U1, U2, rhs, N, x0, dx, dts, t, d, bc_L, bc_R, smode, rmode, w_amb, vw_wall, alpha_wall);
        t += dts;
        step++;
        int do_swp_early = (fswp && t <= 1.15 && (step % out_every_early == 0));
        if (do_swp_early && !(step % out_every == 0 || t >= t_end - 1e-12)) {
            Obs oo = measure_outgoing_swp(U, N, x0, dx, t);
            fprintf(fswp, "%.10g %.10g %.10g %.10g %.10g %.10g %.10g %.10g %.10g %.10g %.10g\n",
                    t, oo.Trr_peak, oo.r_peak, oo.v_peak, oo.g_peak, oo.w_peak,
                    oo.Sigma_rr, oo.I_rr, oo.r_centroid, oo.r_shock, oo.fwhm);
        }
        if (step % out_every == 0 || t >= t_end - 1e-12) {
            Obs o = measure(U, N, x0, dx, d, r_lo, r_hi, w_amb, is_outward);
            Obs ofull = sym_col ? measure(U, N, x0, dx, d, x0, x0 + L, w_amb, 0) : o;
            fprintf(fts, "%.10g %.10g %.10g %.10g %.10g %.10g %.10g %.10g %.10g %.10g %.10g %.10g %.10g %.10g\n",
                    t, o.Trr_peak, o.r_peak, o.v_peak, o.g_peak, o.w_peak,
                    o.Sigma_rr, o.I_rr, o.r_centroid, o.r_shock, o.fwhm,
                    ofull.E_tot, o.K_tot, ofull.S_tot);
            fflush(fts);
            if (fasym) {
                Obs ol = measure(U, N, x0, dx, d, x0, 0.0, w_amb, 0);
                fprintf(fasym, "%.10g %.10g %.10g %.10g %.10g %.10g %.10g %.10g\n",
                        t, ol.Trr_peak, ol.r_peak, ol.v_peak, ol.g_peak, ol.Sigma_rr, ol.r_shock, ol.fwhm);
            }
            if (fswp) {
                Obs oo = measure_outgoing_swp(U, N, x0, dx, t);
                fprintf(fswp, "%.10g %.10g %.10g %.10g %.10g %.10g %.10g %.10g %.10g %.10g %.10g\n",
                        t, oo.Trr_peak, oo.r_peak, oo.v_peak, oo.g_peak, oo.w_peak,
                        oo.Sigma_rr, oo.I_rr, oo.r_centroid, oo.r_shock, oo.fwhm);
            }
        }
        if (t >= next_snap_t - 1e-12 && snap_idx <= 5) {
            snprintf(ppath, sizeof(ppath), "%s.prof_%d.dat", pref, snap_idx++);
            dump_profile(ppath, U, N, x0, dx, t, stride);
            next_snap_t += snap_dt;
        }
    }
    fclose(fts);
    if (fasym) fclose(fasym);
    if (fswp) fclose(fswp);

    if (strcmp(mode, "sod") == 0 || strcmp(mode, "single_sph_det") == 0 || strcmp(mode, "sph_ambient") == 0) {
        snprintf(ppath, sizeof(ppath), "%s.final.dat", pref);
        dump_profile(ppath, U, N, x0, dx, t, (N > 4000 ? N / 4000 : 1));
    }

    if (dp1.n > 0) free_det_profile(&dp1);
    if (dp2.n > 0) free_det_profile(&dp2);
    free(U); free(U1); free(U2); free(rhs);
    return 0;
}
