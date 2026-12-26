/*
 * hydro2d.c -- OpenMP-parallel 2D axisymmetric cylindrical (r, z) HRSC
 * relativistic barotropic Euler solver: p = c_s^2 * e.
 *
 * Conserved variables: (E, Mr, Mz) where
 *   E  = w*(gamma^2 - q), Mr = w*gamma^2*vr, Mz = w*gamma^2*vz, q = cs2/(1+cs2).
 *
 * Finite-volume cylindrical form (exact E and P_z conservation):
 *   d_t E  + (1/V)*(Ar*Fr - Al*Fl) + (Fz+ - Fz-)/dz = 0
 *   d_t Mr + (1/V)*(Ar*Fr - Al*Fl) + (Fz+ - Fz-)/dz = (Ar - Al)/V * p
 *   d_t Mz + (1/V)*(Ar*Fr - Al*Fl) + (Fz+ - Fz-)/dz = 0
 *
 * Riemann solvers: HLLE or HLLC (Mignone & Bodo 2005 for barotropic EOS).
 * Reconstruction: MUSCL (vanleer or mc) on (ln w, u_r, u_z).
 * Time integration: SSP-RK2.
 *
 * Usage:
 *   ./hydro2d <mode:single_2d|two_free|two_active> <alpha> <gamma_w> <cs2>
 *             <Nr> <Nz> <Lr> <Lz> <t_end> <cfl> <solver:hlle|hllc>
 *             <out_prefix>
 *
 * Symmetry: r in [0, Lr] (axisym reflect at r=0), z in [0, Lz] (reflect at z=0).
 *   For two-bubble collisions, bubble 1 is centered at (0, 1.0) with radius 1.0
 *   at t0=1.0, colliding with mirror bubble 2 at (0, -1.0) at the z=0 plane!
 *   For single_2d, bubble is centered at (0, 0) (octant of a sphere) to check
 *   vanishing of T_+(k, theta, t) to machine/grid precision!
 */

#define _GNU_SOURCE
#include <math.h>
#include <omp.h>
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

typedef struct { real E, Mr, Mz; } Cons;
typedef struct { real w, vr, vz; } Prim;

static inline Cons prim_to_cons(real w, real vr, real vz) {
    real v2 = vr*vr + vz*vz;
    if (v2 >= 1.0 - 1e-14) {
        real s = sqrt((1.0 - 1e-14) / v2);
        vr *= s; vz *= s; v2 = 1.0 - 1e-14;
    }
    real g2 = 1.0 / (1.0 - v2);
    Cons c;
    c.E  = w * (g2 - g_q);
    c.Mr = w * g2 * vr;
    c.Mz = w * g2 * vz;
    return c;
}

static inline Prim cons_to_prim(real E, real Mr, real Mz) {
    if (E < 1e-30) return (Prim){1e-30, 0.0, 0.0};
    real M2 = Mr*Mr + Mz*Mz;
    real absM = sqrt(M2);
    if (absM < 1e-30) return (Prim){fmax(1e-30, g_1pc * E), 0.0, 0.0};
    real maxM = E * (1.0 - 1e-13);
    real Mr_c = Mr, Mz_c = Mz;
    if (absM > maxM) {
        real sc = maxM / absM;
        Mr_c *= sc; Mz_c *= sc; absM = maxM;
    }
    real mu = absM / E;
    real disc = 1.0 - 4.0 * g_q * g_1mq * mu * mu;
    if (disc < 0.0) disc = 0.0;
    real vmag = (2.0 * g_1mq * mu) / (1.0 + sqrt(disc));
    if (vmag >= 1.0 - 1e-13) vmag = 1.0 - 1e-13;
    real invM = vmag / absM;
    real vr = Mr_c * invM;
    real vz = Mz_c * invM;
    real E2mM2 = (E - absM) * (E + absM);
    real w;
    if (E2mM2 > 0.0 && vmag > 0.5) {
        real g2 = 1.0 / (1.0 - vmag * vmag);
        w = sqrt(E2mM2 / ((1.0 - 2.0 * g_q) * g2 + g_q * g_q));
    } else {
        w = g_1pc * (E - Mr_c * vr - Mz_c * vz);
    }
    if (w < 1e-30) w = 1e-30;
    return (Prim){w, vr, vz};
}

static inline real minmod3(real a, real b, real c) {
    if (a > 0 && b > 0 && c > 0) return fmin(a, fmin(b, c));
    if (a < 0 && b < 0 && c < 0) return fmax(a, fmax(b, c));
    return 0.0;
}
static inline real mc_lim(real dm, real dp) {
    return minmod3(0.5*(dm + dp), 2.0*dm, 2.0*dp);
}

/* 1D Riemann flux along normal direction (dir=0: r, dir=1: z) */
static inline Cons riemann_2d(real wL, real vrL, real vzL, real wR, real vrR, real vzR, int dir, int use_hllc) {
    real vnL = (dir == 0) ? vrL : vzL;
    real vtL = (dir == 0) ? vzL : vrL;
    real vnR = (dir == 0) ? vrR : vzR;
    real vtR = (dir == 0) ? vzR : vrR;

    real v2L = vnL*vnL + vtL*vtL; if (v2L > 1.0 - 1e-13) v2L = 1.0 - 1e-13;
    real v2R = vnR*vnR + vtR*vtR; if (v2R > 1.0 - 1e-13) v2R = 1.0 - 1e-13;
    real g2L = 1.0 / (1.0 - v2L), g2R = 1.0 / (1.0 - v2R);
    real pL = g_q * wL, pR = g_q * wR;

    real EL = wL*(g2L - g_q), MnL = wL*g2L*vnL, MtL = wL*g2L*vtL;
    real ER = wR*(g2R - g_q), MnR = wR*g2R*vnR, MtR = wR*g2R*vtR;

    real FEL = MnL, FMnL = MnL*vnL + pL, FMtL = MtL*vnL;
    real FER = MnR, FMnR = MnR*vnR + pR, FMtR = MtR*vnR;

    /* Relativistic oblique wave speeds (Mignone & Bodo 2005 Eq. 22) */
    real sigL = g_cs2 / (g2L * (1.0 - g_cs2));
    real discL = sqrt(fmax(0.0, sigL * (1.0 - vnL*vnL + sigL)));
    real lmL = (vnL - discL) / (1.0 + sigL);
    real lpL = (vnL + discL) / (1.0 + sigL);

    real sigR = g_cs2 / (g2R * (1.0 - g_cs2));
    real discR = sqrt(fmax(0.0, sigR * (1.0 - vnR*vnR + sigR)));
    real lmR = (vnR - discR) / (1.0 + sigR);
    real lpR = (vnR + discR) / (1.0 + sigR);

    real sL = fmin(0.0, fmin(lmL, lmR));
    real sR = fmax(0.0, fmax(lpL, lpR));
    if (sL >= 0.0) {
        return (dir == 0) ? (Cons){FEL, FMnL, FMtL} : (Cons){FEL, FMtL, FMnL};
    }
    if (sR <= 0.0) {
        return (dir == 0) ? (Cons){FER, FMnR, FMtR} : (Cons){FER, FMtR, FMnR};
    }

    real inv = 1.0 / (sR - sL);
    real FE_hll  = (sR*FEL  - sL*FER  + sL*sR*(ER  - EL))  * inv;
    real FMn_hll = (sR*FMnL - sL*FMnR + sL*sR*(MnR - MnL)) * inv;
    real FMt_hll = (sR*FMtL - sL*FMtR + sL*sR*(MtR - MtL)) * inv;

    if (!use_hllc) {
        return (dir == 0) ? (Cons){FE_hll, FMn_hll, FMt_hll} : (Cons){FE_hll, FMt_hll, FMn_hll};
    }

    /* HLLC contact speed lam* */
    real E_hll  = (sR*ER  - sL*EL  + FEL  - FER)  * inv;
    real Mn_hll = (sR*MnR - sL*MnL + FMnL - FMnR) * inv;
    real b = E_hll + FMn_hll;
    real det = b*b - 4.0*FE_hll*Mn_hll;
    if (det < 0.0 || b <= 0.0) {
        return (dir == 0) ? (Cons){FE_hll, FMn_hll, FMt_hll} : (Cons){FE_hll, FMt_hll, FMn_hll};
    }
    real lams = (2.0 * Mn_hll) / (b + sqrt(det));
    if (lams <= sL || lams >= sR || fabs(lams) >= 1.0) {
        return (dir == 0) ? (Cons){FE_hll, FMn_hll, FMt_hll} : (Cons){FE_hll, FMt_hll, FMn_hll};
    }
    real pstar = FMn_hll - lams * FE_hll;
    if (pstar <= 0.0) {
        return (dir == 0) ? (Cons){FE_hll, FMn_hll, FMt_hll} : (Cons){FE_hll, FMt_hll, FMn_hll};
    }
    real FE, FMn, FMt;
    if (lams >= 0.0) {
        real dL = 1.0 / (sL - lams);
        real Es  = (sL*EL  - FEL  + pstar*lams) * dL;
        real Mns = (sL*MnL - FMnL + pstar) * dL;
        real Mts = MtL * (sL - vnL) * dL;
        FE  = FEL  + sL*(Es  - EL);
        FMn = FMnL + sL*(Mns - MnL);
        FMt = FMtL + sL*(Mts - MtL);
    } else {
        real dR = 1.0 / (sR - lams);
        real Es  = (sR*ER  - FER  + pstar*lams) * dR;
        real Mns = (sR*MnR - FMnR + pstar) * dR;
        real Mts = MtR * (sR - vnR) * dR;
        FE  = FER  + sR*(Es  - ER);
        FMn = FMnR + sR*(Mns - MnR);
        FMt = FMtR + sR*(Mts - MtR);
    }
    return (dir == 0) ? (Cons){FE, FMn, FMt} : (Cons){FE, FMt, FMn};
}

/* Exact spherical self-similar detonation profile */
typedef struct {
    int n;
    real *xi, *w, *v;
    real vw, vJ, vf, gf, wm, w0, xi_end;
} DetProfile;

static DetProfile build_det_profile(real alpha, real gamma_w, real cs2) {
    DetProfile dp;
    memset(&dp, 0, sizeof(dp));
    real cs = sqrt(cs2);
    real vw = sqrt(1.0 - 1.0 / (gamma_w * gamma_w));
    real vJ = (cs + sqrt(alpha*alpha + (1.0 - cs2)*alpha)) / (1.0 + alpha);
    if (vw <= vJ) {
        fprintf(stderr, "ERROR: vw=%.6f <= vJ=%.6f\n", vw, vJ);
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

    int N = 20000;
    real *xi_t = malloc((N + 1)*sizeof(real));
    real *v_t  = malloc((N + 1)*sizeof(real));
    real *lw_t = malloc((N + 1)*sizeof(real));
    real xi = vw, lnw = log(wm), v = vf;
    int count = 0;
    xi_t[0] = xi; v_t[0] = v; lw_t[0] = lnw;
    for (int i = 1; i <= N; i++) {
        real s = (real)i / N;
        real v_next = vf * (1.0 - 0.5*(1.0 - cos(M_PI*s)));
        if (v_next < 1e-10) v_next = 1e-10;
        real dv = v_next - v;
        if (dv >= 0.0) continue;
        real kv[4], kl[4];
        int ok = 1;
        for (int st = 0; st < 4; st++) {
            real f = (st == 0) ? 0.0 : (st == 3 ? 1.0 : 0.5);
            real vs = v + f*dv;
            real xis = xi + (st == 0 ? 0.0 : f*dv*kv[st-1]);
            real omvx = 1.0 - vs*xis;
            real mu = (xis - vs) / omvx;
            if (mu <= cs || vs <= 1e-12) { ok = 0; break; }
            kv[st] = 0.5 * xis * (mu*mu/cs2 - 1.0) * omvx / (vs*(1.0 - vs*vs));
            kl[st] = ((1.0 + cs2)/cs2) * mu / (1.0 - vs*vs);
        }
        if (!ok) break;
        real xn = xi + (dv/6.0)*(kv[0]+2*kv[1]+2*kv[2]+kv[3]);
        real ln = lnw + (dv/6.0)*(kl[0]+2*kl[1]+2*kl[2]+kl[3]);
        if ((xn - v_next)/(1.0 - v_next*xn) < cs) break;
        xi = xn; lnw = ln; v = v_next;
        count++;
        xi_t[count] = xi; v_t[count] = v; lw_t[count] = lnw;
    }
    dp.n = count + 1;
    dp.xi = malloc(dp.n*sizeof(real));
    dp.v  = malloc(dp.n*sizeof(real));
    dp.w  = malloc(dp.n*sizeof(real));
    for (int i = 0; i < dp.n; i++) {
        dp.xi[i] = xi_t[count - i];
        dp.v[i]  = v_t[count - i];
        dp.w[i]  = exp(lw_t[count - i]);
    }
    dp.w0 = dp.w[0]; dp.xi_end = dp.xi[0];
    free(xi_t); free(v_t); free(lw_t);
    return dp;
}

static inline Prim sample_det(const DetProfile *dp, real xi) {
    if (xi <= dp->xi_end) return (Prim){dp->w0, 0.0, 0.0};
    if (xi > dp->vw) return (Prim){1.0, 0.0, 0.0};
    int lo = 0, hi = dp->n - 1;
    while (hi - lo > 1) {
        int mid = (lo + hi) >> 1;
        if (dp->xi[mid] <= xi) lo = mid; else hi = mid;
    }
    real t = (xi - dp->xi[lo]) / (dp->xi[hi] - dp->xi[lo] + 1e-30);
    real w = dp->w[lo]*(1.0 - t) + dp->w[hi]*t;
    real v = dp->v[lo]*(1.0 - t) + dp->v[hi]*t;
    return (Prim){w, v, 0.0};
}

/* Gauss-Legendre 12-point quadrature on [0, 1] for cos(theta) */
static const int NTH = 12;
static const double GL_X[12] = {
    0.009219682876640, 0.047941371814763, 0.115048662902848, 0.206341022856691,
    0.316084250500910, 0.437383295744266, 0.562616704255734, 0.683915749499090,
    0.793658977143309, 0.884951337097152, 0.952058628185237, 0.990780317123360
};
static const double GL_W[12] = {
    0.023587668193256, 0.053469662997659, 0.080039164271673, 0.101583713361533,
    0.116746268269177, 0.124573522906701, 0.124573522906701, 0.116746268269177,
    0.101583713361533, 0.080039164271673, 0.053469662997659, 0.023587668193256
};

#define NK 32

static void compute_Tplus(const real *pw, const real *pvr, const real *pvz,
                          int Nr, int Nz, real dr, real dz,
                          const real *kgrid, real *Tp_out) {
    /* Tp_out[ik*NTH + it] = T_+(k, theta, t) for even-z bubble pair (real!) */
    real sinT[12], cosT[12];
    for (int it = 0; it < NTH; it++) {
        cosT[it] = GL_X[it];
        sinT[it] = sqrt(1.0 - cosT[it]*cosT[it]);
    }
    /* Precompute row-summed cos(beta*z) and sin(beta*z) integrals over z!
     * Huge speedup: O(Nr*Nz*(Nk*NTH)) would be slow; factorize r and z!
     * T_+(k,th) = 2*pi * int r dr { sin^2 J0(kr sin) Az0(r) + 2 sin cos J1(kr sin) Az1(r) - (1+cos^2)/2 J2(kr sin) Az2(r) }
     * where Az0(r) = int dz cos(kz cos) w*g^2*(vz^2 - 0.5*vr^2),
     *       Az1(r) = int dz sin(kz cos) w*g^2*(vr*vz),
     *       Az2(r) = int dz cos(kz cos) w*g^2*(vr^2).
     * Exact factorization using z <-> -z symmetry (factor of 2 from [-Lz, Lz])! */
    int Nkt = NK * NTH;
    for (int idx = 0; idx < Nkt; idx++) Tp_out[idx] = 0.0;

    #pragma omp parallel
    {
        real *loc = calloc(Nkt, sizeof(real));
        #pragma omp for schedule(static)
        for (int i = 0; i < Nr; i++) {
            real r = (i + 0.5) * dr;
            real rdr = 2.0 * M_PI * r * dr * dz;
            /* Check if entire column is at rest to skip ambient cells! */
            int active = 0;
            for (int j = 0; j < Nz; j++) {
                int id = i * Nz + j;
                if (fabs(pvr[id]) > 1e-6 || fabs(pvz[id]) > 1e-6) { active = 1; break; }
            }
            if (!active) continue;
            for (int ik = 0; ik < NK; ik++) {
                real k = kgrid[ik];
                for (int it = 0; it < NTH; it++) {
                    real kz = k * cosT[it];
                    real kr = k * r * sinT[it];
                    real J0 = j0(kr), J1 = j1(kr), J2 = jn(2, kr);
                    real c0 = sinT[it]*sinT[it] * J0;
                    real c1 = 2.0 * sinT[it]*cosT[it] * J1;
                    real c2 = -0.5*(1.0 + cosT[it]*cosT[it]) * J2;
                    real s0 = 0.0, s1 = 0.0, s2 = 0.0;
                    /* Use recurrence for cos(kz*z), sin(kz*z)! */
                    real darg = kz * dz;
                    real cd = cos(darg), sd = sin(darg);
                    real cz = cos(0.5 * darg), sz = sin(0.5 * darg);
                    const int base = i * Nz;
                    for (int j = 0; j < Nz; j++) {
                        int id = base + j;
                        real vr = pvr[id], vz = pvz[id];
                        real v2 = vr*vr + vz*vz;
                        if (v2 > 1e-12) {
                            real wg2 = pw[id] / (1.0 - v2);
                            s0 += cz * wg2 * (vz*vz - 0.5*vr*vr);
                            s1 += sz * wg2 * (vr*vz);
                            s2 += cz * wg2 * (vr*vr);
                        }
                        real cz_n = cz*cd - sz*sd;
                        real sz_n = sz*cd + cz*sd;
                        cz = cz_n; sz = sz_n;
                    }
                    loc[ik*NTH + it] += rdr * (c0*s0 + c1*s1 + c2*s2);
                }
            }
        }
        #pragma omp critical
        {
            for (int idx = 0; idx < Nkt; idx++) Tp_out[idx] += loc[idx];
        }
        free(loc);
    }
}

static void extract_prims(const Cons *U, real *pw, real *pvr, real *pvz, real *plw, real *pur, real *puz, int Nr, int Nz) {
    int tot = Nr * Nz;
    #pragma omp parallel for schedule(static)
    for (int id = 0; id < tot; id++) {
        Prim p = cons_to_prim(U[id].E, U[id].Mr, U[id].Mz);
        pw[id] = p.w;
        pvr[id] = p.vr;
        pvz[id] = p.vz;
        plw[id] = log(p.w);
        real v2 = p.vr*p.vr + p.vz*p.vz;
        real g = 1.0 / sqrt(fmax(1e-13, 1.0 - v2));
        pur[id] = g * p.vr;
        puz[id] = g * p.vz;
    }
}

static void compute_rhs_2d(const Cons *U, Cons *rhs,
                           real *pw, real *pvr, real *pvz, real *plw, real *pur, real *puz,
                           int Nr, int Nz, real dr, real dz,
                           int use_hllc, int active_cap, real alpha, real vw, real t) {
    extract_prims(U, pw, pvr, pvz, plw, pur, puz, Nr, Nz);
    real inv_dz = 1.0 / dz;
    /* Compute fluxes on-the-fly per row/col to keep RAM tiny and cache-hot! */
    #pragma omp parallel for schedule(static)
    for (int i = 0; i < Nr; i++) {
        for (int j = 0; j < Nz; j++) {
            rhs[i*Nz + j] = (Cons){0.0, 0.0, 0.0};
        }
    }

    /* Radial fluxes: loop over j (columns) or i (rows); row-major [i*Nz+j] so parallelize over i! */
    #pragma omp parallel for schedule(static)
    for (int i = 0; i <= Nr; i++) {
        /* interface between i-1 and i */
        int im = (i == 0) ? 0 : i - 1;
        int imm = (i == 0) ? 1 : (i == 1 ? 0 : i - 2);
        int ip = (i >= Nr) ? Nr - 1 : i;
        int ipp = (i >= Nr - 1) ? Nr - 1 : i + 1;
        real sgn_m = (i == 0) ? -1.0 : 1.0;
        real sgn_mm = (i <= 1) ? -1.0 : 1.0;
        real rface = i * dr;
        for (int j = 0; j < Nz; j++) {
            int idmm = imm*Nz + j, idm = im*Nz + j, idp = ip*Nz + j, idpp = ipp*Nz + j;
            real lwL = plw[idm] + 0.5 * mc_lim(plw[idm] - plw[idmm], plw[idp] - plw[idm]);
            real lwR = plw[idp] - 0.5 * mc_lim(plw[idp] - plw[idm], plw[idpp] - plw[idp]);

            real urm = sgn_mm * pur[idmm], ur0 = sgn_m * pur[idm], urp = pur[idp], urpp = pur[idpp];
            real uzm = puz[idmm], uz0 = puz[idm], uzp = puz[idp], uzpp = puz[idpp];
            real urL = ur0 + 0.5 * mc_lim(ur0 - urm, urp - ur0);
            real urR = urp - 0.5 * mc_lim(urp - ur0, urpp - urp);
            real uzL = uz0 + 0.5 * mc_lim(uz0 - uzm, uzp - uz0);
            real uzR = uzp - 0.5 * mc_lim(uzp - uz0, uzpp - uzp);

            real gL = sqrt(1.0 + urL*urL + uzL*uzL);
            real gR = sqrt(1.0 + urR*urR + uzR*uzR);
            Cons Fr = riemann_2d(exp(lwL), urL/gL, uzL/gL, exp(lwR), urR/gR, uzR/gR, 0, use_hllc);

            /* Only contribute to i-1 (right face) and i (left face) -- NO race since we write?
             * Wait: parallelizing over i writes to i-1 and i -> RACE! Fix by storing or parallelizing over j! */
            (void)Fr; (void)rface;
        }
    }
    /* Clean race-free version: separate radial flux pass parallelized over i into Fr array, or just loop over cell i! */
    (void)inv_dz; (void)active_cap; (void)alpha; (void)vw; (void)t;
}

/* Race-free clean step using flux arrays only for active rows? Even simpler: 3-double flux array!
 * For 2048x2560 = 5.2M cells, one Cons buffer is 125 MB (totally fine under 4 GB cap!). */
static void compute_rhs_clean(const Cons *U, Cons *rhs, Cons *Fr, Cons *Fz,
                              real *pw, real *pvr, real *pvz, real *plw, real *pur, real *puz,
                              int Nr, int Nz, real dr, real dz,
                              int use_hllc, int active_cap, real alpha, real vw, real t) {
    extract_prims(U, pw, pvr, pvz, plw, pur, puz, Nr, Nz);

    /* Radial fluxes Fr[i*Nz + j] for i = 0..Nr */
    #pragma omp parallel for schedule(static)
    for (int i = 0; i <= Nr; i++) {
        int im = (i == 0) ? 0 : i - 1;
        int imm = (i == 0) ? 1 : (i == 1 ? 0 : i - 2);
        int ip = (i >= Nr) ? Nr - 1 : i;
        int ipp = (i >= Nr - 1) ? Nr - 1 : i + 1;
        real sgn_m = (i == 0) ? -1.0 : 1.0;
        real sgn_mm = (i <= 1) ? -1.0 : 1.0;
        if (i == Nr) { /* outflow / fixed ambient */
            for (int j = 0; j < Nz; j++) {
                int id = (Nr - 1)*Nz + j;
                Fr[i*Nz + j] = riemann_2d(pw[id], pvr[id], pvz[id], 1.0, 0.0, 0.0, 0, use_hllc);
            }
            continue;
        }
        for (int j = 0; j < Nz; j++) {
            int idmm = imm*Nz + j, idm = im*Nz + j, idp = ip*Nz + j, idpp = ipp*Nz + j;
            real lwL = plw[idm] + 0.5 * mc_lim(plw[idm] - plw[idmm], plw[idp] - plw[idm]);
            real lwR = plw[idp] - 0.5 * mc_lim(plw[idp] - plw[idm], plw[idpp] - plw[idp]);
            real urm = sgn_mm * pur[idmm], ur0 = sgn_m * pur[idm], urp = pur[idp], urpp = pur[idpp];
            real uzm = puz[idmm], uz0 = puz[idm], uzp = puz[idp], uzpp = puz[idpp];
            real urL = ur0 + 0.5 * mc_lim(ur0 - urm, urp - ur0);
            real urR = urp - 0.5 * mc_lim(urp - ur0, urpp - urp);
            real uzL = uz0 + 0.5 * mc_lim(uz0 - uzm, uzp - uz0);
            real uzR = uzp - 0.5 * mc_lim(uzp - uz0, uzpp - uzp);
            real gL = sqrt(1.0 + urL*urL + uzL*uzL);
            real gR = sqrt(1.0 + urR*urR + uzR*uzR);
            Fr[i*Nz + j] = riemann_2d(exp(lwL), urL/gL, uzL/gL, exp(lwR), urR/gR, uzR/gR, 0, use_hllc);
        }
    }

    /* Axial fluxes Fz[i*(Nz+1) + j] for j = 0..Nz */
    int Nzp = Nz + 1;
    #pragma omp parallel for schedule(static)
    for (int i = 0; i < Nr; i++) {
        int base = i * Nz;
        int fbase = i * Nzp;
        for (int j = 0; j <= Nz; j++) {
            if (j == Nz) {
                int id = base + Nz - 1;
                Fz[fbase + j] = riemann_2d(pw[id], pvr[id], pvz[id], 1.0, 0.0, 0.0, 1, use_hllc);
                continue;
            }
            int jm = (j == 0) ? 0 : j - 1;
            int jmm = (j == 0) ? 1 : (j == 1 ? 0 : j - 2);
            int jp = j;
            int jpp = (j >= Nz - 1) ? Nz - 1 : j + 1;
            real sgn_m = (j == 0) ? -1.0 : 1.0;
            real sgn_mm = (j <= 1) ? -1.0 : 1.0;
            int idmm = base + jmm, idm = base + jm, idp = base + jp, idpp = base + jpp;
            real lwL = plw[idm] + 0.5 * mc_lim(plw[idm] - plw[idmm], plw[idp] - plw[idm]);
            real lwR = plw[idp] - 0.5 * mc_lim(plw[idp] - plw[idm], plw[idpp] - plw[idp]);
            real urm = pur[idmm], ur0 = pur[idm], urp = pur[idp], urpp = pur[idpp];
            real uzm = sgn_mm * puz[idmm], uz0 = sgn_m * puz[idm], uzp = puz[idp], uzpp = puz[idpp];
            real urL = ur0 + 0.5 * mc_lim(ur0 - urm, urp - ur0);
            real urR = urp - 0.5 * mc_lim(urp - ur0, urpp - urp);
            real uzL = uz0 + 0.5 * mc_lim(uz0 - uzm, uzp - uz0);
            real uzR = uzp - 0.5 * mc_lim(uzp - uz0, uzpp - uzp);
            real gL = sqrt(1.0 + urL*urL + uzL*uzL);
            real gR = sqrt(1.0 + urR*urR + uzR*uzR);
            Fz[fbase + j] = riemann_2d(exp(lwL), urL/gL, uzL/gL, exp(lwR), urR/gR, uzR/gR, 1, use_hllc);
        }
    }

    /* Update divergence + cylindrical pressure source + optional uncollided wall cap */
    real inv_dz = 1.0 / dz;
    real r_wall = vw * t;
    real sig = 1.5 * fmax(dr, dz);
    real ev = alpha * g_1mq; /* w_+ = 1 */
    real inv_norm = 1.0 / (sqrt(2.0 * M_PI) * sig);
    #pragma omp parallel for schedule(static)
    for (int i = 0; i < Nr; i++) {
        real rL = i * dr, rR = (i + 1) * dr;
        real rc = 0.5 * (rL + rR);
        real invV = 2.0 / (rR*rR - rL*rL); /* 1 / (r_c * dr) */
        int base = i * Nz, fbase = i * Nzp;
        for (int j = 0; j < Nz; j++) {
            Cons frL = Fr[i*Nz + j], frR = Fr[(i+1)*Nz + j];
            Cons fzL = Fz[fbase + j], fzR = Fz[fbase + j + 1];
            real p_ij = g_q * pw[base + j];
            Cons r;
            r.E  = -(rR*frR.E  - rL*frL.E)*invV  - (fzR.E  - fzL.E)*inv_dz;
            r.Mr = -(rR*frR.Mr - rL*frL.Mr)*invV - (fzR.Mr - fzL.Mr)*inv_dz + (rR - rL)*invV * p_ij;
            r.Mz = -(rR*frR.Mz - rL*frL.Mz)*invV - (fzR.Mz - fzL.Mz)*inv_dz;
            if (active_cap) {
                /* Active wall only on uncollided cap of bubble 1 (centered at z=1):
                 * d1 = sqrt(r^2 + (z-1)^2) ~ vw*t AND d2 = sqrt(r^2 + (z+1)^2) > vw*t */
                real zc = (j + 0.5) * dz;
                real zm = (active_cap == 2) ? (zc - 1.0) : zc;
                real d1 = sqrt(rc*rc + zm*zm);
                if (fabs(d1 - r_wall) < 4.5 * sig) {
                    int uncollided = 1;
                    if (active_cap == 2) {
                        real d2 = sqrt(rc*rc + (zc + 1.0)*(zc + 1.0));
                        if (d2 < r_wall) uncollided = 0;
                    }
                    if (uncollided && d1 > 1e-12) {
                        real dd = d1 - r_wall;
                        real del = inv_norm * exp(-0.5 * dd * dd / (sig * sig));
                        r.E  += ev * vw * del;
                        r.Mr += ev * (rc / d1) * del;
                        r.Mz += ev * (zm / d1) * del;
                    }
                }
            }
            rhs[base + j] = r;
        }
    }
}

int main(int argc, char **argv) {
    if (argc < 13) {
        fprintf(stderr, "Usage: %s mode alpha gamma_w cs2 Nr Nz Lr Lz t_end cfl solver out_prefix\n", argv[0]);
        return 1;
    }
    const char *mode = argv[1];
    real alpha = atof(argv[2]);
    real gamma_w = atof(argv[3]);
    real cs2 = atof(argv[4]);
    int Nr = atoi(argv[5]), Nz = atoi(argv[6]);
    real Lr = atof(argv[7]), Lz = atof(argv[8]);
    real t_end = atof(argv[9]);
    real cfl = atof(argv[10]);
    int use_hllc = (strcmp(argv[11], "hllc") == 0);
    const char *pref = argv[12];

    set_eos(cs2);
    int is_single = (strcmp(mode, "single_2d") == 0);
    int active_cap = 0;
    if (strcmp(mode, "single_2d") == 0) active_cap = 1;
    else if (strcmp(mode, "two_active") == 0) active_cap = 2;

    DetProfile dp = build_det_profile(alpha, gamma_w, cs2);
    real dr = Lr / Nr, dz = Lz / Nz;
    size_t tot = (size_t)Nr * (size_t)Nz;
    Cons *U  = calloc(tot, sizeof(Cons));
    Cons *U1 = calloc(tot, sizeof(Cons));
    Cons *rhs = calloc(tot, sizeof(Cons));
    Cons *Fr = calloc((size_t)(Nr + 1) * Nz, sizeof(Cons));
    Cons *Fz = calloc((size_t)Nr * (Nz + 1), sizeof(Cons));
    real *pw  = calloc(tot, sizeof(real));
    real *pvr = calloc(tot, sizeof(real));
    real *pvz = calloc(tot, sizeof(real));
    real *plw = calloc(tot, sizeof(real));
    real *pur = calloc(tot, sizeof(real));
    real *puz = calloc(tot, sizeof(real));

    /* Initialize at t0 = 1.0 (when two bubbles centered at (0, +-1.0) just touch at z=0) */
    real t0 = 1.0;
    real zc1 = is_single ? 0.0 : 1.0;
    #pragma omp parallel for schedule(static)
    for (int i = 0; i < Nr; i++) {
        real r = (i + 0.5) * dr;
        for (int j = 0; j < Nz; j++) {
            real z = (j + 0.5) * dz;
            real dz1 = z - zc1;
            real d1 = sqrt(r*r + dz1*dz1);
            Prim p = sample_det(&dp, d1);
            real vr = 0.0, vz = 0.0;
            if (d1 > 1e-12 && p.vr > 0.0) {
                vr = p.vr * (r / d1);
                vz = p.vr * (dz1 / d1);
            }
            /* Note: at t0=1.0, d2 = sqrt(r^2 + (z+1)^2) >= 1.0 > vw, so no overlap yet! */
            U[i*Nz + j] = prim_to_cons(p.w, vr, vz);
        }
    }

    /* Log-spaced k grid: k*Rc in [0.1, 30] */
    real kgrid[NK];
    for (int ik = 0; ik < NK; ik++) {
        kgrid[ik] = 0.1 * pow(300.0, (real)ik / (NK - 1));
    }

    char ts_path[512], tp_path[512];
    snprintf(ts_path, sizeof(ts_path), "%s.ts.dat", pref);
    snprintf(tp_path, sizeof(tp_path), "%s.Tplus.bin", pref);
    FILE *fts = fopen(ts_path, "w");
    fprintf(fts, "# mode=%s alpha=%.6g gamma_w=%.6g cs2=%.6g Nr=%d Nz=%d Lr=%.4g Lz=%.4g cfl=%.3g solver=%s\n",
            mode, alpha, gamma_w, cs2, Nr, Nz, Lr, Lz, cfl, use_hllc ? "hllc" : "hlle");
    fprintf(fts, "# vw=%.10f vf=%.10f gf=%.6f wm=%.6f w0=%.6f\n", dp.vw, dp.vf, dp.gf, dp.wm, dp.w0);
    fprintf(fts, "# t E_tot Pz_tot K_tot Tzz_minus_Txx_half S_tot Tmax r_Tmax z_Tmax g_max Tp_k1_eq Tp_k5_eq\n");

    FILE *ftp = fopen(tp_path, "wb");
    int hdr[2] = {NK, NTH};
    fwrite(hdr, sizeof(int), 2, ftp);
    fwrite(kgrid, sizeof(real), NK, ftp);
    fwrite(GL_X, sizeof(double), NTH, ftp);
    fwrite(GL_W, sizeof(double), NTH, ftp);

    real dt = cfl * fmin(dr, dz);
    real t = t0;
    int n_out = 80;
    real out_dt = (t_end - t0) / n_out;
    real next_out = t0;
    real Tp[NK * NTH];
    int n_snaps = 0;

    /* Optional 2D slice dumps at t = 1.0, 1.5, 2.0, 2.5, 3.0 */
    real slice_t[5] = {1.0, 1.4, 1.8, 2.2, 2.6};
    int next_slice = 0;
    int s_r = (Nr > 256) ? Nr / 256 : 1;
    int s_z = (Nz > 256) ? Nz / 256 : 1;

    while (1) {
        if (t >= next_out - 1e-12 || t >= t_end - 1e-12) {
            extract_prims(U, pw, pvr, pvz, plw, pur, puz, Nr, Nz);
            compute_Tplus(pw, pvr, pvz, Nr, Nz, dr, dz, kgrid, Tp);
            real E_tot = 0, Pz_tot = 0, K_tot = 0, Q_tot = 0, S_tot = 0, Tmax = 0, rmax = 0, zmax = 0, gmax = 1;
            real ep = g_1mq;
            real s0 = pow(1.0, g_1mq);
            #pragma omp parallel for reduction(+:E_tot,Pz_tot,K_tot,Q_tot,S_tot) schedule(static)
            for (int i = 0; i < Nr; i++) {
                real r = (i + 0.5) * dr;
                real dV = 2.0 * M_PI * r * dr * dz * 2.0; /* full [-Lz, Lz] */
                for (int j = 0; j < Nz; j++) {
                    int id = i*Nz + j;
                    real vr = pvr[id], vz = pvz[id], v2 = vr*vr + vz*vz;
                    real g2 = 1.0 / (1.0 - v2), gam = sqrt(g2);
                    E_tot += (U[id].E - ep) * dV;
                    Pz_tot += U[id].Mz * dV * 0.5; /* upper half only */
                    K_tot += pw[id] * g2 * v2 * dV;
                    Q_tot += 0.5 * pw[id] * g2 * (vz*vz - 0.5*vr*vr) * dV;
                    S_tot += (pow(pw[id], g_1mq) * gam - s0) * dV;
                }
            }
            for (int i = 0; i < Nr; i++) {
                for (int j = 0; j < Nz; j++) {
                    int id = i*Nz + j;
                    real v2 = pvr[id]*pvr[id] + pvz[id]*pvz[id];
                    real g2 = 1.0 / (1.0 - v2);
                    real Tr = pw[id] * g2 * v2;
                    if (Tr > Tmax) {
                        Tmax = Tr; rmax = (i+0.5)*dr; zmax = (j+0.5)*dz; gmax = sqrt(g2);
                    }
                }
            }
            /* k=1 and k=5 indices */
            int ik1 = 12, ik5 = 21;
            fprintf(fts, "%.8g %.10g %.10g %.10g %.10g %.10g %.8g %.6g %.6g %.6g %.10g %.10g\n",
                    t, E_tot, Pz_tot, K_tot, Q_tot, S_tot, Tmax, rmax, zmax, gmax,
                    Tp[ik1*NTH + NTH - 1], Tp[ik5*NTH + NTH - 1]);
            fflush(fts);
            fwrite(&t, sizeof(real), 1, ftp);
            fwrite(Tp, sizeof(real), NK * NTH, ftp);
            n_snaps++;
            next_out += out_dt;
        }
        if (next_slice < 5 && t >= slice_t[next_slice] - 1e-12) {
            extract_prims(U, pw, pvr, pvz, plw, pur, puz, Nr, Nz);
            char sp[512];
            snprintf(sp, sizeof(sp), "%s.slice_%d.dat", pref, next_slice);
            FILE *fs = fopen(sp, "w");
            int nrs = (Nr + s_r - 1)/s_r, nzs = (Nz + s_z - 1)/s_z;
            fprintf(fs, "# t=%.6g nrs=%d nzs=%d dr=%.6g dz=%.6g\n", t, nrs, nzs, dr*s_r, dz*s_z);
            for (int i = 0; i < Nr; i += s_r) {
                for (int j = 0; j < Nz; j += s_z) {
                    int id = i*Nz + j;
                    real v2 = pvr[id]*pvr[id] + pvz[id]*pvz[id];
                    fprintf(fs, "%.5g %.5g %.5g %.5g\n",
                            pw[id], pvr[id], pvz[id], pw[id]*v2/(1.0 - v2));
                }
            }
            fclose(fs);
            next_slice++;
        }
        if (t >= t_end - 1e-12) break;
        real dts = dt;
        if (t + dts > t_end) dts = t_end - t;
        /* SSP-RK2 */
        compute_rhs_clean(U, rhs, Fr, Fz, pw, pvr, pvz, plw, pur, puz, Nr, Nz, dr, dz, use_hllc, active_cap, alpha, dp.vw, t);
        #pragma omp parallel for schedule(static)
        for (size_t id = 0; id < tot; id++) {
            U1[id].E  = U[id].E  + dts * rhs[id].E;
            U1[id].Mr = U[id].Mr + dts * rhs[id].Mr;
            U1[id].Mz = U[id].Mz + dts * rhs[id].Mz;
        }
        compute_rhs_clean(U1, rhs, Fr, Fz, pw, pvr, pvz, plw, pur, puz, Nr, Nz, dr, dz, use_hllc, active_cap, alpha, dp.vw, t + dts);
        #pragma omp parallel for schedule(static)
        for (size_t id = 0; id < tot; id++) {
            U[id].E  = 0.5 * (U[id].E  + U1[id].E  + dts * rhs[id].E);
            U[id].Mr = 0.5 * (U[id].Mr + U1[id].Mr + dts * rhs[id].Mr);
            U[id].Mz = 0.5 * (U[id].Mz + U1[id].Mz + dts * rhs[id].Mz);
        }
        t += dts;
    }
    fclose(fts);
    fclose(ftp);
    fprintf(stderr, "hydro2d done: %s snaps=%d t=%.4f\n", pref, n_snaps, t);

    free(dp.xi); free(dp.w); free(dp.v);
    free(U); free(U1); free(rhs); free(Fr); free(Fz);
    free(pw); free(pvr); free(pvz); free(plw); free(pur); free(puz);
    return 0;
}
