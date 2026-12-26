/*
 * Stage 1: Exact LO cross sections for e+e- -> mu+mu-gamma and e+e- -> pi+pi-gamma
 * across all four RadioMonteCarLow 2 Phase I scenarios (KLOE-I LA, KLOE-II SA, BESIII, B).
 * Benchmarks mu+mu-gamma directly against McMule arXiv:2610.09680 Table 1:
 *   KLOE-LA: 0.8792 ub,  BESIII: 0.26802 ub,  B: 0.017498 ub.
 * Also verifies exact QED Ward identities on q3 for both ISR and FSR Born amplitudes.
 * Compile: gcc -O3 -Wall -o lo_bench lo_bench.c -lm
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <complex.h>
#include <stdint.h>

static const double PI = 3.14159265358979323846;
static const double ALPHA = 1.0 / 137.03599908;
static const double ME_VAL = 0.00051099895;
static const double MMU_VAL = 0.1056583755;
static const double MPI_VAL = 0.13957039;
static const double GEV2_TO_NB = 389379.3721;

typedef double complex cplx;
typedef struct { double v[4]; } vec4;
typedef struct { cplx m[4][4]; } mat4;

static inline double dot4(vec4 a, vec4 b) {
    return a.v[0]*b.v[0] - a.v[1]*b.v[1] - a.v[2]*b.v[2] - a.v[3]*b.v[3];
}
static inline vec4 add4(vec4 a, vec4 b) {
    return (vec4){{a.v[0]+b.v[0], a.v[1]+b.v[1], a.v[2]+b.v[2], a.v[3]+b.v[3]}};
}
static inline vec4 sub4(vec4 a, vec4 b) {
    return (vec4){{a.v[0]-b.v[0], a.v[1]-b.v[1], a.v[2]-b.v[2], a.v[3]-b.v[3]}};
}
static inline vec4 scl4(double c, vec4 a) {
    return (vec4){{c*a.v[0], c*a.v[1], c*a.v[2], c*a.v[3]}};
}
static inline double vec3_mag(vec4 a) {
    return sqrt(a.v[1]*a.v[1] + a.v[2]*a.v[2] + a.v[3]*a.v[3]);
}
static inline double vec3_pt(vec4 a) {
    return sqrt(a.v[1]*a.v[1] + a.v[2]*a.v[2]);
}
static inline double vec3_cos(vec4 a) {
    double p = vec3_mag(a);
    return (p > 0) ? a.v[3] / p : 0.0;
}

/* Weyl gamma matrices gamma^0..gamma^3 (upper) and gamma_0..gamma_3 (lower) */
static mat4 GAM[4], GAM_LO[4];
static const double GM[4] = {1.0, -1.0, -1.0, -1.0};

static void init_gamma(void) {
    for (int mu = 0; mu < 4; mu++)
        for (int i = 0; i < 4; i++)
            for (int j = 0; j < 4; j++)
                GAM[mu].m[i][j] = 0.0;
    /* gamma^0 = [[0, I], [I, 0]] */
    GAM[0].m[0][2] = 1; GAM[0].m[1][3] = 1; GAM[0].m[2][0] = 1; GAM[0].m[3][1] = 1;
    /* gamma^k = [[0, sigma^k], [-sigma^k, 0]] */
    GAM[1].m[0][3] = 1; GAM[1].m[1][2] = 1; GAM[1].m[2][1] = -1; GAM[1].m[3][0] = -1;
    GAM[2].m[0][3] = -I; GAM[2].m[1][2] = I; GAM[2].m[2][1] = I; GAM[2].m[3][0] = -I;
    GAM[3].m[0][2] = 1; GAM[3].m[1][3] = -1; GAM[3].m[2][0] = -1; GAM[3].m[3][1] = 1;
    for (int mu = 0; mu < 4; mu++)
        for (int i = 0; i < 4; i++)
            for (int j = 0; j < 4; j++)
                GAM_LO[mu].m[i][j] = GM[mu] * GAM[mu].m[i][j];
}

static inline mat4 mmul(mat4 a, mat4 b) {
    mat4 c;
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 4; j++) {
            cplx s = 0.0;
            for (int k = 0; k < 4; k++) s += a.m[i][k] * b.m[k][j];
            c.m[i][j] = s;
        }
    return c;
}
static inline cplx mtrace(mat4 a) {
    return a.m[0][0] + a.m[1][1] + a.m[2][2] + a.m[3][3];
}
static inline mat4 slash_r(vec4 p, double mass_shift) {
    mat4 r;
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 4; j++) {
            cplx s = (i == j) ? mass_shift : 0.0;
            for (int mu = 0; mu < 4; mu++) s += (GM[mu] * p.v[mu]) * GAM[mu].m[i][j];
            r.m[i][j] = s;
        }
    return r;
}
static inline mat4 slash_c_lo(cplx v[4]) {
    mat4 r;
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 4; j++) {
            cplx s = 0.0;
            for (int mu = 0; mu < 4; mu++) s += v[mu] * GAM[mu].m[i][j]; /* v is already lower! */
            r.m[i][j] = s;
        }
    return r;
}
static inline mat4 dirac_bar(mat4 a) {
    /* gamma^0 a^dagger gamma^0 */
    mat4 ad;
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 4; j++)
            ad.m[i][j] = conj(a.m[j][i]);
    return mmul(mmul(GAM[0], ad), GAM[0]);
}

/* 6-resonance BW pion VFF from Carloni Calame et al. arXiv:2603.28621 Table 1 */
static cplx F_pi_V(double q2) {
    static const double mv[6]  = {0.75518, 0.78181, 1.01947, 1.3199, 1.7322, 2.2184};
    static const double gv[6]  = {0.13962, 0.0071726, 0.0048770, 0.69894, 0.32002, 0.12350};
    static const double cv[6]  = {1.0, 0.0075, 0.00074, 0.2395, 0.0876, 0.0064};
    static const double ph[6]  = {0.0, 1.67601, 5.5833, 3.0948, 0.5447, -0.2988};
    cplx num = 0.0, den = 0.0;
    for (int i = 0; i < 6; i++) {
        cplx ci = cv[i] * cexp(I * ph[i]);
        cplx Lv2 = mv[i]*mv[i] - I * mv[i] * gv[i];
        num += ci * Lv2 / (Lv2 - q2);
        den += ci;
    }
    return num / den;
}

/* Spin/pol-summed exact LO |M|^2 (in units of e^6 = (4 pi alpha)^3) for e+e- -> pi+pi-gamma */
static void lo_pipig_matrix(vec4 km, vec4 kp, vec4 pp, vec4 pm, vec4 q,
                            double *m2_isr, double *m2_fsr, double *m2_ifi,
                            double *w_isr_out, double *w_fsr_out) {
    vec4 Q = add4(km, kp);
    vec4 P = add4(pp, pm);
    double s = dot4(Q, Q);
    double M2 = dot4(P, P);
    vec4 r = sub4(pp, pm);

    cplx F_M = F_pi_V(M2);
    cplx F_s = F_pi_V(s);

    double d_kmq = -2.0 * dot4(km, q);
    double d_kpq = -2.0 * dot4(kp, q);
    double d_ppq =  2.0 * dot4(pp, q);
    double d_pmq =  2.0 * dot4(pm, q);

    mat4 sl_km = slash_r(km, ME_VAL);
    mat4 sl_kp = slash_r(kp, -ME_VAL);
    mat4 sl_kmq = slash_r(sub4(km, q), ME_VAL);
    mat4 sl_qkp = slash_r(sub4(q, kp), ME_VAL);
    cplx r_lo[4];
    for (int mu = 0; mu < 4; mu++) r_lo[mu] = GM[mu] * r.v[mu];
    mat4 sl_r = slash_c_lo(r_lo);

    /* Build B_ISR[rho] and B_FSR[rho] (upper rho index) as 4x4 Dirac matrices */
    mat4 B_isr[4], B_fsr[4];
    cplx c_isr = F_M / M2;
    cplx c_fsr = F_s / s;

    /* FSR hadronic tensor H_fsr^{tau rho} (upper) */
    double H_fsr[4][4];
    vec4 rp = add4(r, q);   /* (pp + q) - pm = r + q */
    vec4 rm = sub4(r, q);   /* pp - (pm + q) = r - q */
    vec4 vp = add4(scl4(2.0, pp), q);
    vec4 vm = sub4(scl4(-2.0, pm), q);
    for (int tau = 0; tau < 4; tau++)
        for (int rho = 0; rho < 4; rho++) {
            double gtr = (tau == rho) ? GM[tau] : 0.0;
            /* q_rho H_fsr^{tau rho} = (+rp) + (-rm) + 2 q^tau = +2 q^tau - 2 q^tau = 0! (check: -2*gtr gives -2 q^tau!) */
            H_fsr[tau][rho] = rp.v[tau]*vp.v[rho]/d_ppq + rm.v[tau]*vm.v[rho]/d_pmq - 2.0*gtr;
        }

    for (int rho = 0; rho < 4; rho++) {
        mat4 t1 = mmul(mmul(sl_r, sl_kmq), GAM[rho]);
        mat4 t2 = mmul(mmul(GAM[rho], sl_qkp), sl_r);
        for (int i = 0; i < 4; i++)
            for (int j = 0; j < 4; j++)
                B_isr[rho].m[i][j] = c_isr * (t1.m[i][j] / d_kmq + t2.m[i][j] / d_kpq);

        for (int i = 0; i < 4; i++)
            for (int j = 0; j < 4; j++) {
                cplx sum = 0.0;
                for (int tau = 0; tau < 4; tau++)
                    sum += H_fsr[tau][rho] * GAM_LO[tau].m[i][j];
                B_fsr[rho].m[i][j] = c_fsr * sum;
            }
    }

    /* Check Ward identities on q_rho B^{rho} (optional when pointers non-NULL) */
    if (w_isr_out && w_fsr_out) {
        double wi = 0.0, wf = 0.0, ni = 0.0, nf = 0.0;
        for (int i = 0; i < 4; i++)
            for (int j = 0; j < 4; j++) {
                cplx si = 0.0, sf = 0.0;
                for (int rho = 0; rho < 4; rho++) {
                    double qr = GM[rho] * q.v[rho];
                    si += qr * B_isr[rho].m[i][j];
                    sf += qr * B_fsr[rho].m[i][j];
                    ni += cabs(B_isr[rho].m[i][j]);
                    nf += cabs(B_fsr[rho].m[i][j]);
                }
                wi += cabs(si); wf += cabs(sf);
            }
        /* Actually project on-shell u(km), v(kp) */
        mat4 Qi, Qf;
        for (int i = 0; i < 4; i++)
            for (int j = 0; j < 4; j++) {
                cplx si = 0.0, sf = 0.0;
                for (int rho = 0; rho < 4; rho++) {
                    double qr = GM[rho] * q.v[rho];
                    si += qr * B_isr[rho].m[i][j];
                    sf += qr * B_fsr[rho].m[i][j];
                }
                Qi.m[i][j] = si; Qf.m[i][j] = sf;
            }
        double ti = fabs(creal(mtrace(mmul(mmul(sl_kp, Qi), mmul(sl_km, dirac_bar(Qi))))));
        double tf = fabs(creal(mtrace(mmul(mmul(sl_kp, Qf), mmul(sl_km, dirac_bar(Qf))))));
        *w_isr_out = sqrt(ti);
        *w_fsr_out = sqrt(tf);
    }

    /* Spin-summed, pol-summed (-g_{rho rho'}): note exact relative sign between ISR and FSR!
     * Check sign: in sQED, ISR vertex is -ie(p+ - p-)^tau, electron is -ie gamma_tau, photon prop -i/M2,
     * electron prop i(k- - q + m)/d_kmq, gamma vertex -ie gamma^rho => (-ie)^3 (-i)(i) = +i e^3.
     * In FSR, electron is -ie gamma_tau, photon prop -i/s, pion 3pt (-ie)^2 (i) + seagull (+2ie^2)
     * => (-ie)^3 (-i)(i) = +i e^3 * [ rp*vp/d_ppq + rm*vm/d_pmq - 2 g ]!
     * Wait check: (-ie)(-ie)(i) = -i e^2 vs (+2ie^2) = relative sign -2! IDENTICAL! */
    double ii = 0.0, ff = 0.0, ifi = 0.0;
    for (int rho = 0; rho < 4; rho++) {
        double wt = -GM[rho]; /* -g_{rho rho} */
        mat4 bi_s = mmul(B_isr[rho], sl_km);
        mat4 bf_s = mmul(B_fsr[rho], sl_km);
        mat4 bi_b = dirac_bar(B_isr[rho]);
        mat4 bf_b = dirac_bar(B_fsr[rho]);
        ii  += wt * creal(mtrace(mmul(mmul(sl_kp, bi_s), bi_b)));
        ff  += wt * creal(mtrace(mmul(mmul(sl_kp, bf_s), bf_b)));
        ifi += wt * 2.0 * creal(mtrace(mmul(mmul(sl_kp, bi_s), bf_b)));
    }
    double e6 = pow(4.0 * PI * ALPHA, 3.0);
    /* Spin average 1/4 for e+ e- */
    *m2_isr = 0.25 * e6 * ii;
    *m2_fsr = 0.25 * e6 * ff;
    *m2_ifi = 0.25 * e6 * ifi;
}

/* Exact LO |M|^2 for e+e- -> mu+mu-gamma (F_mu = 1, fermion current!) */
static double lo_mumug_matrix(vec4 km, vec4 kp, vec4 pp, vec4 pm, vec4 q) {
    vec4 Q = add4(km, kp);
    vec4 P = add4(pp, pm);
    double s = dot4(Q, Q);
    double M2 = dot4(P, P);
    double d_kmq = -2.0 * dot4(km, q);
    double d_kpq = -2.0 * dot4(kp, q);
    double d_ppq =  2.0 * dot4(pp, q);
    double d_pmq =  2.0 * dot4(pm, q);

    mat4 sl_km = slash_r(km, ME_VAL);
    mat4 sl_kp = slash_r(kp, -ME_VAL);
    mat4 sl_pp = slash_r(pp, MMU_VAL);
    mat4 sl_pm = slash_r(pm, -MMU_VAL);
    mat4 sl_kmq = slash_r(sub4(km, q), ME_VAL);
    mat4 sl_qkp = slash_r(sub4(q, kp), ME_VAL);
    mat4 sl_ppq = slash_r(add4(pp, q), MMU_VAL);
    mat4 sl_qpm = slash_r(sub4(scl4(-1.0, pm), q), MMU_VAL);

    /* Compute electron currents E_ISR[tau][rho], E_LO[tau] and muon currents M_LO[tau], M_FSR[tau][rho] */
    /* Factorize sum_rho (-g_{rho rho}) Tr_e[ ... ] Tr_m[ ... ]! Much faster than 4x4 loops! */
    mat4 E_isr[4][4]; /* tau (lower), rho (upper) */
    mat4 M_fsr[4][4]; /* tau (lower), rho (upper) */
    for (int tau = 0; tau < 4; tau++) {
        for (int rho = 0; rho < 4; rho++) {
            mat4 a1 = mmul(mmul(GAM_LO[tau], sl_kmq), GAM[rho]);
            mat4 a2 = mmul(mmul(GAM[rho], sl_qkp), GAM_LO[tau]);
            mat4 b1 = mmul(mmul(GAM[rho], sl_ppq), GAM_LO[tau]);
            mat4 b2 = mmul(mmul(GAM_LO[tau], sl_qpm), GAM[rho]);
            for (int i = 0; i < 4; i++)
                for (int j = 0; j < 4; j++) {
                    E_isr[tau][rho].m[i][j] = (a1.m[i][j]/d_kmq + a2.m[i][j]/d_kpq) / M2;
                    M_fsr[tau][rho].m[i][j] = (b1.m[i][j]/d_ppq + b2.m[i][j]/d_pmq) / s;
                }
        }
    }
    /* Wait: compute trace matrices directly:
     *   L_II[t1][t2] = sum_rho (-g_{rr}) Tr(kp E_isr[t1][r] km bar(E_isr[t2][r]))
     *   H_II[t1][t2] = Tr(pp gam_t1 pm gam_t2)
     *   L_FF[t1][t2] = Tr(kp gam_t1 km gam_t2)
     *   H_FF[t1][t2] = sum_rho (-g_{rr}) Tr(pp M_fsr[t1][r] pm bar(M_fsr[t2][r]))
     *   L_IF[t1][t2][r] = Tr(kp E_isr[t1][r] km gam_t2), H_IF[t1][t2][r] = Tr(pp gam_t1 pm bar(M_fsr[t2][r]))
     * Note upper vs lower tau: E_isr has lower tau, so contract with H_LO having UPPER tau! */
    /* Even simpler & immune to index errors: for two fixed tensors, compute traces with analytic L_LO, H_LO! */
    double tot = 0.0;
    /* L_LO^{t1 t2} = 4 (kp^{t1} km^{t2} + kp^{t2} km^{t1} - (kp.km + m_e^2) g^{t1 t2}) */
    double kpkm = dot4(kp, km) + ME_VAL*ME_VAL;
    double pppm = dot4(pp, pm) + MMU_VAL*MMU_VAL;
    double L_lo[4][4], H_lo[4][4];
    for (int a = 0; a < 4; a++)
        for (int b = 0; b < 4; b++) {
            double g = (a == b) ? GM[a] : 0.0;
            L_lo[a][b] = 4.0 * (kp.v[a]*km.v[b] + kp.v[b]*km.v[a] - kpkm * g);
            H_lo[a][b] = 4.0 * (pp.v[a]*pm.v[b] + pp.v[b]*pm.v[a] - pppm * g);
        }
    /* Compute ISR^2, FSR^2, and IFI */
    double ii = 0.0, ff = 0.0, ifi = 0.0;
    for (int t1 = 0; t1 < 4; t1++)
        for (int t2 = 0; t2 < 4; t2++) {
            double h_ii = H_lo[t1][t2];
            double l_ff = L_lo[t1][t2];
            if (fabs(h_ii) < 1e-30 && fabs(l_ff) < 1e-30) continue;
            for (int r = 0; r < 4; r++) {
                double wr = -GM[r];
                cplx le_ii = mtrace(mmul(mmul(sl_kp, E_isr[t1][r]), mmul(sl_km, dirac_bar(E_isr[t2][r]))));
                cplx he_ff = mtrace(mmul(mmul(sl_pp, M_fsr[t1][r]), mmul(sl_pm, dirac_bar(M_fsr[t2][r]))));
                ii += wr * creal(le_ii) * h_ii;
                ff += wr * l_ff * creal(he_ff);
            }
        }
    /* IFI = 2 Re sum_{t1,t2,r} (-g_rr) Tr(kp E_isr[t1][r] km gam^{t2}) Tr(pp gam^{t1} pm bar(M_fsr[t2][r])) */
    for (int r = 0; r < 4; r++) {
        double wr = -GM[r];
        cplx L_if[4][4], H_if[4][4];
        for (int t1 = 0; t1 < 4; t1++) {
            mat4 a = mmul(mmul(sl_kp, E_isr[t1][r]), sl_km);
            mat4 b = mmul(sl_pp, GAM[t1]);
            for (int t2 = 0; t2 < 4; t2++) {
                L_if[t1][t2] = mtrace(mmul(a, GAM[t2]));
                H_if[t1][t2] = mtrace(mmul(mmul(b, sl_pm), dirac_bar(M_fsr[t2][r])));
            }
        }
        for (int t1 = 0; t1 < 4; t1++)
            for (int t2 = 0; t2 < 4; t2++)
                ifi += wr * 2.0 * creal(L_if[t1][t2] * H_if[t1][t2]);
    }
    /* Wait: E_isr had GAM_LO[t1] and we contracted with H_lo[t1][t2] (upper) -> EXACT!
     * Check sign of M_fsr vs E_isr in IFI:
     *   For incoming mu+(-pm) -> outgoing mu+(pp): M_fsr has gam^r (pp+q+m) gam_t / d_ppq + gam_t (-pm-q+m) gam^r / d_pmq
     *   Note check d_ppq = +2 pp.q, d_pmq = +2 pm.q, while (-pm-q)^2 - m^2 = +2 pm.q! Exact! */
    tot = ii + ff + ifi;
    double e6 = pow(4.0 * PI * ALPHA, 3.0);
    return 0.25 * e6 * tot;
}

/* xoshiro256** PRNG (deterministic!) */
static uint64_t rng_s[4] = {0x123456789abcdef0ULL, 0xfedcba9876543210ULL, 0x0123456789abcdefULL, 0xdeadbeefcafebabeULL};
static inline uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static inline double randu(void) {
    uint64_t res = rotl(rng_s[1] * 5, 7) * 9;
    uint64_t t = rng_s[1] << 17;
    rng_s[2] ^= rng_s[0]; rng_s[3] ^= rng_s[1]; rng_s[1] ^= rng_s[2]; rng_s[0] ^= rng_s[3];
    rng_s[2] ^= t; rng_s[3] = rotl(rng_s[3], 45);
    return (res >> 11) * (1.0 / 9007199254740992.0);
}

/* Boost vector p from rest frame of P (mass M) to lab frame */
static vec4 boost_to_lab(vec4 p, vec4 P, double M) {
    double E = P.v[0];
    double bx = P.v[1]/E, by = P.v[2]/E, bz = P.v[3]/E;
    double b2 = bx*bx + by*by + bz*bz;
    if (b2 < 1e-24) return p;
    double gam = E / M;
    double bp = bx*p.v[1] + by*p.v[2] + bz*p.v[3];
    double fac = (gam - 1.0) * bp / b2 + gam * p.v[0];
    return (vec4){{gam * (p.v[0] + bp), p.v[1] + fac*bx, p.v[2] + fac*by, p.v[3] + fac*bz}};
}

/* Importance-sampled 2->3 phase space:
 *   Samples M2, cos_g (with collinear weight), cos_m, phi_m.
 *   Returns Jacobian * dPhi_3 / (2 s beta_e) * GEV2_TO_NB (in ub). */
static double sample_ps3(double sqs, double m_f, double M2_min, double M2_max,
                         double cmax_g, int is_kloe_sa,
                         vec4 *km, vec4 *kp, vec4 *pp, vec4 *pm, vec4 *q) {
    double s = sqs * sqs;
    double be = sqrt(1.0 - 4.0*ME_VAL*ME_VAL/s);
    double pe = 0.5 * sqs * be;
    *km = (vec4){{0.5*sqs, 0.0, 0.0,  pe}};
    *kp = (vec4){{0.5*sqs, 0.0, 0.0, -pe}};

    /* Sample M2 with 1/(s - M2) importance sampling */
    double u1 = randu();
    double eps_min = s - M2_max, eps_max = s - M2_min;
    double eps = eps_min * pow(eps_max / eps_min, u1);
    double M2 = s - eps;
    double jac_M2 = eps * log(eps_max / eps_min);

    /* Sample cos_g with 1/(1 - be^2 c^2) importance sampling */
    double u2 = randu();
    double jac_cg, cg;
    if (is_kloe_sa) {
        /* 2 cones: [cmin, 1] and [-1, -cmin], cmin = cos(15 deg) */
        double cmin = cos(15.0 * PI / 180.0);
        double lo = cmin, hi = 1.0;
        double sgn = (randu() < 0.5) ? 1.0 : -1.0;
        double z_lo = log((1.0 + be*lo)/(1.0 - be*lo));
        double z_hi = log((1.0 + be*hi)/(1.0 - be*hi));
        double z = z_lo + u2 * (z_hi - z_lo);
        cg = sgn * (exp(z) - 1.0) / (be * (exp(z) + 1.0));
        jac_cg = 2.0 * (z_hi - z_lo) * (1.0 - be*be*cg*cg) / (2.0 * be);
    } else {
        double lo = -cmax_g, hi = cmax_g;
        double z_lo = log((1.0 + be*lo)/(1.0 - be*lo));
        double z_hi = log((1.0 + be*hi)/(1.0 - be*hi));
        double z = z_lo + u2 * (z_hi - z_lo);
        cg = (exp(z) - 1.0) / (be * (exp(z) + 1.0));
        jac_cg = (z_hi - z_lo) * (1.0 - be*be*cg*cg) / (2.0 * be);
    }
    double sg = sqrt(fmax(0.0, 1.0 - cg*cg));
    double Eg = 0.5 * (s - M2) / sqs;
    *q = (vec4){{Eg, Eg * sg, 0.0, Eg * cg}}; /* phi_g = 0 by azimuthal symmetry */
    vec4 P = (vec4){{sqs - Eg, -Eg * sg, 0.0, -Eg * cg}};
    double M = sqrt(M2);

    /* Sample pair in P rest frame */
    double cm = -1.0 + 2.0 * randu();
    double sm = sqrt(fmax(0.0, 1.0 - cm*cm));
    double phim = 2.0 * PI * randu();
    double bf = sqrt(1.0 - 4.0*m_f*m_f/M2);
    double pf = 0.5 * M * bf;
    vec4 p1r = {{0.5*M, pf*sm*cos(phim), pf*sm*sin(phim), pf*cm}};
    vec4 p2r = {{0.5*M, -p1r.v[1], -p1r.v[2], -p1r.v[3]}};
    *pp = boost_to_lab(p1r, P, M);
    *pm = boost_to_lab(p2r, P, M);

    /* dPhi_3 (phi_g integrated out = 2 pi) = (1 - M2/s) * bf / (1024 pi^4) dM2 dcg dcm dphim */
    double dPhi3 = (1.0 - M2/s) * bf / (1024.0 * pow(PI, 4.0));
    double jac = jac_M2 * jac_cg * 2.0 * (2.0 * PI);
    return jac * dPhi3 / (2.0 * s * be) * GEV2_TO_NB;
}

static int pass_cuts(int sc, vec4 pp, vec4 pm, vec4 q, int is_pion) {
    double thp = acos(fmax(-1.0, fmin(1.0, vec3_cos(pp))));
    double thm = acos(fmax(-1.0, fmin(1.0, vec3_cos(pm))));
    double thg = acos(fmax(-1.0, fmin(1.0, vec3_cos(q))));
    double deg = 180.0 / PI;
    double M2 = dot4(add4(pp, pm), add4(pp, pm));
    if (sc == 0) { /* KLOE-I LA (sqrt(s)=1.02) */
        if (q.v[0] <= 0.020) return 0;
        if (thg*deg < 50.0 || thg*deg > 130.0) return 0;
        if (thp*deg < 50.0 || thp*deg > 130.0) return 0;
        if (thm*deg < 50.0 || thm*deg > 130.0) return 0;
        if (fabs(pp.v[3]) <= 0.090 && vec3_pt(pp) <= 0.160) return 0;
        if (fabs(pm.v[3]) <= 0.090 && vec3_pt(pm) <= 0.160) return 0;
        if (M2 < 0.10 || M2 > 0.85) return 0;
        return 1;
    } else if (sc == 1) { /* KLOE-II SA (sqrt(s)=1.02) */
        if (thg*deg > 15.0 && thg*deg < 165.0) return 0;
        if (thp*deg < 50.0 || thp*deg > 130.0) return 0;
        if (thm*deg < 50.0 || thm*deg > 130.0) return 0;
        if (fabs(pp.v[3]) <= 0.090 && vec3_pt(pp) <= 0.160) return 0;
        if (fabs(pm.v[3]) <= 0.090 && vec3_pt(pm) <= 0.160) return 0;
        if (M2 < 0.35 || M2 > 0.95) return 0;
        return 1;
    } else if (sc == 2) { /* BESIII-like (sqrt(s)=4.0) */
        if (fabs(vec3_cos(pp)) >= 0.93 || vec3_pt(pp) <= 0.300) return 0;
        if (fabs(vec3_cos(pm)) >= 0.93 || vec3_pt(pm) <= 0.300) return 0;
        double cg = fabs(vec3_cos(q));
        if (!((cg < 0.80 && q.v[0] > 0.025) || (cg > 0.86 && cg < 0.92 && q.v[0] > 0.050))) return 0;
        if (q.v[0] < 0.400) return 0;
        return 1;
    } else { /* B-like (sqrt(s)=10.0) */
        if (thp < 0.65 || thp > 2.75 || vec3_mag(pp) <= 1.0) return 0;
        if (thm < 0.65 || thm > 2.75 || vec3_mag(pm) <= 1.0) return 0;
        if (thg < 0.60 || thg > 2.70 || q.v[0] <= 3.0) return 0;
        /* At LO, p_tilde_gamma = q and M_ppg = sqrt(s) = 10 > 8 automatically */
        return 1;
    }
    (void)is_pion;
}

int main(void) {
    init_gamma();

    /* 1. Verify Born Ward identities on q3 */
    vec4 km, kp, pp, pm, q;
    sample_ps3(1.02, MPI_VAL, 0.15, 0.85, cos(50*PI/180), 0, &km, &kp, &pp, &pm, &q);
    double m2i, m2f, m2if, wi, wf;
    lo_pipig_matrix(km, kp, pp, pm, q, &m2i, &m2f, &m2if, &wi, &wf);
    printf("=== Born Ward check (pi+pi-gamma, sqrt(s)=1.02) ===\n");
    printf("  |M_ISR|^2=%.4e |M_FSR|^2=%.4e |M_IFI|=%.4e | Ward_ISR=%.2e Ward_FSR=%.2e\n\n",
           m2i, m2f, m2if, wi/sqrt(m2i), wf/sqrt(m2f));

    /* 2. Benchmark LO e+e- -> mu+mu-gamma vs McMule 2610.09680 Table 1 */
    const char *names[4] = {"KLOE-LA", "KLOE-SA", "BESIII", "B"};
    const double sqs_arr[4] = {1.02, 1.02, 4.0, 10.0};
    const double ref_mumu[4] = {0.8792, -1.0, 0.26802, 0.017498};
    const double cmax_arr[4] = {cos(50*PI/180), 1.0, 0.92, -cos(2.70)};
    int N = 80000;

    printf("=== LO e+e- -> mu+mu-gamma vs McMule arXiv:2610.09680 Table 1 ===\n");
    for (int sc = 0; sc < 4; sc++) {
        double sqs = sqs_arr[sc], s = sqs*sqs;
        double M2_min = (sc==0)?0.10 : (sc==1)?0.35 : 4.0*MMU_VAL*MMU_VAL*1.01;
        double M2_max = (sc==0)?0.85 : (sc==1)?0.95 : (sc==2)?(s - 2*sqs*0.400) : (s - 2*sqs*3.0);
        double sum = 0.0, sum2 = 0.0;
        for (int i = 0; i < N; i++) {
            double wt = sample_ps3(sqs, MMU_VAL, M2_min, M2_max, cmax_arr[sc], sc==1, &km, &kp, &pp, &pm, &q);
            if (!pass_cuts(sc, pp, pm, q, 0)) continue;
            double m2 = lo_mumug_matrix(km, kp, pp, pm, q);
            double x = wt * m2;
            sum += x; sum2 += x*x;
        }
        double avg = sum / N;
        double err = sqrt((sum2/N - avg*avg) / N);
        if (ref_mumu[sc] > 0)
            printf("  %-8s: %.5f +/- %.5f nb  | McMule ref: %.5f nb  (ratio = %.5f)\n",
                   names[sc], avg, err, ref_mumu[sc], avg/ref_mumu[sc]);
        else
            printf("  %-8s: %.5f +/- %.5f nb\n", names[sc], avg, err);
    }

    printf("\n=== LO e+e- -> pi+pi-gamma (6-res BW VFF, 2603.28621 Table 1) ===\n");
    for (int sc = 0; sc < 4; sc++) {
        double sqs = sqs_arr[sc], s = sqs*sqs;
        double M2_min = (sc==0)?0.10 : (sc==1)?0.35 : 4.0*MPI_VAL*MPI_VAL*1.01;
        double M2_max = (sc==0)?0.85 : (sc==1)?0.95 : (sc==2)?(s - 2*sqs*0.400) : (s - 2*sqs*3.0);
        double si = 0, si2 = 0, sf = 0, sf2 = 0, sif = 0, sif2 = 0;
        double sF = 0, sB = 0;
        for (int i = 0; i < N; i++) {
            double wt = sample_ps3(sqs, MPI_VAL, M2_min, M2_max, cmax_arr[sc], sc==1, &km, &kp, &pp, &pm, &q);
            if (!pass_cuts(sc, pp, pm, q, 1)) continue;
            lo_pipig_matrix(km, kp, pp, pm, q, &m2i, &m2f, &m2if, NULL, NULL);
            double xi = wt*m2i, xf = wt*m2f, xif = wt*m2if;
            si += xi; si2 += xi*xi; sf += xf; sf2 += xf*xf; sif += xif; sif2 += xif*xif;
            double xt = xi + xf + xif;
            if (vec3_cos(pp) > 0) sF += xt; else sB += xt;
        }
        double ai = si/N, af = sf/N, aif = sif/N, atot = ai+af+aif;
        double ei = sqrt((si2/N - ai*ai)/N);
        printf("  %-8s: LO=%.5f nb (ISR=%.5f+/-%.5f, FSR=%.5f, IFI=%.2e) | A_FB=%.5f\n",
               names[sc], atot, ai, ei, af, aif, (sF-sB)/(sF+sB));
    }
    return 0;
}
