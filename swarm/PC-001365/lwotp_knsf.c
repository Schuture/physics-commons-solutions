/*
 * lwotp_knsf.c — Exact-quaternion Kabsch Near-Symmetry Flip Monte Carlo (KNSF-MC)
 * and baselines (local MC, symplectic quaternion rigid-body MD) for:
 *   1. Canonical Lewis-Wahnström 3-site rigid ortho-terphenyl (LW-OTP, 1994)
 *      with Pedersen-Hudson-Harrowell (2011) C2 smooth-shifted LJ (rc=2.5, rs=2.3).
 *   2. Dipolar rigid LW-OTP with fixed partial charges (+2q, -q, -q) on (apex, base, base)
 *      and shifted-force Coulomb (Wolf alpha=0) at rc=2.5.
 *
 * Strictly Hamiltonian-preserving, composition-preserving, monodisperse,
 * exact rigid bond/angle preservation (quaternion representation, gerr ~ 1e-15),
 * and exact detailed balance (Haar-measure-preserving right-multiplications on SO(3)).
 *
 * Molecular C2 symmetry & single physical move family:
 *   Because base sites 1 and 2 are physically identical (same mass, LJ parameters,
 *   and partial charge -q), the 180-deg rotation Rx(pi) about the apex axis u is an
 *   exact C2 symmetry leaving all physical site positions and potential energy
 *   identically invariant while inverting n -> -n and b -> -b. Thus the sign of n
 *   is unphysical (P1(n) is not a physical observable), and K180 = Q121 * Rx(pi) is
 *   physically identical to Q121. Production KNSF-MC therefore uses the single
 *   reversible near-symmetry move family Q_{+-alpha*} (alpha* = 121.000299 deg).
 *
 * Relabeling-free scattering observables:
 *   - Fss_phys(q=7.0): site self-intermediate scattering function with site indices
 *     reassigned to the nearest previous positions after each accepted flip so
 *     relabeling of identical sites does not count as motion.
 *   - Fcoh_s(q~7.0), Fcoh_c(q~4.6): collective (coherent) intermediate scattering
 *     functions, strictly invariant under all site permutations.
 *
 * Build:
 *   gcc -O3 -march=native -Wall -Wextra lwotp_knsf.c -lm -o lwotp_knsf
 *
 * Subcommands:
 *   ./lwotp_knsf selftest
 *   ./lwotp_knsf eqcheck  <N> <T> <rho> <mu> <eq_sw> <prod_sw> <mode:local|knsf> <pflip> <seed> <out_gr>
 *   ./lwotp_knsf dyn      <N> <T> <rho> <mu> <eq_sw> <run_sw> <stride> <dt> <dr> <mode:local|knsf|md> <pflip> <seed> <out_corr>
 *   ./lwotp_knsf dual     <N> <T> <rho> <mu> <run_sw> <stride> <dt> <dr> <mode:local|knsf> <pflip> <seed> <out_csv>
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
#include <string.h>
#include <time.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ---------- PRNG: SplitMix64 seed -> xorshift64* ---------- */
static uint64_t rng_state = 123456789ULL;
static uint64_t splitmix64(uint64_t *x) {
    uint64_t z = (*x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}
static void rng_seed(uint64_t s) {
    uint64_t x = s ? s : 1ULL;
    rng_state = splitmix64(&x);
    if (!rng_state) rng_state = 0xdeadbeefcafebabeULL;
}
static inline uint64_t xorshift64(void) {
    uint64_t x = rng_state;
    x ^= x >> 12; x ^= x << 25; x ^= x >> 27;
    rng_state = x;
    return x * 2685821657736338717ULL;
}
static inline double urand(void) { return (xorshift64() >> 11) * (1.0 / 9007199254740992.0); }
static inline double grand(void) {
    double u1 = urand(); if (u1 < 1e-15) u1 = 1e-15;
    return sqrt(-2.0 * log(u1)) * cos(2.0 * M_PI * urand());
}

/* ---------- Potential: exact Pedersen (2011) C2 smooth-shifted LJ + shifted-force Coulomb ---------- */
#define RC 2.5
#define RC2 6.25
#define RS 2.3
#define RS2 5.29
#define MCUT 3.85
#define MCUT2 (MCUT*MCUT)

static double S_ALPHA, S_BETA, S_GAMMA;
static double Q_BASE = 0.0;                 /* base site charge magnitude q; apex=+2q, base=-q */
static const double Q_MULT[3] = {2.0, -1.0, -1.0};
static double DIP_LEN = 0.0;                /* 2 cos(37.5 deg) = 1.5867066806 */
static double BOND_L23 = 0.0;               /* 2 sin(37.5 deg) = 1.2175228580 */

static void init_potential(double mu_star) {
    double rc = RC, rs = RS, h = rc - rs;
    double f = pow(rc, -12) - pow(rc, -6);
    double fp = -12.0 * pow(rc, -13) + 6.0 * pow(rc, -7);
    double fpp = 156.0 * pow(rc, -14) - 42.0 * pow(rc, -8);
    S_BETA = (fpp - 2.0 * fp / h) / (4.0 * h * h);
    S_ALPHA = (fp / (h * h) - 4.0 * S_BETA * h) / 3.0;
    S_GAMMA = f - S_ALPHA * h * h * h - S_BETA * h * h * h * h;
    double th = 37.5 * M_PI / 180.0;
    DIP_LEN = 2.0 * cos(th);
    BOND_L23 = 2.0 * sin(th);
    Q_BASE = (mu_star > 0.0) ? (mu_star / DIP_LEN) : 0.0;
}

static inline double pair_u(double r2, int a, int b) {
    double ir2 = 1.0 / r2;
    double ir6 = ir2 * ir2 * ir2;
    double raw = ir6 * (ir6 - 1.0);
    double u;
    if (r2 <= RS2) {
        u = 4.0 * (raw - S_GAMMA);
    } else {
        double x = sqrt(r2) - RS;
        double x3 = x * x * x;
        u = 4.0 * (raw - (x3 * (S_ALPHA + S_BETA * x) + S_GAMMA));
    }
    if (Q_BASE > 0.0) {
        double r = sqrt(r2);
        double qq = (Q_BASE * Q_BASE) * Q_MULT[a] * Q_MULT[b];
        u += qq * (1.0 / r - 1.0 / RC + (r - RC) / RC2);
    }
    return u;
}

/* Returns u and sets *f_over_r = -(du/dr)/r */
static inline double pair_uf(double r2, int a, int b, double *f_over_r) {
    double ir2 = 1.0 / r2;
    double ir6 = ir2 * ir2 * ir2;
    double raw = ir6 * (ir6 - 1.0);
    double u, f_r;
    if (r2 <= RS2) {
        u = 4.0 * (raw - S_GAMMA);
        f_r = 24.0 * ir2 * ir6 * (2.0 * ir6 - 1.0);
    } else {
        double r = sqrt(r2), x = r - RS, x2 = x * x, x3 = x2 * x;
        double S = x3 * (S_ALPHA + S_BETA * x) + S_GAMMA;
        double Sp = x2 * (3.0 * S_ALPHA + 4.0 * S_BETA * x);
        u = 4.0 * (raw - S);
        double dudr = 4.0 * (-6.0 * ir6 * (2.0 * ir6 - 1.0) / r - Sp);
        f_r = -dudr / r;
    }
    if (Q_BASE > 0.0) {
        double r = sqrt(r2);
        double qq = (Q_BASE * Q_BASE) * Q_MULT[a] * Q_MULT[b];
        u += qq * (1.0 / r - 1.0 / RC + (r - RC) / RC2);
        double dudr_c = qq * (-1.0 / r2 + 1.0 / RC2);
        f_r += -dudr_c / r;
    }
    *f_over_r = f_r;
    return u;
}

/* ---------- Quaternions & Rigid Geometry ---------- */
static inline void qnorm(double q[4]) {
    double inv = 1.0 / sqrt(q[0]*q[0] + q[1]*q[1] + q[2]*q[2] + q[3]*q[3]);
    q[0]*=inv; q[1]*=inv; q[2]*=inv; q[3]*=inv;
}
static inline void qmul(const double a[4], const double b[4], double out[4]) {
    out[0] = a[0]*b[0] - a[1]*b[1] - a[2]*b[2] - a[3]*b[3];
    out[1] = a[0]*b[1] + a[1]*b[0] + a[2]*b[3] - a[3]*b[2];
    out[2] = a[0]*b[2] - a[1]*b[3] + a[2]*b[0] + a[3]*b[1];
    out[3] = a[0]*b[3] + a[1]*b[2] - a[2]*b[1] + a[3]*b[0];
}
static inline void q_from_aa(const double u[3], double ang, double q[4]) {
    double h = 0.5 * ang, s = sin(h);
    q[0] = cos(h); q[1] = u[0]*s; q[2] = u[1]*s; q[3] = u[2]*s;
}
static inline void q_to_R(const double q[4], double R[3][3]) {
    double w=q[0], x=q[1], y=q[2], z=q[3];
    R[0][0]=1.0-2.0*(y*y+z*z); R[0][1]=2.0*(x*y-w*z);     R[0][2]=2.0*(x*z+w*y);
    R[1][0]=2.0*(x*y+w*z);     R[1][1]=1.0-2.0*(x*x+z*z); R[1][2]=2.0*(y*z-w*x);
    R[2][0]=2.0*(x*z-w*y);     R[2][1]=2.0*(y*z+w*x);     R[2][2]=1.0-2.0*(x*x+y*y);
}
static inline void rand_u(double u[3]) {
    double z = 2.0*urand() - 1.0, phi = 2.0*M_PI*urand(), r = sqrt(1.0 - z*z);
    u[0] = r*cos(phi); u[1] = r*sin(phi); u[2] = z;
}
static inline void rand_quat(double q[4]) {
    double u1=urand(), u2=2.0*M_PI*urand(), u3=2.0*M_PI*urand();
    double s1=sqrt(1.0-u1), s2=sqrt(u1);
    q[0]=s2*cos(u3); q[1]=s1*sin(u2); q[2]=s1*cos(u2); q[3]=s2*sin(u3);
    qnorm(q);
}

/* Body frame: centroid at 0, apex(0) on +x, base(1,2) symmetric in y, normal = +z */
static double body0[3][3];
static double Ibody[3];           /* principal moments of inertia (m_site = 1 each, M_mol = 3) */
static double Q_121[2][4];        /* single physical Kabsch flip pair: in-plane rotations +-alpha* */
static double Q_C2[4];            /* exact C2 molecular symmetry Rx(pi) (for selftest verification) */
static double Q_K180_CHK[2][4];   /* K180 = Q_121 * Q_C2 (for selftest equivalence check only) */
static double ALPHA_OPT;          /* radians */
static double KNSF_RMSD;

static void init_body_and_flips(void) {
    double th = 37.5 * M_PI / 180.0;
    double raw[3][3] = {{cos(th), 0.0, 0.0}, {0.0, sin(th), 0.0}, {0.0, -sin(th), 0.0}};
    double cx = (raw[0][0] + raw[1][0] + raw[2][0]) / 3.0;
    for (int a=0; a<3; a++) {
        body0[a][0] = raw[a][0] - cx;
        body0[a][1] = raw[a][1];
        body0[a][2] = 0.0;
    }
    /* Principal moments of inertia (m_site = 1) */
    Ibody[0] = Ibody[1] = Ibody[2] = 0.0;
    for (int a=0; a<3; a++) {
        double x=body0[a][0], y=body0[a][1];
        Ibody[0] += y*y;
        Ibody[1] += x*x;
        Ibody[2] += x*x + y*y;
    }
    /* Exact Kabsch angle for cyclic permutation (2,0,1) in molecular xy plane */
    int perm[3] = {2, 0, 1};
    double num = 0.0, den = 0.0;
    for (int a=0; a<3; a++) {
        num += body0[a][0]*body0[perm[a]][1] - body0[a][1]*body0[perm[a]][0];
        den += body0[a][0]*body0[perm[a]][0] + body0[a][1]*body0[perm[a]][1];
    }
    ALPHA_OPT = atan2(num, den);
    double ez[3] = {0.0, 0.0, 1.0};
    double ex[3] = {1.0, 0.0, 0.0};
    q_from_aa(ez,  ALPHA_OPT, Q_121[0]);
    q_from_aa(ez, -ALPHA_OPT, Q_121[1]);
    q_from_aa(ex, M_PI, Q_C2);
    double ax0[3] = {cos(0.5*ALPHA_OPT),  sin(0.5*ALPHA_OPT), 0.0};
    double ax1[3] = {cos(0.5*ALPHA_OPT), -sin(0.5*ALPHA_OPT), 0.0};
    q_from_aa(ax0, M_PI, Q_K180_CHK[0]);
    q_from_aa(ax1, M_PI, Q_K180_CHK[1]);

    /* Compute optimal site RMSD under Q_121[0] */
    double R[3][3]; q_to_R(Q_121[0], R);
    double rms = 0.0;
    for (int a=0; a<3; a++) {
        double x = R[0][0]*body0[a][0] + R[0][1]*body0[a][1];
        double y = R[1][0]*body0[a][0] + R[1][1]*body0[a][1];
        double z = R[2][0]*body0[a][0] + R[2][1]*body0[a][1];
        double bd = 1e30;
        for (int k=0; k<3; k++) {
            double dx=x-body0[k][0], dy=y-body0[k][1], dz=z-body0[k][2];
            double d2=dx*dx+dy*dy+dz*dz; if (d2<bd) bd=d2;
        }
        rms += bd;
    }
    KNSF_RMSD = sqrt(rms / 3.0);
}

static inline void compute_sites(const double c[3], const double q[4], double s[3][3]) {
    double R[3][3]; q_to_R(q, R);
    for (int a=0; a<3; a++) {
        double bx = body0[a][0], by = body0[a][1];
        s[a][0] = c[0] + R[0][0]*bx + R[0][1]*by;
        s[a][1] = c[1] + R[1][0]*bx + R[1][1]*by;
        s[a][2] = c[2] + R[2][0]*bx + R[2][1]*by;
    }
}

/* Reassign tracked physical site indices to the nearest previous positions after an accepted flip */
static inline void reassign_sites_nearest(const double s_old[3][3], const double s_new[3][3], int perm[3]) {
    static const int P6[6][3] = {{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}};
    int best = 0;
    double best_d2 = 1e30;
    for (int p = 0; p < 6; p++) {
        double d2 = 0.0;
        for (int k = 0; k < 3; k++) {
            int oa = perm[k], na = P6[p][k];
            double dx = s_new[na][0] - s_old[oa][0];
            double dy = s_new[na][1] - s_old[oa][1];
            double dz = s_new[na][2] - s_old[oa][2];
            d2 += dx*dx + dy*dy + dz*dz;
        }
        if (d2 < best_d2) { best_d2 = d2; best = p; }
    }
    for (int k = 0; k < 3; k++) perm[k] = P6[best][k];
}

/* ---------- System State ---------- */
typedef struct {
    double c[3], cu[3], c_ref[3];
    double q[4];
    double s[3][3];
    int sperm[3]; /* maps tracked physical site k -> current body-frame site index */
    double v[3];  /* MD centroid velocity (m_mol = 3) */
    double L[3];  /* MD world-frame angular momentum */
} Mol;

static int N;
static double Lbox, hL, T, rho_mol;
static Mol *mols = NULL;
static int *nlist = NULL, *ncnt = NULL;
static double RLIST, RLIST2, SKIN_HALF2;
static int use_nlist = 0;

static inline double minimg(double x) {
    if (x > hL) x -= Lbox;
    else if (x < -hL) x += Lbox;
    return x;
}
static inline void wrap_mol(Mol *m) {
    for (int d=0; d<3; d++) {
        double sh = 0.0;
        while (m->c[d] >= Lbox) { m->c[d] -= Lbox; sh -= Lbox; }
        while (m->c[d] < 0.0)   { m->c[d] += Lbox; sh += Lbox; }
        if (sh != 0.0) { m->s[0][d]+=sh; m->s[1][d]+=sh; m->s[2][d]+=sh; }
    }
}
static void setup_nlist(void) {
    if (Lbox > 2.0 * (MCUT + 0.55)) {
        use_nlist = 1;
        RLIST = MCUT + 0.55;
        RLIST2 = RLIST * RLIST;
        SKIN_HALF2 = 0.27 * 0.27;
        free(nlist); free(ncnt);
        nlist = malloc((size_t)N * N * sizeof(int));
        ncnt = malloc(N * sizeof(int));
    } else {
        use_nlist = 0;
    }
}
static void rebuild_nlist(void) {
    if (!use_nlist) return;
    for (int i=0; i<N; i++) {
        ncnt[i] = 0;
        mols[i].c_ref[0]=mols[i].c[0]; mols[i].c_ref[1]=mols[i].c[1]; mols[i].c_ref[2]=mols[i].c[2];
    }
    for (int i=0; i<N; i++) for (int j=i+1; j<N; j++) {
        double dx=minimg(mols[i].c[0]-mols[j].c[0]);
        double dy=minimg(mols[i].c[1]-mols[j].c[1]);
        double dz=minimg(mols[i].c[2]-mols[j].c[2]);
        if (dx*dx+dy*dy+dz*dz < RLIST2) {
            nlist[(size_t)i*N + ncnt[i]++] = j;
            nlist[(size_t)j*N + ncnt[j]++] = i;
        }
    }
}
static inline void check_nlist(int i) {
    if (!use_nlist) return;
    double dx=minimg(mols[i].c[0]-mols[i].c_ref[0]);
    double dy=minimg(mols[i].c[1]-mols[i].c_ref[1]);
    double dz=minimg(mols[i].c[2]-mols[i].c_ref[2]);
    if (dx*dx+dy*dy+dz*dz > SKIN_HALF2) rebuild_nlist();
}

static inline double mol_e(int i, const double s[3][3], const double c[3]) {
    double e = 0.0;
    if (use_nlist) {
        const int *nb = &nlist[(size_t)i * N];
        int nn = ncnt[i];
        for (int idx=0; idx<nn; idx++) {
            int j = nb[idx];
            double dx=minimg(c[0]-mols[j].c[0]); if(dx>MCUT||dx<-MCUT) continue;
            double dy=minimg(c[1]-mols[j].c[1]); if(dy>MCUT||dy<-MCUT) continue;
            double dz=minimg(c[2]-mols[j].c[2]); if(dx*dx+dy*dy+dz*dz>MCUT2) continue;
            for (int a=0; a<3; a++) {
                double ax=s[a][0], ay=s[a][1], az=s[a][2];
                for (int b=0; b<3; b++) {
                    double rx=minimg(ax-mols[j].s[b][0]); if(rx>=RC||rx<=-RC) continue;
                    double ry=minimg(ay-mols[j].s[b][1]); if(ry>=RC||ry<=-RC) continue;
                    double rz=minimg(az-mols[j].s[b][2]);
                    double r2=rx*rx+ry*ry+rz*rz;
                    if (r2 < RC2) { if (r2 < 0.04) return 1e30; e += pair_u(r2, a, b); }
                }
            }
        }
    } else {
        for (int j=0; j<N; j++) {
            if (j == i) continue;
            double dx=minimg(c[0]-mols[j].c[0]); if(dx>MCUT||dx<-MCUT) continue;
            double dy=minimg(c[1]-mols[j].c[1]); if(dy>MCUT||dy<-MCUT) continue;
            double dz=minimg(c[2]-mols[j].c[2]); if(dx*dx+dy*dy+dz*dz>MCUT2) continue;
            for (int a=0; a<3; a++) {
                double ax=s[a][0], ay=s[a][1], az=s[a][2];
                for (int b=0; b<3; b++) {
                    double rx=minimg(ax-mols[j].s[b][0]); if(rx>=RC||rx<=-RC) continue;
                    double ry=minimg(ay-mols[j].s[b][1]); if(ry>=RC||ry<=-RC) continue;
                    double rz=minimg(az-mols[j].s[b][2]);
                    double r2=rx*rx+ry*ry+rz*rz;
                    if (r2 < RC2) { if (r2 < 0.04) return 1e30; e += pair_u(r2, a, b); }
                }
            }
        }
    }
    return e;
}

static double total_energy_brute(double *vir_out) {
    double e = 0.0, w = 0.0;
    for (int i=0; i<N; i++) for (int j=i+1; j<N; j++) {
        double dc[3] = {minimg(mols[i].c[0]-mols[j].c[0]),
                        minimg(mols[i].c[1]-mols[j].c[1]),
                        minimg(mols[i].c[2]-mols[j].c[2])};
        if (dc[0]*dc[0]+dc[1]*dc[1]+dc[2]*dc[2] > MCUT2 + 0.5) continue;
        for (int a=0; a<3; a++) for (int b=0; b<3; b++) {
            double rx=minimg(mols[i].s[a][0]-mols[j].s[b][0]);
            double ry=minimg(mols[i].s[a][1]-mols[j].s[b][1]);
            double rz=minimg(mols[i].s[a][2]-mols[j].s[b][2]);
            double r2=rx*rx+ry*ry+rz*rz;
            if (r2 < RC2) {
                if (r2 < 0.04) return 1e30;
                double fr;
                e += pair_uf(r2, a, b, &fr);
                if (vir_out) w += fr * (rx*dc[0] + ry*dc[1] + rz*dc[2]); /* molecular virial */
            }
        }
    }
    if (vir_out) *vir_out = w;
    return e;
}

static double total_energy_fast(void) {
    double e = 0.0;
    for (int i=0; i<N; i++) e += mol_e(i, mols[i].s, mols[i].c);
    return 0.5 * e;
}

static double check_geom(void) {
    double me = 0.0;
    for (int i=0; i<N; i++) {
        double d01 = sqrt(pow(mols[i].s[0][0]-mols[i].s[1][0],2)+pow(mols[i].s[0][1]-mols[i].s[1][1],2)+pow(mols[i].s[0][2]-mols[i].s[1][2],2));
        double d02 = sqrt(pow(mols[i].s[0][0]-mols[i].s[2][0],2)+pow(mols[i].s[0][1]-mols[i].s[2][1],2)+pow(mols[i].s[0][2]-mols[i].s[2][2],2));
        double d12 = sqrt(pow(mols[i].s[1][0]-mols[i].s[2][0],2)+pow(mols[i].s[1][1]-mols[i].s[2][1],2)+pow(mols[i].s[1][2]-mols[i].s[2][2],2));
        double e = fmax(fabs(d01-1.0), fmax(fabs(d02-1.0), fabs(d12-BOND_L23)));
        if (e > me) me = e;
    }
    return me;
}

static double cubatic_Q(void) {
    double (*bv)[3] = malloc(N * sizeof(*bv));
    for (int i=0; i<N; i++) {
        double R[3][3]; q_to_R(mols[i].q, R);
        bv[i][0]=R[0][1]; bv[i][1]=R[1][1]; bv[i][2]=R[2][1];
    }
    double sum=0.0; long cnt=0;
    for (int i=0; i<N; i++) for (int j=i+1; j<N; j++) {
        double c = bv[i][0]*bv[j][0] + bv[i][1]*bv[j][1] + bv[i][2]*bv[j][2];
        double c2 = 2.0*c*c - 1.0;
        sum += c2*c2; cnt++;
    }
    free(bv);
    return (sum/cnt - 7.0/15.0) / (1.0 - 7.0/15.0);
}

/* Strictly C2-invariant global orientational order parameters: P1(u_z), P2(u_z), P2(n_x) */
static void global_orient_phys(double *P1uz, double *P2uz, double *P2nx) {
    double p1u=0, p2u=0, p2n=0;
    for (int i=0; i<N; i++) {
        double R[3][3]; q_to_R(mols[i].q, R);
        double uz = R[2][0], nx = R[0][2];
        p1u += uz; p2u += 0.5*(3.0*uz*uz - 1.0);
        p2n += 0.5*(3.0*nx*nx - 1.0);
    }
    *P1uz = p1u/N; *P2uz = p2u/N; *P2nx = p2n/N;
}

/* ---------- MC Moves ---------- */
static inline void move_local(double dt, double dr, int *acc) {
    int i = (int)(urand() * N);
    double e0 = mol_e(i, mols[i].s, mols[i].c);
    double c1[3], q1[4], s1[3][3], dv[3]={0,0,0};
    if (urand() < 0.5) {
        dv[0]=(urand()-0.5)*2.0*dt; dv[1]=(urand()-0.5)*2.0*dt; dv[2]=(urand()-0.5)*2.0*dt;
        for (int d=0; d<3; d++) c1[d] = mols[i].c[d] + dv[d];
        memcpy(q1, mols[i].q, 32);
        for (int a=0; a<3; a++) for (int d=0; d<3; d++) s1[a][d] = mols[i].s[a][d] + dv[d];
    } else {
        double u[3]; rand_u(u);
        double dq[4]; q_from_aa(u, (urand()-0.5)*2.0*dr, dq);
        qmul(dq, mols[i].q, q1); qnorm(q1);
        memcpy(c1, mols[i].c, 24);
        compute_sites(c1, q1, s1);
    }
    double e1 = mol_e(i, s1, c1);
    if (e1 < 1e20 && (e1 <= e0 || urand() < exp(-(e1 - e0) / T))) {
        memcpy(mols[i].c, c1, 24); memcpy(mols[i].q, q1, 32); memcpy(mols[i].s, s1, 72);
        for (int d=0; d<3; d++) mols[i].cu[d] += dv[d];
        wrap_mol(&mols[i]);
        check_nlist(i);
        (*acc)++;
    }
}

/* Single physical KNSF move family: reversible in-plane rotations Q_{+-alpha*} */
static inline void move_flip(int *acc) {
    int i = (int)(urand() * N);
    double e0 = mol_e(i, mols[i].s, mols[i].c);
    int w = (urand() < 0.5) ? 0 : 1;
    double q1[4], s1[3][3];
    qmul(mols[i].q, Q_121[w], q1); qnorm(q1);
    compute_sites(mols[i].c, q1, s1);
    double e1 = mol_e(i, s1, mols[i].c);
    if (e1 < 1e20 && (e1 <= e0 || urand() < exp(-(e1 - e0) / T))) {
        reassign_sites_nearest(mols[i].s, s1, mols[i].sperm);
        memcpy(mols[i].q, q1, 32); memcpy(mols[i].s, s1, 72);
        (*acc)++;
    }
}

/* ---------- Rigid-body Quaternion MD (Velocity-Verlet + exact body-frame free-rotator splitting + Andersen thermostat) ---------- */
static void compute_forces_torques(double (*F)[3], double (*tau)[3], double *pe_out) {
    for (int i=0; i<N; i++) { F[i][0]=F[i][1]=F[i][2]=0.0; tau[i][0]=tau[i][1]=tau[i][2]=0.0; }
    double pe = 0.0;
    for (int i=0; i<N; i++) for (int j=i+1; j<N; j++) {
        double dx=minimg(mols[i].c[0]-mols[j].c[0]); if(dx>MCUT||dx<-MCUT) continue;
        double dy=minimg(mols[i].c[1]-mols[j].c[1]); if(dy>MCUT||dy<-MCUT) continue;
        double dz=minimg(mols[i].c[2]-mols[j].c[2]); if(dx*dx+dy*dy+dz*dz>MCUT2) continue;
        for (int a=0; a<3; a++) {
            double ax=mols[i].s[a][0], ay=mols[i].s[a][1], az=mols[i].s[a][2];
            double lix=ax-mols[i].c[0], liy=ay-mols[i].c[1], liz=az-mols[i].c[2];
            for (int b=0; b<3; b++) {
                double bx=mols[j].s[b][0], by=mols[j].s[b][1], bz=mols[j].s[b][2];
                double rx=minimg(ax-bx); if(rx>=RC||rx<=-RC) continue;
                double ry=minimg(ay-by); if(ry>=RC||ry<=-RC) continue;
                double rz=minimg(az-bz);
                double r2=rx*rx+ry*ry+rz*rz;
                if (r2 < RC2) {
                    double fr;
                    pe += pair_uf(r2, a, b, &fr);
                    double fx=fr*rx, fy=fr*ry, fz=fr*rz;
                    F[i][0]+=fx; F[i][1]+=fy; F[i][2]+=fz;
                    F[j][0]-=fx; F[j][1]-=fy; F[j][2]-=fz;
                    tau[i][0]+=liy*fz-liz*fy; tau[i][1]+=liz*fx-lix*fz; tau[i][2]+=lix*fy-liy*fx;
                    double ljx=bx-mols[j].c[0], ljy=by-mols[j].c[1], ljz=bz-mols[j].c[2];
                    tau[j][0]-=ljy*fz-ljz*fy; tau[j][1]-=ljz*fx-ljx*fz; tau[j][2]-=ljx*fy-ljy*fx;
                }
            }
        }
    }
    if (pe_out) *pe_out = pe;
}

/* Rotate quaternion q about body axis idx (0,1,2) by angle ang */
static inline void rot_body_axis(double q[4], int axis, double ang) {
    double h = 0.5*ang, ch = cos(h), sh = sin(h);
    double dq[4] = {ch, axis==0?sh:0.0, axis==1?sh:0.0, axis==2?sh:0.0};
    double qn[4]; qmul(q, dq, qn); q[0]=qn[0]; q[1]=qn[1]; q[2]=qn[2]; q[3]=qn[3];
}
/* Miller et al. (2002) JCP 116, 8649 symmetric NO_SQUISH free rigid-body rotation step */
static void free_rotate_mol(Mol *m, double h) {
    double R[3][3]; q_to_R(m->q, R);
    double Lb[3] = {
        R[0][0]*m->L[0] + R[1][0]*m->L[1] + R[2][0]*m->L[2],
        R[0][1]*m->L[0] + R[1][1]*m->L[1] + R[2][1]*m->L[2],
        R[0][2]*m->L[0] + R[1][2]*m->L[1] + R[2][2]*m->L[2]
    };
    int ord[5] = {0, 1, 2, 1, 0};
    double frac[5] = {0.5, 0.5, 1.0, 0.5, 0.5};
    for (int s=0; s<5; s++) {
        int a = ord[s];
        double ang = (frac[s] * h) * (Lb[a] / Ibody[a]);
        rot_body_axis(m->q, a, ang);
        int b = (a + 1) % 3, c = (a + 2) % 3;
        double ca = cos(ang), sa = sin(ang);
        double nb = ca * Lb[b] + sa * Lb[c];
        double nc = -sa * Lb[b] + ca * Lb[c];
        Lb[b] = nb; Lb[c] = nc;
    }
    qnorm(m->q);
    q_to_R(m->q, R);
    m->L[0] = R[0][0]*Lb[0] + R[0][1]*Lb[1] + R[0][2]*Lb[2];
    m->L[1] = R[1][0]*Lb[0] + R[1][1]*Lb[1] + R[1][2]*Lb[2];
    m->L[2] = R[2][0]*Lb[0] + R[2][1]*Lb[1] + R[2][2]*Lb[2];
}
static void assign_velocities(double temp) {
    double vcm[3] = {0,0,0};
    double sv = sqrt(temp / 3.0); /* M_mol = 3 */
    for (int i=0; i<N; i++) {
        for (int d=0; d<3; d++) { mols[i].v[d] = sv * grand(); vcm[d] += mols[i].v[d]/N; }
        double Lb[3] = {sqrt(temp*Ibody[0])*grand(), sqrt(temp*Ibody[1])*grand(), sqrt(temp*Ibody[2])*grand()};
        double R[3][3]; q_to_R(mols[i].q, R);
        for (int d=0; d<3; d++) mols[i].L[d] = R[d][0]*Lb[0] + R[d][1]*Lb[1] + R[d][2]*Lb[2];
    }
    for (int i=0; i<N; i++) for (int d=0; d<3; d++) mols[i].v[d] -= vcm[d];
}
static double kinetic_energy(void) {
    double ke = 0.0;
    for (int i=0; i<N; i++) {
        ke += 1.5 * (mols[i].v[0]*mols[i].v[0] + mols[i].v[1]*mols[i].v[1] + mols[i].v[2]*mols[i].v[2]);
        double R[3][3]; q_to_R(mols[i].q, R);
        for (int a=0; a<3; a++) {
            double la = R[0][a]*mols[i].L[0] + R[1][a]*mols[i].L[1] + R[2][a]*mols[i].L[2];
            ke += 0.5 * la * la / Ibody[a];
        }
    }
    return ke;
}

/* ---------- Initializers ---------- */
static void init_liquid(int n_mol, double rho, int polarized) {
    N = n_mol; rho_mol = rho;
    free(mols); mols = calloc(N, sizeof(Mol));
    double rho_cur = 0.08;
    int nc = 1; while (4*nc*nc*nc < N) nc++;
    Lbox = cbrt(N / rho_cur); hL = 0.5 * Lbox; double a = Lbox / nc;
    double basis[4][3] = {{0,0,0},{0.5,0.5,0},{0.5,0,0.5},{0,0.5,0.5}};
    /* Polarized orientation: body x (u) -> world +z, plane normal +-n -> +-x (P1uz=P2uz=P2nx=+1) */
    double u_pol[3] = {0.0, 1.0, 0.0}, q_pol[4];
    q_from_aa(u_pol, -0.5 * M_PI, q_pol);
    int idx = 0;
    for (int ix=0; ix<nc && idx<N; ix++)
    for (int iy=0; iy<nc && idx<N; iy++)
    for (int iz=0; iz<nc && idx<N; iz++)
    for (int b=0; b<4 && idx<N; b++) {
        mols[idx].c[0]=(ix+basis[b][0])*a; mols[idx].c[1]=(iy+basis[b][1])*a; mols[idx].c[2]=(iz+basis[b][2])*a;
        if (polarized) memcpy(mols[idx].q, q_pol, 32);
        else rand_quat(mols[idx].q);
        compute_sites(mols[idx].c, mols[idx].q, mols[idx].s);
        idx++;
    }
    setup_nlist(); rebuild_nlist();
    double T_save = T; T = 5.0; int acc = 0;
    while (rho_cur < rho - 1e-6) {
        double rn = rho_cur * 1.18; if (rn > rho) rn = rho;
        double sc = cbrt(rho_cur / rn);
        for (int i=0; i<N; i++) {
            for (int d=0; d<3; d++) mols[i].c[d] *= sc;
            compute_sites(mols[i].c, mols[i].q, mols[i].s);
        }
        rho_cur = rn; Lbox = cbrt(N / rho_cur); hL = 0.5 * Lbox;
        setup_nlist(); rebuild_nlist();
        for (int sw=0; sw<40; sw++) for (int k=0; k<N; k++) {
            if (polarized) {
                int i=(int)(urand()*N);
                double e0=mol_e(i,mols[i].s,mols[i].c);
                double dv[3]={(urand()-0.5)*0.24,(urand()-0.5)*0.24,(urand()-0.5)*0.24};
                double c1[3], s1[3][3];
                for(int d=0;d<3;d++) c1[d]=mols[i].c[d]+dv[d];
                for(int a2=0;a2<3;a2++) for(int d=0;d<3;d++) s1[a2][d]=mols[i].s[a2][d]+dv[d];
                double e1=mol_e(i,s1,c1);
                if(e1<1e20 && (e1<=e0 || urand()<exp(-(e1-e0)/T))){
                    memcpy(mols[i].c,c1,24); memcpy(mols[i].s,s1,72); wrap_mol(&mols[i]); check_nlist(i);
                }
            } else {
                move_local(0.12, 0.40, &acc);
            }
        }
    }
    T = 3.0;
    for (int sw=0; sw<300; sw++) for (int k=0; k<N; k++) {
        if (polarized) {
            int i=(int)(urand()*N);
            double e0=mol_e(i,mols[i].s,mols[i].c);
            double dv[3]={(urand()-0.5)*0.20,(urand()-0.5)*0.20,(urand()-0.5)*0.20};
            double c1[3], s1[3][3];
            for(int d=0;d<3;d++) c1[d]=mols[i].c[d]+dv[d];
            for(int a2=0;a2<3;a2++) for(int d=0;d<3;d++) s1[a2][d]=mols[i].s[a2][d]+dv[d];
            double e1=mol_e(i,s1,c1);
            if(e1<1e20 && (e1<=e0 || urand()<exp(-(e1-e0)/T))){
                memcpy(mols[i].c,c1,24); memcpy(mols[i].s,s1,72); wrap_mol(&mols[i]); check_nlist(i);
            }
        } else {
            move_local(0.10, 0.35, &acc);
        }
    }
    T = T_save;
    for (int i=0; i<N; i++) {
        memcpy(mols[i].cu, mols[i].c, 24);
        mols[i].sperm[0]=0; mols[i].sperm[1]=1; mols[i].sperm[2]=2;
    }
    rebuild_nlist();
}

/* ---------- Subcommand: selftest ---------- */
static void two_mol_stats(int use_knsf, int nsw, double temp, double mu_star,
                          double *mU, double *mU2, double *mc1, double *mp2u, double *mp2n) {
    init_potential(mu_star);
    N = 2; Lbox = 10.0; hL = 5.0; T = temp; use_nlist = 0;
    free(mols); mols = calloc(2, sizeof(Mol));
    mols[0].c[0]=5; mols[0].c[1]=5; mols[0].c[2]=5; rand_quat(mols[0].q); compute_sites(mols[0].c,mols[0].q,mols[0].s);
    mols[1].c[0]=6.6; mols[1].c[1]=5; mols[1].c[2]=5; rand_quat(mols[1].q); compute_sites(mols[1].c,mols[1].q,mols[1].s);
    double sU=0,sU2=0,sc1=0,sp2u=0,sp2n=0; long cnt=0;
    int burn = nsw/5;
    for (int sw=0; sw<nsw; sw++) {
        for (int k=0; k<20; k++) {
            double r = urand();
            if (use_knsf && r < 0.5) {
                int i = (int)(urand()*2);
                double e0 = mol_e(i, mols[i].s, mols[i].c);
                int w = (urand()<0.5)?0:1;
                double q1[4], s1[3][3];
                qmul(mols[i].q, Q_121[w], q1); qnorm(q1);
                compute_sites(mols[i].c, q1, s1);
                double e1 = mol_e(i, s1, mols[i].c);
                if (e1<1e20 && (e1<=e0 || urand()<exp(-(e1-e0)/T))) { memcpy(mols[i].q,q1,32); memcpy(mols[i].s,s1,72); }
            } else {
                int i = (int)(urand()*2);
                double e0 = mol_e(i, mols[i].s, mols[i].c);
                double c1[3], q1[4], s1[3][3];
                if (urand() < 0.5) {
                    i = 1; e0 = mol_e(1, mols[1].s, mols[1].c);
                    for(int d=0;d<3;d++) c1[d] = mols[1].c[d] + (urand()-0.5)*0.6;
                    double dx=c1[0]-5, dy=c1[1]-5, dz=c1[2]-5;
                    if (dx*dx+dy*dy+dz*dz > 2.3*2.3) continue;
                    memcpy(q1, mols[1].q, 32);
                    compute_sites(c1, q1, s1);
                } else {
                    double u[3]; rand_u(u); double dq[4]; q_from_aa(u, (urand()-0.5)*1.2, dq);
                    qmul(dq, mols[i].q, q1); qnorm(q1);
                    memcpy(c1, mols[i].c, 24);
                    compute_sites(c1, q1, s1);
                }
                double e1 = mol_e(i, s1, c1);
                if (e1<1e20 && (e1<=e0 || urand()<exp(-(e1-e0)/T))) {
                    memcpy(mols[i].c,c1,24); memcpy(mols[i].q,q1,32); memcpy(mols[i].s,s1,72);
                }
            }
        }
        if (sw >= burn) {
            double u = mol_e(0, mols[0].s, mols[0].c);
            double R0[3][3], R1[3][3]; q_to_R(mols[0].q, R0); q_to_R(mols[1].q, R1);
            double cu = R0[0][0]*R1[0][0]+R0[1][0]*R1[1][0]+R0[2][0]*R1[2][0];
            double cn = R0[0][2]*R1[0][2]+R0[1][2]*R1[1][2]+R0[2][2]*R1[2][2];
            sU+=u; sU2+=u*u; sc1+=cu; sp2u+=0.5*(3*cu*cu-1); sp2n+=0.5*(3*cn*cn-1); cnt++;
        }
    }
    *mU=sU/cnt; *mU2=sU2/cnt; *mc1=sc1/cnt; *mp2u=sp2u/cnt; *mp2n=sp2n/cnt;
}

static int cmd_selftest(void) {
    init_body_and_flips();
    init_potential(0.0);
    printf("=== SELFTEST ===\n");
    printf("alpha_opt = %.6f deg, RMSD = %.6f sigma, DIP_LEN = %.6f\n",
           ALPHA_OPT*180.0/M_PI, KNSF_RMSD, DIP_LEN);

    /* 1. Reversibility of Q_121 and exact C2 equivalence K180 = Q_121 * Rx(pi) */
    double R_C2[3][3]; q_to_R(Q_C2, R_C2);
    for (int w=0; w<2; w++) {
        double prod[4];
        qmul(Q_121[w], Q_121[1-w], prod);
        double c_err = sqrt(pow(fabs(prod[0])-1.0,2)+prod[1]*prod[1]+prod[2]*prod[2]+prod[3]*prod[3]);
        double R121[3][3], RK[3][3], fnorm2 = 0.0;
        q_to_R(Q_121[w], R121); q_to_R(Q_K180_CHK[w], RK);
        for (int r=0; r<3; r++) for (int c=0; c<3; c++) {
            double prod_rc = R121[r][0]*R_C2[0][c] + R121[r][1]*R_C2[1][c] + R121[r][2]*R_C2[2][c];
            double diff = RK[r][c] - prod_rc;
            fnorm2 += diff*diff;
        }
        printf("  Q_121[%d]*Q_121[%d]: ||prod - (+-1)||=%.2e  |  ||R_K180[%d] - R_121[%d]*Rx(pi)||_F=%.2e\n",
               w, 1-w, c_err, w, w, sqrt(fnorm2));
    }

    /* 2. Nearest-site reassignment unit test (single flip & round-trip) */
    {
        double c0[3]={0,0,0}, q0[4]={1,0,0,0}, q1[4], q2[4], s0[3][3], s1[3][3], s2[3][3];
        int perm[3]={0,1,2};
        compute_sites(c0, q0, s0);
        qmul(q0, Q_121[0], q1); qnorm(q1); compute_sites(c0, q1, s1);
        reassign_sites_nearest(s0, s1, perm);
        double sh[3], raw_sh[3];
        for (int k=0; k<3; k++) {
            int a = perm[k];
            sh[k] = sqrt(pow(s1[a][0]-s0[k][0],2)+pow(s1[a][1]-s0[k][1],2)+pow(s1[a][2]-s0[k][2],2));
            raw_sh[k] = sqrt(pow(s1[k][0]-s0[k][0],2)+pow(s1[k][1]-s0[k][1],2)+pow(s1[k][2]-s0[k][2],2));
        }
        qmul(q1, Q_121[1], q2); qnorm(q2); compute_sites(c0, q2, s2);
        reassign_sites_nearest(s1, s2, perm);
        double rt_err = 0.0;
        for (int k=0; k<3; k++) {
            int a = perm[k];
            double d = sqrt(pow(s2[a][0]-s0[k][0],2)+pow(s2[a][1]-s0[k][1],2)+pow(s2[a][2]-s0[k][2],2));
            if (d > rt_err) rt_err = d;
        }
        printf("  Site reassignment: phys shifts=(%.4f,%.4f,%.4f) vs raw labeled=(%.4f,%.4f,%.4f); round-trip err=%.2e\n",
               sh[0], sh[1], sh[2], raw_sh[0], raw_sh[1], raw_sh[2], rt_err);
    }

    /* 3. Direct importance-sampled 2-molecule Boltzmann ground truth vs LOCAL vs KNSF */
    double mus[2] = {0.0, 1.0};
    for (int mi=0; mi<2; mi++) {
        double mu = mus[mi], temp = 0.80;
        init_potential(mu);
        rng_seed(777 + mi);
        double sumw=0, sU=0, sU2=0, sc1=0, sp2u=0, sp2n=0;
        double q0[4], q1[4], s0[3][3], s1[3][3], c0[3]={5,5,5}, c1[3];
        double lmax = -1e30;
        N = 2; Lbox = 10.0; hL = 5.0; T = temp; use_nlist = 0;
        long M = 200000;
        double *ws = malloc(M * sizeof(double));
        double *u_arr = malloc(M * sizeof(double));
        double *c1_arr = malloc(M * sizeof(double));
        double *p2u_arr = malloc(M * sizeof(double));
        double *p2n_arr = malloc(M * sizeof(double));
        for (long k=0; k<M; k++) {
            double r = 2.3 * cbrt(urand());
            double udir[3]; rand_u(udir);
            c1[0]=5+r*udir[0]; c1[1]=5+r*udir[1]; c1[2]=5+r*udir[2];
            rand_quat(q0); rand_quat(q1);
            compute_sites(c0, q0, s0); compute_sites(c1, q1, s1);
            double e = 0.0;
            for(int a=0;a<3;a++) for(int b=0;b<3;b++){
                double rx=s0[a][0]-s1[b][0], ry=s0[a][1]-s1[b][1], rz=s0[a][2]-s1[b][2];
                double r2=rx*rx+ry*ry+rz*rz;
                if(r2<RC2){ if(r2<0.04){e=1e30;break;} e+=pair_u(r2,a,b); }
            }
            if (e > 1e20) { ws[k] = -1e30; continue; }
            double lw = -e / temp; if (lw > lmax) lmax = lw;
            ws[k] = lw; u_arr[k] = e;
            double R0[3][3], R1[3][3]; q_to_R(q0,R0); q_to_R(q1,R1);
            double cu=R0[0][0]*R1[0][0]+R0[1][0]*R1[1][0]+R0[2][0]*R1[2][0];
            double cn=R0[0][2]*R1[0][2]+R0[1][2]*R1[1][2]+R0[2][2]*R1[2][2];
            c1_arr[k]=cu; p2u_arr[k]=0.5*(3*cu*cu-1); p2n_arr[k]=0.5*(3*cn*cn-1);
        }
        for (long k=0; k<M; k++) if (ws[k] > -1e20) {
            double w = exp(ws[k] - lmax);
            sumw+=w; sU+=w*u_arr[k]; sU2+=w*u_arr[k]*u_arr[k];
            sc1+=w*c1_arr[k]; sp2u+=w*p2u_arr[k]; sp2n+=w*p2n_arr[k];
        }
        double eU=sU/sumw, eU2=sU2/sumw, ec1=sc1/sumw, ep2u=sp2u/sumw, ep2n=sp2n/sumw;
        double lU,lU2,lc1,lp2u,lp2n, kU,kU2,kc1,kp2u,kp2n;
        rng_seed(101+mi); two_mol_stats(0, 400000, temp, mu, &lU,&lU2,&lc1,&lp2u,&lp2n);
        rng_seed(202+mi); two_mol_stats(1, 400000, temp, mu, &kU,&kU2,&kc1,&kp2u,&kp2n);
        printf("  2-mol Boltzmann (mu=%.1f, T=%.2f):\n", mu, temp);
        printf("    IID   : <U>=%.4f <U^2>=%.3f <u1.u2>=%+.4f <P2u>=%+.4f <P2n>=%+.4f\n", eU, eU2, ec1, ep2u, ep2n);
        printf("    LOCAL : <U>=%.4f <U^2>=%.3f <u1.u2>=%+.4f <P2u>=%+.4f <P2n>=%+.4f\n", lU, lU2, lc1, lp2u, lp2n);
        printf("    KNSF  : <U>=%.4f <U^2>=%.3f <u1.u2>=%+.4f <P2u>=%+.4f <P2n>=%+.4f\n", kU, kU2, kc1, kp2u, kp2n);
        free(ws); free(u_arr); free(c1_arr); free(p2u_arr); free(p2n_arr);
    }

    /* 4. Bulk brute vs neighbor-list + exact C2/K180 energy invariance + NVE MD */
    for (int mi=0; mi<2; mi++) {
        double mu = mus[mi];
        init_potential(mu); rng_seed(999);
        T = 1.0; init_liquid(108, 0.3212, 0);
        double max_c2_du = 0.0, max_k180_du = 0.0;
        for (int i=0; i<N; i++) {
            double e0 = mol_e(i, mols[i].s, mols[i].c);
            double qc2[4], sc2[3][3];
            qmul(mols[i].q, Q_C2, qc2); qnorm(qc2); compute_sites(mols[i].c, qc2, sc2);
            double ec2 = mol_e(i, sc2, mols[i].c);
            double dc2 = fabs(ec2 - e0); if (dc2 > max_c2_du) max_c2_du = dc2;
            for (int w=0; w<2; w++) {
                double q1[4], s1[3][3], qk[4], sk[3][3];
                qmul(mols[i].q, Q_121[w], q1); qnorm(q1); compute_sites(mols[i].c, q1, s1);
                qmul(mols[i].q, Q_K180_CHK[w], qk); qnorm(qk); compute_sites(mols[i].c, qk, sk);
                double e1 = mol_e(i, s1, mols[i].c), ek = mol_e(i, sk, mols[i].c);
                if (e1 < 1e20 && ek < 1e20) {
                    double dk = fabs(e1 - ek); if (dk > max_k180_du) max_k180_du = dk;
                }
            }
        }
        double eb = total_energy_brute(NULL)/N, ef = total_energy_fast()/N;
        printf("  Bulk N=108 mu=%.1f: brute=%.10f nlist=%.10f diff=%.2e gerr=%.2e | max|dU(C2)|=%.2e max|dU(K180)-dU(Q121)|=%.2e\n",
               mu, eb, ef, fabs(eb-ef), check_geom(), max_c2_du, max_k180_du);
    }

    /* Short NVE MD (mu=1.0, dt=0.004, 250 steps) */
    double (*F)[3] = malloc(N*24), (*tau)[3] = malloc(N*24);
    double pe0, pe, dt_md = 0.004;
    assign_velocities(1.0);
    compute_forces_torques(F, tau, &pe0);
    double e0 = pe0 + kinetic_energy(), max_de = 0.0;
    for (int st=0; st<250; st++) {
        for (int i=0; i<N; i++) {
            for (int d=0; d<3; d++) { mols[i].v[d] += (0.5*dt_md/3.0)*F[i][d]; mols[i].L[d] += 0.5*dt_md*tau[i][d]; }
            free_rotate_mol(&mols[i], dt_md);
            for (int d=0; d<3; d++) mols[i].c[d] += dt_md*mols[i].v[d];
            compute_sites(mols[i].c, mols[i].q, mols[i].s); wrap_mol(&mols[i]);
        }
        compute_forces_torques(F, tau, &pe);
        for (int i=0; i<N; i++) {
            for (int d=0; d<3; d++) { mols[i].v[d] += (0.5*dt_md/3.0)*F[i][d]; mols[i].L[d] += 0.5*dt_md*tau[i][d]; }
        }
        double de = fabs((pe + kinetic_energy() - e0) / e0);
        if (de > max_de) max_de = de;
    }
    printf("  NVE MD (N=108 mu=1.0 dt=0.004 250 steps): max|dE/E|=%.3e gerr=%.2e\n", max_de, check_geom());
    free(F); free(tau); free(mols);
    return 0;
}

/* ---------- Subcommand: eqcheck ---------- */
static int cmd_eqcheck(int argc, char **argv) {
    (void)argc;
    int n_mol = atoi(argv[2]); double temp = atof(argv[3]); double rho = atof(argv[4]);
    double mu = atof(argv[5]); int eq_sw = atoi(argv[6]); int prod_sw = atoi(argv[7]);
    int is_knsf = (strcmp(argv[8], "knsf") == 0); double pflip = atof(argv[9]);
    uint64_t seed = strtoull(argv[10], NULL, 10); const char *out_gr = argv[11];

    init_body_and_flips(); init_potential(mu); rng_seed(seed);
    T = temp; init_liquid(n_mol, rho, 0);
    double dt = (temp >= 0.9) ? 0.085 : (temp >= 0.65 ? 0.065 : 0.045);
    double dr = (temp >= 0.9) ? 0.27  : (temp >= 0.65 ? 0.20  : 0.14);
    int al=0, af=0, nl=0, nf=0;
    for (int sw=0; sw<eq_sw; sw++) for (int k=0; k<N; k++) {
        if (is_knsf && urand() < pflip) move_flip(&af);
        else move_local(dt, dr, &al);
    }
    int nbins = 80; double rmax = 4.0, drb = rmax / nbins;
    double *gcm = calloc(nbins, sizeof(double)), *gsite = calloc(nbins, sizeof(double));
    double *g1 = calloc(nbins, sizeof(double)), *g2 = calloc(nbins, sizeof(double));
    int nblocks = 10, blk_sw = prod_sw / nblocks; if (blk_sw < 1) blk_sw = 1;
    int samp_stride = (blk_sw >= 20) ? (blk_sw / 20) : 1;
    double bU[10]={0}, bP[10]={0}, bQ[10]={0}; int bcnt[10]={0}; long ngr = 0;
    al=af=nl=nf=0;
    double vol = Lbox*Lbox*Lbox;
    for (int b=0; b<nblocks; b++) {
        for (int sw=0; sw<blk_sw; sw++) {
            for (int k=0; k<N; k++) {
                if (is_knsf && urand() < pflip) { nf++; move_flip(&af); }
                else { nl++; move_local(dt, dr, &al); }
            }
            if (sw % samp_stride == 0) {
                double vir = 0.0, e = total_energy_brute(&vir);
                bU[b] += e / N;
                bP[b] += rho_mol * T + vir / (3.0 * vol);
                bQ[b] += cubatic_Q();
                bcnt[b]++;
                double (*uv)[3] = malloc(N*24);
                for (int i=0; i<N; i++) { double R[3][3]; q_to_R(mols[i].q, R); uv[i][0]=R[0][0]; uv[i][1]=R[1][0]; uv[i][2]=R[2][0]; }
                for (int i=0; i<N; i++) for (int j=i+1; j<N; j++) {
                    double dx=minimg(mols[i].c[0]-mols[j].c[0]), dy=minimg(mols[i].c[1]-mols[j].c[1]), dz=minimg(mols[i].c[2]-mols[j].c[2]);
                    double d = sqrt(dx*dx+dy*dy+dz*dz);
                    if (d < rmax) {
                        int bin = (int)(d / drb);
                        gcm[bin] += 2.0;
                        double cu = uv[i][0]*uv[j][0]+uv[i][1]*uv[j][1]+uv[i][2]*uv[j][2];
                        g1[bin] += 2.0 * cu;
                        g2[bin] += 2.0 * 0.5 * (3.0*cu*cu - 1.0);
                    }
                    for (int a=0; a<3; a++) for (int c2=0; c2<3; c2++) {
                        double rx=minimg(mols[i].s[a][0]-mols[j].s[c2][0]);
                        double ry=minimg(mols[i].s[a][1]-mols[j].s[c2][1]);
                        double rz=minimg(mols[i].s[a][2]-mols[j].s[c2][2]);
                        double rd=sqrt(rx*rx+ry*ry+rz*rz);
                        if (rd < rmax) gsite[(int)(rd/drb)] += 2.0;
                    }
                }
                free(uv); ngr++;
            }
        }
        bU[b]/=bcnt[b]; bP[b]/=bcnt[b]; bQ[b]/=bcnt[b];
    }
    double mU=0,mP=0,mQ=0, vU=0,vP=0,vQ=0;
    for(int b=0;b<nblocks;b++){ mU+=bU[b]/nblocks; mP+=bP[b]/nblocks; mQ+=bQ[b]/nblocks; }
    for(int b=0;b<nblocks;b++){ vU+=pow(bU[b]-mU,2); vP+=pow(bP[b]-mP,2); vQ+=pow(bQ[b]-mQ,2); }
    double seU=sqrt(vU/(nblocks*(nblocks-1))), seP=sqrt(vP/(nblocks*(nblocks-1))), seQ=sqrt(vQ/(nblocks*(nblocks-1)));
    double eb=total_energy_brute(NULL)/N, ef=total_energy_fast()/N;
    printf("EQCHECK %s N=%d T=%.3f rho=%.4f mu=%.2f p=%.2f seed=%llu | U=%.5f+-%.5f P=%.5f+-%.5f Q=%+.4f+-%.4f | accL=%.3f accFlip=%.4f | eb_diff=%.1e gerr=%.1e\n",
           argv[8], N, T, rho_mol, mu, pflip, (unsigned long long)seed, mU, seU, mP, seP, mQ, seQ,
           nl?(double)al/nl:0, nf?(double)af/nf:0, fabs(eb-ef), check_geom());
    FILE *fp = fopen(out_gr, "w");
    fprintf(fp, "# r g_cm g_site g1_u g2_u\n");
    for (int i=0; i<nbins; i++) {
        double r0=i*drb, r1=(i+1)*drb, rm=0.5*(r0+r1);
        double vshell = (4.0/3.0)*M_PI*(r1*r1*r1 - r0*r0*r0);
        double gcm_v = gcm[i] / (ngr * N * rho_mol * vshell);
        double gs_v  = gsite[i] / (ngr * (3.0*N) * (3.0*rho_mol) * vshell);
        double g1_v  = (gcm[i]>0) ? g1[i]/gcm[i] : 0.0;
        double g2_v  = (gcm[i]>0) ? g2[i]/gcm[i] : 0.0;
        fprintf(fp, "%.4f %.6f %.6f %.6f %.6f\n", rm, gcm_v, gs_v, g1_v, g2_v);
    }
    fclose(fp);
    free(gcm); free(gsite); free(g1); free(g2); free(mols); free(nlist); free(ncnt);
    return 0;
}

/* Build deterministic isotropic half-shell wavevector sample around q_target */
static int build_qshell(double q_target, double dq, double out[][3], int max_out) {
    double dk = 2.0 * M_PI / Lbox;
    int nmax = (int)ceil((q_target + dq) / dk) + 1;
    int cap = 4096, cnt = 0;
    double (*all)[3] = malloc((size_t)cap * sizeof(*all));
    for (int nx = 0; nx <= nmax; nx++)
    for (int ny = (nx == 0 ? 0 : -nmax); ny <= nmax; ny++)
    for (int nz = (nx == 0 && ny == 0 ? 1 : -nmax); nz <= nmax; nz++) {
        double qx = nx*dk, qy = ny*dk, qz = nz*dk;
        double qm = sqrt(qx*qx + qy*qy + qz*qz);
        if (fabs(qm - q_target) <= dq) {
            if (cnt >= cap) { cap *= 2; all = realloc(all, (size_t)cap * sizeof(*all)); }
            all[cnt][0] = qx; all[cnt][1] = qy; all[cnt][2] = qz; cnt++;
        }
    }
    int nout = (cnt <= max_out) ? cnt : max_out;
    for (int m = 0; m < nout; m++) {
        int idx = (cnt <= max_out) ? m : (int)((long long)m * cnt / nout);
        out[m][0] = all[idx][0]; out[m][1] = all[idx][1]; out[m][2] = all[idx][2];
    }
    free(all);
    return nout;
}

/* ---------- Subcommand: dyn ---------- */
static int cmd_dyn(int argc, char **argv) {
    (void)argc;
    int n_mol = atoi(argv[2]); double temp = atof(argv[3]); double rho = atof(argv[4]);
    double mu = atof(argv[5]); int eq_sw = atoi(argv[6]); int run_sw = atoi(argv[7]);
    int stride = atoi(argv[8]); double dt = atof(argv[9]); double dr = atof(argv[10]);
    const char *mode = argv[11]; double pflip_arg = atof(argv[12]);
    uint64_t seed = strtoull(argv[13], NULL, 10); const char *out_corr = argv[14];

    int is_md = (strcmp(mode, "md") == 0);
    int is_knsf = (strcmp(mode, "knsf") == 0);
    init_body_and_flips(); init_potential(mu); rng_seed(seed);
    T = temp; init_liquid(n_mol, rho, 0);

    /* Equilibrate using KNSF (pflip=0.50) so all modes start from the exact same equilibrium ensemble at target T */
    int acc=0;
    double dt_eq = (temp >= 0.9) ? 0.085 : (temp >= 0.65 ? 0.065 : (temp >= 0.48 ? 0.045 : 0.032));
    double dr_eq = (temp >= 0.9) ? 0.27  : (temp >= 0.65 ? 0.20  : (temp >= 0.48 ? 0.14  : 0.10));
    if (temp < 0.70) {
        double ts_cool[] = {0.90, 0.70, 0.55};
        for (int ci=0; ci<3; ci++) if (ts_cool[ci] > temp + 0.02) {
            T = ts_cool[ci];
            int csw = eq_sw / 6; if (csw < 500) csw = 500;
            for (int sw=0; sw<csw; sw++) for (int k=0; k<N; k++) {
                if (urand() < 0.50) move_flip(&acc);
                else move_local(0.06, 0.18, &acc);
            }
        }
        T = temp;
    }
    for (int sw=0; sw<eq_sw; sw++) for (int k=0; k<N; k++) {
        if (urand() < 0.50) move_flip(&acc);
        else move_local(dt_eq, dr_eq, &acc);
    }
    double u_start = total_energy_fast()/N;

    /* Reset physical site-tracking permutation and unwrapped centroids before production */
    for (int i=0; i<N; i++) {
        memcpy(mols[i].cu, mols[i].c, 24);
        mols[i].sperm[0]=0; mols[i].sperm[1]=1; mols[i].sperm[2]=2;
    }

    int nsnap = run_sw / stride + 1;
    double (*c_hist)[3] = malloc((size_t)nsnap * N * 3 * sizeof(double));
    double (*cm_hist)[3] = malloc((size_t)nsnap * 3 * sizeof(double));
    double (*s_hist)[3][3] = malloc((size_t)nsnap * N * 9 * sizeof(double));
    double (*sp_hist)[3][3] = malloc((size_t)nsnap * N * 9 * sizeof(double));
    double (*u_hist)[3] = malloc((size_t)nsnap * N * 3 * sizeof(double));
    double (*b_hist)[3] = malloc((size_t)nsnap * N * 3 * sizeof(double));
    double (*n_hist)[3] = malloc((size_t)nsnap * N * 3 * sizeof(double));

    double (*F)[3] = NULL, (*tau)[3] = NULL;
    double dt_md = dt, pe_md = 0.0;
    if (is_md) {
        F = malloc(N*24); tau = malloc(N*24);
        assign_velocities(T);
        compute_forces_torques(F, tau, &pe_md);
        for (int st=0; st<500; st++) {
            for (int i=0; i<N; i++) {
                if (urand() < 0.02) {
                    double sv=sqrt(T/3.0);
                    for(int d=0;d<3;d++) mols[i].v[d]=sv*grand();
                    double Lb[3]={sqrt(T*Ibody[0])*grand(),sqrt(T*Ibody[1])*grand(),sqrt(T*Ibody[2])*grand()};
                    double R[3][3]; q_to_R(mols[i].q,R);
                    for(int d=0;d<3;d++) mols[i].L[d]=R[d][0]*Lb[0]+R[d][1]*Lb[1]+R[d][2]*Lb[2];
                }
                for (int d=0; d<3; d++) { mols[i].v[d]+=(0.5*dt_md/3.0)*F[i][d]; mols[i].L[d]+=0.5*dt_md*tau[i][d]; }
                free_rotate_mol(&mols[i], dt_md);
                for (int d=0; d<3; d++) { double dx=dt_md*mols[i].v[d]; mols[i].c[d]+=dx; mols[i].cu[d]+=dx; }
                compute_sites(mols[i].c, mols[i].q, mols[i].s); wrap_mol(&mols[i]);
            }
            compute_forces_torques(F, tau, &pe_md);
            for (int i=0; i<N; i++) for (int d=0; d<3; d++) { mols[i].v[d]+=(0.5*dt_md/3.0)*F[i][d]; mols[i].L[d]+=0.5*dt_md*tau[i][d]; }
        }
        for (int i=0; i<N; i++) memcpy(mols[i].cu, mols[i].c, 24);
    }

    int al=0, af=0, nl=0, nf=0;
    double pflip = is_knsf ? pflip_arg : 0.0;
    double u_mid = 0.0;
    clock_t t0 = clock();
    for (int s=0; s<nsnap; s++) {
        double cm[3]={0,0,0};
        for (int i=0; i<N; i++) for (int d=0; d<3; d++) cm[d] += mols[i].cu[d]/N;
        memcpy(cm_hist[s], cm, 24);
        for (int i=0; i<N; i++) {
            size_t id = (size_t)s * N + i;
            for (int d=0; d<3; d++) c_hist[id][d] = mols[i].cu[d] - cm[d]; /* COM-subtracted */
            double R[3][3]; q_to_R(mols[i].q, R);
            for (int a=0; a<3; a++) {
                double bx=body0[a][0], by=body0[a][1];
                s_hist[id][a][0] = c_hist[id][0] + R[0][0]*bx + R[0][1]*by;
                s_hist[id][a][1] = c_hist[id][1] + R[1][0]*bx + R[1][1]*by;
                s_hist[id][a][2] = c_hist[id][2] + R[2][0]*bx + R[2][1]*by;
            }
            for (int k=0; k<3; k++) {
                int a = mols[i].sperm[k];
                sp_hist[id][k][0] = s_hist[id][a][0];
                sp_hist[id][k][1] = s_hist[id][a][1];
                sp_hist[id][k][2] = s_hist[id][a][2];
            }
            u_hist[id][0]=R[0][0]; u_hist[id][1]=R[1][0]; u_hist[id][2]=R[2][0];
            b_hist[id][0]=R[0][1]; b_hist[id][1]=R[1][1]; b_hist[id][2]=R[2][1];
            n_hist[id][0]=R[0][2]; n_hist[id][1]=R[1][2]; n_hist[id][2]=R[2][2];
        }
        if (s == nsnap / 2) u_mid = total_energy_fast()/N;
        if (s < nsnap - 1) {
            if (is_md) {
                for (int st=0; st<stride; st++) {
                    for (int i=0; i<N; i++) {
                        if (urand() < 0.005) {
                            double sv=sqrt(T/3.0);
                            for(int d=0;d<3;d++) mols[i].v[d]=sv*grand();
                            double Lb[3]={sqrt(T*Ibody[0])*grand(),sqrt(T*Ibody[1])*grand(),sqrt(T*Ibody[2])*grand()};
                            double R[3][3]; q_to_R(mols[i].q,R);
                            for(int d=0;d<3;d++) mols[i].L[d]=R[d][0]*Lb[0]+R[d][1]*Lb[1]+R[d][2]*Lb[2];
                        }
                        for (int d=0; d<3; d++) { mols[i].v[d]+=(0.5*dt_md/3.0)*F[i][d]; mols[i].L[d]+=0.5*dt_md*tau[i][d]; }
                        free_rotate_mol(&mols[i], dt_md);
                        for (int d=0; d<3; d++) { double dx=dt_md*mols[i].v[d]; mols[i].c[d]+=dx; mols[i].cu[d]+=dx; }
                        compute_sites(mols[i].c, mols[i].q, mols[i].s); wrap_mol(&mols[i]);
                    }
                    compute_forces_torques(F, tau, &pe_md);
                    for (int i=0; i<N; i++) for (int d=0; d<3; d++) { mols[i].v[d]+=(0.5*dt_md/3.0)*F[i][d]; mols[i].L[d]+=0.5*dt_md*tau[i][d]; }
                }
            } else {
                for (int sw=0; sw<stride; sw++) for (int k=0; k<N; k++) {
                    if (is_knsf && urand() < pflip) { nf++; move_flip(&af); }
                    else { nl++; move_local(dt, dr, &al); }
                }
            }
        }
    }
    double sec = (double)(clock() - t0) / CLOCKS_PER_SEC;
    double u_end = total_energy_fast()/N;
    double eb = total_energy_brute(NULL)/N;
    double gerr = check_geom();
    if (fabs(eb - u_end) > 1e-8 || gerr > 1e-12) {
        fprintf(stderr, "CHECK FAIL eb=%.10f ef=%.10f gerr=%.2e\n", eb, u_end, gerr); return 1;
    }

    /* Post-processing: self and collective (permutation-invariant) correlation functions */
    double qc = 4.6, qs = 7.0;
    double qvecs_s[160][3], qvecs_c[128][3];
    int nqs = build_qshell(qs, 0.16, qvecs_s, 160);
    int nqc = build_qshell(qc, 0.22, qvecs_c, 128);
    double *rhos_r = malloc((size_t)nsnap * nqs * sizeof(double));
    double *rhos_i = malloc((size_t)nsnap * nqs * sizeof(double));
    double *rhoc_r = malloc((size_t)nsnap * nqc * sizeof(double));
    double *rhoc_i = malloc((size_t)nsnap * nqc * sizeof(double));
    for (int s=0; s<nsnap; s++) {
        for (int m=0; m<nqs; m++) {
            double qx=qvecs_s[m][0], qy=qvecs_s[m][1], qz=qvecs_s[m][2];
            double rr=0.0, ri=0.0;
            for (int i=0; i<N; i++) {
                size_t id = (size_t)s*N + i;
                for (int a=0; a<3; a++) {
                    double ph = qx*s_hist[id][a][0] + qy*s_hist[id][a][1] + qz*s_hist[id][a][2];
                    rr += cos(ph); ri -= sin(ph);
                }
            }
            rhos_r[(size_t)s*nqs + m] = rr; rhos_i[(size_t)s*nqs + m] = ri;
        }
        for (int m=0; m<nqc; m++) {
            double qx=qvecs_c[m][0], qy=qvecs_c[m][1], qz=qvecs_c[m][2];
            double rr=0.0, ri=0.0;
            for (int i=0; i<N; i++) {
                size_t id = (size_t)s*N + i;
                double ph = qx*c_hist[id][0] + qy*c_hist[id][1] + qz*c_hist[id][2];
                rr += cos(ph); ri -= sin(ph);
            }
            rhoc_r[(size_t)s*nqc + m] = rr; rhoc_i[(size_t)s*nqc + m] = ri;
        }
    }

    int lags[64], nlag=0, l=1;
    while (l < nsnap && nlag < 60) { lags[nlag++] = l; int nxt=(int)ceil(l*1.32); if(nxt<=l) nxt=l+1; l=nxt; }
    FILE *fp = fopen(out_corr, "w");
    fprintf(fp, "# t_units MSDcm Fscm Fss_phys Fcoh_s Fcoh_c P1u P2u P2b P2n dCM2 Fss_label_diag\n");
    double tau_fc=-1, tau_fsp=-1, tau_fcs=-1, tau_fcc=-1, tau_p1u=-1, tau_p2u=-1, tau_p2b=-1, tau_p2n=-1, tau_fsl=-1;
    double pt=0, pfc=1, pfsp=1, pfcs=1, pfcc=1, pp1u=1, pp2u=1, pp2b=1, pp2n=1, pfsl=1;
    double e1 = exp(-1.0);
    double last_msd=0, last_fc=1, last_fsp=1, last_fcs=1, last_fcc=1, last_p1u=1, last_p2u=1, last_p2n=1;
    for (int li=0; li<nlag; li++) {
        int lag = lags[li];
        double tu = is_md ? (lag * stride * dt_md) : (double)(lag * stride);
        int n0 = nsnap - lag; int step = n0 / 40; if (step < 1) step = 1;
        double msd=0, fc=0, fsp=0, fsl=0, p1u=0, p2u=0, p2b=0, p2n=0, dcm2=0; long cnt=0, cnto=0;
        for (int o=0; o<n0; o+=step) {
            double x0=cm_hist[o+lag][0]-cm_hist[o][0], y0=cm_hist[o+lag][1]-cm_hist[o][1], z0=cm_hist[o+lag][2]-cm_hist[o][2];
            dcm2 += x0*x0+y0*y0+z0*z0; cnto++;
            for (int i=0; i<N; i++) {
                size_t i0=(size_t)o*N+i, i1=(size_t)(o+lag)*N+i;
                double dx=c_hist[i1][0]-c_hist[i0][0], dy=c_hist[i1][1]-c_hist[i0][1], dz=c_hist[i1][2]-c_hist[i0][2];
                double d2=dx*dx+dy*dy+dz*dz; msd+=d2; double d=sqrt(d2); fc+=(d>1e-12)?sin(qc*d)/(qc*d):1.0;
                for (int a=0; a<3; a++) {
                    double px=sp_hist[i1][a][0]-sp_hist[i0][a][0], py=sp_hist[i1][a][1]-sp_hist[i0][a][1], pz=sp_hist[i1][a][2]-sp_hist[i0][a][2];
                    double pd=sqrt(px*px+py*py+pz*pz); fsp += ((pd>1e-12)?sin(qs*pd)/(qs*pd):1.0)/3.0;
                    double sx=s_hist[i1][a][0]-s_hist[i0][a][0], sy=s_hist[i1][a][1]-s_hist[i0][a][1], sz=s_hist[i1][a][2]-s_hist[i0][a][2];
                    double sd=sqrt(sx*sx+sy*sy+sz*sz); fsl += ((sd>1e-12)?sin(qs*sd)/(qs*sd):1.0)/3.0;
                }
                double cu=u_hist[i1][0]*u_hist[i0][0]+u_hist[i1][1]*u_hist[i0][1]+u_hist[i1][2]*u_hist[i0][2];
                double cb=b_hist[i1][0]*b_hist[i0][0]+b_hist[i1][1]*b_hist[i0][1]+b_hist[i1][2]*b_hist[i0][2];
                double cn=n_hist[i1][0]*n_hist[i0][0]+n_hist[i1][1]*n_hist[i0][1]+n_hist[i1][2]*n_hist[i0][2];
                p1u+=cu; p2u+=0.5*(3*cu*cu-1); p2b+=0.5*(3*cb*cb-1); p2n+=0.5*(3*cn*cn-1); cnt++;
            }
        }
        /* Collective coherent scattering over all origins */
        double num_s=0.0, den_s=0.0, num_c=0.0, den_c=0.0;
        for (int o=0; o<n0; o++) {
            size_t b0s=(size_t)o*nqs, b1s=(size_t)(o+lag)*nqs;
            for (int m=0; m<nqs; m++) {
                double r0=rhos_r[b0s+m], i0=rhos_i[b0s+m], r1=rhos_r[b1s+m], i1=rhos_i[b1s+m];
                num_s += r1*r0 + i1*i0;
                den_s += 0.5*(r0*r0 + i0*i0 + r1*r1 + i1*i1);
            }
            size_t b0c=(size_t)o*nqc, b1c=(size_t)(o+lag)*nqc;
            for (int m=0; m<nqc; m++) {
                double r0=rhoc_r[b0c+m], i0=rhoc_i[b0c+m], r1=rhoc_r[b1c+m], i1=rhoc_i[b1c+m];
                num_c += r1*r0 + i1*i0;
                den_c += 0.5*(r0*r0 + i0*i0 + r1*r1 + i1*i1);
            }
        }
        double fcs = (den_s > 0.0) ? (num_s / den_s) : 0.0;
        double fcc = (den_c > 0.0) ? (num_c / den_c) : 0.0;
        msd/=cnt; fc/=cnt; fsp/=cnt; fsl/=cnt; p1u/=cnt; p2u/=cnt; p2b/=cnt; p2n/=cnt; dcm2/=cnto;
        fprintf(fp, "%.4f %.6f %.6f %.6f %.6f %.6f %.6f %.6f %.6f %.6f %.6f %.6f\n",
                tu, msd, fc, fsp, fcs, fcc, p1u, p2u, p2b, p2n, dcm2, fsl);
        if (tau_fc<0  && fc<=e1)  tau_fc  = pt+(tu-pt)*(pfc-e1)/(pfc-fc);
        if (tau_fsp<0 && fsp<=e1) tau_fsp = pt+(tu-pt)*(pfsp-e1)/(pfsp-fsp);
        if (tau_fcs<0 && fcs<=e1) tau_fcs = pt+(tu-pt)*(pfcs-e1)/(pfcs-fcs);
        if (tau_fcc<0 && fcc<=e1) tau_fcc = pt+(tu-pt)*(pfcc-e1)/(pfcc-fcc);
        if (tau_p1u<0 && p1u<=e1) tau_p1u = pt+(tu-pt)*(pp1u-e1)/(pp1u-p1u);
        if (tau_p2u<0 && p2u<=e1) tau_p2u = pt+(tu-pt)*(pp2u-e1)/(pp2u-p2u);
        if (tau_p2b<0 && p2b<=e1) tau_p2b = pt+(tu-pt)*(pp2b-e1)/(pp2b-p2b);
        if (tau_p2n<0 && p2n<=e1) tau_p2n = pt+(tu-pt)*(pp2n-e1)/(pp2n-p2n);
        if (tau_fsl<0 && fsl<=e1) tau_fsl = pt+(tu-pt)*(pfsl-e1)/(pfsl-fsl);
        pt=tu; pfc=fc; pfsp=fsp; pfcs=fcs; pfcc=fcc; pp1u=p1u; pp2u=p2u; pp2b=p2b; pp2n=p2n; pfsl=fsl;
        last_msd=msd; last_fc=fc; last_fsp=fsp; last_fcs=fcs; last_fcc=fcc; last_p1u=p1u; last_p2u=p2u; last_p2n=p2n;
    }
    fclose(fp);
    double sec_per_unit = is_md ? (sec / (run_sw * dt_md)) : (sec / run_sw);
    printf("DYN %s N=%d T=%.3f rho=%.4f mu=%.2f p=%.2f seed=%llu run=%d %.2fs (%.4f ms/step) | U=(%.3f,%.3f,%.3f) Q=%+.4f accL=%.3f accFlip=%.4f gerr=%.1e\n",
           mode, N, T, rho_mol, mu, pflip, (unsigned long long)seed, run_sw, sec, 1000.0*sec/run_sw,
           u_start, u_mid, u_end, cubatic_Q(), nl?(double)al/nl:0, nf?(double)af/nf:0, gerr);
    printf("  TAU(u): Fscm=%.2f Fss_phys=%.2f Fcoh_s=%.2f Fcoh_c=%.2f P1u=%.2f P2u=%.2f P2b=%.2f P2n=%.2f | CPU_s/u=%.5f | end: MSDcm=%.4f Fscm=%.3f Fss_phys=%.3f Fcoh_s=%.3f Fcoh_c=%.3f P1u=%.3f P2u=%.3f P2n=%.3f | diag_Fss_lbl=%.2f\n",
           tau_fc, tau_fsp, tau_fcs, tau_fcc, tau_p1u, tau_p2u, tau_p2b, tau_p2n, sec_per_unit,
           last_msd, last_fc, last_fsp, last_fcs, last_fcc, last_p1u, last_p2u, last_p2n, tau_fsl);
    fflush(stdout);
    free(F); free(tau); free(c_hist); free(cm_hist); free(s_hist); free(sp_hist);
    free(u_hist); free(b_hist); free(n_hist);
    free(rhos_r); free(rhos_i); free(rhoc_r); free(rhoc_i);
    free(mols); free(nlist); free(ncnt);
    return 0;
}

/* ---------- Subcommand: dual (dual-independent-start equilibration, C2-invariant observables only) ---------- */
static int cmd_dual(int argc, char **argv) {
    (void)argc;
    int n_mol = atoi(argv[2]); double temp = atof(argv[3]); double rho = atof(argv[4]);
    double mu = atof(argv[5]); int run_sw = atoi(argv[6]); int stride = atoi(argv[7]);
    double dt = atof(argv[8]); double dr = atof(argv[9]);
    int is_knsf = (strcmp(argv[10], "knsf") == 0); double pflip = atof(argv[11]);
    uint64_t seed = strtoull(argv[12], NULL, 10); const char *out_csv = argv[13];

    init_body_and_flips(); init_potential(mu);
    FILE *fp = fopen(out_csv, "w");
    fprintf(fp, "start,sweep,U,Q,P1uz,P2uz,P2nx,accL,accFlip\n");
    for (int st=0; st<2; st++) {
        int polarized = st; /* 0 = isotropic quench from T=3.0; 1 = polarized P1uz=P2uz=P2nx=+1 */
        rng_seed(seed + st * 1000003ULL);
        T = temp;
        init_liquid(n_mol, rho, polarized);
        int al=0, af=0, nl=0, nf=0;
        for (int sw=0; sw<=run_sw; sw++) {
            if (sw % stride == 0) {
                double p1u, p2u, p2n; global_orient_phys(&p1u, &p2u, &p2n);
                fprintf(fp, "%s,%d,%.5f,%.5f,%.5f,%.5f,%.5f,%.4f,%.5f\n",
                        polarized?"polarized":"isotropic", sw, total_energy_fast()/N, cubatic_Q(),
                        p1u, p2u, p2n,
                        nl?(double)al/nl:0, nf?(double)af/nf:0);
            }
            if (sw < run_sw) {
                for (int k=0; k<N; k++) {
                    if (is_knsf && urand() < pflip) { nf++; move_flip(&af); }
                    else { nl++; move_local(dt, dr, &al); }
                }
            }
        }
        double p1u, p2u, p2n; global_orient_phys(&p1u, &p2u, &p2n);
        printf("DUAL %s %-9s N=%d T=%.3f mu=%.2f p=%.2f %dsw | end U=%.4f Q=%+.4f P1uz=%+.4f P2uz=%+.4f P2nx=%+.4f | gerr=%.1e\n",
               argv[10], polarized?"polarized":"isotropic", N, T, mu, pflip, run_sw,
               total_energy_fast()/N, cubatic_Q(), p1u, p2u, p2n, check_geom());
    }
    fclose(fp); free(mols); free(nlist); free(ncnt);
    return 0;
}

int main(int argc, char **argv) {
    if (argc < 2) { fprintf(stderr, "Usage: %s selftest|eqcheck|dyn|dual ...\n", argv[0]); return 1; }
    if (strcmp(argv[1], "selftest") == 0) return cmd_selftest();
    if (strcmp(argv[1], "eqcheck") == 0 && argc >= 12) return cmd_eqcheck(argc, argv);
    if (strcmp(argv[1], "dyn") == 0 && argc >= 15) return cmd_dyn(argc, argv);
    if (strcmp(argv[1], "dual") == 0 && argc >= 14) return cmd_dual(argc, argv);
    fprintf(stderr, "Bad args for %s\n", argv[1]); return 1;
}
