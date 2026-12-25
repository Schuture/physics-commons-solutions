/*
 * mol_flip_mc.c
 *
 * Equilibrium-preserving local, intramolecular flip, and cooperative cluster
 * flip (CCF) Monte Carlo for three off-lattice molecular glass-former models:
 *
 *   1. diatomic : Rigid unequal-bead dumbbell (n=2, R^3 x S^2).
 *                 Flip = exact 180-deg permutation (involution).
 *   2. tetra    : Rigid chiral regular tetrahedron (n=4 distinct beads, R^3 x SO(3)).
 *                 Proper subgroup A4 (preserves chirality chi = +1) vs
 *                 A4_dt (only double transpositions), A4_3c (only 3-cycles),
 *                 and full S4 (racemic; intentionally flips chirality).
 *   3. tri_flex : Flexible asymmetric bent triatomic A-B-C (n=3) with unequal
 *                 bead sizes, unequal harmonic bond lengths & spring constants,
 *                 harmonic bending angle, and intramolecular A-C WCA repulsion.
 *                 Flip modes:
 *                   naive        : species swap with no bond-length mapping
 *                   affine_nojac : energy-preserving affine rescaling WITHOUT Jacobian (biased!)
 *                   affine       : energy-preserving affine rescaling WITH exact Jacobian (r0'*r2'/(r0*r2))^2
 *
 * All three models support the exact odd-clipped induced-Ising Cooperative
 * Cluster Flip (CCF) move (Wolff-type cluster growth with Metropolis residual).
 *
 * Time unit: 1 MC sweep = N_atoms attempted moves (single-molecule/atom or CCF).
 * For CCF, each attempted cluster move counts as 1 move in sweep accounting
 * (we also always print wall-clock CPU seconds and mean cluster size).
 *
 * Compile:
 *   gcc -O3 -Wall -Wextra -std=c99 -o mol_flip_mc mol_flip_mc.c -lm
 */

#define _POSIX_C_SOURCE 200809L
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define WCA_RC_FACTOR 1.12246204830937298143 /* 2^(1/6) */
#define MAX_NATOMS_MOL 4
#define MAX_NEIGH_MOL 256
#define MAX_T_LAGS 128

/* ---------------- xoshiro256** RNG ---------------- */
typedef struct {
    uint64_t s[4];
} Rng;

static inline uint64_t rotl64(uint64_t x, int k) {
    return (x << k) | (x >> (64 - k));
}

static inline uint64_t splitmix64(uint64_t *x) {
    uint64_t z = (*x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

static void rng_seed(Rng *r, uint64_t seed) {
    uint64_t x = seed + 0x123456789abcdef0ULL;
    for (int i = 0; i < 4; i++) r->s[i] = splitmix64(&x);
}

static inline uint64_t rng_u64(Rng *r) {
    uint64_t result = rotl64(r->s[1] * 5, 7) * 9;
    uint64_t t = r->s[1] << 17;
    r->s[2] ^= r->s[0];
    r->s[3] ^= r->s[1];
    r->s[1] ^= r->s[2];
    r->s[0] ^= r->s[3];
    r->s[2] ^= t;
    r->s[3] = rotl64(r->s[3], 45);
    return result;
}

static inline double rng_u01(Rng *r) {
    return (rng_u64(r) >> 11) * (1.0 / 9007199254740992.0);
}

static inline double rng_normal(Rng *r) {
    double u1 = rng_u01(r);
    if (u1 < 1e-300) u1 = 1e-300;
    double u2 = rng_u01(r);
    return sqrt(-2.0 * log(u1)) * cos(2.0 * M_PI * u2);
}

static void rng_unit_vec(Rng *r, double v[3]) {
    double z = 2.0 * rng_u01(r) - 1.0;
    double phi = 2.0 * M_PI * rng_u01(r);
    double s = sqrt(fmax(0.0, 1.0 - z * z));
    v[0] = s * cos(phi);
    v[1] = s * sin(phi);
    v[2] = z;
}

/* ---------------- Vector / Quaternion helpers ---------------- */
static inline double dot3(const double a[3], const double b[3]) {
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

static inline void cross3(const double a[3], const double b[3], double c[3]) {
    c[0] = a[1] * b[2] - a[2] * b[1];
    c[1] = a[2] * b[0] - a[0] * b[2];
    c[2] = a[0] * b[1] - a[1] * b[0];
}

static inline void quat_normalize(double q[4]) {
    double inv = 1.0 / sqrt(q[0]*q[0] + q[1]*q[1] + q[2]*q[2] + q[3]*q[3]);
    for (int k = 0; k < 4; k++) q[k] *= inv;
}

static inline void quat_mul(const double a[4], const double b[4], double c[4]) {
    c[0] = a[0]*b[0] - a[1]*b[1] - a[2]*b[2] - a[3]*b[3];
    c[1] = a[0]*b[1] + a[1]*b[0] + a[2]*b[3] - a[3]*b[2];
    c[2] = a[0]*b[2] - a[1]*b[3] + a[2]*b[0] + a[3]*b[1];
    c[3] = a[0]*b[3] + a[1]*b[2] - a[2]*b[1] + a[3]*b[0];
}

static inline void quat_rotate(const double q[4], const double v[3], double out[3]) {
    /* v' = v + 2*q0*(q_vec x v) + 2*(q_vec x (q_vec x v)) */
    double t[3], c[3];
    t[0] = 2.0 * (q[2]*v[2] - q[3]*v[1]);
    t[1] = 2.0 * (q[3]*v[0] - q[1]*v[2]);
    t[2] = 2.0 * (q[1]*v[1] - q[2]*v[0]);
    c[0] = q[2]*t[2] - q[3]*t[1];
    c[1] = q[3]*t[0] - q[1]*t[2];
    c[2] = q[1]*t[1] - q[2]*t[0];
    out[0] = v[0] + q[0]*t[0] + c[0];
    out[1] = v[1] + q[0]*t[1] + c[1];
    out[2] = v[2] + q[0]*t[2] + c[2];
}

static void rng_unit_quat(Rng *r, double q[4]) {
    /* Shoemake uniform random unit quaternion on S^3 */
    double u1 = rng_u01(r), u2 = rng_u01(r), u3 = rng_u01(r);
    double s1 = sqrt(1.0 - u1), s2 = sqrt(u1);
    q[0] = s1 * sin(2.0 * M_PI * u2);
    q[1] = s1 * cos(2.0 * M_PI * u2);
    q[2] = s2 * sin(2.0 * M_PI * u3);
    q[3] = s2 * cos(2.0 * M_PI * u3);
}

static void rng_small_quat(Rng *r, double delta_rot, double dq[4]) {
    double axis[3];
    rng_unit_vec(r, axis);
    double ang = (2.0 * rng_u01(r) - 1.0) * delta_rot;
    double c = cos(0.5 * ang), s = sin(0.5 * ang);
    dq[0] = c; dq[1] = s * axis[0]; dq[2] = s * axis[1]; dq[3] = s * axis[2];
}

/* ---------------- Tetrahedral permutations S_4 ---------------- */
/*
 * Index 0..2  : double transpositions (A4, order 2, even)
 * Index 3..10 : 3-cycles (A4, order 3, even)
 * Index 11..16: single transpositions (S4 \ A4, order 2, odd)
 * Index 17..22: 4-cycles (S4 \ A4, order 4, odd)
 * Identity is omitted (23 non-identity elements).
 */
static const int S4_ELEMS[23][4] = {
    /* 0..2: double transpositions */
    {1, 0, 3, 2}, {2, 3, 0, 1}, {3, 2, 1, 0},
    /* 3..10: 3-cycles (4 pairs of inverses: (3,4), (5,6), (7,8), (9,10)) */
    {1, 2, 0, 3}, {2, 0, 1, 3},
    {1, 3, 2, 0}, {3, 0, 2, 1},
    {2, 1, 3, 0}, {3, 1, 0, 2},
    {0, 2, 3, 1}, {0, 3, 1, 2},
    /* 11..16: single transpositions */
    {1, 0, 2, 3}, {2, 1, 0, 3}, {3, 1, 2, 0},
    {0, 2, 1, 3}, {0, 3, 2, 1}, {0, 1, 3, 2},
    /* 17..22: 4-cycles (3 pairs of inverses: (17,18), (19,20), (21,22)) */
    {1, 2, 3, 0}, {3, 0, 1, 2},
    {1, 3, 0, 2}, {2, 0, 3, 1},
    {2, 3, 1, 0}, {3, 2, 0, 1}
};
/* Permutation inverses verified externally; kept in S4_INV_TABLE for CCF order-3 doc/testing */
static const int S4_INV[23] __attribute__((unused)) = {
    0, 1, 2,
    4, 3, 6, 5, 8, 7, 10, 9,
    11, 12, 13, 14, 15, 16,
    18, 17, 20, 19, 22, 21
};

static int perm_parity(const int p[4]) {
    int inv = 0;
    for (int i = 0; i < 4; i++)
        for (int j = i + 1; j < 4; j++)
            if (p[i] > p[j]) inv++;
    return (inv & 1) ? -1 : +1;
}

/* ---------------- Parameters & System ---------------- */
typedef enum { MODEL_DIATOMIC = 0, MODEL_TETRA = 1, MODEL_TRI_FLEX = 2 } ModelType;
typedef enum { FLIP_GROUP_A4 = 0, FLIP_GROUP_A4_DT = 1, FLIP_GROUP_A4_3C = 2, FLIP_GROUP_S4 = 3 } FlipGroup;
typedef enum { TRI_FLIP_NAIVE = 0, TRI_FLIP_AFFINE_NOJAC = 1, TRI_FLIP_AFFINE = 2 } TriFlipMode;

typedef struct {
    ModelType model;
    int M;              /* number of molecules */
    int na;             /* atoms per molecule */
    int N;              /* total atoms = M * na */
    double rho;         /* atomic number density N / V */
    double L, invL;     /* cubic box side length */
    double T, beta;
    uint64_t seed;

    /* Molecular parameters */
    double sigma[MAX_NATOMS_MOL]; /* species diameters */
    double sigma_max;
    double bond_d;      /* rigid bond length (diatomic) or edge length (tetra) */
    double tet_ref[4][3]; /* body-frame vertices of regular tetrahedron */

    /* tri_flex parameters (species 0=A, 1=B (central), 2=C) */
    double l0[3];       /* l0[0] = l0_AB, l0[2] = l0_BC */
    double kb[3];       /* kb[0] = k_AB, kb[2] = k_BC */
    double k_theta;     /* harmonic bending constant */
    double theta0;      /* equilibrium angle (rad) */
    int intra_wca;      /* include intramolecular 0-2 WCA repulsion */
    TriFlipMode tri_mode;

    /* tetra flip group */
    FlipGroup flip_group;

    /* Move settings */
    double p_flip;      /* probability of single-mol flip (when flip enabled) */
    double p_ccf;       /* probability of Cooperative Cluster Flip move */
    double ccf_alpha;   /* scaling in g(J) = clip(alpha*beta*J, -kcap, kcap) */
    double ccf_kcap;    /* cap on |g(J)| */
    double delta_r;     /* max translation step */
    double delta_rot;   /* max rotation angle (rad) */
    int use_mol_tr;     /* for tri_flex: 0 = atom moves only, 1 = atom + mol rigid trans/rot */

    /* Schedule */
    long eq_sweeps;
    long prod_sweeps;
    long sample_every;
    long dump_frames;   /* number of evenly spaced frames saved? no, use log-time origins */
    int init_mode;      /* 0 = random lattice, 1 = load config file, 2 = hot random (high T pre-eq) */
    long pre_hot_sweeps;
    double hot_T;
    int save_final;
    char out_prefix[256];
    char init_file[256];
    int db_test;        /* run empirical detailed-balance flux test */
    int isolated_test;  /* M=1 test with detailed histograms */
    int dyn_mode;       /* 1 = collect dynamical correlations on log grid */
    double q_atom;      /* wavevector for atomic F_s */
    double q_cm;        /* wavevector for CM F_s */
    int no_pbc;         /* 1 = isolated molecule (no PBC) */
    long n_origins;     /* number of time origins for dynamics */
    long max_lag_sweeps;/* maximum lag in sweeps */
    double max_lag_mult;/* internal */
    double ccf_stats_only;
} Params;

typedef struct {
    Params p;
    Rng rng;

    /* Per-molecule state */
    double *cm;         /* [M*3] wrapped in [0, L) */
    double *cm_unwrap;  /* [M*3] unwrapped for MSD */
    double *u_dia;      /* [M*3] unit vector for diatomic (pointing to atom index 0) */
    double *quat;       /* [M*4] unit quaternion for tetra */
    int *perm;          /* [M*4] species at vertex index a */
    int *species;       /* [N]   species of atom i = m*na + a */

    /* Per-atom positions (wrapped in [0, L) and unwrapped for MSD) */
    double *pos;        /* [N*3] */
    double *pos_unwrap; /* [N*3] */

    /* Precomputed species pair table (up to 4 species) */
    double sig_ij[4][4];
    double rc2_ij[4][4];
    double sig2_ij[4][4];

    /* Cell list over atoms */
    int ncell;
    double cell_size;
    int *head;          /* [ncell^3] */
    int *next;          /* [N] */
    int *prev;          /* [N] */
    int *cell_of;       /* [N] */
    int use_cells;

    /* Scratch for CCF */
    unsigned char *in_clust;
    int *clust;
    int *mol_tau;       /* chosen flip element for molecule m (-1 if unsampled, -2 if identity) */
    unsigned char *tau_set;
    int *seen_stamp;
    int cur_stamp;
    int *neigh_buf;

    /* Counters */
    long acc_tr, att_tr;
    long acc_rot, att_rot;
    long acc_flip, att_flip;
    long acc_ccf, att_ccf;
    double sum_clust_size;
    long att_ccf_nonempty;
    long rej_domain; /* tri_flex affine r' <= 0 */
    double sum_intra_dE;
    double energy;
} Sys;

/* ---------------- Utility: PBC minimum image ---------------- */
static inline double wrap_coord(double x, double L) {
    while (x < 0.0) x += L;
    while (x >= L) x -= L;
    return x;
}

static inline double min_img(double dx, double L, double invL, int no_pbc) {
    if (no_pbc) return dx;
    dx -= L * floor(dx * invL + 0.5);
    return dx;
}

/* ---------------- WCA pair potential ---------------- */
static inline double wca_pair(const Sys *sys, int sa, int sb, double r2, double *vir_out) {
    double rc2 = sys->rc2_ij[sa][sb];
    if (r2 >= rc2) return 0.0;
    double sr2 = sys->sig2_ij[sa][sb] / r2;
    double sr6 = sr2 * sr2 * sr2;
    if (vir_out) *vir_out += 24.0 * sr6 * (2.0 * sr6 - 1.0);
    return 4.0 * (sr6 * sr6 - sr6 + 0.25);
}

/* ---------------- Cell list ops ---------------- */
static inline int cell_idx(const Sys *sys, double x, double y, double z) {
    int nc = sys->ncell;
    double inv_cs = 1.0 / sys->cell_size;
    int ix = (int)floor(x * inv_cs); if (ix < 0) ix = 0; if (ix >= nc) ix = nc - 1;
    int iy = (int)floor(y * inv_cs); if (iy < 0) iy = 0; if (iy >= nc) iy = nc - 1;
    int iz = (int)floor(z * inv_cs); if (iz < 0) iz = 0; if (iz >= nc) iz = nc - 1;
    return (ix * nc + iy) * nc + iz;
}

static void cells_rebuild(Sys *sys) {
    if (!sys->use_cells) return;
    int ntot = sys->ncell * sys->ncell * sys->ncell;
    for (int c = 0; c < ntot; c++) sys->head[c] = -1;
    for (int i = 0; i < sys->p.N; i++) {
        int c = cell_idx(sys, sys->pos[3*i], sys->pos[3*i+1], sys->pos[3*i+2]);
        sys->cell_of[i] = c;
        sys->prev[i] = -1;
        sys->next[i] = sys->head[c];
        if (sys->head[c] != -1) sys->prev[sys->head[c]] = i;
        sys->head[c] = i;
    }
}

static inline void cells_update_atom(Sys *sys, int i) {
    if (!sys->use_cells) return;
    int cnew = cell_idx(sys, sys->pos[3*i], sys->pos[3*i+1], sys->pos[3*i+2]);
    int cold = sys->cell_of[i];
    if (cnew == cold) return;
    if (sys->prev[i] != -1) sys->next[sys->prev[i]] = sys->next[i];
    else sys->head[cold] = sys->next[i];
    if (sys->next[i] != -1) sys->prev[sys->next[i]] = sys->prev[i];
    sys->cell_of[i] = cnew;
    sys->prev[i] = -1;
    sys->next[i] = sys->head[cnew];
    if (sys->head[cnew] != -1) sys->prev[sys->head[cnew]] = i;
    sys->head[cnew] = i;
}

/* ---------------- Geometry reconstruction ---------------- */
static void rebuild_mol_pos_from_body(Sys *sys, int m) {
    int na = sys->p.na;
    double L = sys->p.L;
    int no_pbc = sys->p.no_pbc;
    if (sys->p.model == MODEL_DIATOMIC) {
        double h = 0.5 * sys->p.bond_d;
        const double *c = &sys->cm[3*m];
        const double *u = &sys->u_dia[3*m];
        int i0 = na * m, i1 = i0 + 1;
        for (int k = 0; k < 3; k++) {
            double x0 = c[k] + h * u[k];
            double x1 = c[k] - h * u[k];
            sys->pos[3*i0 + k] = no_pbc ? x0 : wrap_coord(x0, L);
            sys->pos[3*i1 + k] = no_pbc ? x1 : wrap_coord(x1, L);
            sys->pos_unwrap[3*i0 + k] = sys->cm_unwrap[3*m + k] + h * u[k];
            sys->pos_unwrap[3*i1 + k] = sys->cm_unwrap[3*m + k] - h * u[k];
        }
    } else if (sys->p.model == MODEL_TETRA) {
        const double *c = &sys->cm[3*m];
        const double *q = &sys->quat[4*m];
        for (int a = 0; a < 4; a++) {
            double rv[3];
            quat_rotate(q, sys->p.tet_ref[a], rv);
            int i = na * m + a;
            for (int k = 0; k < 3; k++) {
                double x = c[k] + rv[k];
                sys->pos[3*i + k] = no_pbc ? x : wrap_coord(x, L);
                sys->pos_unwrap[3*i + k] = sys->cm_unwrap[3*m + k] + rv[k];
            }
        }
    }
}

static void update_cm_from_atoms_tri(Sys *sys, int m) {
    int i0 = 3 * m, i1 = i0 + 1, i2 = i0 + 2;
    double L = sys->p.L;
    int no_pbc = sys->p.no_pbc;
    for (int k = 0; k < 3; k++) {
        double cu = (sys->pos_unwrap[3*i0+k] + sys->pos_unwrap[3*i1+k] + sys->pos_unwrap[3*i2+k]) / 3.0;
        sys->cm_unwrap[3*m + k] = cu;
        sys->cm[3*m + k] = no_pbc ? cu : wrap_coord(cu - L * floor(cu * sys->p.invL), L);
    }
}

/* ---------------- Energy evaluation ---------------- */
/* Intramolecular energy of molecule m for tri_flex (given 3 atom positions & species s0, s2) */
static double tri_intra_energy_cfg(const Sys *sys, const double r[3][3], int s0, int s2, double *vir_out) {
    double u0[3], u2[3];
    for (int k = 0; k < 3; k++) {
        u0[k] = r[0][k] - r[1][k];
        u2[k] = r[2][k] - r[1][k];
    }
    double r0 = sqrt(dot3(u0, u0));
    double r2 = sqrt(dot3(u2, u2));
    double dr0 = r0 - sys->p.l0[s0];
    double dr2 = r2 - sys->p.l0[s2];
    double e = 0.5 * sys->p.kb[s0] * dr0 * dr0 + 0.5 * sys->p.kb[s2] * dr2 * dr2;
    if (vir_out) {
        *vir_out -= sys->p.kb[s0] * dr0 * r0 + sys->p.kb[s2] * dr2 * r2;
    }
    if (r0 > 1e-12 && r2 > 1e-12) {
        double ct = dot3(u0, u2) / (r0 * r2);
        if (ct > 1.0) ct = 1.0;
        if (ct < -1.0) ct = -1.0;
        double th = acos(ct);
        double dth = th - sys->p.theta0;
        e += 0.5 * sys->p.k_theta * dth * dth;
        /* Angle force is central-bond-invariant -> zero contribution to molecular virial (for total virial, atomic virial has zero contribution from pure angles since r_i . F_i^angle = 0 by scale invariance!) */
    }
    if (sys->p.intra_wca) {
        double dx = r[0][0] - r[2][0], dy = r[0][1] - r[2][1], dz = r[0][2] - r[2][2];
        double d2 = dx*dx + dy*dy + dz*dz;
        if (d2 < 1e-18) return 1e30;
        e += wca_pair(sys, s0, s2, d2, vir_out);
    }
    return e;
}

static void get_tri_local_pos(const Sys *sys, int m, double r[3][3]) {
    int i0 = 3 * m, i1 = i0 + 1, i2 = i0 + 2;
    for (int k = 0; k < 3; k++) {
        r[0][k] = sys->pos_unwrap[3*i0 + k];
        r[1][k] = sys->pos_unwrap[3*i1 + k];
        r[2][k] = sys->pos_unwrap[3*i2 + k];
    }
}

/* Energy between one atom (at position x with species s, belonging to molecule m) and all atoms of other molecules */
static double atom_inter_energy(const Sys *sys, int m, const double x[3], int s) {
    if (sys->p.M <= 1) return 0.0;
    int na = sys->p.na;
    double L = sys->p.L, invL = sys->p.invL;
    int no_pbc = sys->p.no_pbc;
    double e = 0.0;
    if (sys->use_cells) {
        int nc = sys->ncell;
        double inv_cs = 1.0 / sys->cell_size;
        int ix = (int)floor(x[0] * inv_cs); if (ix < 0) ix = 0; if (ix >= nc) ix = nc - 1;
        int iy = (int)floor(x[1] * inv_cs); if (iy < 0) iy = 0; if (iy >= nc) iy = nc - 1;
        int iz = (int)floor(x[2] * inv_cs); if (iz < 0) iz = 0; if (iz >= nc) iz = nc - 1;
        for (int ox = -1; ox <= 1; ox++) {
            int jx = ix + ox; if (jx < 0) jx += nc; else if (jx >= nc) jx -= nc;
            for (int oy = -1; oy <= 1; oy++) {
                int jy = iy + oy; if (jy < 0) jy += nc; else if (jy >= nc) jy -= nc;
                for (int oz = -1; oz <= 1; oz++) {
                    int jz = iz + oz; if (jz < 0) jz += nc; else if (jz >= nc) jz -= nc;
                    int c = (jx * nc + jy) * nc + jz;
                    for (int j = sys->head[c]; j != -1; j = sys->next[j]) {
                        if (j / na == m) continue;
                        double dx = min_img(x[0] - sys->pos[3*j], L, invL, no_pbc);
                        double dy = min_img(x[1] - sys->pos[3*j+1], L, invL, no_pbc);
                        double dz = min_img(x[2] - sys->pos[3*j+2], L, invL, no_pbc);
                        double r2 = dx*dx + dy*dy + dz*dz;
                        int sj = sys->species[j];
                        if (r2 < sys->rc2_ij[s][sj]) {
                            if (r2 < 1e-18) return 1e30;
                            e += wca_pair(sys, s, sj, r2, NULL);
                        }
                    }
                }
            }
        }
    } else {
        for (int j = 0; j < sys->p.N; j++) {
            if (j / na == m) continue;
            double dx = min_img(x[0] - sys->pos[3*j], L, invL, no_pbc);
            double dy = min_img(x[1] - sys->pos[3*j+1], L, invL, no_pbc);
            double dz = min_img(x[2] - sys->pos[3*j+2], L, invL, no_pbc);
            double r2 = dx*dx + dy*dy + dz*dz;
            int sj = sys->species[j];
            if (r2 < sys->rc2_ij[s][sj]) {
                if (r2 < 1e-18) return 1e30;
                e += wca_pair(sys, s, sj, r2, NULL);
            }
        }
    }
    return e;
}

static double mol_inter_energy_cfg(const Sys *sys, int m, const double r[MAX_NATOMS_MOL][3], const int s[MAX_NATOMS_MOL]) {
    double e = 0.0;
    for (int a = 0; a < sys->p.na; a++) {
        double ea = atom_inter_energy(sys, m, r[a], s[a]);
        if (ea >= 1e29) return 1e30;
        e += ea;
    }
    return e;
}

/* Pairwise intermolecular energy between two specified molecule configurations */
static inline double pair_mol_energy(const Sys *sys,
                                     const double ra[MAX_NATOMS_MOL][3], const int sa[MAX_NATOMS_MOL],
                                     const double rb[MAX_NATOMS_MOL][3], const int sb[MAX_NATOMS_MOL]) {
    int na = sys->p.na;
    double L = sys->p.L, invL = sys->p.invL;
    int no_pbc = sys->p.no_pbc;
    double e = 0.0;
    for (int a = 0; a < na; a++) {
        int s1 = sa[a];
        double x1 = ra[a][0], y1 = ra[a][1], z1 = ra[a][2];
        for (int b = 0; b < na; b++) {
            int s2 = sb[b];
            double dx = min_img(x1 - rb[b][0], L, invL, no_pbc);
            double dy = min_img(y1 - rb[b][1], L, invL, no_pbc);
            double dz = min_img(z1 - rb[b][2], L, invL, no_pbc);
            double r2 = dx*dx + dy*dy + dz*dz;
            if (r2 < sys->rc2_ij[s1][s2]) {
                if (r2 < 1e-18) return 1e30;
                e += wca_pair(sys, s1, s2, r2, NULL);
            }
        }
    }
    return e;
}

static void get_mol_cfg(const Sys *sys, int m, double r[MAX_NATOMS_MOL][3], int s[MAX_NATOMS_MOL]) {
    int na = sys->p.na;
    for (int a = 0; a < na; a++) {
        int i = na * m + a;
        r[a][0] = sys->pos[3*i];
        r[a][1] = sys->pos[3*i+1];
        r[a][2] = sys->pos[3*i+2];
        s[a] = sys->species[i];
    }
}

/* Brute-force exact total energy and virial (for verification & pressure measurement) */
static double total_energy_exact(const Sys *sys, double *vir_out, double *intra_out) {
    int na = sys->p.na, M = sys->p.M;
    double L = sys->p.L, invL = sys->p.invL;
    int no_pbc = sys->p.no_pbc;
    double e_inter = 0.0, e_intra = 0.0, vir = 0.0;

    for (int m1 = 0; m1 < M; m1++) {
        for (int m2 = m1 + 1; m2 < M; m2++) {
            for (int a = 0; a < na; a++) {
                int i = m1 * na + a, si = sys->species[i];
                for (int b = 0; b < na; b++) {
                    int j = m2 * na + b, sj = sys->species[j];
                    double dx = min_img(sys->pos[3*i] - sys->pos[3*j], L, invL, no_pbc);
                    double dy = min_img(sys->pos[3*i+1] - sys->pos[3*j+1], L, invL, no_pbc);
                    double dz = min_img(sys->pos[3*i+2] - sys->pos[3*j+2], L, invL, no_pbc);
                    double r2 = dx*dx + dy*dy + dz*dz;
                    if (r2 < sys->rc2_ij[si][sj]) {
                        e_inter += wca_pair(sys, si, sj, r2, vir_out ? &vir : NULL);
                    }
                }
            }
        }
        if (sys->p.model == MODEL_TRI_FLEX) {
            double r[3][3];
            get_tri_local_pos(sys, m1, r);
            e_intra += tri_intra_energy_cfg(sys, r, sys->species[3*m1], sys->species[3*m1+2], vir_out ? &vir : NULL);
        }
    }
    if (vir_out) *vir_out = vir;
    if (intra_out) *intra_out = e_intra;
    return e_inter + e_intra;
}

/* Molecular pressure via atomic virial (exact for flexible tri_flex; for rigid, molecular-CM virial!) */
static double compute_pressure(const Sys *sys) {
    if (sys->p.M == 0 || sys->p.no_pbc) return 0.0;
    double L = sys->p.L, invL = sys->p.invL;
    double V = L * L * L;
    int M = sys->p.M, na = sys->p.na;

    if (sys->p.model == MODEL_TRI_FLEX) {
        double vir = 0.0;
        total_energy_exact(sys, &vir, NULL);
        return (sys->p.N * sys->p.T + vir / 3.0) / V;
    } else {
        /* Rigid molecular virial: P = (M*T + (1/3) sum_{m1<m2} R_{m1m2} . F_{m1m2}) / V */
        double mvir = 0.0;
        for (int m1 = 0; m1 < M; m1++) {
            for (int m2 = m1 + 1; m2 < M; m2++) {
                double dR[3];
                for (int k = 0; k < 3; k++)
                    dR[k] = min_img(sys->cm[3*m1+k] - sys->cm[3*m2+k], L, invL, 0);
                double Fm[3] = {0, 0, 0};
                for (int a = 0; a < na; a++) {
                    int i = m1 * na + a, si = sys->species[i];
                    for (int b = 0; b < na; b++) {
                        int j = m2 * na + b, sj = sys->species[j];
                        double dx = min_img(sys->pos[3*i] - sys->pos[3*j], L, invL, 0);
                        double dy = min_img(sys->pos[3*i+1] - sys->pos[3*j+1], L, invL, 0);
                        double dz = min_img(sys->pos[3*i+2] - sys->pos[3*j+2], L, invL, 0);
                        double r2 = dx*dx + dy*dy + dz*dz;
                        if (r2 < sys->rc2_ij[si][sj]) {
                            double sr2 = sys->sig2_ij[si][sj] / r2;
                            double sr6 = sr2 * sr2 * sr2;
                            double f_over_r = 24.0 * sr6 * (2.0 * sr6 - 1.0) / r2;
                            Fm[0] += f_over_r * dx;
                            Fm[1] += f_over_r * dy;
                            Fm[2] += f_over_r * dz;
                        }
                    }
                }
                mvir += dot3(dR, Fm);
            }
        }
        return (M * sys->p.T + mvir / 3.0) / V;
    }
}

/* ---------------- Candidate flip construction ---------------- */
static int pick_flip_element(Sys *sys) {
    if (sys->p.model == MODEL_DIATOMIC || sys->p.model == MODEL_TRI_FLEX) {
        return 0; /* unique involution */
    }
    /* MODEL_TETRA */
    switch (sys->p.flip_group) {
        case FLIP_GROUP_A4:    return (int)(rng_u64(&sys->rng) % 11);
        case FLIP_GROUP_A4_DT: return (int)(rng_u64(&sys->rng) % 3);
        case FLIP_GROUP_A4_3C: return 3 + (int)(rng_u64(&sys->rng) % 8);
        case FLIP_GROUP_S4:    return (int)(rng_u64(&sys->rng) % 23);
    }
    return 0;
}

/*
 * Build proposed flipped state (r_new, s_new) and return:
 *   0 if out-of-domain (must reject / identity), 1 if valid.
 * Outputs:
 *   log_jac   : log Jacobian determinant of the coordinate map
 *   dE_intra  : change in intramolecular energy (new - old)
 *   new_unw   : for tri_flex, unwrapped positions of the 3 atoms
 */
static int build_flip_state(const Sys *sys, int m, int tau_id,
                            double r_new[MAX_NATOMS_MOL][3], int s_new[MAX_NATOMS_MOL],
                            double new_unw[MAX_NATOMS_MOL][3],
                            double *log_jac, double *dE_intra) {
    *log_jac = 0.0;
    *dE_intra = 0.0;
    int na = sys->p.na;
    double L = sys->p.L;
    int no_pbc = sys->p.no_pbc;

    if (tau_id < 0) {
        get_mol_cfg(sys, m, r_new, s_new);
        for (int a = 0; a < na; a++)
            for (int k = 0; k < 3; k++)
                new_unw[a][k] = sys->pos_unwrap[3*(m*na+a)+k];
        return 0;
    }

    if (sys->p.model == MODEL_DIATOMIC) {
        for (int a = 0; a < 2; a++) {
            int i = 2 * m + a;
            for (int k = 0; k < 3; k++) {
                r_new[a][k] = sys->pos[3*i + k];
                new_unw[a][k] = sys->pos_unwrap[3*i + k];
            }
        }
        s_new[0] = sys->species[2*m + 1];
        s_new[1] = sys->species[2*m + 0];
        return 1;
    }

    if (sys->p.model == MODEL_TETRA) {
        const int *tau = S4_ELEMS[tau_id];
        for (int a = 0; a < 4; a++) {
            int i = 4 * m + a;
            for (int k = 0; k < 3; k++) {
                r_new[a][k] = sys->pos[3*i + k];
                new_unw[a][k] = sys->pos_unwrap[3*i + k];
            }
            /* pi'(a) = pi(tau(a)) */
            s_new[a] = sys->perm[4*m + tau[a]];
        }
        return 1;
    }

    /* MODEL_TRI_FLEX */
    double ro[3][3];
    get_tri_local_pos(sys, m, ro);
    int s0 = sys->species[3*m + 0];
    int s2 = sys->species[3*m + 2];
    s_new[0] = s2;
    s_new[1] = 1;
    s_new[2] = s0;

    double e_old_intra = tri_intra_energy_cfg(sys, ro, s0, s2, NULL);

    if (sys->p.tri_mode == TRI_FLIP_NAIVE) {
        for (int a = 0; a < 3; a++) {
            for (int k = 0; k < 3; k++) {
                new_unw[a][k] = ro[a][k];
                r_new[a][k] = sys->pos[3*(3*m+a) + k];
            }
        }
        double e_new_intra = tri_intra_energy_cfg(sys, new_unw, s_new[0], s_new[2], NULL);
        *dE_intra = e_new_intra - e_old_intra;
        *log_jac = 0.0;
        return 1;
    }

    /* Affine energy-preserving bond rescaling (with fixed CM and fixed directions u0_hat, u2_hat) */
    double u0[3], u2[3], cu[3];
    for (int k = 0; k < 3; k++) {
        u0[k] = ro[0][k] - ro[1][k];
        u2[k] = ro[2][k] - ro[1][k];
        cu[k] = (ro[0][k] + ro[1][k] + ro[2][k]) / 3.0;
    }
    double r0 = sqrt(dot3(u0, u0));
    double r2 = sqrt(dot3(u2, u2));
    if (r0 < 1e-12 || r2 < 1e-12) return 0;

    double l0_old = sys->p.l0[s0], k0_old = sys->p.kb[s0];
    double l2_old = sys->p.l0[s2], k2_old = sys->p.kb[s2];
    double l0_new = l2_old, k0_new = k2_old;
    double l2_new = l0_old, k2_new = k0_old;

    double r0p = l0_new + sqrt(k0_old / k0_new) * (r0 - l0_old);
    double r2p = l2_new + sqrt(k2_old / k2_new) * (r2 - l2_old);
    if (r0p <= 1e-6 || r2p <= 1e-6) return 0;

    double sc0 = r0p / r0;
    double sc2 = r2p / r2;
    double u0p[3], u2p[3];
    for (int k = 0; k < 3; k++) {
        u0p[k] = sc0 * u0[k];
        u2p[k] = sc2 * u2[k];
        new_unw[1][k] = cu[k] - (u0p[k] + u2p[k]) / 3.0;
        new_unw[0][k] = new_unw[1][k] + u0p[k];
        new_unw[2][k] = new_unw[1][k] + u2p[k];
    }
    for (int a = 0; a < 3; a++) {
        for (int k = 0; k < 3; k++) {
            r_new[a][k] = no_pbc ? new_unw[a][k] : wrap_coord(new_unw[a][k] - L * floor(new_unw[a][k] * sys->p.invL), L);
        }
    }
    double e_new_intra = tri_intra_energy_cfg(sys, new_unw, s_new[0], s_new[2], NULL);
    *dE_intra = e_new_intra - e_old_intra;
    if (sys->p.tri_mode == TRI_FLIP_AFFINE) {
        *log_jac = 2.0 * log(sc0 * sc2);
    } else {
        *log_jac = 0.0; /* TRI_FLIP_AFFINE_NOJAC: deliberately omitted for bias demonstration */
    }
    return 1;
}

static void apply_flip_state(Sys *sys, int m, int tau_id,
                             const double r_new[MAX_NATOMS_MOL][3],
                             const int s_new[MAX_NATOMS_MOL],
                             const double new_unw[MAX_NATOMS_MOL][3]) {
    int na = sys->p.na;
    for (int a = 0; a < na; a++) {
        int i = m * na + a;
        sys->species[i] = s_new[a];
        if (sys->p.model == MODEL_TETRA) sys->perm[4*m + a] = s_new[a];
        if (sys->p.model == MODEL_TRI_FLEX) {
            for (int k = 0; k < 3; k++) {
                sys->pos[3*i + k] = r_new[a][k];
                sys->pos_unwrap[3*i + k] = new_unw[a][k];
            }
            cells_update_atom(sys, i);
        }
    }
    (void)tau_id;
}

/* ---------------- Move implementations ---------------- */
static void move_translate_mol(Sys *sys, int m) {
    int na = sys->p.na;
    double dr[3];
    for (int k = 0; k < 3; k++) dr[k] = (2.0 * rng_u01(&sys->rng) - 1.0) * sys->p.delta_r;
    double r_old[MAX_NATOMS_MOL][3], r_new[MAX_NATOMS_MOL][3];
    int s[MAX_NATOMS_MOL];
    double L = sys->p.L;
    int no_pbc = sys->p.no_pbc;
    for (int a = 0; a < na; a++) {
        int i = m * na + a;
        s[a] = sys->species[i];
        for (int k = 0; k < 3; k++) {
            r_old[a][k] = sys->pos[3*i + k];
            double xn = r_old[a][k] + dr[k];
            r_new[a][k] = no_pbc ? xn : wrap_coord(xn, L);
        }
    }
    double e_old = mol_inter_energy_cfg(sys, m, r_old, s);
    double e_new = mol_inter_energy_cfg(sys, m, r_new, s);
    double dE = e_new - e_old;
    sys->att_tr++;
    if (dE <= 0.0 || rng_u01(&sys->rng) < exp(-sys->p.beta * dE)) {
        for (int k = 0; k < 3; k++) {
            sys->cm[3*m + k] = no_pbc ? (sys->cm[3*m + k] + dr[k]) : wrap_coord(sys->cm[3*m + k] + dr[k], L);
            sys->cm_unwrap[3*m + k] += dr[k];
        }
        for (int a = 0; a < na; a++) {
            int i = m * na + a;
            for (int k = 0; k < 3; k++) {
                sys->pos[3*i + k] = r_new[a][k];
                sys->pos_unwrap[3*i + k] += dr[k];
            }
            cells_update_atom(sys, i);
        }
        sys->energy += dE;
        sys->acc_tr++;
    }
}

static void move_rotate_mol(Sys *sys, int m) {
    int na = sys->p.na;
    double L = sys->p.L;
    int no_pbc = sys->p.no_pbc;
    double r_old[MAX_NATOMS_MOL][3], r_new[MAX_NATOMS_MOL][3];
    int s[MAX_NATOMS_MOL];
    get_mol_cfg(sys, m, r_old, s);

    double u_new[3] = {0, 0, 0};
    double q_new[4] = {1, 0, 0, 0};
    double new_unw[MAX_NATOMS_MOL][3];

    if (sys->p.model == MODEL_DIATOMIC) {
        /* Exact symmetric rotation proposal on S^2: add isotropic displacement in cone, normalize */
        double axis[3];
        rng_unit_vec(&sys->rng, axis);
        double ang = (2.0 * rng_u01(&sys->rng) - 1.0) * sys->p.delta_rot;
        double c = cos(ang), sn = sin(ang);
        double dq[4] = {cos(0.5 * ang), sin(0.5 * ang) * axis[0], sin(0.5 * ang) * axis[1], sin(0.5 * ang) * axis[2]};
        quat_rotate(dq, &sys->u_dia[3*m], u_new);
        (void)c; (void)sn;
        double un = 1.0 / sqrt(dot3(u_new, u_new));
        for (int k = 0; k < 3; k++) u_new[k] *= un;
        double h = 0.5 * sys->p.bond_d;
        for (int k = 0; k < 3; k++) {
            double cu = sys->cm_unwrap[3*m + k];
            double cw = sys->cm[3*m + k];
            new_unw[0][k] = cu + h * u_new[k];
            new_unw[1][k] = cu - h * u_new[k];
            r_new[0][k] = no_pbc ? (cw + h * u_new[k]) : wrap_coord(cw + h * u_new[k], L);
            r_new[1][k] = no_pbc ? (cw - h * u_new[k]) : wrap_coord(cw - h * u_new[k], L);
        }
    } else if (sys->p.model == MODEL_TETRA) {
        double dq[4];
        rng_small_quat(&sys->rng, sys->p.delta_rot, dq);
        quat_mul(dq, &sys->quat[4*m], q_new);
        quat_normalize(q_new);
        for (int a = 0; a < 4; a++) {
            double rv[3];
            quat_rotate(q_new, sys->p.tet_ref[a], rv);
            for (int k = 0; k < 3; k++) {
                new_unw[a][k] = sys->cm_unwrap[3*m + k] + rv[k];
                double x = sys->cm[3*m + k] + rv[k];
                r_new[a][k] = no_pbc ? x : wrap_coord(x, L);
            }
        }
    } else {
        /* rigid rotation of flexible triatomic around its CM (preserves all intra energies!) */
        double dq[4];
        rng_small_quat(&sys->rng, sys->p.delta_rot, dq);
        double ro[3][3], cu[3];
        get_tri_local_pos(sys, m, ro);
        for (int k = 0; k < 3; k++) cu[k] = (ro[0][k] + ro[1][k] + ro[2][k]) / 3.0;
        for (int a = 0; a < 3; a++) {
            double rel[3] = {ro[a][0] - cu[0], ro[a][1] - cu[1], ro[a][2] - cu[2]};
            double rotv[3];
            quat_rotate(dq, rel, rotv);
            for (int k = 0; k < 3; k++) {
                new_unw[a][k] = cu[k] + rotv[k];
                r_new[a][k] = no_pbc ? new_unw[a][k] : wrap_coord(new_unw[a][k] - L * floor(new_unw[a][k] * sys->p.invL), L);
            }
        }
    }

    double e_old = mol_inter_energy_cfg(sys, m, r_old, s);
    double e_new = mol_inter_energy_cfg(sys, m, r_new, s);
    double dE = e_new - e_old;
    sys->att_rot++;
    if (dE <= 0.0 || rng_u01(&sys->rng) < exp(-sys->p.beta * dE)) {
        if (sys->p.model == MODEL_DIATOMIC) {
            for (int k = 0; k < 3; k++) sys->u_dia[3*m + k] = u_new[k];
        } else if (sys->p.model == MODEL_TETRA) {
            for (int k = 0; k < 4; k++) sys->quat[4*m + k] = q_new[k];
        }
        for (int a = 0; a < na; a++) {
            int i = m * na + a;
            for (int k = 0; k < 3; k++) {
                sys->pos[3*i + k] = r_new[a][k];
                sys->pos_unwrap[3*i + k] = new_unw[a][k];
            }
            cells_update_atom(sys, i);
        }
        sys->energy += dE;
        sys->acc_rot++;
    }
}

static void move_translate_atom_tri(Sys *sys, int i) {
    int m = i / 3;
    int a = i % 3;
    double L = sys->p.L;
    int no_pbc = sys->p.no_pbc;
    double dr[3];
    for (int k = 0; k < 3; k++) dr[k] = (2.0 * rng_u01(&sys->rng) - 1.0) * sys->p.delta_r;

    double ro[3][3], rn[3][3];
    get_tri_local_pos(sys, m, ro);
    memcpy(rn, ro, sizeof(ro));
    double x_old[3], x_new[3];
    int s = sys->species[i];
    for (int k = 0; k < 3; k++) {
        rn[a][k] = ro[a][k] + dr[k];
        x_old[k] = sys->pos[3*i + k];
        x_new[k] = no_pbc ? (x_old[k] + dr[k]) : wrap_coord(x_old[k] + dr[k], L);
    }
    int s0 = sys->species[3*m], s2 = sys->species[3*m + 2];
    double e_old = tri_intra_energy_cfg(sys, ro, s0, s2, NULL) + atom_inter_energy(sys, m, x_old, s);
    double e_new = tri_intra_energy_cfg(sys, rn, s0, s2, NULL) + atom_inter_energy(sys, m, x_new, s);
    double dE = e_new - e_old;
    sys->att_tr++;
    if (dE <= 0.0 || rng_u01(&sys->rng) < exp(-sys->p.beta * dE)) {
        for (int k = 0; k < 3; k++) {
            sys->pos[3*i + k] = x_new[k];
            sys->pos_unwrap[3*i + k] = rn[a][k];
        }
        cells_update_atom(sys, i);
        update_cm_from_atoms_tri(sys, m);
        sys->energy += dE;
        sys->acc_tr++;
    }
}

static void move_single_flip(Sys *sys, int m) {
    int tau_id = pick_flip_element(sys);
    double r_old[MAX_NATOMS_MOL][3], r_new[MAX_NATOMS_MOL][3], new_unw[MAX_NATOMS_MOL][3];
    int s_old[MAX_NATOMS_MOL], s_new[MAX_NATOMS_MOL];
    get_mol_cfg(sys, m, r_old, s_old);

    double log_jac = 0.0, dE_intra = 0.0;
    sys->att_flip++;
    if (!build_flip_state(sys, m, tau_id, r_new, s_new, new_unw, &log_jac, &dE_intra)) {
        sys->rej_domain++;
        return;
    }

    double e_old = mol_inter_energy_cfg(sys, m, r_old, s_old);
    double e_new = mol_inter_energy_cfg(sys, m, r_new, s_new);
    double dE = (e_new - e_old) + dE_intra;
    double log_acc = -sys->p.beta * dE + log_jac;
    if (log_acc >= 0.0 || rng_u01(&sys->rng) < exp(log_acc)) {
        apply_flip_state(sys, m, tau_id, r_new, s_new, new_unw);
        sys->energy += dE;
        sys->acc_flip++;
    }
}

/* ---------------- Odd-clipped Induced-Ising CCF Move ---------------- */
static inline double odd_clip(double x, double kcap) {
    if (x > kcap) return kcap;
    if (x < -kcap) return -kcap;
    return x;
}

static void ensure_tau(Sys *sys, int m,
                       double (*r_old_cache)[MAX_NATOMS_MOL][3],
                       int (*s_old_cache)[MAX_NATOMS_MOL],
                       double (*r_new_cache)[MAX_NATOMS_MOL][3],
                       int (*s_new_cache)[MAX_NATOMS_MOL],
                       double (*unw_cache)[MAX_NATOMS_MOL][3],
                       double *log_jac_cache, double *dE_intra_cache) {
    if (sys->tau_set[m]) return;
    sys->tau_set[m] = 1;
    get_mol_cfg(sys, m, r_old_cache[m], s_old_cache[m]);
    int tau_id = pick_flip_element(sys);
    double lj = 0.0, dei = 0.0;
    int ok = build_flip_state(sys, m, tau_id, r_new_cache[m], s_new_cache[m], unw_cache[m], &lj, &dei);
    if (!ok) {
        tau_id = -1;
        get_mol_cfg(sys, m, r_new_cache[m], s_new_cache[m]);
        for (int a = 0; a < sys->p.na; a++)
            for (int k = 0; k < 3; k++)
                unw_cache[m][a][k] = sys->pos_unwrap[3*(m*sys->p.na+a)+k];
        lj = 0.0; dei = 0.0;
        sys->rej_domain++;
    }
    sys->mol_tau[m] = tau_id;
    log_jac_cache[m] = lj;
    dE_intra_cache[m] = dei;
}

/* Collect distinct neighbor molecules that can possibly interact with m in either state (old or new) */
static int collect_neighbor_mols(Sys *sys, int m,
                                 const double r_old[MAX_NATOMS_MOL][3],
                                 const double r_new[MAX_NATOMS_MOL][3],
                                 int *out) {
    int na = sys->p.na;
    int n_out = 0;
    sys->cur_stamp++;
    if (sys->cur_stamp <= 0) {
        memset(sys->seen_stamp, 0, (size_t)sys->p.M * sizeof(int));
        sys->cur_stamp = 1;
    }
    int stamp = sys->cur_stamp;
    sys->seen_stamp[m] = stamp;

    if (!sys->use_cells) {
        for (int m2 = 0; m2 < sys->p.M; m2++) {
            if (m2 == m) continue;
            out[n_out++] = m2;
        }
        return n_out;
    }

    int nc = sys->ncell;
    double inv_cs = 1.0 / sys->cell_size;
    int rad = (sys->p.model == MODEL_TRI_FLEX) ? 2 : 1;
    if (2 * rad + 1 >= nc) {
        for (int m2 = 0; m2 < sys->p.M; m2++) {
            if (m2 == m) continue;
            out[n_out++] = m2;
        }
        return n_out;
    }
    for (int pass = 0; pass < 2; pass++) {
        const double (*ra)[3] = (pass == 0) ? r_old : r_new;
        /* For rigid models r_new == r_old, skip second pass */
        if (pass == 1 && sys->p.model != MODEL_TRI_FLEX) break;
        if (pass == 1 && sys->p.tri_mode == TRI_FLIP_NAIVE) break;
        for (int a = 0; a < na; a++) {
            int ix = (int)floor(ra[a][0] * inv_cs); if (ix < 0) ix = 0; if (ix >= nc) ix = nc - 1;
            int iy = (int)floor(ra[a][1] * inv_cs); if (iy < 0) iy = 0; if (iy >= nc) iy = nc - 1;
            int iz = (int)floor(ra[a][2] * inv_cs); if (iz < 0) iz = 0; if (iz >= nc) iz = nc - 1;
            for (int ox = -rad; ox <= rad; ox++) {
                int jx = (ix + ox + nc) % nc;
                for (int oy = -rad; oy <= rad; oy++) {
                    int jy = (iy + oy + nc) % nc;
                    for (int oz = -rad; oz <= rad; oz++) {
                        int jz = (iz + oz + nc) % nc;
                        int c = (jx * nc + jy) * nc + jz;
                        for (int j = sys->head[c]; j != -1; j = sys->next[j]) {
                            int m2 = j / na;
                            if (sys->seen_stamp[m2] != stamp) {
                                sys->seen_stamp[m2] = stamp;
                                out[n_out++] = m2;
                            }
                        }
                    }
                }
            }
        }
    }
    return n_out;
}

static void move_ccf(Sys *sys,
                     double (*r_old_cache)[MAX_NATOMS_MOL][3],
                     int (*s_old_cache)[MAX_NATOMS_MOL],
                     double (*r_new_cache)[MAX_NATOMS_MOL][3],
                     int (*s_new_cache)[MAX_NATOMS_MOL],
                     double (*unw_cache)[MAX_NATOMS_MOL][3],
                     double *log_jac_cache, double *dE_intra_cache,
                     int *touched, int *n_touched_out) {
    int M = sys->p.M;
    double beta = sys->p.beta;
    double alpha = sys->p.ccf_alpha;
    double kcap = sys->p.ccf_kcap;

    int seed_m = (int)(rng_u64(&sys->rng) % (uint64_t)M);
    int n_touched = 0;

    int csize = 0;
    sys->in_clust[seed_m] = 1;
    sys->clust[csize++] = seed_m;

    ensure_tau(sys, seed_m, r_old_cache, s_old_cache, r_new_cache, s_new_cache, unw_cache, log_jac_cache, dE_intra_cache);
    touched[n_touched++] = seed_m;

    /* Special guard: if seed_m itself is out-of-domain, trivial move */
    if (sys->mol_tau[seed_m] < 0) {
        sys->in_clust[seed_m] = 0;
        sys->tau_set[seed_m] = 0;
        *n_touched_out = 0;
        sys->att_ccf++;
        return;
    }

    double sum_g_boundary = 0.0;
    double dE_total = 0.0;
    double log_jac_total = 0.0;

    /* BFS cluster growth */
    for (int qi = 0; qi < csize; qi++) {
        int m = sys->clust[qi];
        int n_nb = collect_neighbor_mols(sys, m, r_old_cache[m], r_new_cache[m], sys->neigh_buf);
        for (int idx = 0; idx < n_nb; idx++) {
            int m2 = sys->neigh_buf[idx];
            if (sys->in_clust[m2]) continue;
            if (!sys->tau_set[m2]) {
                ensure_tau(sys, m2, r_old_cache, s_old_cache, r_new_cache, s_new_cache, unw_cache, log_jac_cache, dE_intra_cache);
                touched[n_touched++] = m2;
            }
            if (sys->mol_tau[m2] < 0) continue;

            double epp = pair_mol_energy(sys, r_old_cache[m], s_old_cache[m], r_old_cache[m2], s_old_cache[m2]);
            double epm = pair_mol_energy(sys, r_old_cache[m], s_old_cache[m], r_new_cache[m2], s_new_cache[m2]);
            double emp = pair_mol_energy(sys, r_new_cache[m], s_new_cache[m], r_old_cache[m2], s_old_cache[m2]);
            double emm = pair_mol_energy(sys, r_new_cache[m], s_new_cache[m], r_new_cache[m2], s_new_cache[m2]);

            double J = 0.25 * (epm + emp - epp - emm);
            if (!isfinite(J)) {
                J = (epm + emp > epp + emm) ? 1e30 : -1e30;
            }
            double g = odd_clip(alpha * beta * J, kcap);
            int joined = 0;
            if (g > 0.0) {
                double p_add = 1.0 - exp(-2.0 * g);
                if (rng_u01(&sys->rng) < p_add) joined = 1;
            }
            if (joined) {
                sys->in_clust[m2] = 1;
                sys->clust[csize++] = m2;
            }
        }
    }

    /* Exact energy change and boundary bond-ratio sum over ALL boundary pairs (m in C, m2 not in C) */
    for (int qi = 0; qi < csize; qi++) {
        int m = sys->clust[qi];
        dE_total += dE_intra_cache[m];
        log_jac_total += log_jac_cache[m];

        int n_nb = collect_neighbor_mols(sys, m, r_old_cache[m], r_new_cache[m], sys->neigh_buf);
        for (int idx = 0; idx < n_nb; idx++) {
            int m2 = sys->neigh_buf[idx];
            if (sys->in_clust[m2]) {
                if (m2 > m) {
                    /* Internal pair: both flipped! */
                    double epp = pair_mol_energy(sys, r_old_cache[m], s_old_cache[m], r_old_cache[m2], s_old_cache[m2]);
                    double emm = pair_mol_energy(sys, r_new_cache[m], s_new_cache[m], r_new_cache[m2], s_new_cache[m2]);
                    dE_total += (emm - epp);
                }
            } else {
                /* Boundary pair: m flipped, m2 unflipped */
                double epp = pair_mol_energy(sys, r_old_cache[m], s_old_cache[m], r_old_cache[m2], s_old_cache[m2]);
                double emp = pair_mol_energy(sys, r_new_cache[m], s_new_cache[m], r_old_cache[m2], s_old_cache[m2]);
                dE_total += (emp - epp);
                if (sys->tau_set[m2] && sys->mol_tau[m2] >= 0) {
                    double epm = pair_mol_energy(sys, r_old_cache[m], s_old_cache[m], r_new_cache[m2], s_new_cache[m2]);
                    double emm = pair_mol_energy(sys, r_new_cache[m], s_new_cache[m], r_new_cache[m2], s_new_cache[m2]);
                    double J = 0.25 * (epm + emp - epp - emm);
                    if (!isfinite(J)) J = (epm + emp > epp + emm) ? 1e30 : -1e30;
                    sum_g_boundary += odd_clip(alpha * beta * J, kcap);
                }
            }
        }
    }

    sys->att_ccf++;
    sys->att_ccf_nonempty++;
    sys->sum_clust_size += (double)csize;

    double log_acc = log_jac_total - beta * dE_total + 2.0 * sum_g_boundary;
    if (dE_total < 1e29 && (log_acc >= 0.0 || rng_u01(&sys->rng) < exp(log_acc))) {
        for (int qi = 0; qi < csize; qi++) {
            int m = sys->clust[qi];
            apply_flip_state(sys, m, sys->mol_tau[m], r_new_cache[m], s_new_cache[m], unw_cache[m]);
        }
        sys->energy += dE_total;
        sys->acc_ccf++;
    }

    /* Reset scratch */
    for (int qi = 0; qi < csize; qi++) sys->in_clust[sys->clust[qi]] = 0;
    for (int ti = 0; ti < n_touched; ti++) sys->tau_set[touched[ti]] = 0;
    *n_touched_out = n_touched;
}

/* ---------------- Initialization ---------------- */
static void sys_init(Sys *sys, const Params *p) {
    memset(sys, 0, sizeof(*sys));
    sys->p = *p;
    sys->p.beta = 1.0 / p->T;
    rng_seed(&sys->rng, p->seed);

    int M = p->M, na = p->na, N = M * na;
    sys->p.N = N;
    if (p->no_pbc) {
        sys->p.L = 100.0;
        sys->p.invL = 0.01;
    } else {
        sys->p.L = cbrt((double)N / p->rho);
        sys->p.invL = 1.0 / sys->p.L;
    }

    /* Precompute WCA pair table */
    sys->p.sigma_max = 0.0;
    for (int a = 0; a < 4; a++) if (sys->p.sigma[a] > sys->p.sigma_max) sys->p.sigma_max = sys->p.sigma[a];
    for (int a = 0; a < 4; a++) {
        for (int b = 0; b < 4; b++) {
            double sab = 0.5 * (sys->p.sigma[a] + sys->p.sigma[b]);
            sys->sig_ij[a][b] = sab;
            sys->sig2_ij[a][b] = sab * sab;
            double rc = WCA_RC_FACTOR * sab;
            sys->rc2_ij[a][b] = rc * rc;
        }
    }

    /* Regular tetrahedron vertices centered at origin, edge length d */
    if (p->model == MODEL_TETRA) {
        double s = p->bond_d / (2.0 * sqrt(2.0));
        /* Reference regular tetrahedron (constant left-handed parity: det([v1-v0, v2-v0, v3-v0]) = -16 s^3; identical for all molecules) */
        double ref[4][3] = {
            { s,  s,  s},
            {-s, -s,  s},
            { s, -s, -s},
            {-s,  s, -s}
        };
        memcpy(sys->p.tet_ref, ref, sizeof(ref));
    }

    sys->cm = calloc((size_t)M * 3, sizeof(double));
    sys->cm_unwrap = calloc((size_t)M * 3, sizeof(double));
    sys->u_dia = calloc((size_t)M * 3, sizeof(double));
    sys->quat = calloc((size_t)M * 4, sizeof(double));
    sys->perm = calloc((size_t)M * 4, sizeof(int));
    sys->species = calloc((size_t)N, sizeof(int));
    sys->pos = calloc((size_t)N * 3, sizeof(double));
    sys->pos_unwrap = calloc((size_t)N * 3, sizeof(double));

    /* Cell list setup */
    double rc_max = WCA_RC_FACTOR * sys->p.sigma_max;
    int nc = (int)floor(sys->p.L / rc_max);
    if (!p->no_pbc && M > 20 && nc >= 3) {
        sys->use_cells = 1;
        sys->ncell = nc;
        sys->cell_size = sys->p.L / (double)nc;
        sys->head = malloc((size_t)(nc * nc * nc) * sizeof(int));
        sys->next = malloc((size_t)N * sizeof(int));
        sys->prev = malloc((size_t)N * sizeof(int));
        sys->cell_of = malloc((size_t)N * sizeof(int));
    } else {
        sys->use_cells = 0;
    }

    /* CCF scratch */
    sys->in_clust = calloc((size_t)M, sizeof(unsigned char));
    sys->clust = malloc((size_t)M * sizeof(int));
    sys->mol_tau = malloc((size_t)M * sizeof(int));
    sys->tau_set = calloc((size_t)M, sizeof(unsigned char));
    sys->seen_stamp = calloc((size_t)M, sizeof(int));
    sys->cur_stamp = 1;
    sys->neigh_buf = malloc((size_t)(M > 16 ? M : 16) * sizeof(int));

    /* Place molecules on a simple cubic lattice with random orientations */
    int nside = (int)ceil(cbrt((double)M));
    double spacing = sys->p.L / (double)nside;
    for (int m = 0; m < M; m++) {
        int ix = m / (nside * nside);
        int iy = (m / nside) % nside;
        int iz = m % nside;
        if (p->no_pbc) {
            sys->cm[3*m] = 0.0; sys->cm[3*m+1] = 0.0; sys->cm[3*m+2] = 0.0;
        } else {
            sys->cm[3*m]   = (ix + 0.5) * spacing;
            sys->cm[3*m+1] = (iy + 0.5) * spacing;
            sys->cm[3*m+2] = (iz + 0.5) * spacing;
        }
        for (int k = 0; k < 3; k++) sys->cm_unwrap[3*m + k] = sys->cm[3*m + k];

        if (p->model == MODEL_DIATOMIC) {
            rng_unit_vec(&sys->rng, &sys->u_dia[3*m]);
            int sw = (int)(rng_u64(&sys->rng) & 1);
            sys->species[2*m + 0] = sw ? 1 : 0;
            sys->species[2*m + 1] = sw ? 0 : 1;
            rebuild_mol_pos_from_body(sys, m);
        } else if (p->model == MODEL_TETRA) {
            rng_unit_quat(&sys->rng, &sys->quat[4*m]);
            /* Enantiopure R (+1) initialization: start with identity (even parity) */
            for (int a = 0; a < 4; a++) {
                sys->perm[4*m + a] = a;
                sys->species[4*m + a] = a;
            }
            rebuild_mol_pos_from_body(sys, m);
        } else {
            /* tri_flex: place B at CM, arms at eq lengths & angle theta0, randomly rotated */
            double q[4];
            rng_unit_quat(&sys->rng, q);
            double v0[3] = {sys->p.l0[0], 0.0, 0.0};
            double v2[3] = {sys->p.l0[2] * cos(sys->p.theta0), sys->p.l0[2] * sin(sys->p.theta0), 0.0};
            double r0[3], r2[3];
            quat_rotate(q, v0, r0);
            quat_rotate(q, v2, r2);
            double com_off[3];
            for (int k = 0; k < 3; k++) com_off[k] = (r0[k] + r2[k]) / 3.0;
            double bpos[3][3];
            for (int k = 0; k < 3; k++) {
                bpos[1][k] = sys->cm_unwrap[3*m + k] - com_off[k];
                bpos[0][k] = bpos[1][k] + r0[k];
                bpos[2][k] = bpos[1][k] + r2[k];
            }
            for (int a = 0; a < 3; a++) {
                int i = 3 * m + a;
                for (int k = 0; k < 3; k++) {
                    sys->pos_unwrap[3*i + k] = bpos[a][k];
                    sys->pos[3*i + k] = p->no_pbc ? bpos[a][k] : wrap_coord(bpos[a][k], sys->p.L);
                }
            }
            sys->species[3*m + 0] = 0;
            sys->species[3*m + 1] = 1;
            sys->species[3*m + 2] = 2;
        }
    }

    cells_rebuild(sys);
    sys->energy = total_energy_exact(sys, NULL, NULL);
}

static void sys_free(Sys *sys) {
    free(sys->cm); free(sys->cm_unwrap); free(sys->u_dia); free(sys->quat);
    free(sys->perm); free(sys->species); free(sys->pos); free(sys->pos_unwrap);
    free(sys->head); free(sys->next); free(sys->prev); free(sys->cell_of);
    free(sys->in_clust); free(sys->clust); free(sys->mol_tau);
    free(sys->tau_set); free(sys->seen_stamp); free(sys->neigh_buf);
}

static int save_config(const Sys *sys, const char *path) {
    FILE *f = fopen(path, "wb");
    if (!f) return -1;
    fwrite(&sys->p.model, sizeof(int), 1, f);
    fwrite(&sys->p.M, sizeof(int), 1, f);
    fwrite(&sys->p.na, sizeof(int), 1, f);
    fwrite(&sys->p.L, sizeof(double), 1, f);
    fwrite(sys->cm, sizeof(double), (size_t)sys->p.M * 3, f);
    fwrite(sys->cm_unwrap, sizeof(double), (size_t)sys->p.M * 3, f);
    fwrite(sys->u_dia, sizeof(double), (size_t)sys->p.M * 3, f);
    fwrite(sys->quat, sizeof(double), (size_t)sys->p.M * 4, f);
    fwrite(sys->perm, sizeof(int), (size_t)sys->p.M * 4, f);
    fwrite(sys->species, sizeof(int), (size_t)sys->p.N, f);
    fwrite(sys->pos, sizeof(double), (size_t)sys->p.N * 3, f);
    fwrite(sys->pos_unwrap, sizeof(double), (size_t)sys->p.N * 3, f);
    fclose(f);
    return 0;
}

static int load_config(Sys *sys, const char *path) {
    FILE *f = fopen(path, "rb");
    if (!f) return -1;
    int mdl, M, na;
    double L;
    if (fread(&mdl, sizeof(int), 1, f) != 1 || fread(&M, sizeof(int), 1, f) != 1 ||
        fread(&na, sizeof(int), 1, f) != 1 || fread(&L, sizeof(double), 1, f) != 1) {
        fclose(f); return -2;
    }
    if (mdl != (int)sys->p.model || M != sys->p.M || na != sys->p.na || fabs(L - sys->p.L) > 1e-6) {
        fclose(f); return -3;
    }
    size_t ok = 0;
    ok += fread(sys->cm, sizeof(double), (size_t)M * 3, f);
    ok += fread(sys->cm_unwrap, sizeof(double), (size_t)M * 3, f);
    ok += fread(sys->u_dia, sizeof(double), (size_t)M * 3, f);
    ok += fread(sys->quat, sizeof(double), (size_t)M * 4, f);
    ok += fread(sys->perm, sizeof(int), (size_t)M * 4, f);
    ok += fread(sys->species, sizeof(int), (size_t)sys->p.N, f);
    ok += fread(sys->pos, sizeof(double), (size_t)sys->p.N * 3, f);
    ok += fread(sys->pos_unwrap, sizeof(double), (size_t)sys->p.N * 3, f);
    fclose(f);
    (void)ok;
    cells_rebuild(sys);
    sys->energy = total_energy_exact(sys, NULL, NULL);
    return 0;
}

/* ---------------- Observables ---------------- */
static void compute_rdf(const Sys *sys, double *gr, int nbins, double rmax) {
    double dr = rmax / (double)nbins;
    double L = sys->p.L, invL = sys->p.invL;
    int N = sys->p.N, na = sys->p.na;
    for (int i = 0; i < N; i++) {
        for (int j = i + 1; j < N; j++) {
            if (i / na == j / na) continue; /* intermolecular RDF */
            double dx = min_img(sys->pos[3*i] - sys->pos[3*j], L, invL, 0);
            double dy = min_img(sys->pos[3*i+1] - sys->pos[3*j+1], L, invL, 0);
            double dz = min_img(sys->pos[3*i+2] - sys->pos[3*j+2], L, invL, 0);
            double r = sqrt(dx*dx + dy*dy + dz*dz);
            int b = (int)(r / dr);
            if (b >= 0 && b < nbins) gr[b] += 2.0;
        }
    }
}

/* Compute S(q) for a set of isotropic q-shells (simple explicit wavevectors) */
static void compute_sq_shells(const Sys *sys, int use_cm, const double *q_targets, int nq, double *sq_out) {
    int n_pts = use_cm ? sys->p.M : sys->p.N;
    const double *coords = use_cm ? sys->cm : sys->pos;
    double L = sys->p.L;
    double k0 = 2.0 * M_PI / L;
    /* Predefined 13 directions (axes + face diagonals + body diagonals) */
    static const int dirs[13][3] = {
        {1,0,0},{0,1,0},{0,0,1},
        {1,1,0},{1,-1,0},{1,0,1},{1,0,-1},{0,1,1},{0,1,-1},
        {1,1,1},{1,1,-1},{1,-1,1},{-1,1,1}
    };
    for (int qi = 0; qi < nq; qi++) {
        double qt = q_targets[qi];
        double sum = 0.0;
        int cnt = 0;
        for (int d = 0; d < 13; d++) {
            double norm = sqrt((double)(dirs[d][0]*dirs[d][0] + dirs[d][1]*dirs[d][1] + dirs[d][2]*dirs[d][2]));
            int nscale = (int)llround(qt / (k0 * norm));
            if (nscale < 1) nscale = 1;
            double qx = nscale * dirs[d][0] * k0;
            double qy = nscale * dirs[d][1] * k0;
            double qz = nscale * dirs[d][2] * k0;
            double cs = 0.0, sn = 0.0;
            for (int i = 0; i < n_pts; i++) {
                double ph = qx * coords[3*i] + qy * coords[3*i+1] + qz * coords[3*i+2];
                cs += cos(ph);
                sn += sin(ph);
            }
            sum += (cs * cs + sn * sn) / (double)n_pts;
            cnt++;
        }
        sq_out[qi] += sum / (double)cnt;
    }
}

/* Orientation vector for molecule m (STRICTLY invariant under flip moves!) */
static void get_mol_orient_vec(const Sys *sys, int m, double u[3]) {
    if (sys->p.model == MODEL_DIATOMIC) {
        u[0] = sys->u_dia[3*m]; u[1] = sys->u_dia[3*m+1]; u[2] = sys->u_dia[3*m+2];
    } else if (sys->p.model == MODEL_TETRA) {
        quat_rotate(&sys->quat[4*m], sys->p.tet_ref[0], u);
        double inv = 1.0 / sqrt(dot3(u, u));
        u[0] *= inv; u[1] *= inv; u[2] *= inv;
    } else {
        /* tri_flex: direction from central atom 1 to atom index 0 (invariant under affine flip!) */
        int i0 = 3 * m, i1 = i0 + 1;
        u[0] = sys->pos_unwrap[3*i0] - sys->pos_unwrap[3*i1];
        u[1] = sys->pos_unwrap[3*i0+1] - sys->pos_unwrap[3*i1+1];
        u[2] = sys->pos_unwrap[3*i0+2] - sys->pos_unwrap[3*i1+2];
        double inv = 1.0 / sqrt(dot3(u, u));
        u[0] *= inv; u[1] *= inv; u[2] *= inv;
    }
}

/* Secondary orthogonal orientation vector (plane normal for tri_flex, vertex-1 dir for tetra) */
static void get_mol_orient_vec2(const Sys *sys, int m, double v[3]) {
    if (sys->p.model == MODEL_TRI_FLEX) {
        int i0 = 3 * m, i1 = i0 + 1, i2 = i0 + 2;
        double u0[3], u2[3];
        for (int k = 0; k < 3; k++) {
            u0[k] = sys->pos_unwrap[3*i0+k] - sys->pos_unwrap[3*i1+k];
            u2[k] = sys->pos_unwrap[3*i2+k] - sys->pos_unwrap[3*i1+k];
        }
        cross3(u0, u2, v);
        double n2 = dot3(v, v);
        if (n2 < 1e-18) { v[0] = 0; v[1] = 0; v[2] = 1; }
        else { double inv = 1.0 / sqrt(n2); v[0] *= inv; v[1] *= inv; v[2] *= inv; }
    } else if (sys->p.model == MODEL_TETRA) {
        quat_rotate(&sys->quat[4*m], sys->p.tet_ref[1], v);
        double inv = 1.0 / sqrt(dot3(v, v));
        v[0] *= inv; v[1] *= inv; v[2] *= inv;
    } else {
        get_mol_orient_vec(sys, m, v);
    }
}

/* Nematic order parameter S2 (max eigenvalue of Q_ab = <3/2 u_a u_b - 1/2 delta_ab>) via Jacobi */
static double compute_nematic_s2(const Sys *sys) {
    double Q[3][3] = {{0}};
    int M = sys->p.M;
    for (int m = 0; m < M; m++) {
        double u[3];
        get_mol_orient_vec(sys, m, u);
        for (int a = 0; a < 3; a++)
            for (int b = 0; b < 3; b++)
                Q[a][b] += 1.5 * u[a] * u[b] - (a == b ? 0.5 : 0.0);
    }
    for (int a = 0; a < 3; a++)
        for (int b = 0; b < 3; b++)
            Q[a][b] /= (double)M;
    /* Jacobi diagonalization for 3x3 symmetric */
    for (int it = 0; it < 30; it++) {
        int p = 0, q = 1;
        double mx = fabs(Q[0][1]);
        if (fabs(Q[0][2]) > mx) { mx = fabs(Q[0][2]); p = 0; q = 2; }
        if (fabs(Q[1][2]) > mx) { mx = fabs(Q[1][2]); p = 1; q = 2; }
        if (mx < 1e-12) break;
        double tau = (Q[q][q] - Q[p][p]) / (2.0 * Q[p][q]);
        double t = (tau >= 0 ? 1.0 : -1.0) / (fabs(tau) + sqrt(1.0 + tau * tau));
        double c = 1.0 / sqrt(1.0 + t * t), s = t * c;
        double app = Q[p][p], aqq = Q[q][q], apq = Q[p][q];
        Q[p][p] = app - t * apq;
        Q[q][q] = aqq + t * apq;
        Q[p][q] = Q[q][p] = 0.0;
        int r = 3 - p - q;
        double arp = Q[r][p], arq = Q[r][q];
        Q[r][p] = Q[p][r] = c * arp - s * arq;
        Q[r][q] = Q[q][r] = s * arp + c * arq;
    }
    return fmax(Q[0][0], fmax(Q[1][1], Q[2][2]));
}

/* Chiral purity fraction f_R for tetra */
static double compute_chiral_frac(const Sys *sys) {
    if (sys->p.model != MODEL_TETRA) return 1.0;
    int nr = 0;
    for (int m = 0; m < sys->p.M; m++) {
        if (perm_parity(&sys->perm[4*m]) > 0) nr++;
    }
    return (double)nr / (double)sys->p.M;
}

/* Compute molecular-CM Steinhardt Q6 (global crystal order parameter, ~0.04 in liquid, ~0.57 in fcc) */
static double compute_global_q6(const Sys *sys) {
    int M = sys->p.M;
    if (M < 12) return 0.0;
    double L = sys->p.L, invL = sys->p.invL;
    /* Find approximate first neighbor shell cutoff from density: r_cut = 1.4 * rho_mol^(-1/3) */
    double rho_m = (double)M / (L * L * L);
    double rcut = 1.45 * cbrt(1.0 / rho_m);
    double rcut2 = rcut * rcut;
    /* Use real spherical harmonics via associated Legendre P_6^m (0..6) */
    double re_sum[7] = {0}, im_sum[7] = {0};
    long nb = 0;
    /* Prefactors sqrt((13/(4pi)) * (6-m)!/(6+m)!) */
    static const double fact[13] = {
        1, 1, 2, 6, 24, 120, 720, 5040, 40320, 362880, 3628800, 39916800, 479001600
    };
    double pref[7];
    for (int m = 0; m <= 6; m++)
        pref[m] = sqrt((13.0 / (4.0 * M_PI)) * fact[6 - m] / fact[6 + m]);

    for (int i = 0; i < M; i++) {
        for (int j = i + 1; j < M; j++) {
            double dx = min_img(sys->cm[3*j] - sys->cm[3*i], L, invL, 0);
            double dy = min_img(sys->cm[3*j+1] - sys->cm[3*i+1], L, invL, 0);
            double dz = min_img(sys->cm[3*j+2] - sys->cm[3*i+2], L, invL, 0);
            double r2 = dx*dx + dy*dy + dz*dz;
            if (r2 < rcut2 && r2 > 1e-12) {
                double r = sqrt(r2);
                double x = dz / r;
                double s = sqrt(fmax(0.0, 1.0 - x * x));
                double phi = atan2(dy, dx);
                double x2 = x * x, x4 = x2 * x2, x6 = x4 * x2;
                double s2 = s * s, s3 = s2 * s, s4 = s2 * s2, s5 = s4 * s, s6 = s3 * s3;
                /* Exact P_6^m(x) (Condon-Shortley sign cancels in |Y_6m|^2, consistent across m) */
                double plm[7];
                plm[0] = (231*x6 - 315*x4 + 105*x2 - 5) / 16.0;
                plm[1] = -21.0 * s * x * (33*x4 - 30*x2 + 5) / 8.0;
                plm[2] = 105.0 * s2 * (33*x4 - 18*x2 + 1) / 8.0;
                plm[3] = -315.0 * s3 * x * (11*x2 - 3) / 2.0;
                plm[4] = 945.0 * s4 * (11*x2 - 1) / 2.0;
                plm[5] = -10395.0 * s5 * x;
                plm[6] = 10395.0 * s6;
                for (int m = 0; m <= 6; m++) {
                    double y = pref[m] * plm[m];
                    /* Y_6^m(i->j) + Y_6^m(j->i): even l => identical! factor 2 */
                    re_sum[m] += 2.0 * y * cos(m * phi);
                    im_sum[m] += 2.0 * y * sin(m * phi);
                }
                nb += 2;
            }
        }
    }
    if (nb == 0) return 0.0;
    double sum2 = 0.0;
    for (int m = 0; m <= 6; m++) {
        double rr = re_sum[m] / (double)nb;
        double ii = im_sum[m] / (double)nb;
        double w = (m == 0) ? 1.0 : 2.0;
        sum2 += w * (rr * rr + ii * ii);
    }
    return sqrt((4.0 * M_PI / 13.0) * sum2);
}

/* ---------------- Sweep driver ---------------- */
static void do_sweep(Sys *sys,
                     double (*r_old_cache)[MAX_NATOMS_MOL][3],
                     int (*s_old_cache)[MAX_NATOMS_MOL],
                     double (*r_new_cache)[MAX_NATOMS_MOL][3],
                     int (*s_new_cache)[MAX_NATOMS_MOL],
                     double (*unw_cache)[MAX_NATOMS_MOL][3],
                     double *log_jac_cache, double *dE_intra_cache,
                     int *touched) {
    int N = sys->p.N, M = sys->p.M;
    double p_flip = sys->p.p_flip;
    double p_ccf = sys->p.p_ccf;
    for (int step = 0; step < N; step++) {
        double u = rng_u01(&sys->rng);
        if (u < p_ccf) {
            int nt = 0;
            move_ccf(sys, r_old_cache, s_old_cache, r_new_cache, s_new_cache,
                     unw_cache, log_jac_cache, dE_intra_cache, touched, &nt);
        } else if (u < p_ccf + p_flip) {
            int m = (int)(rng_u64(&sys->rng) % (uint64_t)M);
            move_single_flip(sys, m);
        } else {
            if (sys->p.model == MODEL_TRI_FLEX) {
                if (sys->p.use_mol_tr && rng_u01(&sys->rng) < 0.3) {
                    int m = (int)(rng_u64(&sys->rng) % (uint64_t)M);
                    if (rng_u01(&sys->rng) < 0.5) move_translate_mol(sys, m);
                    else move_rotate_mol(sys, m);
                } else {
                    int i = (int)(rng_u64(&sys->rng) % (uint64_t)N);
                    move_translate_atom_tri(sys, i);
                }
            } else {
                int m = (int)(rng_u64(&sys->rng) % (uint64_t)M);
                if (rng_u01(&sys->rng) < 0.5) move_translate_mol(sys, m);
                else move_rotate_mol(sys, m);
            }
        }
    }
}

/* ---------------- Time correlation snapshot ---------------- */
typedef struct {
    long t;
    double *pos_u;
    double *cm_u;
    double *u1;
    double *u2;
} Frame;

static void capture_frame(const Sys *sys, long t, Frame *fr) {
    int M = sys->p.M, N = sys->p.N;
    fr->t = t;
    memcpy(fr->pos_u, sys->pos_unwrap, (size_t)N * 3 * sizeof(double));
    memcpy(fr->cm_u, sys->cm_unwrap, (size_t)M * 3 * sizeof(double));
    for (int m = 0; m < M; m++) {
        get_mol_orient_vec(sys, m, &fr->u1[3*m]);
        get_mol_orient_vec2(sys, m, &fr->u2[3*m]);
    }
}

static void eval_correlators(const Sys *sys, const Frame *f0, const Frame *ft,
                             double q_atom, double q_cm,
                             double *fs_a, double *fs_cm,
                             double *msd_a, double *msd_cm,
                             double *c1, double *c2, double *c2_v2, double *qself) {
    int N = sys->p.N, M = sys->p.M;
    /* 18 isotropic directions for spherical averaging of exp(iq.dr) */
    static const double dirs[6][3] = {
        {1,0,0},{0,1,0},{0,0,1},
        {0.7071067811865475, 0.7071067811865475, 0},
        {0.7071067811865475, 0, 0.7071067811865475},
        {0, 0.7071067811865475, 0.7071067811865475}
    };
    double s_fsa = 0.0, s_msda = 0.0;
    for (int i = 0; i < N; i++) {
        double dx = ft->pos_u[3*i] - f0->pos_u[3*i];
        double dy = ft->pos_u[3*i+1] - f0->pos_u[3*i+1];
        double dz = ft->pos_u[3*i+2] - f0->pos_u[3*i+2];
        double dr2 = dx*dx + dy*dy + dz*dz;
        s_msda += dr2;
        double dr = sqrt(dr2);
        double qr = q_atom * dr;
        /* Exact isotropic average sin(qr)/(qr) */
        s_fsa += (qr < 1e-6) ? (1.0 - qr*qr/6.0) : sin(qr) / qr;
    }
    double s_fscm = 0.0, s_msdcm = 0.0, s_c1 = 0.0, s_c2 = 0.0, s_c2v = 0.0, s_qs = 0.0;
    (void)dirs;
    for (int m = 0; m < M; m++) {
        double dx = ft->cm_u[3*m] - f0->cm_u[3*m];
        double dy = ft->cm_u[3*m+1] - f0->cm_u[3*m+1];
        double dz = ft->cm_u[3*m+2] - f0->cm_u[3*m+2];
        double dr2 = dx*dx + dy*dy + dz*dz;
        s_msdcm += dr2;
        double dr = sqrt(dr2);
        double qr = q_cm * dr;
        s_fscm += (qr < 1e-6) ? (1.0 - qr*qr/6.0) : sin(qr) / qr;
        if (dr < 0.3) s_qs += 1.0;

        double dot = f0->u1[3*m]*ft->u1[3*m] + f0->u1[3*m+1]*ft->u1[3*m+1] + f0->u1[3*m+2]*ft->u1[3*m+2];
        if (dot > 1.0) dot = 1.0;
        if (dot < -1.0) dot = -1.0;
        s_c1 += dot;
        s_c2 += 0.5 * (3.0 * dot * dot - 1.0);

        double dot2 = f0->u2[3*m]*ft->u2[3*m] + f0->u2[3*m+1]*ft->u2[3*m+1] + f0->u2[3*m+2]*ft->u2[3*m+2];
        if (dot2 > 1.0) dot2 = 1.0;
        if (dot2 < -1.0) dot2 = -1.0;
        s_c2v += 0.5 * (3.0 * dot2 * dot2 - 1.0);
    }
    *fs_a = s_fsa / (double)N;
    *msd_a = s_msda / (double)N;
    *fs_cm = s_fscm / (double)M;
    *msd_cm = s_msdcm / (double)M;
    *c1 = s_c1 / (double)M;
    *c2 = s_c2 / (double)M;
    *c2_v2 = s_c2v / (double)M;
    *qself = s_qs / (double)M;
}

/* ---------------- CLI parsing ---------------- */
static void default_params(Params *p) {
    memset(p, 0, sizeof(*p));
    p->model = MODEL_DIATOMIC;
    p->M = 500;
    p->na = 2;
    p->rho = 1.2;
    p->T = 1.0;
    p->seed = 42;
    p->sigma[0] = 0.85; p->sigma[1] = 1.15; p->sigma[2] = 1.0; p->sigma[3] = 1.0;
    p->bond_d = 0.55;
    p->l0[0] = 0.75; p->l0[1] = 1.0; p->l0[2] = 1.05;
    p->kb[0] = 80.0; p->kb[1] = 100.0; p->kb[2] = 140.0;
    p->k_theta = 30.0;
    p->theta0 = 105.0 * M_PI / 180.0;
    p->intra_wca = 1;
    p->tri_mode = TRI_FLIP_AFFINE;
    p->flip_group = FLIP_GROUP_A4;
    p->p_flip = 0.2;
    p->p_ccf = 0.0;
    p->ccf_alpha = 0.5;
    p->ccf_kcap = 2.0;
    p->delta_r = 0.12;
    p->delta_rot = 0.25;
    p->use_mol_tr = 0;
    p->eq_sweeps = 5000;
    p->prod_sweeps = 20000;
    p->sample_every = 100;
    p->init_mode = 0;
    p->pre_hot_sweeps = 1000;
    p->hot_T = 3.0;
    p->save_final = 0;
    p->dyn_mode = 0;
    p->q_atom = 7.4;
    p->q_cm = 5.0;
    p->no_pbc = 0;
    p->n_origins = 1;
    p->max_lag_sweeps = 0;
    strcpy(p->out_prefix, "");
    strcpy(p->init_file, "");
}

static void parse_sigma(const char *s, double out[4]) {
    double a=0.85, b=1.15, c=1.0, d=1.0;
    int n = sscanf(s, "%lf,%lf,%lf,%lf", &a, &b, &c, &d);
    if (n >= 1) out[0] = a;
    if (n >= 2) out[1] = b;
    if (n >= 3) out[2] = c;
    if (n >= 4) out[3] = d;
}

static int parse_args(int argc, char **argv, Params *p) {
    default_params(p);
    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "--model") && i+1 < argc) {
            const char *v = argv[++i];
            if (!strcmp(v, "diatomic")) { p->model = MODEL_DIATOMIC; p->na = 2; }
            else if (!strcmp(v, "tetra")) {
                p->model = MODEL_TETRA; p->na = 4;
                p->sigma[0] = 0.85; p->sigma[1] = 0.95; p->sigma[2] = 1.05; p->sigma[3] = 1.15;
                p->bond_d = 0.65;
            }
            else if (!strcmp(v, "tri_flex")) {
                p->model = MODEL_TRI_FLEX; p->na = 3;
                p->sigma[0] = 0.85; p->sigma[1] = 1.00; p->sigma[2] = 1.15;
            }
            else { fprintf(stderr, "Unknown model: %s\n", v); return -1; }
        }
        else if (!strcmp(argv[i], "--M") && i+1 < argc) p->M = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--rho") && i+1 < argc) p->rho = atof(argv[++i]);
        else if (!strcmp(argv[i], "--T") && i+1 < argc) p->T = atof(argv[++i]);
        else if (!strcmp(argv[i], "--seed") && i+1 < argc) p->seed = strtoull(argv[++i], NULL, 10);
        else if (!strcmp(argv[i], "--sigma") && i+1 < argc) parse_sigma(argv[++i], p->sigma);
        else if (!strcmp(argv[i], "--bond_d") && i+1 < argc) p->bond_d = atof(argv[++i]);
        else if (!strcmp(argv[i], "--l0") && i+1 < argc) {
            sscanf(argv[++i], "%lf,%lf", &p->l0[0], &p->l0[2]);
        }
        else if (!strcmp(argv[i], "--kb") && i+1 < argc) {
            sscanf(argv[++i], "%lf,%lf", &p->kb[0], &p->kb[2]);
        }
        else if (!strcmp(argv[i], "--k_theta") && i+1 < argc) p->k_theta = atof(argv[++i]);
        else if (!strcmp(argv[i], "--theta0_deg") && i+1 < argc) p->theta0 = atof(argv[++i]) * M_PI / 180.0;
        else if (!strcmp(argv[i], "--intra_wca") && i+1 < argc) p->intra_wca = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--tri_mode") && i+1 < argc) {
            const char *v = argv[++i];
            if (!strcmp(v, "naive")) p->tri_mode = TRI_FLIP_NAIVE;
            else if (!strcmp(v, "affine_nojac")) p->tri_mode = TRI_FLIP_AFFINE_NOJAC;
            else if (!strcmp(v, "affine")) p->tri_mode = TRI_FLIP_AFFINE;
            else { fprintf(stderr, "Unknown tri_mode: %s\n", v); return -1; }
        }
        else if (!strcmp(argv[i], "--flip_group") && i+1 < argc) {
            const char *v = argv[++i];
            if (!strcmp(v, "A4")) p->flip_group = FLIP_GROUP_A4;
            else if (!strcmp(v, "A4_dt")) p->flip_group = FLIP_GROUP_A4_DT;
            else if (!strcmp(v, "A4_3c")) p->flip_group = FLIP_GROUP_A4_3C;
            else if (!strcmp(v, "S4")) p->flip_group = FLIP_GROUP_S4;
            else { fprintf(stderr, "Unknown flip_group: %s\n", v); return -1; }
        }
        else if (!strcmp(argv[i], "--p_flip") && i+1 < argc) p->p_flip = atof(argv[++i]);
        else if (!strcmp(argv[i], "--p_ccf") && i+1 < argc) p->p_ccf = atof(argv[++i]);
        else if (!strcmp(argv[i], "--ccf_alpha") && i+1 < argc) p->ccf_alpha = atof(argv[++i]);
        else if (!strcmp(argv[i], "--ccf_kcap") && i+1 < argc) p->ccf_kcap = atof(argv[++i]);
        else if (!strcmp(argv[i], "--delta_r") && i+1 < argc) p->delta_r = atof(argv[++i]);
        else if (!strcmp(argv[i], "--delta_rot") && i+1 < argc) p->delta_rot = atof(argv[++i]);
        else if (!strcmp(argv[i], "--use_mol_tr") && i+1 < argc) p->use_mol_tr = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--eq") && i+1 < argc) p->eq_sweeps = atol(argv[++i]);
        else if (!strcmp(argv[i], "--prod") && i+1 < argc) p->prod_sweeps = atol(argv[++i]);
        else if (!strcmp(argv[i], "--sample") && i+1 < argc) p->sample_every = atol(argv[++i]);
        else if (!strcmp(argv[i], "--hot_T") && i+1 < argc) { p->hot_T = atof(argv[++i]); p->init_mode = 2; }
        else if (!strcmp(argv[i], "--pre_hot") && i+1 < argc) { p->pre_hot_sweeps = atol(argv[++i]); p->init_mode = 2; }
        else if (!strcmp(argv[i], "--init_file") && i+1 < argc) { strncpy(p->init_file, argv[++i], 255); p->init_mode = 1; }
        else if (!strcmp(argv[i], "--out") && i+1 < argc) strncpy(p->out_prefix, argv[++i], 255);
        else if (!strcmp(argv[i], "--save_final")) p->save_final = 1;
        else if (!strcmp(argv[i], "--dyn")) p->dyn_mode = 1;
        else if (!strcmp(argv[i], "--q_atom") && i+1 < argc) p->q_atom = atof(argv[++i]);
        else if (!strcmp(argv[i], "--q_cm") && i+1 < argc) p->q_cm = atof(argv[++i]);
        else if (!strcmp(argv[i], "--no_pbc")) p->no_pbc = 1;
        else if (!strcmp(argv[i], "--isolated")) { p->isolated_test = 1; p->no_pbc = 1; p->M = 1; }
        else if (!strcmp(argv[i], "--n_origins") && i+1 < argc) p->n_origins = atol(argv[++i]);
        else if (!strcmp(argv[i], "--max_lag") && i+1 < argc) p->max_lag_sweeps = atol(argv[++i]);
        else { fprintf(stderr, "Unknown arg: %s\n", argv[i]); return -1; }
    }
    p->N = p->M * p->na;
    return 0;
}

static double wall_sec(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

/* ---------------- Main ---------------- */
int main(int argc, char **argv) {
    Params p;
    if (parse_args(argc, argv, &p) != 0) return 1;

    Sys sys;
    sys_init(&sys, &p);

    /* Allocate CCF caches */
    int M = sys.p.M;
    double (*r_old_cache)[MAX_NATOMS_MOL][3] = malloc((size_t)M * sizeof(*r_old_cache));
    int (*s_old_cache)[MAX_NATOMS_MOL] = malloc((size_t)M * sizeof(*s_old_cache));
    double (*r_new_cache)[MAX_NATOMS_MOL][3] = malloc((size_t)M * sizeof(*r_new_cache));
    int (*s_new_cache)[MAX_NATOMS_MOL] = malloc((size_t)M * sizeof(*s_new_cache));
    double (*unw_cache)[MAX_NATOMS_MOL][3] = malloc((size_t)M * sizeof(*unw_cache));
    double *log_jac_cache = calloc((size_t)M, sizeof(double));
    double *dE_intra_cache = calloc((size_t)M, sizeof(double));
    int *touched = malloc((size_t)M * sizeof(int));

    double t0 = wall_sec();

    /* Initialization protocol */
    if (p.init_mode == 1 && p.init_file[0]) {
        int rc = load_config(&sys, p.init_file);
        if (rc != 0) {
            fprintf(stderr, "Failed to load %s (rc=%d)\n", p.init_file, rc);
            return 2;
        }
    } else if (p.init_mode == 2) {
        /* Hot pre-equilibration at hot_T, then quench to target T */
        double target_T = sys.p.T;
        sys.p.T = p.hot_T; sys.p.beta = 1.0 / p.hot_T;
        for (long sw = 0; sw < p.pre_hot_sweeps; sw++) {
            do_sweep(&sys, r_old_cache, s_old_cache, r_new_cache, s_new_cache,
                     unw_cache, log_jac_cache, dE_intra_cache, touched);
        }
        sys.p.T = target_T; sys.p.beta = 1.0 / target_T;
        /* Reset unwrapped coords after hot pre-eq so MSD starts cleanly */
    }

    /* Equilibration */
    for (long sw = 0; sw < p.eq_sweeps; sw++) {
        do_sweep(&sys, r_old_cache, s_old_cache, r_new_cache, s_new_cache,
                 unw_cache, log_jac_cache, dE_intra_cache, touched);
    }

    /* Recompute exact energy and check cell-list drift */
    double e_exact_after_eq = total_energy_exact(&sys, NULL, NULL);
    double drift_eq = fabs(e_exact_after_eq - sys.energy) / (double)sys.p.N;
    sys.energy = e_exact_after_eq;

    /* Reset counters and unwrapped coords for production */
    sys.acc_tr = sys.att_tr = sys.acc_rot = sys.att_rot = 0;
    sys.acc_flip = sys.att_flip = sys.acc_ccf = sys.att_ccf = 0;
    sys.sum_clust_size = 0.0; sys.att_ccf_nonempty = 0; sys.rej_domain = 0;

    /* Static accumulators */
    double sum_u = 0.0, sum_u2 = 0.0, sum_P = 0.0, sum_Q6 = 0.0, sum_S2 = 0.0, sum_fR = 0.0;
    double sum_ra = 0.0, sum_ra2 = 0.0, sum_rc = 0.0, sum_rc2 = 0.0, sum_th = 0.0, sum_th2 = 0.0;
    double sum_u_intra = 0.0;
    long n_stat = 0, n_struct = 0;

    int rdf_nbins = 120;
    double rdf_rmax = fmin(3.5, 0.5 * sys.p.L);
    double *gr = calloc((size_t)rdf_nbins, sizeof(double));
    int bond_nbins = 100;
    double *h_ra = calloc((size_t)bond_nbins, sizeof(double));
    double *h_rc = calloc((size_t)bond_nbins, sizeof(double));
    double *h_th = calloc((size_t)bond_nbins, sizeof(double));

    double q_list[16] = {2.0, 3.0, 4.0, 4.5, 5.0, 5.5, 6.0, 6.5, 7.0, 7.4, 7.8, 8.2, 9.0, 10.5, 12.0, 14.0};
    int nq = 16;
    double sq_atom[16] = {0}, sq_cm[16] = {0};

    /* Logarithmic lag-time schedule for dynamics */
    long lags[MAX_T_LAGS];
    int n_lags = 0;
    double *c_fsa = NULL, *c_fscm = NULL, *c_msda = NULL, *c_msdcm = NULL;
    double *c_c1 = NULL, *c_c2 = NULL, *c_c2v = NULL, *c_qs = NULL;
    long *c_cnt = NULL;
    Frame *origins = NULL;
    int n_orig = (int)p.n_origins;
    if (n_orig < 1) n_orig = 1;
    long orig_spacing = 0;
    if (p.dyn_mode) {
        long max_lag = (p.max_lag_sweeps > 0 && p.max_lag_sweeps <= p.prod_sweeps) ? p.max_lag_sweeps : p.prod_sweeps;
        lags[n_lags++] = 1;
        double cur = 1.0;
        while (n_lags < MAX_T_LAGS - 1) {
            double nxt = cur * 1.25;
            long ln = (long)llround(nxt);
            if (ln <= lags[n_lags - 1]) ln = lags[n_lags - 1] + 1;
            if (ln > max_lag) break;
            lags[n_lags++] = ln;
            cur = nxt;
        }
        if (lags[n_lags - 1] < max_lag && n_lags < MAX_T_LAGS) lags[n_lags++] = max_lag;

        if (n_orig > 1) {
            long spare = p.prod_sweeps - max_lag;
            if (spare > 0) orig_spacing = spare / (n_orig - 1);
            if (orig_spacing < 1) { n_orig = 1; orig_spacing = 0; }
        }
        c_fsa = calloc((size_t)n_lags, sizeof(double));
        c_fscm = calloc((size_t)n_lags, sizeof(double));
        c_msda = calloc((size_t)n_lags, sizeof(double));
        c_msdcm = calloc((size_t)n_lags, sizeof(double));
        c_c1 = calloc((size_t)n_lags, sizeof(double));
        c_c2 = calloc((size_t)n_lags, sizeof(double));
        c_c2v = calloc((size_t)n_lags, sizeof(double));
        c_qs = calloc((size_t)n_lags, sizeof(double));
        c_cnt = calloc((size_t)n_lags, sizeof(long));
        origins = calloc((size_t)n_orig, sizeof(Frame));
        for (int o = 0; o < n_orig; o++) {
            origins[o].t = -1;
            origins[o].pos_u = malloc((size_t)sys.p.N * 3 * sizeof(double));
            origins[o].cm_u = malloc((size_t)M * 3 * sizeof(double));
            origins[o].u1 = malloc((size_t)M * 3 * sizeof(double));
            origins[o].u2 = malloc((size_t)M * 3 * sizeof(double));
        }
    }
    Frame cur_fr = {0, NULL, NULL, NULL, NULL};
    if (p.dyn_mode) {
        cur_fr.pos_u = malloc((size_t)sys.p.N * 3 * sizeof(double));
        cur_fr.cm_u = malloc((size_t)M * 3 * sizeof(double));
        cur_fr.u1 = malloc((size_t)M * 3 * sizeof(double));
        cur_fr.u2 = malloc((size_t)M * 3 * sizeof(double));
        capture_frame(&sys, 0, &origins[0]);
    }

    FILE *f_ts = NULL;
    if (p.out_prefix[0]) {
        char path[320];
        snprintf(path, sizeof(path), "%s.ts.csv", p.out_prefix);
        f_ts = fopen(path, "w");
        if (f_ts) fprintf(f_ts, "sweep,u,fR,S2,ra,rc,theta_deg\n");
    }

    double t_prod0 = wall_sec();
    for (long sw = 1; sw <= p.prod_sweeps; sw++) {
        do_sweep(&sys, r_old_cache, s_old_cache, r_new_cache, s_new_cache,
                 unw_cache, log_jac_cache, dE_intra_cache, touched);

        if (p.dyn_mode) {
            /* Check if any origin wants this time sw */
            int need_cap = 0;
            if (n_orig > 1 && orig_spacing > 0) {
                for (int o = 1; o < n_orig; o++) {
                    if (sw == o * orig_spacing) { capture_frame(&sys, sw, &origins[o]); break; }
                }
            }
            for (int o = 0; o < n_orig; o++) {
                if (origins[o].t < 0) continue;
                long dt = sw - origins[o].t;
                if (dt <= 0) continue;
                /* Binary search dt in lags */
                int lo = 0, hi = n_lags - 1;
                while (lo <= hi) {
                    int mid = (lo + hi) >> 1;
                    if (lags[mid] == dt) { need_cap = 1; break; }
                    else if (lags[mid] < dt) lo = mid + 1;
                    else hi = mid - 1;
                }
                if (need_cap) break;
            }
            if (need_cap) {
                capture_frame(&sys, sw, &cur_fr);
                for (int o = 0; o < n_orig; o++) {
                    if (origins[o].t < 0) continue;
                    long dt = sw - origins[o].t;
                    int lo = 0, hi = n_lags - 1, found = -1;
                    while (lo <= hi) {
                        int mid = (lo + hi) >> 1;
                        if (lags[mid] == dt) { found = mid; break; }
                        else if (lags[mid] < dt) lo = mid + 1;
                        else hi = mid - 1;
                    }
                    if (found >= 0) {
                        double fsa, fscm, msda, msdcm, c1, c2, c2v, qs;
                        eval_correlators(&sys, &origins[o], &cur_fr, p.q_atom, p.q_cm,
                                         &fsa, &fscm, &msda, &msdcm, &c1, &c2, &c2v, &qs);
                        c_fsa[found] += fsa; c_fscm[found] += fscm;
                        c_msda[found] += msda; c_msdcm[found] += msdcm;
                        c_c1[found] += c1; c_c2[found] += c2; c_c2v[found] += c2v;
                        c_qs[found] += qs; c_cnt[found]++;
                    }
                }
            }
        }

        if (p.sample_every > 0 && (sw % p.sample_every == 0)) {
            double u = sys.energy / (double)sys.p.N;
            double fR = compute_chiral_frac(&sys);
            double S2 = compute_nematic_s2(&sys);
            sum_u += u; sum_u2 += u * u; sum_fR += fR; sum_S2 += S2;
            n_stat++;

            double ra_m = 0, rc_m = 0, th_m = 0;
            if (p.model == MODEL_TRI_FLEX) {
                for (int m = 0; m < M; m++) {
                    double r[3][3];
                    get_tri_local_pos(&sys, m, r);
                    double u0[3] = {r[0][0]-r[1][0], r[0][1]-r[1][1], r[0][2]-r[1][2]};
                    double u2[3] = {r[2][0]-r[1][0], r[2][1]-r[1][1], r[2][2]-r[1][2]};
                    double d0 = sqrt(dot3(u0, u0));
                    double d2 = sqrt(dot3(u2, u2));
                    double ct = dot3(u0, u2) / (d0 * d2);
                    if (ct > 1.0) ct = 1.0;
                    if (ct < -1.0) ct = -1.0;
                    double th = acos(ct);
                    int s0 = sys.species[3*m];
                    double rA = (s0 == 0) ? d0 : d2;
                    double rC = (s0 == 0) ? d2 : d0;
                    sum_ra += rA; sum_ra2 += rA * rA;
                    sum_rc += rC; sum_rc2 += rC * rC;
                    sum_th += th; sum_th2 += th * th;
                    ra_m += rA; rc_m += rC; th_m += th;
                    int ba = (int)((rA - 0.3) / 0.012);
                    int bc = (int)((rC - 0.3) / 0.012);
                    int bt = (int)(th / (M_PI / (double)bond_nbins));
                    if (ba >= 0 && ba < bond_nbins) h_ra[ba] += 1.0;
                    if (bc >= 0 && bc < bond_nbins) h_rc[bc] += 1.0;
                    if (bt >= 0 && bt < bond_nbins) h_th[bt] += 1.0;
                }
                ra_m /= M; rc_m /= M; th_m /= M;
            }
            if (f_ts) fprintf(f_ts, "%ld,%.8f,%.6f,%.6f,%.6f,%.6f,%.6f\n",
                              sw, u, fR, S2, ra_m, rc_m, th_m * 180.0 / M_PI);

            /* Heavy structural observables at most ~50 times */
            long struct_every = p.prod_sweeps / 50;
            if (struct_every < p.sample_every) struct_every = p.sample_every;
            if (!p.no_pbc && (sw % struct_every == 0 || sw == p.prod_sweeps)) {
                double e_in = 0.0;
                total_energy_exact(&sys, NULL, &e_in);
                sum_u_intra += e_in / (double)sys.p.N;
                sum_P += compute_pressure(&sys);
                sum_Q6 += compute_global_q6(&sys);
                compute_rdf(&sys, gr, rdf_nbins, rdf_rmax);
                compute_sq_shells(&sys, 0, q_list, nq, sq_atom);
                compute_sq_shells(&sys, 1, q_list, nq, sq_cm);
                n_struct++;
            }
        }
    }
    double t_prod1 = wall_sec();
    if (f_ts) fclose(f_ts);

    /* Final exact energy check */
    double e_exact_end = total_energy_exact(&sys, NULL, NULL);
    double drift_end = fabs(e_exact_end - sys.energy) / (double)sys.p.N;

    double mean_u = (n_stat > 0) ? sum_u / n_stat : sys.energy / sys.p.N;
    double var_u = (n_stat > 0) ? fmax(0.0, sum_u2 / n_stat - mean_u * mean_u) : 0.0;
    double cv_ex = (double)sys.p.N * var_u / (sys.p.T * sys.p.T);
    double mean_P = (n_struct > 0) ? sum_P / n_struct : 0.0;
    double mean_Q6 = (n_struct > 0) ? sum_Q6 / n_struct : 0.0;
    double mean_S2 = (n_stat > 0) ? sum_S2 / n_stat : 0.0;
    double mean_fR = (n_stat > 0) ? sum_fR / n_stat : 1.0;
    double mean_ui = (n_struct > 0) ? sum_u_intra / n_struct : 0.0;
    double denom_tri = (double)n_stat * (double)M;
    double mean_ra = (p.model == MODEL_TRI_FLEX && denom_tri > 0) ? sum_ra / denom_tri : 0.0;
    double mean_rc = (p.model == MODEL_TRI_FLEX && denom_tri > 0) ? sum_rc / denom_tri : 0.0;
    double sd_ra = (p.model == MODEL_TRI_FLEX && denom_tri > 0) ? sqrt(fmax(0.0, sum_ra2/denom_tri - mean_ra*mean_ra)) : 0.0;
    double sd_rc = (p.model == MODEL_TRI_FLEX && denom_tri > 0) ? sqrt(fmax(0.0, sum_rc2/denom_tri - mean_rc*mean_rc)) : 0.0;
    double mean_th = (p.model == MODEL_TRI_FLEX && denom_tri > 0) ? (sum_th / denom_tri) * 180.0 / M_PI : 0.0;
    double sd_th = (p.model == MODEL_TRI_FLEX && denom_tri > 0) ? sqrt(fmax(0.0, sum_th2/denom_tri - (sum_th/denom_tri)*(sum_th/denom_tri))) * 180.0 / M_PI : 0.0;

    double max_sq_a = 0.0, q_peak_a = 0.0, max_sq_cm = 0.0, q_peak_cm = 0.0;
    if (n_struct > 0) {
        for (int qi = 0; qi < nq; qi++) {
            double sa = sq_atom[qi] / n_struct;
            double sc = sq_cm[qi] / n_struct;
            if (sa > max_sq_a) { max_sq_a = sa; q_peak_a = q_list[qi]; }
            if (sc > max_sq_cm) { max_sq_cm = sc; q_peak_cm = q_list[qi]; }
        }
    }

    double t_tot = wall_sec() - t0;
    double t_prod = t_prod1 - t_prod0;

    printf("SUMMARY model=%d M=%d N=%d rho=%.4f T=%.4f L=%.5f seed=%llu "
           "p_flip=%.3f p_ccf=%.3f alpha=%.3f kcap=%.2f "
           "eq=%ld prod=%ld u=%.7f u_intra=%.7f cv_ex=%.6f P=%.5f Q6=%.5f S2=%.5f fR=%.6f "
           "ra=%.6f ra_sd=%.6f rc=%.6f rc_sd=%.6f th_deg=%.5f th_sd=%.5f "
           "acc_tr=%.4f acc_rot=%.4f acc_flip=%.4f acc_ccf=%.4f mean_csize=%.4f rej_dom=%ld "
           "Sq_peak_a=%.4f q_peak_a=%.2f Sq_peak_cm=%.4f q_peak_cm=%.2f "
           "drift_eq=%.2e drift_end=%.2e wall_prod=%.3f wall_tot=%.3f\n",
           (int)p.model, M, sys.p.N, p.rho, p.T, sys.p.L, (unsigned long long)p.seed,
           p.p_flip, p.p_ccf, p.ccf_alpha, p.ccf_kcap,
           p.eq_sweeps, p.prod_sweeps, mean_u, mean_ui, cv_ex, mean_P, mean_Q6, mean_S2, mean_fR,
           mean_ra, sd_ra, mean_rc, sd_rc, mean_th, sd_th,
           sys.att_tr ? (double)sys.acc_tr / sys.att_tr : 0.0,
           sys.att_rot ? (double)sys.acc_rot / sys.att_rot : 0.0,
           sys.att_flip ? (double)sys.acc_flip / sys.att_flip : 0.0,
           sys.att_ccf ? (double)sys.acc_ccf / sys.att_ccf : 0.0,
           sys.att_ccf_nonempty ? sys.sum_clust_size / sys.att_ccf_nonempty : 0.0,
           sys.rej_domain,
           max_sq_a, q_peak_a, max_sq_cm, q_peak_cm,
           drift_eq, drift_end, t_prod, t_tot);

    /* Write output files if prefix set */
    if (p.out_prefix[0]) {
        char path[320];
        if (!p.no_pbc && n_struct > 0) {
            snprintf(path, sizeof(path), "%s.gr.csv", p.out_prefix);
            FILE *fg = fopen(path, "w");
            if (fg) {
                fprintf(fg, "r,g\n");
                double dr = rdf_rmax / (double)rdf_nbins;
                for (int b = 0; b < rdf_nbins; b++) {
                    double r = (b + 0.5) * dr;
                    double rlo = b * dr, rhi = (b + 1) * dr;
                    double shell_vol = (4.0 / 3.0) * M_PI * (rhi*rhi*rhi - rlo*rlo*rlo);
                    double norm = (double)n_struct * (double)sys.p.N * p.rho * shell_vol;
                    fprintf(fg, "%.5f,%.7f\n", r, gr[b] / norm);
                }
                fclose(fg);
            }
            snprintf(path, sizeof(path), "%s.sq.csv", p.out_prefix);
            FILE *fsq = fopen(path, "w");
            if (fsq) {
                fprintf(fsq, "q,Sq_atom,Sq_cm\n");
                for (int qi = 0; qi < nq; qi++)
                    fprintf(fsq, "%.3f,%.7f,%.7f\n", q_list[qi], sq_atom[qi] / n_struct, sq_cm[qi] / n_struct);
                fclose(fsq);
            }
        }
        if (p.model == MODEL_TRI_FLEX && denom_tri > 0) {
            snprintf(path, sizeof(path), "%s.intra.csv", p.out_prefix);
            FILE *fi = fopen(path, "w");
            if (fi) {
                fprintf(fi, "r,P_rA,P_rC,theta_deg,P_theta\n");
                for (int b = 0; b < bond_nbins; b++) {
                    double r = 0.3 + (b + 0.5) * 0.012;
                    double th_d = (b + 0.5) * (180.0 / (double)bond_nbins);
                    fprintf(fi, "%.5f,%.7f,%.7f,%.4f,%.7f\n",
                            r, h_ra[b] / (denom_tri * 0.012), h_rc[b] / (denom_tri * 0.012),
                            th_d, h_th[b] / (denom_tri * (M_PI / (double)bond_nbins)));
                }
                fclose(fi);
            }
        }
        if (p.dyn_mode) {
            snprintf(path, sizeof(path), "%s.dyn.csv", p.out_prefix);
            FILE *fd = fopen(path, "w");
            if (fd) {
                fprintf(fd, "lag,cnt,Fs_atom,Fs_cm,MSD_atom,MSD_cm,C1,C2,C2_v2,Q_self\n");
                for (int li = 0; li < n_lags; li++) {
                    if (c_cnt[li] == 0) continue;
                    double invc = 1.0 / (double)c_cnt[li];
                    fprintf(fd, "%ld,%ld,%.7f,%.7f,%.7f,%.7f,%.7f,%.7f,%.7f,%.7f\n",
                            lags[li], c_cnt[li],
                            c_fsa[li]*invc, c_fscm[li]*invc,
                            c_msda[li]*invc, c_msdcm[li]*invc,
                            c_c1[li]*invc, c_c2[li]*invc, c_c2v[li]*invc, c_qs[li]*invc);
                }
                fclose(fd);
            }
        }
        if (p.save_final) {
            snprintf(path, sizeof(path), "%s.cfg", p.out_prefix);
            save_config(&sys, path);
        }
    }

    if (p.dyn_mode) {
        for (int o = 0; o < n_orig; o++) {
            free(origins[o].pos_u); free(origins[o].cm_u); free(origins[o].u1); free(origins[o].u2);
        }
        free(origins);
        free(cur_fr.pos_u); free(cur_fr.cm_u); free(cur_fr.u1); free(cur_fr.u2);
        free(c_fsa); free(c_fscm); free(c_msda); free(c_msdcm);
        free(c_c1); free(c_c2); free(c_c2v); free(c_qs); free(c_cnt);
    }
    free(gr); free(h_ra); free(h_rc); free(h_th);
    free(r_old_cache); free(s_old_cache); free(r_new_cache); free(s_new_cache); free(unw_cache);
    free(log_jac_cache); free(dE_intra_cache); free(touched);
    sys_free(&sys);
    return 0;
}
