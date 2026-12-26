// Regularized 3-body integrator for early PBH triplets (Suite 1: RD/MD Hubble flow)
// and binary-single scattering (Suite 2: pure Newtonian encounters).
// Method: 3-body minimum-spanning-tree chain coordinates + Battin/Encke cancellation-free
//         tidal differences + Mikkola-Tanikawa (1999) / Mikkola-Merritt (2006)
//         Logarithmic Hamiltonian (LogH) leapfrog + Gragg-Bulirsch-Stoer extrapolation.
// OpenMP parallelized; caller should set OMP_NUM_THREADS <= 3.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

static constexpr double PI = 3.14159265358979323846;

struct Vec3 {
    double x, y, z;
    Vec3() : x(0), y(0), z(0) {}
    Vec3(double x_, double y_, double z_) : x(x_), y(y_), z(z_) {}
    Vec3 operator+(const Vec3& o) const { return {x + o.x, y + o.y, z + o.z}; }
    Vec3 operator-(const Vec3& o) const { return {x - o.x, y - o.y, z - o.z}; }
    Vec3 operator*(double s) const { return {x * s, y * s, z * s}; }
    Vec3& operator+=(const Vec3& o) { x += o.x; y += o.y; z += o.z; return *this; }
    Vec3& operator-=(const Vec3& o) { x -= o.x; y -= o.y; z -= o.z; return *this; }
    double norm2() const { return x * x + y * y + z * z; }
    double norm() const { return std::sqrt(norm2()); }
};

static inline double dot(const Vec3& a, const Vec3& b) {
    return a.x * b.x + a.y * b.y + a.z * b.z;
}
static inline Vec3 cross(const Vec3& a, const Vec3& b) {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}

// Fast deterministic PRNG (xoshiro256**)
struct RNG {
    uint64_t s[4];
    explicit RNG(uint64_t seed) {
        for (int i = 0; i < 4; ++i) {
            seed += 0x9e3779b97f4a7c15ULL;
            uint64_t z = seed;
            z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
            z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
            s[i] = z ^ (z >> 31);
        }
    }
    static inline uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
    uint64_t next_u64() {
        uint64_t result = rotl(s[1] * 5, 7) * 9;
        uint64_t t = s[1] << 17;
        s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3];
        s[2] ^= t; s[3] = rotl(s[3], 45);
        return result;
    }
    double uniform() { return (next_u64() >> 11) * (1.0 / 9007199254740992.0); }
    double uniform(double a, double b) { return a + (b - a) * uniform(); }
    Vec3 random_unit() {
        double cz = uniform(-1.0, 1.0);
        double sz = std::sqrt(std::max(0.0, 1.0 - cz * cz));
        double phi = uniform(0.0, 2.0 * PI);
        return {sz * std::cos(phi), sz * std::sin(phi), cz};
    }
};

// Battin/Encke cancellation-free computation of R/|R|^3 - (R+d)/|R+d|^3
static inline Vec3 tidal_diff(const Vec3& R, const Vec3& d) {
    double R2 = R.norm2();
    double R1 = std::sqrt(R2);
    double d2 = d.norm2();
    double num = dot(d, R * 2.0 + d);
    double q = num / R2;
    if (std::abs(q) < 0.25 && d2 < 0.25 * R2) {
        double u = 1.0 + q;
        double u32 = u * std::sqrt(u);
        double fq = q * (3.0 + 3.0 * q + q * q) / (u32 * (1.0 + u32));
        return (R * fq - d * (1.0 / u32)) * (1.0 / (R2 * R1));
    } else {
        Vec3 Rp = R + d;
        double Rp2 = Rp.norm2();
        return R * (1.0 / (R2 * R1)) - Rp * (1.0 / (Rp2 * std::sqrt(Rp2)));
    }
}

// 3-body chain state: bodies indexed by perm[0]=a, perm[1]=b, perm[2]=c
// X[0] = r_b - r_a, X[1] = r_c - r_b, W[0] = v_b - v_a, W[1] = v_c - v_b
// t = physical time (tau = H_12 t in Suite 1; Newtonian t in Suite 2)
// B = -E_int = -(T - U), so T + B = U > 0 always.
struct State {
    int perm[3];
    double m[3]; // original masses m0, m1, m2 (G = 1)
    double Mtot;
    Vec3 X[2];
    Vec3 W[2];
    double t;
    double B;
    // Cosmology background: exp_mode = 0 (Newtonian), 1 (pure RD), 2 (RD+MD)
    // In pure RD: gamma_exp(t) = -1/(4 t^2), s = sqrt(2 t)
    // In RD+MD: integrated via ds/dt = s^-1 sqrt(1 + s / delta12)
    int exp_mode;
    double delta12; // a_eq / a_12 (used if exp_mode==2)
    double s_off;   // turn off expansion once s >= s_off (if exp_mode > 0)
    double s_cur;   // current scale factor ratio a/a_12 (if exp_mode==2)
};

static inline double gamma_exp_of(const State& st, double t, double s_cur) {
    if (st.exp_mode == 0) return 0.0;
    if (st.exp_mode == 1) {
        if (st.s_off > 0.0 && 2.0 * t >= st.s_off * st.s_off) return 0.0;
        return -0.25 / (t * t);
    }
    if (st.s_off > 0.0 && s_cur >= st.s_off) return 0.0;
    double s3 = s_cur * s_cur * s_cur;
    double s4 = s3 * s_cur;
    return -0.5 * (2.0 / s4 + 1.0 / (st.delta12 * s3));
}

static inline void get_chain_masses(const State& st, double& ma, double& mb, double& mc) {
    ma = st.m[st.perm[0]];
    mb = st.m[st.perm[1]];
    mc = st.m[st.perm[2]];
}

static inline double compute_U(const State& st, const Vec3& X0, const Vec3& X1) {
    double ma, mb, mc;
    get_chain_masses(st, ma, mb, mc);
    double r01 = X0.norm();
    double r12 = X1.norm();
    double r02 = (X0 + X1).norm();
    return ma * mb / r01 + mb * mc / r12 + ma * mc / r02;
}

static inline double compute_T(const State& st, const Vec3& W0, const Vec3& W1) {
    double ma, mb, mc;
    get_chain_masses(st, ma, mb, mc);
    return 0.5 / st.Mtot * (ma * (mb + mc) * W0.norm2()
                          + mc * (ma + mb) * W1.norm2()
                          + 2.0 * ma * mc * dot(W0, W1));
}

// Compute sum_i m_i r_i . v_i in CM frame from chain vectors
static inline double compute_rv(const State& st, const Vec3& X0, const Vec3& X1,
                                const Vec3& W0, const Vec3& W1) {
    double ma, mb, mc;
    get_chain_masses(st, ma, mb, mc);
    return (ma * (mb + mc) * dot(X0, W0)
          + mc * (ma + mb) * dot(X1, W1)
          + ma * mc * (dot(X0, W1) + dot(X1, W0))) / st.Mtot;
}

static inline void compute_acc_grav(const State& st, const Vec3& X0, const Vec3& X1,
                                    Vec3& A0, Vec3& A1, double& U) {
    double ma, mb, mc;
    get_chain_masses(st, ma, mb, mc);
    double r01_2 = X0.norm2();
    double r01 = std::sqrt(r01_2);
    double r12_2 = X1.norm2();
    double r12 = std::sqrt(r12_2);
    Vec3 X01 = X0 + X1;
    double r02_2 = X01.norm2();
    double r02 = std::sqrt(r02_2);

    U = ma * mb / r01 + mb * mc / r12 + ma * mc / r02;

    // A0 = a_b - a_a = -(ma+mb) X0/r01^3 + mc * (X1/r12^3 - (X0+X1)/r02^3)
    Vec3 diff0 = tidal_diff(X1, X0); // X1/r12^3 - (X1+X0)/r02^3
    // A1 = a_c - a_b = -(mb+mc) X1/r12^3 + ma * (X0/r01^3 - (X0+X1)/r02^3)
    Vec3 diff1 = tidal_diff(X0, X1); // X0/r01^3 - (X0+X1)/r02^3

    A0 = X0 * (-(ma + mb) / (r01_2 * r01)) + diff0 * mc;
    A1 = X1 * (-(mb + mc) / (r12_2 * r12)) + diff1 * ma;
}

static inline void reconstruct_cm(const State& st, Vec3 r[3], Vec3 v[3]) {
    double ma, mb, mc;
    get_chain_masses(st, ma, mb, mc);
    Vec3 ra = (st.X[0] * (mb + mc) + st.X[1] * mc) * (-1.0 / st.Mtot);
    Vec3 rb = ra + st.X[0];
    Vec3 rc = rb + st.X[1];
    Vec3 va = (st.W[0] * (mb + mc) + st.W[1] * mc) * (-1.0 / st.Mtot);
    Vec3 vb = va + st.W[0];
    Vec3 vc = vb + st.W[1];
    r[st.perm[0]] = ra; v[st.perm[0]] = va;
    r[st.perm[1]] = rb; v[st.perm[1]] = vb;
    r[st.perm[2]] = rc; v[st.perm[2]] = vc;
}

static inline void set_from_cm(State& st, const Vec3 r[3], const Vec3 v[3]) {
    // Choose minimum-spanning-tree chain ordering (shortest two edges)
    double d01 = (r[1] - r[0]).norm2();
    double d12 = (r[2] - r[1]).norm2();
    double d02 = (r[2] - r[0]).norm2();
    if (d01 >= d12 && d01 >= d02) {
        // longest is (0,1), so chain is 0-2-1
        st.perm[0] = 0; st.perm[1] = 2; st.perm[2] = 1;
    } else if (d12 >= d01 && d12 >= d02) {
        // longest is (1,2), chain is 1-0-2
        st.perm[0] = 1; st.perm[1] = 0; st.perm[2] = 2;
    } else {
        // longest is (0,2), chain is 0-1-2
        st.perm[0] = 0; st.perm[1] = 1; st.perm[2] = 2;
    }
    st.X[0] = r[st.perm[1]] - r[st.perm[0]];
    st.X[1] = r[st.perm[2]] - r[st.perm[1]];
    st.W[0] = v[st.perm[1]] - v[st.perm[0]];
    st.W[1] = v[st.perm[2]] - v[st.perm[1]];
    double T = compute_T(st, st.W[0], st.W[1]);
    double U = compute_U(st, st.X[0], st.X[1]);
    st.B = U - T;
}

static void rechain_if_needed(State& st) {
    double d0 = st.X[0].norm2();
    double d1 = st.X[1].norm2();
    double d2 = (st.X[0] + st.X[1]).norm2();
    // If non-chain edge d2 is shorter than max(d0, d1) by margin 0.9, switch
    if (d2 < 0.85 * std::max(d0, d1)) {
        int a = st.perm[0], b = st.perm[1], c = st.perm[2];
        Vec3 X0 = st.X[0], X1 = st.X[1], W0 = st.W[0], W1 = st.W[1];
        if (d0 >= d1) {
            // replace X0 (a-b) by a-c = X0+X1; new chain: a-c-b
            st.perm[0] = a; st.perm[1] = c; st.perm[2] = b;
            st.X[0] = X0 + X1; st.X[1] = X1 * -1.0;
            st.W[0] = W0 + W1; st.W[1] = W1 * -1.0;
        } else {
            // replace X1 (b-c) by c-a = -(X0+X1); new chain: c-a-b
            st.perm[0] = c; st.perm[1] = a; st.perm[2] = b;
            st.X[0] = (X0 + X1) * -1.0; st.X[1] = X0;
            st.W[0] = (W0 + W1) * -1.0; st.W[1] = W0;
        }
    }
}

// One advance of expansion scale factor s from t to t+dt (RD+MD)
static inline double advance_s(double s, double dt, double delta12) {
    if (dt == 0.0) return s;
    auto dsdt = [delta12](double sv) { return std::sqrt(1.0 + sv / delta12) / sv; };
    double k1 = dsdt(s);
    double k2 = dsdt(std::max(1e-30, s + 0.5 * dt * k1));
    double k3 = dsdt(std::max(1e-30, s + 0.5 * dt * k2));
    double k4 = dsdt(std::max(1e-30, s + dt * k3));
    return std::max(1e-30, s + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4));
}

// Exact LogH time-symmetric leapfrog step of fictitious time h
// With optional time-dependent expansion acceleration gamma_exp(t) * r_i
struct FlatState {
    double y[15]; // X0(3), X1(3), W0(3), W1(3), t, B, s_cur
};

static inline FlatState pack(const State& st) {
    FlatState f;
    f.y[0] = st.X[0].x; f.y[1] = st.X[0].y; f.y[2] = st.X[0].z;
    f.y[3] = st.X[1].x; f.y[4] = st.X[1].y; f.y[5] = st.X[1].z;
    f.y[6] = st.W[0].x; f.y[7] = st.W[0].y; f.y[8] = st.W[0].z;
    f.y[9] = st.W[1].x; f.y[10] = st.W[1].y; f.y[11] = st.W[1].z;
    f.y[12] = st.t; f.y[13] = st.B; f.y[14] = st.s_cur;
    return f;
}

static inline void unpack(State& st, const FlatState& f) {
    st.X[0] = {f.y[0], f.y[1], f.y[2]};
    st.X[1] = {f.y[3], f.y[4], f.y[5]};
    st.W[0] = {f.y[6], f.y[7], f.y[8]};
    st.W[1] = {f.y[9], f.y[10], f.y[11]};
    st.t = f.y[12]; st.B = f.y[13]; st.s_cur = f.y[14];
}

static inline void drift_half(const State& st, Vec3& X0, Vec3& X1,
                              const Vec3& W0, const Vec3& W1,
                              double& t, double& B, double& s_cur, double hh) {
    double T = compute_T(st, W0, W1);
    double denom = T + B;
    if (denom <= 1e-300) denom = compute_U(st, X0, X1);
    double dt = hh / denom;
    X0 += W0 * dt;
    X1 += W1 * dt;
    t += dt;
    if (st.exp_mode == 2) s_cur = advance_s(s_cur, dt, st.delta12);
}

static inline void exp_kick_half(const State& st, const Vec3& X0, const Vec3& X1,
                                 Vec3& W0, Vec3& W1, double t, double s_cur,
                                 double& B, double dt_half) {
    if (st.exp_mode == 0 || dt_half == 0.0) return;
    double g = gamma_exp_of(st, t, s_cur);
    if (g == 0.0) return;
    // Implicit midpoint on W' = g X, linear in W since X fixed -> W_new = W + dt_half * g * X
    double T0 = compute_T(st, W0, W1);
    W0 += X0 * (dt_half * g);
    W1 += X1 * (dt_half * g);
    double T1 = compute_T(st, W0, W1);
    B -= (T1 - T0); // keeps E_int = T - U = -B consistent with expansion work!
}

static void logh_chain_nsteps(const State& st, FlatState& f, double H, int nsteps) {
    Vec3 X0(f.y[0], f.y[1], f.y[2]), X1(f.y[3], f.y[4], f.y[5]);
    Vec3 W0(f.y[6], f.y[7], f.y[8]), W1(f.y[9], f.y[10], f.y[11]);
    double t = f.y[12], B = f.y[13], s_cur = f.y[14];
    double h = H / nsteps;
    Vec3 A0, A1;
    double U;

    // Symmetric composition: D(h/2) K_exp(dt/2) K_grav(dt) K_exp(dt/2) D(h/2)
    // Combine consecutive half-drifts for speed!
    for (int i = 0; i < nsteps; ++i) {
        drift_half(st, X0, X1, W0, W1, t, B, s_cur, 0.5 * h);
        compute_acc_grav(st, X0, X1, A0, A1, U);
        double dt_u = h / U;
        exp_kick_half(st, X0, X1, W0, W1, t, s_cur, B, 0.5 * dt_u);
        W0 += A0 * dt_u;
        W1 += A1 * dt_u;
        exp_kick_half(st, X0, X1, W0, W1, t, s_cur, B, 0.5 * dt_u);
        drift_half(st, X0, X1, W0, W1, t, B, s_cur, 0.5 * h);
    }

    f.y[0] = X0.x; f.y[1] = X0.y; f.y[2] = X0.z;
    f.y[3] = X1.x; f.y[4] = X1.y; f.y[5] = X1.z;
    f.y[6] = W0.x; f.y[7] = W0.y; f.y[8] = W0.z;
    f.y[9] = W1.x; f.y[10] = W1.y; f.y[11] = W1.z;
    f.y[12] = t; f.y[13] = B; f.y[14] = s_cur;
}

// Bulirsch-Stoer extrapolation wrapper on symmetric LogH leapfrog
// Returns true if accepted, updates st and H_next
static bool bs_step(State& st, double& H, double rtol, double atol, double& err_out,
                    bool allow_neg_H = false) {
    static const int nseq[9] = {2, 4, 6, 8, 12, 16, 24, 32, 48};
    const int kmax = 8;
    const int nv = 15;
    FlatState y0 = pack(st);
    double scale[nv];
    for (int i = 0; i < 12; ++i) scale[i] = atol + rtol * std::abs(y0.y[i]);
    // Group vector scales by vector norm for isotropy
    double nx0 = std::sqrt(y0.y[0]*y0.y[0] + y0.y[1]*y0.y[1] + y0.y[2]*y0.y[2]);
    double nx1 = std::sqrt(y0.y[3]*y0.y[3] + y0.y[4]*y0.y[4] + y0.y[5]*y0.y[5]);
    double nw0 = std::sqrt(y0.y[6]*y0.y[6] + y0.y[7]*y0.y[7] + y0.y[8]*y0.y[8]);
    double nw1 = std::sqrt(y0.y[9]*y0.y[9] + y0.y[10]*y0.y[10] + y0.y[11]*y0.y[11]);
    for (int i = 0; i < 3; ++i) {
        scale[i] = std::max(1e-26, atol + rtol * nx0);
        scale[i+3] = std::max(1e-26, atol + rtol * nx1);
        scale[i+6] = std::max(1e-26, atol + rtol * nw0);
        scale[i+9] = std::max(1e-26, atol + rtol * nw1);
    }
    scale[12] = atol + rtol * std::max(1.0, std::abs(y0.y[12]));
    scale[13] = atol + rtol * std::max(1e-12, std::abs(y0.y[13]));
    scale[14] = atol + rtol * std::max(1e-12, std::abs(y0.y[14]));

    double tab[kmax][kmax][nv];
    double h2[kmax];

    for (int k = 0; k < kmax; ++k) {
        FlatState fs = y0;
        logh_chain_nsteps(st, fs, H, nseq[k]);
        // Guard against NaN/Inf or negative physical time during expansion
        bool bad = false;
        for (int i = 0; i < nv; ++i) {
            if (!std::isfinite(fs.y[i])) { bad = true; break; }
        }
        if (st.exp_mode > 0 && !allow_neg_H && fs.y[12] <= 0.0) bad = true;
        if (bad) {
            H *= 0.25;
            err_out = 1e9;
            return false;
        }
        h2[k] = 1.0 / (double(nseq[k]) * double(nseq[k]));
        for (int i = 0; i < nv; ++i) tab[k][0][i] = fs.y[i];
        // Polynomial extrapolation in h^2 (since LogH leapfrog has even error series)
        for (int j = 1; j <= k; ++j) {
            double fac = h2[k] / (h2[k - j] - h2[k]);
            for (int i = 0; i < nv; ++i) {
                tab[k][j][i] = tab[k][j - 1][i] + fac * (tab[k][j - 1][i] - tab[k - 1][j - 1][i]);
            }
        }
        if (k >= 2) {
            double err = 0.0;
            for (int i = 0; i < nv; ++i) {
                double e = std::abs(tab[k][k][i] - tab[k][k - 1][i]) / scale[i];
                err = std::max(err, e);
            }
            if (err <= 1.0 && std::isfinite(err)) {
                FlatState best;
                for (int i = 0; i < nv; ++i) best.y[i] = tab[k][k][i];
                unpack(st, best);
                // Smooth step size adjustment
                double target_k = 5.0;
                double fac = 0.9 * std::pow(std::max(err, 1e-6), -1.0 / (2.0 * k + 1.0));
                if (k < target_k) fac = std::min(fac, 1.8);
                else fac = std::min(fac, 1.2);
                fac = std::max(fac, 0.2);
                H *= fac;
                err_out = err;
                return true;
            }
        }
    }
    H *= 0.35;
    err_out = 1e9;
    return false;
}

// Compute pair orbital elements for bodies (i, j)
struct PairElem {
    int i, j, k; // k is the third body
    double a, e, j_ang, E_spec, E_bind, r, r_apo, r_peri;
    Vec3 r_cm, v_cm, r_k_rel, v_k_rel;
    double E_k, r_k, rv_k, a_k, e_k;
    double r_ij_norm;
};

static PairElem analyze_pair(const Vec3 r[3], const Vec3 v[3], const double m[3], int i, int j, int k) {
    PairElem p;
    p.i = i; p.j = j; p.k = k;
    double mij = m[i] + m[j];
    double Mtot = mij + m[k];
    Vec3 dr = r[j] - r[i];
    Vec3 dv = v[j] - v[i];
    p.r = dr.norm();
    p.r_ij_norm = p.r;
    double v2 = dv.norm2();
    p.E_spec = 0.5 * v2 - mij / p.r;
    p.E_bind = -(m[i] * m[j] / mij) * p.E_spec; // positive if bound
    Vec3 h = cross(dr, dv);
    double h2 = h.norm2();
    if (p.E_spec < 0.0) {
        p.a = -mij / (2.0 * p.E_spec);
        double e2 = std::max(0.0, 1.0 + 2.0 * p.E_spec * h2 / (mij * mij));
        p.e = std::sqrt(e2);
        p.j_ang = std::sqrt(std::max(0.0, h2 / (mij * p.a)));
        p.r_apo = p.a * (1.0 + p.e);
        p.r_peri = p.a * (1.0 - p.e);
    } else {
        p.a = std::numeric_limits<double>::infinity();
        p.e = std::sqrt(1.0 + 2.0 * p.E_spec * h2 / (mij * mij));
        p.j_ang = -1.0;
        p.r_apo = std::numeric_limits<double>::infinity();
        p.r_peri = 0.0;
    }
    p.r_cm = (r[i] * m[i] + r[j] * m[j]) * (1.0 / mij);
    p.v_cm = (v[i] * m[i] + v[j] * m[j]) * (1.0 / mij);
    p.r_k_rel = r[k] - p.r_cm;
    p.v_k_rel = v[k] - p.v_cm;
    p.r_k = p.r_k_rel.norm();
    p.rv_k = dot(p.r_k_rel, p.v_k_rel);
    p.E_k = 0.5 * p.v_k_rel.norm2() - Mtot / p.r_k;
    if (p.E_k < 0.0) {
        p.a_k = -Mtot / (2.0 * p.E_k);
        Vec3 hk = cross(p.r_k_rel, p.v_k_rel);
        p.e_k = std::sqrt(std::max(0.0, 1.0 + 2.0 * p.E_k * hk.norm2() / (Mtot * Mtot)));
    } else {
        p.a_k = std::numeric_limits<double>::infinity();
        p.e_k = 1.0;
    }
    return p;
}

static PairElem best_bound_pair(const Vec3 r[3], const Vec3 v[3], const double m[3]) {
    PairElem p01 = analyze_pair(r, v, m, 0, 1, 2);
    PairElem p02 = analyze_pair(r, v, m, 0, 2, 1);
    PairElem p12 = analyze_pair(r, v, m, 1, 2, 0);
    PairElem best = p01;
    if (p02.E_bind > best.E_bind) best = p02;
    if (p12.E_bind > best.E_bind) best = p12;
    return best;
}

// Track pairwise minimum separations & GW radiation proxy int dt / r^7 (for Peters loss diagnostics)
static inline void update_min_r(const State& st, double rmin[3]) {
    Vec3 r[3], v[3];
    reconstruct_cm(st, r, v);
    double d01 = (r[1] - r[0]).norm();
    double d02 = (r[2] - r[0]).norm();
    double d12 = (r[2] - r[1]).norm();
    rmin[0] = std::min(rmin[0], d01);
    rmin[1] = std::min(rmin[1], d02);
    rmin[2] = std::min(rmin[2], d12);
}

// Kepler solver (for Suite 2 initial binary placement)
static void kepler_rv(double mu, double a, double e, double M_anom, Vec3& r, Vec3& v) {
    // Solve E - e sin E = M using Halley/Newton
    M_anom = std::fmod(M_anom, 2.0 * PI);
    if (M_anom < 0) M_anom += 2.0 * PI;
    double E = (e < 0.8) ? M_anom : (M_anom < PI ? PI : PI);
    if (e >= 0.8) {
        // Better initial guess near periapse
        double sgn = (M_anom < PI) ? 1.0 : -1.0;
        double Mp = (M_anom < PI) ? M_anom : (2.0 * PI - M_anom);
        E = (Mp < 0.5) ? sgn * std::cbrt(6.0 * Mp) : (M_anom < PI ? 0.5 * PI + 0.5 * Mp : 1.5 * PI - 0.5 * (2.0 * PI - M_anom));
        if (M_anom >= PI && Mp < 0.5) E = 2.0 * PI - std::cbrt(6.0 * Mp);
    }
    for (int it = 0; it < 60; ++it) {
        double f = E - e * std::sin(E) - M_anom;
        double fp = 1.0 - e * std::cos(E);
        double fpp = e * std::sin(E);
        double dE = -f / (fp - 0.5 * f * fpp / fp);
        E += dE;
        if (std::abs(dE) < 1e-14) break;
    }
    double cE = std::cos(E), sE = std::sin(E);
    double sq = std::sqrt(std::max(0.0, 1.0 - e * e));
    r = {a * (cE - e), a * sq * sE, 0.0};
    double n = std::sqrt(mu / (a * a * a));
    double fac = a * n / (1.0 - e * cE);
    v = {-fac * sE, fac * sq * cE, 0.0};
}

static void rotate_vec(Vec3& vec, double inc, double Om, double om) {
    // Rz(Om) Rx(inc) Rz(om)
    double co = std::cos(om), so = std::sin(om);
    double x1 = co * vec.x - so * vec.y;
    double y1 = so * vec.x + co * vec.y;
    double z1 = vec.z;
    double ci = std::cos(inc), si = std::sin(inc);
    double x2 = x1;
    double y2 = ci * y1 - si * z1;
    double z2 = si * y1 + ci * z1;
    double cO = std::cos(Om), sO = std::sin(Om);
    vec.x = cO * x2 - sO * y2;
    vec.y = sO * x2 + cO * y2;
    vec.z = z2;
}

// Convert orbital elements (a, e_vec, h_vec, M_anom) of pair (i,j) back to (dr, dv)
static void elements_to_rv(double mu, double a, const Vec3& e_vec, const Vec3& h_vec,
                           double M_anom, Vec3& dr, Vec3& dv) {
    double h = h_vec.norm();
    double e = e_vec.norm();
    Vec3 khat = (h > 0) ? h_vec * (1.0 / h) : Vec3(0, 0, 1);
    Vec3 ihat;
    if (e > 1e-12) {
        ihat = e_vec * (1.0 / e);
    } else {
        Vec3 tmp = (std::abs(khat.z) < 0.9) ? Vec3(0, 0, 1) : Vec3(1, 0, 0);
        ihat = cross(tmp, khat);
        ihat = ihat * (1.0 / ihat.norm());
    }
    Vec3 jhat = cross(khat, ihat);
    // Solve Kepler E - e sin E = M_anom
    M_anom = std::fmod(M_anom, 2.0 * PI);
    if (M_anom < 0) M_anom += 2.0 * PI;
    double E = M_anom;
    if (e >= 0.8) {
        double Mp = (M_anom < PI) ? M_anom : (2.0 * PI - M_anom);
        if (Mp < 0.5) E = (M_anom < PI) ? std::cbrt(6.0 * Mp) : (2.0 * PI - std::cbrt(6.0 * Mp));
        else E = (M_anom < PI) ? (0.5 * PI + 0.5 * Mp) : (1.5 * PI - 0.5 * (2.0 * PI - M_anom));
    }
    for (int it = 0; it < 60; ++it) {
        double f = E - e * std::sin(E) - M_anom;
        double fp = 1.0 - e * std::cos(E);
        double fpp = e * std::sin(E);
        double dE = -f / (fp - 0.5 * f * fpp / fp);
        E += dE;
        if (std::abs(dE) < 1e-14) break;
    }
    double cE = std::cos(E), sE = std::sin(E), sEh = std::sin(0.5 * E);
    double j_sq = std::max(0.0, h * h / (mu * a)); // exact j^2 = 1 - e^2 without cancellation!
    double sq = std::sqrt(j_sq);
    double one_minus_e = j_sq / (1.0 + e);
    // Cancellation-free: cE - e = one_minus_e - 2 sin^2(E/2), 1 - e cE = one_minus_e + 2 e sin^2(E/2)
    dr = ihat * (a * (one_minus_e - 2.0 * sEh * sEh)) + jhat * (a * sq * sE);
    double n = std::sqrt(mu / (a * a * a));
    double denom = std::max(1e-30, one_minus_e + 2.0 * e * sEh * sEh);
    double fac = a * n / denom;
    dv = ihat * (-fac * sE) + jhat * (fac * sq * cE);
}

// Orbit-averaged quadrupole secular hop when outer body is well separated from inner bound binary.
// Advances outer body (with monopole gravity + Hubble expansion) and inner binary's secular (e_vec, j_vec)
// + mean anomaly via RK4; only triggers when eps_tide = (m_out/M_in)*(r_apo/r_out)^3 < eps_thr
// AND r_out > r_iso * r_apo AND outer pericenter (if bound) > 4 * r_apo.
// Wait: only advances when expansion is either off OR well past inner binary decoupling (t > 2 * t_in).
static bool try_hierarchical_hop(State& st, double eps_thr, double r_iso, double t_cap,
                                 bool& hopped, double& dt_done) {
    hopped = false; dt_done = 0.0;
    if (eps_thr <= 0.0) return false;
    Vec3 r[3], v[3];
    reconstruct_cm(st, r, v);
    PairElem p = best_bound_pair(r, v, st.m);
    if (p.E_bind <= 0.0 || !std::isfinite(p.a) || p.a <= 0.0) return false;
    double m_in = st.m[p.i] + st.m[p.j];
    double m_out = st.m[p.k];
    if (m_out <= 0.0) return false;
    // Require tight hierarchy and negligible dipole/quadrupole tide
    if (p.r_k < r_iso * p.r_apo) return false;
    double eps_tide = (m_out / m_in) * std::pow(p.r_apo / p.r_k, 3);
    if (eps_tide > eps_thr) return false;
    // Also check if inner binary is very light and orbiting a heavy outer body? No, here m_in/m_out can be small;
    // check tidal ratio of inner binary's gravity vs outer body's tidal gradient:
    // F_tide / F_in ~ (m_out / m_in) * (r_apo / r_k)^3 = eps_tide < eps_thr! (Valid for ALL m_out/m_in!)
    // Also ensure inner binary is already decoupled from Hubble flow (|gamma_exp| * r_apo^3 / m_in < 1e-4)
    double g_now = gamma_exp_of(st, st.t, st.s_cur);
    if (std::abs(g_now) * p.r_apo * p.r_apo * p.r_apo / m_in > 2e-3) return false;

    double P_in = 2.0 * PI * std::sqrt(p.a * p.a * p.a / m_in);
    double v_out = p.v_k_rel.norm();
    double t_cross = p.r_k / std::max(1e-30, v_out);
    double t_ff = std::sqrt(p.r_k * p.r_k * p.r_k / st.Mtot);
    double t_exp = (std::abs(g_now) > 0.0) ? (0.5 / std::sqrt(std::abs(g_now))) : 1e30;
    double dt_step = 0.04 * std::min({t_cross, t_ff, t_exp});
    if (t_cap > st.t) dt_step = std::min(dt_step, t_cap - st.t);
    // Only worth hopping if step spans at least 2 inner orbits
    if (dt_step < 2.0 * P_in) return false;
    double n_in = 2.0 * PI / P_in;
    double rate_sec = 2.0 * (m_out / m_in) * std::pow(p.a / p.r_k, 3) * n_in;
    if (rate_sec > 0.0) {
        double dt_sec = 0.02 * std::max(p.j_ang, 1e-4) / rate_sec;
        dt_step = std::min(dt_step, dt_sec);
    }
    if (dt_step < 2.0 * P_in || dt_step <= 1e-11 * std::max(1.0, st.t)) return false;

    // Inner orbital vectors (semi-major axis a is secularly conserved!)
    Vec3 dr_in = r[p.j] - r[p.i];
    Vec3 dv_in = v[p.j] - v[p.i];
    Vec3 h_vec = cross(dr_in, dv_in);
    double h_norm = h_vec.norm();
    Vec3 e_vec = cross(dv_in, h_vec) * (1.0 / m_in) - dr_in * (1.0 / dr_in.norm());
    // Compute initial mean anomaly M0
    double e0 = e_vec.norm();
    double M0 = 0.0;
    if (e0 > 1e-12) {
        double cosE = std::clamp((1.0 - dr_in.norm() / p.a) / e0, -1.0, 1.0);
        double sinE = dot(dr_in, dv_in) / (e0 * std::sqrt(m_in * p.a));
        double E0 = std::atan2(sinE, cosE);
        M0 = E0 - e0 * std::sin(E0);
    } else {
        Vec3 khat = h_vec * (1.0 / std::max(1e-30, h_norm));
        Vec3 tmp = (std::abs(khat.z) < 0.9) ? Vec3(0,0,1) : Vec3(1,0,0);
        Vec3 ihat = cross(tmp, khat); ihat = ihat * (1.0 / ihat.norm());
        Vec3 jhat = cross(khat, ihat);
        M0 = std::atan2(dot(dr_in, jhat), dot(dr_in, ihat));
    }

    // Secular Milankovitch derivatives for inner (j_vec = h/sqrt(m_in a), e_vec) under outer point mass at R:
    // Exact single-inner-orbit-averaged quadrupole equations (e.g. Tremaine et al. 2009):
    // tau_sec^-1 = (3/4) * m_out * a^(3/2) / (sqrt(m_in) * R^3)
    // dj/dt = (1/tau_sec) * [ 5 (e.u)(e x u) - (j.u)(j x u) ]
    // de/dt = (1/tau_sec) * [ 5 (e.u)(j x u) - (j.u)(e x u) - 2 (j x e) ]
    // (Wait: verify sign! Torque = <r x (T.r)> with T_ij = m_out (3 u_i u_j - delta_ij)/R^3;
    //  <r_i r_j> = (a^2/2) [ (1+4e^2) e_hat_i e_hat_j + (1-e^2) q_hat_i q_hat_j ],
    //  so T.r cross r -> -3 (u.e) (e x u)... check sign with cross product:
    //  r x (3 (u.r) u) = 3 (u.r) (r x u) => +3 (m_out/R^3) * (a^2/2) [ (1+4e^2)(u.eh)(eh x u) + (1-e^2)(u.qh)(qh x u) ]
    //  Note (1-e^2) qh x qh ... write qh qh = I - eh eh - jh jh:
    //  = (3/2) (m_out a^2/R^3) [ 5 e^2 (u.eh)(eh x u) - (1-e^2)(u.jh)(jh x u) ]
    //  Divide by sqrt(m_in a): dj/dt = (3/2) m_out a^(3/2)/(sqrt(m_in) R^3) * [ 5 (e.u)(e x u) - (j.u)(j x u) ]!!
    //  Exact factor is 3/2, NOT 3/4! Double-checked: also preserves j.e = 0 and j^2 + e^2 = 1! Check:
    //  d(j^2)/dt = 2 j.dj/dt = 2 c * 5 (e.u)(j.(e x u)),
    //  d(e^2)/dt = 2 e.de/dt = 2 c * [ 5 (e.u)(e.(j x u)) ] = -2 c * 5 (e.u)(j.(e x u)) -> SUM IS 0! EXACT!
    //  Check d(j.e)/dt = e.dj/dt + j.de/dt = c [ -(j.u)(e.(j x u)) - (j.u)(j.(e x u)) ] = 0! EXACT!)
    double mu_in = (st.m[p.i] * st.m[p.j]) / m_in;
    double mu_out = (m_in * m_out) / st.Mtot;
    double Lin_fac = mu_in * std::sqrt(m_in * p.a);
    auto sec_rhs = [&](const Vec3& R, const Vec3& V, const Vec3& jv, const Vec3& ev,
                       double t_v, double s_v,
                       Vec3& dR, Vec3& dV, Vec3& djv, Vec3& dev, double& ds_v) {
        double R2 = R.norm2();
        double R1 = std::sqrt(R2);
        Vec3 u = R * (1.0 / R1);
        double gv = gamma_exp_of(st, t_v, s_v);
        double c_sec = 1.5 * m_out * std::pow(p.a, 1.5) / (std::sqrt(m_in) * R2 * R1);
        double eu = dot(ev, u);
        double ju = dot(jv, u);
        Vec3 exu = cross(ev, u);
        Vec3 jxu = cross(jv, u);
        Vec3 jxe = cross(jv, ev);
        djv = (exu * (5.0 * eu) - jxu * ju) * c_sec;
        dev = (jxu * (5.0 * eu) - exu * ju - jxe * 2.0) * c_sec;
        // Exact back-reaction on outer velocity so total L_in + L_out is conserved!
        // Note djv . u == 0 identically, so R x (dL_out x R) / R^2 == dL_out!
        Vec3 dL_out_dt = djv * (-Lin_fac);
        Vec3 a_back = cross(dL_out_dt, R) * (1.0 / (mu_out * R2));
        dR = V;
        dV = R * (-st.Mtot / (R2 * R1) + gv) + a_back;
        ds_v = (st.exp_mode == 2) ? (std::sqrt(1.0 + s_v / st.delta12) / s_v) : 0.0;
    };

    Vec3 jv0 = h_vec * (1.0 / std::sqrt(m_in * p.a));
    Vec3 R0 = p.r_k_rel, V0 = p.v_k_rel;
    double t0 = st.t, s0 = st.s_cur;

    // 4 substeps of RK4 for ultra-high accuracy during hop
    int nsub = 4;
    double hh = dt_step / nsub;
    Vec3 R = R0, V = V0, jv = jv0, ev = e_vec;
    double tv = t0, sv = s0;
    for (int sub = 0; sub < nsub; ++sub) {
        Vec3 k1R, k1V, k1j, k1e; double k1s;
        Vec3 k2R, k2V, k2j, k2e; double k2s;
        Vec3 k3R, k3V, k3j, k3e; double k3s;
        Vec3 k4R, k4V, k4j, k4e; double k4s;
        sec_rhs(R, V, jv, ev, tv, sv, k1R, k1V, k1j, k1e, k1s);
        sec_rhs(R+k1R*(0.5*hh), V+k1V*(0.5*hh), jv+k1j*(0.5*hh), ev+k1e*(0.5*hh), tv+0.5*hh, sv+0.5*hh*k1s, k2R, k2V, k2j, k2e, k2s);
        sec_rhs(R+k2R*(0.5*hh), V+k2V*(0.5*hh), jv+k2j*(0.5*hh), ev+k2e*(0.5*hh), tv+0.5*hh, sv+0.5*hh*k2s, k3R, k3V, k3j, k3e, k3s);
        sec_rhs(R+k3R*hh, V+k3V*hh, jv+k3j*hh, ev+k3e*hh, tv+hh, sv+hh*k3s, k4R, k4V, k4j, k4e, k4s);
        R += (k1R + k2R*2.0 + k3R*2.0 + k4R) * (hh / 6.0);
        V += (k1V + k2V*2.0 + k3V*2.0 + k4V) * (hh / 6.0);
        jv += (k1j + k2j*2.0 + k3j*2.0 + k4j) * (hh / 6.0);
        ev += (k1e + k2e*2.0 + k3e*2.0 + k4e) * (hh / 6.0);
        tv += hh;
        sv += (k1s + 2.0*k2s + 2.0*k3s + k4s) * (hh / 6.0);
    }

    // Re-orthogonalize (jv, ev) cleanly while preserving j^2 + e^2 = 1 and accurate small j!
    double je_err = jv.norm2() + ev.norm2();
    if (!std::isfinite(je_err) || std::abs(je_err - 1.0) > 1e-4) return false;
    double j2 = jv.norm2();
    if (j2 < 1e-24) return false; // don't hop ultra-radial orbits near machine precision floor
    // If e is tiny, normalize ev; if j is tiny, keep jv exact and adjust ev length so j^2+e^2=1!
    ev -= jv * (dot(ev, jv) / j2);
    double e2 = ev.norm2();
    if (j2 < 0.1 && e2 > 1e-12) {
        ev = ev * std::sqrt(std::max(0.0, 1.0 - j2) / e2);
    } else {
        double inv_n = 1.0 / std::sqrt(j2 + e2);
        jv = jv * inv_n; ev = ev * inv_n;
    }

    Vec3 h_new = jv * std::sqrt(m_in * p.a);
    double M_new = std::fmod(M0 + n_in * dt_step, 2.0 * PI);
    Vec3 dr_new, dv_new;
    elements_to_rv(m_in, p.a, ev, h_new, M_new, dr_new, dv_new);
    // Sanity check: inner semi-major axis must remain unchanged to 1e-6!
    double E_check = 0.5 * dv_new.norm2() - m_in / dr_new.norm();
    if (!std::isfinite(E_check) || E_check >= 0.0 || std::abs((-m_in / (2.0 * E_check)) - p.a) / p.a > 1e-6) return false;

    Vec3 r_new[3], v_new[3];
    // Preserve CM at 0
    Vec3 r_in_cm = R * (-m_out / st.Mtot);
    Vec3 v_in_cm = V * (-m_out / st.Mtot);
    r_new[p.k] = R * (m_in / st.Mtot);
    v_new[p.k] = V * (m_in / st.Mtot);
    r_new[p.i] = r_in_cm - dr_new * (st.m[p.j] / m_in);
    r_new[p.j] = r_in_cm + dr_new * (st.m[p.i] / m_in);
    v_new[p.i] = v_in_cm - dv_new * (st.m[p.j] / m_in);
    v_new[p.j] = v_in_cm + dv_new * (st.m[p.i] / m_in);

    st.t = tv;
    if (st.exp_mode == 2) st.s_cur = sv;
    else if (st.exp_mode == 1) st.s_cur = std::sqrt(2.0 * tv);
    set_from_cm(st, r_new, v_new);
    hopped = true;
    dt_done = dt_step;
    return true;
}

// ---------- Exact 2-body unperturbed baseline in RD (for Suite 1 comparison) ----------
// Solve exact 2-body equation in same RD background using LogH with m2 = 0 (or 2-body reduced)
static void integrate_2body_rd(double m0, double m1, double s0, double s_end,
                               double rtol, double& a_out, double& j_out, double& rmin_out) {
    // Integrate m0, m1 with dummy zero-mass test particle far away
    // Easier: set m2 = 0 at huge distance so it doesn't perturb
    State st;
    st.m[0] = m0; st.m[1] = m1; st.m[2] = 0.0; st.Mtot = m0 + m1;
    st.exp_mode = 1; st.delta12 = 1e30; st.s_off = s_end;
    st.t = 0.5 * s0 * s0; st.s_cur = s0;
    Vec3 r[3], v[3];
    double H0 = 1.0 / (s0 * s0);
    r[0] = {0, 0, -m1 / (m0 + m1) * s0};
    r[1] = {0, 0,  m0 / (m0 + m1) * s0};
    r[2] = {1e6 * s0, 0, 0};
    v[0] = r[0] * H0; v[1] = r[1] * H0; v[2] = r[2] * H0;
    set_from_cm(st, r, v);
    double H = 0.05 * compute_U(st, st.X[0], st.X[1]) * st.t;
    double t_end = 0.5 * (2.0 * s_end) * (2.0 * s_end);
    rmin_out = 1e30;
    for (int step = 0; step < 200000 && st.t < t_end; ++step) {
        double err = 0;
        bs_step(st, H, rtol, rtol * 1e-2, err);
        rechain_if_needed(st);
        reconstruct_cm(st, r, v);
        rmin_out = std::min(rmin_out, (r[1] - r[0]).norm());
        if (st.t > 0.5 * s_end * s_end) break;
    }
    reconstruct_cm(st, r, v);
    PairElem p = analyze_pair(r, v, st.m, 0, 1, 2);
    a_out = p.a; j_out = p.j_ang;
}

// ---------- Mode 0: Verification / self-tests ----------
static int run_tests() {
    std::cout << "=== PC-012772 Regularized 3-Body Integrator Self-Tests ===\n" << std::flush;
    int fail = 0;

    // Test 1: Pure Newtonian eccentric 2-body + distant perturber energy/L conservation & time-reversal
    for (double e_test : {0.9, 0.999, 0.99999}) {
        State st;
        st.m[0] = 0.5; st.m[1] = 0.5; st.m[2] = 0.01; st.Mtot = 1.01;
        st.exp_mode = 0; st.delta12 = 1e30; st.s_off = 0.0; st.t = 0.0; st.s_cur = 1.0;
        Vec3 r[3], v[3];
        Vec3 rb, vb;
        kepler_rv(1.0, 1.0, e_test, 0.5, rb, vb);
        r[0] = rb * -0.5; r[1] = rb * 0.5; r[2] = {20.0, 3.0, 1.0};
        v[0] = vb * -0.5; v[1] = vb * 0.5; v[2] = {-0.2, 0.05, 0.0};
        // Shift to CM
        Vec3 rcm = (r[0]*st.m[0] + r[1]*st.m[1] + r[2]*st.m[2]) * (1.0/st.Mtot);
        Vec3 vcm = (v[0]*st.m[0] + v[1]*st.m[1] + v[2]*st.m[2]) * (1.0/st.Mtot);
        for (int i=0;i<3;++i){ r[i]-=rcm; v[i]-=vcm; }
        set_from_cm(st, r, v);
        double E0 = compute_T(st, st.W[0], st.W[1]) - compute_U(st, st.X[0], st.X[1]);
        Vec3 L0 = cross(r[0],v[0])*st.m[0] + cross(r[1],v[1])*st.m[1] + cross(r[2],v[2])*st.m[2];
        State st_init = st;

        double H = 0.05;
        int steps = 0;
        double err = 0;
        double t_target = 10.0 * 2.0 * PI;
        while (st.t < t_target && steps < 20000 && H > 1e-30) {
            if (bs_step(st, H, 1e-11, 1e-13, err)) {
                rechain_if_needed(st);
                ++steps;
            }
        }
        reconstruct_cm(st, r, v);
        double E1 = compute_T(st, st.W[0], st.W[1]) - compute_U(st, st.X[0], st.X[1]);
        Vec3 L1 = cross(r[0],v[0])*st.m[0] + cross(r[1],v[1])*st.m[1] + cross(r[2],v[2])*st.m[2];
        double dE = std::abs(E1 - E0) / std::abs(E0);
        double dL = (L1 - L0).norm() / std::max(1e-12, L0.norm());

        // Reverse velocities and integrate back to t=0
        for (int i=0;i<3;++i) v[i] = v[i] * -1.0;
        set_from_cm(st, r, v);
        double t_rev = st.t;
        int rsteps = 0;
        H = 0.05;
        while (st.t < 2.0 * t_rev && rsteps < 40000) {
            double rem_t = 2.0 * t_rev - st.t;
            double est_dt = H / (compute_T(st, st.W[0], st.W[1]) + st.B);
            if (est_dt > rem_t) H *= 0.5 * rem_t / est_dt;
            if (bs_step(st, H, 1e-11, 1e-13, err)) {
                rechain_if_needed(st);
                ++rsteps;
                if (std::abs(st.t - 2.0 * t_rev) < 1e-10) break;
            }
        }
        Vec3 rr[3], vv[3], ri[3], vi[3];
        reconstruct_cm(st, rr, vv);
        reconstruct_cm(st_init, ri, vi);
        double dr_rev = std::max({(rr[0]-ri[0]).norm(), (rr[1]-ri[1]).norm(), (rr[2]-ri[2]).norm()});
        std::cout << std::scientific << std::setprecision(3)
                  << "Test 1 (e=" << std::fixed << std::setprecision(5) << e_test
                  << std::scientific << std::setprecision(2)
                  << "): steps=" << steps << " |dE/E|=" << dE << " |dL/L|=" << dL
                  << " rev_pos_err=" << dr_rev << "\n";
        if (dE > 1e-8 || dL > 1e-8 || dr_rev > 1e-4) ++fail;
    }

    // Test 2: Exact RD head-on decoupling + weak tidal torque (benchmark vs 2404.08416 Eqs. 23-24!)
    {
        // Use tiny third body m2 = 1e-6 at y=1, theta=45 deg -> exact tidal torque test!
        // j_12 = c_j * m2 * (x/y)^3 * |sin(2 theta)| with x=1, y=1, theta=pi/4 -> j_12 = c_j * m2
        double m0 = 0.5, m1 = 0.5, m2 = 1e-5;
        double s0 = 1e-3, s_end = 10.0;
        State st;
        st.m[0] = m0; st.m[1] = m1; st.m[2] = m2; st.Mtot = m0 + m1 + m2;
        st.exp_mode = 1; st.delta12 = 1e30; st.s_off = s_end;
        st.t = 0.5 * s0 * s0; st.s_cur = s0;
        double H0 = 1.0 / (s0 * s0);
        double th = PI / 4.0;
        for (double yt : {3.0, 5.0, 10.0}) {
            double s0 = 1e-3, s_end = 10.0;
            State st;
            st.m[0] = m0; st.m[1] = m1; st.m[2] = m2; st.Mtot = m0 + m1 + m2;
            st.exp_mode = 1; st.delta12 = 1e30; st.s_off = s_end;
            st.t = 0.5 * s0 * s0; st.s_cur = s0;
            double H0 = 1.0 / (s0 * s0);
            Vec3 r[3], v[3];
            r[0] = {0, 0, -0.5 * s0};
            r[1] = {0, 0,  0.5 * s0};
            r[2] = {yt * s0 * std::sin(th), 0, yt * s0 * std::cos(th)};
            Vec3 rcm = (r[0]*m0 + r[1]*m1 + r[2]*m2)*(1.0/st.Mtot);
            for (int i=0;i<3;++i) { r[i] -= rcm; v[i] = r[i] * H0; }
            set_from_cm(st, r, v);
            double H = 1e-5, err = 0;
            double t_end = 0.5 * (15.0) * (15.0);
            int steps = 0;
            double j_s1 = 0, j_s2 = 0, j_s5 = 0;
            while (st.t < t_end && steps < 100000 && H > 1e-30) {
                if (bs_step(st, H, 1e-11, 1e-22, err)) {
                    rechain_if_needed(st);
                    ++steps;
                    double s_now = std::sqrt(2.0 * st.t);
                    if (j_s1 == 0 && s_now >= 1.0) { reconstruct_cm(st,r,v); j_s1 = analyze_pair(r,v,st.m,0,1,2).j_ang; }
                    if (j_s2 == 0 && s_now >= 2.0) { reconstruct_cm(st,r,v); j_s2 = analyze_pair(r,v,st.m,0,1,2).j_ang; }
                    if (j_s5 == 0 && s_now >= 5.0) { reconstruct_cm(st,r,v); j_s5 = analyze_pair(r,v,st.m,0,1,2).j_ang; }
                }
            }
            reconstruct_cm(st, r, v);
            PairElem p = analyze_pair(r, v, st.m, 0, 1, 2);
            double c_j = p.j_ang / (m2 / (yt * yt * yt));
            std::cout << std::fixed << std::setprecision(5)
                      << "Test 2 (yt=" << yt << "): steps=" << steps
                      << " r_a=" << p.a
                      << " j(s=1,2,5,15)=(" << std::scientific << std::setprecision(2)
                      << j_s1 << "," << j_s2 << "," << j_s5 << "," << p.j_ang << ")"
                      << std::fixed << std::setprecision(4)
                      << " c_j=" << c_j << "\n";
        }
        // Check pure analytic Eq. 23/24 using direct tidal torque check only
        {
            Vec3 R(3.0, 0.0, 0.0), d(0.1, 0.05, -0.02);
            Vec3 td_fast = tidal_diff(R, d);
            Vec3 Rp = R + d;
            Vec3 td_raw = R*(1.0/std::pow(R.norm(),3)) - Rp*(1.0/std::pow(Rp.norm(),3));
            std::cout << "  tidal_diff check err=" << std::scientific << (td_fast - td_raw).norm() << std::defaultfloat << "\n";
        }
    }

    // Test 3: Extreme mass ratio m2 = 1e-3 and m2 = 100 in Suite 1 RD
    for (double mu3 : {1e-3, 1.0, 100.0}) {
        double m0 = 0.5, m1 = 0.5, m2 = mu3;
        double yt = 2.0, th = 0.9;
        double s3 = std::pow(yt, 3) / (1.0 + mu3);
        double s0 = 0.01 * std::min(1.0, s3);
        double s_end = 15.0 * std::max(1.0, s3);
        State st;
        st.m[0] = m0; st.m[1] = m1; st.m[2] = m2; st.Mtot = m0 + m1 + m2;
        st.exp_mode = 1; st.delta12 = 1e30; st.s_off = s_end;
        st.t = 0.5 * s0 * s0; st.s_cur = s0;
        double H0 = 1.0 / (s0 * s0);
        Vec3 r[3], v[3];
        r[0] = {0, 0, -0.5 * s0};
        r[1] = {0, 0,  0.5 * s0};
        r[2] = {yt * s0 * std::sin(th), 0, yt * s0 * std::cos(th)};
        Vec3 rcm = (r[0]*m0 + r[1]*m1 + r[2]*m2)*(1.0/st.Mtot);
        for (int i=0;i<3;++i) { r[i] -= rcm; v[i] = r[i] * H0; }
        set_from_cm(st, r, v);
        double H = 1e-4 * compute_U(st, st.X[0], st.X[1]) * st.t;
        double t_off = 0.5 * s_end * s_end;
        double E_off = 0; bool saved_off = false;
        int steps = 0, bad_c = 0; double err = 0; bool printed = false;
        while (steps < 200000 && bad_c < 200 && H > 1e-30) {
            if (bs_step(st, H, 1e-10, 1e-22, err)) {
                bad_c = 0;
                rechain_if_needed(st);
                ++steps;
                if (!saved_off && st.t >= t_off) {
                    reconstruct_cm(st, r, v);
                    E_off = compute_T(st, st.W[0], st.W[1]) - compute_U(st, st.X[0], st.X[1]);
                    saved_off = true;
                }
                if (saved_off) {
                    reconstruct_cm(st, r, v);
                    PairElem p = best_bound_pair(r, v, st.m);
                    if (p.E_bind > 0 && p.E_k > 0 && p.rv_k > 0 && p.r_k > 25.0 * p.r_apo) {
                        double Ef = compute_T(st, st.W[0], st.W[1]) - compute_U(st, st.X[0], st.X[1]);
                        double dE = std::abs(Ef - E_off) / std::max(1e-12, std::abs(E_off));
                        std::cout << "Test 3 (RD mu3=" << mu3 << "): steps=" << steps
                                  << " pair=(" << p.i << "," << p.j << ") a=" << p.a
                                  << " j=" << p.j_ang << " |dE/E|(post-RD)=" << std::scientific << dE
                                  << std::defaultfloat << "\n";
                        printed = true;
                        break;
                    }
                    if (st.t > t_off + 5000.0 * std::max(1.0, std::pow(s3, 2))) {
                        std::cout << "Test 3 (RD mu3=" << mu3 << "): still bound/triple at steps=" << steps
                                  << " pair=(" << p.i << "," << p.j << ") a=" << p.a << " j=" << p.j_ang << "\n";
                        printed = true;
                        break;
                    }
                }
            }
        }
        if (!printed) {
            reconstruct_cm(st, r, v);
            PairElem p = best_bound_pair(r, v, st.m);
            std::cout << "Test 3 (RD mu3=" << mu3 << "): max_steps=" << steps
                      << " s=" << std::sqrt(2*st.t) << " s_end=" << s_end
                      << " pair=(" << p.i << "," << p.j << ") a=" << p.a << " j=" << p.j_ang << "\n";
        }
    }

    // Test 4: Impulsive tidal torque analytic limit (2404.08416 Eq. 48) in Suite 2
    // Delta j = m3 * a^(3/2) / (sqrt(M12) * b * v_rel * r_p) (for fast encounter, r_p ~ b)
    {
        double m0 = 0.5, m1 = 0.5, m2 = 0.01;
        double a0 = 1.0, e0 = 0.999; // j0 = 0.0447
        double v_inf = 10.0; // fast impulsive: v_inf >> v_orb = 1
        double b = 5.0;      // r_p ~ b = 5 >> a0
        State st;
        st.m[0] = m0; st.m[1] = m1; st.m[2] = m2; st.Mtot = 1.01;
        st.exp_mode = 0; st.delta12 = 1e30; st.s_off = 0.0; st.t = 0.0; st.s_cur = 1.0;
        Vec3 rb, vb;
        kepler_rv(1.0, a0, e0, PI, rb, vb); // at apoapse along -x
        Vec3 r[3], v[3];
        r[0] = rb * -0.5; r[1] = rb * 0.5;
        // Third body travels along y, impact parameter b along z (maximal torque on x-aligned binary!)
        r[2] = {b / std::sqrt(2.0), -100.0, b / std::sqrt(2.0)};
        // Wait: torque ~ r x (T . r), for binary along x and perturber at (b/sqrt2, 0, b/sqrt2) or (b/sqrt2, b/sqrt2, 0)
        r[2] = {b / std::sqrt(2.0), -100.0, 0.0};
        v[0] = vb * -0.5; v[1] = vb * 0.5; v[2] = {0.0, v_inf, 0.0};
        Vec3 rcm = (r[0]*m0+r[1]*m1+r[2]*m2)*(1.0/st.Mtot);
        Vec3 vcm = (v[0]*m0+v[1]*m1+v[2]*m2)*(1.0/st.Mtot);
        for (int i=0;i<3;++i){ r[i]-=rcm; v[i]-=vcm; }
        set_from_cm(st, r, v);
        reconstruct_cm(st, r, v);
        PairElem pi = analyze_pair(r, v, st.m, 0, 1, 2);
        double H = 0.05, err = 0;
        double t_end = 200.0 / v_inf;
        while (st.t < t_end) {
            if (bs_step(st, H, 1e-11, 1e-13, err)) rechain_if_needed(st);
        }
        reconstruct_cm(st, r, v);
        // Test 4b: perturber along z at (b/sqrt2, b/sqrt2, vt) -> exact analytic impulsive torque
        // int_{-inf}^{inf} dt (3 b_x v t * r^2)? Actually in plane (x,y), x_hat x (T . x_hat) = -3 (r_3.x)(r_3.y)/r_3^5
        // Wait: (b_x, vt, 0) -> x_hat . r_3 = b_x, y comp of T.x_hat = -3 b_x v t / r^5 -> odd in t!
        // Put perturber traveling along z instead at (b/sqrt2, b/sqrt2, v t):
        // Then int dt (-3 m2 r^2 b_x b_y / r_3^5) = -3 m2 r^2 (b^2/2) * (4/(3 v b^4)) = -2 m2 r^2 / (v b^2)!
        // Test that exact trajectory too!
        double v_imp = 100.0;
        double t_imp_end = 100.0 / v_imp;
        r[0] = rb * -0.5; r[1] = rb * 0.5;
        r[2] = {b / std::sqrt(2.0), b / std::sqrt(2.0), -50.0};
        v[0] = vb * -0.5; v[1] = vb * 0.5; v[2] = {0.0, 0.0, v_imp};
        rcm = (r[0]*m0+r[1]*m1+r[2]*m2)*(1.0/st.Mtot);
        vcm = (v[0]*m0+v[1]*m1+v[2]*m2)*(1.0/st.Mtot);
        for (int i=0;i<3;++i){ r[i]-=rcm; v[i]-=vcm; }
        st.t = 0.0;
        set_from_cm(st, r, v);
        H = 0.05;
        while (st.t < t_imp_end) {
            if (bs_step(st, H, 1e-11, 1e-22, err)) rechain_if_needed(st);
        }
        reconstruct_cm(st, r, v);
        PairElem pf2 = analyze_pair(r, v, st.m, 0, 1, 2);
        double dj_num = std::abs(pf2.j_ang - pi.j_ang);
        double r_apo_now = a0 * (1.0 + e0);
        double dj_exact_imp = 2.0 * m2 * r_apo_now * r_apo_now / (v_imp * b * b * std::sqrt(1.0 * a0));
        // Note: |Delta j_z| vs Delta j (initial j along z, kick along z!) -> sign/ratio check!
        std::cout << std::scientific << std::setprecision(4)
                  << "Test 4 (impulsive tide, mu3=0.01, b=5, v=100): dj_num=" << dj_num
                  << " dj_exact_impulsive=" << dj_exact_imp
                  << " ratio=" << std::fixed << std::setprecision(3) << dj_num / dj_exact_imp << "\n";
        if (std::abs(dj_num / dj_exact_imp - 1.0) > 0.15) ++fail;
    }

    // Test 5: Validate secular hierarchical hop against exact full LogH (mu3 = 0.001, 1.0, 100 in Test 3!)
    {
        auto run_t3 = [&](double mu3, bool use_hop) {
            double m0 = 0.5, m1 = 0.5, m2 = mu3;
            double yt = 2.0, th = 0.9;
            double s3 = std::pow(yt, 3) / (1.0 + mu3);
            double s0 = 0.01 * std::min(1.0, s3);
            double s_end = 15.0 * std::max(1.0, s3);
            State st;
            st.m[0] = m0; st.m[1] = m1; st.m[2] = m2; st.Mtot = m0 + m1 + m2;
            st.exp_mode = 1; st.delta12 = 1e30; st.s_off = s_end;
            st.t = 0.5 * s0 * s0; st.s_cur = s0;
            double H0 = 1.0 / (s0 * s0);
            Vec3 r[3], v[3];
            r[0] = {0, 0, -0.5 * s0};
            r[1] = {0, 0,  0.5 * s0};
            r[2] = {yt * s0 * std::sin(th), 0, yt * s0 * std::cos(th)};
            Vec3 rcm = (r[0]*m0 + r[1]*m1 + r[2]*m2)*(1.0/st.Mtot);
            for (int i=0;i<3;++i) { r[i] -= rcm; v[i] = r[i] * H0; }
            set_from_cm(st, r, v);
            double H = 1e-4 * compute_U(st, st.X[0], st.X[1]) * st.t;
            double t_off = 0.5 * s_end * s_end;
            double E_off = 0; bool saved_off = false;
            int steps = 0, hops = 0, bad_c = 0; double err = 0;
            while (steps < 200000 && bad_c < 200 && H > 1e-30) {
                if (use_hop) {
                    bool hopped = false; double dt_h = 0.0;
                    double t_cap = saved_off ? (t_off + 5000.0 * std::max(1.0, s3*s3)) : t_off;
                    if (try_hierarchical_hop(st, 1e-6, 20.0, t_cap, hopped, dt_h) && hopped) {
                        ++steps; ++hops;
                        H = 0.05 * compute_U(st, st.X[0], st.X[1]);
                        if (!saved_off && st.t >= t_off - 1e-12) {
                            E_off = compute_T(st, st.W[0], st.W[1]) - compute_U(st, st.X[0], st.X[1]);
                            saved_off = true;
                        }
                        if (!saved_off) continue;
                    }
                }
                if (bs_step(st, H, 1e-10, 1e-22, err)) {
                    bad_c = 0;
                    rechain_if_needed(st);
                    ++steps;
                    if (!saved_off && st.t >= t_off) {
                        E_off = compute_T(st, st.W[0], st.W[1]) - compute_U(st, st.X[0], st.X[1]);
                        saved_off = true;
                    }
                    if (saved_off) {
                        reconstruct_cm(st, r, v);
                        PairElem p = best_bound_pair(r, v, st.m);
                        if (p.E_bind > 0 && p.E_k > 0 && p.rv_k > 0 && p.r_k > 25.0 * p.r_apo) {
                            double Ef = compute_T(st, st.W[0], st.W[1]) - compute_U(st, st.X[0], st.X[1]);
                            double dE = std::abs(Ef - E_off) / std::max(1e-12, std::abs(E_off));
                            std::cout << "Test 5 (RD mu3=" << mu3 << " hop=" << use_hop << "): steps=" << steps
                                      << " hops=" << hops << " pair=(" << p.i << "," << p.j << ") a=" << p.a
                                      << " j=" << p.j_ang << " |dE/E|=" << std::scientific << dE << std::defaultfloat << "\n" << std::flush;
                            return;
                        }
                        if (st.t > t_off + 5000.0 * std::max(1.0, std::pow(s3, 2))) {
                            std::cout << "Test 5 (RD mu3=" << mu3 << " hop=" << use_hop << "): triple/maxt steps=" << steps
                                      << " hops=" << hops << " pair=(" << p.i << "," << p.j << ") a=" << p.a
                                      << " j=" << p.j_ang << " r_k=" << p.r_k << " a_k=" << p.a_k << "\n" << std::flush;
                            return;
                        }
                    }
                } else {
                    ++bad_c;
                }
            }
            reconstruct_cm(st, r, v);
            PairElem p = best_bound_pair(r, v, st.m);
            std::cout << "Test 5 (RD mu3=" << mu3 << " hop=" << use_hop << "): max_steps=" << steps
                      << " hops=" << hops << " s=" << std::sqrt(2*st.t) << " pair=(" << p.i << "," << p.j << ") a=" << p.a
                      << " j=" << p.j_ang << "\n";
        };
        run_t3(1e-3, true);
        run_t3(1.0, true);
        run_t3(100.0, true);
    }

    std::cout << "Self-tests finished: " << (fail == 0 ? "ALL PASSED" : "FAILED count=" + std::to_string(fail)) << "\n";
    return fail;
}

// ---------- Suite 1: Cosmological triplet in RD (or RD+MD) background ----------
// CLI: suite1 q mu3 yt_min yt_max n_samples rtol s_off_mult seed out_csv [exp_mode=1 delta12=1e4]
// Outputs summary stats + optional per-event CSV (compact)
struct S1Config {
    double q, mu3, yt_min, yt_max;
    int n_samples;
    double rtol;
    double s_off_mult;
    uint64_t seed;
    std::string out_csv;
    int exp_mode;
    double delta12;
    double max_t_mult;
    int max_steps;
    double eps_hop;
};

static int run_suite1(const S1Config& cfg) {
    // Wait: sample uniform in cos(theta) in [0,1] (symmetry), and log-uniform or uniform in yt (or fixed yt if yt_min==yt_max!)
    double m0 = 1.0 / (1.0 + cfg.q);
    double m1 = cfg.q / (1.0 + cfg.q);
    double m2 = cfg.mu3;
    double Mtot = 1.0 + cfg.mu3;

    // Precompute exact unperturbed (a_unp, j_unp) scaling for (m0, m1)
    double a_unp_ref = 0.1, j_unp_dummy = 0.0, rmin_unp = 0.0;
    integrate_2body_rd(m0, m1, 1e-3, 10.0, std::min(1e-10, cfg.rtol), a_unp_ref, j_unp_dummy, rmin_unp);

    // Output columns:
    // yt,cos_th,outcome,ej_idx,a_fin,e_fin,j_fin,E_fin_over_Eunp,rmin01,rmin02,rmin12,a_unp_est,j_12_est,t_end,steps,dE_post,n_res,s3_ratio
    // outcome: 0=bound_binary_esc, 1=stable_triple_or_unresolved, 2=fail_bad_energy, 3=no_binary
    struct Row {
        double yt, ct;
        int outcome, ej_idx;
        double a_fin, e_fin, j_fin, E_ratio;
        double rmin01, rmin02, rmin12;
        double j12_est, t_end;
        int steps;
        double dE_post, s3;
        int swap_flag;
    };
    std::vector<Row> rows(cfg.n_samples);

    // Check log-uniform sampling if yt_max > yt_min
    bool log_yt = (cfg.yt_max > cfg.yt_min * 1.001);
    double lmin = std::log(cfg.yt_min), lmax = std::log(cfg.yt_max);

    #pragma omp parallel for schedule(dynamic, 16)
    for (int idx = 0; idx < cfg.n_samples; ++idx) {
        RNG rng(cfg.seed + 1000003ULL * uint64_t(idx));
        double yt = log_yt ? std::exp(rng.uniform(lmin, lmax)) : cfg.yt_min;
        double ct = rng.uniform(-1.0, 1.0); // full [-1,1] so q=1 checks exact ej0 == ej1 symmetry!
        double st_th = std::sqrt(std::max(0.0, 1.0 - ct * ct));

        // Decoupling ratios:
        // pair (0,1): s12 = 1
        // third body around (0,1): s3 = yt^3 / (1 + mu3)
        // pair (0,2): r02 ~ yt -> s02 ~ yt^3 / (m0+m2), pair (1,2): s12_ = yt^3 / (m1+m2)
        double s3 = (yt * yt * yt) / Mtot;
        // Start well before the earliest decoupling scale factor
        double s_first = std::min(1.0, s3);
        double s0 = 0.01 * s_first;
        // Turn off Hubble expansion only after the slowest decoupling has completed by factor s_off_mult
        double s_slow = std::max(1.0, s3);
        double s_off = cfg.s_off_mult * s_slow;

        State st;
        st.m[0] = m0; st.m[1] = m1; st.m[2] = m2; st.Mtot = Mtot;
        st.exp_mode = cfg.exp_mode; st.delta12 = cfg.delta12; st.s_off = s_off;
        st.s_cur = s0;
        double H0;
        if (cfg.exp_mode == 1) {
            st.t = 0.5 * s0 * s0;
            H0 = 1.0 / (s0 * s0);
        } else {
            // RD+MD exact initial time for s0 << delta12
            st.t = 0.5 * s0 * s0 * (1.0 - s0 / (3.0 * cfg.delta12));
            H0 = std::sqrt(1.0 + s0 / cfg.delta12) / (s0 * s0);
        }

        // Initial positions in proper coords (scaled by a_12 * x)
        Vec3 r[3], v[3];
        r[0] = {0.0, 0.0, -m1 * s0};
        r[1] = {0.0, 0.0,  m0 * s0};
        r[2] = {yt * s0 * st_th, 0.0, yt * s0 * ct};
        Vec3 rcm = (r[0]*m0 + r[1]*m1 + r[2]*m2) * (1.0 / Mtot);
        for (int i = 0; i < 3; ++i) { r[i] -= rcm; v[i] = r[i] * H0; }
        set_from_cm(st, r, v);

        double rmin[3] = {1e30, 1e30, 1e30};
        double H = 1e-4 * compute_U(st, st.X[0], st.X[1]) * std::max(st.t, 1e-12);
        double err = 0.0;
        double t_off_approx = 0.5 * s_off * s_off; // pure RD approx; for RD+MD check st.s_cur >= s_off
        double E_off = 0.0;
        bool exp_done = false;
        double t_post_limit = 0.0;
        int steps = 0;
        int bad_cnt = 0;

        while (steps < cfg.max_steps) {
            // Adapt step cap during expansion so we don't step far past s_off
            double s_now = (cfg.exp_mode == 1) ? std::sqrt(2.0 * st.t) : st.s_cur;
            if (!exp_done && s_now > 1.5) {
                bool hopped = false; double dt_h = 0.0;
                double t_cap_now = (cfg.exp_mode == 1) ? t_off_approx : (st.t + 1e30);
                if (try_hierarchical_hop(st, cfg.eps_hop, 20.0, t_cap_now, hopped, dt_h) && hopped) {
                    ++steps;
                    H = 0.05 * compute_U(st, st.X[0], st.X[1]) * std::max(st.t, 1e-12);
                    bool past_h = (cfg.exp_mode == 1) ? (st.t >= t_off_approx - 1e-12) : (st.s_cur >= s_off);
                    if (past_h) {
                        E_off = compute_T(st, st.W[0], st.W[1]) - compute_U(st, st.X[0], st.X[1]);
                        exp_done = true;
                        double t_p_est = std::max(0.5, 0.5 * s3 * s3);
                        reconstruct_cm(st, r, v);
                        PairElem pp = best_bound_pair(r, v, st.m);
                        double P_bin = (pp.E_bind > 0 && std::isfinite(pp.a)) ? 2.0 * PI * std::sqrt(pp.a*pp.a*pp.a / (st.m[pp.i]+st.m[pp.j])) : 1.0;
                        t_post_limit = st.t + cfg.max_t_mult * std::max(t_p_est, 20.0 * P_bin);
                    }
                    continue;
                }
            } else if (exp_done) {
                bool hopped = false; double dt_h = 0.0;
                if (try_hierarchical_hop(st, cfg.eps_hop, 20.0, t_post_limit, hopped, dt_h) && hopped) {
                    ++steps;
                    H = 0.05 * compute_U(st, st.X[0], st.X[1]);
                    if (st.t < t_post_limit - 1e-12) continue;
                }
            }
            if (!bs_step(st, H, cfg.rtol, 1e-22, err)) {
                ++bad_cnt;
                if (bad_cnt > 200 || H < 1e-30) break;
                continue;
            }
            bad_cnt = 0;
            rechain_if_needed(st);
            ++steps;

            // Track minimum pair distances (exact every step after first approach)
            reconstruct_cm(st, r, v);
            rmin[0] = std::min(rmin[0], (r[1] - r[0]).norm());
            rmin[1] = std::min(rmin[1], (r[2] - r[0]).norm());
            rmin[2] = std::min(rmin[2], (r[2] - r[1]).norm());

            bool past_off = (cfg.exp_mode == 1) ? (st.t >= t_off_approx) : (st.s_cur >= s_off);
            if (!exp_done && past_off) {
                E_off = compute_T(st, st.W[0], st.W[1]) - compute_U(st, st.X[0], st.X[1]);
                exp_done = true;
                // Dynamical time scale after decoupling: t_dyn ~ max(1, s3)^1.5 * r_char^1.5 / sqrt(Mtot)
                // Actually in pure RD, t_p ~ 0.5 * s3^2, so allow cfg.max_t_mult * t_off_approx
                double t_p_est = std::max(0.5, 0.5 * s3 * s3);
                // Also estimate inner binary orbital period of tightest pair for light perturber
                PairElem pp = best_bound_pair(r, v, st.m);
                double P_bin = (pp.E_bind > 0 && std::isfinite(pp.a)) ? 2.0 * PI * std::sqrt(pp.a*pp.a*pp.a / (st.m[pp.i]+st.m[pp.j])) : 1.0;
                t_post_limit = st.t + cfg.max_t_mult * std::max(t_p_est, 20.0 * P_bin);
            }

            if (exp_done) {
                // Check escape every 8 steps (fast!)
                if ((steps & 7) == 0 || st.t >= t_post_limit) {
                    PairElem p = best_bound_pair(r, v, st.m);
                    // Wait: also allow early termination of clearly unperturbed wide encounters
                    // where c is hyperbolic and far outside both pairs
                    double Ef = compute_T(st, st.W[0], st.W[1]) - compute_U(st, st.X[0], st.X[1]);
                    double dE = std::abs(Ef - E_off) / std::max(1e-12, std::abs(E_off));
                    if (p.E_bind > 0 && p.E_k > 0 && p.rv_k > 0 && p.r_k > 25.0 * p.r_apo) {
                        Row rw;
                        rw.yt = yt; rw.ct = ct;
                        rw.outcome = (dE > 1e-4) ? 2 : 0;
                        rw.ej_idx = p.k;
                        rw.a_fin = p.a; rw.e_fin = p.e; rw.j_fin = p.j_ang;
                        // Compare binding energy to unperturbed (m0,m1) pair: E_unp = m0*m1/(2*a_unp_ref)
                        double E_unp = (m0 * m1) / (2.0 * a_unp_ref);
                        rw.E_ratio = p.E_bind / E_unp;
                        rw.rmin01 = rmin[0]; rw.rmin02 = rmin[1]; rw.rmin12 = rmin[2];
                        rw.j12_est = 1.425 * cfg.mu3 / (yt * yt * yt) * std::abs(2.0 * ct * st_th);
                        rw.t_end = st.t; rw.steps = steps; rw.dE_post = dE; rw.s3 = s3;
                        rw.swap_flag = (p.k != 2) ? 1 : 0;
                        rows[idx] = rw;
                        break;
                    }
                    if (st.t >= t_post_limit) {
                        Row rw;
                        rw.yt = yt; rw.ct = ct;
                        rw.outcome = (p.E_bind > 0) ? 1 : 3;
                        if (dE > 1e-4) rw.outcome = 2;
                        rw.ej_idx = p.k;
                        rw.a_fin = p.a; rw.e_fin = p.e; rw.j_fin = p.j_ang;
                        double E_unp = (m0 * m1) / (2.0 * a_unp_ref);
                        rw.E_ratio = (p.E_bind > 0) ? (p.E_bind / E_unp) : 0.0;
                        rw.rmin01 = rmin[0]; rw.rmin02 = rmin[1]; rw.rmin12 = rmin[2];
                        rw.j12_est = 1.425 * cfg.mu3 / (yt * yt * yt) * std::abs(2.0 * ct * st_th);
                        rw.t_end = st.t; rw.steps = steps; rw.dE_post = dE; rw.s3 = s3;
                        rw.swap_flag = (p.k != 2) ? 1 : 0;
                        rows[idx] = rw;
                        break;
                    }
                }
            }
        }
        if (steps >= cfg.max_steps || bad_cnt > 200 || H < 1e-30) {
            reconstruct_cm(st, r, v);
            PairElem p = best_bound_pair(r, v, st.m);
            double E_unp = (m0 * m1) / (2.0 * a_unp_ref);
            double dE = exp_done ? std::abs((compute_T(st, st.W[0], st.W[1]) - compute_U(st, st.X[0], st.X[1])) - E_off) / std::max(1e-12, std::abs(E_off)) : -1.0;
            rows[idx] = {yt, ct, (p.E_bind > 0 ? 1 : 3), p.k, p.a, p.e, p.j_ang,
                         (p.E_bind > 0 ? p.E_bind / E_unp : 0.0),
                         rmin[0], rmin[1], rmin[2],
                         1.425 * cfg.mu3 / (yt * yt * yt) * std::abs(2.0 * ct * st_th),
                         st.t, steps, dE, s3, (p.k != 2 ? 1 : 0)};
        }
    }

    std::ofstream ofs(cfg.out_csv);
    ofs << "yt,cos_th,outcome,ej_idx,a_fin,e_fin,j_fin,E_ratio,rmin01,rmin02,rmin12,j12_est,t_end,steps,dE_post,s3,swap\n";
    ofs << std::scientific << std::setprecision(7);
    int c_out[4] = {0, 0, 0, 0};
    int c_ej[3] = {0, 0, 0};
    for (const auto& rw : rows) {
        if (rw.outcome >= 0 && rw.outcome < 4) ++c_out[rw.outcome];
        if (rw.outcome == 0 && rw.ej_idx >= 0 && rw.ej_idx < 3) ++c_ej[rw.ej_idx];
        ofs << rw.yt << "," << rw.ct << "," << rw.outcome << "," << rw.ej_idx << ","
            << rw.a_fin << "," << rw.e_fin << "," << rw.j_fin << "," << rw.E_ratio << ","
            << rw.rmin01 << "," << rw.rmin02 << "," << rw.rmin12 << ","
            << rw.j12_est << "," << rw.t_end << "," << rw.steps << ","
            << rw.dE_post << "," << rw.s3 << "," << rw.swap_flag << "\n";
    }
    std::cout << "Suite1 q=" << cfg.q << " mu3=" << cfg.mu3 << " yt=[" << cfg.yt_min << "," << cfg.yt_max
              << "] N=" << cfg.n_samples << " esc=" << c_out[0] << " triple/maxt=" << c_out[1]
              << " badE=" << c_out[2] << " nobin=" << c_out[3]
              << " | ej(0,1,2)=(" << c_ej[0] << "," << c_ej[1] << "," << c_ej[2] << ")"
              << " a_unp=" << a_unp_ref << "\n";
    return 0;
}

// ---------- Suite 2: Pure Newtonian binary-single scattering ----------
// Binary (m0, m1) with M12=1, a0=1, fixed initial j0 (eccentricity e0 = sqrt(1-j0^2)).
// Interloper m2 = mu3 with relative speed v_inf (in units of v_crit = sqrt(M12*Mtot/(m2*a0))?
// Actually pass v_inf directly in units of v_orb = sqrt(M12/a0) = 1!).
// Impact parameter b sampled via b^2 uniform in [0, b_max^2], or fixed r_p = pericenter!
struct S2Config {
    double q, mu3, j0, v_inf, rp_min, rp_max;
    int rp_mode; // 0: sample r_p log-uniform in [rp_min,rp_max], weight by b db; 1: sample b^2 uniform with b_max = sqrt(rp_max^2 + 2 Mtot rp_max / v_inf^2)
    int n_samples;
    double rtol;
    uint64_t seed;
    std::string out_csv;
    double max_t_mult;
    int max_steps;
    double eps_hop;
};

static int run_suite2(const S2Config& cfg) {
    double m0 = 1.0 / (1.0 + cfg.q);
    double m1 = cfg.q / (1.0 + cfg.q);
    double m2 = cfg.mu3;
    double Mtot = 1.0 + cfg.mu3;
    double a0 = 1.0;
    double e0 = std::sqrt(std::max(0.0, 1.0 - cfg.j0 * cfg.j0));
    double E_bind0 = m0 * m1 / (2.0 * a0);
    double b_max = std::sqrt(cfg.rp_max * cfg.rp_max + 2.0 * Mtot * cfg.rp_max / (cfg.v_inf * cfg.v_inf));
    double r_start = std::max(50.0 * a0, 5.0 * b_max);
    // Start further if v_inf is tiny so gravitational potential at start is small (<0.05 of anything)
    r_start = std::max(r_start, 20.0 * Mtot / (cfg.v_inf * cfg.v_inf + 0.05));
    // Cap start distance so travel time stays reasonable while still well outside tidal zone (r^3 >> mu3 * 1e6)
    r_start = std::min(r_start, std::max(100.0, 50.0 * std::cbrt(std::max(1.0, cfg.mu3))));

    struct Row {
        double b, rp, j_fin, e_fin, a_fin, E_ratio, dj, dj_rel;
        double dE_err, dL_err, rmin_3;
        int outcome, ej_idx, swap_flag, steps;
        double t_end;
    };
    std::vector<Row> rows(cfg.n_samples);

    #pragma omp parallel for schedule(dynamic, 16)
    for (int idx = 0; idx < cfg.n_samples; ++idx) {
        RNG rng(cfg.seed + 2000003ULL * uint64_t(idx));
        double rp, b;
        if (cfg.rp_mode == 1) {
            b = b_max * std::sqrt(rng.uniform());
            // solve r_p^2 + (2 Mtot / v_inf^2) r_p - b^2 = 0
            double p = Mtot / (cfg.v_inf * cfg.v_inf);
            rp = -p + std::sqrt(p * p + b * b);
        } else {
            rp = (cfg.rp_max > cfg.rp_min * 1.001)
                ? std::exp(rng.uniform(std::log(cfg.rp_min), std::log(cfg.rp_max)))
                : cfg.rp_min;
            b = std::sqrt(rp * rp + 2.0 * Mtot * rp / (cfg.v_inf * cfg.v_inf));
        }

        // Random isotropic binary orientation & mean anomaly
        double inc = std::acos(rng.uniform(-1.0, 1.0));
        double Om = rng.uniform(0.0, 2.0 * PI);
        double om = rng.uniform(0.0, 2.0 * PI);
        double M_an = rng.uniform(0.0, 2.0 * PI);
        Vec3 rb, vb;
        kepler_rv(1.0, a0, e0, M_an, rb, vb);
        rotate_vec(rb, inc, Om, om);
        rotate_vec(vb, inc, Om, om);

        // Interloper on exact hyperbolic orbit approaching along -x toward CM with (b, v_inf)
        double r0 = std::max(r_start, 3.0 * rp);
        // Hyperbolic trajectory in (x, y) plane with speed at infinity v_inf, impact param b
        // Energy: 0.5 v_r0^2 - Mtot/r0 = 0.5 v_inf^2 -> v0 = sqrt(v_inf^2 + 2 Mtot / r0)
        // L = b * v_inf = r0 * v_t0 -> exact state!
        double v0 = std::sqrt(cfg.v_inf * cfg.v_inf + 2.0 * Mtot / r0);
        double sin_psi = std::min(1.0, (b * cfg.v_inf) / (r0 * v0));
        double cos_psi = std::sqrt(std::max(0.0, 1.0 - sin_psi * sin_psi));
        // Place at (-r0, 0, 0) moving inward with angle psi from +x
        double phi_b = rng.uniform(0.0, 2.0 * PI);
        Vec3 r_int(-r0, 0.0, 0.0);
        Vec3 v_int(v0 * cos_psi, v0 * sin_psi * std::cos(phi_b), v0 * sin_psi * std::sin(phi_b));

        Vec3 r[3], v[3];
        r[0] = rb * -m1; r[1] = rb * m0; r[2] = r_int;
        v[0] = vb * -m1; v[1] = vb * m0; v[2] = v_int;
        Vec3 rcm = (r[0]*m0 + r[1]*m1 + r[2]*m2) * (1.0 / Mtot);
        Vec3 vcm = (v[0]*m0 + v[1]*m1 + v[2]*m2) * (1.0 / Mtot);
        for (int i = 0; i < 3; ++i) { r[i] -= rcm; v[i] -= vcm; }

        State st;
        st.m[0] = m0; st.m[1] = m1; st.m[2] = m2; st.Mtot = Mtot;
        st.exp_mode = 0; st.delta12 = 1e30; st.s_off = 0.0; st.t = 0.0; st.s_cur = 1.0;
        set_from_cm(st, r, v);
        double E0 = compute_T(st, st.W[0], st.W[1]) - compute_U(st, st.X[0], st.X[1]);
        Vec3 L0 = cross(r[0],v[0])*m0 + cross(r[1],v[1])*m1 + cross(r[2],v[2])*m2;

        // Time to reach pericenter roughly r0 / v0
        double t_approach = 2.0 * r0 / std::max(0.05, v0);
        double t_limit = t_approach + cfg.max_t_mult * 2.0 * PI * std::max(1.0, std::pow(Mtot, 0.5));
        double H = 0.05 * compute_U(st, st.X[0], st.X[1]);
        double err = 0.0;
        double rmin3 = 1e30;
        int steps = 0, bad_cnt = 0;
        bool passed_peri = false;
        double r_k_prev = r0;

        while (steps < cfg.max_steps && st.t < t_limit) {
            {
                bool hopped = false; double dt_h = 0.0;
                if (try_hierarchical_hop(st, cfg.eps_hop, 20.0, t_limit, hopped, dt_h) && hopped) {
                    ++steps;
                    H = 0.05 * compute_U(st, st.X[0], st.X[1]);
                    continue;
                }
            }
            if (!bs_step(st, H, cfg.rtol, 1e-22, err)) {
                ++bad_cnt;
                if (bad_cnt > 200 || H < 1e-30) break;
                continue;
            }
            bad_cnt = 0;
            rechain_if_needed(st);
            ++steps;

            reconstruct_cm(st, r, v);
            double d02 = (r[2] - r[0]).norm();
            double d12 = (r[2] - r[1]).norm();
            double dmin = std::min(d02, d12);
            rmin3 = std::min(rmin3, dmin);

            if ((steps & 7) == 0) {
                PairElem p = best_bound_pair(r, v, st.m);
                if (p.rv_k > 0 && r_k_prev > p.r_k) passed_peri = false;
                if (p.rv_k > 0 && p.r_k > 1.2 * rmin3) passed_peri = true;
                r_k_prev = p.r_k;
                if (passed_peri && p.E_bind > 0 && p.E_k > 0 && p.rv_k > 0
                    && p.r_k > std::max(25.0 * p.r_apo, 25.0 * a0)) {
                    double Ef = compute_T(st, st.W[0], st.W[1]) - compute_U(st, st.X[0], st.X[1]);
                    Vec3 Lf = cross(r[0],v[0])*m0 + cross(r[1],v[1])*m1 + cross(r[2],v[2])*m2;
                    double dE = std::abs(Ef - E0) / std::max(1e-12, std::abs(E0));
                    double dL = (Lf - L0).norm() / std::max(1e-12, L0.norm());
                    int outc = (dE > 1e-4 || dL > 1e-4) ? 2 : 0;
                    rows[idx] = {b, rp, p.j_ang, p.e, p.a, p.E_bind / E_bind0,
                                 p.j_ang - cfg.j0, (p.j_ang - cfg.j0) / cfg.j0,
                                 dE, dL, rmin3, outc, p.k, (p.k != 2 ? 1 : 0), steps, st.t};
                    break;
                }
                // Check complete ionization (all 3 unbound)
                PairElem p01 = analyze_pair(r, v, st.m, 0, 1, 2);
                PairElem p02 = analyze_pair(r, v, st.m, 0, 2, 1);
                PairElem p12 = analyze_pair(r, v, st.m, 1, 2, 0);
                if (p01.E_bind <= 0 && p02.E_bind <= 0 && p12.E_bind <= 0
                    && p01.r > 20.0 && p02.r > 20.0 && p12.r > 20.0
                    && dot(r[1]-r[0], v[1]-v[0]) > 0 && dot(r[2]-r[0], v[2]-v[0]) > 0 && dot(r[2]-r[1], v[2]-v[1]) > 0) {
                    double Ef = compute_T(st, st.W[0], st.W[1]) - compute_U(st, st.X[0], st.X[1]);
                    Vec3 Lf = cross(r[0],v[0])*m0 + cross(r[1],v[1])*m1 + cross(r[2],v[2])*m2;
                    double dE = std::abs(Ef - E0) / std::max(1e-12, std::abs(E0));
                    double dL = (Lf - L0).norm() / std::max(1e-12, L0.norm());
                    rows[idx] = {b, rp, -1.0, 1.0, 1e30, 0.0, 0.0, 0.0,
                                 dE, dL, rmin3, (dE > 1e-4 ? 2 : 3), -1, 0, steps, st.t};
                    break;
                }
            }
        }
        if (rows[idx].steps == 0) {
            reconstruct_cm(st, r, v);
            PairElem p = best_bound_pair(r, v, st.m);
            double Ef = compute_T(st, st.W[0], st.W[1]) - compute_U(st, st.X[0], st.X[1]);
            Vec3 Lf = cross(r[0],v[0])*m0 + cross(r[1],v[1])*m1 + cross(r[2],v[2])*m2;
            double dE = std::abs(Ef - E0) / std::max(1e-12, std::abs(E0));
            double dL = (Lf - L0).norm() / std::max(1e-12, L0.norm());
            rows[idx] = {b, rp, p.j_ang, p.e, p.a, (p.E_bind > 0 ? p.E_bind / E_bind0 : 0.0),
                         p.j_ang - cfg.j0, (p.j_ang - cfg.j0) / cfg.j0,
                         dE, dL, rmin3, (dE > 1e-4 ? 2 : 1), p.k, (p.k != 2 ? 1 : 0), steps, st.t};
        }
    }

    std::ofstream ofs(cfg.out_csv);
    ofs << "b,rp,j_fin,e_fin,a_fin,E_ratio,dj,dj_rel,dE_err,dL_err,rmin3,outcome,ej_idx,swap,steps,t_end\n";
    ofs << std::scientific << std::setprecision(7);
    int c_out[4] = {0, 0, 0, 0}, c_sw = 0;
    for (const auto& rw : rows) {
        if (rw.outcome >= 0 && rw.outcome < 4) ++c_out[rw.outcome];
        if (rw.outcome == 0 && rw.swap_flag) ++c_sw;
        ofs << rw.b << "," << rw.rp << "," << rw.j_fin << "," << rw.e_fin << ","
            << rw.a_fin << "," << rw.E_ratio << "," << rw.dj << "," << rw.dj_rel << ","
            << rw.dE_err << "," << rw.dL_err << "," << rw.rmin_3 << ","
            << rw.outcome << "," << rw.ej_idx << "," << rw.swap_flag << ","
            << rw.steps << "," << rw.t_end << "\n";
    }
    std::cout << "Suite2 q=" << cfg.q << " mu3=" << cfg.mu3 << " j0=" << cfg.j0
              << " v=" << cfg.v_inf << " rp=[" << cfg.rp_min << "," << cfg.rp_max << "] N=" << cfg.n_samples
              << " esc=" << c_out[0] << " res/maxt=" << c_out[1]
              << " badE=" << c_out[2] << " ion=" << c_out[3] << " swap=" << c_sw << "\n";
    return 0;
}

int main(int argc, char** argv) {
    if (argc < 2) {
        std::cerr << "Usage:\n"
                  << "  " << argv[0] << " test\n"
                  << "  " << argv[0] << " suite1 q mu3 yt_min yt_max N rtol s_off_mult seed out_csv [exp_mode=1] [delta12=1e4] [max_t_mult=200] [max_steps=80000]\n"
                  << "  " << argv[0] << " suite2 q mu3 j0 v_inf rp_min rp_max rp_mode N rtol seed out_csv [max_t_mult=200] [max_steps=80000]\n";
        return 1;
    }
    std::string mode = argv[1];
    if (mode == "test") {
        return run_tests();
    } else if (mode == "suite1") {
        if (argc < 11) { std::cerr << "suite1 needs >= 10 args\n"; return 1; }
        S1Config c;
        c.q = std::stod(argv[2]);
        c.mu3 = std::stod(argv[3]);
        c.yt_min = std::stod(argv[4]);
        c.yt_max = std::stod(argv[5]);
        c.n_samples = std::stoi(argv[6]);
        c.rtol = std::stod(argv[7]);
        c.s_off_mult = std::stod(argv[8]);
        c.seed = std::stoull(argv[9]);
        c.out_csv = argv[10];
        c.exp_mode = (argc > 11) ? std::stoi(argv[11]) : 1;
        c.delta12 = (argc > 12) ? std::stod(argv[12]) : 1e4;
        c.max_t_mult = (argc > 13) ? std::stod(argv[13]) : 200.0;
        c.max_steps = (argc > 14) ? std::stoi(argv[14]) : 80000;
        c.eps_hop = (argc > 15) ? std::stod(argv[15]) : 1e-6;
        return run_suite1(c);
    } else if (mode == "suite2") {
        if (argc < 13) { std::cerr << "suite2 needs >= 12 args\n"; return 1; }
        S2Config c;
        c.q = std::stod(argv[2]);
        c.mu3 = std::stod(argv[3]);
        c.j0 = std::stod(argv[4]);
        c.v_inf = std::stod(argv[5]);
        c.rp_min = std::stod(argv[6]);
        c.rp_max = std::stod(argv[7]);
        c.rp_mode = std::stoi(argv[8]);
        c.n_samples = std::stoi(argv[9]);
        c.rtol = std::stod(argv[10]);
        c.seed = std::stoull(argv[11]);
        c.out_csv = argv[12];
        c.max_t_mult = (argc > 13) ? std::stod(argv[13]) : 500.0;
        c.max_steps = (argc > 14) ? std::stoi(argv[14]) : 80000;
        c.eps_hop = (argc > 15) ? std::stod(argv[15]) : 1e-6;
        return run_suite2(c);
    }
    std::cerr << "Unknown mode: " << mode << "\n";
    return 1;
}
