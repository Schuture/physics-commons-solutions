// PC-004380. Effective-Born parton-level radiative model.
// Labels EEX/CEEX denote the approximations implemented here, not results of
// a production generator. n>=2 uses a coherent gamma+Z eikonal partition sum
// evaluated via an exact Kronecker contraction, without exact two-real spin
// amplitudes. See solution.md for limitations and MC errors.
// Compile the original modes with g++ -O3 -std=c++17 qed_mc.cpp.
// ifi_batches.cpp also instantiates this kernel for paired A_FB calculations.
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <stdexcept>
#include <vector>

using cd = std::complex<double>;
constexpr double PI = 3.14159265358979323846;
constexpr double ZETA2 = PI * PI / 6.0;
constexpr double ZETA3 = 1.2020569031595942854;
constexpr double MZ = 91.1876;
constexpr double GZ = 2.4952;
constexpr double GF = 1.1663787e-5;
constexpr double ALPHA_0 = 1.0 / 137.035999084;
constexpr double ALPHA_MZ = 1.0 / 128.952;
constexpr double ALPHA_S = 0.1180;
constexpr double SW2_EFF = 0.23153;
constexpr double SW2_B = 0.2328;
constexpr double RHO_L = 1.0050;
constexpr double RHO_Q = 1.0055;
constexpr double RHO_B = 0.9942;
constexpr double MASS_E = 0.51099895e-3;
constexpr double M_MU = 0.1056583755;
constexpr double M_TAU = 1.77686;
constexpr double M_PI_C = 0.13957039;
constexpr double M_PI_0 = 0.1349768;
constexpr double M_RHO = 0.77526;
constexpr double G_RHO = 0.1491;
constexpr double CONV_NB = 389379.3721;

struct Vec4 {
    double e, x, y, z;
    Vec4 operator+(const Vec4& o) const { return {e + o.e, x + o.x, y + o.y, z + o.z}; }
    Vec4 operator-(const Vec4& o) const { return {e - o.e, x - o.x, y - o.y, z - o.z}; }
    Vec4 operator*(double a) const { return {e * a, x * a, y * a, z * a}; }
};

inline double dot(const Vec4& a, const Vec4& b) {
    return a.e * b.e - a.x * b.x - a.y * b.y - a.z * b.z;
}
inline double dot3(const Vec4& a, const Vec4& b) {
    return a.x * b.x + a.y * b.y + a.z * b.z;
}
inline double p3norm(const Vec4& a) {
    return std::sqrt(std::max(0.0, a.x * a.x + a.y * a.y + a.z * a.z));
}
inline double m2(const Vec4& a) { return dot(a, a); }
inline double angle_between(const Vec4& a, const Vec4& b) {
    double na = p3norm(a), nb = p3norm(b);
    if (na <= 0.0 || nb <= 0.0) return 0.0;
    double c = std::clamp(dot3(a, b) / (na * nb), -1.0, 1.0);
    return std::acos(c);
}
inline Vec4 boost_from_rest(const Vec4& p_rest, const Vec4& parent) {
    // Boost p_rest from parent's rest frame to lab frame where parent has 4-momentum `parent`.
    double M = std::sqrt(std::max(1e-30, m2(parent)));
    double bp = dot3(parent, p_rest) / M;
    double gamma = parent.e / M;
    double fact = (bp / (gamma + 1.0) + p_rest.e) / M;
    return {
        gamma * p_rest.e + bp,
        p_rest.x + fact * parent.x,
        p_rest.y + fact * parent.y,
        p_rest.z + fact * parent.z
    };
}
inline Vec4 boost_to_rest(const Vec4& p_lab, const Vec4& frame) {
    Vec4 inv = {frame.e, -frame.x, -frame.y, -frame.z};
    return boost_from_rest(p_lab, inv);
}

// Fast deterministic xoshiro256** PRNG
struct RNG {
    static constexpr bool is_net = false;
    uint64_t s[4];
    explicit RNG(uint64_t seed) {
        uint64_t z = seed + 0x9e3779b97f4a7c15ULL;
        for (int i = 0; i < 4; ++i) {
            z += 0x9e3779b97f4a7c15ULL;
            uint64_t t = z;
            t = (t ^ (t >> 30)) * 0xbf58476d1ce4e5b9ULL;
            t = (t ^ (t >> 27)) * 0x94d049bb133111ebULL;
            s[i] = t ^ (t >> 31);
        }
    }
    static inline uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
    inline uint64_t next_u64() {
        uint64_t res = rotl(s[1] * 5, 7) * 9;
        uint64_t t = s[1] << 17;
        s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3];
        s[2] ^= t; s[3] = rotl(s[3], 45);
        return res;
    }
    inline double uniform() { return (next_u64() >> 11) * (1.0 / 9007199254740992.0); }
    inline int poisson(double mean) {
        if (mean <= 0.0) return 0;
        if (mean < 30.0) {
            double L = std::exp(-mean), p = 1.0;
            int k = 0;
            do { ++k; p *= uniform(); } while (p > L);
            return k - 1;
        }
        // Gaussian fallback (never reached here since YFS mean ~ 0.1-2)
        double u1 = std::max(1e-300, uniform()), u2 = uniform();
        double g = std::sqrt(-2.0 * std::log(u1)) * std::cos(2.0 * PI * u2);
        return std::max(0, (int)std::llround(mean + std::sqrt(mean) * g));
    }
};

// Complex dilogarithm via Bernoulli expansion in w = -ln(1 - z) on |z| <= 1, Re(z) <= 0.5.
cd li2_complex(cd z) {
    // Map to |z| <= 1 and Re(z) <= 0.5 using exact reflection/inversion identities.
    double az = std::abs(z);
    if (az < 1e-15) return z;
    if (std::abs(z - 1.0) < 1e-15) return cd(ZETA2, 0.0);
    if (az > 1.0) {
        // Li_2(z) = -Li_2(1/z) - pi^2/6 - 0.5 * ln(-z)^2
        cd lnz = std::log(-z);
        return -li2_complex(1.0 / z) - cd(ZETA2, 0.0) - 0.5 * lnz * lnz;
    }
    if (z.real() > 0.5) {
        // Li_2(z) = pi^2/6 - ln(z)*ln(1-z) - Li_2(1-z)
        return cd(ZETA2, 0.0) - std::log(z) * std::log(1.0 - z) - li2_complex(1.0 - z);
    }
    // Transform w = -ln(1 - z), Li_2(z) = sum B_k w^{k+1} / (k+1)! (skip odd k>=3 where B_k == 0).
    static const double B[] = {
        1.0, -0.5, 1.0/6.0, 0.0, -1.0/30.0, 0.0, 1.0/42.0, 0.0, -1.0/30.0, 0.0,
        5.0/66.0, 0.0, -691.0/2730.0, 0.0, 7.0/6.0, 0.0, -3617.0/510.0, 0.0, 43867.0/798.0, 0.0
    };
    cd w = -std::log(1.0 - z);
    cd sum(0.0, 0.0), wp = w;
    double fact = 1.0;
    for (int k = 0; k < 20; ++k) {
        if (k > 0) fact *= (double)(k + 1);
        if (B[k] == 0.0) { wp *= w; continue; }
        cd term = (B[k] / fact) * wp;
        sum += term;
        if (std::abs(term) < 1e-16 * std::max(1.0, std::abs(sum))) break;
        wp *= w;
    }
    return sum;
}

// =============================================================================
// Exact 2-component Weyl spinor-helicity algebra for arbitrary massive fermions
// (Chiral representation: gamma^0 = [[0,1],[1,0]], gamma^i = [[0,sigma^i],[-sigma^i,0]])
// =============================================================================
using CVec2 = std::array<cd, 2>;
using CMat2 = std::array<std::array<cd, 2>, 2>;

inline CMat2 sigma_dot_p(const Vec4& p) {
    // p_mu sigma^mu = p^0 I - p_i sigma^i
    return {{{cd(p.e - p.z, 0.0), cd(-p.x, p.y)},
             {cd(-p.x, -p.y), cd(p.e + p.z, 0.0)}}};
}
inline CMat2 sigmabar_dot_p(const Vec4& p) {
    // p_mu sigmabar^mu = p^0 I + p_i sigma^i
    return {{{cd(p.e + p.z, 0.0), cd(p.x, -p.y)},
             {cd(p.x, p.y), cd(p.e - p.z, 0.0)}}};
}
inline CVec2 matvec(const CMat2& M, const CVec2& v) {
    return {M[0][0] * v[0] + M[0][1] * v[1], M[1][0] * v[0] + M[1][1] * v[1]};
}
inline cd vdot(const CVec2& a, const CVec2& b) {
    return a[0] * b[0] + a[1] * b[1];
}
inline CVec2 conjv(const CVec2& a) { return {std::conj(a[0]), std::conj(a[1])}; }

// Build exact 4-component Dirac spinor u(p, h) and v(p, h) in chiral basis
// h = -1 (left-handed helicity), h = +1 (right-handed helicity) along p's 3-momentum.
struct Spinor4 {
    CVec2 L, R;
};

Spinor4 make_u(const Vec4& p, int h) {
    double pnorm = p3norm(p);
    CVec2 xi;
    if (pnorm < 1e-15) {
        xi = (h > 0) ? CVec2{cd(1,0), cd(0,0)} : CVec2{cd(0,0), cd(1,0)};
    } else {
        double ct = std::clamp(p.z / pnorm, -1.0, 1.0);
        double st = std::sqrt(std::max(0.0, 1.0 - ct * ct));
        double phi = std::atan2(p.y, p.x);
        double ch = std::sqrt(0.5 * (1.0 + ct));
        double sh = std::sqrt(0.5 * (1.0 - ct));
        cd ep = std::exp(cd(0.0, phi));
        if (h > 0) xi = {cd(ch, 0.0), sh * ep};
        else       xi = {-sh * std::conj(ep), cd(ch, 0.0)};
    }
    double sp = std::sqrt(std::max(0.0, p.e + h * pnorm));
    double sm = std::sqrt(std::max(0.0, p.e - h * pnorm));
    // u = [ sqrt(p.sigma) xi, sqrt(p.sigmabar) xi ]^T; for eigenstate sigma.phat xi = h xi:
    //   p.sigma xi = (E - h |p|) xi, p.sigmabar xi = (E + h |p|) xi
    return {{xi[0] * sm, xi[1] * sm}, {xi[0] * sp, xi[1] * sp}};
}

Spinor4 make_v(const Vec4& p, int h) {
    // Charge-conjugate / opposite-helicity eigenstate: v(p, h) = C ubar^T -> in chiral basis
    // for sigma.phat eta = -h eta: v = [ +h sqrt(E+h|p|) eta, -h sqrt(E-h|p|) eta ]
    double pnorm = p3norm(p);
    CVec2 eta;
    int sgn = -h;
    if (pnorm < 1e-15) {
        eta = (sgn > 0) ? CVec2{cd(1,0), cd(0,0)} : CVec2{cd(0,0), cd(1,0)};
    } else {
        double ct = std::clamp(p.z / pnorm, -1.0, 1.0);
        double phi = std::atan2(p.y, p.x);
        double ch = std::sqrt(0.5 * (1.0 + ct));
        double sh = std::sqrt(0.5 * (1.0 - ct));
        cd ep = std::exp(cd(0.0, phi));
        if (sgn > 0) eta = {cd(ch, 0.0), sh * ep};
        else         eta = {-sh * std::conj(ep), cd(ch, 0.0)};
    }
    double s1 = std::sqrt(std::max(0.0, p.e + h * pnorm));
    double s2 = std::sqrt(std::max(0.0, p.e - h * pnorm));
    return {{eta[0] * (h * s1), eta[1] * (h * s1)}, {eta[0] * (-h * s2), eta[1] * (-h * s2)}};
}

// Compute ubar * gamma^mu * v (mu = 0,1,2,3) for chiral currents (proj = -1 for L, +1 for R)
// ubar = u^dag gamma^0 = (u.R^dag, u.L^dag).
// ubar gamma^mu (P_L) v = u.L^dag sigmabar^mu v.L; ubar gamma^mu (P_R) v = u.R^dag sigma^mu v.R.
inline std::array<cd, 4> current_chiral(const Spinor4& ubar_src, const Spinor4& v, int chiral) {
    CVec2 a = conjv((chiral < 0) ? ubar_src.L : ubar_src.R);
    CVec2 b = (chiral < 0) ? v.L : v.R;
    // Wait: sigma^mu = (I, sigma^i), sigmabar^mu = (I, -sigma^i)
    double sgn = (chiral < 0) ? -1.0 : 1.0;
    cd c0 = a[0] * b[0] + a[1] * b[1];
    cd cx = sgn * (a[0] * b[1] + a[1] * b[0]);
    cd cy = sgn * (cd(0, -1) * a[0] * b[1] + cd(0, 1) * a[1] * b[0]);
    cd cz = sgn * (a[0] * b[0] - a[1] * b[1]);
    return {c0, cx, cy, cz};
}
inline cd cdot(const std::array<cd, 4>& a, const std::array<cd, 4>& b) {
    return a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3];
}
inline Spinor4 apply_slash(const std::array<cd, 4>& eps, const Spinor4& psi) {
    // gamma^mu eps_mu = [[0, eps.sigma], [eps.sigmabar, 0]]
    // with Minkowski eps_mu = (eps^0, -eps^x, -eps^y, -eps^z):
    //   eps.sigma = eps^0 I - eps^i sigma^i, eps.sigmabar = eps^0 I + eps^i sigma^i
    CMat2 es = {{{eps[0] - eps[3], -eps[1] + cd(0, 1) * eps[2]},
                 {-eps[1] - cd(0, 1) * eps[2], eps[0] + eps[3]}}};
    CMat2 eb = {{{eps[0] + eps[3],  eps[1] - cd(0, 1) * eps[2]},
                 { eps[1] + cd(0, 1) * eps[2], eps[0] - eps[3]}}};
    return {matvec(es, psi.R), matvec(eb, psi.L)};
}
inline Spinor4 apply_prop(const Vec4& q, double m, const Spinor4& psi) {
    // (qslash + m) * psi
    std::array<cd, 4> qc = {cd(q.e, 0), cd(q.x, 0), cd(q.y, 0), cd(q.z, 0)};
    Spinor4 r = apply_slash(qc, psi);
    r.L[0] += m * psi.L[0]; r.L[1] += m * psi.L[1];
    r.R[0] += m * psi.R[0]; r.R[1] += m * psi.R[1];
    return r;
}
inline Spinor4 apply_slash_left(const Spinor4& lhs, const std::array<cd, 4>& eps) {
    // Returns w such that w^dag gamma^0 * psi = (lhs^dag gamma^0) * (epsslash * psi)
    // i.e. w.R^dag = lhs.L^dag (eps.sigmabar), w.L^dag = lhs.R^dag (eps.sigma)
    // => w.R = (eps.sigmabar)^dag lhs.L, w.L = (eps.sigma)^dag lhs.R
    // Note (eps^0 I + eps^i sigma^i)^dag = eps^{0*} I + eps^{i*} sigma^i (Hermitian sigma^i!)
    cd e0 = std::conj(eps[0]), ex = std::conj(eps[1]), ey = std::conj(eps[2]), ez = std::conj(eps[3]);
    CMat2 ebd = {{{e0 + ez,  ex - cd(0, 1) * ey},
                  {ex + cd(0, 1) * ey, e0 - ez}}};
    CMat2 esd = {{{e0 - ez, -ex + cd(0, 1) * ey},
                  {-ex - cd(0, 1) * ey, e0 + ez}}};
    return {matvec(esd, lhs.R), matvec(ebd, lhs.L)};
}
inline Spinor4 apply_prop_left(const Spinor4& lhs, const Vec4& q, double m) {
    std::array<cd, 4> qc = {cd(q.e, 0), cd(q.x, 0), cd(q.y, 0), cd(q.z, 0)};
    Spinor4 r = apply_slash_left(lhs, qc);
    r.L[0] += m * lhs.L[0]; r.L[1] += m * lhs.L[1];
    r.R[0] += m * lhs.R[0]; r.R[1] += m * lhs.R[1];
    return r;
}

// Orthonormal transverse polarization vectors for photon momentum k (sigma = +-1)
std::array<cd, 4> photon_pol(const Vec4& k, int sigma, double rot_phase = 0.0) {
    double kn = p3norm(k);
    double kx = k.x / kn, ky = k.y / kn, kz = k.z / kn;
    // Build orthonormal basis (e1, e2) perpendicular to khat
    Vec4 e1, e2;
    if (std::abs(kz) < 0.9) {
        // khat x zhat
        double nx = ky, ny = -kx;
        double nn = std::sqrt(nx * nx + ny * ny);
        e1 = {0, nx / nn, ny / nn, 0};
    } else {
        // khat x xhat
        double ny = kz, nz = -ky;
        double nn = std::sqrt(ny * ny + nz * nz);
        e1 = {0, 0, ny / nn, nz / nn};
    }
    e2 = {0, ky * e1.z - kz * e1.y, kz * e1.x - kx * e1.z, kx * e1.y - ky * e1.x};
    double c = std::cos(rot_phase), s = std::sin(rot_phase);
    Vec4 r1 = {0, c * e1.x + s * e2.x, c * e1.y + s * e2.y, c * e1.z + s * e2.z};
    Vec4 r2 = {0, -s * e1.x + c * e2.x, -s * e1.y + c * e2.y, -s * e1.z + c * e2.z};
    double inv = 1.0 / std::sqrt(2.0);
    // Outgoing photon polarization eps_sigma^*(k)
    return {cd(0, 0),
            inv * cd(r1.x, -sigma * r2.x),
            inv * cd(r1.y, -sigma * r2.y),
            inv * cd(r1.z, -sigma * r2.z)};
}

// =============================================================================
// Flavor definitions & electroweak couplings
// =============================================================================
struct Flavor {
    std::string name;
    double Q, T3, Nc, m;
    bool is_quark;
    double v_f, a_f, gL, gR, qcd;
};

double qcd_fac(bool is_q, const std::string& name, double s) {
    if (!is_q) return 1.0;
    double as = ALPHA_S / PI;
    double r = 1.0 + as + 1.4092 * as * as - 12.767 * as * as * as;
    if (name == "b") r -= 0.0080 * (MZ * MZ / std::max(s, 4.0 * 4.78 * 4.78));
    else if (name == "c") r -= 0.0005 * (MZ * MZ / std::max(s, 4.0 * 1.50 * 1.50));
    return r;
}

Flavor make_flavor(const std::string& name, double mb = 4.78, double mc = 1.50, double mq = 0.20) {
    double Q = -1.0, T3 = -0.5, Nc = 1.0, m = M_MU;
    bool is_q = false;
    if (name == "e")        { Q = -1.0;     T3 = -0.5; Nc = 1; m = MASS_E; is_q = false; }
    else if (name == "mu")  { Q = -1.0;     T3 = -0.5; Nc = 1; m = M_MU;  is_q = false; }
    else if (name == "tau") { Q = -1.0;     T3 = -0.5; Nc = 1; m = M_TAU; is_q = false; }
    else if (name == "u")   { Q =  2.0/3.0; T3 =  0.5; Nc = 3; m = mq;    is_q = true;  }
    else if (name == "d")   { Q = -1.0/3.0; T3 = -0.5; Nc = 3; m = mq;    is_q = true;  }
    else if (name == "s")   { Q = -1.0/3.0; T3 = -0.5; Nc = 3; m = std::max(mq, 0.30); is_q = true; }
    else if (name == "c")   { Q =  2.0/3.0; T3 =  0.5; Nc = 3; m = mc;    is_q = true;  }
    else if (name == "b")   { Q = -1.0/3.0; T3 = -0.5; Nc = 3; m = mb;    is_q = true;  }
    double sw2 = (name == "b") ? SW2_B : SW2_EFF;
    double rho = (name == "b") ? RHO_B : (is_q ? RHO_Q : RHO_L);
    double sr = std::sqrt(rho);
    double a_f = sr * T3;
    double v_f = sr * (T3 - 2.0 * Q * sw2);
    // Note: in chiral projectors P_L = (1-gamma5)/2, P_R = (1+gamma5)/2:
    //   v - a*gamma5 = (v+a)*P_L + (v-a)*P_R
    return {name, Q, T3, Nc, m, is_q, v_f, a_f, v_f + a_f, v_f - a_f, qcd_fac(is_q, name, MZ * MZ)};
}

// Effective s-channel gauge-boson propagator coupling product for chiralities (ce, cf in {-1,+1})
inline cd prop_factor(double s_prop, const Flavor& fe, const Flavor& ff, int ce, int cf,
                      bool s_dep_width = true) {
    static const double CZ2 = (GF * MZ * MZ) / (2.0 * std::sqrt(2.0) * PI * ALPHA_MZ);
    cd prop_g = cd(1.0 / s_prop, 0.0);
    cd den_z = s_dep_width ? cd(s_prop - MZ * MZ, s_prop * GZ / MZ)
                           : cd(s_prop - MZ * MZ, MZ * GZ);
    cd prop_z = cd(CZ2, 0.0) / den_z;
    double ge_g = fe.Q, gf_g = ff.Q;
    double ge_z = (ce < 0) ? fe.gL : fe.gR;
    double gf_z = (cf < 0) ? ff.gL : ff.gR;
    return cd(ge_g * gf_g, 0.0) * prop_g + cd(ge_z * gf_z, 0.0) * prop_z;
}

// Contract initial and final vector currents into separate photon and Z amplitudes.
inline void contract_currents_split(const std::array<cd, 4>& JI_L, const std::array<cd, 4>& JI_R,
                                    const std::array<cd, 4>& JF_L, const std::array<cd, 4>& JF_R,
                                    double s_prop, const Flavor& fe, const Flavor& ff,
                                    cd& amp_g, cd& amp_z) {
    static const double CZ2 = (GF * MZ * MZ) / (2.0 * std::sqrt(2.0) * PI * ALPHA_MZ);
    cd cLL = cdot(JI_L, JF_L), cLR = cdot(JI_L, JF_R);
    cd cRL = cdot(JI_R, JF_L), cRR = cdot(JI_R, JF_R);
    amp_g = (4.0 * PI * ALPHA_MZ) * (cLL + cLR + cRL + cRR) * cd(fe.Q * ff.Q / s_prop, 0.0);
    amp_z = (4.0 * PI * ALPHA_MZ) * (cLL * (fe.gL * ff.gL) + cLR * (fe.gL * ff.gR)
           + cRL * (fe.gR * ff.gL) + cRR * (fe.gR * ff.gR))
           * (cd(CZ2, 0.0) / cd(s_prop - MZ * MZ, s_prop * GZ / MZ));
}

// Contract initial and final vector currents with exact gamma+Z propagators
inline cd contract_currents(const std::array<cd, 4>& JI_L, const std::array<cd, 4>& JI_R,
                            const std::array<cd, 4>& JF_L, const std::array<cd, 4>& JF_R,
                            double s_prop, const Flavor& fe, const Flavor& ff) {
    cd ag, az;
    contract_currents_split(JI_L, JI_R, JF_L, JF_R, s_prop, fe, ff, ag, az);
    return ag + az;
}

// Effective soft-interference angular fractions from Lorentz dot products:
//   \int (dOmega_k / 4pi) omega^2 S_int(k) = 2 Q_e Q_f ln[(pa.pc)(pb.pd)/((pa.pd)(pb.pc))]
//                                          = 4 Q_e Q_f ln(c_- / c_+).
// Using Mandelstam t/u instead introduces a spurious factor of 2 in ln(t/u) as |cos theta| -> 1
// for massive quarks (e.g., m_b = 4.78 GeV), breaking virtual/real IR and resonance-log cancellation.
inline void eff_cm_cp(const Vec4& pa, const Vec4& pb, const Vec4& pc, const Vec4& pd,
                      double& cm, double& cp) {
    double a = std::sqrt(std::max(1e-30, dot(pa, pc) * dot(pb, pd)));
    double b = std::sqrt(std::max(1e-30, dot(pa, pd) * dot(pb, pc)));
    double s_ab = std::max(1e-30, a + b);
    cm = std::clamp(a / s_ab, 1e-12, 1.0 - 1e-12);
    cp = std::clamp(b / s_ab, 1e-12, 1.0 - 1e-12);
}

inline double yfs_factor_int(double cm, double cp, double eps, double qe, double qf) {
    double li_diff = (li2_complex(cd(cp, 0.0)) - li2_complex(cd(cm, 0.0))).real();
    double val = qe * qf * (ALPHA_0 / PI) * (4.0 * std::log(cm / cp) * std::log(eps) + 2.0 * li_diff);
    return std::clamp(val, -8.0, 8.0);
}

inline cd yfs_delta_B4_res(double cm, double cp, double s_prop, double qe, double qf) {
    // Resonance-log amplitude factor Delta B_4^Z (applied to the Z propagator only; Delta B_4^gamma = 0).
    cd M2(MZ * MZ, -s_prop * GZ / MZ);
    return cd(-2.0 * qe * qf * (ALPHA_0 / PI) * std::log(cm / cp), 0.0)
           * std::log((M2 - s_prop) / M2);
}

// Box residuals in the posted IFI ansatz. The massless and Z branches
// use separate finite parts. No independent loop check is assumed.
cd f_BDP_residual(cd M2_B, double s, double t, double u, bool is_photon) {
    if (is_photon) {
        // Massless photon-box model with the soft logarithm removed.
        double lnt = std::log(std::max(1e-30, -t / s));
        double lnu = std::log(std::max(1e-30, -u / s));
        double lntu = std::log(std::max(1e-30, t / u));
        cd term = (s * (s + 2.0 * t)) / (4.0 * u * u) * cd(lnt * lnt + PI * PI, 0.0)
                  - (s / (2.0 * u)) * cd(lnt, 0.0);
        return term + cd(0.25 * lntu * (lnt + lnu), 0.0);
    }
    // The resonance logarithm is treated separately in yfs_delta_B4_res.
    cd dm = M2_B - s;
    cd log_res = std::log(dm / M2_B);
    double lnt_s = std::log(std::max(1e-30, -t / s));
    cd log_t_M = std::log(cd(-t, 0.0) / M2_B);
    cd li2_u = li2_complex((M2_B + u) / M2_B);
    cd li2_t = li2_complex((M2_B + t) / M2_B);
    cd li2_s = li2_complex(dm / M2_B);
    // Keep the posted argument order in the Z residual.
    cd res = li2_u - li2_t
             + (dm * (u - t - M2_B) / (u * u)) * (cd(lnt_s, 0.0) * log_res + li2_t - li2_s)
             + (dm * dm / (u * s)) * log_res
             + (dm / u) * log_t_M;
    return res;
}

// Evaluate 2->2 squared matrix element summed over ALL 4 final helicities (hc, hd)
// with vertex residuals, Greco resonance factor on the Z propagator only, and linear
// O(alpha) box interference (preventing spurious O(alpha^2) |dM_box|^2 poles as |cos| -> 1).
struct BornPol { double tot, hm, hp; };
BornPol eval_born_ceex0(const Vec4& pa, const Vec4& pb, const Vec4& pc, const Vec4& pd,
                        const Flavor& fe, const Flavor& ff, double s_prop,
                        double cm, double cp,
                        bool include_virt1, bool include_box, bool include_greco,
                        bool include_greco_sub, bool include_virt2,
                        bool include_isr_v, bool include_fsr_v) {
    Spinor4 ua[2] = {make_u(pa, -1), make_u(pa, +1)};
    Spinor4 vb[2] = {make_v(pb, -1), make_v(pb, +1)};
    Spinor4 uc[2] = {make_u(pc, -1), make_u(pc, +1)};
    Spinor4 vd[2] = {make_v(pd, -1), make_v(pd, +1)};

    double s = dot(pa + pb, pa + pb);
    double Le = std::log(s / (fe.m * fe.m));
    double Lf = std::log(s / (ff.m * ff.m));
    double a_pi = ALPHA_0 / PI;

    cd dVe(0.0, 0.0), dVf(0.0, 0.0);
    if (include_virt1) {
        if (include_isr_v) dVe = cd(0.5 * fe.Q * fe.Q * a_pi * (Le - 1.0), 0.5 * fe.Q * fe.Q * a_pi * PI);
        if (include_fsr_v) dVf = cd(0.5 * ff.Q * ff.Q * a_pi * (Lf - 1.0), 0.5 * ff.Q * ff.Q * a_pi * PI);
        if (include_virt2) {
            if (include_isr_v) {
                dVe += 0.5 * dVe * dVe;
                double d2_L1_amp = 0.5 * a_pi * a_pi * Le * (-15.0 / 16.0 + 0.5 * ZETA2 + 1.5 * ZETA3);
                dVe += cd(d2_L1_amp, 0.0);
            }
            if (include_fsr_v) {
                dVf += 0.5 * dVf * dVf;
                double d2f_L1_amp = 0.5 * std::pow(ff.Q, 4) * a_pi * a_pi * Lf * (-15.0 / 16.0 + 0.5 * ZETA2 + 1.5 * ZETA3);
                dVf += cd(d2f_L1_amp, 0.0);
            }
        }
    }
    double nv2 = std::norm((cd(1.0, 0.0) + dVe) * (cd(1.0, 0.0) + dVf));

    cd M2_Z(MZ * MZ, -s_prop * GZ / MZ);
    cd z_greco = (include_greco && s_prop > 0.0)
                 ? std::exp(yfs_delta_B4_res(cm, cp, s_prop, fe.Q, ff.Q))
                 : cd(1.0, 0.0);
    const bool do_box = (include_box && s_prop > 0.0 && cm > 1e-4 && cp > 1e-4);
    double t_eff = -s * cm, u_eff = -s * cp;
    cd fg_same(0, 0), fg_opp(0, 0), fz_same(0, 0), fz_opp(0, 0);
    double a_box = a_pi * fe.Q * ff.Q;
    if (do_box) {
        fg_same = f_BDP_residual(cd(0, 0), s, t_eff, u_eff, true);
        fg_opp  = f_BDP_residual(cd(0, 0), s, u_eff, t_eff, true);
        fz_same = f_BDP_residual(M2_Z, s, t_eff, u_eff, false);
        fz_opp  = f_BDP_residual(M2_Z, s, u_eff, t_eff, false);
        if (!include_greco_sub) {
            cd greco_log = -2.0 * std::log(cm / cp) * std::log((M2_Z - s_prop) / M2_Z);
            fz_same += greco_log;
            fz_opp  -= greco_log;
        }
    }

    double hm = 0.0, hp = 0.0;
    for (int ie = 0; ie < 2; ++ie) {
        int he = (ie == 0) ? -1 : +1;
        auto JI_L = current_chiral(vb[1 - ie], ua[ie], -1);
        auto JI_R = current_chiral(vb[1 - ie], ua[ie], +1);
        for (int ic = 0; ic < 2; ++ic) {
            int hf = (ic == 0) ? -1 : +1;
            for (int id = 0; id < 2; ++id) {
                auto JF_L = current_chiral(uc[ic], vd[id], -1);
                auto JF_R = current_chiral(uc[ic], vd[id], +1);
                cd amp_g, amp_z;
                contract_currents_split(JI_L, JI_R, JF_L, JF_R, s_prop, fe, ff, amp_g, amp_z);
                cd amp_zg = amp_z * z_greco;
                cd m_on = amp_g + amp_zg;
                double msq = std::norm(m_on);
                if (do_box && id == 1 - ic) {
                    double sgn = (he == hf) ? 1.0 : -1.0;
                    cd fg = (he == hf) ? fg_same : fg_opp;
                    cd fz = (he == hf) ? fz_same : fz_opp;
                    cd dm_box = cd(a_box * sgn, 0.0) * (amp_g * fg + amp_zg * fz);
                    double db = 2.0 * std::real(std::conj(m_on) * dm_box);
                    msq = std::max(0.0, msq + db);
                }
                msq *= nv2;
                if (ic == 0) hm += msq; else hp += msq;
            }
        }
    }
    return {0.25 * (hm + hp), 0.25 * hm, 0.25 * hp};
}

// Compute exact Born squared matrix element summed over all (he, hf, hd) for arbitrary fermion mass m_f
// Returns (sum_all, sum_hf_minus, sum_hf_plus) averaged over 4 initial spins!
BornPol exact_born_sq(const Vec4& pa, const Vec4& pb, const Vec4& pc, const Vec4& pd,
                      const Flavor& fe, const Flavor& ff, double s_prop) {
    Spinor4 ua[2] = {make_u(pa, -1), make_u(pa, +1)};
    Spinor4 vb[2] = {make_v(pb, -1), make_v(pb, +1)};
    Spinor4 uc[2] = {make_u(pc, -1), make_u(pc, +1)};
    Spinor4 vd[2] = {make_v(pd, -1), make_v(pd, +1)};
    double hm = 0.0, hp = 0.0;
    for (int ie = 0; ie < 2; ++ie) {
        auto JI_L = current_chiral(vb[1 - ie], ua[ie], -1);
        auto JI_R = current_chiral(vb[1 - ie], ua[ie], +1);
        for (int ic = 0; ic < 2; ++ic) {
            for (int id = 0; id < 2; ++id) {
                auto JF_L = current_chiral(uc[ic], vd[id], -1);
                auto JF_R = current_chiral(uc[ic], vd[id], +1);
                cd m = contract_currents(JI_L, JI_R, JF_L, JF_R, s_prop, fe, ff);
                double msq = std::norm(m);
                if (ic == 0) hm += msq; else hp += msq;
            }
        }
    }
    return {0.25 * (hm + hp), 0.25 * hm, 0.25 * hp};
}

// Exact 1-photon tree-level current J_I^\mu(k) and J_F^\mu(k) for arbitrary mass m_f!
// Returns pair (JI_L, JI_R) for emission from incoming e^-(pa), e^+(pb) with outgoing photon (k, eps*).
inline void isr_1gamma_currents(const Spinor4& ua, const Spinor4& vb,
                                const Vec4& pa, const Vec4& pb, const Vec4& k,
                                const std::array<cd, 4>& eps_star, double qe, double me,
                                std::array<cd, 4>& JI_L, std::array<cd, 4>& JI_R) {
    // Diagrams: (1) emission off e^-(pa): propagator (pa - k), denom (pa-k)^2 - me^2 = -2 pa.k
    //           (2) emission off e^+(pb): propagator (k - pb), denom (pb-k)^2 - me^2 = -2 pb.k
    // Charge flow: incoming e^- has -q_e, incoming e^+ has +q_e => relative minus sign!
    // Check Ward identity: replace eps_star -> k:
    //   (-q_e) * [ kslash*(pa-k+m)/(-2 pa.k) + ... ]:
    //   kslash*(pa-k+m)*u(a) = (2 pa.k - (pa-m)*kslash)*u(a) = +2 pa.k * u(a) => divides by -2 pa.k = -u(a)!
    //   vbar(b)*(k-pb+m)*kslash = vbar(b)*(-2 pb.k) => divides by -2 pb.k = +vbar(b)!
    //   Sum = (-u + u) = 0!! EXACT!!
    double da = -2.0 * dot(pa, k);
    double db = -2.0 * dot(pb, k);
    Spinor4 u1 = apply_prop(pa - k, me, apply_slash(eps_star, ua));
    double fa = -qe / da;
    u1.L[0] *= fa; u1.L[1] *= fa; u1.R[0] *= fa; u1.R[1] *= fa;

    Spinor4 v1 = apply_slash_left(apply_prop_left(vb, k - pb, me), eps_star);
    double fb = -qe / db;
    v1.L[0] *= fb; v1.L[1] *= fb; v1.R[0] *= fb; v1.R[1] *= fb;
    // Wait: check sign of second diagram!
    // vbar(b) eps* (k - pb + m) gamma^mu u(a) / (-2 pb.k):
    // When eps* -> k: vbar(b) kslash (k - pb + m) = vbar(b) [ k^2 - (2 pb.k - (pb+m)kslash) ]
    // Wait: vbar(b)*(pbslash + m) = 0! So vbar(b)*kslash*(k-pb+m) = -vbar(b)*kslash*(pb-m) = -vbar(b)*(2 pb.k - (pb+m)kslash) = -2 pb.k * vbar(b)!
    // Divide by (-2 pb.k) -> +vbar(b)!
    // And diagram 1 when eps* -> k: (pa-k+m)*kslash*u(a) = (pa+m)*kslash*u(a) = (2 pa.k - kslash*(pa-m))*u(a) = +2 pa.k * u(a)!
    // Divide by (-2 pa.k) -> -u(a)!
    // SO diagram1 + diagram2 with SAME sign `fa = qe/da, fb = qe/db` cancels identically!!
    // (In apply_slash_left, we applied eps first then prop, so swap order to match vbar * eps* * (k-pb+m)!)
    Spinor4 v2 = apply_prop_left(apply_slash_left(vb, eps_star), k - pb, me);
    double f_diag1 = qe / da;
    double f_diag2 = qe / db;
    // Rescale u1 (computed with -qe/da above -> multiply by -1)
    u1.L[0] = -u1.L[0]; u1.L[1] = -u1.L[1]; u1.R[0] = -u1.R[0]; u1.R[1] = -u1.R[1];
    v2.L[0] *= f_diag2; v2.L[1] *= f_diag2; v2.R[0] *= f_diag2; v2.R[1] *= f_diag2;
    auto c1L = current_chiral(vb, u1, -1), c2L = current_chiral(v2, ua, -1);
    auto c1R = current_chiral(vb, u1, +1), c2R = current_chiral(v2, ua, +1);
    for (int i = 0; i < 4; ++i) {
        JI_L[i] = c1L[i] + c2L[i];
        JI_R[i] = c1R[i] + c2R[i];
    }
}

inline void fsr_1gamma_currents(const Spinor4& uc, const Spinor4& vd,
                                const Vec4& pc, const Vec4& pd, const Vec4& k,
                                const std::array<cd, 4>& eps_star, double qf, double mf,
                                std::array<cd, 4>& JF_L, std::array<cd, 4>& JF_R) {
    // Diagrams: (1) emission off outgoing f(pc): ubar(c) eps* (pc+k+m) gamma^mu v(d) / (+2 pc.k)
    //           (2) emission off outgoing fbar(pd): ubar(c) gamma^mu (-pd-k+m) eps* v(d) / (+2 pd.k)
    // Check Ward identity (eps* -> k):
    //   d1: ubar(c) kslash (pc+k+m) / (2 pc.k) = ubar(c) (2 pc.k) / (2 pc.k) = +ubar(c)
    //   d2: (-pd-k+m) kslash v(d) / (2 pd.k) = -(pd-m) kslash v(d) / (2 pd.k) = -2 pd.k v(d) / (2 pd.k) = -v(d)
    //   Sum = 0!! EXACT!!
    double dc = 2.0 * dot(pc, k);
    double dd = 2.0 * dot(pd, k);
    Spinor4 u1 = apply_prop_left(apply_slash_left(uc, eps_star), pc + k, mf);
    double f1 = qf / dc;
    u1.L[0] *= f1; u1.L[1] *= f1; u1.R[0] *= f1; u1.R[1] *= f1;

    Spinor4 v2 = apply_prop(Vec4{-pd.e - k.e, -pd.x - k.x, -pd.y - k.y, -pd.z - k.z}, mf, apply_slash(eps_star, vd));
    double f2 = qf / dd;
    v2.L[0] *= f2; v2.L[1] *= f2; v2.R[0] *= f2; v2.R[1] *= f2;

    auto c1L = current_chiral(u1, vd, -1), c2L = current_chiral(uc, v2, -1);
    auto c1R = current_chiral(u1, vd, +1), c2R = current_chiral(uc, v2, +1);
    for (int i = 0; i < 4; ++i) {
        JF_L[i] = c1L[i] + c2L[i];
        JF_R[i] = c1R[i] + c2R[i];
    }
}

// Soft photon eikonal factors (real, positive definite for I and F)
inline double S_tilde_I(const Vec4& pa, const Vec4& pb, const Vec4& k, double me, double qe) {
    double ak = dot(pa, k), bk = dot(pb, k), ab = dot(pa, pb);
    return qe * qe * (2.0 * ab / (ak * bk) - me * me / (ak * ak) - me * me / (bk * bk));
}
inline double S_tilde_F(const Vec4& pc, const Vec4& pd, const Vec4& k, double mf, double qf) {
    double ck = dot(pc, k), dk = dot(pd, k), cd_ = dot(pc, pd);
    return qf * qf * (2.0 * cd_ / (ck * dk) - mf * mf / (ck * ck) - mf * mf / (dk * dk));
}
inline double S_tilde_Int(const Vec4& pa, const Vec4& pb, const Vec4& pc, const Vec4& pd,
                          const Vec4& k, double qe, double qf) {
    double ak = dot(pa, k), bk = dot(pb, k), ck = dot(pc, k), dk = dot(pd, k);
    return 2.0 * qe * qf * (dot(pa, pc) / (ak * ck) + dot(pb, pd) / (bk * dk)
                          - dot(pa, pd) / (ak * dk) - dot(pb, pc) / (bk * ck));
}

// Complex CEEX polarization soft factor s_I^(sigma)(k) and s_F^(sigma)(k)
inline cd soft_s_factor(const Vec4& p1, const Vec4& p2, const Vec4& k,
                        const std::array<cd, 4>& eps_star, double q) {
    std::array<cd, 4> p1c = {cd(p1.e,0), cd(p1.x,0), cd(p1.y,0), cd(p1.z,0)};
    std::array<cd, 4> p2c = {cd(p2.e,0), cd(p2.x,0), cd(p2.y,0), cd(p2.z,0)};
    return q * (cdot(p1c, eps_star) / dot(p1, k) - cdot(p2c, eps_star) / dot(p2, k));
}

// Virtual and unresolved-photon exponents at k0 = eps * sqrt(s)/2.
double yfs_factor_I(double s, double eps, double qe) {
    double Le = std::log(s / (MASS_E * MASS_E));
    double gI = qe * qe * (ALPHA_0 / PI) * (Le - 1.0);
    return 2.0 * gI * std::log(eps) + 0.5 * gI + qe * qe * (ALPHA_0 / PI) * (2.0 * ZETA2 - 0.5);
}
double yfs_factor_F(double sf, double eps_f, double mf, double qf) {
    // Light-mass limit or finite-mass modification, as in the archive.
    double beta = std::sqrt(std::max(1e-12, 1.0 - 4.0 * mf * mf / sf));
    double Lf = std::log(sf / (mf * mf));
    if (mf * mf / sf < 1e-4) {
        double gF = qf * qf * (ALPHA_0 / PI) * (Lf - 1.0);
        return 2.0 * gF * std::log(eps_f) + 0.5 * gF + qf * qf * (ALPHA_0 / PI) * (2.0 * ZETA2 - 0.5);
    }
    double Lb = std::log((1.0 + beta) / (1.0 - beta));
    double gF = qf * qf * (ALPHA_0 / PI) * (0.5 * (1.0 + beta * beta) / beta * Lb - 1.0);
    // The finite term below is a beta-scaled ansatz.
    double d_fin = qf * qf * (ALPHA_0 / PI) * (
        0.5 * Lb / beta * (1.0 - beta) * 0.0 + 0.5 * (1.0 + beta * beta) / beta * (
            -0.5 * Lb + 2.0 * ZETA2) * 0.0 + (2.0 * ZETA2 - 0.5) * beta
    );
    return 2.0 * gF * std::log(eps_f) + 0.5 * gF + d_fin;
}

// Exact O(nh * 2^nh) Kronecker contraction: given 2x2 symmetric matrices [[a_j, b_j], [b_j, d_j]]
// for j=0..nh-1, computes u = (bigotimes_j M_j) * v in place.
inline void kronecker_sym2(int nh, const double* a, const double* b, const double* d, double* v) {
    const int M = 1 << nh;
    for (int j = 0; j < nh; ++j) {
        const int step = 1 << j;
        const double aj = a[j], bj = b[j], dj = d[j];
        for (int base = 0; base < M; base += 2 * step) {
            for (int o = 0; o < step; ++o) {
                const int i0 = base + o, i1 = i0 + step;
                const double v0 = v[i0], v1 = v[i1];
                v[i0] = aj * v0 + bj * v1;
                v[i1] = bj * v0 + dj * v1;
            }
        }
    }
}

// =============================================================================
// Startup checks at fixed kinematics: currents, polarization, Born, soft FSR,
// complex dilogarithm, massive soft-IFI angular integral, and Kronecker algebra.
// =============================================================================
void run_self_tests() {
    Vec4 pa = {MZ / 2, 0, 0, std::sqrt(MZ * MZ / 4 - MASS_E * MASS_E)};
    Vec4 pb = {MZ / 2, 0, 0, -pa.z};
    double th = 0.85, mf = 4.78;
    double pf = std::sqrt(MZ * MZ / 4 - mf * mf);
    Vec4 pc = {MZ / 2, pf * std::sin(th), 0, pf * std::cos(th)};
    Vec4 pd = {MZ / 2, -pc.x, -pc.y, -pc.z};
    Vec4 k = {12.3, 12.3 * 0.3, 12.3 * 0.4, 12.3 * std::sqrt(1.0 - 0.09 - 0.16)};
    std::array<cd, 4> kc = {cd(k.e, 0), cd(k.x, 0), cd(k.y, 0), cd(k.z, 0)};

    auto ua = make_u(pa, -1), vb = make_v(pb, +1);
    auto uc = make_u(pc, -1), vd = make_v(pd, +1);
    std::array<cd, 4> JIL, JIR, JFL, JFR;
    isr_1gamma_currents(ua, vb, pa, pb, k, kc, -1.0, MASS_E, JIL, JIR);
    fsr_1gamma_currents(uc, vd, pc, pd, k, kc, -1.0/3.0, mf, JFL, JFR);
    double wI = std::max(std::abs(JIL[0]) + std::abs(JIL[3]), std::abs(JIR[0]) + std::abs(JIR[3]));
    double wF = std::max(std::abs(JFL[0]) + std::abs(JFL[3]), std::abs(JFR[0]) + std::abs(JFR[3]));

    // Check polarization rotation gauge invariance for |M_1|^2
    auto e1 = photon_pol(k, +1, 0.0), e2 = photon_pol(k, +1, 1.17);
    auto e1m = photon_pol(k, -1, 0.0), e2m = photon_pol(k, -1, 1.17);
    auto fb = make_flavor("b", mf), fe = make_flavor("e");
    auto calc_pol = [&](const std::array<cd,4>& ep, const std::array<cd,4>& em) {
        double sum = 0;
        for (int pol = 0; pol < 2; ++pol) {
            const auto& e = (pol == 0) ? ep : em;
            std::array<cd,4> l1, r1, l2, r2;
            fsr_1gamma_currents(uc, vd, pc, pd, k, e, fb.Q, fb.m, l2, r2);
            auto il = current_chiral(vb, ua, -1), ir = current_chiral(vb, ua, +1);
            sum += std::norm(contract_currents(il, ir, l2, r2, MZ * MZ, fe, fb));
        }
        return sum;
    };
    double g1 = calc_pol(e1, e1m), g2 = calc_pol(e2, e2m);

    // Check exact Born vs ew_params analytic formula at MZ
    auto bp = exact_born_sq(pa, pb, pc, pd, fe, fb, MZ * MZ);
    double s_test = MZ * MZ;
    double beta = std::sqrt(1 - 4 * mf * mf / s_test);
    double ct = std::cos(th);
    double chi_re = (GF * MZ * MZ / (2 * std::sqrt(2) * PI * ALPHA_MZ)) * 0.0;
    double chi_abs2 = std::pow((GF * MZ * MZ / (2 * std::sqrt(2) * PI * ALPHA_MZ)) * MZ / GZ, 2);
    double vv = (fe.Q*fb.Q)*(fe.Q*fb.Q) + (fe.v_f*fe.v_f + fe.a_f*fe.a_f)*fb.v_f*fb.v_f*chi_abs2;
    double aa = (fe.v_f*fe.v_f + fe.a_f*fe.a_f)*fb.a_f*fb.a_f*chi_abs2;
    double c_fb = beta * 4.0 * fe.v_f * fe.a_f * fb.v_f * fb.a_f * chi_abs2;
    double dsig_an = std::pow(4*PI*ALPHA_MZ/s_test, 2) * (s_test*s_test) * (vv*(1+ct*ct + (1-beta*beta)*(1-ct*ct)) + aa*beta*beta*(1+ct*ct) + 2*c_fb*ct);
    double rel_born = std::abs(bp.tot - dsig_an) / dsig_an;

    // Check soft-photon theorem for FSR (k -> 1e-4 GeV)
    Vec4 ks = {1e-4, 1e-4 * 0.3, 1e-4 * 0.4, 1e-4 * std::sqrt(1.0 - 0.09 - 0.16)};
    double m1_soft = 0.0;
    for (int pol = 0; pol < 2; ++pol) {
        auto ep = photon_pol(ks, pol == 0 ? 1 : -1);
        std::array<cd,4> l2, r2;
        fsr_1gamma_currents(uc, vd, pc, pd, ks, ep, fb.Q, fb.m, l2, r2);
        auto il = current_chiral(vb, ua, -1), ir = current_chiral(vb, ua, +1);
        m1_soft += std::norm(contract_currents(il, ir, l2, r2, MZ * MZ, fe, fb));
    }
    auto il0 = current_chiral(vb, ua, -1), ir0 = current_chiral(vb, ua, +1);
    auto jl0 = current_chiral(uc, vd, -1), jr0 = current_chiral(uc, vd, +1);
    double m0_sq = std::norm(contract_currents(il0, ir0, jl0, jr0, MZ * MZ, fe, fb));
    double eik_pred = m0_sq * S_tilde_F(pc, pd, ks, fb.m, fb.Q);
    double rel_soft = std::abs(m1_soft - eik_pred) / eik_pred;

    // Check complex dilogarithm accuracy against exact identities
    double err_li2 = std::max({
        std::abs(li2_complex(cd(0.5, 0.0)) - cd(ZETA2 * 0.5 - 0.5 * std::log(2.0) * std::log(2.0), 0.0)),
        std::abs(li2_complex(cd(-1.0, 0.0)) - cd(-ZETA2 * 0.5, 0.0)),
        std::abs(li2_complex(cd(0.3, 0.7)) + li2_complex(cd(0.7, -0.7))
                 - (cd(ZETA2, 0.0) - std::log(cd(0.3, 0.7)) * std::log(cd(0.7, -0.7))))
    });

    // Check massive soft-IFI angular integral against 4 Q_e Q_f ln(cm/cp) at m_b = 4.78 GeV
    double cm_t, cp_t;
    eff_cm_cp(pa, pb, pc, pd, cm_t, cp_t);
    double ifi_int_num = 0.0;
    const int n_ct = 128, n_ph = 64;
    for (int ic = 0; ic < n_ct; ++ic) {
        double c_k = -1.0 + (2.0 * ic + 1.0) / n_ct;
        double s_k = std::sqrt(std::max(0.0, 1.0 - c_k * c_k));
        for (int ip = 0; ip < n_ph; ++ip) {
            double ph = 2.0 * PI * (ip + 0.5) / n_ph;
            Vec4 k_u = {1.0, s_k * std::cos(ph), s_k * std::sin(ph), c_k};
            ifi_int_num += S_tilde_Int(pa, pb, pc, pd, k_u, fe.Q, fb.Q);
        }
    }
    ifi_int_num /= (double)(n_ct * n_ph);
    double ifi_int_an = 4.0 * fe.Q * fb.Q * std::log(cm_t / cp_t);
    double rel_ifi_ang = std::abs(ifi_int_num - ifi_int_an) / std::abs(ifi_int_an);

    // Check O(nh * 2^nh) Kronecker contraction vs brute-force O(4^nh) double sum for nh = 4
    double ka[4] = {1.3, 0.7, 2.1, 0.4}, kb[4] = {-0.2, 0.5, -0.3, 0.1}, kd[4] = {0.9, 1.7, 0.6, 1.5};
    double kv0[16], kv1[16];
    for (int m = 0; m < 16; ++m) kv0[m] = kv1[m] = 0.3 + 0.17 * m - 0.02 * m * m;
    kronecker_sym2(4, ka, kb, kd, kv1);
    double quad_kron = 0.0, quad_brute = 0.0;
    for (int m = 0; m < 16; ++m) quad_kron += kv0[m] * kv1[m];
    for (int m1 = 0; m1 < 16; ++m1) for (int m2_ = 0; m2_ < 16; ++m2_) {
        double prod = 1.0;
        for (int j = 0; j < 4; ++j) {
            int b1 = (m1 >> j) & 1, b2 = (m2_ >> j) & 1;
            prod *= (b1 && b2) ? kd[j] : ((!b1 && !b2) ? ka[j] : kb[j]);
        }
        quad_brute += kv0[m1] * kv0[m2_] * prod;
    }
    double rel_kron = std::abs(quad_kron - quad_brute) / std::abs(quad_brute);

    std::cerr << std::scientific << std::setprecision(3)
              << "[SELFTEST] Ward_ISR=" << wI << " Ward_FSR=" << wF
              << " Gauge_diff=" << std::abs(g1 - g2) / g1
              << " Born_vs_analytic=" << rel_born
              << " Soft_limit_FSR=" << rel_soft
              << " Li2_err=" << err_li2
              << " Soft_IFI_ang=" << rel_ifi_ang
              << " Kron_err=" << rel_kron << "\n";
    if (wI > 1e-11 || wF > 1e-11 || std::abs(g1 - g2) / g1 > 1e-12 || rel_born > 1e-9
        || rel_soft > 1e-4 || err_li2 > 1e-13 || rel_ifi_ang > 1e-3 || rel_kron > 1e-13) {
        std::cerr << "SELF-TEST FAILED! Aborting.\n";
        std::exit(1);
    }
}

// =============================================================================
// Single-scheme weighted sums. Cross-scheme errors need paired information.
// =============================================================================
struct Acc {
    double sw = 0, sw2 = 0, sfb = 0, sfb2 = 0, sp = 0, sp2 = 0, spfb = 0, spfb2 = 0;
    inline void add(double w, double sgn_fb, double p_hel = 0.0) {
        sw += w; sw2 += w * w;
        double wf = w * sgn_fb;
        sfb += wf; sfb2 += wf * wf;
        if (p_hel != 0.0) {
            double wp = w * p_hel;
            sp += wp; sp2 += wp * wp;
            double wpf = wp * sgn_fb;
            spfb += wpf; spfb2 += wpf * wpf;
        }
    }
};

// Thrust of a set of 3-momenta (partition enumeration through six particles)
double compute_thrust_axis(const std::vector<Vec4>& ps, Vec4& axis_out) {
    int n = (int)ps.size();
    double sum_p = 0.0;
    for (auto& p : ps) sum_p += p3norm(p);
    if (sum_p <= 0) { axis_out = {0,0,0,1}; return 1.0; }
    if (n <= 2) {
        axis_out = ps[0];
        double nn = p3norm(axis_out);
        if (nn > 0) { axis_out.x /= nn; axis_out.y /= nn; axis_out.z /= nn; }
        return 1.0;
    }
    if (n <= 6) {
        // Exact hemisphere maximization over 2^{n-1} partitions (exact thrust!)
        double best = 0.0;
        Vec4 best_v = {0,0,0,1};
        int masks = 1 << (n - 1);
        for (int m = 0; m < masks; ++m) {
            double sx = ps[0].x, sy = ps[0].y, sz = ps[0].z;
            for (int i = 1; i < n; ++i) {
                double sgn = ((m >> (i - 1)) & 1) ? 1.0 : -1.0;
                sx += sgn * ps[i].x; sy += sgn * ps[i].y; sz += sgn * ps[i].z;
            }
            double mag = std::sqrt(sx*sx + sy*sy + sz*sz);
            if (mag > best) { best = mag; best_v = {0, sx/mag, sy/mag, sz/mag}; }
        }
        axis_out = best_v;
        return best / sum_p;
    }
    // Fallback for n > 6: take first axis and iterate four times
    axis_out = ps[0];
    double nn = p3norm(axis_out);
    axis_out = {0, axis_out.x/nn, axis_out.y/nn, axis_out.z/nn};
    for (int it = 0; it < 4; ++it) {
        double sx = 0, sy = 0, sz = 0;
        for (auto& p : ps) {
            double sgn = (dot3(p, axis_out) >= 0) ? 1.0 : -1.0;
            sx += sgn * p.x; sy += sgn * p.y; sz += sgn * p.z;
        }
        double mag = std::sqrt(sx*sx + sy*sy + sz*sz);
        if (mag > 0) axis_out = {0, sx/mag, sy/mag, sz/mag};
    }
    double num = 0;
    for (auto& p : ps) num += std::abs(dot3(p, axis_out));
    return num / sum_p;
}

// =============================================================================
// Core Event Weight & Multi-scheme CEEX / EEX / FO1 Calculator
// =============================================================================
// N0, N1, N2 are allocated independently; each integrand is normalized by
// its own stratum size. The old modes use 20%, 50%, 30%, respectively.
constexpr int N_SCHEMES = 12;
const char* SCHEME_NAMES[N_SCHEMES] = {
    "Born", "FO1", "EEX1", "EEX2", "EEX3",
    "CEEX1", "CEEX2", "CEEX1_noGreco", "CEEX2_noIFI", "CEEX2_noResShift",
    "CEEX2_noFSR", "CEEX2_noISR"
};

// Selections evaluated simultaneously:
// 0: S0_incl (s'/s > 0.01, |cos|<1, photon-inclusive)
// 1: S1_had_loose (s'/s > 0.01, xi < 0.30, |cos|<0.95, R=0.25 recombined)
// 2: S2_lep_med (s'/s > 0.64, xi < 0.20, |cos|<0.90, bare)
// 3: S3_tight_bare (s'/s > 0.81, xi < 0.10, |cos|<0.90, bare)
// 4: S3_tight_dress05 (s'/s > 0.81, xi < 0.10, |cos|<0.90, d_cone=0.05)
// 5: S4_hf_tag (|cos_T|<0.85, T>0.85, E_vis/rts>0.50, s'_jet/s>0.64, R_jet=0.50)
// 6: S4b_hf_isoveto (S4 + no isolated gamma E>10 GeV, dtheta>0.20)
// 7..14: v_cut scan (bare, |cos|<0.90): v_cut = {0.01, 0.05, 0.10, 0.20, 0.36, 0.64, 0.90, 0.99}
// 15..20: dressing cone scan (s'/s>0.81, xi<0.15, |cos|<0.90): delta = {0, 0.01, 0.05, 0.20, 0.50, pi}
constexpr int N_SEL = 21;
const char* SEL_NAMES[N_SEL] = {
    "S0_incl", "S1_had_loose", "S2_lep_med", "S3_tight_bare", "S3_tight_dress05",
    "S4_hf_tag", "S4b_hf_isoveto",
    "V_0.01", "V_0.05", "V_0.10", "V_0.20", "V_0.36", "V_0.64", "V_0.90", "V_0.99",
    "D_0.00", "D_0.01", "D_0.05", "D_0.20", "D_0.50", "D_pi"
};
const double V_SCAN[8] = {0.01, 0.05, 0.10, 0.20, 0.36, 0.64, 0.90, 0.99};
const double D_SCAN[6] = {0.0, 0.01, 0.05, 0.20, 0.50, PI + 1e-6};

// Sample photon polar angle cosine from collinear dipole 1/(1 - b*c) + 1/(1 + b*c)
// Cancellation-free using om2 = 1 - beta^2 = 4 m^2 / s directly!
// Returns c, and writes g_cos (normalized on dc in [-1,1]), ombc = 1 - beta*c, opbc = 1 + beta*c.
template<class Generator>
inline double sample_dipole_cos_cf(double beta, double om2, Generator& rng, double& g_cos, double& ombc, double& opbc) {
    double opb = 1.0 + beta;
    double L = std::log((opb * opb) / om2);
    double u = rng.uniform();
    double sgn = (rng.uniform() < 0.5) ? 1.0 : -1.0;
    double omb_pole = opb * std::exp(-u * L);
    double opb_pole = 2.0 - omb_pole;
    if (sgn > 0.0) { ombc = omb_pole; opbc = opb_pole; }
    else           { opbc = omb_pole; ombc = opb_pole; }
    double c = sgn * (1.0 - omb_pole) / beta;
    c = std::clamp(c, -1.0, 1.0);
    g_cos = (1.0 / ombc + 1.0 / opbc) * (beta / (2.0 * L));
    return c;
}
inline double sample_dipole_cos(double beta, RNG& rng, double& g_cos) {
    double ombc, opbc;
    double om2 = std::max(1e-30, 1.0 - beta * beta);
    return sample_dipole_cos_cf(beta, om2, rng, g_cos, ombc, opbc);
}

// Reconstruct dressed fermions for a given cone delta_cone (add photons within delta_cone to closer f/fbar)
inline void dress_fermions(const Vec4& pc, const Vec4& pd, const std::vector<Vec4>& k_all,
                           double delta_cone, Vec4& pc_d, Vec4& pd_d, std::vector<Vec4>& k_iso) {
    pc_d = pc; pd_d = pd;
    k_iso.clear();
    for (const auto& k : k_all) {
        double ac = angle_between(k, pc);
        double ad = angle_between(k, pd);
        if (ac <= ad && ac <= delta_cone) pc_d = pc_d + k;
        else if (ad < ac && ad <= delta_cone) pd_d = pd_d + k;
        else k_iso.push_back(k);
    }
}

// Sample realistic tau^- rest-frame decay energy fraction x_h (used for direct lab-frame tau templates)
struct TauHist {
    static constexpr int NB_X = 20;
    static constexpr int NB_C = 4; // |cos|<0.9 split into 4 bins of cos_theta: [-0.9,-0.45,0,0.45,0.9]
    // [scheme][channel: 0=pi, 1=rho(omega), 2=e, 3=mu][c_bin][x_bin]
    double h[N_SCHEMES][4][NB_C][NB_X];
    double h2[N_SCHEMES][4][NB_C][NB_X];
    TauHist() { std::memset(h, 0, sizeof(h)); std::memset(h2, 0, sizeof(h2)); }
};

inline void fill_tau_decay_hist(TauHist& th, int sch, double w, const Vec4& ptau,
                                double P_tau, double rts, RNG& rng, const std::vector<Vec4>& k_all) {
    double ptn = std::max(1e-12, p3norm(ptau));
    double c_tau = ptau.z / ptn;
    if (std::abs(c_tau) >= 0.90) return;
    int cb = std::clamp((int)((c_tau + 0.90) / 0.45), 0, TauHist::NB_C - 1);
    double E_beam = 0.5 * rts;
    // Exact helicity-frame orthonormal basis aligned with tau flight direction u_hat = ptau / |ptau|!
    Vec4 u_hat = {0, ptau.x / ptn, ptau.y / ptn, ptau.z / ptn};
    Vec4 b1 = (std::abs(u_hat.z) < 0.9) ? Vec4{0, u_hat.y, -u_hat.x, 0} : Vec4{0, 0, u_hat.z, -u_hat.y};
    double b1n = p3norm(b1); b1 = {0, b1.x / b1n, b1.y / b1n, b1.z / b1n};
    Vec4 b2 = {0, u_hat.y*b1.z - u_hat.z*b1.y, u_hat.z*b1.x - u_hat.x*b1.z, u_hat.x*b1.y - u_hat.y*b1.x};
    auto align_tau = [&](const Vec4& v) -> Vec4 {
        return {v.e,
                v.x * b1.x + v.y * b2.x + v.z * u_hat.x,
                v.x * b1.y + v.y * b2.y + v.z * u_hat.y,
                v.x * b1.z + v.y * b2.z + v.z * u_hat.z};
    };
    double u1 = rng.uniform(), u2 = rng.uniform(), u3 = rng.uniform();

    // 1. tau^- -> pi^- nu_tau (exact rest-frame angular distribution 1 + P_tau cos th* along u_hat!)
    double c_pi = 2.0 * u1 - 1.0; // flat proposal, reweight by (1 + P_tau * c_pi)
    double w_pi = 1.0 + P_tau * c_pi;
    double p_pi_r = (M_TAU * M_TAU - M_PI_C * M_PI_C) / (2.0 * M_TAU);
    double e_pi_r = (M_TAU * M_TAU + M_PI_C * M_PI_C) / (2.0 * M_TAU);
    double s_pi = std::sqrt(std::max(0.0, 1.0 - c_pi * c_pi));
    double ph1 = 2.0 * PI * u2;
    Vec4 p_pi = boost_from_rest(align_tau({e_pi_r, p_pi_r * s_pi * std::cos(ph1), p_pi_r * s_pi * std::sin(ph1), p_pi_r * c_pi}), ptau);
    double x_pi = p_pi.e / E_beam;
    if (x_pi > 0.05 && x_pi < 1.0) {
        int xb = std::clamp((int)(x_pi * TauHist::NB_X), 0, TauHist::NB_X - 1);
        double ww = w * w_pi;
        th.h[sch][0][cb][xb] += ww;
        th.h2[sch][0][cb][xb] += ww * ww;
    }

    // 2. tau -> rho nu. Uniform dipion invariant mass squared with a
    // Breit-Wigner weight and an approximate reconstructed polarimeter.
    double m2_lo = (M_PI_C + M_PI_0) * (M_PI_C + M_PI_0);
    double m2_hi = std::min(1.1 * 1.1, (M_TAU - 0.01) * (M_TAU - 0.01));
    double s_r = m2_lo + (m2_hi - m2_lo) * u3; // approx + BW weight
    double m_r = std::sqrt(s_r);
    double bw_w = (M_RHO * M_RHO * G_RHO * G_RHO) / ((s_r - M_RHO * M_RHO) * (s_r - M_RHO * M_RHO) + s_r * G_RHO * G_RHO);
    double p_r_t = (M_TAU * M_TAU - s_r) / (2.0 * M_TAU);
    double e_r_t = (M_TAU * M_TAU + s_r) / (2.0 * M_TAU);
    double ct_r = 2.0 * rng.uniform() - 1.0;   // angle of rho in tau rest frame relative to tau flight
    double cpsi = 2.0 * rng.uniform() - 1.0;   // angle of pi^- in rho rest frame relative to rho flight
    double b_r = (M_TAU * M_TAU - s_r) / (M_TAU * M_TAU + s_r);
    double spsi2 = 1.0 - cpsi * cpsi;
    double st_r = std::sqrt(std::max(0.0, 1.0 - ct_r * ct_r));
    double st_h = std::sqrt(spsi2);
    double m2_rat = s_r / (M_TAU * M_TAU);
    double fL = (1.0 - m2_rat) * (1.0 + ct_r);
    double c_alpha_num = (m2_rat - 1.0) * cpsi * st_r; // simplified polarimetric vector proj h_z
    // Use H_mu = 2(q.N)q_mu - q^2 N_mu with q = p_pi- - p_pi0.
    double p_pi_rho = 0.5 * std::sqrt(std::max(0.0, s_r - 2.0*(M_PI_C*M_PI_C + M_PI_0*M_PI_0)
                                              + std::pow(M_PI_C*M_PI_C - M_PI_0*M_PI_0, 2) / s_r));
    double e_pic_r = std::sqrt(M_PI_C * M_PI_C + p_pi_rho * p_pi_rho);
    double e_pi0_r = std::sqrt(M_PI_0 * M_PI_0 + p_pi_rho * p_pi_rho);
    double ph2 = 2.0 * PI * rng.uniform();
    Vec4 p_rho_t = {e_r_t, p_r_t * st_r, 0.0, p_r_t * ct_r};
    Vec4 q_rho_rest = {e_pic_r - e_pi0_r,
                       2.0 * p_pi_rho * st_h * std::cos(ph2),
                       2.0 * p_pi_rho * st_h * std::sin(ph2),
                       2.0 * p_pi_rho * cpsi};
    // Boost q_rho_rest to tau rest frame (along rho flight direction)
    Vec4 q_tau = boost_from_rest(q_rho_rest, p_rho_t);
    Vec4 N_tau = {p_rho_t.e - M_TAU, p_rho_t.x, p_rho_t.y, p_rho_t.z}; // -p_nu = p_rho - p_tau => p_nu = (M_TAU - e_r, -p_r)
    Vec4 p_nu = {M_TAU - p_rho_t.e, -p_rho_t.x, -p_rho_t.y, -p_rho_t.z};
    double qN = dot(q_tau, p_nu);
    double qq = dot(q_tau, q_tau);
    Vec4 H_tau = q_tau * (2.0 * qN) - p_nu * qq;
    // H^0 acts as the unpolarized weight, H^z/H^0 as the spin analyzer.
    double omega_true = (H_tau.e > 0) ? std::clamp(H_tau.z / H_tau.e, -1.0, 1.0) : 0.0;
    // Note: in lab frame, observed omega_rho uses p_pi-, p_pi0 in lab frame (approximating tau direction by rho direction!).
    // Compute exact shifted lab energies:
    Vec4 p_rho_lab = boost_from_rest(align_tau(p_rho_t), ptau);
    double x_r_lab = p_rho_lab.e / E_beam;
    // Reconstruct omega assuming E_tau = E_beam even after radiation.
    // In lab frame, assuming E_tau = E_beam, infer cos(theta_r*) = (2*x_r_lab - 1 - m2_rat)/(1 - m2_rat)
    double ct_rec = std::clamp((2.0 * x_r_lab - 1.0 - m2_rat) / (1.0 - m2_rat), -1.0, 1.0);
    double p_rho_lab_n = p3norm(p_rho_lab);
    double e_pic_lab = boost_from_rest(align_tau(boost_from_rest({e_pic_r, 0.5*q_rho_rest.x, 0.5*q_rho_rest.y, 0.5*q_rho_rest.z}, p_rho_t)), ptau).e;
    double e_pi0_lab = p_rho_lab.e - e_pic_lab;
    double cpsi_rec = (p_rho_lab_n > 1e-6) ? std::clamp((e_pic_lab - e_pi0_lab) / (p_rho_lab_n * (2.0 * p_pi_rho / m_r)), -1.0, 1.0) : cpsi;
    // Reconstruct optimal omega_obs = (W_+ - W_-)/(W_+ + W_-) from (ct_rec, cpsi_rec, m2_rat)
    double sp_rec = std::sqrt(std::max(0.0, 1.0 - cpsi_rec * cpsi_rec));
    double st_rec = std::sqrt(std::max(0.0, 1.0 - ct_rec * ct_rec));
    double cbeta = (1.0 - m2_rat) / (1.0 + m2_rat);
    // Use the reconstructed rest-frame ratio H_rec^z/H_rec^0.
    Vec4 pr_rec = {0.5 * M_TAU * (1.0 + m2_rat), 0.5 * M_TAU * (1.0 - m2_rat) * st_rec, 0.0, 0.5 * M_TAU * (1.0 - m2_rat) * ct_rec};
    Vec4 pn_rec = {M_TAU - pr_rec.e, -pr_rec.x, -pr_rec.y, -pr_rec.z};
    Vec4 qr_rec = boost_from_rest({e_pic_r - e_pi0_r, 2*p_pi_rho*sp_rec*std::cos(ph2), 2*p_pi_rho*sp_rec*std::sin(ph2), 2*p_pi_rho*cpsi_rec}, pr_rec);
    Vec4 Hr = qr_rec * (2.0 * dot(qr_rec, pn_rec)) - pn_rec * dot(qr_rec, qr_rec);
    double omega_obs = (Hr.e > 0) ? std::clamp(Hr.z / Hr.e, -1.0, 1.0) : 0.0;
    double w_rho = bw_w * (H_tau.e / (M_TAU * M_TAU * M_TAU)) * (1.0 + P_tau * omega_true);
    if (x_r_lab > 0.05 && w_rho > 0.0) {
        int xb = std::clamp((int)(0.5 * (omega_obs + 1.0) * TauHist::NB_X), 0, TauHist::NB_X - 1);
        double ww = w * w_rho;
        th.h[sch][1][cb][xb] += ww;
        th.h2[sch][1][cb][xb] += ww * ww;
    }

    // 3 & 4. tau^- -> e^- / mu^- nu_l nu_tau (exact tree-level polarized spectrum in tau rest frame)
    for (int il = 0; il < 2; ++il) {
        double xl = rng.uniform();
        double cl = 2.0 * rng.uniform() - 1.0;
        double sl = std::sqrt(std::max(0.0, 1.0 - cl * cl));
        double ml = (il == 0) ? MASS_E : M_MU;
        double xl0 = 2.0 * M_TAU * ml / (M_TAU * M_TAU + ml * ml);
        if (xl <= xl0) continue;
        // Exact Born spectrum (Arbuzov hep-ph/0206036):
        //   f_0(x) = x^2*(3 - 2x), g_0(x) = x^2*(1 - 2x), sign +c*P_tau for tau^-
        double f0 = xl * xl * (3.0 - 2.0 * xl);
        double g0 = xl * xl * (1.0 - 2.0 * xl);
        double wl = std::max(0.0, f0 + cl * P_tau * g0);
        double el_r = 0.5 * M_TAU * xl;
        double pl_r = std::sqrt(std::max(0.0, el_r * el_r - ml * ml));
        double ph_l = 2.0 * PI * rng.uniform();
        Vec4 p_l = boost_from_rest(align_tau({el_r, pl_r * sl * std::cos(ph_l), pl_r * sl * std::sin(ph_l), pl_r * cl}), ptau);
        double x_l_lab = p_l.e / E_beam;
        if (x_l_lab > 0.05 && x_l_lab < 1.0) {
            int xb = std::clamp((int)(x_l_lab * TauHist::NB_X), 0, TauHist::NB_X - 1);
            double ww = w * wl;
            th.h[sch][2 + il][cb][xb] += ww;
            th.h2[sch][2 + il][cb][xb] += ww * ww;
        }
    }
}

// =============================================================================
// Full Simulation Driver for One (Flavor, sqrt(s), eps, N_events)
// =============================================================================
struct RunConfig {
    std::string flavor = "mu";
    double rts = MZ;
    double eps = 1e-4;      // soft IR cutoff k0 = eps * sqrt(s)/2
    long long n_events = 2000000;
    uint64_t seed = 42;
    double m_b = 4.78, m_c = 1.50, m_q = 0.20;
    bool fill_tau = false;
    long long count0 = 0, count1 = 0; // optional new allocation
};

// Optional paired event moments for replaying the original iid runs.
// Weights already contain 1/N_h. Index signs as backward, forward.
struct OnOffMoments {
    double on=0, off=0, on2=0, off2=0, cross=0;
    void add(double x, double y) {
        on+=x; off+=y; on2+=x*x; off2+=y*y; cross+=x*y;
    }
};

struct RunResult {
    OnOffMoments pairs[3][2][2]; // stratum, selection (S4,V_0.99), sign
    Acc acc[N_SCHEMES][N_SEL];
    double mean_nI = 0, mean_nF = 0;
    TauHist tau_hist;
    // Cumulative sums at the ends of strata 0 and 1 (focused mode only).
    Acc partial[2][3][N_SEL];
};

// Focus=true skips unused channels and observables, with the same accepted
// events and weights for schemes 6,8,10. The default retains all old outputs.
template<bool Focus=false, class Generator=RNG, bool Moments=false>
RunResult simulate_channel(const RunConfig& cfg) {
    RunResult rr;
    Flavor fe = make_flavor("e", cfg.m_b, cfg.m_c, cfg.m_q);
    Flavor ff = make_flavor(cfg.flavor, cfg.m_b, cfg.m_c, cfg.m_q);
    double s = cfg.rts * cfg.rts;
    double E = 0.5 * cfg.rts;
    double pe_mag = std::sqrt(std::max(0.0, E * E - fe.m * fe.m));
    Vec4 pa = {E, 0, 0, pe_mag};
    Vec4 pb = {E, 0, 0, -pe_mag};

    double Le = std::log(s / (fe.m * fe.m));
    double Lf = std::log(s / (ff.m * ff.m));
    double gI = fe.Q * fe.Q * (ALPHA_0 / PI) * (Le - 1.0);
    double gF = ff.Q * ff.Q * (ALPHA_0 / PI) * (Lf - 1.0);
    double be = std::sqrt(std::max(1e-12, 1.0 - 4.0 * fe.m * fe.m / s));
    double om2_e = 4.0 * fe.m * fe.m / s;
    double bf0 = std::sqrt(std::max(1e-12, 1.0 - 4.0 * ff.m * ff.m / s));
    double om2_f0 = 4.0 * ff.m * ff.m / s;
    double a_pi = ALPHA_0 / PI;
    double eps = cfg.eps;
    double k0 = eps * E;

    // Collinear log means used to propose photon multiplicities.
    double mean_nI = 2.0 * gI * std::log(1.0 / eps);
    double mean_nF = 2.0 * gF * std::log(1.0 / eps);
    double exp_YI = std::exp(yfs_factor_I(s, eps, fe.Q));

    // Default fractions of proposed points in the zero-, one- and
    // multiple-photon strata. User-supplied counts can override these.
    double p_strat[3] = {0.20, 0.50, 0.30};
    long long N0 = (long long)(cfg.n_events * p_strat[0]);
    long long N1 = (long long)(cfg.n_events * p_strat[1]);
    if (cfg.count0 > 0 && cfg.count1 > 0) {
        N0 = cfg.count0;
        N1 = cfg.count1;
    }
    long long N2 = cfg.n_events - N0 - N1;

    Generator rng(cfg.seed);

    double w_on = 0.;
    int stratum = 0;
    auto record_event = [&](int sch, double w, const Vec4& pc, const Vec4& pd,
                            const std::vector<Vec4>& k_all, double P_hel) {
        if constexpr (Focus) {
            if (sch != 6 && sch != 8 && sch != 10) return;
            if (!std::isfinite(w)) throw std::runtime_error("non-finite event weight");
            P_hel = 0;
        }
        // Scheme 6 precedes 8 for every generated event; both use the
        // same kinematics. Remember even zero weights when forming pairs.
        if constexpr (Moments) {
            if (sch == 6) w_on = w;
            if (sch == 8 && w == 0. && w_on != 0.)
                throw std::runtime_error("unpaired on weight");
        }
        if (w == 0.0 || !std::isfinite(w)) return;
        double s_tot = dot(pc + pd, pc + pd);
        double z_bare = s_tot / s;
        double xi_bare = PI - angle_between(pc, pd);
        double pcn = p3norm(pc), pdn = p3norm(pd);
        double c_bare = (pcn > 0) ? (pc.z / pcn) : 0.0;
        double sgn_fb = (c_bare >= 0.0) ? 1.0 : -1.0;

        // S0_incl uses the bare invariant mass with no angular cut.
        if (z_bare > 0.01) rr.acc[sch][0].add(w, sgn_fb, P_hel);

        // Dressed helpers (only compute unique cones!)
        Vec4 pc_25, pd_25, pc_05, pd_05, pc_50, pd_50;
        std::vector<Vec4> ki_25, ki_05, ki_50;
        dress_fermions(pc, pd, k_all, 0.25, pc_25, pd_25, ki_25);
        dress_fermions(pc, pd, k_all, 0.05, pc_05, pd_05, ki_05);
        dress_fermions(pc, pd, k_all, 0.50, pc_50, pd_50, ki_50);

        // S1_had_loose: s'_25/s > 0.01, xi_25 < 0.30, |cos_25|<0.95 (R=0.25 recombined)
        {
            double z = dot(pc_25 + pd_25, pc_25 + pd_25) / s;
            double xi = PI - angle_between(pc_25, pd_25);
            double c = pc_25.z / std::max(1e-12, p3norm(pc_25));
            if (z > 0.01 && xi < 0.30 && std::abs(c) < 0.95)
                rr.acc[sch][1].add(w, (c >= 0 ? 1.0 : -1.0), P_hel);
        }
        // S2_lep_med: s'/s > 0.64, xi < 0.20, |cos|<0.90 (bare)
        if (z_bare > 0.64 && xi_bare < 0.20 && std::abs(c_bare) < 0.90)
            rr.acc[sch][2].add(w, sgn_fb, P_hel);
        // S3_tight_bare: s'/s > 0.81, xi < 0.10, |cos|<0.90 (bare)
        if (z_bare > 0.81 && xi_bare < 0.10 && std::abs(c_bare) < 0.90)
            rr.acc[sch][3].add(w, sgn_fb, P_hel);
        // S3_tight_dress05
        {
            double z = dot(pc_05 + pd_05, pc_05 + pd_05) / s;
            double xi = PI - angle_between(pc_05, pd_05);
            double c = pc_05.z / std::max(1e-12, p3norm(pc_05));
            if (z > 0.81 && xi < 0.10 && std::abs(c) < 0.90)
                rr.acc[sch][4].add(w, (c >= 0 ? 1.0 : -1.0), P_hel);
        }
        // S4_hf_tag & S4b_hf_isoveto
        {
            double z50 = dot(pc_50 + pd_50, pc_50 + pd_50) / s;
            if (z50 > 0.64) {
                std::vector<Vec4> allp;
                allp.reserve(2 + k_all.size());
                allp.push_back(pc); allp.push_back(pd);
                double evis = pc.e + pd.e;
                bool has_iso = false;
                for (const auto& k : k_all) {
                    double ac = angle_between(k, pc), ad = angle_between(k, pd);
                    if (std::min(ac, ad) < 0.50 || k.e > 1.0) { allp.push_back(k); evis += k.e; }
                    if (k.e > 10.0 && std::min(ac, ad) > 0.20) has_iso = true;
                }
                Vec4 ax;
                double T = compute_thrust_axis(allp, ax);
                // Orient thrust axis along pc direction
                if (dot3(ax, pc) < 0) ax = {0, -ax.x, -ax.y, -ax.z};
                if (std::abs(ax.z) < 0.85 && T > 0.85 && evis / cfg.rts > 0.50) {
                    double sgn_t = (ax.z >= 0.0) ? 1.0 : -1.0;
                    rr.acc[sch][5].add(w, sgn_t, P_hel);
                    if constexpr (Moments) if (sch==8)
                        rr.pairs[stratum][0][sgn_t>0].add(w_on, w);
                    if (!has_iso) rr.acc[sch][6].add(w, sgn_t, P_hel);
                }
            }
        }
        // v_cut scan (indices 7..14): bare, |cos|<0.90
        if (std::abs(c_bare) < 0.90) {
            if constexpr (Moments) if (sch==8 && z_bare > 1.0 - V_SCAN[7])
                rr.pairs[stratum][1][sgn_fb>0].add(w_on, w);
            for (int iv = 0; iv < 8; ++iv) {
                if (z_bare > 1.0 - V_SCAN[iv]) rr.acc[sch][7 + iv].add(w, sgn_fb, P_hel);
            }
        }
        if constexpr (Focus) return;
        // dressing cone scan (indices 15..20): s'/s > 0.81, xi < 0.15, |cos| < 0.90
        for (int id = 0; id < 6; ++id) {
            Vec4 pcd, pdd;
            std::vector<Vec4> ki;
            if (id == 0) { pcd = pc; pdd = pd; }
            else if (id == 2) { pcd = pc_05; pdd = pd_05; }
            else if (id == 4) { pcd = pc_50; pdd = pd_50; }
            else if (id == 5) {
                pcd = pc; pdd = pd;
                for (const auto& k : k_all) {
                    if (angle_between(k, pc) <= angle_between(k, pd)) pcd = pcd + k;
                    else pdd = pdd + k;
                }
            } else {
                dress_fermions(pc, pd, k_all, D_SCAN[id], pcd, pdd, ki);
            }
            double z = dot(pcd + pdd, pcd + pdd) / s;
            double xi = PI - angle_between(pcd, pdd);
            double c = pcd.z / std::max(1e-12, p3norm(pcd));
            if (z > 0.81 && xi < 0.15 && std::abs(c) < 0.90)
                rr.acc[sch][15 + id].add(w, (c >= 0 ? 1.0 : -1.0), P_hel);
        }

        if constexpr (!Focus) if (cfg.fill_tau && cfg.flavor == "tau") {
            fill_tau_decay_hist(rr.tau_hist, sch, w, pc, P_hel, cfg.rts, rng, k_all);
        }
    };

    // Helper: 2->2 phase space flux * dsigma/dcos factor (in nb) for given c and s'
    auto born_dsigma_dcost = [&](double s_p, double ct, const Flavor& ff_, double& P_hel_out) -> double {
        if (s_p <= 4.0 * ff_.m * ff_.m) { P_hel_out = 0.0; return 0.0; }
        double bf = std::sqrt(1.0 - 4.0 * ff_.m * ff_.m / s_p);
        double Ep = 0.5 * std::sqrt(s_p);
        double pp = Ep * bf;
        double st = std::sqrt(std::max(0.0, 1.0 - ct * ct));
        Vec4 pa_p = {Ep, 0, 0, std::sqrt(std::max(0.0, Ep*Ep - fe.m*fe.m))};
        Vec4 pb_p = {Ep, 0, 0, -pa_p.z};
        Vec4 pc_p = {Ep, pp * st, 0, pp * ct};
        Vec4 pd_p = {Ep, -pc_p.x, -pc_p.y, -pc_p.z};
        BornPol bp = exact_born_sq(pa_p, pb_p, pc_p, pd_p, fe, ff_, s_p);
        P_hel_out = (bp.tot > 0.0) ? (bp.hp - bp.hm) / bp.tot : 0.0;
        // dsigma/dcos = (bf / (32 pi s_p)) * |M|^2_avg * Nc * qcd * CONV_NB
        return (bf / (32.0 * PI * s_p)) * bp.tot * ff_.Nc * qcd_fac(ff_.is_quark, ff_.name, s_p) * CONV_NB;
    };

    // -------------------------------------------------------------------------
    // STRATUM 0: no resolved photons. Born plus virtual/soft model.
    // -------------------------------------------------------------------------
    std::vector<Vec4> empty_k;
    if constexpr (Generator::is_net) rng.start(1);
    for (long long i = 0; i < N0; ++i) {
        if constexpr (Generator::is_net) rng.point(i);
        double ct = 2.0 * rng.uniform() - 1.0;
        double st = std::sqrt(std::max(0.0, 1.0 - ct * ct));
        double pf = E * bf0;
        Vec4 pc = {E, pf * st, 0.0, pf * ct};
        Vec4 pd = {E, -pc.x, -pc.y, -pc.z};
        double cm0, cp0;
        eff_cm_cp(pa, pb, pc, pd, cm0, cp0);
        double vol = 2.0 / (double)N0;

        BornPol bp{};
        if constexpr (!Focus) bp = exact_born_sq(pa, pb, pc, pd, fe, ff, s);
        double P0 = (bp.tot > 0) ? (bp.hp - bp.hm) / bp.tot : 0.0;
        double ds0 = vol * (bf0 / (32.0 * PI * s)) * bp.tot * ff.Nc * ff.qcd * CONV_NB;

        // Record Born (scheme 0)
        record_event(0, ds0, pc, pd, empty_k, P0);

        // Model form factors at s (k0 = eps * E).
        double YI = yfs_factor_I(s, eps, fe.Q);
        double YF = yfs_factor_F(s, eps, ff.m, ff.Q);
        double Y_int = yfs_factor_int(cm0, cp0, eps, fe.Q, ff.Q);

        // FO1 (scheme 1): first-order virtual terms and unresolved photons.
        if constexpr (!Focus) {
            double d_soft_I = 2.0 * gI * std::log(eps) + a_pi * fe.Q * fe.Q * (1.5 * Le + 2.0 * ZETA2 - 2.0);
            double d_soft_F = 2.0 * gF * std::log(eps) + a_pi * ff.Q * ff.Q * (1.5 * Lf + 2.0 * ZETA2 - 2.0);
            BornPol bp_box = eval_born_ceex0(pa, pb, pc, pd, fe, ff, s, cm0, cp0,
                                             false, true, false, false, false, false, false);
            double box_rel = (bp.tot > 0.0) ? ((bp_box.tot - bp.tot) / bp.tot) : 0.0;
            double d_fo1 = 1.0 + d_soft_I + d_soft_F + Y_int + box_rel;
            double P1 = (bp_box.tot > 0.0 && d_fo1 > 0.0) ? ((bp_box.hp - bp_box.hm) / bp_box.tot) : P0;
            record_event(1, ds0 * d_fo1, pc, pd, empty_k, std::clamp(P1, -1.0, 1.0));
        }

        // EEX1 (2), EEX2 (3), EEX3 (4): no IFI.
        double exp_IF = std::exp(YI + YF);
        double b0_1 = (1.0 + gI) * (1.0 + gF);
        // Clean consistent ZFITTER-matched b0_2 and b0_3 virtual constant:
        double d2_I_res = a_pi * a_pi * Le * (-15.0/16.0 + 0.5 * ZETA2 + 1.5 * ZETA3);
        double d2_F_res = std::pow(ff.Q, 4) * a_pi * a_pi * Lf * (-15.0/16.0 + 0.5 * ZETA2 + 1.5 * ZETA3);
        double b0_2 = (1.0 + gI + 0.5 * gI * gI + d2_I_res) * (1.0 + gF + 0.5 * gF * gF + d2_F_res);
        double b0_3 = (1.0 + gI + 0.5 * gI * gI + gI*gI*gI/6.0 + d2_I_res)
                    * (1.0 + gF + 0.5 * gF * gF + gF*gF*gF/6.0 + d2_F_res);
        record_event(2, ds0 * exp_IF * b0_1, pc, pd, empty_k, P0);
        record_event(3, ds0 * exp_IF * b0_2, pc, pd, empty_k, P0);
        record_event(4, ds0 * exp_IF * b0_3, pc, pd, empty_k, P0);

        // CEEX1 (5), CEEX2 (6), CEEX1_noGreco (7), CEEX2_noIFI (8), CEEX2_noResShift (9), noFSR (10), noISR (11)
        // Greco factor exp(Delta B_4^Z) is applied to the Z propagator inside eval_born_ceex0 (Delta B_4^gamma = 0).
        auto eval_ceex0 = [&](int sch, bool v2, bool use_ifi, bool use_greco, bool use_isr, bool use_fsr, bool sub_greco_in_box = true) {
            BornPol bh = eval_born_ceex0(pa, pb, pc, pd, fe, ff, s, cm0, cp0,
                                         true, use_ifi, use_ifi && use_greco, sub_greco_in_box, v2, use_isr, use_fsr);
            double Y = (use_isr ? YI : 0.0) + (use_fsr ? YF : 0.0) + (use_ifi ? Y_int : 0.0);
            double w = vol * (bf0 / (32.0 * PI * s)) * bh.tot * ff.Nc * ff.qcd * CONV_NB * std::exp(Y);
            double P = (bh.tot > 0.0) ? ((bh.hp - bh.hm) / bh.tot) : P0;
            record_event(sch, w, pc, pd, empty_k, P);
        };
        if constexpr (!Focus) eval_ceex0(5,  false, true,  true,  true,  true);
        eval_ceex0(6,  true,  true,  true,  true,  true);
        if constexpr (!Focus) eval_ceex0(7,  false, true,  false, true,  true);
        eval_ceex0(8,  true,  false, false, true,  true);
        if constexpr (!Focus) eval_ceex0(9,  true,  true,  true,  true,  true);
        eval_ceex0(10, true,  false, false, true,  false);
        if constexpr (!Focus) eval_ceex0(11, true,  false, false, false, true);
    }

    // -------------------------------------------------------------------------
    // STRATUM 1: one resolved photon. Equal ISR/FSR proposal mixture.
    // Exact 3-body phase space: dPhi_3 = dPhi_2(Q - k -> pc, pd) * d^3k / ((2pi)^3 2 k^0)
    // -------------------------------------------------------------------------
    if constexpr (Focus) for (int j=0; j<3; ++j)
        for (int l=0; l<N_SEL; ++l) rr.partial[0][j][l] = rr.acc[6+2*j][l];
    std::vector<Vec4> k1_vec(1);
    stratum=1;
    if constexpr (Generator::is_net) rng.start(7);
    for (long long i = 0; i < N1; ++i) {
        if constexpr (Generator::is_net) rng.point(i);
        bool pick_isr = (rng.uniform() < 0.5);
        // Sample photon energy fraction v = k^0 / E in [eps, 1 - 4 m_f^2/s]
        double v_max = 1.0 - 4.0 * ff.m * ff.m / s;
        // Mix 1/v soft mapping (70%) with Z-return mapping (30% when rts > MZ+1)
        double u_v = rng.uniform();
        double lv_lo = std::log(eps), lv_hi = std::log(v_max);
        double v = std::exp(lv_lo + u_v * (lv_hi - lv_lo));
        double g_v = 1.0 / (v * (lv_hi - lv_lo));
        double kv = v * E;
        double phi_k = 2.0 * PI * rng.uniform();

        Vec4 k, pc, pd;
        double s_p = s * (1.0 - v);
        double g_ang_tot = 0.0;
        double jac_3body = 0.0;
        double ct_star = 2.0 * rng.uniform() - 1.0;
        double phi_star = 2.0 * PI * rng.uniform();

        // Build exact 3-body kinematics with k first (ISR channel) or in f-fbar angle frame (FSR channel):
        // Using exact 2-step factorization: P_rem = pa + pb - k has invariant mass^2 = s*(1-v)!
        // Notice: that works IDENTICALLY for ANY photon direction (ISR OR FSR)!
        double gc_i = 0.0, gc_f = 0.0;
        double ck = 0.0;
        if (pick_isr) {
            double ombc_i, opbc_i;
            ck = sample_dipole_cos_cf(be, om2_e, rng, gc_i, ombc_i, opbc_i);
            double sk = std::sqrt(std::max(0.0, (ombc_i * opbc_i - om2_e) / (be * be)));
            k = {kv, kv * sk * std::cos(phi_k), kv * sk * std::sin(phi_k), kv * ck};
            Vec4 Qrem = (pa + pb) - k;
            double mrem = std::sqrt(std::max(1e-20, m2(Qrem)));
            double bf = std::sqrt(std::max(0.0, 1.0 - 4.0 * ff.m * ff.m / (mrem * mrem)));
            double er = 0.5 * mrem, pr = er * bf;
            double st_s = std::sqrt(std::max(0.0, 1.0 - ct_star * ct_star));
            Vec4 pc_r = {er, pr * st_s * std::cos(phi_star), pr * st_s * std::sin(phi_star), pr * ct_star};
            Vec4 pd_r = {er, -pc_r.x, -pc_r.y, -pc_r.z};
            pc = boost_from_rest(pc_r, Qrem);
            pd = boost_from_rest(pd_r, Qrem);
            // Exact density of this photon under the FSR proposal (angle relative to Qrem rest-frame dir_f = pc_r / |pc_r|).
            double ck_loc = std::clamp(dot3(k, pc_r) / std::max(1e-30, kv * pr), -1.0, 1.0);
            double Lf_d = std::log((1.0 + bf0) * (1.0 + bf0) / om2_f0);
            double ombc_f = std::max(0.5 * om2_f0, 1.0 - bf0 * ck_loc);
            double opbc_f = std::max(0.5 * om2_f0, 1.0 + bf0 * ck_loc);
            gc_f = (1.0 / ombc_f + 1.0 / opbc_f) * (bf0 / (2.0 * Lf_d));
        } else {
            // Sample fermion direction first in CM-like Qrem frame, place k collinear to pc or pd!
            double st_s = std::sqrt(std::max(0.0, 1.0 - ct_star * ct_star));
            Vec4 dir_f = {0, st_s * std::cos(phi_star), st_s * std::sin(phi_star), ct_star};
            double ombc_f, opbc_f;
            double ck_loc = sample_dipole_cos_cf(bf0, om2_f0, rng, gc_f, ombc_f, opbc_f);
            double sk_loc = std::sqrt(std::max(0.0, (ombc_f * opbc_f - om2_f0) / (bf0 * bf0)));
            // Rotate k_loc so z-axis aligns with dir_f
            Vec4 u_vec = dir_f;
            Vec4 e1 = (std::abs(u_vec.z) < 0.9) ? Vec4{0, u_vec.y, -u_vec.x, 0} : Vec4{0, 0, u_vec.z, -u_vec.y};
            double en = p3norm(e1); e1 = {0, e1.x/en, e1.y/en, e1.z/en};
            Vec4 e2 = {0, u_vec.y*e1.z - u_vec.z*e1.y, u_vec.z*e1.x - u_vec.x*e1.z, u_vec.x*e1.y - u_vec.y*e1.x};
            double cp = std::cos(phi_k), sp = std::sin(phi_k);
            k = {kv,
                 kv * (sk_loc * (cp * e1.x + sp * e2.x) + ck_loc * u_vec.x),
                 kv * (sk_loc * (cp * e1.y + sp * e2.y) + ck_loc * u_vec.y),
                 kv * (sk_loc * (cp * e1.z + sp * e2.z) + ck_loc * u_vec.z)};
            Vec4 Qrem = (pa + pb) - k;
            double mrem = std::sqrt(std::max(1e-20, m2(Qrem)));
            double bf = std::sqrt(std::max(0.0, 1.0 - 4.0 * ff.m * ff.m / (mrem * mrem)));
            double er = 0.5 * mrem, pr = er * bf;
            Vec4 pc_r = {er, pr * dir_f.x, pr * dir_f.y, pr * dir_f.z};
            Vec4 pd_r = {er, -pc_r.x, -pc_r.y, -pc_r.z};
            pc = boost_from_rest(pc_r, Qrem);
            pd = boost_from_rest(pd_r, Qrem);
            double ck_lab = k.z / kv;
            double Le_d = std::log((1.0 + be) * (1.0 + be) / om2_e);
            double ombc_l = std::max(0.5 * om2_e, 1.0 - be * ck_lab);
            double opbc_l = std::max(0.5 * om2_e, 1.0 + be * ck_lab);
            gc_i = (1.0 / ombc_l + 1.0 / opbc_l) * (be / (2.0 * Le_d));
        }

        // Exact balance-heuristic mixture density on the photon solid angle: (0.5*gc_i + 0.5*gc_f) / (2*pi).
        double g_ang_mix = 0.5 * gc_i + 0.5 * gc_f;
        // Exact 3-body phase space / (2 s):
        //   dPhi_3 = [ bf / (8 pi) * dOmega*/(4pi) ] * [ kv^2 dkv dOmega_k / ((2pi)^3 2 kv) ]
        //   Since kv = v * E, dkv = E * dv, kv * dkv = E^2 * v * dv = (s/4) * v * dv.
        //   So dPhi_3 / (p_sample) = [ bf/(8pi) ] * [ (s/4)*v / (16 pi^3 * g_v) ] * [ 2*pi / g_ang_mix ] * [ 4*pi ]
        double bf_sp = std::sqrt(std::max(0.0, 1.0 - 4.0 * ff.m * ff.m / s_p));
        double ps_weight = (1.0 / (double)N1) * (1.0 / (2.0 * s))
                           * (bf_sp / (8.0 * PI)) * ((s / 4.0) * v / (16.0 * PI * PI * PI * g_v))
                           * (2.0 * PI / std::max(1e-30, g_ang_mix)) * CONV_NB * ff.Nc * qcd_fac(ff.is_quark, ff.name, s_p);
        // Multiply by e^2 = 4 pi alpha_0 for real photon emission!
        double em_fac = 4.0 * PI * ALPHA_0;
        k1_vec[0] = k;

        double cm1, cp1;
        eff_cm_cp(pa, pb, pc, pd, cm1, cp1);
        cd z_gr_sp = std::exp(yfs_delta_B4_res(cm1, cp1, s_p, fe.Q, ff.Q));
        cd z_gr_s  = std::exp(yfs_delta_B4_res(cm1, cp1, s,   fe.Q, ff.Q));

        // Exact 1-photon Dirac spinor amplitudes with amplitude-level Greco factor on Z propagators:
        // exp(Delta B_4^Z(s')) on ISR Z exchange and exp(Delta B_4^Z(s)) on FSR Z exchange (Delta B_4^gamma = 0).
        Spinor4 ua[2] = {make_u(pa, -1), make_u(pa, +1)};
        Spinor4 vb[2] = {make_v(pb, -1), make_v(pb, +1)};
        Spinor4 uc[2] = {make_u(pc, -1), make_u(pc, +1)};
        Spinor4 vd[2] = {make_v(pd, -1), make_v(pd, +1)};
        std::array<cd, 4> ep[2] = {photon_pol(k, -1), photon_pol(k, +1)};

        double mI_sq = 0, mF_sq = 0, mTot_sq = 0, mTot_g_sq = 0, mNoShift_sq = 0;
        double mI_hm = 0, mI_hp = 0, mF_hm = 0, mF_hp = 0;
        double mTot_hm = 0, mTot_hp = 0, mTot_g_hm = 0, mTot_g_hp = 0, mNS_hm = 0, mNS_hp = 0;
        double d2_I_res = a_pi * a_pi * Le * (-15.0/16.0 + 0.5 * ZETA2 + 1.5 * ZETA3);
        double d2_F_res = std::pow(ff.Q, 4) * a_pi * a_pi * Lf * (-15.0/16.0 + 0.5 * ZETA2 + 1.5 * ZETA3);
        cd dVe1 = cd(0.5 * fe.Q * fe.Q * a_pi * (Le - 1.0), 0.5 * fe.Q * fe.Q * a_pi * PI);
        cd dVf1 = cd(0.5 * ff.Q * ff.Q * a_pi * (Lf - 1.0), 0.5 * ff.Q * ff.Q * a_pi * PI);
        cd v_ceex1 = (cd(1.0, 0.0) + dVe1) * (cd(1.0, 0.0) + dVf1);
        cd v_ceex2 = (cd(1.0, 0.0) + dVe1 + 0.5 * dVe1 * dVe1 + cd(d2_I_res, 0.0))
                   * (cd(1.0, 0.0) + dVf1 + 0.5 * dVf1 * dVf1 + cd(d2_F_res, 0.0));

        for (int pol = 0; pol < 2; ++pol) {
            for (int ie = 0; ie < 2; ++ie) {
                std::array<cd, 4> JIL_1, JIR_1;
                isr_1gamma_currents(ua[ie], vb[1 - ie], pa, pb, k, ep[pol], fe.Q, fe.m, JIL_1, JIR_1);
                auto JIL_0 = current_chiral(vb[1 - ie], ua[ie], -1);
                auto JIR_0 = current_chiral(vb[1 - ie], ua[ie], +1);
                for (int ic = 0; ic < 2; ++ic) {
                    for (int id = 0; id < 2; ++id) {
                        std::array<cd, 4> JFL_1, JFR_1;
                        fsr_1gamma_currents(uc[ic], vd[id], pc, pd, k, ep[pol], ff.Q, ff.m, JFL_1, JFR_1);
                        auto JFL_0 = current_chiral(uc[ic], vd[id], -1);
                        auto JFR_0 = current_chiral(uc[ic], vd[id], +1);
                        cd aI_gam, aI_zed, aF_gam, aF_zed;
                        contract_currents_split(JIL_1, JIR_1, JFL_0, JFR_0, s_p, fe, ff, aI_gam, aI_zed);
                        contract_currents_split(JIL_0, JIR_0, JFL_1, JFR_1, s,   fe, ff, aF_gam, aF_zed);
                        cd aI = aI_gam + aI_zed;
                        cd aF = aF_gam + aF_zed;
                        cd aI_g = aI_gam + aI_zed * z_gr_sp;
                        cd aF_g = aF_gam + aF_zed * z_gr_s;
                        double nI = std::norm(aI), nF = std::norm(aF), nTg = std::norm(aI_g + aF_g);
                        mI_sq += nI; mF_sq += nF; mTot_g_sq += nTg;
                        if constexpr (!Focus) {
                            cd aIns_gam, aIns_zed;
                            contract_currents_split(JIL_1, JIR_1, JFL_0, JFR_0, s, fe, ff, aIns_gam, aIns_zed);
                            double nT = std::norm(aI + aF);
                            double nNS = std::norm((aIns_gam + aIns_zed * z_gr_s) + aF_g);
                            mTot_sq += nT; mNoShift_sq += nNS;
                            if (ic == 0) { mI_hm += nI; mF_hm += nF; mTot_hm += nT; mTot_g_hm += nTg; mNS_hm += nNS; }
                            else         { mI_hp += nI; mF_hp += nF; mTot_hp += nT; mTot_g_hp += nTg; mNS_hp += nNS; }
                        }
                    }
                }
            }
        }
        // Average over 4 initial spins:
        mI_sq *= 0.25; mF_sq *= 0.25; mTot_sq *= 0.25; mTot_g_sq *= 0.25; mNoShift_sq *= 0.25;
        double PI_h = (mI_sq > 0) ? 0.25 * (mI_hp - mI_hm) / mI_sq : 0.0;
        double PF_h = (mF_sq > 0) ? 0.25 * (mF_hp - mF_hm) / mF_sq : 0.0;
        double PT_h = (mTot_sq > 0) ? 0.25 * (mTot_hp - mTot_hm) / mTot_sq : 0.0;
        double PTg_h = (mTot_g_sq > 0) ? 0.25 * (mTot_g_hp - mTot_g_hm) / mTot_g_sq : 0.0;
        double PNS_h = (mNoShift_sq > 0) ? 0.25 * (mNS_hp - mNS_hm) / mNoShift_sq : 0.0;

        double base_w = ps_weight * em_fac;

        // 1. FO1: exact un-exponentiated 1-photon real matrix element!
        record_event(1, base_w * mTot_sq, pc, pd, k1_vec, PT_h);

        double YI_1 = yfs_factor_I(s, eps, fe.Q);
        double YF_1 = yfs_factor_F(s, eps, ff.m, ff.Q);
        double Y_int_1 = yfs_factor_int(cm1, cp1, eps, fe.Q, ff.Q);

        // 2-4. EEX1, EEX2, EEX3 (incoherent ISR + FSR, YFS-exponentiated!):
        double exp_IF1 = std::exp(YI_1 + YF_1);
        double d_EEX1 = (1.0 + gI) * (1.0 + gF);
        double d_EEX2 = (1.0 + gI + 0.5 * gI * gI + d2_I_res) * (1.0 + gF + 0.5 * gF * gF + d2_F_res);
        double d_EEX3 = (1.0 + gI + 0.5 * gI * gI + gI*gI*gI/6.0 + d2_I_res)
                      * (1.0 + gF + 0.5 * gF * gF + gF*gF*gF/6.0 + d2_F_res);
        double mIncoh = mI_sq + mF_sq;
        double PIncoh = (mIncoh > 0) ? (PI_h * mI_sq + PF_h * mF_sq) / mIncoh : 0.0;
        record_event(2, base_w * exp_IF1 * d_EEX1 * mIncoh, pc, pd, k1_vec, PIncoh);
        record_event(3, base_w * exp_IF1 * d_EEX2 * mIncoh, pc, pd, k1_vec, PIncoh);
        record_event(4, base_w * exp_IF1 * d_EEX3 * mIncoh, pc, pd, k1_vec, PIncoh);

        // 5-11. CEEX1, CEEX2, and ablations!
        double r_box_1 = 0.0;
        if (cm1 > 1e-4 && cp1 > 1e-4) {
            double t_eff = -s * cm1, u_eff = -s * cp1;
            cd M2_Z(MZ * MZ, -s * GZ / MZ);
            cd fz_same = f_BDP_residual(M2_Z, s, t_eff, u_eff, false);
            cd fz_opp  = f_BDP_residual(M2_Z, s, u_eff, t_eff, false);
            double w_same = (fe.gL*fe.gL*ff.gL*ff.gL + fe.gR*fe.gR*ff.gR*ff.gR) * (u_eff * u_eff);
            double w_opp  = (fe.gL*fe.gL*ff.gR*ff.gR + fe.gR*fe.gR*ff.gL*ff.gL) * (t_eff * t_eff);
            if (w_same + w_opp > 0.0) {
                double re_avg = (w_same * fz_same.real() - w_opp * fz_opp.real()) / (w_same + w_opp);
                r_box_1 = std::clamp(2.0 * fe.Q * ff.Q * a_pi * re_avg, -0.5, 0.5);
            }
        }
        double nv1 = std::norm(v_ceex1), nv2 = std::norm(v_ceex2);
        double e_ifi_1 = std::exp(YI_1 + YF_1 + Y_int_1);
        record_event(5,  base_w * e_ifi_1 * nv1 * (1.0 + r_box_1) * mTot_g_sq,   pc, pd, k1_vec, PTg_h);
        record_event(6,  base_w * e_ifi_1 * nv2 * (1.0 + r_box_1) * mTot_g_sq,   pc, pd, k1_vec, PTg_h);
        record_event(7,  base_w * e_ifi_1 * nv1 * (1.0 + r_box_1) * mTot_sq,     pc, pd, k1_vec, PT_h);
        record_event(8,  base_w * exp_IF1 * nv2 * mIncoh,                        pc, pd, k1_vec, PIncoh);
        record_event(9,  base_w * e_ifi_1 * nv2 * (1.0 + r_box_1) * mNoShift_sq, pc, pd, k1_vec, PNS_h);
        record_event(10, base_w * std::exp(YI_1) * std::norm(1.0 + dVe1 + 0.5*dVe1*dVe1 + d2_I_res) * mI_sq, pc, pd, k1_vec, PI_h);
        record_event(11, base_w * std::exp(YF_1) * std::norm(1.0 + dVf1 + 0.5*dVf1*dVf1 + d2_F_res) * mF_sq, pc, pd, k1_vec, PF_h);
    }

    // -------------------------------------------------------------------------
    // STRATUM 2: Approximate multiphoton YFS (n >= 2, conditional Poisson)
    // Multiphoton recoil and a product of approximate IFI factors.
    // -------------------------------------------------------------------------
    if constexpr (Focus) for (int j=0; j<3; ++j)
        for (int l=0; l<N_SEL; ++l) rr.partial[1][j][l] = rr.acc[6+2*j][l];
    stratum=2;
    if constexpr (Generator::is_net) rng.start_multi(mean_nI, mean_nF, N2);
    for (long long i = 0; i < N2; ++i) {
        // Conditional product-Poisson multiplicities with 2 <= nI+nF <= 12.
        int nI = 0, nF = 0;
        double p01 = std::exp(-(mean_nI + mean_nF)) * (1.0 + mean_nI + mean_nF);
        double prob_ge2 = std::max(1e-12, 1.0 - p01);
        if constexpr (Generator::is_net) {
            rng.multiplicities(i, nI, nF);
        } else for (int tries = 0; tries < 200; ++tries) {
            nI = rng.poisson(mean_nI);
            nF = rng.poisson(mean_nF);
            if (nI + nF >= 2 && nI + nF <= 12) break;
        }
        if (nI + nF < 2) { nI = 1; nF = 1; }
        rr.mean_nI += nI; rr.mean_nF += nF;

        // ISR photon energies have density proportional to 1/x on [eps,1].
        double lv_lo = std::log(eps);
        double sum_vI = 0.0;
        std::vector<Vec4> kI; kI.reserve(nI);
        Vec4 K_I = {0,0,0,0};
        double w_hard_I = 1.0;
        double w_eik_I = 1.0;
        double L_e_dip = std::log((1.0 + be) * (1.0 + be) / om2_e);
        double norm_SI = 2.0 * (0.5 * (1.0 + be * be) / be * L_e_dip - 1.0);
        for (int j = 0; j < nI; ++j) {
            double x = std::exp(lv_lo * (1.0 - rng.uniform())); // pdf = 1/(x * ln(1/eps))
            double gc, ombc, opbc;
            double c = sample_dipole_cos_cf(be, om2_e, rng, gc, ombc, opbc);
            double sk = std::sqrt(std::max(0.0, (ombc * opbc - om2_e) / (be * be)));
            double ph = 2.0 * PI * rng.uniform();
            double kv = x * E;
            Vec4 k = {kv, kv * sk * std::cos(ph), kv * sk * std::sin(ph), kv * c};
            kI.push_back(k);
            K_I = K_I + k;
            sum_vI += x;
            w_hard_I *= 0.5 * (1.0 + (1.0 - x) * (1.0 - x));
            // Eikonal correction relative to the dipole density.
            double si_u = 2.0 * (1.0 + be * be) / (ombc * opbc)
                          - om2_e * (1.0 / (ombc * ombc) + 1.0 / (opbc * opbc));
            w_eik_I *= (0.5 * std::max(0.0, si_u)) / (gc * norm_SI);
        }
        if (sum_vI >= 0.99 || m2((pa + pb) - K_I) <= 4.0 * ff.m * ff.m) continue;

        Vec4 Q_I = (pa + pb) - K_I;
        double s_I = m2(Q_I);
        double ct_star = 2.0 * rng.uniform() - 1.0;
        double st_star = std::sqrt(std::max(0.0, 1.0 - ct_star * ct_star));
        double phi_star = 2.0 * PI * rng.uniform();

        // Sample FSR photons in Q_I rest frame around outgoing fermion pair
        std::vector<Vec4> kF_rest; kF_rest.reserve(nF);
        double E_I = 0.5 * std::sqrt(s_I);
        double bf_I = std::sqrt(std::max(1e-12, 1.0 - 4.0 * ff.m * ff.m / s_I));
        double sum_vF = 0.0;
        double w_hard_F = 1.0;
        double w_eik_F = 1.0;
        double om2_fI = std::max(1e-30, 4.0 * ff.m * ff.m / s_I);
        double L_f_dip = std::log((1.0 + bf_I) * (1.0 + bf_I) / om2_fI);
        double norm_SF = std::max(1e-12, 2.0 * (0.5 * (1.0 + bf_I * bf_I) / bf_I * L_f_dip - 1.0));
        Vec4 u_f = {0, st_star * std::cos(phi_star), st_star * std::sin(phi_star), ct_star};
        Vec4 e1 = (std::abs(u_f.z) < 0.9) ? Vec4{0, u_f.y, -u_f.x, 0} : Vec4{0, 0, u_f.z, -u_f.y};
        double en = p3norm(e1); e1 = {0, e1.x/en, e1.y/en, e1.z/en};
        Vec4 e2 = {0, u_f.y*e1.z - u_f.z*e1.y, u_f.z*e1.x - u_f.x*e1.z, u_f.x*e1.y - u_f.y*e1.x};
        for (int j = 0; j < nF; ++j) {
            double x = std::exp(lv_lo * (1.0 - rng.uniform()));
            double gc, ombc, opbc;
            double c = sample_dipole_cos_cf(bf_I, om2_fI, rng, gc, ombc, opbc);
            double sk = std::sqrt(std::max(0.0, (ombc * opbc - om2_fI) / (bf_I * bf_I)));
            double ph = 2.0 * PI * rng.uniform();
            double kv = x * E_I;
            double cp = std::cos(ph), sp = std::sin(ph);
            Vec4 k = {kv,
                      kv * (sk * (cp * e1.x + sp * e2.x) + c * u_f.x),
                      kv * (sk * (cp * e1.y + sp * e2.y) + c * u_f.y),
                      kv * (sk * (cp * e1.z + sp * e2.z) + c * u_f.z)};
            kF_rest.push_back(k);
            sum_vF += x;
            w_hard_F *= 0.5 * (1.0 + (1.0 - x) * (1.0 - x));
            double sf_u = 2.0 * (1.0 + bf_I * bf_I) / (ombc * opbc)
                          - om2_fI * (1.0 / (ombc * ombc) + 1.0 / (opbc * opbc));
            w_eik_F *= (0.5 * std::max(0.0, sf_u)) / (gc * norm_SF);
        }
        // YFS rescale fermions to conserve Q_I = pc + pd + sum kF_rest exactly!
        Vec4 K_F_r = {0,0,0,0};
        for (auto& k : kF_rest) K_F_r = K_F_r + k;
        Vec4 Q_F_r = Vec4{std::sqrt(s_I), 0, 0, 0} - K_F_r;
        double s_F = m2(Q_F_r);
        if (s_F <= 4.0 * ff.m * ff.m) continue;
        double E_F = 0.5 * std::sqrt(s_F);
        double p_F = std::sqrt(std::max(0.0, E_F * E_F - ff.m * ff.m));
        Vec4 pc_F = {E_F, p_F * u_f.x, p_F * u_f.y, p_F * u_f.z};
        Vec4 pd_F = {E_F, -pc_F.x, -pc_F.y, -pc_F.z};
        Vec4 pc_r = boost_from_rest(pc_F, Q_F_r);
        Vec4 pd_r = boost_from_rest(pd_F, Q_F_r);
        // Boost all FSR photons and fermions to lab frame; also keep unrecoiled (pc0, pd0)
        // along which the FSR dipole density was sampled, for consistent soft-IFI cancellation.
        Vec4 pc = boost_from_rest(pc_r, Q_I);
        Vec4 pd = boost_from_rest(pd_r, Q_I);
        double p0_I = E_I * bf_I;
        Vec4 pc0 = boost_from_rest({E_I,  p0_I * u_f.x,  p0_I * u_f.y,  p0_I * u_f.z}, Q_I);
        Vec4 pd0 = boost_from_rest({E_I, -p0_I * u_f.x, -p0_I * u_f.y, -p0_I * u_f.z}, Q_I);
        std::vector<Vec4> k_all = kI;
        k_all.reserve(nI + nF);
        for (auto& kr : kF_rest) k_all.push_back(boost_from_rest(kr, Q_I));

        double P_I = 0.0;
        double dsig_I = born_dsigma_dcost(s_I, ct_star, ff, P_I);
        double w_yfs_norm = (prob_ge2 / (double)N2) * 2.0 * dsig_I * w_eik_I * w_eik_F
                            * std::exp(0.5 * gI + a_pi * fe.Q * fe.Q * (2.0 * ZETA2 - 0.5)
                                     + 0.5 * gF + a_pi * ff.Q * ff.Q * (2.0 * ZETA2 - 0.5));
        double d2_I_res = a_pi * a_pi * Le * (-15.0/16.0 + 0.5 * ZETA2 + 1.5 * ZETA3);
        double d2_F_res = std::pow(ff.Q, 4) * a_pi * a_pi * Lf * (-15.0/16.0 + 0.5 * ZETA2 + 1.5 * ZETA3);
        double w_eex1 = w_yfs_norm * w_hard_I * w_hard_F * (1.0 + gI) * (1.0 + gF);
        double w_eex2 = w_yfs_norm * w_hard_I * w_hard_F * (1.0 + gI + 0.5*gI*gI + d2_I_res) * (1.0 + gF + 0.5*gF*gF + d2_F_res);
        double w_eex3 = w_yfs_norm * w_hard_I * w_hard_F * (1.0 + gI + 0.5*gI*gI + gI*gI*gI/6.0 + d2_I_res)
                                                          * (1.0 + gF + 0.5*gF*gF + gF*gF*gF/6.0 + d2_F_res);

        // Coherent multiphoton IFI partition sum over all 2^nh ISR/FSR assignments with shifted
        // collective s_S = (pa + pb - sum_{j in S} k_j)^2, gamma + Z propagators, and per-partition
        // Greco factor exp(Delta B_4^Z(s_S)) on Z only (evaluated in O(nh * 2^nh) via Kronecker product).
        double cm2, cp2;
        eff_cm_cp(pa, pb, pc0, pd0, cm2, cp2);
        double Y_int_2 = yfs_factor_int(cm2, cp2, eps, fe.Q, ff.Q);
        double rf = (2.0 * (Lf - 1.0)) / norm_SF;
        double srf = std::sqrt(rf);
        int np = (int)k_all.size();
        int hard_idx[12];
        for (int j = 0; j < np; ++j) hard_idx[j] = j;
        int nh = np;
        double soft_fac = 1.0;
        if (nh > 10) {
            std::nth_element(hard_idx, hard_idx + 10, hard_idx + nh,
                             [&](int a, int b) { return k_all[a].e > k_all[b].e; });
            for (int j = 10; j < nh; ++j) {
                const auto& k = k_all[hard_idx[j]];
                double SI = S_tilde_I(pa, pb, k, fe.m, fe.Q);
                double SF = rf * S_tilde_F(pc0, pd0, k, ff.m, ff.Q);
                double SInt = srf * S_tilde_Int(pa, pb, pc0, pd0, k, fe.Q, ff.Q);
                if (SI + SF > 0.0) soft_fac *= (SI + SF + SInt) / (SI + SF);
            }
            nh = 10;
        }
        double si[10], sf[10], sint[10];
        Vec4 kh[10];
        for (int j = 0; j < nh; ++j) {
            const auto& k = k_all[hard_idx[j]];
            kh[j] = k;
            si[j] = S_tilde_I(pa, pb, k, fe.m, fe.Q);
            sf[j] = rf * S_tilde_F(pc0, pd0, k, ff.m, ff.Q);
            sint[j] = 0.5 * srf * S_tilde_Int(pa, pb, pc0, pd0, k, fe.Q, ff.Q);
        }
        static const double CZ2 = (GF * MZ * MZ) / (2.0 * std::sqrt(2.0) * PI * ALPHA_MZ);
        const double MZ2 = MZ * MZ, GZ_MZ = GZ / MZ;
        const double c_db4 = -2.0 * fe.Q * ff.Q * a_pi * std::log(cm2 / cp2);
        const double cp2_sq = cp2 * cp2, cm2_sq = cm2 * cm2;
        const double C_gg = 2.0 * (fe.Q * ff.Q) * (fe.Q * ff.Q) * (cp2_sq + cm2_sq);
        const double C_gz = (fe.Q * ff.Q) * ((fe.gL * ff.gL + fe.gR * ff.gR) * cp2_sq
                                           + (fe.gL * ff.gR + fe.gR * ff.gL) * cm2_sq);
        const double C_zz = (fe.gL * fe.gL * ff.gL * ff.gL + fe.gR * fe.gR * ff.gR * ff.gR) * cp2_sq
                          + (fe.gL * fe.gL * ff.gR * ff.gR + fe.gR * fe.gR * ff.gL * ff.gL) * cm2_sq;
        const Vec4 Ptot = pa + pb;
        const int M = 1 << nh;
        Vec4 Ks_arr[1024];
        double pdiag[1024];
        Ks_arr[0] = {0, 0, 0, 0};
        pdiag[0] = 1.0;
        for (int j = 0; j < nh; ++j) pdiag[0] *= sf[j];
        double Pg[1024], ug[1024], Pzr[1024], Pzi[1024], uzr[1024], uzi[1024];
        double Pzr0[1024], Pzi0[1024], uzr0[1024], uzi0[1024];
        double den_c = 0.0;
        for (int mask = 0; mask < M; ++mask) {
            if (mask > 0) {
                int b0 = __builtin_ctz(mask), prev = mask ^ (1 << b0);
                Ks_arr[mask] = Ks_arr[prev] + kh[b0];
                if (sf[b0] > 0.0) pdiag[mask] = pdiag[prev] * (si[b0] / sf[b0]);
                else {
                    double p = 1.0;
                    for (int j = 0; j < nh; ++j) p *= ((mask >> j) & 1) ? si[j] : sf[j];
                    pdiag[mask] = p;
                }
            }
            double sm = m2(Ptot - Ks_arr[mask]);
            if (sm > 4.0 * ff.m * ff.m) {
                double rsm = std::sqrt(sm);
                double pg = 1.0 / rsm;
                double dr = sm - MZ2, di = sm * GZ_MZ;
                double scale = rsm * CZ2 / (dr * dr + di * di);
                double pzr0 = scale * dr, pzi0 = -scale * di;
                den_c += (C_gg * pg * pg + 2.0 * C_gz * pg * pzr0
                        + C_zz * (pzr0 * pzr0 + pzi0 * pzi0)) * pdiag[mask];
                double nr = MZ2 - sm, ni = -di;
                double log_r = 0.5 * std::log((nr * nr + ni * ni) / (MZ2 * MZ2 + ni * ni));
                double log_i = std::atan2(ni, nr) - std::atan2(ni, MZ2);
                double eg = std::exp(c_db4 * log_r);
                double cg = std::cos(c_db4 * log_i), sg = std::sin(c_db4 * log_i);
                Pg[mask] = ug[mask] = pg;
                Pzr[mask] = uzr[mask] = eg * (pzr0 * cg - pzi0 * sg);
                Pzi[mask] = uzi[mask] = eg * (pzr0 * sg + pzi0 * cg);
                if constexpr (!Focus) {
                    Pzr0[mask] = uzr0[mask] = pzr0;
                    Pzi0[mask] = uzi0[mask] = pzi0;
                }
            } else {
                Pg[mask] = ug[mask] = Pzr[mask] = uzr[mask] = Pzi[mask] = uzi[mask] = 0.0;
                if constexpr (!Focus) Pzr0[mask] = uzr0[mask] = Pzi0[mask] = uzi0[mask] = 0.0;
            }
        }
        kronecker_sym2(nh, sf, sint, si, ug);
        kronecker_sym2(nh, sf, sint, si, uzr);
        kronecker_sym2(nh, sf, sint, si, uzi);
        double num_c = 0.0;
        for (int mask = 0; mask < M; ++mask) {
            num_c += C_gg * Pg[mask] * ug[mask] + 2.0 * C_gz * Pg[mask] * uzr[mask]
                   + C_zz * (Pzr[mask] * uzr[mask] + Pzi[mask] * uzi[mask]);
        }
        double coh_ratio = (den_c > 0.0) ? (num_c / den_c) : 1.0;

        double coh_ratio_ng = 1.0, coh_ratio_ns = 1.0;
        if constexpr (!Focus) {
            kronecker_sym2(nh, sf, sint, si, uzr0);
            kronecker_sym2(nh, sf, sint, si, uzi0);
            double num_ng = 0.0;
            for (int mask = 0; mask < M; ++mask) {
                num_ng += C_gg * Pg[mask] * ug[mask] + 2.0 * C_gz * Pg[mask] * uzr0[mask]
                        + C_zz * (Pzr0[mask] * uzr0[mask] + Pzi0[mask] * uzi0[mask]);
            }
            coh_ratio_ng = (den_c > 0.0) ? (num_ng / den_c) : 1.0;

            double ns_prod = soft_fac;
            for (int j = 0; j < nh; ++j) {
                if (si[j] + sf[j] > 0.0) ns_prod *= (si[j] + sf[j] + 2.0 * sint[j]) / (si[j] + sf[j]);
            }
            double d0 = C_gg * Pg[0] * Pg[0] + 2.0 * C_gz * Pg[0] * Pzr0[0]
                      + C_zz * (Pzr0[0] * Pzr0[0] + Pzi0[0] * Pzi0[0]);
            double n0 = C_gg * Pg[0] * Pg[0] + 2.0 * C_gz * Pg[0] * Pzr[0]
                      + C_zz * (Pzr[0] * Pzr[0] + Pzi[0] * Pzi[0]);
            coh_ratio_ns = ns_prod * ((d0 > 0.0) ? (n0 / d0) : 1.0);
        }

        double r_box_2 = 0.0;
        if (s_I > 0.0 && cm2 > 1e-4 && cp2 > 1e-4) {
            double t_eff = -s_I * cm2, u_eff = -s_I * cp2;
            cd M2_Z2(MZ2, -s_I * GZ_MZ);
            cd fz_same = f_BDP_residual(M2_Z2, s_I, t_eff, u_eff, false);
            cd fz_opp  = f_BDP_residual(M2_Z2, s_I, u_eff, t_eff, false);
            double w_same = (fe.gL*fe.gL*ff.gL*ff.gL + fe.gR*fe.gR*ff.gR*ff.gR) * (u_eff * u_eff);
            double w_opp  = (fe.gL*fe.gL*ff.gR*ff.gR + fe.gR*fe.gR*ff.gL*ff.gL) * (t_eff * t_eff);
            if (w_same + w_opp > 0.0) {
                double re_avg = (w_same * fz_same.real() - w_opp * fz_opp.real()) / (w_same + w_opp);
                r_box_2 = std::clamp(2.0 * fe.Q * ff.Q * a_pi * re_avg, -0.5, 0.5);
            }
        }
        double e_yint2 = std::exp(Y_int_2);
        // Note: FO1 gets 0 from n >= 2 photons (pure O(alpha^1)!)
        record_event(2, w_eex1, pc, pd, k_all, P_I);
        record_event(3, w_eex2, pc, pd, k_all, P_I);
        record_event(4, w_eex3, pc, pd, k_all, P_I);
        record_event(5, w_eex1 * e_yint2 * (1.0 + r_box_2) * coh_ratio * soft_fac, pc, pd, k_all, P_I);
        record_event(6, w_eex2 * e_yint2 * (1.0 + r_box_2) * coh_ratio * soft_fac, pc, pd, k_all, P_I);
        record_event(7, w_eex1 * e_yint2 * (1.0 + r_box_2) * coh_ratio_ng * soft_fac, pc, pd, k_all, P_I);
        record_event(8, w_eex2, pc, pd, k_all, P_I);
        record_event(9, w_eex2 * e_yint2 * (1.0 + r_box_2) * coh_ratio_ns, pc, pd, k_all, P_I);

        // noFSR (10): only keep ISR events (nF==0 reweighted properly -> simply skip FSR photons & set w_hard_F=1, YF=0!)
        if (nF == 0) {
            double wf = (prob_ge2 / (double)N2) * 2.0 * dsig_I * w_eik_I * std::exp(0.5 * gI + a_pi * fe.Q * fe.Q * (2.0 * ZETA2 - 0.5))
                        * w_hard_I * (1.0 + gI + 0.5*gI*gI + d2_I_res) * std::exp(mean_nF);
            record_event(10, wf, pc, pd, k_all, P_I);
        }
        // noISR (11): only keep nI==0
        if (nI == 0) {
            double wi = (prob_ge2 / (double)N2) * 2.0 * dsig_I * w_eik_F * std::exp(0.5 * gF + a_pi * ff.Q * ff.Q * (2.0 * ZETA2 - 0.5))
                        * w_hard_F * (1.0 + gF + 0.5*gF*gF + d2_F_res) * std::exp(mean_nI);
            record_event(11, wi, pc, pd, k_all, P_I);
        }
    }
    if (N2 > 0) { rr.mean_nI /= (double)N2; rr.mean_nF /= (double)N2; }
    return rr;
}

void write_result_json(std::ostream& os, const RunConfig& cfg, const RunResult& r, bool trailing_comma) {
    os << std::setprecision(12);
    os << "  {\n";
    os << "    \"flavor\": \"" << cfg.flavor << "\", \"rts\": " << cfg.rts
       << ", \"eps\": " << cfg.eps << ", \"n_events\": " << cfg.n_events
       << ", \"m_b\": " << cfg.m_b << ", \"m_c\": " << cfg.m_c << ", \"m_q\": " << cfg.m_q
       << ", \"mean_nI_ge2\": " << r.mean_nI << ", \"mean_nF_ge2\": " << r.mean_nF << ",\n";
    os << "    \"results\": {\n";
    for (int sc = 0; sc < N_SCHEMES; ++sc) {
        os << "      \"" << SCHEME_NAMES[sc] << "\": {\n";
        for (int sl = 0; sl < N_SEL; ++sl) {
            const Acc& a = r.acc[sc][sl];
            double sig = a.sw;
            double dsig = std::sqrt(std::max(0.0, a.sw2));
            double afb = (sig != 0.0) ? (a.sfb / sig) : 0.0;
            // Preserve the legacy single-curve error columns. They omit
            // stratified centering and covariance. Use paired batch SEs or
            // the moment replay for model differences.
            double dafb = sig > 0.0 ? std::sqrt(std::max(0.0, a.sw2 * (1.0 + afb * afb))) / sig : 0.0;
            double p_mean = (sig != 0.0) ? (a.sp / sig) : 0.0;
            double p_fb   = (sig != 0.0) ? (a.spfb / sig) : 0.0;
            double dp = (sig > 0.0) ? std::sqrt(std::max(0.0, a.sp2 + p_mean * p_mean * a.sw2)) / sig : 0.0;
            os << "        \"" << SEL_NAMES[sl] << "\": ["
               << sig << "," << dsig << "," << afb << "," << dafb << "," << p_mean << "," << dp << "," << p_fb << "]"
               << (sl + 1 < N_SEL ? "," : "") << "\n";
        }
        os << "      }" << (sc + 1 < N_SCHEMES ? "," : "") << "\n";
    }
    os << "    }";
    if (cfg.fill_tau && cfg.flavor == "tau") {
        os << ",\n    \"tau_hists\": {\n";
        for (int sc = 0; sc < N_SCHEMES; ++sc) {
            os << "      \"" << SCHEME_NAMES[sc] << "\": [";
            for (int ch = 0; ch < 4; ++ch) {
                os << "[";
                for (int cb = 0; cb < TauHist::NB_C; ++cb) {
                    os << "[";
                    for (int xb = 0; xb < TauHist::NB_X; ++xb) {
                        os << r.tau_hist.h[sc][ch][cb][xb] << (xb + 1 < TauHist::NB_X ? "," : "");
                    }
                    os << "]" << (cb + 1 < TauHist::NB_C ? "," : "");
                }
                os << "]" << (ch + 1 < 4 ? "," : "");
            }
            os << "]" << (sc + 1 < N_SCHEMES ? "," : "") << "\n";
        }
        os << "    }\n";
    } else {
        os << "\n";
    }
    os << "  }" << (trailing_comma ? "," : "") << "\n";
}

#ifndef PC_IFI_BATCHES
int main(int argc, char** argv) {
    run_self_tests();
    std::string mode = (argc > 1) ? argv[1] : "main";
    std::string out_path = (argc > 2) ? argv[2] : "mc_out.json";
    long long n_ev = (argc > 3) ? std::stoll(argv[3]) : 2000000LL;
    uint64_t seed_off = (argc > 4) ? (uint64_t)std::stoull(argv[4]) : 0ULL;

    std::ofstream ofs(out_path);
    ofs << "[\n";

    std::vector<RunConfig> jobs;
    if (mode == "main") {
        // Production Z-pole run for all 7 flavors (u, d, s, c, b, mu, tau) with high statistics!
        uint64_t sd = 1001 + seed_off;
        for (const std::string& f : {"u", "d", "s", "c", "b", "mu", "tau"}) {
            RunConfig c;
            c.flavor = f; c.rts = MZ; c.eps = 1e-4; c.n_events = n_ev; c.seed = sd++;
            c.fill_tau = (f == "tau");
            jobs.push_back(c);
        }
    } else if (mode == "main_batches") {
        // 8 independent batches per flavor for the original batch SE estimates.
        const int NB = 8;
        long long n_b = std::max(1000LL, n_ev / NB);
        uint64_t sd = 10001 + seed_off;
        for (const std::string& f : {"u", "d", "s", "c", "b", "mu", "tau"}) {
            for (int b = 0; b < NB; ++b) {
                RunConfig c;
                c.flavor = f; c.rts = MZ; c.eps = 1e-4; c.n_events = n_b; c.seed = sd++;
                c.fill_tau = (f == "tau");
                jobs.push_back(c);
            }
        }
    } else if (mode == "tau_only") {
        // Refresh tau flavor with 8 independent batches (helicity-frame-aligned decay histograms!)
        const int NB = 8;
        long long n_b = std::max(1000LL, n_ev / NB);
        uint64_t sd = 10001 + seed_off + 6 * NB;
        for (int b = 0; b < NB; ++b) {
            RunConfig c;
            c.flavor = "tau"; c.rts = MZ; c.eps = 1e-4; c.n_events = n_b; c.seed = sd++;
            c.fill_tau = true;
            jobs.push_back(c);
        }
    } else if (mode == "scan_ifi") {
        // Off-peak Z lineshape scan for IFI benchmark vs hep-ph/9907547!
        uint64_t sd = 2001;
        for (double rts : {88.2, 89.4, 91.1876, 93.0, 94.2}) {
            for (const std::string& f : {"mu", "u", "d", "s", "c", "b"}) {
                RunConfig c;
                c.flavor = f; c.rts = rts; c.eps = 1e-4; c.n_events = n_ev; c.seed = sd++;
                jobs.push_back(c);
            }
        }
    } else if (mode == "conv") {
        // Cutoff scan, size scan at {n_ev/5, n_ev, 2*n_ev}, and mass variations.
        uint64_t sd = 3001;
        for (double ep : {1e-3, 1e-4, 1e-5, 1e-6}) {
            for (const std::string& f : {"mu", "b"}) {
                RunConfig c; c.flavor = f; c.rts = MZ; c.eps = ep; c.n_events = n_ev; c.seed = sd++;
                jobs.push_back(c);
            }
        }
        for (long long nn : {n_ev / 5, n_ev, n_ev * 2}) {
            RunConfig c; c.flavor = "mu"; c.rts = MZ; c.eps = 1e-4; c.n_events = nn; c.seed = 4001;
            jobs.push_back(c);
        }
        for (double mq : {0.10, 0.20, 0.30, 0.50}) {
            for (const std::string& f : {"u", "d"}) {
                RunConfig c; c.flavor = f; c.rts = MZ; c.eps = 1e-4; c.n_events = n_ev; c.seed = sd++; c.m_q = mq;
                jobs.push_back(c);
            }
        }
        for (double mb : {4.18, 4.78, 4.95}) {
            RunConfig c; c.flavor = "b"; c.rts = MZ; c.eps = 1e-4; c.n_events = n_ev; c.seed = sd++; c.m_b = mb;
            jobs.push_back(c);
        }
        for (double mc : {1.27, 1.50, 1.67}) {
            RunConfig c; c.flavor = "c"; c.rts = MZ; c.eps = 1e-4; c.n_events = n_ev; c.seed = sd++; c.m_c = mc;
            jobs.push_back(c);
        }
    } else if (mode == "test") {
        RunConfig c; c.flavor = "mu"; c.rts = MZ; c.eps = 1e-4; c.n_events = n_ev; c.seed = 999;
        jobs.push_back(c);
        RunConfig c2; c2.flavor = "b"; c2.rts = MZ; c2.eps = 1e-4; c2.n_events = n_ev; c2.seed = 1000;
        jobs.push_back(c2);
    }

    for (size_t i = 0; i < jobs.size(); ++i) {
        std::cerr << "[RUN " << (i + 1) << "/" << jobs.size() << "] mode=" << mode
                  << " f=" << jobs[i].flavor << " rts=" << jobs[i].rts
                  << " eps=" << jobs[i].eps << " N=" << jobs[i].n_events
                  << " mq=" << jobs[i].m_q << " mb=" << jobs[i].m_b << " mc=" << jobs[i].m_c << "\n";
        RunResult r = simulate_channel(jobs[i]);
        write_result_json(ofs, jobs[i], r, i + 1 < jobs.size());
    }
    ofs << "]\n";
    ofs.close();
    std::cerr << "[DONE] Wrote " << out_path << "\n";
    return 0;
}

#endif
