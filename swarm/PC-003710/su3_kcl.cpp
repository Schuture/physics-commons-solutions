// su3_kcl.cpp
// 4D SU(3) Lattice QCD with N_f=4 unimproved staggered fermions at finite mu
// and holomorphic gauge-covariant Complex Langevin kernels on SL(3,C).
//
// Features:
//  - Exact dense LAPACK (zgetrf_/zgetri_) fermion determinant, inverse, drift,
//    chiral condensate, quark number density, and exact derivatives D_Xa O, D_Xb D_Xa O.
//  - Holomorphic gauge-covariant kernels K = H H^T on SL(3,C):
//      none    : H = I_8
//      phase   : H_{x,0} = exp(i phi_0) I_8, H_{x,i} = exp(i phi_s) I_8
//      scalar  : H_{x,mu} = h_{x,mu}[U] I_8 with local plaquette & Polyakov invariants
//      adjoint : H_{x,mu}^{ab} = h_{x,mu} delta^{ab} + a_d d^{abc} Q^c + a_f i f^{abc} Q^c + b_d d^{abc} P^c
//      ferm_reg: diagnostic meromorphic local-resolvent kernel (tests pole/boundary effects)
//  - Exact analytic Ito divergence term D_{x,mu,b} K_{x,mu}^{ab} for all kernels.
//  - Euler-Maruyama and a two-stage stochastic Runge-Kutta update.
//    "rk2" denotes the stages, with no claim of weak order two on the group.
//    "rk2-legacy" replays the originally archived scalar sign error.
//  - SL(3,C) gauge cooling (with tunable sweep count and step size).
//  - Phase-quenched HMC with dense log|det M| Metropolis accept/reject for
//    mu=0 tests and finite-sample phase reweighting at mu>0.
//  - Online correctness diagnostics: unitarity norm, generalized drift histogram,
//    boundary terms B_K(Y; O) binned by BOTH unitarity norm and drift magnitude,
//    and Schwinger-Dyson identities <L_K O>=0 and <L_1 O>=0.
//  - Built-in --mode selftest suite validating algebra, SL(3,C) gauge covariance,
//    analytic vs finite-difference derivatives, and mu=0 staggered spectrum.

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
#include <limits>
#include <random>
#include <sstream>
#include <string>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

extern "C" {
void zgetrf_(int* m, int* n, std::complex<double>* a, int* lda, int* ipiv, int* info);
void zgetri_(int* n, std::complex<double>* a, int* lda, int* ipiv,
             std::complex<double>* work, int* lwork, int* info);
}

using cd = std::complex<double>;
static constexpr cd I(0.0, 1.0);
static constexpr double PI = 3.14159265358979323846;

// ============================================================
// 3x3 Complex Matrix Utilities (row-major)
// ============================================================
struct M3 {
    cd a[9];
    cd& operator()(int r, int c) { return a[3 * r + c]; }
    const cd& operator()(int r, int c) const { return a[3 * r + c]; }
    void zero() { for (int i = 0; i < 9; ++i) a[i] = 0.0; }
    static M3 eye() {
        M3 m; m.zero();
        m.a[0] = m.a[4] = m.a[8] = 1.0;
        return m;
    }
};

inline M3 operator+(const M3& x, const M3& y) {
    M3 r; for (int i = 0; i < 9; ++i) r.a[i] = x.a[i] + y.a[i]; return r;
}
inline M3 operator-(const M3& x, const M3& y) {
    M3 r; for (int i = 0; i < 9; ++i) r.a[i] = x.a[i] - y.a[i]; return r;
}
inline M3 operator*(const cd& s, const M3& x) {
    M3 r; for (int i = 0; i < 9; ++i) r.a[i] = s * x.a[i]; return r;
}
inline M3 operator*(const M3& x, const M3& y) {
    M3 r;
    for (int i = 0; i < 3; ++i) {
        const int row = 3 * i;
        for (int j = 0; j < 3; ++j) {
            r.a[row + j] = x.a[row] * y.a[j] + x.a[row + 1] * y.a[3 + j] + x.a[row + 2] * y.a[6 + j];
        }
    }
    return r;
}
inline M3 dag(const M3& x) {
    M3 r;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            r.a[3 * i + j] = std::conj(x.a[3 * j + i]);
    return r;
}
inline cd tr(const M3& x) { return x.a[0] + x.a[4] + x.a[8]; }
inline cd det(const M3& x) {
    return x.a[0] * (x.a[4] * x.a[8] - x.a[5] * x.a[7])
         - x.a[1] * (x.a[3] * x.a[8] - x.a[5] * x.a[6])
         + x.a[2] * (x.a[3] * x.a[7] - x.a[4] * x.a[6]);
}
inline M3 inv(const M3& x) {
    cd d = det(x);
    cd id = cd(1.0) / d;
    M3 r;
    r.a[0] = (x.a[4] * x.a[8] - x.a[5] * x.a[7]) * id;
    r.a[1] = (x.a[2] * x.a[7] - x.a[1] * x.a[8]) * id;
    r.a[2] = (x.a[1] * x.a[5] - x.a[2] * x.a[4]) * id;
    r.a[3] = (x.a[5] * x.a[6] - x.a[3] * x.a[8]) * id;
    r.a[4] = (x.a[0] * x.a[8] - x.a[2] * x.a[6]) * id;
    r.a[5] = (x.a[2] * x.a[3] - x.a[0] * x.a[5]) * id;
    r.a[6] = (x.a[3] * x.a[7] - x.a[4] * x.a[6]) * id;
    r.a[7] = (x.a[1] * x.a[6] - x.a[0] * x.a[7]) * id;
    r.a[8] = (x.a[0] * x.a[4] - x.a[1] * x.a[3]) * id;
    return r;
}
inline double frob2(const M3& x) {
    double s = 0.0;
    for (int i = 0; i < 9; ++i) s += std::norm(x.a[i]);
    return s;
}
// Re-project to det = 1 (preserves holomorphicity up to tiny rounding drift)
inline M3 proj_sl3(const M3& x) {
    cd d = det(x);
    cd s = std::pow(d, -1.0 / 3.0);
    return s * x;
}
// Scaling-and-squaring Pade/Taylor expm for 3x3 traceless complex matrix
inline M3 expm_sl3(M3 A) {
    // enforce exact tracelessness
    cd t = tr(A) / 3.0;
    A.a[0] -= t; A.a[4] -= t; A.a[8] -= t;
    double nrm = std::sqrt(frob2(A));
    int s = 0;
    while (nrm > 0.25 && s < 20) {
        for (int i = 0; i < 9; ++i) A.a[i] *= 0.5;
        nrm *= 0.5;
        ++s;
    }
    // Order-10 Taylor polynomial (error < 0.25^11/11! ~ 6e-15)
    M3 E = M3::eye();
    M3 P = M3::eye();
    for (int k = 1; k <= 12; ++k) {
        P = (cd(1.0 / k)) * (P * A);
        E = E + P;
    }
    for (int i = 0; i < s; ++i) E = E * E;
    return proj_sl3(E);
}

// Gell-Mann generators t^a = lambda_a / 2, Tr(t^a t^b) = 0.5 delta^{ab}
struct Algebra {
    M3 T[8];
    double f[8][8][8];
    double d[8][8][8];
    Algebra() {
        for (int a = 0; a < 8; ++a) T[a].zero();
        T[0](0,1) = 0.5; T[0](1,0) = 0.5;
        T[1](0,1) = -0.5*I; T[1](1,0) = 0.5*I;
        T[2](0,0) = 0.5; T[2](1,1) = -0.5;
        T[3](0,2) = 0.5; T[3](2,0) = 0.5;
        T[4](0,2) = -0.5*I; T[4](2,0) = 0.5*I;
        T[5](1,2) = 0.5; T[5](2,1) = 0.5;
        T[6](1,2) = -0.5*I; T[6](2,1) = 0.5*I;
        double s3 = 1.0 / (2.0 * std::sqrt(3.0));
        T[7](0,0) = s3; T[7](1,1) = s3; T[7](2,2) = -2.0 * s3;
        std::memset(f, 0, sizeof(f));
        std::memset(d, 0, sizeof(d));
        for (int a = 0; a < 8; ++a)
            for (int b = 0; b < 8; ++b) {
                M3 comm = T[a] * T[b] - T[b] * T[a];
                M3 acomm = T[a] * T[b] + T[b] * T[a];
                for (int c = 0; c < 8; ++c) {
                    f[a][b][c] = (-2.0 * I * tr(comm * T[c])).real();
                    d[a][b][c] = (2.0 * tr(acomm * T[c])).real();
                }
            }
    }
    M3 lin(const cd v[8]) const {
        M3 r; r.zero();
        for (int a = 0; a < 8; ++a)
            for (int i = 0; i < 9; ++i)
                r.a[i] += v[a] * T[a].a[i];
        return r;
    }
    void proj_t(const M3& X, cd out[8]) const {
        // out[a] = 2 Tr(t^a X)
        for (int a = 0; a < 8; ++a) out[a] = 2.0 * tr(T[a] * X);
    }
    // Holomorphic adjoint matrix R_{ba}(g) = 2 Tr(t^b g^{-1} t^a g) in SO(8,C)
    void adj(const M3& g, cd R[64]) const {
        M3 gi = inv(g);
        for (int a = 0; a < 8; ++a) {
            M3 tmp = gi * T[a] * g;
            for (int b = 0; b < 8; ++b) R[8 * b + a] = 2.0 * tr(T[b] * tmp);
        }
    }
};
static const Algebra ALG;

// 8x8 complex matrix helpers
using M8 = std::array<cd, 64>;
inline M8 m8_eye() {
    M8 r; r.fill(0.0);
    for (int i = 0; i < 8; ++i) r[8*i+i] = 1.0;
    return r;
}
inline M8 m8_mul(const M8& A, const M8& B) {
    M8 r;
    for (int i = 0; i < 8; ++i)
        for (int j = 0; j < 8; ++j) {
            cd s = 0.0;
            for (int k = 0; k < 8; ++k) s += A[8*i+k] * B[8*k+j];
            r[8*i+j] = s;
        }
    return r;
}
inline M8 m8_mulT(const M8& A, const M8& B) {
    // A * B^T
    M8 r;
    for (int i = 0; i < 8; ++i)
        for (int j = 0; j < 8; ++j) {
            cd s = 0.0;
            for (int k = 0; k < 8; ++k) s += A[8*i+k] * B[8*j+k];
            r[8*i+j] = s;
        }
    return r;
}
inline M8 m8_T(const M8& A) {
    M8 r;
    for (int i = 0; i < 8; ++i)
        for (int j = 0; j < 8; ++j)
            r[8*i+j] = A[8*j+i];
    return r;
}

// ============================================================
// Kernel Parameters
// ============================================================
enum class KernelType { NONE, PHASE, SCALAR, ADJOINT, FERM_REG };

struct KernelParams {
    KernelType type = KernelType::NONE;
    double phi0 = 0.0, phis = 0.0;         // phase angles on mu=0 and mu=1,2,3
    cd c1 = 0.0, c2 = 0.0;                 // Tr(W)/18 - 1, Tr(Wtilde)/18 - 1
    cd c3 = 0.0, c4 = 0.0;                 // Tr(P)/3 - 1, Tr(P^-1)/3 - 1 (temporal links)
    cd ad = 0.0, af = 0.0, bd = 0.0;       // adjoint: ad d^{abc} Q^c + af i f^{abc} Q^c + bd d^{abc} P^c
    cd freg = 0.0;                         // diagnostic meromorphic local resolvent coeff
    bool use_staple_norm = false;          // if true, scale W by 1/18 else 1/6 (note <Re Tr W>/18 <= 1)
    double w_reg = 0.0;                    // optional constant shift for scalar kernel
};

struct KernelLocal {
    M8 H;
    M8 K;        // H * H^T (exact symmetric)
    cd divK[8];  // sum_b D_{x,mu,b} K_{x,mu}^{ab}
    cd h0;       // scalar part (for fast path and diagnostics)
    bool is_scalar;
};

// ============================================================
// 4D Lattice & Staggered Fermions
// ============================================================
struct Lattice {
    int Ns, Nt, V;
    int Nmat; // 3 * V
    bool force_schur = false;  // optional even-odd reduction for force-only CL evaluations
    double beta, mq, mu;
    std::vector<M3> U;        // size 4 * V, index 4*x + mu
    std::vector<int> nbr_p;   // size 4 * V
    std::vector<int> nbr_m;   // size 4 * V
    std::vector<double> eta;  // staggered phase * temporal BC sign, size 4 * V
    std::vector<int> coords;  // 4 * V: t, x, y, z

    Lattice(int ns, int nt, double b, double m, double u)
        : Ns(ns), Nt(nt), V(ns*ns*ns*nt), Nmat(3*V), beta(b), mq(m), mu(u),
          U(4*V, M3::eye()), nbr_p(4*V), nbr_m(4*V), eta(4*V), coords(4*V) {
        for (int t = 0; t < Nt; ++t)
          for (int x = 0; x < Ns; ++x)
            for (int y = 0; y < Ns; ++y)
              for (int z = 0; z < Ns; ++z) {
                  int s = idx(t, x, y, z);
                  coords[4*s+0] = t; coords[4*s+1] = x; coords[4*s+2] = y; coords[4*s+3] = z;
                  nbr_p[4*s+0] = idx((t+1)%Nt, x, y, z);
                  nbr_m[4*s+0] = idx((t+Nt-1)%Nt, x, y, z);
                  nbr_p[4*s+1] = idx(t, (x+1)%Ns, y, z);
                  nbr_m[4*s+1] = idx(t, (x+Ns-1)%Ns, y, z);
                  nbr_p[4*s+2] = idx(t, x, (y+1)%Ns, z);
                  nbr_m[4*s+2] = idx(t, x, (y+Ns-1)%Ns, z);
                  nbr_p[4*s+3] = idx(t, x, y, (z+1)%Ns);
                  nbr_m[4*s+3] = idx(t, x, y, (z+Ns-1)%Ns);
                  // Standard staggered phases for mu=0(t),1(x),2(y),3(z)
                  eta[4*s+0] = (t == Nt-1) ? -1.0 : 1.0; // antiperiodic in t
                  eta[4*s+1] = (t % 2 == 0) ? 1.0 : -1.0;
                  eta[4*s+2] = ((t + x) % 2 == 0) ? 1.0 : -1.0;
                  eta[4*s+3] = ((t + x + y) % 2 == 0) ? 1.0 : -1.0;
              }
    }
    int idx(int t, int x, int y, int z) const {
        return ((t * Ns + x) * Ns + y) * Ns + z;
    }
    int spatial_idx(int s) const {
        return (coords[4*s+1]*Ns + coords[4*s+2])*Ns + coords[4*s+3];
    }
    void set_cold() { for (auto& m : U) m = M3::eye(); }
    void set_hot(std::mt19937_64& rng, double amp = 0.3, bool complexify = false) {
        std::normal_distribution<double> nd(0.0, amp);
        for (auto& m : U) {
            cd v[8];
            for (int a = 0; a < 8; ++a)
                v[a] = complexify ? cd(nd(rng), nd(rng)) : cd(nd(rng), 0.0);
            m = expm_sl3(I * ALG.lin(v));
        }
    }
    void gauge_transform(const std::vector<M3>& g) {
        for (int x = 0; x < V; ++x)
            for (int mu_ = 0; mu_ < 4; ++mu_)
                U[4*x+mu_] = proj_sl3(g[x] * U[4*x+mu_] * inv(g[nbr_p[4*x+mu_]]));
    }

    // Staple sum Sigma_{x,mu} s.t. W = U_{x,mu} * Sigma_{x,mu} transforms as g_x W g_x^-1
    // Also returns Sinv_sum = sum_{nu!=mu} S_{x,mu,nu}^-1 so Wtilde = Sinv_sum * U^-1
    //Wait: (U S)^-1 = S^-1 U^-1, so Wtilde = sum (U S_k)^-1 = (sum S_k^-1) U^-1!
    void staples_and_W(int x, int mu_, M3& Sigma, M3& Sinv_sum, M3& W, M3& Wtilde) const {
        Sigma.zero();
        Sinv_sum.zero();
        const int xp = nbr_p[4*x+mu_];
        for (int nu = 0; nu < 4; ++nu) {
            if (nu == mu_) continue;
            // Forward staple: U_{x+mu, nu} U_{x+nu, mu}^-1 U_{x, nu}^-1
            int x_nu = nbr_p[4*x+nu];
            M3 Sf = U[4*xp+nu] * inv(U[4*x_nu+mu_]) * inv(U[4*x+nu]);
            Sigma = Sigma + Sf;
            Sinv_sum = Sinv_sum + inv(Sf);
            // Backward staple: U_{x+mu-nu, nu}^-1 U_{x-nu, mu}^-1 U_{x-nu, nu}
            int x_mnu = nbr_m[4*x+nu];
            int xp_mnu = nbr_m[4*xp+nu];
            M3 Sb = inv(U[4*xp_mnu+nu]) * inv(U[4*x_mnu+mu_]) * U[4*x_mnu+nu];
            Sigma = Sigma + Sb;
            Sinv_sum = Sinv_sum + inv(Sb);
        }
        const M3& Ux = U[4*x+mu_];
        W = Ux * Sigma;
        Wtilde = Sinv_sum * inv(Ux);
    }

    // Polyakov loop starting at site x (temporal product from t(x) wrapping around)
    // Transforms as g_x P_x g_x^-1 (holomorphic!)
    void polyakov_at(int x, M3& Px, M3& Pxi) const {
        M3 P = M3::eye();
        int cur = x;
        for (int k = 0; k < Nt; ++k) {
            P = P * U[4*cur+0];
            cur = nbr_p[4*cur+0];
        }
        Px = P;
        Pxi = inv(P);
    }

    // Wilson gauge action (holomorphic): S_g = -(beta/6) sum_{x, mu<nu} [Tr(U_P) + Tr(U_P^-1)]
    cd gauge_action() const {
        cd sum = 0.0;
        for (int x = 0; x < V; ++x)
            for (int mu_ = 0; mu_ < 4; ++mu_)
                for (int nu = mu_+1; nu < 4; ++nu) {
                    int xp = nbr_p[4*x+mu_];
                    int xnu = nbr_p[4*x+nu];
                    M3 P = U[4*x+mu_] * U[4*xp+nu] * inv(U[4*xnu+mu_]) * inv(U[4*x+nu]);
                    sum += tr(P) + tr(inv(P));
                }
        return -(beta / 6.0) * sum;
    }

    // Average plaquette P = (1/(6V)) sum_{x, mu<nu} (1/3) Tr(U_P)
    // and Pinv = (1/(6V)) sum_{x, mu<nu} (1/3) Tr(U_P^-1)
    void plaquettes(cd& Pavg, cd& Pinv_avg) const {
        cd s1 = 0.0, s2 = 0.0;
        for (int x = 0; x < V; ++x)
            for (int mu_ = 0; mu_ < 4; ++mu_)
                for (int nu = mu_+1; nu < 4; ++nu) {
                    int xp = nbr_p[4*x+mu_];
                    int xnu = nbr_p[4*x+nu];
                    M3 P = U[4*x+mu_] * U[4*xp+nu] * inv(U[4*xnu+mu_]) * inv(U[4*x+nu]);
                    s1 += tr(P);
                    s2 += tr(inv(P));
                }
        double norm = 1.0 / (18.0 * V);
        Pavg = s1 * norm;
        Pinv_avg = s2 * norm;
    }

    void polyakov_avg(cd& Pav, cd& Pinv_av) const {
        cd s1 = 0.0, s2 = 0.0;
        int Vs = Ns * Ns * Ns;
        for (int x = 0; x < Vs; ++x) { // t=0 slice
            M3 P, Pi;
            polyakov_at(x, P, Pi);
            s1 += tr(P);
            s2 += tr(Pi);
        }
        double norm = 1.0 / (3.0 * Vs);
        Pav = s1 * norm;
        Pinv_av = s2 * norm;
    }

    double unitarity_norm() const {
        double s = 0.0;
        M3 id = M3::eye();
        for (const auto& Ux : U) {
            M3 D = Ux * dag(Ux) - id;
            s += frob2(D);
        }
        return s / (4.0 * V);
    }

    double max_det_err() const {
        double mx = 0.0;
        for (const auto& Ux : U) mx = std::max(mx, std::abs(det(Ux) - 1.0));
        return mx;
    }

    // Build dense staggered fermion matrix M (column-major for LAPACK)
    // M_{x,y} = m_q delta_{x,y} + 0.5 sum_mu eta_mu(x) [ e^{mu delta_{mu,0}} U_{x,mu} delta_{y,x+mu}
    //                                                  - e^{-mu delta_{mu,0}} U_{x-mu,mu}^-1 delta_{y,x-mu} ]
    void build_M(std::vector<cd>& Mcol) const {
        const int N = Nmat;
        Mcol.assign((size_t)N * N, cd(0.0));
        auto set3 = [&](int sx, int sy, const M3& blk) {
            for (int c = 0; c < 3; ++c)
                for (int r = 0; r < 3; ++r)
                    Mcol[(size_t)(3*sy + c) * N + (3*sx + r)] += blk.a[3*r + c];
        };
        const double ep = std::exp(mu), em = std::exp(-mu);
        for (int x = 0; x < V; ++x) {
            set3(x, x, cd(mq) * M3::eye());
            for (int mu_ = 0; mu_ < 4; ++mu_) {
                double fp = 0.5 * eta[4*x+mu_] * ((mu_ == 0) ? ep : 1.0);
                int xm = nbr_m[4*x+mu_];
                double fm = -0.5 * eta[4*xm+mu_] * ((mu_ == 0) ? em : 1.0);
                set3(x, nbr_p[4*x+mu_], cd(fp) * U[4*x+mu_]);
                set3(x, xm, cd(fm) * inv(U[4*xm+mu_]));
            }
        }
    }

    // Compute M^-1 (column-major) and log(det M) using LAPACK zgetrf_ + zgetri_
    bool invert_M(std::vector<cd>& Minv, cd& logdet, std::vector<int>& ipiv,
                  std::vector<cd>& work) const {
        build_M(Minv);
        return invert_dense(Nmat, Minv, logdet, ipiv, work);
    }

    static bool invert_dense(int N, std::vector<cd>& Minv, cd& logdet,
                             std::vector<int>& ipiv, std::vector<cd>& work) {
        ipiv.resize(N);
        int n = N, info = 0;
        zgetrf_(&n, &n, Minv.data(), &n, ipiv.data(), &info);
        if (info != 0) { logdet = -1e30; return false; }
        double logabs = 0.0;
        double phase = 0.0;
        int sgn = 1;
        for (int i = 0; i < N; ++i) {
            cd diag = Minv[(size_t)i * N + i];
            double ad = std::abs(diag);
            if (ad < 1e-300) { logdet = -1e30; return false; }
            logabs += std::log(ad);
            phase += std::arg(diag);
            if (ipiv[i] != i + 1) sgn = -sgn;
        }
        if (sgn < 0) phase += PI;
        phase = std::remainder(phase, 2.0 * PI);
        logdet = cd(logabs, phase);
        int lwork = (int)work.size();
        // Larger LAPACK workspace enables blocked ZGETRI in extended checks.
        // The default uses the same workspace as the archived runs.
#ifdef KCL_LARGE_WORK
        constexpr int workspace_factor = 64;
#else
        constexpr int workspace_factor = 4;
#endif
        if (lwork < workspace_factor * N) {
            work.resize(workspace_factor * N);
            lwork = workspace_factor * N;
        }
        zgetri_(&n, Minv.data(), &n, ipiv.data(), work.data(), &lwork, &info);
        return info == 0;
    }

    inline M3 get_Minv_blk(const std::vector<cd>& Minv, int sx, int sy) const {
        const int N = Nmat;
        M3 B;
        for (int r = 0; r < 3; ++r)
            for (int c = 0; c < 3; ++c)
                B.a[3*r + c] = Minv[(size_t)(3*sy + c) * N + (3*sx + r)];
        return B;
    }

    // Optional force-only solve. M = [mI E; O mI] in even/odd order.
    // det M = det(m^2 I - E O). If X = (m^2 I - E O)^(-1), only
    // (-X E)_{e,o} and (-O X)_{o,e} on adjacent sites enter the force.
    // The output is NOT the full inverse. All measurements use invert_M.
    bool force_blocks(std::vector<cd>& blocks, cd& logdet,
                      std::vector<int>& piv, std::vector<cd>& work) const {
        if (Ns%2 || Nt%2) return false;
        struct Edge { int even; M3 E, O; };
        std::vector<std::array<Edge,8>> edges(V/2);
        // Consecutive pairs of site indices have opposite parity for even Ns.
        const int n = Nmat/2;
        std::vector<cd> X(size_t(n)*n);
        for (int i=0; i<n; ++i) X[size_t(i)*n+i] = mq*mq;
        for (int y=0; y<V; ++y) {
            if (!((coords[4*y]+coords[4*y+1]+coords[4*y+2]+coords[4*y+3]) & 1)) continue;
            auto& links = edges[y/2];
            for (int d=0; d<4; ++d) {
                const int f=4*y+d, b=4*nbr_m[f]+d;
                const double p = 0.5*(d==0 ? std::exp(mu) : 1.0);
                const double m = -0.5*(d==0 ? std::exp(-mu) : 1.0);
                links[2*d]   = {nbr_p[f], cd(m*eta[f])*inv(U[f]), cd(p*eta[f])*U[f]};
                links[2*d+1] = {nbr_m[f], cd(p*eta[b])*U[b], cd(m*eta[b])*inv(U[b])};
            }
            // Sum both paths even if a direction has extent two.
            for (const Edge& a: links) for (const Edge& b: links) {
                const M3 v = a.E * b.O;
                for (int r=0; r<3; ++r) for (int c=0; c<3; ++c)
                    X[size_t(3*(b.even/2)+c)*n + 3*(a.even/2)+r] -= v.a[3*r+c];
            }
        }
        if (!invert_dense(n,X,logdet,piv,work)) return false;
        blocks.assign(size_t(Nmat)*Nmat,0.0);
        auto take = [&](int x, int z) {
            M3 m;
            for (int r=0; r<3; ++r) for (int c=0; c<3; ++c)
                m.a[3*r+c] = X[size_t(3*(z/2)+c)*n + 3*(x/2)+r];
            return m;
        };
        for (int y=0; y<V; ++y) {
            if (!((coords[4*y]+coords[4*y+1]+coords[4*y+2]+coords[4*y+3]) & 1)) continue;
            const auto& links = edges[y/2];
            for (const Edge& a: links) {
                M3 eo{}, oe{};
                for (const Edge& b: links) {
                    eo = eo - take(a.even,b.even)*b.E;
                    oe = oe - b.O*take(b.even,a.even);
                }
                for (int r=0; r<3; ++r) for (int c=0; c<3; ++c) {
                    blocks[size_t(3*y+c)*Nmat + 3*a.even+r] = eo.a[3*r+c];
                    blocks[size_t(3*a.even+c)*Nmat + 3*y+r] = oe.a[3*r+c];
                }
            }
        }
        return true;
    }

    // Gauge drift: K^G_{x,mu,a} = -D_{x,mu,a} S_g = (beta/6) i Tr(t^a (W - Wtilde))
    // Check: D_a Tr(W) = i Tr(t^a W), D_a Tr(Wtilde) = -i Tr(t^a Wtilde)
    // S_g has -(beta/6)(Tr W + Tr Wtilde), so -D_a S_g = +(beta/6) i Tr(t^a (W - Wtilde)).
    void gauge_drift_and_W(int x, int mu_, cd Kg[8], M3& W, M3& Wtilde) const {
        M3 Sigma, Sinv_sum;
        staples_and_W(x, mu_, Sigma, Sinv_sum, W, Wtilde);
        M3 D = W - Wtilde;
        cd coef = I * (beta / 6.0);
        for (int a = 0; a < 8; ++a) Kg[a] = coef * tr(ALG.T[a] * D);
    }

    // Fermion drift (N_f=4): K^F_{x,mu,a} = Tr(M^-1 D_{x,mu,a} M)
    // M_{x, x+mu} = fp U_{x,mu} => D_a M_{x,x+mu} = i fp t^a U_{x,mu}
    // M_{x+mu, x} = fm U_{x,mu}^-1 => D_a M_{x+mu,x} = -i fm U_{x,mu}^-1 t^a
    // Both hops use eta[4*x+mu_], including the antiperiodic sign of the link.
    void fermion_drift_link(const std::vector<cd>& Minv, int x, int mu_, cd Kf[8]) const {
        int xp = nbr_p[4*x+mu_];
        double fp = 0.5 * eta[4*x+mu_] * ((mu_ == 0) ? std::exp(mu) : 1.0);
        double fm = -0.5 * eta[4*x+mu_] * ((mu_ == 0) ? std::exp(-mu) : 1.0);
        // Contribution: Tr(Minv_{xp,x} * i fp t^a U) + Tr(Minv_{x,xp} * (-i fm) U^-1 t^a)
        //             = i Tr( t^a [ fp U Minv_{xp,x} - fm Minv_{x,xp} U^-1 ] )
        M3 A = cd(fp) * (U[4*x+mu_] * get_Minv_blk(Minv, xp, x))
             - cd(fm) * (get_Minv_blk(Minv, x, xp) * inv(U[4*x+mu_]));
        for (int a = 0; a < 8; ++a) Kf[a] = I * tr(ALG.T[a] * A);
    }

    // Also compute local chiral condensate, quark number density, and their link derivatives D_{x,mu,a} O!
    // O_pbp = (1/V) Tr(Minv)
    // O_nq  = (1/V) Tr(Minv * dM/dmu)
    void ferm_observables(const std::vector<cd>& Minv, cd& pbp, cd& nq) const {
        cd s1 = 0.0, s2 = 0.0;
        double ep = std::exp(mu), em = std::exp(-mu);
        for (int x = 0; x < V; ++x) {
            s1 += tr(get_Minv_blk(Minv, x, x));
            int xp = nbr_p[4*x+0];
            double fp = 0.5 * eta[4*x+0] * ep;
            double fm = -0.5 * eta[4*x+0] * em;
            // d/dmu M_{x,xp} = +fp U, d/dmu M_{xp,x} = -fm U^-1
            s2 += cd(fp) * tr(get_Minv_blk(Minv, xp, x) * U[4*x+0])
                - cd(fm) * tr(get_Minv_blk(Minv, x, xp) * inv(U[4*x+0]));
        }
        pbp = s1 / double(V);
        nq = s2 / double(V);
    }
};

// ============================================================
// Holomorphic Gauge-Covariant Kernel Evaluation (with exact Ito div K)
// ============================================================
static inline void eval_kernel_link(const Lattice& lat, const KernelParams& kp,
                                    const M3& W, const M3& Wtilde,
                                    const M3& P, const M3& Pinv,
                                    const M3* Gx, // optional (M^-1)_{x,x} for ferm_reg
                                    int mu_, KernelLocal& out) {
    // Base holomorphic scalar h0[U]
    cd phase_base = (mu_ == 0) ? std::exp(I * kp.phi0) : std::exp(I * kp.phis);
    if (kp.type == KernelType::NONE) {
        out.H = m8_eye();
        out.K = m8_eye();
        for (int a = 0; a < 8; ++a) out.divK[a] = 0.0;
        out.h0 = 1.0;
        out.is_scalar = true;
        return;
    }
    if (kp.type == KernelType::PHASE) {
        cd Kval = phase_base * phase_base;
        out.H = {}; out.K = {};
        for (int i = 0; i < 8; ++i) {
            out.H[8*i+i] = phase_base;
            out.K[8*i+i] = Kval;
            out.divK[i] = 0.0;
        }
        out.h0 = phase_base;
        out.is_scalar = true;
        return;
    }

    cd dW = tr(W) / 18.0 - 1.0;
    cd dWt = tr(Wtilde) / 18.0 - 1.0;
    cd dP = (mu_ == 0) ? (tr(P) / 3.0 - 1.0) : cd(0.0);
    cd dPi = (mu_ == 0) ? (tr(Pinv) / 3.0 - 1.0) : cd(0.0);

    cd h0 = phase_base + kp.c1 * dW + kp.c2 * dWt + kp.c3 * dP + kp.c4 * dPi + kp.w_reg;

    // Exact D_{x,mu,b} h0:
    // D_b Tr(W) = i Tr(t^b W), D_b Tr(Wtilde) = -i Tr(t^b Wtilde)
    // D_b Tr(P) = i Tr(t^b P) (since P starts with U_{x,0}!), D_b Tr(P^-1) = -i Tr(t^b P^-1)
    cd Dh0[8];
    for (int b = 0; b < 8; ++b) {
        cd g = (kp.c1 / 18.0) * (I * tr(ALG.T[b] * W))
             + (kp.c2 / 18.0) * (-I * tr(ALG.T[b] * Wtilde));
        if (mu_ == 0) {
            g += (kp.c3 / 3.0) * (I * tr(ALG.T[b] * P))
               + (kp.c4 / 3.0) * (-I * tr(ALG.T[b] * Pinv));
        }
        Dh0[b] = g;
    }

    if (kp.type == KernelType::SCALAR) {
        cd Kval = h0 * h0;
        out.H = {}; out.K = {};
        for (int i = 0; i < 8; ++i) {
            out.H[8*i+i] = h0;
            out.K[8*i+i] = Kval;
            out.divK[i] = 2.0 * h0 * Dh0[i];
        }
        out.h0 = h0;
        out.is_scalar = true;
        return;
    }

    if (kp.type == KernelType::FERM_REG) {
        // Diagnostic meromorphic local kernel: h0_eff = h0 / (1 + freg * (Tr(G_x)/3))
        // Note: G_x = (M^-1)_{x,x} transforms g_x G_x g_x^-1, so Tr(G_x) is gauge-invariant!
        // D_b G_x = - (M^-1)_{x, x+mu} (i fp t^b U) (M^-1)_{x,x} ... handled in caller if used.
        // Here we only allow calling FERM_REG with precomputed Dh0 when needed; fallback handled separately.
        cd denom = 1.0 + kp.freg * (Gx ? (tr(*Gx) / 3.0) : cd(0.0));
        cd he = h0 / denom;
        out.H = {}; out.K = {};
        for (int i = 0; i < 8; ++i) {
            out.H[8*i+i] = he;
            out.K[8*i+i] = he * he;
            out.divK[i] = 2.0 * he * Dh0[i] / denom; // fermion deriv added in caller!
        }
        out.h0 = he;
        out.is_scalar = true;
        return;
    }

    // ADJOINT-COVARIANT COLOR-MATRIX KERNEL:
    // Q = (W - Wtilde)/(2i) - traceless,  Pmat = (W + Wtilde) - traceless
    // H^{ab} = h0 delta^{ab} + ad d^{abc} Q^c + af i f^{abc} Q^c + bd d^{abc} Pmat^c
    M3 Q = (cd(0.0, -0.5)) * (W - Wtilde);
    M3 Pm = W + Wtilde;
    cd Qc[8], Pc[8];
    ALG.proj_t(Q, Qc);   // 2 Tr(t^c Q) automatically drops trace!
    ALG.proj_t(Pm, Pc);

    M8 H; H.fill(0.0);
    for (int a = 0; a < 8; ++a) {
        H[8*a+a] = h0;
        for (int b = 0; b < 8; ++b) {
            cd s = 0.0;
            for (int c = 0; c < 8; ++c) {
                s += (kp.ad * ALG.d[a][b][c] + kp.af * I * ALG.f[a][b][c]) * Qc[c]
                   + (kp.bd * ALG.d[a][b][c]) * Pc[c];
            }
            H[8*a+b] += s;
        }
    }
    M8 K = m8_mulT(H, H); // exact symmetric K = H H^T

    // Exact derivatives D_b Q^c and D_b P^c:
    // D_b W = i t^b W,  D_b Wtilde = -i Wtilde t^b
    // D_b Q = (1/2)(t^b W + Wtilde t^b) => D_b Qc = Tr(t^c (t^b W + Wtilde t^b))
    // D_b Pm = i(t^b W - Wtilde t^b)    => D_b Pc = 2i Tr(t^c (t^b W - Wtilde t^b))
    cd DQc[8][8], DPc[8][8]; // [b][c]
    for (int b = 0; b < 8; ++b) {
        M3 tW = ALG.T[b] * W;
        M3 Wtt = Wtilde * ALG.T[b];
        M3 dQm = tW + Wtt;
        M3 dPm = tW - Wtt;
        for (int c = 0; c < 8; ++c) {
            DQc[b][c] = tr(ALG.T[c] * dQm);
            DPc[b][c] = (2.0 * I) * tr(ALG.T[c] * dPm);
        }
    }

    // Use product rule: D_b K^{ab} = sum_e [ (D_b H^{ae}) H^{be} + H^{ae} (D_b H^{be}) ]
    // First precompute sum_b D_b H^{be} (divergence of H^T) and D_b H^{ae}
    cd divH_col[8];
    for (int e = 0; e < 8; ++e) divH_col[e] = 0.0;

    cd divK[8];
    for (int a = 0; a < 8; ++a) divK[a] = 0.0;

    // Temporary: for each b,e compute DH_b[a][e] on the fly (only 512 ops, super fast)
    for (int b = 0; b < 8; ++b) {
        // Build DH_b[a][e] = Dh0[b] delta_{ae} + sum_c (ad d_{aec} + af i f_{aec}) DQc[b][c] + bd d_{aec} DPc[b][c]
        // Compute S_c = ad DQc[b][c] + bd DPc[b][c], F_c = af i DQc[b][c]
        cd Sc[8], Fc[8];
        for (int c = 0; c < 8; ++c) {
            Sc[c] = kp.ad * DQc[b][c] + kp.bd * DPc[b][c];
            Fc[c] = kp.af * I * DQc[b][c];
        }
        for (int e = 0; e < 8; ++e) {
            cd dh_be = (b == e) ? Dh0[b] : cd(0.0);
            for (int c = 0; c < 8; ++c)
                dh_be += ALG.d[b][e][c] * Sc[c] + ALG.f[b][e][c] * Fc[c];
            divH_col[e] += dh_be;

            cd Hbe = H[8*b+e];
            for (int a = 0; a < 8; ++a) {
                cd dh_ae = (a == e) ? Dh0[b] : cd(0.0);
                for (int c = 0; c < 8; ++c)
                    dh_ae += ALG.d[a][e][c] * Sc[c] + ALG.f[a][e][c] * Fc[c];
                divK[a] += dh_ae * Hbe;
            }
        }
    }
    for (int a = 0; a < 8; ++a)
        for (int e = 0; e < 8; ++e)
            divK[a] += H[8*a+e] * divH_col[e];

    out.H = H;
    out.K = K;
    for (int a = 0; a < 8; ++a) out.divK[a] = divK[a];
    out.h0 = h0;
    out.is_scalar = false;
}

// Compute effective drift, noise kernel H, K, divK at all links, plus fermion observables.
struct StepData {
    std::vector<KernelLocal> kl; // 4*V
    std::vector<cd> Kraw;        // 4*V*8: -D S = K^G + K^F
    std::vector<cd> Keff;        // 4*V*8: -K D S + div K
    cd Pavg, Pinv_avg, Pol_avg, Polinv_avg, pbp, nq, logdet, Sg;
    double unit_norm;
    double N_raw_max, N_kern_max;
    std::vector<cd> Minv;
    bool ok;
};

static bool eval_all(const Lattice& lat, const KernelParams& kp, StepData& sd,
                     bool need_obs = true) {
    const int L = 4 * lat.V;
    sd.kl.resize(L);
    sd.Kraw.resize(8 * L);
    sd.Keff.resize(8 * L);
    std::vector<int> ipiv;
    std::vector<cd> work;
    const bool reduced = lat.force_schur && !need_obs && kp.type != KernelType::FERM_REG;
    sd.ok = reduced ? lat.force_blocks(sd.Minv, sd.logdet, ipiv, work)
                    : lat.invert_M(sd.Minv, sd.logdet, ipiv, work);
    if (!sd.ok) return false;

    const bool need_poly = (kp.c3 != cd(0.0) || kp.c4 != cd(0.0));
    double nrm_raw = 0.0, nrm_kern = 0.0;
    double ep = std::exp(lat.mu), em = std::exp(-lat.mu);

    for (int x = 0; x < lat.V; ++x) {
        M3 Px, Pxi, Gx;
        if (need_poly) lat.polyakov_at(x, Px, Pxi);
        else { Px = M3::eye(); Pxi = M3::eye(); }
        bool has_G = (kp.type == KernelType::FERM_REG);
        if (has_G) Gx = lat.get_Minv_blk(sd.Minv, x, x);

        for (int mu_ = 0; mu_ < 4; ++mu_) {
            int l = 4 * x + mu_;
            cd Kg[8], Kf[8];
            M3 W, Wt;
            lat.gauge_drift_and_W(x, mu_, Kg, W, Wt);
            lat.fermion_drift_link(sd.Minv, x, mu_, Kf);
            for (int a = 0; a < 8; ++a) sd.Kraw[8*l + a] = Kg[a] + Kf[a];

            eval_kernel_link(lat, kp, W, Wt, Px, Pxi, has_G ? &Gx : nullptr, mu_, sd.kl[l]);

            // Extra fermion-derivative Ito term for meromorphic FERM_REG diagnostic kernel
            if (kp.type == KernelType::FERM_REG && kp.freg != cd(0.0)) {
                cd denom = 1.0 + kp.freg * (tr(Gx) / 3.0);
                // D_b Tr((M^-1)_{x,x}) = - Tr( (M^-1)_{x,x} D_b M_{x,xp} (M^-1)_{xp,x}
                //                            + (M^-1)_{x,xp} D_b M_{xp,x} (M^-1)_{x,x} )
                int xp = lat.nbr_p[4*x+mu_];
                double fp = 0.5 * lat.eta[4*x+mu_] * ((mu_ == 0) ? ep : 1.0);
                double fm = -0.5 * lat.eta[4*x+mu_] * ((mu_ == 0) ? em : 1.0);
                M3 Gxx = Gx;
                M3 Gxpx = lat.get_Minv_blk(sd.Minv, xp, x);
                M3 Gxxp = lat.get_Minv_blk(sd.Minv, x, xp);
                cd he = sd.kl[l].h0;
                cd ratio = -he * kp.freg / (3.0 * denom);
                M3 Mblk = cd(fp) * (lat.U[l] * Gxpx * Gxx) - cd(fm) * (Gxx * Gxxp * inv(lat.U[l]));
                for (int b = 0; b < 8; ++b) {
                    cd dTrG = -I * tr(ALG.T[b] * Mblk);
                    sd.kl[l].divK[b] += 2.0 * he * ratio * dTrG;
                }
            }

            const KernelLocal& kl = sd.kl[l];
            double lr = 0.0, lk = 0.0;
            for (int a = 0; a < 8; ++a) {
                cd kr = sd.Kraw[8*l + a];
                lr += std::abs(kr.real()) + std::abs(kr.imag());
                cd ke = kl.divK[a];
                if (kl.is_scalar) ke += kl.K[8*a+a] * kr;
                else {
                    for (int b = 0; b < 8; ++b) ke += kl.K[8*a+b] * sd.Kraw[8*l + b];
                }
                sd.Keff[8*l + a] = ke;
                lk += std::abs(ke.real()) + std::abs(ke.imag());
            }
            if (lr > nrm_raw) nrm_raw = lr;
            if (lk > nrm_kern) nrm_kern = lk;
        }
    }
    sd.N_raw_max = nrm_raw;
    sd.N_kern_max = nrm_kern;
    if (need_obs) {
        lat.plaquettes(sd.Pavg, sd.Pinv_avg);
        lat.polyakov_avg(sd.Pol_avg, sd.Polinv_avg);
        lat.ferm_observables(sd.Minv, sd.pbp, sd.nq);
        sd.Sg = lat.gauge_action();
        sd.unit_norm = lat.unitarity_norm();
    }
    return true;
}

// ============================================================
// Exact L_K O and L_1 O (for Boundary Terms & Schwinger-Dyson Identities)
// ============================================================
// Computes exact sum_{X,a,b} [ Keff_{Xa} D_{Xa} O + K_{Xa,Xb} D_{Xb} D_{Xa} O ]
// for O in { Pavg, Pinv_avg, Pol_avg, pbp, nq }.
// Note: second derivatives D_{Xb} D_{Xa} use exact link-local analytic formulas
// (exact for P, Pinv, Pol, AND exact for pbp, nq using M^-1!).
struct DiagValues {
    cd LK_P, L1_P;
    cd LK_Pinv, L1_Pinv;
    cd LK_Pol, L1_Pol;
    cd LK_pbp, L1_pbp;
    cd LK_nq, L1_nq;
    cd LK_P2, L1_P2; // Tr(U_P)^2-like observable Pavg^2 tests nonlinear DSE!
};

static DiagValues compute_diagnostics(const Lattice& lat, const StepData& sd) {
    DiagValues dv{};
    const double normP = 1.0 / (18.0 * lat.V);
    const double Vs = double(lat.Ns * lat.Ns * lat.Ns);
    const double normPol = 1.0 / (3.0 * Vs);
    const double ep = std::exp(lat.mu), em = std::exp(-lat.mu);

    // 1. Plaquette & inverse plaquette (linear in single link U_{x,mu})
    cd d1_P = 0.0, d2K_P = 0.0, d21_P = 0.0, d1K_P = 0.0;
    cd d1_Pi = 0.0, d2K_Pi = 0.0, d21_Pi = 0.0, d1K_Pi = 0.0;

    // For Pavg^2: L(P^2) = 2 P L(P) + 2 sum_{l,a,b} K_l^{ab} (D_{la} P)(D_{lb} P)
    cd grad_P_sq_K = 0.0, grad_P_sq_1 = 0.0;

    // Oriented staple sums matching Pavg = sum_{mu<nu} Tr(U_{x,mu} U_{x+mu,nu} U_{x+nu,mu}^-1 U_{x,nu}^-1)
    // U_{x,mu} enters positively in: Sf (nu>mu) and Sb (nu<mu) -> Wp
    // U_{x,mu}^-1 enters positively in: Sb^-1 (nu>mu) and Sf^-1 (nu<mu) -> Wtm
    // (For Pinv_avg: Wm uses Sb (nu>mu) + Sf (nu<mu), Wtp uses Sf^-1 (nu>mu) + Sb^-1 (nu<mu))
    auto oriented_W = [&](int x, int mu_, M3& Wp, M3& Wtm, M3& Wm, M3& Wtp) {
        M3 Sp, Sm, Sitm, Sitp;
        Sp.zero(); Sm.zero(); Sitm.zero(); Sitp.zero();
        int xp = lat.nbr_p[4*x+mu_];
        for (int nu = 0; nu < 4; ++nu) {
            if (nu == mu_) continue;
            int x_nu = lat.nbr_p[4*x+nu];
            int x_mnu = lat.nbr_m[4*x+nu];
            int xp_mnu = lat.nbr_m[4*xp+nu];
            M3 Sf = lat.U[4*xp+nu] * inv(lat.U[4*x_nu+mu_]) * inv(lat.U[4*x+nu]);
            M3 Sb = inv(lat.U[4*xp_mnu+nu]) * inv(lat.U[4*x_mnu+mu_]) * lat.U[4*x_mnu+nu];
            if (nu > mu_) {
                Sp = Sp + Sf;  Sitp = Sitp + inv(Sf);
                Sm = Sm + Sb;  Sitm = Sitm + inv(Sb);
            } else {
                Sp = Sp + Sb;  Sitp = Sitp + inv(Sb);
                Sm = Sm + Sf;  Sitm = Sitm + inv(Sf);
            }
        }
        M3 Ux = lat.U[4*x+mu_], Uxi = inv(Ux);
        Wp = Ux * Sp;  Wtm = Sitm * Uxi;
        Wm = Ux * Sm;  Wtp = Sitp * Uxi;
    };

    for (int x = 0; x < lat.V; ++x) {
        for (int mu_ = 0; mu_ < 4; ++mu_) {
            int l = 4 * x + mu_;
            M3 Wp, Wtm, Wm, Wtp;
            oriented_W(x, mu_, Wp, Wtm, Wm, Wtp);
            const KernelLocal& kl = sd.kl[l];
            // D_a Pavg = normP * i Tr(t^a (Wp - Wtm))
            // D_a Pinv_avg = normP * i Tr(t^a (Wm - Wtp))
            M3 D1P = Wp - Wtm, D2P = Wp + Wtm;
            M3 D1Pi = Wm - Wtp, D2Pi = Wm + Wtp;
            cd gP[8], gPi[8];
            for (int a = 0; a < 8; ++a) {
                gP[a]  = (normP * I) * tr(ALG.T[a] * D1P);
                gPi[a] = (normP * I) * tr(ALG.T[a] * D1Pi);
                d1K_P  += sd.Keff[8*l+a] * gP[a];
                d1_P   += sd.Kraw[8*l+a] * gP[a];
                d1K_Pi += sd.Keff[8*l+a] * gPi[a];
                d1_Pi  += sd.Kraw[8*l+a] * gPi[a];
            }
            // Symmetric 2nd deriv: D_b D_a Tr(Wp + Wtm) = -0.5 Tr({t^a,t^b} (Wp + Wtm))
            cd trD2P = tr(D2P), trD2Pi = tr(D2Pi);
            cd D2Pc[8], D2Pic[8];
            ALG.proj_t(D2P, D2Pc);
            ALG.proj_t(D2Pi, D2Pic);
            cd trK = 0.0;
            for (int a = 0; a < 8; ++a) trK += kl.K[8*a+a];
            d21_P  += -normP * (8.0 / 6.0) * trD2P;
            d21_Pi += -normP * (8.0 / 6.0) * trD2Pi;
            d2K_P  += -normP * (1.0 / 6.0) * trK * trD2P;
            d2K_Pi += -normP * (1.0 / 6.0) * trK * trD2Pi;
            if (!kl.is_scalar) {
                for (int a = 0; a < 8; ++a)
                    for (int b = 0; b < 8; ++b) {
                        cd sym = 0.0, symt = 0.0;
                        for (int c = 0; c < 8; ++c) {
                            sym  += ALG.d[a][b][c] * D2Pc[c];
                            symt += ALG.d[a][b][c] * D2Pic[c];
                        }
                        d2K_P  += -normP * 0.25 * kl.K[8*a+b] * sym;
                        d2K_Pi += -normP * 0.25 * kl.K[8*a+b] * symt;
                    }
            }
            for (int a = 0; a < 8; ++a) {
                grad_P_sq_1 += gP[a] * gP[a];
                if (kl.is_scalar) grad_P_sq_K += kl.K[8*a+a] * gP[a] * gP[a];
                else {
                    for (int b = 0; b < 8; ++b)
                        grad_P_sq_K += kl.K[8*a+b] * gP[a] * gP[b];
                }
            }
        }
    }
    dv.LK_P = d1K_P + d2K_P;
    dv.L1_P = d1_P + d21_P;
    dv.LK_Pinv = d1K_Pi + d2K_Pi;
    dv.L1_Pinv = d1_Pi + d21_Pi;
    dv.LK_P2 = 2.0 * sd.Pavg * dv.LK_P + 2.0 * grad_P_sq_K;
    dv.L1_P2 = 2.0 * sd.Pavg * dv.L1_P + 2.0 * grad_P_sq_1;

    // 2. Polyakov loop (only temporal links mu=0 enter, each once!)
    cd d1K_Pol = 0.0, d1_Pol = 0.0, d2K_Pol = 0.0, d21_Pol = 0.0;
    for (int x = 0; x < lat.V; ++x) {
        int l = 4 * x + 0;
        M3 P, Pi;
        lat.polyakov_at(x, P, Pi);
        cd trP = tr(P);
        cd Pc[8];
        ALG.proj_t(P, Pc);
        const KernelLocal& kl = sd.kl[l];
        cd trK = 0.0;
        for (int a = 0; a < 8; ++a) {
            cd g = (normPol * I) * tr(ALG.T[a] * P);
            d1K_Pol += sd.Keff[8*l+a] * g;
            d1_Pol  += sd.Kraw[8*l+a] * g;
            trK += kl.K[8*a+a];
        }
        d21_Pol += -normPol * (8.0 / 6.0) * trP;
        d2K_Pol += -normPol * (1.0 / 6.0) * trK * trP;
        if (!kl.is_scalar) {
            for (int a = 0; a < 8; ++a)
                for (int b = 0; b < 8; ++b) {
                    cd sym = 0.0;
                    for (int c = 0; c < 8; ++c) sym += ALG.d[a][b][c] * Pc[c];
                    d2K_Pol += -normPol * 0.25 * kl.K[8*a+b] * sym;
                }
        }
    }
    dv.LK_Pol = d1K_Pol + d2K_Pol;
    dv.L1_Pol = d1_Pol + d21_Pol;

    // 3. Chiral condensate pbp = (1/V) Tr(M^-1) and quark density nq = (1/V) Tr(M^-1 dM/dmu)
    // Link-local exact 1st & 2nd derivatives!
    // Let A = D_a M (nonzero only on blocks (x,xp) and (xp,x)) and B = D_b M, C = 0.5(D_b D_a + D_a D_b) M.
    // D_a Tr(M^-1) = -Tr(M^-2 A)  [Wait: compute M^-2 once per config! Only O(N^2.3) or simple N^3 once per step!]
    // D_b D_a Tr(M^-1) = Tr(M^-2 B M^-1 A + M^-2 A M^-1 B - M^-2 C)
    // Let R = M^-1 dM/dmu M^-1 so nq = (1/V) Tr(M^-1 dM/dmu)
    // D_a nq = (1/V) Tr( M^-1 (D_a dM/dmu) - R A )
    // D_b D_a nq = (1/V) Tr( M^-1 (D_b D_a dM/dmu) - M^-1 B M^-1 (D_a dM/dmu) - M^-1 A M^-1 (D_b dM/dmu)
    //                        + R B M^-1 A + R A M^-1 B - R C )
    // Note: ALL terms involve ONLY 3x3 blocks of M^-1, M^-2, and R at (x,x),(x,xp),(xp,x),(xp,xp)!
    const int N = lat.Nmat;
    // Compute M^-2 (only small N=768, takes ~15ms on 1 core!) - wait: to stay fast, we compute column-by-column
    // only the 4*V block products? Wait: M^-2_{xp,x} needs full row xp * col x (3*3*N ops per link = 36*V*N ops = 7M ops -> 2ms!!).
    // Even faster than full matrix multiply! Same for R = M^-1 (dM/dmu) M^-1!
    // Let's compute Y = (dM/dmu) * M^-1 sparsely (O(V*N) = 0.5ms!), then R_{u,v} = (M^-1 Y)_{u,v} only on needed blocks (u,v) in {(x,x),(x,xp),(xp,x),(xp,xp)}!
    auto dot33 = [&](const cd* G, int r0, int c0_mode, const cd* H, int r1, int c1) -> M3 {
        // computes sum_{k=0}^{N-1} G_{r0+i, k} * H_{k, c1+j}  (col-major G and H)
        M3 out; out.zero();
        for (int k = 0; k < N; ++k) {
            cd g0 = G[(size_t)k*N + r0], g1 = G[(size_t)k*N + r0+1], g2 = G[(size_t)k*N + r0+2];
            const cd* hk = &H[(size_t)c1*N + k];
            cd h0 = hk[0], h1 = hk[N], h2 = hk[2*N];
            out.a[0] += g0*h0; out.a[1] += g0*h1; out.a[2] += g0*h2;
            out.a[3] += g1*h0; out.a[4] += g1*h1; out.a[5] += g1*h2;
            out.a[6] += g2*h0; out.a[7] += g2*h1; out.a[8] += g2*h2;
        }
        (void)c0_mode;
        return out;
    };
    // Build Y = (dM/dmu) * Minv (column-major N x N)
    std::vector<cd> Y((size_t)N * N, cd(0.0));
    for (int x = 0; x < lat.V; ++x) {
        int xp = lat.nbr_p[4*x+0];
        double fp = 0.5 * lat.eta[4*x+0] * ep;
        double fm = -0.5 * lat.eta[4*x+0] * em;
        const M3 Up = cd(fp) * lat.U[4*x+0];
        const M3 Um = cd(-fm) * inv(lat.U[4*x+0]);
        for (int col = 0; col < N; ++col) {
            const cd* v_xp = &sd.Minv[(size_t)col*N + 3*xp];
            const cd* v_x  = &sd.Minv[(size_t)col*N + 3*x];
            cd* y_x  = &Y[(size_t)col*N + 3*x];
            cd* y_xp = &Y[(size_t)col*N + 3*xp];
            for (int r = 0; r < 3; ++r) {
                y_x[r]  += Up.a[3*r]*v_xp[0] + Up.a[3*r+1]*v_xp[1] + Up.a[3*r+2]*v_xp[2];
                y_xp[r] += Um.a[3*r]*v_x[0]  + Um.a[3*r+1]*v_x[1]  + Um.a[3*r+2]*v_x[2];
            }
        }
    }
    cd d1K_pbp = 0.0, d1_pbp = 0.0, d2K_pbp = 0.0, d21_pbp = 0.0;
    cd d1K_nq = 0.0, d1_nq = 0.0, d2K_nq = 0.0, d21_nq = 0.0;
    double invV = 1.0 / double(lat.V);

    for (int x = 0; x < lat.V; ++x) {
        for (int mu_ = 0; mu_ < 4; ++mu_) {
            int l = 4 * x + mu_;
            int xp = lat.nbr_p[4*x+mu_];
            double fp = 0.5 * lat.eta[4*x+mu_] * ((mu_ == 0) ? ep : 1.0);
            double fm = -0.5 * lat.eta[4*x+mu_] * ((mu_ == 0) ? em : 1.0);
            M3 Ul = lat.U[l], Uli = inv(Ul);
            M3 Gxx = lat.get_Minv_blk(sd.Minv, x, x);
            M3 Gpp = lat.get_Minv_blk(sd.Minv, xp, xp);
            M3 Gxp = lat.get_Minv_blk(sd.Minv, x, xp);
            M3 Gpx = lat.get_Minv_blk(sd.Minv, xp, x);
            // Needed blocks of M^-2: (xp,x), (x,xp), (x,x), (xp,xp)
            M3 G2px = dot33(sd.Minv.data(), 3*xp, 0, sd.Minv.data(), 0, 3*x);
            M3 G2xp = dot33(sd.Minv.data(), 3*x,  0, sd.Minv.data(), 0, 3*xp);
            M3 G2xx = dot33(sd.Minv.data(), 3*x,  0, sd.Minv.data(), 0, 3*x);
            M3 G2pp = dot33(sd.Minv.data(), 3*xp, 0, sd.Minv.data(), 0, 3*xp);
            // Needed blocks of R = Minv * Y
            M3 Rpx = dot33(sd.Minv.data(), 3*xp, 0, Y.data(), 0, 3*x);
            M3 Rxp = dot33(sd.Minv.data(), 3*x,  0, Y.data(), 0, 3*xp);
            M3 Rxx = dot33(sd.Minv.data(), 3*x,  0, Y.data(), 0, 3*x);
            M3 Rpp = dot33(sd.Minv.data(), 3*xp, 0, Y.data(), 0, 3*xp);

            // For mu_=0, dM/dmu has blocks +fp Ul at (x,xp) and -fm Uli at (xp,x)
            // so D_a (dM/dmu) = i fp t^a Ul at (x,xp) and +i fm Uli t^a at (xp,x)!
            // D_b D_a (dM/dmu) = -fp t^b t^a Ul at (x,xp) and +fm Uli t^a t^b at (xp,x)!
            // Helper to accumulate Tr(M2 * A) and 2*Tr(M2 * B * G * A - 0.5*M2 * C)
            const KernelLocal& kl = sd.kl[l];
            for (int a = 0; a < 8; ++a) {
                M3 Ap = (I * fp) * (ALG.T[a] * Ul);      // (x,xp)
                M3 Am = (-I * fm) * (Uli * ALG.T[a]);    // (xp,x)
                cd g_pbp = -invV * (tr(G2px * Ap) + tr(G2xp * Am));
                d1K_pbp += sd.Keff[8*l+a] * g_pbp;
                d1_pbp  += sd.Kraw[8*l+a] * g_pbp;

                cd g_nq = -invV * (tr(Rpx * Ap) + tr(Rxp * Am));
                if (mu_ == 0) {
                    M3 dAp = Ap; // +(i fp t^a Ul)
                    M3 dAm = (I * fm) * (Uli * ALG.T[a]); // -Am
                    g_nq += invV * (tr(Gpx * dAp) + tr(Gxp * dAm));
                }
                d1K_nq += sd.Keff[8*l+a] * g_nq;
                d1_nq  += sd.Kraw[8*l+a] * g_nq;
            }
            // Second derivative: only loop b over nonzero K^{ab} (8 terms for scalar, 64 for adjoint)
            for (int a = 0; a < 8; ++a) {
                M3 Ap = (I * fp) * (ALG.T[a] * Ul);
                M3 Am = (-I * fm) * (Uli * ALG.T[a]);
                M3 dAp = Ap, dAm = (I * fm) * (Uli * ALG.T[a]);
                int b_lo = kl.is_scalar ? a : 0;
                int b_hi = kl.is_scalar ? a : 7;
                for (int b = b_lo; b <= b_hi; ++b) {
                    cd Kab = kl.K[8*a+b];
                    if (Kab == cd(0.0) && a != b) continue;
                    M3 Bp = (I * fp) * (ALG.T[b] * Ul);
                    M3 Bm = (-I * fm) * (Uli * ALG.T[b]);
                    // Symmetrized D_b D_a M:
                    M3 TaTb = ALG.T[b] * ALG.T[a] + ALG.T[a] * ALG.T[b];
                    M3 Cp = (-0.5 * fp) * (TaTb * Ul);
                    M3 Cm = (-0.5 * fm) * (Uli * TaTb);
                    M3 dCp = Cp;
                    M3 dCm = (0.5 * fm) * (Uli * TaTb);

                    // pbp: 2 Tr(M2 * B * G * A) - Tr(M2 * C)  (using K symmetric -> B*G*A + A*G*B = 2 B*G*A!)
                    // Expand block indices: (xp,x)->(x,xp)->(xp,x)->(x,xp)
                    // Tr(M2_{px} Bp G_{pp} Am + M2_{pp} Bm G_{xx} Ap + M2_{xp} Bm G_{xp} Bm? Wait!)
                    //Careful! Write matrix product (M2 * B * G * A)_{row,row}:
                    // B has (x,xp)=Bp, (xp,x)=Bm; A has (x,xp)=Ap, (xp,x)=Am.
                    // 4 terms in Tr(M2 * B * G * A):
                    //  (1) B(x,xp) * G(xp,x) * A(x,xp) * M2(xp,x)
                    //  (2) B(x,xp) * G(xp,xp) * A(xp,x) * M2(x,x)
                    //  (3) B(xp,x) * G(x,x) * A(x,xp) * M2(xp,xp)
                    //  (4) B(xp,x) * G(x,xp) * A(xp,x) * M2(x,x) -> NO, M2(x,xp)!
                    cd t_pbp = 2.0 * (
                          tr(G2px * Bp * Gpx * Ap)
                        + tr(G2xx * Bp * Gpp * Am)
                        + tr(G2pp * Bm * Gxx * Ap)
                        + tr(G2xp * Bm * Gxp * Am)
                    ) - (tr(G2px * Cp) + tr(G2xp * Cm));
                    if (a == b) d21_pbp += invV * t_pbp;
                    d2K_pbp += invV * Kab * t_pbp;

                    cd t_nq = 2.0 * (
                          tr(Rpx * Bp * Gpx * Ap)
                        + tr(Rxx * Bp * Gpp * Am)
                        + tr(Rpp * Bm * Gxx * Ap)
                        + tr(Rxp * Bm * Gxp * Am)
                    ) - (tr(Rpx * Cp) + tr(Rxp * Cm));
                    if (mu_ == 0) {
                        // + Tr(G dC) - 2 Tr(G B G dA)
                        t_nq += (tr(Gpx * dCp) + tr(Gxp * dCm))
                              - 2.0 * (
                                    tr(Gpx * Bp * Gpx * dAp)
                                  + tr(Gxx * Bp * Gpp * dAm)
                                  + tr(Gpp * Bm * Gxx * dAp)
                                  + tr(Gxp * Bm * Gxp * dAm)
                              );
                    }
                    if (a == b) d21_nq += invV * t_nq;
                    d2K_nq += invV * Kab * t_nq;
                }
            }
        }
    }
    dv.LK_pbp = d1K_pbp + d2K_pbp;
    dv.L1_pbp = d1_pbp + d21_pbp;
    dv.LK_nq = d1K_nq + d2K_nq;
    dv.L1_nq = d1_nq + d21_nq;
    return dv;
}

// ============================================================
// SL(3,C) gauge cooling uses the symmetric norm F below. N_U is monitored separately.
// ============================================================
static void gauge_cool(Lattice& lat, int sweeps, double alpha = 0.05) {
    if (sweeps <= 0) return;
    std::vector<M3> gvec(lat.V, M3::eye());
    M3 id = M3::eye();
    // Symmetric cooling functional F = sum Tr(U U^dag + U^-1 (U^-1)^dag)
    auto sym_norm = [&]() {
        double s = 0.0;
        for (const auto& Ux : lat.U) {
            M3 Ui = inv(Ux);
            s += frob2(Ux) + frob2(Ui);
        }
        return s;
    };
    for (int sw = 0; sw < sweeps; ++sw) {
        // Compute local gradient of F = sum_{x,mu} Tr(U_{x,mu} U_{x,mu}^dag + U_{x,mu}^-1 (U_{x,mu}^-1)^dag)
        // Update U_{x,mu} -> g_x U_{x,mu} g_{x+mu}^-1 with g_x = exp(-alpha * K_x^a t^a) (Hermitian!)
        double max_grad = 0.0;
        double before = sym_norm();
        for (int x = 0; x < lat.V; ++x) {
            M3 M; M.zero();
            for (int mu_ = 0; mu_ < 4; ++mu_) {
                const M3& Uf = lat.U[4*x+mu_];
                int xm = lat.nbr_m[4*x+mu_];
                const M3& Ub = lat.U[4*xm+mu_];
                M3 Ui = inv(Uf), Ubi = inv(Ub);
                M = M + (Uf * dag(Uf) - dag(Ub) * Ub) + (Ubi * dag(Ubi) - dag(Ui) * Ui);
            }
            cd kv[8];
            double gn = 0.0;
            for (int a = 0; a < 8; ++a) {
                double val = (2.0 * tr(ALG.T[a] * M)).real();
                kv[a] = cd(-alpha * val, 0.0);
                gn += val * val;
            }
            max_grad = std::max(max_grad, std::sqrt(gn));
            gvec[x] = expm_sl3(ALG.lin(kv));
        }
        double scale = 1.0;
        if (alpha * max_grad > 0.5) scale = 0.5 / (alpha * max_grad);
        if (scale < 1.0) {
            for (int x = 0; x < lat.V; ++x) {
                M3 M; M.zero();
                for (int mu_ = 0; mu_ < 4; ++mu_) {
                    const M3& Uf = lat.U[4*x+mu_];
                    int xm = lat.nbr_m[4*x+mu_];
                    const M3& Ub = lat.U[4*xm+mu_];
                    M3 Ui = inv(Uf), Ubi = inv(Ub);
                    M = M + (Uf * dag(Uf) - dag(Ub) * Ub) + (Ubi * dag(Ubi) - dag(Ui) * Ui);
                }
                cd kv[8];
                for (int a = 0; a < 8; ++a)
                    kv[a] = cd(-alpha * scale * (2.0 * tr(ALG.T[a] * M)).real(), 0.0);
                gvec[x] = expm_sl3(ALG.lin(kv));
            }
        }
        std::vector<M3> Uold = lat.U;
        lat.gauge_transform(gvec);
        double after = sym_norm();
        if (!(after <= before + 1e-13 * std::max(1.0, before))) {
            lat.U = Uold;
            alpha *= 0.5;
            if (alpha < 1e-4) break;
        }
        (void)id;
    }
}

// ============================================================
// CL updates. See solution.md section 2.4 for the limits of the two-stage scheme.
// ============================================================
static void apply_exp_update(const Lattice& base, Lattice& dst,
                             const std::vector<cd>& alpha_vec) {
    const int L = 4 * base.V;
    for (int l = 0; l < L; ++l) {
        M3 X = I * ALG.lin(&alpha_vec[8*l]);
        dst.U[l] = proj_sl3(expm_sl3(X) * base.U[l]);
    }
}

// Polynomial kernel-only evaluation at v+ and v- skips the fermion inversion.
static void eval_kernel_all(const Lattice& lat, const KernelParams& kp,
                            std::vector<KernelLocal>& kl_out) {
    const int L = 4 * lat.V;
    kl_out.resize(L);
    const bool need_poly = (kp.c3 != cd(0.0) || kp.c4 != cd(0.0));
    for (int x = 0; x < lat.V; ++x) {
        M3 Px, Pxi;
        if (need_poly) lat.polyakov_at(x, Px, Pxi);
        else { Px = M3::eye(); Pxi = M3::eye(); }
        for (int mu_ = 0; mu_ < 4; ++mu_) {
            int l = 4 * x + mu_;
            M3 Sigma, Sinv_sum, W, Wt;
            lat.staples_and_W(x, mu_, Sigma, Sinv_sum, W, Wt);
            eval_kernel_link(lat, kp, W, Wt, Px, Pxi, nullptr, mu_, kl_out[l]);
        }
    }
}

static bool cl_step_em(Lattice& lat, const KernelParams& kp, double eps,
                       std::mt19937_64& rng, StepData& sd_out, bool reuse_sd) {
    if (!reuse_sd && !eval_all(lat, kp, sd_out, false)) return false;
    std::normal_distribution<double> nd(0.0, 1.0);
    const int L = 4 * lat.V;
    const double sq = std::sqrt(2.0 * eps); // <eta eta> = 2 delta
    std::vector<cd> alp(8 * L);
    for (int l = 0; l < L; ++l) {
        double eta[8];
        for (int b = 0; b < 8; ++b) eta[b] = nd(rng);
        const KernelLocal& kl = sd_out.kl[l];
        for (int a = 0; a < 8; ++a) {
            cd ns = 0.0;
            if (kl.is_scalar) ns = kl.h0 * eta[a];
            else for (int b = 0; b < 8; ++b) ns += kl.H[8*a+b] * eta[b];
            alp[8*l + a] = eps * sd_out.Keff[8*l + a] + sq * ns;
        }
    }
    apply_exp_update(lat, lat, alp);
    return true;
}

// Two stages with state-dependent matrix H[U]. No off-diagonal iterated integrals.
// Legacy mode is for replay of the archive only. It fixes scalar signs to +1.
static bool cl_step_rk2(Lattice& lat, const KernelParams& kp, double eps,
                        std::mt19937_64& rng, StepData& sd_out, bool reuse_sd,
                        bool legacy = false) {
    if (!reuse_sd && !eval_all(lat, kp, sd_out, false)) return false;
    std::normal_distribution<double> nd(0.0, 1.0);
    const int L = 4 * lat.V;
    const double sq2 = std::sqrt(2.0 * eps);
    std::vector<double> z(8 * L), rad(8 * L);
    std::vector<cd> alp_v(8 * L), alp_p(8 * L), alp_m(8 * L);

    // Each noise index (link, color) needs its own auxiliary sign. For
    // constant H the signed stages are unused, so preserve that RNG stream.
    const bool use_signs = kp.type == KernelType::ADJOINT ||
        (!legacy && (kp.type == KernelType::SCALAR || kp.type == KernelType::FERM_REG));
    for (int l = 0; l < L; ++l) {
        const KernelLocal& kl = sd_out.kl[l];
        for (int b = 0; b < 8; ++b) {
            z[8*l+b] = nd(rng);
            rad[8*l+b] = use_signs ? ((rng() & 1ULL) ? 1.0 : -1.0) : 1.0;
        }
        for (int a = 0; a < 8; ++a) {
            cd nz = 0.0, ns = 0.0;
            if (kl.is_scalar) { nz = kl.h0 * z[8*l+a]; ns = kl.h0 * rad[8*l+a]; }
            else for (int b = 0; b < 8; ++b) {
                nz += kl.H[8*a+b] * z[8*l+b];
                ns += kl.H[8*a+b] * rad[8*l+b];
            }
            cd drift = eps * sd_out.Keff[8*l + a];
            alp_v[8*l+a] = drift + sq2 * nz;
            alp_p[8*l+a] = drift + sq2 * ns;
            alp_m[8*l+a] = drift - sq2 * ns;
        }
    }

    Lattice tmp = lat;
    StepData sdv;
    apply_exp_update(lat, tmp, alp_v);
    if (!eval_all(tmp, kp, sdv, false)) return false;

    if (kp.type == KernelType::NONE || kp.type == KernelType::PHASE) {
        std::vector<cd> alp(8 * L);
        for (int l = 0; l < L; ++l) {
            const KernelLocal& kl = sd_out.kl[l];
            for (int a = 0; a < 8; ++a) {
                alp[8*l+a] = 0.5 * eps * (sd_out.Keff[8*l+a] + sdv.Keff[8*l+a])
                           + sq2 * kl.h0 * z[8*l+a];
            }
        }
        apply_exp_update(lat, lat, alp);
        return true;
    }

    std::vector<KernelLocal> klp_vec, klm_vec;
    if (kp.type == KernelType::FERM_REG) {
        StepData sdp, sdm;
        apply_exp_update(lat, tmp, alp_p);
        if (!eval_all(tmp, kp, sdp, false)) return false;
        apply_exp_update(lat, tmp, alp_m);
        if (!eval_all(tmp, kp, sdm, false)) return false;
        klp_vec = std::move(sdp.kl);
        klm_vec = std::move(sdm.kl);
    } else {
        apply_exp_update(lat, tmp, alp_p);
        eval_kernel_all(tmp, kp, klp_vec);
        apply_exp_update(lat, tmp, alp_m);
        eval_kernel_all(tmp, kp, klm_vec);
    }

    std::vector<cd> alp(8 * L);
    for (int l = 0; l < L; ++l) {
        const KernelLocal& kl0 = sd_out.kl[l];
        const KernelLocal& klp = klp_vec[l];
        const KernelLocal& klm = klm_vec[l];
        for (int a = 0; a < 8; ++a) {
            cd drift = 0.5 * eps * (sd_out.Keff[8*l+a] + sdv.Keff[8*l+a]);
            cd diff_z = 0.0, mil = 0.0;
            if (kl0.is_scalar) {
                diff_z = 0.25 * (klp.h0 + klm.h0 + 2.0 * kl0.h0) * sq2 * z[8*l+a];
                // The same s_{la} used to form v^+ and v^- multiplies the
                // diagonal noise correction here, as in the matrix path.
                mil    = 0.25 * (klp.h0 - klm.h0) * sq2 * rad[8*l+a] * (z[8*l+a]*z[8*l+a] - 1.0);
            } else {
                for (int b = 0; b < 8; ++b) {
                    diff_z += 0.25 * (klp.H[8*a+b] + klm.H[8*a+b] + 2.0 * kl0.H[8*a+b]) * sq2 * z[8*l+b];
                    mil    += 0.25 * (klp.H[8*a+b] - klm.H[8*a+b]) * sq2 * rad[8*l+b] * (z[8*l+b]*z[8*l+b] - 1.0);
                }
            }
            alp[8*l+a] = drift + diff_z + mil;
        }
    }
    apply_exp_update(lat, lat, alp);
    return true;
}

// ============================================================
// Phase-quenched HMC with dense log|det M| evaluation
// ============================================================
static void project_su3(M3& U) {
    // Gram-Schmidt rows of 3x3 matrix to exact SU(3)
    auto norm3 = [](cd x0, cd x1, cd x2) {
        return std::sqrt(std::norm(x0) + std::norm(x1) + std::norm(x2));
    };
    double n0 = norm3(U.a[0], U.a[1], U.a[2]);
    U.a[0] /= n0; U.a[1] /= n0; U.a[2] /= n0;
    cd dot = std::conj(U.a[0])*U.a[3] + std::conj(U.a[1])*U.a[4] + std::conj(U.a[2])*U.a[5];
    U.a[3] -= dot*U.a[0]; U.a[4] -= dot*U.a[1]; U.a[5] -= dot*U.a[2];
    double n1 = norm3(U.a[3], U.a[4], U.a[5]);
    U.a[3] /= n1; U.a[4] /= n1; U.a[5] /= n1;
    // row 2 = (row 0 x row 1)^*
    U.a[6] = std::conj(U.a[1]*U.a[5] - U.a[2]*U.a[4]);
    U.a[7] = std::conj(U.a[2]*U.a[3] - U.a[0]*U.a[5]);
    U.a[8] = std::conj(U.a[0]*U.a[4] - U.a[1]*U.a[3]);
}

static bool pq_force_and_S(const Lattice& lat, std::vector<double>& F, double& Spq,
                           cd& logdet, std::vector<cd>& Minv,
                           std::vector<int>& ipiv, std::vector<cd>& work) {
    if (!lat.invert_M(Minv, logdet, ipiv, work)) return false;
    cd Sg = lat.gauge_action();
    Spq = Sg.real() - logdet.real(); // S_PQ = Re S_g - ln|det M|
    F.resize(8 * 4 * lat.V);
    for (int x = 0; x < lat.V; ++x)
        for (int mu_ = 0; mu_ < 4; ++mu_) {
            int l = 4 * x + mu_;
            cd Kg[8], Kf[8];
            M3 W, Wt;
            lat.gauge_drift_and_W(x, mu_, Kg, W, Wt);
            lat.fermion_drift_link(Minv, x, mu_, Kf);
            for (int a = 0; a < 8; ++a) F[8*l+a] = (Kg[a] + Kf[a]).real(); // -D_a S_PQ
        }
    return true;
}

// ============================================================
// Statistics & Jackknife
// ============================================================
struct ComplexSeries {
    std::vector<cd> v;
    void push(cd x) { v.push_back(x); }
    cd mean() const {
        cd s = 0.0; for (auto& x : v) s += x;
        return v.empty() ? cd(0.0) : s / double(v.size());
    }
    // Blocked jackknife standard error (separate re, im)
    std::pair<double,double> err_blocked(int nb = 20) const {
        int n = (int)v.size();
        if (n < 4) return {0.0, 0.0};
        nb = std::min(nb, n / 2);
        if (nb < 2) return {0.0, 0.0};
        int bs = n / nb;
        int m = nb * bs;
        std::vector<cd> blk(nb, 0.0);
        cd tot = 0.0;
        for (int b = 0; b < nb; ++b) {
            for (int i = 0; i < bs; ++i) blk[b] += v[b*bs + i];
            tot += blk[b];
        }
        cd mu = tot / double(m);
        double sr = 0.0, si = 0.0;
        for (int b = 0; b < nb; ++b) {
            cd jb = (tot - blk[b]) / double(m - bs);
            double dr = (jb - mu).real(), di = (jb - mu).imag();
            sr += dr * dr; si += di * di;
        }
        double fac = double(nb - 1) / double(nb);
        return {std::sqrt(fac * sr), std::sqrt(fac * si)};
    }
};

// These calls compute the initial HMC force and inverse, and the test fields.
// They must run in release builds too, even when NDEBUG disables assertions.
static void require_solve(bool ok, const char* stage = "self-test") {
    if (!ok) {
        std::cerr << "Fermion matrix evaluation failed during " << stage << "\n";
        std::exit(3);
    }
}

// ============================================================
// Self-test Suite
// ============================================================
static int run_selftest() {
    std::cout << "=== SU(3) Holomorphic Kernel CL Self-Test ===\n";
    int fail = 0;
    auto check = [&](const char* name, double err, double tol) {
        bool ok = (err < tol);
        std::cout << (ok ? "[PASS] " : "[FAIL] ") << std::setw(42) << std::left << name
                  << " err = " << std::scientific << std::setprecision(3) << err
                  << " (tol " << tol << ")\n";
        if (!ok) ++fail;
    };

    // 1. Lie algebra identities
    double err_tr = 0.0, err_comm = 0.0, err_acomm = 0.0;
    for (int a = 0; a < 8; ++a)
        for (int b = 0; b < 8; ++b) {
            err_tr = std::max(err_tr, std::abs(tr(ALG.T[a]*ALG.T[b]) - 0.5*(a==b)));
            M3 c1 = ALG.T[a]*ALG.T[b] - ALG.T[b]*ALG.T[a];
            M3 c2; c2.zero();
            M3 a1 = ALG.T[a]*ALG.T[b] + ALG.T[b]*ALG.T[a];
            M3 a2 = cd((a==b)?1.0/3.0:0.0)*M3::eye();
            for (int c = 0; c < 8; ++c) {
                c2 = c2 + (I * ALG.f[a][b][c]) * ALG.T[c];
                a2 = a2 + cd(ALG.d[a][b][c]) * ALG.T[c];
            }
            err_comm = std::max(err_comm, std::sqrt(frob2(c1 - c2)));
            err_acomm = std::max(err_acomm, std::sqrt(frob2(a1 - a2)));
        }
    check("Gell-Mann Tr(t^a t^b)=0.5 d_ab", err_tr, 1e-14);
    check("Gell-Mann [t^a,t^b]=i f^{abc} t^c", err_comm, 1e-14);
    check("Gell-Mann {t^a,t^b}=d/3+d^{abc} t^c", err_acomm, 1e-14);

    // 2. Holomorphic adjoint R(g) in SO(8,C)
    std::mt19937_64 rng(42);
    std::normal_distribution<double> nd(0.0, 0.4);
    auto rand_sl3 = [&]() {
        cd v[8]; for (int a = 0; a < 8; ++a) v[a] = cd(nd(rng), nd(rng));
        return expm_sl3(I * ALG.lin(v));
    };
    M3 g1 = rand_sl3(), g2 = rand_sl3();
    M8 R1, R2, R12;
    ALG.adj(g1, R1.data()); ALG.adj(g2, R2.data()); ALG.adj(g1*g2, R12.data());
    M8 RT_R = m8_mul(m8_T(R1), R1);
    M8 I8 = m8_eye();
    M8 Rprod = m8_mul(R1, R2);
    double err_orth = 0.0, err_hom = 0.0;
    for (int i = 0; i < 64; ++i) {
        err_orth = std::max(err_orth, std::abs(RT_R[i] - I8[i]));
        err_hom  = std::max(err_hom,  std::abs(Rprod[i] - R12[i]));
    }
    check("SL(3,C) det(expm(X)) = 1", std::abs(det(g1)-1.0), 1e-14);
    check("Adjoint R(g)^T R(g) = I_8 (holo.)", err_orth, 1e-12);
    check("Adjoint R(g1*g2) = R(g2)*R(g1)", [&](){
        M8 Rprod2 = m8_mul(R2, R1);
        double e = 0.0;
        for (int i = 0; i < 64; ++i) e = std::max(e, std::abs(Rprod2[i] - R12[i]));
        return e;
    }(), 1e-12);

    // 3. Lattice 4^4? Use 2^3x4 for fast selftest
    Lattice lat(2, 4, 5.1, 0.15, 0.35);
    lat.set_hot(rng, 0.25, true);

    // Check the determinant phase and two observables at zero chemical potential
    {
        Lattice l0(2, 4, 5.1, 0.15, 0.0);
        l0.set_hot(rng, 0.3, false); // SU(3)
        std::vector<cd> Minv, work; std::vector<int> ipiv; cd ld;
        bool ok = l0.invert_M(Minv, ld, ipiv, work);
        require_solve(ok);
        cd pbp, nq; l0.ferm_observables(Minv, pbp, nq);
        check("mu=0 SU(3) Im(log det M) = 0", std::abs(ld.imag()), 1e-12);
        check("mu=0 SU(3) Im(pbp) = 0", std::abs(pbp.imag()), 1e-12);
        check("mu=0 SU(3) Re(n_q) = 0", std::abs(nq.real()), 1e-12);
    }

    // 4. Test gauge invariance and SL(3,C) gauge covariance of BOTH scalar and adjoint kernels!
    KernelParams kp_sc;
    kp_sc.type = KernelType::SCALAR;
    kp_sc.phi0 = 0.17; kp_sc.phis = -0.09;
    kp_sc.c1 = cd(0.12, -0.07); kp_sc.c2 = cd(-0.08, 0.11);
    kp_sc.c3 = cd(0.05, 0.04);  kp_sc.c4 = cd(-0.03, 0.06);

    KernelParams kp_adj = kp_sc;
    kp_adj.type = KernelType::ADJOINT;
    kp_adj.ad = cd(0.06, -0.04); kp_adj.af = cd(-0.05, 0.03); kp_adj.bd = cd(0.04, 0.05);

    std::vector<M3> gfield(lat.V);
    for (int x = 0; x < lat.V; ++x) gfield[x] = rand_sl3();
    Lattice latg = lat;
    latg.gauge_transform(gfield);

    StepData sd1, sd2;
    require_solve(eval_all(lat, kp_adj, sd1, true));
    require_solve(eval_all(latg, kp_adj, sd2, true));

    check("SL(3,C) inv: S_g", std::abs(sd1.Sg - sd2.Sg) / std::max(1.0, std::abs(sd1.Sg)), 1e-11);
    check("SL(3,C) inv: log det M", std::abs(sd1.logdet - sd2.logdet), 1e-11);
    check("SL(3,C) inv: Plaquette", std::abs(sd1.Pavg - sd2.Pavg), 1e-12);
    check("SL(3,C) inv: Polyakov", std::abs(sd1.Pol_avg - sd2.Pol_avg), 1e-12);
    check("SL(3,C) inv: pbp", std::abs(sd1.pbp - sd2.pbp), 1e-12);
    check("SL(3,C) inv: n_q", std::abs(sd1.nq - sd2.nq), 1e-12);

    double eH=0, eK=0, eDiv=0, eKraw=0, eKeff=0;
    for (int x = 0; x < lat.V; ++x) {
        M8 R, RT;
        ALG.adj(gfield[x], R.data());
        RT = m8_T(R);
        for (int mu_ = 0; mu_ < 4; ++mu_) {
            int l = 4*x+mu_;
            M8 Hcov = m8_mul(m8_mul(RT, sd1.kl[l].H), R);
            M8 Kcov = m8_mul(m8_mul(RT, sd1.kl[l].K), R);
            for (int i = 0; i < 64; ++i) {
                eH = std::max(eH, std::abs(sd2.kl[l].H[i] - Hcov[i]));
                eK = std::max(eK, std::abs(sd2.kl[l].K[i] - Kcov[i]));
            }
            for (int a = 0; a < 8; ++a) {
                cd dc=0, rc=0, ec=0;
                for (int b = 0; b < 8; ++b) {
                    dc += RT[8*a+b] * sd1.kl[l].divK[b];
                    rc += RT[8*a+b] * sd1.Kraw[8*l+b];
                    ec += RT[8*a+b] * sd1.Keff[8*l+b];
                }
                eDiv  = std::max(eDiv,  std::abs(sd2.kl[l].divK[a] - dc));
                eKraw = std::max(eKraw, std::abs(sd2.Kraw[8*l+a] - rc));
                eKeff = std::max(eKeff, std::abs(sd2.Keff[8*l+a] - ec));
            }
        }
    }
    check("SL(3,C) cov: H[gU]=R^T H[U] R", eH, 1e-11);
    check("SL(3,C) cov: K[gU]=R^T K[U] R", eK, 1e-11);
    check("SL(3,C) cov: divK[gU]=R^T divK[U]", eDiv, 1e-11);
    check("SL(3,C) cov: Kraw[gU]=R^T Kraw[U]", eKraw, 1e-11);
    check("SL(3,C) cov: Keff[gU]=R^T Keff[U]", eKeff, 1e-11);

    // 5. Gauge invariance of full generator L_K O and L_1 O!
    DiagValues d1 = compute_diagnostics(lat, sd1);
    DiagValues d2 = compute_diagnostics(latg, sd2);
    check("SL(3,C) inv: L_K P",    std::abs(d1.LK_P - d2.LK_P), 1e-11);
    check("SL(3,C) inv: L_K Pinv", std::abs(d1.LK_Pinv - d2.LK_Pinv), 1e-11);
    check("SL(3,C) inv: L_K Pol",  std::abs(d1.LK_Pol - d2.LK_Pol), 1e-11);
    check("SL(3,C) inv: L_K pbp",  std::abs(d1.LK_pbp - d2.LK_pbp), 1e-10);
    check("SL(3,C) inv: L_K nq",   std::abs(d1.LK_nq - d2.LK_nq), 1e-10);
    check("SL(3,C) inv: L_K P^2",  std::abs(d1.LK_P2 - d2.LK_P2), 1e-11);

    // 6. Analytic vs central finite-difference derivatives on link (0,0) and (1,2)
    double h = 1e-6;
    double eFD_Kraw = 0, eFD_divK = 0, eFD_LK_P = 0, eFD_LK_pbp = 0, eFD_LK_nq = 0, eFD_LK_Pol = 0;
    for (int test_l : {0, 4*1 + 2}) {
        int tx = test_l / 4, tmu = test_l % 4;
        // Kraw = -D S_g + D log det M
        for (int a = 0; a < 8; ++a) {
            Lattice lp = lat, lm = lat;
            lp.U[test_l] = proj_sl3(expm_sl3(I * h * ALG.T[a]) * lat.U[test_l]);
            lm.U[test_l] = proj_sl3(expm_sl3(-I * h * ALG.T[a]) * lat.U[test_l]);
            StepData sdp, sdm;
            require_solve(eval_all(lp, kp_adj, sdp, true));
            require_solve(eval_all(lm, kp_adj, sdm, true));
            cd fd_kr = (-(sdp.Sg - sdm.Sg) + (sdp.logdet - sdm.logdet)) / (2.0 * h);
            eFD_Kraw = std::max(eFD_Kraw, std::abs(fd_kr - sd1.Kraw[8*test_l+a]));
            // divK[a] = sum_b D_b K^{ab}
            cd fd_div = 0.0;
            (void)fd_div;
        }
        // Full divK[a] = sum_b D_b K^{ab}
        cd fd_div[8]; for (int a = 0; a < 8; ++a) fd_div[a] = 0.0;
        cd fd_L1P = 0.0, fd_L1pbp = 0.0, fd_L1nq = 0.0, fd_L1Pol = 0.0;
        // Compare link-local contribution to L_K O via central FD!
        cd fd_d2P=0, fd_d2pbp=0, fd_d2nq=0, fd_d2Pol=0;
        std::vector<cd> dP_fd(8), dpbp_fd(8), dnq_fd(8), dPol_fd(8);
        for (int b = 0; b < 8; ++b) {
            Lattice lp = lat, lm = lat;
            lp.U[test_l] = proj_sl3(expm_sl3(I * h * ALG.T[b]) * lat.U[test_l]);
            lm.U[test_l] = proj_sl3(expm_sl3(-I * h * ALG.T[b]) * lat.U[test_l]);
            StepData sdp, sdm;
            require_solve(eval_all(lp, kp_adj, sdp, true));
            require_solve(eval_all(lm, kp_adj, sdm, true));
            for (int a = 0; a < 8; ++a)
                fd_div[a] += (sdp.kl[test_l].K[8*a+b] - sdm.kl[test_l].K[8*a+b]) / (2.0 * h);
            dP_fd[b]   = (sdp.Pavg - sdm.Pavg) / (2.0 * h);
            dpbp_fd[b] = (sdp.pbp - sdm.pbp) / (2.0 * h);
            dnq_fd[b]  = (sdp.nq - sdm.nq) / (2.0 * h);
            dPol_fd[b] = (sdp.Pol_avg - sdm.Pol_avg) / (2.0 * h);
        }
        for (int a = 0; a < 8; ++a)
            eFD_divK = std::max(eFD_divK, std::abs(fd_div[a] - sd1.kl[test_l].divK[a]));
        // Also check 2nd derivative contribution of link test_l against FD of first deriv!
        for (int a = 0; a < 8; ++a) {
            double h2 = 1e-4;
            // D_b D_a O using 4-point central diff for all b where K!=0 (check scalar & adj)
            for (int b = 0; b < 8; ++b) {
                if (std::abs(sd1.kl[test_l].K[8*a+b]) < 1e-15 && a != b) continue;
                auto eval_O = [&](double da, double db) {
                    Lattice lt = lat;
                    cd v[8] = {}; v[a] += da; v[b] += db;
                    lt.U[test_l] = proj_sl3(expm_sl3(I * ALG.lin(v)) * lat.U[test_l]);
                    StepData sdt; eval_all(lt, kp_adj, sdt, true);
                    return std::array<cd,4>{sdt.Pavg, sdt.Pol_avg, sdt.pbp, sdt.nq};
                };
                auto pp = eval_O( h2,  h2), pm = eval_O( h2, -h2);
                auto mp = eval_O(-h2,  h2), mm = eval_O(-h2, -h2);
                cd K = sd1.kl[test_l].K[8*a+b];
                fd_d2P   += K * (pp[0]-pm[0]-mp[0]+mm[0]) / (4*h2*h2);
                fd_d2Pol += K * (pp[1]-pm[1]-mp[1]+mm[1]) / (4*h2*h2);
                fd_d2pbp += K * (pp[2]-pm[2]-mp[2]+mm[2]) / (4*h2*h2);
                fd_d2nq  += K * (pp[3]-pm[3]-mp[3]+mm[3]) / (4*h2*h2);
            }
        }
        (void)tx; (void)tmu; (void)fd_L1P; (void)fd_L1pbp; (void)fd_L1nq; (void)fd_L1Pol;
        // Quick spot check: verify total L_K for single-link-only kernel (if we compare total with FD on ALL links only for small 2^3x4)
        // Here we test total L_K P, L_K Pol, L_K pbp, L_K nq on the first link via checking consistency with exact scalar kernel
        if (test_l == 0) {
            // Check exact FD of total L_K for all 4 observables would take 64*128 evals; instead check
            // exact link-by-link derivative test using single-link mask!
            // Store FD link contribution into eFD_LK_*:
            cd d1P=0, d1Pol=0, d1pbp=0, d1nq=0;
            for (int a=0;a<8;++a) {
                d1P   += sd1.Keff[8*test_l+a] * dP_fd[a];
                d1Pol += sd1.Keff[8*test_l+a] * dPol_fd[a];
                d1pbp += sd1.Keff[8*test_l+a] * dpbp_fd[a];
                d1nq  += sd1.Keff[8*test_l+a] * dnq_fd[a];
            }
            // Compare with single-link kernel K_l = K[0], others = 0:
            // Actually verify directly with analytic per-link formula:
            double invV = 1.0 / double(lat.V);
            double normP = 1.0 / (18.0 * lat.V);
            double normPol = 1.0 / (3.0 * lat.Ns*lat.Ns*lat.Ns);
            int xp = lat.nbr_p[4*tx+tmu];
            double fp = 0.5*lat.eta[4*tx+tmu]*std::exp(lat.mu);
            double fm = -0.5*lat.eta[4*tx+tmu]*std::exp(-lat.mu);
            M3 Sp, Sm, Sitm, Sitp, P, Pi;
            Sp.zero(); Sm.zero(); Sitm.zero();
            for (int nu = 0; nu < 4; ++nu) {
                if (nu == tmu) continue;
                int x_nu = lat.nbr_p[4*tx+nu], x_mnu = lat.nbr_m[4*tx+nu], xp_mnu = lat.nbr_m[4*xp+nu];
                M3 Sf = lat.U[4*xp+nu]*inv(lat.U[4*x_nu+tmu])*inv(lat.U[4*tx+nu]);
                M3 Sb = inv(lat.U[4*xp_mnu+nu])*inv(lat.U[4*x_mnu+tmu])*lat.U[4*x_mnu+nu];
                if (nu > tmu) { Sp = Sp + Sf; Sitm = Sitm + inv(Sb); }
                else { Sp = Sp + Sb; Sitm = Sitm + inv(Sf); }
            }
            M3 D1P = lat.U[0]*Sp - Sitm*inv(lat.U[0]);
            M3 D2P = lat.U[0]*Sp + Sitm*inv(lat.U[0]);
            lat.polyakov_at(tx, P, Pi);
            cd a_d2P=0, a_d2Pol=0, a_d1P=0, a_d1Pol=0;
            cd trW = tr(D2P), trP = tr(P); cd Wc[8], Pc[8]; ALG.proj_t(D2P, Wc); ALG.proj_t(P, Pc);
            cd trK = 0; for (int a=0;a<8;++a) trK += sd1.kl[0].K[8*a+a];
            a_d2P = -normP*(1.0/6.0)*trK*trW;
            a_d2Pol = -normPol*(1.0/6.0)*trK*trP;
            for (int a=0;a<8;++a) {
                a_d1P += sd1.Keff[a] * (normP*I*tr(ALG.T[a]*D1P));
                a_d1Pol += sd1.Keff[a] * (normPol*I*tr(ALG.T[a]*P));
                for (int b=0;b<8;++b) {
                    cd sw=0, sp=0;
                    for (int c=0;c<8;++c) { sw += ALG.d[a][b][c]*Wc[c]; sp += ALG.d[a][b][c]*Pc[c]; }
                    a_d2P   += -normP*0.25*sd1.kl[0].K[8*a+b]*sw;
                    a_d2Pol += -normPol*0.25*sd1.kl[0].K[8*a+b]*sp;
                }
            }
            eFD_LK_P   = std::abs((a_d1P + a_d2P) - (d1P + fd_d2P));
            (void)Sm; (void)Sitp;
            eFD_LK_Pol = std::abs((a_d1Pol + a_d2Pol) - (d1Pol + fd_d2Pol));
            // Check pbp and nq link-0 analytic vs FD using isolated second-deriv check on (a,b) in compute_diagnostics!
            // Build Y and check link-0 contribution matches d1pbp+fd_d2pbp and d1nq+fd_d2nq:
            const int N = lat.Nmat;
            std::vector<cd> Y((size_t)N*N, 0.0);
            double ep = std::exp(lat.mu), em = std::exp(-lat.mu);
            for (int xx=0; xx<lat.V; ++xx) {
                int xxp = lat.nbr_p[4*xx+0];
                double fpx = 0.5*lat.eta[4*xx+0]*ep, fmx = -0.5*lat.eta[4*xx+0]*em;
                M3 Up = cd(fpx)*lat.U[4*xx+0], Um = cd(-fmx)*inv(lat.U[4*xx+0]);
                for (int col=0; col<N; ++col)
                    for (int r=0; r<3; ++r)
                        for (int c=0; c<3; ++c) {
                            Y[(size_t)col*N+3*xx+r]  += Up.a[3*r+c]*sd1.Minv[(size_t)col*N+3*xxp+c];
                            Y[(size_t)col*N+3*xxp+r] += Um.a[3*r+c]*sd1.Minv[(size_t)col*N+3*xx+c];
                        }
            }
            auto dot33 = [&](const cd* G, int r0, const cd* H, int c1) {
                M3 o; o.zero();
                for (int k=0;k<N;++k)
                    for (int i=0;i<3;++i)
                        for (int j=0;j<3;++j)
                            o.a[3*i+j] += G[(size_t)k*N+r0+i]*H[(size_t)(c1+j)*N+k];
                return o;
            };
            M3 Gxx=lat.get_Minv_blk(sd1.Minv,tx,tx), Gpp=lat.get_Minv_blk(sd1.Minv,xp,xp);
            M3 Gxp=lat.get_Minv_blk(sd1.Minv,tx,xp), Gpx=lat.get_Minv_blk(sd1.Minv,xp,tx);
            M3 G2px=dot33(sd1.Minv.data(),3*xp,sd1.Minv.data(),3*tx), G2xp=dot33(sd1.Minv.data(),3*tx,sd1.Minv.data(),3*xp);
            M3 G2xx=dot33(sd1.Minv.data(),3*tx,sd1.Minv.data(),3*tx), G2pp=dot33(sd1.Minv.data(),3*xp,sd1.Minv.data(),3*xp);
            M3 Rpx=dot33(sd1.Minv.data(),3*xp,Y.data(),3*tx), Rxp=dot33(sd1.Minv.data(),3*tx,Y.data(),3*xp);
            M3 Rxx=dot33(sd1.Minv.data(),3*tx,Y.data(),3*tx), Rpp=dot33(sd1.Minv.data(),3*xp,Y.data(),3*xp);
            M3 Ul=lat.U[0], Uli=inv(Ul);
            cd apbp=0, anq=0;
            for (int a=0;a<8;++a) {
                M3 Ap=(I*fp)*(ALG.T[a]*Ul), Am=(-I*fm)*(Uli*ALG.T[a]);
                M3 dAp=Ap, dAm=(I*fm)*(Uli*ALG.T[a]);
                apbp += sd1.Keff[a]*(-invV*(tr(G2px*Ap)+tr(G2xp*Am)));
                anq  += sd1.Keff[a]*(-invV*(tr(Rpx*Ap)+tr(Rxp*Am)) + invV*(tr(Gpx*dAp)+tr(Gxp*dAm)));
                for (int b=0;b<8;++b) {
                    M3 Bp=(I*fp)*(ALG.T[b]*Ul), Bm=(-I*fm)*(Uli*ALG.T[b]);
                    M3 TaTb = ALG.T[b]*ALG.T[a]+ALG.T[a]*ALG.T[b];
                    M3 Cp=(-0.5*fp)*(TaTb*Ul), Cm=(-0.5*fm)*(Uli*TaTb);
                    M3 dCp=Cp, dCm=(0.5*fm)*(Uli*TaTb);
                    cd Kab = sd1.kl[0].K[8*a+b];
                    apbp += Kab*invV*(2.0*(tr(G2px*Bp*Gpx*Ap)+tr(G2xx*Bp*Gpp*Am)+tr(G2pp*Bm*Gxx*Ap)+tr(G2xp*Bm*Gxp*Am))
                                      - (tr(G2px*Cp)+tr(G2xp*Cm)));
                    anq  += Kab*invV*(2.0*(tr(Rpx*Bp*Gpx*Ap)+tr(Rxx*Bp*Gpp*Am)+tr(Rpp*Bm*Gxx*Ap)+tr(Rxp*Bm*Gxp*Am))
                                      - (tr(Rpx*Cp)+tr(Rxp*Cm))
                                      + (tr(Gpx*dCp)+tr(Gxp*dCm))
                                      - 2.0*(tr(Gpx*Bp*Gpx*dAp)+tr(Gxx*Bp*Gpp*dAm)+tr(Gpp*Bm*Gxx*dAp)+tr(Gxp*Bm*Gxp*dAm)));
                }
            }
            eFD_LK_pbp = std::abs(apbp - (d1pbp + fd_d2pbp));
            eFD_LK_nq  = std::abs(anq  - (d1nq  + fd_d2nq));
        }
    }
    check("FD vs analytic: Kraw = -DS_g + DlogdetM", eFD_Kraw, 1e-6);
    check("FD vs analytic: divK (adjoint kernel)", eFD_divK, 1e-6);
    check("FD vs analytic: L_K P (link 0)", eFD_LK_P, 1e-6);
    check("FD vs analytic: L_K Pol (link 0)", eFD_LK_Pol, 1e-6);
    check("FD vs analytic: L_K pbp (link 0)", eFD_LK_pbp, 1e-6);
    check("FD vs analytic: L_K nq (link 0)", eFD_LK_nq, 1e-6);

    // 7. Gauge cooling preserves all gauge-invariant observables!
    Lattice latc = lat;
    double nu_before = latc.unitarity_norm();
    gauge_cool(latc, 20, 0.05);
    double nu_after = latc.unitarity_norm();
    StepData sdc; require_solve(eval_all(latc, kp_adj, sdc, true));
    std::cout << "[INFO] Gauge cooling N_U: " << nu_before << " -> " << nu_after << "\n";
    check("Cooling reduces/preserves N_U", (nu_after <= nu_before + 1e-12) ? 0.0 : 1.0, 0.5);
    check("Cooling preserves Plaquette", std::abs(sdc.Pavg - sd1.Pavg), 1e-11);
    check("Cooling preserves pbp", std::abs(sdc.pbp - sd1.pbp), 1e-11);
    check("Cooling preserves n_q", std::abs(sdc.nq - sd1.nq), 1e-11);
    check("Cooling preserves det(U)=1", latc.max_det_err(), 1e-12);

    // 8. Regression for both uses of s in the scalar branch. A field-dependent
    // scalar times I is also an adjoint kernel with ad=af=bd=0. Feed both paths
    // the same stream. Use a complex lattice and nontrivial temporal coefficients.
    {
        KernelParams scalar;
        scalar.type = KernelType::SCALAR;
        scalar.c1 = 0.20*I; scalar.c2 = -0.20*I;
        scalar.c3 = 0.15; scalar.c4 = 0.15;
        KernelParams diag = scalar;
        diag.type = KernelType::ADJOINT;
        Lattice S = lat, A = lat, old = lat;
        StepData ds, da, dlegacy;
        std::mt19937_64 rs(3710), ra(3710), ro(3710), expected(3710);
        std::normal_distribution<double> normal(0.0,1.0);
        // Independent check of RNG consumption, including a sign for each color.
        for (int i = 0; i < 8*4*lat.V; ++i) {
            (void)normal(expected);
            (void)expected();
        }
        const double dt = 0.002;
        bool ok = cl_step_rk2(S, scalar, dt, rs, ds, false) &&
                  cl_step_rk2(A, diag, dt, ra, da, false) &&
                  cl_step_rk2(old, scalar, dt, ro, dlegacy, false, true);
        double new_err = 0, replay_diff = 0;
        for (size_t i = 0; i < S.U.size(); ++i) {
            double d = std::sqrt(frob2(S.U[i]-A.U[i]));
            double r = std::sqrt(frob2(S.U[i]-old.U[i]));
            ok = ok && std::isfinite(d) && std::isfinite(r);
            new_err = std::max(new_err, d);
            replay_diff = std::max(replay_diff, r);
        }
        check("RK2 scalar auxiliary draws", ok && rs==expected && ra==expected ? 0.0 : 1.0, 0.5);
        check("RK2 scalar vs diagonal matrix step", ok ? new_err : 1.0, 1e-12);
        check("RK2 legacy path distinct", ok && replay_diff > 1e-8 ? 0.0 : 1.0, 0.5);
    }

    // 9. Compare the optional force reduction to unpreconditioned LU on both
    // the production geometry and one with coinciding forward/backward neighbors.
    for (int ns : {2,4}) {
        Lattice test(ns,4,4.8,0.1,0.3);
        test.set_hot(rng,0.16,true);
        StepData dense, reduced;
        bool ok = eval_all(test,kp_sc,dense,false);
        test.force_schur = true;
        ok = ok && eval_all(test,kp_sc,reduced,false);
        double err = 0.0;
        auto compare = [&](cd a, cd b) {
            ok = ok && std::isfinite(std::abs(a-b));
            err = std::max(err, std::abs(a-b));
        };
        if (ok) {
            compare(dense.logdet, reduced.logdet);
            for (size_t i=0; i<dense.Kraw.size(); ++i) {
                compare(dense.Kraw[i], reduced.Kraw[i]);
                compare(dense.Keff[i], reduced.Keff[i]);
            }
            for (int x=0; x<test.V; ++x) for (int d=0; d<4; ++d) {
                int y=test.nbr_p[4*x+d];
                for (int z=0; z<2; ++z) {
                    const int left=z ? y : x, right=z ? x : y;
                    M3 a=test.get_Minv_blk(dense.Minv,left,right);
                    M3 b=test.get_Minv_blk(reduced.Minv,left,right);
                    for (int j=0; j<9; ++j) compare(a.a[j],b.a[j]);
                }
            }
        }
        check(ns==2 ? "Schur vs dense logdet/blocks/force 2^3x4"
                    : "Schur vs dense logdet/blocks/force 4^4", ok ? err : 1.0, 1e-10);
    }

    std::cout << (fail == 0 ? "ALL SELFTESTS PASSED!\n" : "SELFTEST FAILURES!\n");
    return fail;
}

// ============================================================
// CLI Parsing & Simulation Modes
// ============================================================
struct Config {
    std::string mode = "selftest"; // selftest, cl, hmc
    std::string stepper = "rk2";   // em, rk2, rk2-legacy (archive only)
    std::string out_csv = "";
    std::string save_cfg = "", load_cfg = "";
    int Ns = 4, Nt = 4;
    double beta = 5.0, mq = 0.1, mu = 0.0;
    double eps = 1e-4;
    double therm_eps = -1.0; // if >0, use therm_eps during thermalization
    int therm = 500, steps = 2000, meas_every = 10, cool_sweeps = 10;
    double cool_alpha = 0.05;
    uint64_t seed = 12345;
    double max_U = 10.0;
    int hmc_md = 10;
    double hmc_dt = 0.04;
    int hmc_meas = 2;
    bool start_hot = false, force_schur = false;
    KernelParams kp;
};

static cd parse_cd(const std::string& s) {
    // format "re,im" or "re"
    auto pos = s.find(',');
    if (pos == std::string::npos) return cd(std::stod(s), 0.0);
    return cd(std::stod(s.substr(0, pos)), std::stod(s.substr(pos+1)));
}

static Config parse_args(int argc, char** argv) {
    Config cfg;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto next = [&]() -> std::string {
            if (i + 1 >= argc) { std::cerr << "Missing value for " << a << "\n"; std::exit(2); }
            return argv[++i];
        };
        if (a == "--mode") cfg.mode = next();
        else if (a == "--stepper") cfg.stepper = next();
        else if (a == "--out") cfg.out_csv = next();
        else if (a == "--save-cfg") cfg.save_cfg = next();
        else if (a == "--load-cfg") cfg.load_cfg = next();
        else if (a == "--Ns") cfg.Ns = std::stoi(next());
        else if (a == "--Nt") cfg.Nt = std::stoi(next());
        else if (a == "--beta") cfg.beta = std::stod(next());
        else if (a == "--mq") cfg.mq = std::stod(next());
        else if (a == "--mu") cfg.mu = std::stod(next());
        else if (a == "--eps") cfg.eps = std::stod(next());
        else if (a == "--therm-eps") cfg.therm_eps = std::stod(next());
        else if (a == "--therm") cfg.therm = std::stoi(next());
        else if (a == "--steps") cfg.steps = std::stoi(next());
        else if (a == "--meas") cfg.meas_every = std::stoi(next());
        else if (a == "--cool") cfg.cool_sweeps = std::stoi(next());
        else if (a == "--cool-alpha") cfg.cool_alpha = std::stod(next());
        else if (a == "--seed") cfg.seed = std::stoull(next());
        else if (a == "--max-U") cfg.max_U = std::stod(next());
        else if (a == "--hmc-md") cfg.hmc_md = std::stoi(next());
        else if (a == "--hmc-dt") cfg.hmc_dt = std::stod(next());
        else if (a == "--hmc-meas") cfg.hmc_meas = std::stoi(next());
        else if (a == "--hot") cfg.start_hot = true;
        else if (a == "--force-schur") cfg.force_schur = true;
        else if (a == "--kernel") {
            std::string k = next();
            if (k == "none") cfg.kp.type = KernelType::NONE;
            else if (k == "phase") cfg.kp.type = KernelType::PHASE;
            else if (k == "scalar") cfg.kp.type = KernelType::SCALAR;
            else if (k == "adjoint") cfg.kp.type = KernelType::ADJOINT;
            else if (k == "ferm_reg") cfg.kp.type = KernelType::FERM_REG;
            else { std::cerr << "Unknown kernel: " << k << "\n"; std::exit(2); }
        }
        else if (a == "--phi0") cfg.kp.phi0 = std::stod(next());
        else if (a == "--phis") cfg.kp.phis = std::stod(next());
        else if (a == "--c1") cfg.kp.c1 = parse_cd(next());
        else if (a == "--c2") cfg.kp.c2 = parse_cd(next());
        else if (a == "--c3") cfg.kp.c3 = parse_cd(next());
        else if (a == "--c4") cfg.kp.c4 = parse_cd(next());
        else if (a == "--ad") cfg.kp.ad = parse_cd(next());
        else if (a == "--af") cfg.kp.af = parse_cd(next());
        else if (a == "--bd") cfg.kp.bd = parse_cd(next());
        else if (a == "--freg") cfg.kp.freg = parse_cd(next());
        else { std::cerr << "Unknown arg: " << a << "\n"; std::exit(2); }
    }
    if (cfg.force_schur && (cfg.mode != "cl" || cfg.Ns%2 || cfg.Nt%2)) {
        std::cerr << "--force-schur requires CL and even extents.\n";
        std::exit(2);
    }
    if (cfg.stepper != "em" && cfg.stepper != "rk2" && cfg.stepper != "rk2-legacy") {
        std::cerr << "Unknown stepper " << cfg.stepper << "\n";
        std::exit(2);
    }
    if (cfg.stepper == "rk2-legacy")
        std::cerr << "Archive replay only. Scalar RK2 signs are fixed to +1.\n";
    return cfg;
}

static void save_lattice(const Lattice& lat, const std::string& path) {
    std::ofstream f(path, std::ios::binary);
    int hdr[2] = {lat.Ns, lat.Nt};
    f.write(reinterpret_cast<const char*>(hdr), sizeof(hdr));
    f.write(reinterpret_cast<const char*>(lat.U.data()), sizeof(M3) * lat.U.size());
}
static bool load_lattice(Lattice& lat, const std::string& path) {
    std::ifstream f(path, std::ios::binary);
    if (!f) return false;
    int hdr[2] = {0, 0};
    f.read(reinterpret_cast<char*>(hdr), sizeof(hdr));
    if (hdr[0] != lat.Ns || hdr[1] != lat.Nt) return false;
    f.read(reinterpret_cast<char*>(lat.U.data()), sizeof(M3) * lat.U.size());
    return bool(f);
}

static void run_hmc(const Config& cfg) {
    Lattice lat(cfg.Ns, cfg.Nt, cfg.beta, cfg.mq, cfg.mu);
    std::mt19937_64 rng(cfg.seed);
    std::normal_distribution<double> nd(0.0, 1.0);
    std::uniform_real_distribution<double> ud(0.0, 1.0);
    if (!cfg.load_cfg.empty()) {
        if (!load_lattice(lat, cfg.load_cfg)) { std::cerr << "Failed to load " << cfg.load_cfg << "\n"; std::exit(3); }
    } else if (cfg.start_hot) lat.set_hot(rng, 1.2, false); else lat.set_cold();

    const int L = 4 * lat.V;
    std::vector<double> F(8*L), Fold(8*L), pi(8*L);
    std::vector<cd> Minv, work;
    std::vector<int> ipiv;
    double Spq = 0.0; cd logdet = 0.0;
    require_solve(pq_force_and_S(lat, F, Spq, logdet, Minv, ipiv, work), "HMC initialization");

    int acc = 0, tot_traj = cfg.therm + cfg.steps;
    ComplexSeries sP, sPol, sPolAbs, spbp, snq, sPhase;
    // For exact reweighting: <O e^{i theta}> / <e^{i theta}>
    ComplexSeries sPe, sPole, spbpe, snqe;

    std::ofstream csv;
    if (!cfg.out_csv.empty()) {
        csv.open(cfg.out_csv);
        csv << "traj,acc,phase_re,phase_im,P_re,Pol_re,Pol_im,pbp_re,nq_re,nq_im,P_im,pbp_im\n";
    }

    for (int traj = 0; traj < tot_traj; ++traj) {
        std::vector<M3> Uold = lat.U;
        double Sold = Spq; cd ldold = logdet; Fold = F;
        double Kold = 0.0;
        for (int i = 0; i < 8*L; ++i) { pi[i] = nd(rng); Kold += 0.5 * pi[i] * pi[i]; }

        // Leapfrog with exact force
        double dt = cfg.hmc_dt;
        bool ok = true;
        for (int i = 0; i < 8*L; ++i) pi[i] += 0.5 * dt * F[i];
        for (int s = 0; s < cfg.hmc_md; ++s) {
            for (int l = 0; l < L; ++l) {
                cd v[8]; for (int a = 0; a < 8; ++a) v[a] = cd(dt * pi[8*l+a], 0.0);
                lat.U[l] = expm_sl3(I * ALG.lin(v)) * lat.U[l];
                project_su3(lat.U[l]);
            }
            if (!pq_force_and_S(lat, F, Spq, logdet, Minv, ipiv, work)) { ok = false; break; }
            double kick = (s == cfg.hmc_md - 1) ? 0.5 * dt : dt;
            for (int i = 0; i < 8*L; ++i) pi[i] += kick * F[i];
        }
        double Knew = 0.0;
        for (int i = 0; i < 8*L; ++i) Knew += 0.5 * pi[i] * pi[i];
        double dH = (Spq + Knew) - (Sold + Kold);
        bool accept = ok && (dH <= 0.0 || ud(rng) < std::exp(-dH));
        if (accept) {
            ++acc;
        } else {
            lat.U = Uold; Spq = Sold; logdet = ldold; F = Fold;
        }

        if (traj >= cfg.therm && ((traj - cfg.therm) % cfg.hmc_meas == 0)) {
            if (!accept) require_solve(lat.invert_M(Minv, logdet, ipiv, work), "rejected HMC measurement");
            cd Pavg, Pinv, Pol, Poli, pbp, nq;
            lat.plaquettes(Pavg, Pinv);
            lat.polyakov_avg(Pol, Poli);
            lat.ferm_observables(Minv, pbp, nq);
            cd eip = std::exp(I * logdet.imag());
            sPhase.push(eip);
            sP.push(Pavg); sPol.push(Pol); sPolAbs.push(std::abs(Pol));
            spbp.push(pbp); snq.push(nq);
            sPe.push(Pavg * eip); sPole.push(Pol * eip);
            spbpe.push(pbp * eip); snqe.push(nq * eip);
            if (csv.is_open()) {
                csv << traj << "," << (accept?1:0) << "," << std::setprecision(10)
                    << eip.real() << "," << eip.imag() << "," << Pavg.real() << ","
                    << Pol.real() << "," << Pol.imag() << "," << pbp.real() << ","
                    << nq.real() << "," << nq.imag() << "," << Pavg.imag() << ","
                    << pbp.imag() << "\n";
            }
        }
    }
    cd ph = sPhase.mean();
    auto ph_e = sPhase.err_blocked();
    auto P_e = sP.err_blocked(), pbp_e = spbp.err_blocked(), nq_e = snq.err_blocked();
    auto PolA_e = sPolAbs.err_blocked();
    std::cout << std::fixed << std::setprecision(6);
    std::cout << "HMC_SUMMARY Ns=" << cfg.Ns << " Nt=" << cfg.Nt
              << " beta=" << cfg.beta << " mq=" << cfg.mq << " mu=" << cfg.mu
              << " acc=" << double(acc)/tot_traj << " nmeas=" << sP.v.size() << "\n";
    std::cout << "  PQ   phase  = " << ph.real() << " +/- " << ph_e.first
              << " + i(" << ph.imag() << " +/- " << ph_e.second << ")\n";
    std::cout << "  PQ   P      = " << sP.mean().real() << " +/- " << P_e.first << "\n";
    std::cout << "  PQ  |Pol|   = " << sPolAbs.mean().real() << " +/- " << PolA_e.first << "\n";
    std::cout << "  PQ   pbp    = " << spbp.mean().real() << " +/- " << pbp_e.first << "\n";
    std::cout << "  PQ   nq     = " << snq.mean().real() << " +/- " << nq_e.first
              << " + i(" << snq.mean().imag() << " +/- " << nq_e.second << ")\n";
    // Jackknife reweighted means
    auto rw_jk = [&](const std::vector<cd>& num, const std::vector<cd>& den, const char* name) {
        int n = (int)num.size();
        int nb = std::min(20, n / 2);
        int bs = n / nb;
        int m = nb * bs;
        cd tn = 0, td = 0;
        std::vector<cd> bn(nb,0), bd(nb,0);
        for (int b=0;b<nb;++b) {
            for (int i=0;i<bs;++i) { bn[b]+=num[b*bs+i]; bd[b]+=den[b*bs+i]; }
            tn += bn[b]; td += bd[b];
        }
        cd est = tn / td;
        double sr=0, si=0;
        for (int b=0;b<nb;++b) {
            cd jb = (tn - bn[b]) / (td - bd[b]);
            sr += std::pow((jb-est).real(), 2);
            si += std::pow((jb-est).imag(), 2);
        }
        double f = double(nb-1)/double(nb);
        std::cout << "  RW   " << std::setw(6) << std::left << name << " = "
                  << est.real() << " +/- " << std::sqrt(f*sr)
                  << " + i(" << est.imag() << " +/- " << std::sqrt(f*si) << ")\n";
        (void)m;
    };
    if (std::abs(ph) > 1e-4) {
        rw_jk(sPe.v, sPhase.v, "P");
        rw_jk(sPole.v, sPhase.v, "Pol");
        rw_jk(spbpe.v, sPhase.v, "pbp");
        rw_jk(snqe.v, sPhase.v, "nq");
    }
    if (!cfg.save_cfg.empty()) save_lattice(lat, cfg.save_cfg);
}

static void run_cl(const Config& cfg) {
    Lattice lat(cfg.Ns, cfg.Nt, cfg.beta, cfg.mq, cfg.mu);
    lat.force_schur = cfg.force_schur;
    std::mt19937_64 rng(cfg.seed);
    if (!cfg.load_cfg.empty()) {
        if (!load_lattice(lat, cfg.load_cfg)) { std::cerr << "Failed to load " << cfg.load_cfg << "\n"; std::exit(3); }
    } else if (cfg.start_hot) lat.set_hot(rng, 1.2, false); else lat.set_cold();

    const std::vector<double> U_cuts = {0.02, 0.05, 0.1, 0.2, 0.5, 1.0, 2.0, 5.0, 1e9};
    const std::vector<double> D_cuts = {2.0, 5.0, 10.0, 20.0, 50.0, 100.0, 250.0, 1000.0, 1e9};
    const int nUc = (int)U_cuts.size(), nDc = (int)D_cuts.size();

    ComplexSeries sP, sPinv, sPol, sPoli, spbp, snq, sNU, sDr, sDk;
    ComplexSeries sLK_P, sLK_Pol, sLK_pbp, sLK_nq, sLK_P2;
    ComplexSeries sL1_P, sL1_Pol, sL1_pbp, sL1_nq, sL1_P2;
    std::vector<cd> BU_P(nUc,0), BU_pbp(nUc,0), BU_nq(nUc,0), BU_Pol(nUc,0);
    std::vector<cd> BD_P(nDc,0), BD_pbp(nDc,0), BD_nq(nDc,0), BD_Pol(nDc,0);
    std::vector<int> cU(nUc,0), cD(nDc,0);

    // Log-histogram for drift magnitude N_raw and N_kern in [10^-1, 10^4], 50 bins
    const int nHist = 50;
    std::vector<int> hist_raw(nHist, 0), hist_kern(nHist, 0);
    auto fill_hist = [&](std::vector<int>& h, double u) {
        if (u <= 0) return;
        double lu = std::log10(u);
        int b = int((lu + 1.0) / 5.0 * nHist);
        if (b >= 0 && b < nHist) h[b]++;
    };

    std::ofstream csv;
    if (!cfg.out_csv.empty()) {
        csv.open(cfg.out_csv);
        csv << "step,NU,Nraw,Nkern,P_re,P_im,Pol_re,Pol_im,pbp_re,pbp_im,nq_re,nq_im,"
            << "LK_P_re,LK_pbp_re,LK_nq_re,L1_P_re,L1_pbp_re,L1_nq_re\n";
    }

    int failures = 0, nmeas = 0;
    int tot = cfg.therm + cfg.steps;
    double max_det = 0.0, max_NU = 0.0;
    StepData sd;
    for (int st = 0; st < tot; ++st) {
        bool do_meas = (st >= cfg.therm && ((st - cfg.therm) % cfg.meas_every == 0));
        if (do_meas) {
            if (!eval_all(lat, cfg.kp, sd, true)) { ++failures; break; }
            DiagValues dv = compute_diagnostics(lat, sd);
            sP.push(sd.Pavg); sPinv.push(sd.Pinv_avg);
            sPol.push(sd.Pol_avg); sPoli.push(sd.Polinv_avg);
            spbp.push(sd.pbp); snq.push(sd.nq);
            sNU.push(sd.unit_norm); sDr.push(sd.N_raw_max); sDk.push(sd.N_kern_max);
            fill_hist(hist_raw, sd.N_raw_max);
            fill_hist(hist_kern, sd.N_kern_max);

            sLK_P.push(dv.LK_P); sLK_Pol.push(dv.LK_Pol);
            sLK_pbp.push(dv.LK_pbp); sLK_nq.push(dv.LK_nq); sLK_P2.push(dv.LK_P2);
            sL1_P.push(dv.L1_P); sL1_Pol.push(dv.L1_Pol);
            sL1_pbp.push(dv.L1_pbp); sL1_nq.push(dv.L1_nq); sL1_P2.push(dv.L1_P2);

            for (int k = 0; k < nUc; ++k) if (sd.unit_norm < U_cuts[k]) {
                BU_P[k] += dv.LK_P; BU_Pol[k] += dv.LK_Pol;
                BU_pbp[k] += dv.LK_pbp; BU_nq[k] += dv.LK_nq; cU[k]++;
            }
            for (int k = 0; k < nDc; ++k) if (sd.N_kern_max < D_cuts[k]) {
                BD_P[k] += dv.LK_P; BD_Pol[k] += dv.LK_Pol;
                BD_pbp[k] += dv.LK_pbp; BD_nq[k] += dv.LK_nq; cD[k]++;
            }
            ++nmeas;
            if (csv.is_open()) {
                csv << st << "," << std::setprecision(9)
                    << sd.unit_norm << "," << sd.N_raw_max << "," << sd.N_kern_max << ","
                    << sd.Pavg.real() << "," << sd.Pavg.imag() << ","
                    << sd.Pol_avg.real() << "," << sd.Pol_avg.imag() << ","
                    << sd.pbp.real() << "," << sd.pbp.imag() << ","
                    << sd.nq.real() << "," << sd.nq.imag() << ","
                    << dv.LK_P.real() << "," << dv.LK_pbp.real() << "," << dv.LK_nq.real() << ","
                    << dv.L1_P.real() << "," << dv.L1_pbp.real() << "," << dv.L1_nq.real() << "\n";
            }
        }
        double step_eps = (st < cfg.therm && cfg.therm_eps > 0.0) ? cfg.therm_eps : cfg.eps;
        bool ok = (cfg.stepper == "em")
                  ? cl_step_em(lat, cfg.kp, step_eps, rng, sd, do_meas)
                  : cl_step_rk2(lat, cfg.kp, step_eps, rng, sd, do_meas, cfg.stepper == "rk2-legacy");
        if (!ok) { ++failures; break; }
        if (cfg.cool_sweeps > 0) gauge_cool(lat, cfg.cool_sweeps, cfg.cool_alpha);
        double nu_now = lat.unitarity_norm();
        if (!std::isfinite(nu_now) || nu_now > cfg.max_U) { ++failures; break; }
        max_NU = std::max(max_NU, nu_now);
        max_det = std::max(max_det, lat.max_det_err());
    }

    auto pr = [&](const char* name, const ComplexSeries& s) {
        cd m = s.mean(); auto e = s.err_blocked();
        std::cout << "  " << std::setw(8) << std::left << name << " = "
                  << std::setw(11) << m.real() << " +/- " << std::setw(9) << e.first
                  << " + i(" << std::setw(11) << m.imag() << " +/- " << std::setw(9) << e.second << ")\n";
    };
    std::cout << std::fixed << std::setprecision(6);
    std::cout << "CL_SUMMARY Ns=" << cfg.Ns << " Nt=" << cfg.Nt
              << " beta=" << cfg.beta << " mq=" << cfg.mq << " mu=" << cfg.mu
              << " eps=" << cfg.eps << " stepper=" << cfg.stepper
              << " cool=" << cfg.cool_sweeps << " nmeas=" << nmeas
              << " force_schur=" << cfg.force_schur << " seed=" << cfg.seed
              << " therm=" << cfg.therm << " steps=" << cfg.steps << " meas=" << cfg.meas_every
              << " fail=" << failures << " max_NU=" << max_NU
              << " max_det=" << std::scientific << max_det << std::fixed << "\n";
    pr("NU", sNU); pr("N_raw", sDr); pr("N_kern", sDk);
    pr("P", sP); pr("Pinv", sPinv); pr("Pol", sPol); pr("Polinv", sPoli);
    pr("pbp", spbp); pr("nq", snq);
    pr("LK_P", sLK_P); pr("LK_Pol", sLK_Pol); pr("LK_pbp", sLK_pbp); pr("LK_nq", sLK_nq); pr("LK_P2", sLK_P2);
    pr("L1_P", sL1_P); pr("L1_Pol", sL1_Pol); pr("L1_pbp", sL1_pbp); pr("L1_nq", sL1_nq); pr("L1_P2", sL1_P2);

    if (!cfg.save_cfg.empty()) save_lattice(lat, cfg.save_cfg);
    if (nmeas > 0) {
        std::cout << "  BOUNDARY_NU: ";
        for (int k = 0; k < nUc; ++k)
            std::cout << U_cuts[k] << ":(" << (BU_P[k]/double(nmeas)).real() << ","
                      << (BU_pbp[k]/double(nmeas)).real() << "," << (BU_nq[k]/double(nmeas)).real()
                      << ",f=" << double(cU[k])/nmeas << ") ";
        std::cout << "\n  BOUNDARY_DK: ";
        for (int k = 0; k < nDc; ++k)
            std::cout << D_cuts[k] << ":(" << (BD_P[k]/double(nmeas)).real() << ","
                      << (BD_pbp[k]/double(nmeas)).real() << "," << (BD_nq[k]/double(nmeas)).real()
                      << ",f=" << double(cD[k])/nmeas << ") ";
        std::cout << "\n  HIST_NKERN: ";
        for (int b = 0; b < nHist; ++b) if (hist_kern[b] > 0) {
            double u = std::pow(10.0, -1.0 + 5.0 * (b + 0.5) / nHist);
            std::cout << std::setprecision(2) << u << ":" << hist_kern[b] << " ";
        }
        std::cout << "\n";
    }
}

int main(int argc, char** argv) {
    Config cfg = parse_args(argc, argv);
    if (cfg.mode == "selftest") return run_selftest();
    if (cfg.mode == "hmc") { run_hmc(cfg); return 0; }
    if (cfg.mode == "cl") { run_cl(cfg); return 0; }
    std::cerr << "Unknown mode: " << cfg.mode << "\n";
    return 2;
}
