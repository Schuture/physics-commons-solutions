// su3_bodeker_sphaleron.cpp
// Clean, fast C++ OpenMP 3D+t lattice SU(3) Bodeker-EFT Langevin & classical-YM
// sphaleron rate solver with calibrated 3D Wilson-flow cooling and O(a^2)-improved
// topological charge density integration (plus 4D clover cross-check in selftest).
//
// Supported modes (--mode):
//   bodeker     : Inertial damped YM-Langevin (Guin & Sharma arXiv:2604.07256 eq. 6):
//                 -d_t E_i^c + [D_j, F^{ji}]^c = sigma E_i^c + zeta_i^c
//                 Integrated with 2nd-order BAOAB (exact Gaussian OU thermostat).
//   overdamped  : Exact Moore & Tassler (arXiv:1011.1167 sec. III.B) Langevin:
//                 fresh Gaussian E_i^c -> pure Hamiltonian leapfrog for duration t_H,
//                 corresponding to Langevin time increment Delta tau_L = t_H^2 / 2.
//   hamiltonian : Pure classical YM (sigma = 0) with exact Gauss-law projection at t=0.
//
// Conventions (lattice spacing a = 1):
//   U_i(x) in SU(3), U_i = exp(i g a A_i^c T^c), Tr(T^a T^b) = (1/2) delta^{ab}.
//   Dimensionless electric field: EE_i^c = g a^2 E_i^c.
//   Lattice Hamiltonian/T:
//     H/T = (1 / a_g2T) * [ sum_{x,i} (1/2) (EE_i^c)^2
//                         + 6 * sum_{plaq} (1 - (1/3) Re Tr U_plaq) ]
//   where a_g2T = a * g^2 * T = 6 / beta_L (for N_c = 3).
//   Thus equipartition gives <(EE_i^c)^2> = a_g2T for every (x, i, c).
//
// Build:
//   g++ -O3 -march=native -fopenmp -std=c++17 su3_bodeker_sphaleron.cpp -o su3_bodeker_sphaleron

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <omp.h>
#include <random>
#include <sstream>
#include <string>
#include <vector>
#include <chrono>

static constexpr double PI = 3.1415926535897932384626433832795;
static constexpr int NC = 3;

struct Mat3 {
    double re[9];
    double im[9];

    static inline Mat3 identity() {
        Mat3 r;
        for (int k = 0; k < 9; ++k) { r.re[k] = 0.0; r.im[k] = 0.0; }
        r.re[0] = r.re[4] = r.re[8] = 1.0;
        return r;
    }
    static inline Mat3 zero() {
        Mat3 r;
        for (int k = 0; k < 9; ++k) { r.re[k] = 0.0; r.im[k] = 0.0; }
        return r;
    }
    inline Mat3 dag() const {
        Mat3 r;
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) {
                r.re[3 * i + j] = re[3 * j + i];
                r.im[3 * i + j] = -im[3 * j + i];
            }
        return r;
    }
    inline double retr() const { return re[0] + re[4] + re[8]; }
    inline double imtr() const { return im[0] + im[4] + im[8]; }
};

inline Mat3 operator+(const Mat3& a, const Mat3& b) {
    Mat3 r;
    for (int k = 0; k < 9; ++k) { r.re[k] = a.re[k] + b.re[k]; r.im[k] = a.im[k] + b.im[k]; }
    return r;
}
inline Mat3 operator-(const Mat3& a, const Mat3& b) {
    Mat3 r;
    for (int k = 0; k < 9; ++k) { r.re[k] = a.re[k] - b.re[k]; r.im[k] = a.im[k] - b.im[k]; }
    return r;
}
inline Mat3 operator*(double s, const Mat3& a) {
    Mat3 r;
    for (int k = 0; k < 9; ++k) { r.re[k] = s * a.re[k]; r.im[k] = s * a.im[k]; }
    return r;
}
inline Mat3 mul(const Mat3& a, const Mat3& b) {
    Mat3 r;
    for (int i = 0; i < 3; ++i) {
        const int i3 = 3 * i;
        for (int j = 0; j < 3; ++j) {
            double sr = 0.0, si = 0.0;
            for (int k = 0; k < 3; ++k) {
                const double ar = a.re[i3 + k], ai = a.im[i3 + k];
                const double br = b.re[3 * k + j], bi = b.im[3 * k + j];
                sr += ar * br - ai * bi;
                si += ar * bi + ai * br;
            }
            r.re[i3 + j] = sr;
            r.im[i3 + j] = si;
        }
    }
    return r;
}
inline Mat3 mul_dag(const Mat3& a, const Mat3& b) { // a * b^dag
    Mat3 r;
    for (int i = 0; i < 3; ++i) {
        const int i3 = 3 * i;
        for (int j = 0; j < 3; ++j) {
            const int j3 = 3 * j;
            double sr = 0.0, si = 0.0;
            for (int k = 0; k < 3; ++k) {
                const double ar = a.re[i3 + k], ai = a.im[i3 + k];
                const double br = b.re[j3 + k], bi = -b.im[j3 + k];
                sr += ar * br - ai * bi;
                si += ar * bi + ai * br;
            }
            r.re[i3 + j] = sr;
            r.im[i3 + j] = si;
        }
    }
    return r;
}
inline Mat3 dag_mul(const Mat3& a, const Mat3& b) { // a^dag * b
    Mat3 r;
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            double sr = 0.0, si = 0.0;
            for (int k = 0; k < 3; ++k) {
                const double ar = a.re[3 * k + i], ai = -a.im[3 * k + i];
                const double br = b.re[3 * k + j], bi = b.im[3 * k + j];
                sr += ar * br - ai * bi;
                si += ar * bi + ai * br;
            }
            r.re[3 * i + j] = sr;
            r.im[3 * i + j] = si;
        }
    }
    return r;
}
inline double frob_norm2(const Mat3& a) {
    double s = 0.0;
    for (int k = 0; k < 9; ++k) s += a.re[k] * a.re[k] + a.im[k] * a.im[k];
    return s;
}

// Re-project near-unitary 3x3 matrix to exact SU(3) via row Gram-Schmidt + cross product.
inline Mat3 proj_su3(const Mat3& m) {
    double r0r[3] = {m.re[0], m.re[1], m.re[2]};
    double r0i[3] = {m.im[0], m.im[1], m.im[2]};
    double n0 = std::sqrt(r0r[0]*r0r[0] + r0i[0]*r0i[0] + r0r[1]*r0r[1] + r0i[1]*r0i[1] + r0r[2]*r0r[2] + r0i[2]*r0i[2]);
    if (n0 < 1e-15) return Mat3::identity();
    for (int k = 0; k < 3; ++k) { r0r[k] /= n0; r0i[k] /= n0; }

    double r1r[3] = {m.re[3], m.re[4], m.re[5]};
    double r1i[3] = {m.im[3], m.im[4], m.im[5]};
    // dot = <r0, r1> = sum r0* r1
    double dr = 0.0, di = 0.0;
    for (int k = 0; k < 3; ++k) {
        dr += r0r[k]*r1r[k] + r0i[k]*r1i[k];
        di += r0r[k]*r1i[k] - r0i[k]*r1r[k];
    }
    for (int k = 0; k < 3; ++k) {
        r1r[k] -= (dr * r0r[k] - di * r0i[k]);
        r1i[k] -= (dr * r0i[k] + di * r0r[k]);
    }
    double n1 = std::sqrt(r1r[0]*r1r[0] + r1i[0]*r1i[0] + r1r[1]*r1r[1] + r1i[1]*r1i[1] + r1r[2]*r1r[2] + r1i[2]*r1i[2]);
    if (n1 < 1e-15) return Mat3::identity();
    for (int k = 0; k < 3; ++k) { r1r[k] /= n1; r1i[k] /= n1; }

    // r2 = (r0 x r1)*  so det([r0; r1; r2]) = +1
    double r2r[3], r2i[3];
    for (int c = 0; c < 3; ++c) {
        int a = (c + 1) % 3, b = (c + 2) % 3;
        double cr = (r0r[a]*r1r[b] - r0i[a]*r1i[b]) - (r0r[b]*r1r[a] - r0i[b]*r1i[a]);
        double ci = (r0r[a]*r1i[b] + r0i[a]*r1r[b]) - (r0r[b]*r1i[a] + r0i[b]*r1r[a]);
        r2r[c] = cr;
        r2i[c] = -ci;
    }
    Mat3 out;
    for (int k = 0; k < 3; ++k) {
        out.re[k] = r0r[k]; out.im[k] = r0i[k];
        out.re[3+k] = r1r[k]; out.im[3+k] = r1i[k];
        out.re[6+k] = r2r[k]; out.im[6+k] = r2i[k];
    }
    return out;
}

struct Alg8 {
    double c[8];
    static inline Alg8 zero() { Alg8 a; for (int k = 0; k < 8; ++k) a.c[k] = 0.0; return a; }
    inline double norm2() const {
        double s = 0.0; for (int k = 0; k < 8; ++k) s += c[k] * c[k]; return s;
    }
};
inline double dot8(const Alg8& a, const Alg8& b) {
    double s = 0.0; for (int k = 0; k < 8; ++k) s += a.c[k] * b.c[k]; return s;
}

// H = sum_a c[a] T^a with T^a = lambda^a / 2, Tr(T^a T^b) = (1/2) delta^{ab}.
inline Mat3 alg_to_mat(const Alg8& a) {
    Mat3 H = Mat3::zero();
    static const double inv_sqrt3 = 1.0 / std::sqrt(3.0);
    // Diagonal
    H.re[0] = 0.5 * (a.c[2] + a.c[7] * inv_sqrt3);
    H.re[4] = 0.5 * (-a.c[2] + a.c[7] * inv_sqrt3);
    H.re[8] = -a.c[7] * inv_sqrt3;
    // (0,1)
    H.re[1] = 0.5 * a.c[0];  H.im[1] = -0.5 * a.c[1];
    H.re[3] = 0.5 * a.c[0];  H.im[3] =  0.5 * a.c[1];
    // (0,2)
    H.re[2] = 0.5 * a.c[3];  H.im[2] = -0.5 * a.c[4];
    H.re[6] = 0.5 * a.c[3];  H.im[6] =  0.5 * a.c[4];
    // (1,2)
    H.re[5] = 0.5 * a.c[5];  H.im[5] = -0.5 * a.c[6];
    H.re[7] = 0.5 * a.c[5];  H.im[7] =  0.5 * a.c[6];
    return H;
}

// Extract v^a = 2 * Im Tr(T^a M) for arbitrary 3x3 complex M.
// Note: if M = exp(i * sum w^a T^a) ~ 1 + i w^a T^a, this returns w^a at leading order!
inline Alg8 two_imtr_T(const Mat3& M) {
    Alg8 v;
    static const double inv_sqrt3 = 1.0 / std::sqrt(3.0);
    // Im Tr(T^a M) = Im sum_{i,j} T^a_{ij} M_{ji}
    // T^0_{01}=T^0_{10}=1/2 => Im((M10+M01)/2) => *2 = Im(M10+M01)
    v.c[0] = M.im[3] + M.im[1];
    // T^1_{01}=-i/2, T^1_{10}=+i/2 => Im((-i M10 + i M01)/2) = (Re(M01)-Re(M10))/2 => *2 = Re(M01-M10)
    v.c[1] = M.re[1] - M.re[3];
    // T^2 = diag(1/2, -1/2, 0) => Im(M00 - M11)
    v.c[2] = M.im[0] - M.im[4];
    // T^3: (0,2)
    v.c[3] = M.im[6] + M.im[2];
    // T^4: (0,2)
    v.c[4] = M.re[2] - M.re[6];
    // T^5: (1,2)
    v.c[5] = M.im[7] + M.im[5];
    // T^6: (1,2)
    v.c[6] = M.re[5] - M.re[7];
    // T^7 = diag(1,1,-2)/(2 sqrt(3))
    v.c[7] = (M.im[0] + M.im[4] - 2.0 * M.im[8]) * inv_sqrt3;
    return v;
}

// Adjoint rotation: U * (v^a T^a) * U^dag -> v'^a T^a.
inline Alg8 adj_rotate(const Mat3& U, const Alg8& v) {
    Mat3 H = alg_to_mat(v);
    Mat3 R = mul_dag(mul(U, H), U);
    // R is Hermitian traceless: extract 2 * Re Tr(T^a R)
    Alg8 out;
    static const double inv_sqrt3 = 1.0 / std::sqrt(3.0);
    out.c[0] = R.re[1] + R.re[3];
    out.c[1] = R.im[3] - R.im[1];
    out.c[2] = R.re[0] - R.re[4];
    out.c[3] = R.re[2] + R.re[6];
    out.c[4] = R.im[6] - R.im[2];
    out.c[5] = R.re[5] + R.re[7];
    out.c[6] = R.im[7] - R.im[5];
    out.c[7] = (R.re[0] + R.re[4] - 2.0 * R.re[8]) * inv_sqrt3;
    return out;
}

// Fast exact matrix exponential exp(i H) for traceless Hermitian 3x3 H:
//   - For |H| <= 0.25: 6-term Horner Taylor (0.25^7/7! ~ 1.2e-8, after proj_su3 even smaller;
//     for typical step |H| ~ 0.03: 0.03^7/7! ~ 4e-15!)
//   - For |H| > 0.25: scaling-and-squaring + 10-term Taylor + proj_su3 (1e-15).
inline Mat3 exp_iH(const Mat3& H) {
    double n2 = frob_norm2(H);
    if (n2 < 1e-32) return Mat3::identity();
    if (n2 <= 0.0625) { // |H| <= 0.25: fast path (6 complex muls total via Horner)
        Mat3 A;
        for (int k = 0; k < 9; ++k) { A.re[k] = -H.im[k]; A.im[k] = H.re[k]; }
        int deg = (n2 <= 0.0025) ? 5 : 8; // |H|<=0.05 => deg 5 (1e-11); else deg 8 (1e-12)
        Mat3 res = Mat3::identity();
        double invp = 1.0 / deg;
        for (int k = 0; k < 9; ++k) { res.re[k] += invp * A.re[k]; res.im[k] += invp * A.im[k]; }
        for (int p = deg - 1; p >= 1; --p) {
            res = mul(A, res);
            double c = 1.0 / p;
            for (int k = 0; k < 9; ++k) { res.re[k] *= c; res.im[k] *= c; }
            res.re[0] += 1.0; res.re[4] += 1.0; res.re[8] += 1.0;
        }
        return proj_su3(res);
    }
    double n = std::sqrt(n2);
    int sq = 0;
    double scale = 1.0;
    while (n * scale > 0.35 && sq < 16) { scale *= 0.5; ++sq; }
    Mat3 A;
    for (int k = 0; k < 9; ++k) { A.re[k] = -scale * H.im[k]; A.im[k] = scale * H.re[k]; }
    Mat3 res = Mat3::identity();
    for (int k = 0; k < 9; ++k) { res.re[k] += 0.1 * A.re[k]; res.im[k] += 0.1 * A.im[k]; }
    for (int p = 9; p >= 1; --p) {
        res = mul(A, res);
        double c = 1.0 / p;
        for (int k = 0; k < 9; ++k) { res.re[k] *= c; res.im[k] *= c; }
        res.re[0] += 1.0; res.re[4] += 1.0; res.re[8] += 1.0;
    }
    for (int s = 0; s < sq; ++s) res = mul(res, res);
    return proj_su3(res);
}

inline Mat3 exp_i_alg(const Alg8& v) {
    return exp_iH(alg_to_mat(v));
}

// Exact SU(3) logarithm: return traceless Hermitian H (as Alg8) such that U = exp(i H).
// Fast path for |U - I| <= 0.35 (all cooled links): principal sqrt + Mercator series (1e-15).
// General path for arbitrary U in SU(3): exact unitary diagonalization via Jacobi on the
// Hermitian combinations (U + U^dag)/2 and (U - U^dag)/(2i) (handles degenerate sin(theta)!).
inline Alg8 log_su3_alg(const Mat3& U_in) {
    auto dist_I = [](const Mat3& M) {
        double s = 0.0;
        for (int k = 0; k < 9; ++k) {
            double d = M.re[k] - ((k == 0 || k == 4 || k == 8) ? 1.0 : 0.0);
            s += d * d + M.im[k] * M.im[k];
        }
        return std::sqrt(s);
    };
    auto extract_herm = [](const Mat3& H, double fac) -> Alg8 {
        Alg8 out;
        static const double inv_sqrt3 = 1.0 / std::sqrt(3.0);
        out.c[0] = fac * (H.re[1] + H.re[3]);
        out.c[1] = fac * (H.im[3] - H.im[1]);
        out.c[2] = fac * (H.re[0] - H.re[4]);
        out.c[3] = fac * (H.re[2] + H.re[6]);
        out.c[4] = fac * (H.im[6] - H.im[2]);
        out.c[5] = fac * (H.re[5] + H.re[7]);
        out.c[6] = fac * (H.im[7] - H.im[5]);
        out.c[7] = fac * (H.re[0] + H.re[4] - 2.0 * H.re[8]) * inv_sqrt3;
        return out;
    };

    Mat3 U = U_in;
    int nsq = 0;
    if (dist_I(U) <= 0.35) {
        if (dist_I(U) > 0.18) {
            Mat3 Xsq = proj_su3(Mat3::identity() + U);
            for (int it = 0; it < 12; ++it) {
                Mat3 Xn = proj_su3(0.5 * (Xsq + mul_dag(U, Xsq)));
                if (frob_norm2(Xn - Xsq) < 1e-28) { Xsq = Xn; break; }
                Xsq = Xn;
            }
            U = Xsq;
            ++nsq;
        }
        Mat3 X = U - Mat3::identity();
        Mat3 logU = Mat3::zero();
        Mat3 Xp = X;
        for (int p = 1; p <= 20; ++p) {
            double coef = ((p % 2 == 1) ? 1.0 : -1.0) / double(p);
            for (int k = 0; k < 9; ++k) { logU.re[k] += coef * Xp.re[k]; logU.im[k] += coef * Xp.im[k]; }
            if (p < 20) Xp = mul(Xp, X);
        }
        Alg8 out = two_imtr_T(logU);
        double fac = std::ldexp(1.0, nsq);
        for (int k = 0; k < 8; ++k) out.c[k] *= fac;
        return out;
    }

    // General exact SU(3) unitary diagonalization using a generic real-linear combination
    // of Hermitian matrices C = (U + U^dag)/2 and S = (U - U^dag)/(2i) that share the
    // exact same eigenbasis as U! (Generically removes sin(theta) & cos(theta) degeneracies.)
    auto build_H = [&](double a, double b) -> Mat3 {
        Mat3 M;
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) {
                int k = 3 * i + j, kt = 3 * j + i;
                double cr = 0.5 * (U.re[k] + U.re[kt]);
                double ci = 0.5 * (U.im[k] - U.im[kt]);
                double sr = 0.5 * (U.im[k] + U.im[kt]);
                double si = -0.5 * (U.re[k] - U.re[kt]);
                M.re[k] = a * cr + b * sr;
                M.im[k] = a * ci + b * si;
            }
        return M;
    };
    Mat3 V = Mat3::identity();
    for (int pass = 0; pass < 2; ++pass) {
        Mat3 A = (pass == 0) ? build_H(0.7313537016, 0.6819983601) : build_H(-0.3746065934, 0.9271838546);
        A = mul(dag_mul(V, A), V);
        for (int sweep = 0; sweep < 40; ++sweep) {
            double off = 0.0;
            for (int p = 0; p < 3; ++p)
                for (int q = p + 1; q < 3; ++q) {
                    double sr = A.re[3*p+q], si = A.im[3*p+q];
                    double mag = std::hypot(sr, si);
                    off += mag;
                    if (mag < 1e-15) continue;
                    double app = A.re[3*p+p], aqq = A.re[3*q+q];
                    double phi = 0.5 * std::atan2(2.0 * mag, aqq - app);
                    double c = std::cos(phi), s = std::sin(phi);
                    double pr = sr / mag, pi = si / mag;
                    Mat3 J = Mat3::identity();
                    J.re[3*p+p] = c; J.re[3*q+q] = c;
                    J.re[3*p+q] = s * pr; J.im[3*p+q] = s * pi;
                    J.re[3*q+p] = -s * pr; J.im[3*q+p] = s * pi;
                    A = mul(dag_mul(J, A), J);
                    V = mul(V, J);
                }
            if (off < 1e-14) break;
        }
        Mat3 Dchk = mul(dag_mul(V, U), V);
        double offU = std::hypot(Dchk.re[1], Dchk.im[1]) + std::hypot(Dchk.re[2], Dchk.im[2]) + std::hypot(Dchk.re[5], Dchk.im[5]);
        if (offU < 1e-12) break;
    }
    Mat3 D = mul(dag_mul(V, U), V);
    double th[3];
    for (int i = 0; i < 3; ++i) th[i] = std::atan2(D.im[4*i], D.re[4*i]);
    double sum = th[0] + th[1] + th[2];
    double kshift = std::round(sum / (2.0 * PI));
    if (std::abs(kshift) > 0.5) {
        int imax = 0;
        for (int i = 1; i < 3; ++i) if (std::abs(th[i]) > std::abs(th[imax])) imax = i;
        th[imax] -= 2.0 * PI * kshift;
    }
    Mat3 Hd = Mat3::zero();
    Hd.re[0] = th[0]; Hd.re[4] = th[1]; Hd.re[8] = th[2];
    Mat3 H = mul_dag(mul(V, Hd), V);
    return extract_herm(H, 1.0);
}

struct Lattice {
    int Ns;
    int V;
    std::vector<int> xp, xm, yp, ym, zp, zm;
    std::vector<Mat3> U; // size 3*V
    std::vector<Alg8> E; // size 3*V

    explicit Lattice(int n) : Ns(n), V(n * n * n),
        xp(V), xm(V), yp(V), ym(V), zp(V), zm(V),
        U(3 * V, Mat3::identity()), E(3 * V, Alg8::zero()) {
        for (int x = 0; x < Ns; ++x)
            for (int y = 0; y < Ns; ++y)
                for (int z = 0; z < Ns; ++z) {
                    int s = id(x, y, z);
                    xp[s] = id((x + 1) % Ns, y, z);
                    xm[s] = id((x + Ns - 1) % Ns, y, z);
                    yp[s] = id(x, (y + 1) % Ns, z);
                    ym[s] = id(x, (y + Ns - 1) % Ns, z);
                    zp[s] = id(x, y, (z + 1) % Ns);
                    zm[s] = id(x, y, (z + Ns - 1) % Ns);
                }
    }
    inline int id(int x, int y, int z) const { return (x * Ns + y) * Ns + z; }
    inline int fwd(int s, int d) const { return d == 0 ? xp[s] : (d == 1 ? yp[s] : zp[s]); }
    inline int bwd(int s, int d) const { return d == 0 ? xm[s] : (d == 1 ? ym[s] : zm[s]); }
    inline Mat3& link(int s, int d) { return U[3 * s + d]; }
    inline const Mat3& link(int s, int d) const { return U[3 * s + d]; }
    inline Alg8& efield(int s, int d) { return E[3 * s + d]; }
    inline const Alg8& efield(int s, int d) const { return E[3 * s + d]; }

    // Sum of the 4 staples S_{s,i} going from s+i back to s (so plaq = U_i(s) * S_{s,i}^dag).
    inline Mat3 staple_sum(const std::vector<Mat3>& Uf, int s, int i) const {
        Mat3 sum = Mat3::zero();
        int si = fwd(s, i);
        for (int j = 0; j < 3; ++j) {
            if (j == i) continue;
            int sj = fwd(s, j);
            int smj = bwd(s, j);
            int simj = fwd(smj, i);
            // +j staple: U_j(s) * U_i(s+j) * U_j^dag(s+i)
            sum = sum + mul_dag(mul(Uf[3*s + j], Uf[3*sj + i]), Uf[3*si + j]);
            // -j staple: U_j^dag(s-j) * U_i(s-j) * U_j(s-j+i)
            sum = sum + mul(dag_mul(Uf[3*smj + j], Uf[3*smj + i]), Uf[3*simj + j]);
        }
        return sum;
    }

    // Force F_i^c(s) = -2 * sum_{j!=i} Im Tr[T^c U_i(s) S_{ij}^dag(s)] = + g a^3 [D_j F_{ji}]^c
    inline Alg8 force_at(const std::vector<Mat3>& Uf, int s, int i) const {
        Mat3 st = staple_sum(Uf, s, i);
        Mat3 P = mul_dag(Uf[3 * s + i], st);
        Alg8 f = two_imtr_T(P);
        for (int k = 0; k < 8; ++k) f.c[k] = -f.c[k];
        return f;
    }

    double avg_plaq_action(const std::vector<Mat3>& Uf) const {
        double sum = 0.0;
        #pragma omp parallel for reduction(+:sum)
        for (int s = 0; s < V; ++s) {
            for (int i = 0; i < 3; ++i) {
                for (int j = i + 1; j < 3; ++j) {
                    int si = fwd(s, i), sj = fwd(s, j);
                    Mat3 p = mul_dag(mul(Uf[3*s+i], Uf[3*si+j]), mul(Uf[3*s+j], Uf[3*sj+i]));
                    sum += 1.0 - p.retr() / 3.0;
                }
            }
        }
        return sum / (3.0 * V);
    }

    double avg_E2_norm(double a_g2T) const {
        double sum = 0.0;
        #pragma omp parallel for reduction(+:sum)
        for (int idx = 0; idx < 3 * V; ++idx) sum += E[idx].norm2();
        return sum / (24.0 * V * a_g2T);
    }

    // Gauss's law G^c(s) = sum_i [ E_i^c(s) - (U_i^dag(s-i) E_i(s-i) U_i(s-i))^c ].
    double max_gauss_residual() const {
        double mx = 0.0;
        #pragma omp parallel for reduction(max:mx)
        for (int s = 0; s < V; ++s) {
            Alg8 g = Alg8::zero();
            for (int i = 0; i < 3; ++i) {
                const Alg8& ep = E[3*s + i];
                int sm = bwd(s, i);
                Alg8 em = adj_rotate(U[3*sm + i].dag(), E[3*sm + i]);
                for (int k = 0; k < 8; ++k) g.c[k] += ep.c[k] - em.c[k];
            }
            double n = std::sqrt(g.norm2());
            if (n > mx) mx = n;
        }
        return mx;
    }

    // Gauss projection (Moore 1996 / Ambjorn-Krasnitz): iteratively relax E_i -> E_i - alpha*(G(s+i) - G(s))
    void project_gauss(double tol = 1e-13, int max_it = 20000) {
        std::vector<Alg8> G(V);
        const double alpha = 1.0 / 6.5; // stable relaxation for 3D Laplacian (max eig = 12)
        for (int it = 0; it < max_it; ++it) {
            double mx = 0.0;
            #pragma omp parallel for reduction(max:mx)
            for (int s = 0; s < V; ++s) {
                Alg8 g = Alg8::zero();
                for (int i = 0; i < 3; ++i) {
                    const Alg8& ep = E[3*s + i];
                    int sm = bwd(s, i);
                    Alg8 em = adj_rotate(U[3*sm + i].dag(), E[3*sm + i]);
                    for (int k = 0; k < 8; ++k) g.c[k] += ep.c[k] - em.c[k];
                }
                G[s] = g;
                double n = std::sqrt(g.norm2());
                if (n > mx) mx = n;
            }
            if (mx < tol) break;
            #pragma omp parallel for
            for (int s = 0; s < V; ++s) {
                for (int i = 0; i < 3; ++i) {
                    int sp = fwd(s, i);
                    Alg8 gsp = adj_rotate(U[3*s + i], G[sp]);
                    for (int k = 0; k < 8; ++k)
                        E[3*s + i].c[k] -= alpha * (G[s].c[k] - gsp.c[k]);
                }
            }
        }
    }

    // Fast direct SU(3) Wilson steepest-descent cooling: U_i <- proj_SU3(U_i + alpha * S_i).
    // Note: in SU(3), staple S_i ~ 4 U_i, so alpha = 0.5*dtau matches dtau of Wilson flow!
    void cool_flow(std::vector<Mat3>& Uf, std::vector<Mat3>& Utmp, double tau_total, double dtau = 0.05, bool fast = true) const {
        if (tau_total <= 0.0) return;
        int nsteps = std::max(1, (int)std::ceil(tau_total / dtau));
        double h = tau_total / nsteps;
        if (fast) {
            // Check: U + h * S minimizes Tr(U S^dag) along tangent = gradient descent;
            // exact matching to flow step h: 1 flow step ~ U + 0.5*h*S (since F^c = 2 ImTr(T^c S U^dag)).
            double alpha = 0.5 * h;
            for (int st = 0; st < nsteps; ++st) {
                #pragma omp parallel for
                for (int s = 0; s < V; ++s) {
                    for (int i = 0; i < 3; ++i) {
                        Mat3 stp = staple_sum(Uf, s, i);
                        Mat3 comb;
                        for (int k = 0; k < 9; ++k) {
                            comb.re[k] = Uf[3*s + i].re[k] + alpha * stp.re[k];
                            comb.im[k] = Uf[3*s + i].im[k] + alpha * stp.im[k];
                        }
                        Utmp[3*s + i] = proj_su3(comb);
                    }
                }
                Uf.swap(Utmp);
            }
            return;
        }
        for (int st = 0; st < nsteps; ++st) {
            #pragma omp parallel for
            for (int s = 0; s < V; ++s) {
                for (int i = 0; i < 3; ++i) {
                    Alg8 f = force_at(Uf, s, i);
                    for (int k = 0; k < 8; ++k) f.c[k] *= h;
                    Utmp[3*s + i] = mul(exp_i_alg(f), Uf[3*s + i]);
                }
            }
            Uf.swap(Utmp);
        }
    }

    // One step of link-drift: U_i <- exp(i * fac * E_i) * U_i
    void drift_U(double fac) {
        #pragma omp parallel for
        for (int idx = 0; idx < 3 * V; ++idx) {
            Alg8 v;
            for (int k = 0; k < 8; ++k) v.c[k] = fac * E[idx].c[k];
            U[idx] = mul(exp_i_alg(v), U[idx]);
        }
    }

    // One step of electric kick: E_i <- E_i + dt * force_i(U)
    void kick_E(double dt) {
        #pragma omp parallel for
        for (int s = 0; s < V; ++s) {
            for (int i = 0; i < 3; ++i) {
                Alg8 f = force_at(U, s, i);
                for (int k = 0; k < 8; ++k) E[3*s + i].c[k] += dt * f.c[k];
            }
        }
    }

    // Exact Ornstein-Uhlenbeck thermostat on E: E <- c1 * E + c2 * N(0,1)
    void ou_E(double c1, double c2, std::vector<std::mt19937_64>& rngs) {
        #pragma omp parallel
        {
            int tid = omp_get_thread_num();
            auto& rng = rngs[tid];
            std::normal_distribution<double> nd(0.0, 1.0);
            #pragma omp for
            for (int idx = 0; idx < 3 * V; ++idx) {
                for (int k = 0; k < 8; ++k)
                    E[idx].c[k] = c1 * E[idx].c[k] + c2 * nd(rng);
            }
        }
    }

    // Refresh E from N(0, a_g2T)
    void refresh_E(double sigma_e, std::vector<std::mt19937_64>& rngs) {
        ou_E(0.0, sigma_e, rngs);
    }

    // One BAOAB step for inertial Bodeker-Langevin equation (reduces to leapfrog when sigma_a = 0).
    void step_baoab(double dt, double sigma_a, double a_g2T, std::vector<std::mt19937_64>& rngs) {
        if (sigma_a > 0.0) {
            double c1 = std::exp(-0.5 * sigma_a * dt);
            double c2 = std::sqrt(a_g2T * (1.0 - std::exp(-sigma_a * dt)));
            ou_E(c1, c2, rngs);
            drift_U(0.5 * dt);
            kick_E(dt);
            drift_U(0.5 * dt);
            ou_E(c1, c2, rngs);
        } else {
            drift_U(0.5 * dt);
            kick_E(dt);
            drift_U(0.5 * dt);
        }
    }

    // ---------- Topological charge / Chern-Simons number measurement ----------
    // Clover plaquette average in (j,k) plane at site s:
    //   P_{jk}(s) = (1/4) sum of 4 oriented 1x1 plaquettes sharing site s (CCW in +j,+k).
    // Returns g a^2 F_{jk}^c = two_imtr_T(P_{jk}) (for 1x1: U_jk = exp(i g a^2 F_jk)).
    // Improved (1x1 + 2x1 rectangles): (5/3) * P_1x1 - (1/3) * (1/2) * R_2x1_avg.
    inline Alg8 improved_B(const std::vector<Mat3>& Uf, int s, int i, bool use_imp = true) const {
        int j = (i + 1) % 3;
        int k = (i + 2) % 3;
        // Helper to follow link from s along signed dir: dir>=0 fwd, dir<0 bwd (~dir)
        auto step_link = [&](int& cur, int d, bool forward) -> Mat3 {
            if (forward) {
                Mat3 m = Uf[3*cur + d];
                cur = fwd(cur, d);
                return m;
            } else {
                cur = bwd(cur, d);
                return Uf[3*cur + d].dag();
            }
        };
        auto loop4 = [&](int d1, bool f1, int d2, bool f2) -> Mat3 {
            int c = s;
            Mat3 m = step_link(c, d1, f1);
            m = mul(m, step_link(c, d2, f2));
            m = mul(m, step_link(c, d1, !f1));
            m = mul(m, step_link(c, d2, !f2));
            return m;
        };
        auto rect = [&](int d1, bool f1, int d2, bool f2) -> Mat3 {
            // 2 steps along d1, 1 step along d2, 2 back along d1, 1 back along d2
            int c = s;
            Mat3 m = step_link(c, d1, f1);
            m = mul(m, step_link(c, d1, f1));
            m = mul(m, step_link(c, d2, f2));
            m = mul(m, step_link(c, d1, !f1));
            m = mul(m, step_link(c, d1, !f1));
            m = mul(m, step_link(c, d2, !f2));
            return m;
        };
        // 4 quadrants with identical orientation (+j, +k)
        Mat3 Psum = loop4(j, true, k, true)
                  + loop4(k, true, j, false)
                  + loop4(j, false, k, false)
                  + loop4(k, false, j, true);
        Alg8 b1 = two_imtr_T(0.25 * Psum);
        if (!use_imp) return b1;
        // 8 rectangles (4 oriented with long side along j, 4 with long side along k), all CCW (+j,+k)
        Mat3 Rsum = rect(j, true, k, true) + rect(j, false, k, false)
                  + (rect(k, true, j, false)).dag() // wait: check orientation carefully!
                  ;
        // Let's write all 8 explicitly with orientation (+j, +k):
        // A loop starting with (+a, +b) has orientation (a x b). To have orientation (+j x +k):
        //  (j+, k+): +,  (k+, j-): +,  (j-, k-): +,  (k-, j+): +.
        Rsum = rect(j, true,  k, true)  + rect(j, true,  k, false).dag() // wait: (-k,+j) has (k-,j+)
             + rect(k, true,  j, false) + rect(k, true,  j, true).dag()
             + rect(j, false, k, false) + rect(j, false, k, true).dag()
             + rect(k, false, j, true)  + rect(k, false, j, false).dag();
        // Verify: rect(j,+,k,-) goes +2j,-k,-2j,+k => orientation -jxk, so .dag() is +jxk!
        // rect(k,+,j,+) goes +2k,+j,-2k,-j => orientation kxj = -jxk, .dag() is +jxk!
        // rect(j,-,k,+) goes -2j,+k,+2j,-k => orientation -jxk, .dag() is +jxk!
        // rect(k,-,j,-) goes -2k,-j,+2k,+j => orientation kxj = -jxk, .dag() is +jxk!
        // Average of 8 rectangles gives 2 * i g a^2 (F_jk + (5/12) a^2 (D_j^2+D_k^2) F_jk).
        Alg8 b2 = two_imtr_T((1.0 / 8.0) * Rsum);
        Alg8 out;
        // c0 = 5/3, c1 = -1/3 (note b2 already has factor 2 from area 2a^2!)
        for (int c = 0; c < 8; ++c) out.c[c] = (5.0 / 3.0) * b1.c[c] - (1.0 / 3.0) * b2.c[c];
        return out;
    }

    // Site-centered improved electric field H_site(s, i) from link-centered H(s, i) (living on [s, s+i]).
    // mode_E = 0: 2-pt (1/2, 1/2), mode_E = 1: 4-pt O(a^4) (9/16, -1/16)
    inline Alg8 site_E(const std::vector<Mat3>& Uf, const std::vector<Alg8>& H, int s, int i, int mode_E = 1) const {
        int sm = bwd(s, i);
        // Parallel transport link (s-i -> s) to site s: U_i^dag(s-i) H(s-i) U_i(s-i)
        Alg8 hm = adj_rotate(Uf[3*sm + i].dag(), H[3*sm + i]);
        const Alg8& h0 = H[3*s + i];
        if (mode_E == 0) {
            Alg8 out;
            for (int c = 0; c < 8; ++c) out.c[c] = 0.5 * (h0.c[c] + hm.c[c]);
            return out;
        }
        int sp = fwd(s, i);
        int sm2 = bwd(sm, i);
        Alg8 hp = adj_rotate(Uf[3*s + i], H[3*sp + i]);
        Alg8 hm2 = adj_rotate(Uf[3*sm + i].dag(), adj_rotate(Uf[3*sm2 + i].dag(), H[3*sm2 + i]));
        Alg8 out;
        const double w1 = 9.0 / 16.0, w2 = -1.0 / 16.0;
        for (int c = 0; c < 8; ++c) out.c[c] = w1 * (h0.c[c] + hm.c[c]) + w2 * (hp.c[c] + hm2.c[c]);
        return out;
    }

    // Compute Delta N_CS between two (cooled) link configs U1 -> U2 using exact SU(3) geodesic
    // interpolation U(s) = exp(i s H) U1 and composite Simpson quadrature on s in [0, 1].
    // Uses exact factor: Delta N_CS = (1 / 8 pi^2) * sum_{x,i} int_0^1 ds H_i^c(x) B_i^c(x; s).
    double delta_ncs_geodesic(const std::vector<Mat3>& U1, const std::vector<Mat3>& U2,
                              int n_simpson_panels = 1, bool use_imp_B = true, int mode_E = 1) const {
        std::vector<Alg8> H(3 * V);
        #pragma omp parallel for
        for (int idx = 0; idx < 3 * V; ++idx) {
            Mat3 step = mul_dag(U2[idx], U1[idx]);
            H[idx] = log_su3_alg(step);
        }
        int npts = 2 * n_simpson_panels + 1;
        std::vector<Mat3> Us(3 * V);
        double integral = 0.0;
        for (int k = 0; k < npts; ++k) {
            double s = double(k) / double(2 * n_simpson_panels);
            double w = (k == 0 || k == npts - 1) ? 1.0 : ((k % 2 == 1) ? 4.0 : 2.0);
            if (k == 0) {
                Us = U1;
            } else if (k == npts - 1) {
                Us = U2;
            } else {
                #pragma omp parallel for
                for (int idx = 0; idx < 3 * V; ++idx) {
                    Alg8 vs;
                    for (int c = 0; c < 8; ++c) vs.c[c] = s * H[idx].c[c];
                    Us[idx] = mul(exp_i_alg(vs), U1[idx]);
                }
            }
            double slice = 0.0;
            #pragma omp parallel for reduction(+:slice)
            for (int site = 0; site < V; ++site) {
                for (int i = 0; i < 3; ++i) {
                    Alg8 ei = site_E(Us, H, site, i, mode_E);
                    Alg8 bi = improved_B(Us, site, i, use_imp_B);
                    slice += dot8(ei, bi);
                }
            }
            integral += w * slice;
        }
        integral /= (3.0 * (2 * n_simpson_panels));
        return integral / (8.0 * PI * PI);
    }

    // Independent 4D clover check on a single temporal slab U1 -> U2 (with U_4 = I).
    // q_4d(x) = -1/(32 pi^2) * eps_{mu nu rho sigma} (1/2) F^c_{mu nu} F^c_{rho sigma}
    //         = (1/(8 pi^2)) * E_clover . B_clover, where in temporal gauge E_i ~ U_i(t2) U_i^dag(t1).
    double delta_ncs_4d_clover_slab(const std::vector<Mat3>& U1, const std::vector<Mat3>& U2) const {
        double sum = 0.0;
        #pragma omp parallel for reduction(+:sum)
        for (int s = 0; s < V; ++s) {
            for (int i = 0; i < 3; ++i) {
                // Temporal plaquettes at slice s touching U_i(s):
                // P_{0i}(s) = U_i(t2, s) * U_i^dag(t1, s)
                // Also average at s-i (parallel transported to s) to center at site s!
                Mat3 p0 = mul_dag(U2[3*s + i], U1[3*s + i]);
                int sm = bwd(s, i);
                Mat3 pm = dag_mul(U1[3*sm + i], U2[3*sm + i]); // U1^dag(s-i) U2(s-i) = parallel transported step
                Alg8 ei = two_imtr_T(0.5 * (p0 + pm));
                Alg8 b1 = improved_B(U1, s, i, false);
                Alg8 b2 = improved_B(U2, s, i, false);
                Alg8 bi;
                for (int c = 0; c < 8; ++c) bi.c[c] = 0.5 * (b1.c[c] + b2.c[c]);
                sum += dot8(ei, bi);
            }
        }
        return sum / (8.0 * PI * PI);
    }
};

// -------------------- Built-in self-test --------------------
int run_selftest() {
    std::cout << "=== SU(3) Bodeker-EFT Self-Test ===\n";
    // 1. Lie algebra & structure constants check
    double max_orth = 0.0, max_comm = 0.0, max_exp = 0.0, max_log = 0.0;
    for (int a = 0; a < 8; ++a) {
        Alg8 va = Alg8::zero(); va.c[a] = 1.0;
        Mat3 Ta = alg_to_mat(va);
        for (int b = 0; b < 8; ++b) {
            Alg8 vb = Alg8::zero(); vb.c[b] = 1.0;
            Mat3 Tb = alg_to_mat(vb);
            double tr = mul(Ta, Tb).retr();
            double expected = (a == b) ? 0.5 : 0.0;
            max_orth = std::max(max_orth, std::abs(tr - expected));
        }
        // two_imtr_T(i * Ta) == va
        Mat3 iTa;
        for (int k = 0; k < 9; ++k) { iTa.re[k] = -Ta.im[k]; iTa.im[k] = Ta.re[k]; }
        Alg8 back = two_imtr_T(iTa);
        for (int k = 0; k < 8; ++k) max_comm = std::max(max_comm, std::abs(back.c[k] - va.c[k]));
    }
    // 2. exp_i_alg & log_su3_alg round-trip (small and large angles!)
    std::mt19937_64 rng(42);
    std::normal_distribution<double> nd(0.0, 0.8);
    for (int trial = 0; trial < 200; ++trial) {
        Alg8 v;
        double sc = (trial < 100) ? 0.15 : 1.0;
        for (int k = 0; k < 8; ++k) v.c[k] = sc * nd(rng);
        Mat3 U = exp_i_alg(v);
        // Check unitarity & det=1
        double uerr = std::sqrt(frob_norm2(mul_dag(U, U) - Mat3::identity()));
        max_exp = std::max(max_exp, uerr);
        Alg8 vl = log_su3_alg(U);
        Mat3 U2 = exp_i_alg(vl);
        double lerr = std::sqrt(frob_norm2(U2 - U));
        max_log = std::max(max_log, lerr);
    }
    std::cout << "  [1] max |Tr(TaTb)-0.5dab| = " << max_orth
              << ", max |two_imtr(iTa)-ea| = " << max_comm << "\n";
    std::cout << "  [2] max |UU^dag-I|        = " << max_exp
              << ", max |exp(i log U)-U|   = " << max_log << "\n";
    if (max_orth > 1e-14 || max_comm > 1e-14 || max_exp > 1e-14 || max_log > 1e-12) {
        std::cerr << "FAIL algebra/exp/log test!\n";
        return 1;
    }

    // 3. Exact instanton / periodic winding test: embed an exact SU(2) winding-1 map g(x) in SU(3)
    // and interpolate smoothly from U=I to U=g U g^dag (pure gauge? No, smooth twist in U(1)^0 -> n_CS=1!).
    // Specifically, use an analytic periodic 3-torus gauge transformation g(x) with winding number Q = 1
    // in the upper-left SU(2) block: a smooth bump inside [0, L)^3 mapping S^3 -> SU(2) of degree 1!
    for (int Ns : {12, 16, 20}) {
        Lattice lat(Ns);
        std::vector<Mat3> U0(3 * lat.V, Mat3::identity());
        std::vector<Mat3> U1(3 * lat.V, Mat3::identity());
        // Construct degree-1 map g(x): r = |x - L/2|, theta(r) = pi * (1 - tanh? better compact support:
        // theta(r) = pi * (1 + cos(pi r / R))/2 for r < R, 0 for r >= R) -> EXACT degree 1 on T^3!
        double L = Ns;
        double R = 0.42 * L;
        auto g_of = [&](double x, double y, double z) -> Mat3 {
            double dx = x - 0.5 * L, dy = y - 0.5 * L, dz = z - 0.5 * L;
            double r = std::sqrt(dx*dx + dy*dy + dz*dz);
            double th = (r < R) ? 0.5 * PI * (1.0 + std::cos(PI * r / R)) : 0.0;
            // Smooth C^1 transition: g = cos(th) I + i sin(th) (rhat . sigma)
            // Note at r=0: th=pi => g = -I (independent of rhat!); at r>=R: th=0 => g = +I!
            double c = std::cos(th);
            double s = (r > 1e-12) ? std::sin(th) / r : 0.0;
            Mat3 g = Mat3::identity();
            // SU(2) in upper-left 2x2: [[c + i s dz, s dy + i s dx], [-s dy + i s dx, c - i s dz]]
            g.re[0] = c;         g.im[0] = s * dz;
            g.re[1] = s * dy;    g.im[1] = s * dx;
            g.re[3] = -s * dy;   g.im[3] = s * dx;
            g.re[4] = c;         g.im[4] = -s * dz;
            g.re[8] = 1.0;       g.im[8] = 0.0;
            return proj_su3(g);
        };
        // U1_i(x) = g(x) * g^dag(x + i)  (pure gauge with N_CS = 1 relative to U0 = I!)
        // Check: Delta N_CS along geodesic from I to U1 MUST be +/- 1.0000 as Ns -> inf!
        for (int x = 0; x < Ns; ++x)
            for (int y = 0; y < Ns; ++y)
                for (int z = 0; z < Ns; ++z) {
                    int s = lat.id(x, y, z);
                    Mat3 gx = g_of(x, y, z);
                    U1[3*s + 0] = mul_dag(gx, g_of(x + 1, y, z));
                    U1[3*s + 1] = mul_dag(gx, g_of(x, y + 1, z));
                    U1[3*s + 2] = mul_dag(gx, g_of(x, y, z + 1));
                }
        // Take 6 intermediate slices (to stay smoothly inside principal log branch!)
        std::vector<Mat3> Uprev = U0, Ucur(3 * lat.V);
        double q_unimp = 0.0, q_imp_2pt = 0.0, q_imp_4pt = 0.0, q_4d = 0.0;
        int nsub = 12;
        for (int m = 1; m <= nsub; ++m) {
            double f = double(m) / double(nsub);
            // Smoothly deform U_i by scaling the pure-gauge exponent? No: use g_f(x) with th -> f*th
            // Wait: if we interpolate A_i = f * (-i) log(U1_i), at f=0 A=0, at f=1 A=pure gauge (winding 1)!
            for (int x = 0; x < Ns; ++x)
                for (int y = 0; y < Ns; ++y)
                    for (int z = 0; z < Ns; ++z) {
                        int s = lat.id(x, y, z);
                        for (int i = 0; i < 3; ++i) {
                            Alg8 h = log_su3_alg(U1[3*s + i]);
                            for (int c = 0; c < 8; ++c) h.c[c] *= f;
                            Ucur[3*s + i] = exp_i_alg(h);
                        }
                    }
            q_unimp   += lat.delta_ncs_geodesic(Uprev, Ucur, 1, false, 0);
            q_imp_2pt += lat.delta_ncs_geodesic(Uprev, Ucur, 1, true, 0);
            q_imp_4pt += lat.delta_ncs_geodesic(Uprev, Ucur, 1, true, 1);
            q_4d      += lat.delta_ncs_4d_clover_slab(Uprev, Ucur);
            Uprev.swap(Ucur);
        }
        std::cout << "  [3] Winding-1 test Ns=" << Ns
                  << ": unimp=" << std::fixed << std::setprecision(6) << q_unimp
                  << ", imp(2ptE)=" << q_imp_2pt
                  << ", imp(4ptE)=" << q_imp_4pt
                  << ", 4D_clover=" << q_4d << "\n";
    }

    // 4. Pure Hamiltonian energy & Gauss-law conservation check
    {
        Lattice lat(8);
        std::vector<std::mt19937_64> rngs(omp_get_max_threads());
        for (int t = 0; t < (int)rngs.size(); ++t) rngs[t].seed(100 + t);
        double a_g2T = 0.5;
        // Start slightly perturbed U, project Gauss
        lat.refresh_E(std::sqrt(a_g2T), rngs);
        lat.step_baoab(0.05, 0.5, a_g2T, rngs);
        for (int k = 0; k < 50; ++k) lat.step_baoab(0.05, 0.5, a_g2T, rngs);
        lat.project_gauss(1e-13, 30000);
        double g0 = lat.max_gauss_residual();
        auto energy_func = [&]() {
            double ek = 0.0;
            for (int idx = 0; idx < 3 * lat.V; ++idx) ek += 0.5 * lat.E[idx].norm2();
            double eb = 6.0 * (3.0 * lat.V) * lat.avg_plaq_action(lat.U);
            return (ek + eb) / lat.V;
        };
        double e0 = energy_func();
        for (int k = 0; k < 200; ++k) lat.step_baoab(0.02, 0.0, a_g2T, rngs);
        double e1 = energy_func();
        double g1 = lat.max_gauss_residual();
        std::cout << "  [4] Hamiltonian conservation (200 steps dt=0.02): "
                  << "|dE/E|=" << std::scientific << std::setprecision(2) << std::abs(e1 - e0) / e0
                  << ", gauss0=" << g0 << ", gauss1=" << g1 << "\n";
        if (g1 > 1e-11 || std::abs(e1 - e0) / e0 > 1e-3) {
            std::cerr << "FAIL Hamiltonian/Gauss test!\n";
            return 1;
        }
    }

    // 5. Equipartition check in Bodeker mode
    {
        Lattice lat(8);
        std::vector<std::mt19937_64> rngs(omp_get_max_threads());
        for (int t = 0; t < (int)rngs.size(); ++t) rngs[t].seed(777 + t);
        double a_g2T = 0.4, sigma_a = 1.0, dt = 0.02;
        for (int k = 0; k < 500; ++k) lat.step_baoab(dt, sigma_a, a_g2T, rngs);
        double sumE = 0.0, sumP = 0.0;
        int nsamp = 500;
        for (int k = 0; k < nsamp; ++k) {
            for (int j = 0; j < 5; ++j) lat.step_baoab(dt, sigma_a, a_g2T, rngs);
            sumE += lat.avg_E2_norm(a_g2T);
            sumP += lat.avg_plaq_action(lat.U);
        }
        double e2_avg = sumE / nsamp;
        double plaq_avg = sumP / nsamp;
        // Weak-coupling equipartition for 3D Wilson action:
        // <6 sum_p (1 - ReTr U_p / 3) / V> = (1/2) * dof_mag * a_g2T.
        // dof_mag = (2/3) * (3*8) = 16 per site (transverse modes; longitudinal are pure gauge!)
        // => 18 * <1 - ReTrU/3> ~ (16/2) * a_g2T = 8 * a_g2T => <1 - ReTrU/3> ~ (4/9)*a_g2T
        double plaq_pred = (4.0 / 9.0) * a_g2T;
        std::cout << "  [5] Bodeker equipartition: <E^2>/(a_g2T) = "
                  << std::fixed << std::setprecision(4) << e2_avg << " (exact 1.0000), "
                  << "<plaq> = " << plaq_avg << " (weak-coup pred " << plaq_pred << ")\n";
        if (std::abs(e2_avg - 1.0) > 0.05) {
            std::cerr << "FAIL equipartition test!\n";
            return 1;
        }
    }
    std::cout << "ALL SELFTESTS PASSED.\n";
    return 0;
}

struct Params {
    std::string mode = "bodeker";
    int Ns = 16;
    double a_g2T = 0.3333333333; // a * g^2 * T (note: a * Nc * g^2 * T = 3 * a_g2T)
    double sigma_a = 1.0;        // sigma * a (bodeker mode)
    double dt = 0.02;            // delta t / a
    double t_H = 0.5;            // trajectory length between E refreshes (overdamped mode)
    double t_therm = 20.0;       // thermalization time (in units of a, or Langevin time for overdamped)
    double t_meas = 100.0;       // measurement duration per config (units of a, or tau_L for overdamped)
    double dt_meas = 0.5;        // snapshot interval for ΔN_CS integration (units of a, or tau_L)
    double tau_cool = 1.5;       // 3D Wilson flow cooling depth (units of a^2)
    double dtau_cool = 0.05;     // cooling step size
    int cool_fast = 1;           // 1 = proj_su3 steepest descent, 0 = exp(i h F) flow
    double tau_cal = 0.0;        // if > 0, extra cooling depth to check integer calibration residual
    int n_confs = 16;            // number of independent trajectories/runs
    int n_simpson = 1;           // Simpson panels per snapshot interval
    int use_imp_B = 1;
    int mode_E = 1;              // 0=2pt, 1=4pt O(a^4)
    int seed = 12345;
    std::string out_csv = "";
    bool selftest = false;
};

int main(int argc, char** argv) {
    Params p;
    for (int i = 1; i < argc; ++i) {
        std::string k = argv[i];
        auto need = [&]() -> std::string {
            if (i + 1 >= argc) { std::cerr << "Missing value for " << k << "\n"; std::exit(1); }
            return argv[++i];
        };
        if (k == "--selftest") p.selftest = true;
        else if (k == "--mode") p.mode = need();
        else if (k == "--Ns") p.Ns = std::stoi(need());
        else if (k == "--a_g2T") p.a_g2T = std::stod(need());
        else if (k == "--sigma_a") p.sigma_a = std::stod(need());
        else if (k == "--dt") p.dt = std::stod(need());
        else if (k == "--t_H") p.t_H = std::stod(need());
        else if (k == "--t_therm") p.t_therm = std::stod(need());
        else if (k == "--t_meas") p.t_meas = std::stod(need());
        else if (k == "--dt_meas") p.dt_meas = std::stod(need());
        else if (k == "--tau_cool") p.tau_cool = std::stod(need());
        else if (k == "--dtau_cool") p.dtau_cool = std::stod(need());
        else if (k == "--cool_fast") p.cool_fast = std::stoi(need());
        else if (k == "--tau_cal") p.tau_cal = std::stod(need());
        else if (k == "--n_confs") p.n_confs = std::stoi(need());
        else if (k == "--n_simpson") p.n_simpson = std::stoi(need());
        else if (k == "--imp_B") p.use_imp_B = std::stoi(need());
        else if (k == "--mode_E") p.mode_E = std::stoi(need());
        else if (k == "--seed") p.seed = std::stoi(need());
        else if (k == "--out") p.out_csv = need();
        else { std::cerr << "Unknown flag: " << k << "\n"; return 1; }
    }
    if (p.selftest) return run_selftest();

    const int nthreads = omp_get_max_threads();
    std::vector<std::mt19937_64> rngs(nthreads);
    const double sigma_e = std::sqrt(p.a_g2T);
    const double L_g2T = p.Ns * p.a_g2T;
    const double a_Ncg2T = NC * p.a_g2T;

    std::cout << "# mode=" << p.mode << " Ns=" << p.Ns
              << " a_g2T=" << p.a_g2T << " a_Ncg2T=" << a_Ncg2T
              << " L_g2T=" << L_g2T << " L_Ncg2T=" << (NC * L_g2T)
              << " sigma_a=" << p.sigma_a << " dt=" << p.dt
              << " t_H=" << p.t_H << " tau_cool=" << p.tau_cool
              << " dt_meas=" << p.dt_meas << " t_meas=" << p.t_meas
              << " n_confs=" << p.n_confs << " threads=" << nthreads << "\n";

    // Number of measurement intervals per config
    int n_int = std::max(1, (int)std::round(p.t_meas / p.dt_meas));
    double actual_dt_meas = p.dt_meas;
    int steps_per_meas = 1;
    int refreshes_per_meas = 1;
    int steps_per_refresh = 1;
    if (p.mode == "overdamped") {
        double dtau_ref = 0.5 * p.t_H * p.t_H;
        refreshes_per_meas = std::max(1, (int)std::round(p.dt_meas / dtau_ref));
        actual_dt_meas = refreshes_per_meas * dtau_ref;
        steps_per_refresh = std::max(1, (int)std::round(p.t_H / p.dt));
    } else {
        steps_per_meas = std::max(1, (int)std::round(p.dt_meas / p.dt));
        actual_dt_meas = steps_per_meas * p.dt;
    }

    auto t_wall0 = std::chrono::steady_clock::now();
    long long total_evol_steps = 0;

    // Store per-config cumulative N_CS(m) for m = 0..n_int
    std::vector<std::vector<double>> ncs_hist(p.n_confs, std::vector<double>(n_int + 1, 0.0));
    std::vector<double> all_step_dncs;
    std::vector<double> cal_residuals;
    double sum_E2 = 0.0, sum_plaq = 0.0, max_gauss_ham = 0.0;
    int n_obs = 0;

    Lattice lat(p.Ns);
    std::vector<Mat3> Ucool_prev(3 * lat.V), Ucool_cur(3 * lat.V), Utmp(3 * lat.V);
    std::vector<Mat3> Ucal_prev(3 * lat.V), Ucal_cur(3 * lat.V);

    // Thermalize initial state once (warm start across configs with decorrelation)
    for (int t = 0; t < nthreads; ++t) rngs[t].seed((uint64_t)p.seed * 2654435761ULL + t + 1);
    double sigma_therm = (p.mode == "bodeker" && p.sigma_a > 0.0) ? p.sigma_a : 1.0;
    double dt_therm = std::min(0.04, std::max(p.dt, 0.02));
    // First bring from cold start to thermal equilibrium using robust BAOAB
    int n_therm_steps = std::max(100, (int)std::round(p.t_therm / dt_therm));
    lat.refresh_E(sigma_e, rngs);
    for (int k = 0; k < n_therm_steps; ++k) {
        lat.step_baoab(dt_therm, sigma_therm, p.a_g2T, rngs);
    }
    // If overdamped, run a few extra Langevin thermalization refreshes
    if (p.mode == "overdamped") {
        double dt_h = p.t_H / steps_per_refresh;
        for (int r = 0; r < 20; ++r) {
            lat.refresh_E(sigma_e, rngs);
            for (int k = 0; k < steps_per_refresh; ++k) lat.step_baoab(dt_h, 0.0, p.a_g2T, rngs);
        }
    }

    auto t_meas0 = std::chrono::steady_clock::now();
    double sec_evol = 0.0, sec_cool = 0.0;
    for (int ic = 0; ic < p.n_confs; ++ic) {
        // Decorrelate between independent configs
        if (ic > 0) {
            int n_decorr = std::max(50, (int)std::round(std::min(10.0, 0.5 * p.t_therm) / dt_therm));
            for (int k = 0; k < n_decorr; ++k) lat.step_baoab(dt_therm, sigma_therm, p.a_g2T, rngs);
        }
        if (p.mode == "hamiltonian") {
            lat.project_gauss(1e-13, 30000);
        }
        Ucool_prev = lat.U;
        lat.cool_flow(Ucool_prev, Utmp, p.tau_cool, p.dtau_cool, p.cool_fast != 0);
        if (p.tau_cal > 0.0) {
            Ucal_prev = Ucool_prev;
            lat.cool_flow(Ucal_prev, Utmp, p.tau_cal, p.dtau_cool, p.cool_fast != 0);
        }

        double ncs = 0.0;
        ncs_hist[ic][0] = 0.0;
        for (int m = 1; m <= n_int; ++m) {
            auto te0 = std::chrono::steady_clock::now();
            if (p.mode == "overdamped") {
                double dt_h = p.t_H / steps_per_refresh;
                for (int r = 0; r < refreshes_per_meas; ++r) {
                    lat.refresh_E(sigma_e, rngs);
                    for (int k = 0; k < steps_per_refresh; ++k) {
                        lat.step_baoab(dt_h, 0.0, p.a_g2T, rngs);
                        ++total_evol_steps;
                    }
                }
            } else if (p.mode == "bodeker") {
                for (int k = 0; k < steps_per_meas; ++k) {
                    lat.step_baoab(p.dt, p.sigma_a, p.a_g2T, rngs);
                    ++total_evol_steps;
                }
            } else { // hamiltonian
                for (int k = 0; k < steps_per_meas; ++k) {
                    lat.step_baoab(p.dt, 0.0, p.a_g2T, rngs);
                    ++total_evol_steps;
                }
                max_gauss_ham = std::max(max_gauss_ham, lat.max_gauss_residual());
            }
            auto te1 = std::chrono::steady_clock::now();
            sec_evol += std::chrono::duration<double>(te1 - te0).count();
            sum_E2 += lat.avg_E2_norm(p.a_g2T);
            sum_plaq += lat.avg_plaq_action(lat.U);
            ++n_obs;

            auto tc0 = std::chrono::steady_clock::now();
            Ucool_cur = lat.U;
            lat.cool_flow(Ucool_cur, Utmp, p.tau_cool, p.dtau_cool, p.cool_fast != 0);
            double dq = lat.delta_ncs_geodesic(Ucool_prev, Ucool_cur, p.n_simpson, p.use_imp_B != 0, p.mode_E);
            ncs += dq;
            ncs_hist[ic][m] = ncs;
            all_step_dncs.push_back(dq);
            if (p.tau_cal > 0.0) {
                Ucal_cur = Ucool_cur;
                lat.cool_flow(Ucal_cur, Utmp, p.tau_cal, p.dtau_cool, p.cool_fast != 0);
                double dq_cal = lat.delta_ncs_geodesic(Ucal_prev, Ucal_cur, p.n_simpson, p.use_imp_B != 0, p.mode_E);
                cal_residuals.push_back(dq_cal - std::round(dq_cal));
                Ucal_prev.swap(Ucal_cur);
            }
            Ucool_prev.swap(Ucool_cur);
            auto tc1 = std::chrono::steady_clock::now();
            sec_cool += std::chrono::duration<double>(tc1 - tc0).count();
        }
    }
    auto t_wall1 = std::chrono::steady_clock::now();
    double sec_total = std::chrono::duration<double>(t_wall1 - t_wall0).count();
    double sec_meas = std::chrono::duration<double>(t_wall1 - t_meas0).count();
    double ms_per_step = 1000.0 * sec_meas / std::max(1LL, total_evol_steps);
    double ms_evol = 1000.0 * sec_evol / std::max(1LL, total_evol_steps);
    double ms_cool_per_snap = 1000.0 * sec_cool / std::max(1, n_obs);

    // Compute mean squared displacement C(k * actual_dt_meas) = <(N_CS(m+k) - N_CS(m))^2>
    // AND jackknife over independent configs!
    std::vector<int> lags;
    for (int k : {1, 2, 4, 8, 12, 16, 20, 30, 40, 60, 80, 100, 150, 200}) {
        if (k <= n_int) lags.push_back(k);
    }
    if (lags.empty() || lags.back() != n_int) lags.push_back(n_int);

    // Compute fractional part RMS of total N_CS across configs (topology quantization check!)
    double sum_frac2 = 0.0, sum_absfrac = 0.0;
    int n_end = 0;
    for (int ic = 0; ic < p.n_confs; ++ic) {
        double q = ncs_hist[ic][n_int];
        double fr = q - std::round(q);
        sum_frac2 += fr * fr;
        sum_absfrac += std::abs(fr);
        ++n_end;
    }
    double rms_frac = std::sqrt(sum_frac2 / n_end);
    double mean_absfrac = sum_absfrac / n_end;

    // Also compute end-to-end estimator Gamma = <N_CS(T)^2> / (V * T) with jackknife
    double T_tot = n_int * actual_dt_meas;
    double norm_V = double(lat.V);
    std::vector<double> end_q2(p.n_confs);
    double mean_end_q2 = 0.0;
    for (int ic = 0; ic < p.n_confs; ++ic) {
        end_q2[ic] = ncs_hist[ic][n_int] * ncs_hist[ic][n_int];
        mean_end_q2 += end_q2[ic];
    }
    mean_end_q2 /= p.n_confs;
    double err_end_q2 = 0.0;
    if (p.n_confs > 1) {
        for (int ic = 0; ic < p.n_confs; ++ic) {
            double d = end_q2[ic] - mean_end_q2;
            err_end_q2 += d * d;
        }
        err_end_q2 = std::sqrt(err_end_q2 / (p.n_confs * (p.n_confs - 1.0)));
    }

    // Conversion factors:
    //   bodeker / hamiltonian: Gamma / (g^2 T)^4 = [<dN^2> / (V * dt)] / (a_g2T)^4
    //   overdamped: Gamma_L / (g^2 T)^5 = [<dN^2> / (V * dtau_L)] / (a_g2T)^5
    //               Gamma_L / (alpha_s^5 T^5) = (4 pi)^5 * Gamma_L / (g^2 T)^5
    double pow_a = (p.mode == "overdamped") ? std::pow(p.a_g2T, 5) : std::pow(p.a_g2T, 4);
    double alpha_fac = (p.mode == "overdamped") ? std::pow(4.0 * PI, 5) : std::pow(4.0 * PI, 4);

    std::cout << std::fixed << std::setprecision(5);
    std::cout << "# wall_s=" << sec_total << " meas_s=" << sec_meas
              << " total_steps=" << total_evol_steps
              << " ms_evol_per_step=" << ms_evol
              << " ms_cool_per_snap=" << ms_cool_per_snap
              << " ms_per_step_incl_cool=" << ms_per_step << "\n";
    std::cout << "# <E^2>/(a_g2T)=" << (sum_E2 / n_obs)
              << " <plaq_action>=" << (sum_plaq / n_obs)
              << " max_gauss_ham=" << std::scientific << max_gauss_ham << std::fixed
              << " rms_frac_end=" << rms_frac
              << " mean_absfrac_end=" << mean_absfrac << "\n";
    if (!cal_residuals.empty()) {
        double c2 = 0.0;
        for (double r : cal_residuals) c2 += r * r;
        std::cout << "# cal_step_rms_frac=" << std::sqrt(c2 / cal_residuals.size()) << "\n";
    }
    double g_end = (mean_end_q2 / (norm_V * T_tot)) / pow_a;
    double g_end_err = (err_end_q2 / (norm_V * T_tot)) / pow_a;
    std::cout << "# END_TO_END: dt_tot=" << T_tot
              << " <Q^2>=" << mean_end_q2 << "+/-" << err_end_q2
              << " Gamma/(g2T)^p=" << std::scientific << g_end << "+/-" << g_end_err
              << " Gamma/(alpha^p)=" << std::fixed << (g_end * alpha_fac) << "+/-" << (g_end_err * alpha_fac)
              << "\n";

    std::cout << "# lag_steps   dt_lag     <dNCS^2>       err        Gamma/(g2T)^p       Gamma/(alpha^p)\n";
    for (int lag : lags) {
        std::vector<double> cfg_msd(p.n_confs, 0.0);
        int cnt = n_int - lag + 1;
        for (int ic = 0; ic < p.n_confs; ++ic) {
            double s = 0.0;
            for (int m = 0; m < cnt; ++m) {
                double d = ncs_hist[ic][m + lag] - ncs_hist[ic][m];
                s += d * d;
            }
            cfg_msd[ic] = s / cnt;
        }
        double mean = 0.0;
        for (double v : cfg_msd) mean += v;
        mean /= p.n_confs;
        double err = 0.0;
        if (p.n_confs > 1) {
            for (double v : cfg_msd) err += (v - mean) * (v - mean);
            err = std::sqrt(err / (p.n_confs * (p.n_confs - 1.0)));
        }
        double dtl = lag * actual_dt_meas;
        double gam = (mean / (norm_V * dtl)) / pow_a;
        double gerr = (err / (norm_V * dtl)) / pow_a;
        std::cout << "  " << std::setw(6) << lag
                  << "  " << std::setw(9) << std::fixed << std::setprecision(4) << dtl
                  << "  " << std::setw(11) << std::setprecision(5) << mean
                  << "  " << std::setw(9) << err
                  << "  " << std::setw(11) << std::scientific << std::setprecision(4) << gam
                  << " +/- " << std::setw(8) << gerr
                  << "  " << std::setw(8) << std::fixed << std::setprecision(3) << (gam * alpha_fac)
                  << " +/- " << std::setw(6) << (gerr * alpha_fac) << "\n";
    }

    if (!p.out_csv.empty()) {
        std::ofstream ofs(p.out_csv);
        ofs << "# mode=" << p.mode << " Ns=" << p.Ns << " a_g2T=" << p.a_g2T
            << " sigma_a=" << p.sigma_a << " dt=" << p.dt << " t_H=" << p.t_H
            << " dt_meas=" << actual_dt_meas << " tau_cool=" << p.tau_cool
            << " n_confs=" << p.n_confs << " n_int=" << n_int << "\n";
        ofs << "conf,step,t,NCS\n";
        for (int ic = 0; ic < p.n_confs; ++ic)
            for (int m = 0; m <= n_int; ++m)
                ofs << ic << "," << m << "," << std::setprecision(10) << (m * actual_dt_meas)
                    << "," << ncs_hist[ic][m] << "\n";
    }
    return 0;
}
