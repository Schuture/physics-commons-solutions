// qke_1d.cpp — 1+1D periodic-box multi-angle, multi-energy neutrino QKE solver (C++17 + OpenMP)
// Modes:
//   2f-pure : Exact pure-FFC (omega = 0) 2-flavor solver via Bloch propagator s(t,r,v)
//             (exact for arbitrarily non-separable f(v,E) and simultaneous nu/nubar)
//   3f-pure : Exact pure-FFC (omega = 0) 3-flavor solver via SU(3) adjoint propagators Lambda^(3), Lambda^(8)
//             (exact for arbitrarily non-separable f(v,E), nu_mu != nu_tau, and simultaneous nu/nubar)
//   2f-full : Full 2-flavor multi-energy QKE with vacuum term +/- H_vac(E) (NO or IO)
//
// Advection schemes (--adv):
//   weno5   : 5th-order WENO-Z finite-volume upwind reconstruction (default; conservative, near-monotone)
//   fd4     : 4th-order central finite difference + 6th-order Kreiss-Oliger dissipation (cross-check)
//
// Memory layout: Structure-of-Arrays (unit stride along r) for SIMD vectorization.
// Time integration: Classic 4th-order Runge-Kutta (RK4).
//
// Compile: g++ -O3 -std=c++17 -march=native -fopenmp qke_1d.cpp -o qke_1d

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
#include <omp.h>

namespace {

constexpr double PI = 3.14159265358979323846;
// hbar*c = 197.3269804 MeV*fm = 1.973269804e-16 MeV*km
// omega [km^-1] = dm2 [eV^2] * 1e-12 / (2 * E [MeV] * 1.973269804e-16)
constexpr double OMEGA_CONV = 2533.865358025;

// WENO-Z 5th-order left-biased face value u_{i+1/2}^- from (u_{i-2}, u_{i-1}, u_i, u_{i+1}, u_{i+2})
inline double weno5z(double u0, double u1, double u2, double u3, double u4) {
    constexpr double eps = 1e-12;
    double p0 = (2.0 * u0 - 7.0 * u1 + 11.0 * u2) * (1.0 / 6.0);
    double p1 = (-u1 + 5.0 * u2 + 2.0 * u3) * (1.0 / 6.0);
    double p2 = (2.0 * u2 + 5.0 * u3 - u4) * (1.0 / 6.0);

    double t0a = u0 - 2.0 * u1 + u2, t0b = u0 - 4.0 * u1 + 3.0 * u2;
    double b0 = (13.0 / 12.0) * t0a * t0a + 0.25 * t0b * t0b + eps;
    double t1a = u1 - 2.0 * u2 + u3, t1b = u1 - u3;
    double b1 = (13.0 / 12.0) * t1a * t1a + 0.25 * t1b * t1b + eps;
    double t2a = u2 - 2.0 * u3 + u4, t2b = 3.0 * u2 - 4.0 * u3 + u4;
    double b2 = (13.0 / 12.0) * t2a * t2a + 0.25 * t2b * t2b + eps;

    double tau5 = std::abs(b0 - b2);
    double inv_b0 = tau5 / b0, inv_b1 = tau5 / b1, inv_b2 = tau5 / b2;
    double a0 = 0.1 * (1.0 + inv_b0 * inv_b0);
    double a1 = 0.6 * (1.0 + inv_b1 * inv_b1);
    double a2 = 0.3 * (1.0 + inv_b2 * inv_b2);
    return (a0 * p0 + a1 * p1 + a2 * p2) / (a0 + a1 + a2);
}

// Compute -v * du/dr for a periodic 1D row u[0..Nr-1] (unit stride) into out[0..Nr-1] (adds to out).
// Uses branch-free interior loop for vectorization.
inline void add_adv_row(const double* __restrict u, double* __restrict out,
                        int Nr, double v, double dr, bool use_weno, double eps_ko,
                        double* __restrict flux) {
    if (use_weno) {
        double coeff = -v / dr;
        if (v >= 0.0) {
            flux[0] = weno5z(u[Nr - 2], u[Nr - 1], u[0], u[1], u[2]);
            flux[1] = weno5z(u[Nr - 1], u[0], u[1], u[2], u[3]);
            for (int i = 2; i < Nr - 2; ++i)
                flux[i] = weno5z(u[i - 2], u[i - 1], u[i], u[i + 1], u[i + 2]);
            flux[Nr - 2] = weno5z(u[Nr - 4], u[Nr - 3], u[Nr - 2], u[Nr - 1], u[0]);
            flux[Nr - 1] = weno5z(u[Nr - 3], u[Nr - 2], u[Nr - 1], u[0], u[1]);
        } else {
            flux[0] = weno5z(u[3], u[2], u[1], u[0], u[Nr - 1]);
            for (int i = 1; i < Nr - 3; ++i)
                flux[i] = weno5z(u[i + 3], u[i + 2], u[i + 1], u[i], u[i - 1]);
            flux[Nr - 3] = weno5z(u[0], u[Nr - 1], u[Nr - 2], u[Nr - 3], u[Nr - 4]);
            flux[Nr - 2] = weno5z(u[1], u[0], u[Nr - 1], u[Nr - 2], u[Nr - 3]);
            flux[Nr - 1] = weno5z(u[2], u[1], u[0], u[Nr - 1], u[Nr - 2]);
        }
        out[0] += coeff * (flux[0] - flux[Nr - 1]);
        for (int i = 1; i < Nr; ++i) out[i] += coeff * (flux[i] - flux[i - 1]);
    } else {
        double inv12 = v / (12.0 * dr);
        double ko = std::abs(v) * eps_ko / (64.0 * dr);
        for (int i = 0; i < 3; ++i) {
            int im3 = (i - 3 + Nr) % Nr, im2 = (i - 2 + Nr) % Nr, im1 = (i - 1 + Nr) % Nr;
            int ip1 = (i + 1) % Nr, ip2 = (i + 2) % Nr, ip3 = (i + 3) % Nr;
            out[i] += -(-u[ip2] + 8.0 * u[ip1] - 8.0 * u[im1] + u[im2]) * inv12
                      + ko * (u[ip3] - 6.0 * u[ip2] + 15.0 * u[ip1] - 20.0 * u[i] + 15.0 * u[im1] - 6.0 * u[im2] + u[im3]);
        }
        for (int i = 3; i < Nr - 3; ++i) {
            out[i] += -(-u[i + 2] + 8.0 * u[i + 1] - 8.0 * u[i - 1] + u[i - 2]) * inv12
                      + ko * (u[i + 3] - 6.0 * u[i + 2] + 15.0 * u[i + 1] - 20.0 * u[i] + 15.0 * u[i - 1] - 6.0 * u[i - 2] + u[i - 3]);
        }
        for (int i = Nr - 3; i < Nr; ++i) {
            int im3 = (i - 3 + Nr) % Nr, im2 = (i - 2 + Nr) % Nr, im1 = (i - 1 + Nr) % Nr;
            int ip1 = (i + 1) % Nr, ip2 = (i + 2) % Nr, ip3 = (i + 3) % Nr;
            out[i] += -(-u[ip2] + 8.0 * u[ip1] - 8.0 * u[im1] + u[im2]) * inv12
                      + ko * (u[ip3] - 6.0 * u[ip2] + 15.0 * u[ip1] - 20.0 * u[i] + 15.0 * u[im1] - 6.0 * u[im2] + u[im3]);
        }
    }
}

struct Mat3 {
    std::array<std::complex<double>, 9> m{};
    std::complex<double>& operator()(int r, int c) { return m[3 * r + c]; }
    const std::complex<double>& operator()(int r, int c) const { return m[3 * r + c]; }
};

inline Mat3 mat_mul(const Mat3& A, const Mat3& B) {
    Mat3 C;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) {
            std::complex<double> s(0.0, 0.0);
            for (int k = 0; k < 3; ++k) s += A(i, k) * B(k, j);
            C(i, j) = s;
        }
    return C;
}

inline Mat3 mat_dagger(const Mat3& A) {
    Mat3 C;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            C(i, j) = std::conj(A(j, i));
    return C;
}

inline Mat3 neg_i_comm(const Mat3& H, const Mat3& A) {
    Mat3 C;
    const std::complex<double> neg_i(0.0, -1.0);
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) {
            std::complex<double> s(0.0, 0.0);
            for (int k = 0; k < 3; ++k) s += H(i, k) * A(k, j) - A(i, k) * H(k, j);
            C(i, j) = neg_i * s;
        }
    return C;
}

inline Mat3 exp_i_eps_H(const Mat3& H, double eps) {
    Mat3 X;
    const std::complex<double> ie(0.0, eps);
    for (int k = 0; k < 9; ++k) X.m[k] = ie * H.m[k];
    Mat3 U;
    U(0, 0) = 1.0; U(1, 1) = 1.0; U(2, 2) = 1.0;
    Mat3 term = U;
    for (int n = 1; n <= 12; ++n) {
        term = mat_mul(term, X);
        double inv = 1.0 / n;
        for (int k = 0; k < 9; ++k) { term.m[k] *= inv; U.m[k] += term.m[k]; }
    }
    return U;
}

inline Mat3 lambda3() { Mat3 L; L(0, 0) = 1.0; L(1, 1) = -1.0; return L; }
inline Mat3 lambda8() {
    Mat3 L; double s = 1.0 / std::sqrt(3.0);
    L(0, 0) = s; L(1, 1) = s; L(2, 2) = -2.0 * s; return L;
}

void build_energy_grid(int NE, std::vector<double>& E, std::vector<double>& dE) {
    if (NE == 30) {
        std::vector<double> edges;
        for (int i = 0; i < 3; ++i) edges.push_back(0.1 * std::pow(10.0, i / 3.0));
        for (int i = 0; i < 23; ++i) edges.push_back(1.0 + (49.0 * i) / 23.0);
        for (int i = 0; i <= 4; ++i) edges.push_back(50.0 + (50.0 * i) / 4.0);
        E.resize(NE); dE.resize(NE);
        for (int i = 0; i < NE; ++i) { dE[i] = edges[i + 1] - edges[i]; E[i] = 0.5 * (edges[i] + edges[i + 1]); }
    } else {
        int n1 = std::max(1, (int)std::round(NE * 3.0 / 30.0));
        int n3 = std::max(1, (int)std::round(NE * 4.0 / 30.0));
        int n2 = NE - n1 - n3;
        if (n2 < 2) { n2 = 2; n1 = std::max(1, (NE - n2) / 2); n3 = NE - n1 - n2; }
        std::vector<double> edges;
        for (int i = 0; i < n1; ++i) edges.push_back(0.1 * std::pow(10.0, (double)i / n1));
        for (int i = 0; i < n2; ++i) edges.push_back(1.0 + (49.0 * i) / n2);
        for (int i = 0; i <= n3; ++i) edges.push_back(50.0 + (50.0 * i) / n3);
        E.resize(NE); dE.resize(NE);
        for (int i = 0; i < NE; ++i) { dE[i] = edges[i + 1] - edges[i]; E[i] = 0.5 * (edges[i] + edges[i + 1]); }
    }
}

double fd_spec(double E, double T) {
    double x = E / T;
    if (x > 200.0) return 0.0;
    return (x * x) / (std::exp(x) + 1.0);
}

double sigma2_of_E(double E, double sig2_0, double beta, double E_s, double E_ref) {
    if (beta == 0.0) return sig2_0;
    return sig2_0 * ((1.0 + std::pow(E_ref / E_s, beta)) / (1.0 + std::pow(E / E_s, beta)));
}

struct Params {
    std::string mode = "2f-full";
    std::string adv = "weno5";
    std::string out_prefix = "run";
    int Nr = 800, Nv = 150, NE = 30, threads = 3;
    double L = 16.0, tend = 16.0;
    double mu = 630.0, dm2 = 1e-3, theta = 1e-3;
    int mo = +1;
    double cfl = 0.35, cfl_h = 0.8, eps_ko = 0.5;
    double seed_amp = 1e-3;
    uint64_t seed = 42;
    double avg_window = 0.0;
    std::string ic_file = "";
    std::array<double, 3> T = {6.0, 7.5, 9.0};
    std::array<double, 3> n = {0.60, 0.46, 0.40};
    std::array<double, 3> sig2 = {0.55, 0.20, 0.20};
    std::array<double, 3> beta = {0.0, 0.0, 0.0};
    double E_s = 15.0, E_ref = 18.9;
    std::array<double, 6> n3 = {0.60, 0.46, 0.40, 0.40, 0.40, 0.40};
    std::array<double, 6> sig2_3 = {0.55, 0.20, 0.20, 0.20, 0.20, 0.20};
    std::array<double, 6> T3 = {6.0, 7.5, 9.0, 9.0, 9.0, 9.0};
    std::array<double, 6> beta3 = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
};

Params parse_args(int argc, char** argv) {
    Params p;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto need = [&]() -> std::string {
            if (i + 1 >= argc) throw std::runtime_error("Missing value for " + a);
            return argv[++i];
        };
        if (a == "--mode") p.mode = need();
        else if (a == "--adv") p.adv = need();
        else if (a == "--out") p.out_prefix = need();
        else if (a == "--Nr") p.Nr = std::stoi(need());
        else if (a == "--Nv") p.Nv = std::stoi(need());
        else if (a == "--NE") p.NE = std::stoi(need());
        else if (a == "--threads") p.threads = std::stoi(need());
        else if (a == "--L") p.L = std::stod(need());
        else if (a == "--tend") p.tend = std::stod(need());
        else if (a == "--mu") p.mu = std::stod(need());
        else if (a == "--dm2") p.dm2 = std::stod(need());
        else if (a == "--theta") p.theta = std::stod(need());
        else if (a == "--mo") { std::string s = need(); p.mo = (s == "IO" || s == "-1") ? -1 : +1; }
        else if (a == "--cfl") p.cfl = std::stod(need());
        else if (a == "--cfl_h") p.cfl_h = std::stod(need());
        else if (a == "--eps_ko") p.eps_ko = std::stod(need());
        else if (a == "--seed_amp") p.seed_amp = std::stod(need());
        else if (a == "--seed") p.seed = (uint64_t)std::stoull(need());
        else if (a == "--avg_window") p.avg_window = std::stod(need());
        else if (a == "--Te") p.T[0] = std::stod(need());
        else if (a == "--Teb") p.T[1] = std::stod(need());
        else if (a == "--Tx") p.T[2] = std::stod(need());
        else if (a == "--ne") p.n[0] = std::stod(need());
        else if (a == "--neb") p.n[1] = std::stod(need());
        else if (a == "--nx") p.n[2] = std::stod(need());
        else if (a == "--sig2e") p.sig2[0] = std::stod(need());
        else if (a == "--sig2eb") p.sig2[1] = std::stod(need());
        else if (a == "--sig2x") p.sig2[2] = std::stod(need());
        else if (a == "--betae") p.beta[0] = std::stod(need());
        else if (a == "--betaeb") p.beta[1] = std::stod(need());
        else if (a == "--betax") p.beta[2] = std::stod(need());
        else if (a == "--Es") p.E_s = std::stod(need());
        else if (a == "--Eref") p.E_ref = std::stod(need());
        else if (a == "--ic_file") p.ic_file = need();
        else if (a == "--n3") {
            std::stringstream ss(need());
            for (int k = 0; k < 6; ++k) { std::string t; std::getline(ss, t, ','); p.n3[k] = std::stod(t); }
        } else if (a == "--sig2_3") {
            std::stringstream ss(need());
            for (int k = 0; k < 6; ++k) { std::string t; std::getline(ss, t, ','); p.sig2_3[k] = std::stod(t); }
        } else if (a == "--T3") {
            std::stringstream ss(need());
            for (int k = 0; k < 6; ++k) { std::string t; std::getline(ss, t, ','); p.T3[k] = std::stod(t); }
        } else if (a == "--beta3") {
            std::stringstream ss(need());
            for (int k = 0; k < 6; ++k) { std::string t; std::getline(ss, t, ','); p.beta3[k] = std::stod(t); }
        } else throw std::runtime_error("Unknown arg: " + a);
    }
    if (p.adv != "weno5" && p.adv != "fd4") throw std::runtime_error("adv must be weno5 or fd4");
    return p;
}

void build_2f_ic(const Params& p, const std::vector<double>& v, double dv,
                 const std::vector<double>& E, const std::vector<double>& dE,
                 std::vector<double>& fe, std::vector<double>& feb,
                 std::vector<double>& fx, std::vector<double>& fxb) {
    int Nv = (int)v.size(), NE = (int)E.size();
    fe.assign(Nv * NE, 0.0); feb.assign(Nv * NE, 0.0);
    fx.assign(Nv * NE, 0.0); fxb.assign(Nv * NE, 0.0);
    if (!p.ic_file.empty()) {
        std::ifstream fin(p.ic_file);
        if (!fin) throw std::runtime_error("Cannot open ic_file: " + p.ic_file);
        int fnv, fne; fin >> fnv >> fne;
        if (fnv != Nv || fne != NE) throw std::runtime_error("ic_file grid mismatch");
        for (int i = 0; i < Nv * NE; ++i) fin >> fe[i] >> feb[i] >> fx[i] >> fxb[i];
        return;
    }
    auto fill_sp = [&](std::vector<double>& f, double n_tot, double T, double s20, double beta) {
        double norm = 0.0;
        for (int iv = 0; iv < Nv; ++iv) {
            double vv = v[iv] - 1.0;
            for (int ie = 0; ie < NE; ++ie) {
                double s2 = sigma2_of_E(E[ie], s20, beta, p.E_s, p.E_ref);
                double val = fd_spec(E[ie], T) * std::exp(-(vv * vv) / (2.0 * s2));
                f[iv * NE + ie] = val;
                norm += val * dv * dE[ie];
            }
        }
        double sc = (norm > 0.0) ? (n_tot / norm) : 0.0;
        for (double& x : f) x *= sc;
    };
    fill_sp(fe,  p.n[0], p.T[0], p.sig2[0], p.beta[0]);
    fill_sp(feb, p.n[1], p.T[1], p.sig2[1], p.beta[1]);
    fill_sp(fx,  p.n[2], p.T[2], p.sig2[2], p.beta[2]);
    fill_sp(fxb, p.n[2], p.T[2], p.sig2[2], p.beta[2]);
}

// =========================================================================
// MODE 1: 2f-pure (SoA: 3 arrays of size Nv * Nr, unit stride in r)
// =========================================================================
void run_2f_pure(const Params& p) {
    const int Nr = p.Nr, Nv = p.Nv, NE = p.NE;
    const bool use_weno = (p.adv == "weno5");
    const double dr = p.L / Nr, dv = 2.0 / Nv;
    std::vector<double> v(Nv), E, dE;
    for (int iv = 0; iv < Nv; ++iv) v[iv] = -1.0 + (iv + 0.5) * dv;
    build_energy_grid(NE, E, dE);

    std::vector<double> fe, feb, fx, fxb;
    build_2f_ic(p, v, dv, E, dE, fe, feb, fx, fxb);

    std::vector<double> G(Nv, 0.0);
    double Ipos = 0.0, Ineg = 0.0;
    for (int iv = 0; iv < Nv; ++iv) {
        double g = 0.0;
        for (int ie = 0; ie < NE; ++ie)
            g += (fe[iv * NE + ie] - feb[iv * NE + ie] - fx[iv * NE + ie] + fxb[iv * NE + ie]) * dE[ie];
        G[iv] = g;
        if (g > 0) Ipos += g * dv; else Ineg += (-g) * dv;
    }

    const size_t Nrv = (size_t)Nv * Nr;
    using State = std::array<std::vector<double>, 3>;
    auto alloc_st = [&]() { State s; for (int c = 0; c < 3; ++c) s[c].assign(Nrv, 0.0); return s; };
    State s = alloc_st(), k1 = alloc_st(), k2 = alloc_st(), k3 = alloc_st(), k4 = alloc_st(), tmp = alloc_st();
    std::array<std::vector<double>, 3> D0, D1;
    for (int c = 0; c < 3; ++c) { D0[c].assign(Nr, 0.0); D1[c].assign(Nr, 0.0); }

    std::mt19937_64 rng(p.seed);
    std::uniform_real_distribution<double> u_ang(0.0, 2.0 * PI);
    std::uniform_real_distribution<double> u_amp(0.0, 1.0);
    for (int iv = 0; iv < Nv; ++iv) {
        for (int ir = 0; ir < Nr; ++ir) {
            double amp = p.seed_amp * u_amp(rng), phi = u_ang(rng);
            size_t i = (size_t)iv * Nr + ir;
            s[0][i] = amp * std::cos(phi);
            s[1][i] = amp * std::sin(phi);
            s[2][i] = std::sqrt(std::max(0.0, 1.0 - amp * amp));
        }
    }

    double Hmax_est = p.mu * (Ipos + Ineg) * 2.0;
    double dt = std::min(p.cfl * dr, (Hmax_est > 0) ? (p.cfl_h / Hmax_est) : p.cfl * dr);
    int Nt = (int)std::ceil(p.tend / dt);
    dt = p.tend / Nt;

    auto compute_rhs = [&](const State& st, State& rhs) {
        for (int c = 0; c < 3; ++c) {
            std::fill(D0[c].begin(), D0[c].end(), 0.0);
            std::fill(D1[c].begin(), D1[c].end(), 0.0);
        }
        // Single-pass moment accumulation (cache-friendly over iv)
        for (int iv = 0; iv < Nv; ++iv) {
            double w = G[iv] * dv, wv = w * v[iv];
            size_t off = (size_t)iv * Nr;
            const double *sx = st[0].data() + off, *sy = st[1].data() + off, *sz = st[2].data() + off;
            for (int ir = 0; ir < Nr; ++ir) {
                D0[0][ir] += w * sx[ir]; D0[1][ir] += w * sy[ir]; D0[2][ir] += w * sz[ir];
                D1[0][ir] += wv * sx[ir]; D1[1][ir] += wv * sy[ir]; D1[2][ir] += wv * sz[ir];
            }
        }
        #pragma omp parallel
        {
            std::vector<double> flux(Nr);
            #pragma omp for schedule(static)
            for (int iv = 0; iv < Nv; ++iv) {
                double vv = v[iv];
                size_t off = (size_t)iv * Nr;
                const double *sx = st[0].data() + off, *sy = st[1].data() + off, *sz = st[2].data() + off;
                double *rx = rhs[0].data() + off, *ry = rhs[1].data() + off, *rz = rhs[2].data() + off;
                for (int ir = 0; ir < Nr; ++ir) {
                    double hx = p.mu * (D0[0][ir] - vv * D1[0][ir]);
                    double hy = p.mu * (D0[1][ir] - vv * D1[1][ir]);
                    double hz = p.mu * (D0[2][ir] - vv * D1[2][ir]);
                    rx[ir] = hy * sz[ir] - hz * sy[ir];
                    ry[ir] = hz * sx[ir] - hx * sz[ir];
                    rz[ir] = hx * sy[ir] - hy * sx[ir];
                }
                add_adv_row(sx, rx, Nr, vv, dr, use_weno, p.eps_ko, flux.data());
                add_adv_row(sy, ry, Nr, vv, dr, use_weno, p.eps_ko, flux.data());
                add_adv_row(sz, rz, Nr, vv, dr, use_weno, p.eps_ko, flux.data());
            }
        }
    };

    auto calc_diag = [&](const State& st, double& Lz, double& min_n, double& max_n, double& avg_n, double& prms, std::vector<double>& sz_avg) {
        Lz = 0.0; min_n = 1e9; max_n = 0.0; avg_n = 0.0; prms = 0.0;
        sz_avg.assign(Nv, 0.0);
        for (int iv = 0; iv < Nv; ++iv) {
            double sza = 0.0; size_t off = (size_t)iv * Nr;
            for (int ir = 0; ir < Nr; ++ir) {
                double sx = st[0][off + ir], sy = st[1][off + ir], sz = st[2][off + ir];
                double nm = std::sqrt(sx * sx + sy * sy + sz * sz);
                min_n = std::min(min_n, nm); max_n = std::max(max_n, nm);
                avg_n += nm; prms += sx * sx + sy * sy; sza += sz;
            }
            sza /= Nr; sz_avg[iv] = sza; Lz += G[iv] * sza * dv;
        }
        avg_n /= Nrv; prms = std::sqrt(prms / Nrv);
    };

    double Lz0, min_n, max_n, avg_n, prms;
    std::vector<double> sz_avg, p_final(Nv, 0.0), p_win(Nv, 0.0);
    calc_diag(s, Lz0, min_n, max_n, avg_n, prms, sz_avg);

    std::ofstream fhist(p.out_prefix + "_hist.csv");
    fhist << std::setprecision(10) << "t,Lz_drift,min_norm,max_norm,avg_norm,perp_rms\n";
    int n_win = 0, log_every = std::max(1, Nt / 40);

    for (int it = 0; it < Nt; ++it) {
        double t = (it + 1) * dt;
        compute_rhs(s, k1);
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < Nrv; ++i) for (int c = 0; c < 3; ++c) tmp[c][i] = s[c][i] + 0.5 * dt * k1[c][i];
        compute_rhs(tmp, k2);
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < Nrv; ++i) for (int c = 0; c < 3; ++c) tmp[c][i] = s[c][i] + 0.5 * dt * k2[c][i];
        compute_rhs(tmp, k3);
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < Nrv; ++i) for (int c = 0; c < 3; ++c) tmp[c][i] = s[c][i] + dt * k3[c][i];
        compute_rhs(tmp, k4);
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < Nrv; ++i) for (int c = 0; c < 3; ++c) s[c][i] += (dt / 6.0) * (k1[c][i] + 2.0 * k2[c][i] + 2.0 * k3[c][i] + k4[c][i]);

        bool in_win = (p.avg_window > 0.0 && t >= p.tend - p.avg_window - 1e-12);
        if (it % log_every == 0 || it == Nt - 1 || in_win) {
            double Lz; calc_diag(s, Lz, min_n, max_n, avg_n, prms, sz_avg);
            if (it % log_every == 0 || it == Nt - 1)
                fhist << t << "," << (Lz - Lz0) << "," << min_n << "," << max_n << "," << avg_n << "," << prms << "\n";
            if (in_win) { for (int iv = 0; iv < Nv; ++iv) p_win[iv] += 0.5 * (1.0 + sz_avg[iv]); n_win++; }
            if (it == Nt - 1) for (int iv = 0; iv < Nv; ++iv) p_final[iv] = 0.5 * (1.0 + sz_avg[iv]);
        }
    }
    if (n_win > 0) for (double& x : p_win) x /= n_win; else p_win = p_final;

    std::ofstream fp(p.out_prefix + "_Pv.csv");
    fp << std::setprecision(12) << "v,G,P_final,P_win\n";
    for (int iv = 0; iv < Nv; ++iv) fp << v[iv] << "," << G[iv] << "," << p_final[iv] << "," << p_win[iv] << "\n";

    double Lzf; calc_diag(s, Lzf, min_n, max_n, avg_n, prms, sz_avg);
    std::ofstream fm(p.out_prefix + "_meta.json");
    fm << std::setprecision(12) << "{\n"
       << "  \"mode\": \"2f-pure\", \"adv\": \"" << p.adv << "\", \"Nr\": " << Nr << ", \"Nv\": " << Nv << ", \"NE\": " << NE
       << ", \"L\": " << p.L << ", \"tend\": " << p.tend << ", \"Nt\": " << Nt << ", \"dt\": " << dt
       << ", \"mu\": " << p.mu << ", \"eps_ko\": " << p.eps_ko << ", \"seed_amp\": " << p.seed_amp
       << ", \"seed\": " << p.seed << ", \"Ipos\": " << Ipos << ", \"Ineg\": " << Ineg
       << ", \"Lz0\": " << Lz0 << ", \"Lz_drift\": " << (Lzf - Lz0)
       << ", \"min_norm\": " << min_n << ", \"max_norm\": " << max_n << ", \"avg_norm\": " << avg_n
       << ", \"n_win\": " << n_win << ", \"perp_rms_final\": " << prms << "\n}\n";
    std::cout << "[2f-pure/" << p.adv << "] done: Nt=" << Nt << " I+=" << Ipos << " I-=" << Ineg
              << " Lz_drift=" << (Lzf - Lz0) << " norm=[" << min_n << "," << max_n << "] avg=" << avg_n << "\n";
}

// =========================================================================
// MODE 2: 3f-pure (SoA: 36 real arrays of size Nv * Nr, unit stride in r)
// =========================================================================
void run_3f_pure(const Params& p) {
    const int Nr = p.Nr, Nv = p.Nv, NE = p.NE;
    const bool use_weno = (p.adv == "weno5");
    const double dr = p.L / Nr, dv = 2.0 / Nv;
    std::vector<double> v(Nv), E, dE;
    for (int iv = 0; iv < Nv; ++iv) v[iv] = -1.0 + (iv + 0.5) * dv;
    build_energy_grid(NE, E, dE);

    std::array<std::vector<double>, 6> f;
    for (int k = 0; k < 6; ++k) {
        f[k].assign(Nv * NE, 0.0);
        double norm = 0.0;
        for (int iv = 0; iv < Nv; ++iv) {
            double vv = v[iv] - 1.0;
            for (int ie = 0; ie < NE; ++ie) {
                double s2 = sigma2_of_E(E[ie], p.sig2_3[k], p.beta3[k], p.E_s, p.E_ref);
                double val = fd_spec(E[ie], p.T3[k]) * std::exp(-(vv * vv) / (2.0 * s2));
                f[k][iv * NE + ie] = val;
                norm += val * dv * dE[ie];
            }
        }
        double sc = (norm > 0.0) ? p.n3[k] / norm : 0.0;
        for (double& x : f[k]) x *= sc;
    }

    std::vector<double> ge(Nv, 0.0), gm(Nv, 0.0), gt(Nv, 0.0), c3(Nv, 0.0), c8(Nv, 0.0);
    double Iscale = 0.0;
    for (int iv = 0; iv < Nv; ++iv) {
        double a = 0, b = 0, c = 0;
        for (int ie = 0; ie < NE; ++ie) {
            int idx = iv * NE + ie;
            a += (f[0][idx] - f[1][idx]) * dE[ie];
            b += (f[2][idx] - f[3][idx]) * dE[ie];
            c += (f[4][idx] - f[5][idx]) * dE[ie];
        }
        ge[iv] = a; gm[iv] = b; gt[iv] = c;
        c3[iv] = 0.5 * (a - b);
        c8[iv] = (a + b - 2.0 * c) / (2.0 * std::sqrt(3.0));
        Iscale += (std::abs(a - b) + std::abs(a - c) + std::abs(b - c)) * dv;
    }

    const size_t Nrv = (size_t)Nv * Nr;
    using State = std::array<std::vector<double>, 36>;
    auto alloc_st = [&]() { State s; for (int c = 0; c < 36; ++c) s[c].assign(Nrv, 0.0); return s; };
    State st = alloc_st(), k1 = alloc_st(), k2 = alloc_st(), k3 = alloc_st(), k4 = alloc_st(), tmp = alloc_st();
    std::array<std::vector<double>, 18> D0, D1;
    for (int c = 0; c < 18; ++c) { D0[c].assign(Nr, 0.0); D1[c].assign(Nr, 0.0); }

    std::mt19937_64 rng(p.seed);
    std::uniform_real_distribution<double> u_m(-1.0, 1.0);
    Mat3 L3_0 = lambda3(), L8_0 = lambda8();
    for (int iv = 0; iv < Nv; ++iv) {
        for (int ir = 0; ir < Nr; ++ir) {
            Mat3 Hr;
            for (int i = 0; i < 3; ++i) {
                Hr(i, i) = 0.0;
                for (int j = i + 1; j < 3; ++j) {
                    std::complex<double> z(u_m(rng), u_m(rng));
                    Hr(i, j) = z; Hr(j, i) = std::conj(z);
                }
            }
            Mat3 U = exp_i_eps_H(Hr, p.seed_amp);
            Mat3 Ud = mat_dagger(U);
            Mat3 A3 = mat_mul(mat_mul(U, L3_0), Ud);
            Mat3 A8 = mat_mul(mat_mul(U, L8_0), Ud);
            size_t idx = (size_t)iv * Nr + ir;
            for (int k = 0; k < 9; ++k) {
                st[2 * k][idx] = A3.m[k].real(); st[2 * k + 1][idx] = A3.m[k].imag();
                st[18 + 2 * k][idx] = A8.m[k].real(); st[18 + 2 * k + 1][idx] = A8.m[k].imag();
            }
        }
    }

    double Hmax_est = p.mu * std::max(Iscale, 1e-6) * 2.0;
    double dt = std::min(p.cfl * dr, p.cfl_h / Hmax_est);
    int Nt = (int)std::ceil(p.tend / dt);
    dt = p.tend / Nt;

    auto compute_rhs = [&](const State& y, State& rhs) {
        for (int c = 0; c < 18; ++c) {
            std::fill(D0[c].begin(), D0[c].end(), 0.0);
            std::fill(D1[c].begin(), D1[c].end(), 0.0);
        }
        for (int iv = 0; iv < Nv; ++iv) {
            double w3 = c3[iv] * dv, w8 = c8[iv] * dv, vv = v[iv];
            size_t off = (size_t)iv * Nr;
            for (int c = 0; c < 18; ++c) {
                const double *p3 = y[c].data() + off, *p8 = y[18 + c].data() + off;
                for (int ir = 0; ir < Nr; ++ir) {
                    double val = w3 * p3[ir] + w8 * p8[ir];
                    D0[c][ir] += val;
                    D1[c][ir] += vv * val;
                }
            }
        }
        #pragma omp parallel
        {
            std::vector<double> flux(Nr);
            #pragma omp for schedule(static)
            for (int iv = 0; iv < Nv; ++iv) {
                double vv = v[iv];
                size_t off = (size_t)iv * Nr;
                for (int ir = 0; ir < Nr; ++ir) {
                    Mat3 H, A3, A8;
                    for (int k = 0; k < 9; ++k) {
                        H.m[k] = {p.mu * (D0[2 * k][ir] - vv * D1[2 * k][ir]),
                                  p.mu * (D0[2 * k + 1][ir] - vv * D1[2 * k + 1][ir])};
                        A3.m[k] = {y[2 * k][off + ir], y[2 * k + 1][off + ir]};
                        A8.m[k] = {y[18 + 2 * k][off + ir], y[18 + 2 * k + 1][off + ir]};
                    }
                    Mat3 C3 = neg_i_comm(H, A3);
                    Mat3 C8 = neg_i_comm(H, A8);
                    for (int k = 0; k < 9; ++k) {
                        rhs[2 * k][off + ir] = C3.m[k].real();
                        rhs[2 * k + 1][off + ir] = C3.m[k].imag();
                        rhs[18 + 2 * k][off + ir] = C8.m[k].real();
                        rhs[18 + 2 * k + 1][off + ir] = C8.m[k].imag();
                    }
                }
                for (int c = 0; c < 36; ++c)
                    add_adv_row(y[c].data() + off, rhs[c].data() + off, Nr, vv, dr, use_weno, p.eps_ko, flux.data());
            }
        }
    };

    auto calc_diag = [&](const State& y, std::array<double, 3>& Lvec,
                         double& min_tr2, double& max_tr2, double& avg_tr2, double& max_row_err, double& min_P,
                         std::vector<std::array<double, 9>>& Pv) {
        Lvec = {0, 0, 0}; min_tr2 = 1e9; max_tr2 = 0.0; avg_tr2 = 0.0; max_row_err = 0.0; min_P = 1e9;
        Pv.assign(Nv, std::array<double, 9>{});
        const std::array<double, 3> l3d = {1.0, -1.0, 0.0};
        const double s3 = 1.0 / std::sqrt(3.0);
        const std::array<double, 3> l8d = {s3, s3, -2.0 * s3};
        for (int iv = 0; iv < Nv; ++iv) {
            std::array<double, 3> a3 = {0, 0, 0}, a8 = {0, 0, 0};
            size_t off = (size_t)iv * Nr;
            for (int ir = 0; ir < Nr; ++ir) {
                double tr2 = 0.0;
                for (int c = 0; c < 18; ++c) { double x = y[c][off + ir]; tr2 += x * x; }
                min_tr2 = std::min(min_tr2, tr2); max_tr2 = std::max(max_tr2, tr2); avg_tr2 += tr2;
                a3[0] += y[0][off + ir];  a3[1] += y[8][off + ir];  a3[2] += y[16][off + ir];
                a8[0] += y[18][off + ir]; a8[1] += y[26][off + ir]; a8[2] += y[34][off + ir];
            }
            for (int a = 0; a < 3; ++a) { a3[a] /= Nr; a8[a] /= Nr; }
            std::array<double, 9> P{};
            for (int a = 0; a < 3; ++a) {
                double rsum = 0.0;
                for (int b = 0; b < 3; ++b) {
                    double val = (1.0 / 3.0) + 0.5 * l3d[b] * a3[a] + 0.5 * l8d[b] * a8[a];
                    P[3 * a + b] = val; rsum += val; min_P = std::min(min_P, val);
                }
                max_row_err = std::max(max_row_err, std::abs(rsum - 1.0));
            }
            Pv[iv] = P;
            std::array<double, 3> gv = {ge[iv], gm[iv], gt[iv]};
            for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) Lvec[a] += P[3 * a + b] * gv[b] * dv;
        }
        avg_tr2 /= Nrv;
    };

    std::array<double, 3> L0, Lf;
    double min_tr2, max_tr2, avg_tr2, max_row_err, min_P;
    std::vector<std::array<double, 9>> Pv_cur, Pv_win(Nv, std::array<double, 9>{}), Pv_fin(Nv, std::array<double, 9>{});
    calc_diag(st, L0, min_tr2, max_tr2, avg_tr2, max_row_err, min_P, Pv_cur);

    std::ofstream fhist(p.out_prefix + "_hist.csv");
    fhist << std::setprecision(10) << "t,dLe,dLm,dLt,min_tr2,max_tr2,avg_tr2,min_P\n";
    int n_win = 0, log_every = std::max(1, Nt / 40);

    for (int it = 0; it < Nt; ++it) {
        double t = (it + 1) * dt;
        compute_rhs(st, k1);
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < Nrv; ++i) for (int c = 0; c < 36; ++c) tmp[c][i] = st[c][i] + 0.5 * dt * k1[c][i];
        compute_rhs(tmp, k2);
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < Nrv; ++i) for (int c = 0; c < 36; ++c) tmp[c][i] = st[c][i] + 0.5 * dt * k2[c][i];
        compute_rhs(tmp, k3);
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < Nrv; ++i) for (int c = 0; c < 36; ++c) tmp[c][i] = st[c][i] + dt * k3[c][i];
        compute_rhs(tmp, k4);
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < Nrv; ++i) for (int c = 0; c < 36; ++c) st[c][i] += (dt / 6.0) * (k1[c][i] + 2.0 * k2[c][i] + 2.0 * k3[c][i] + k4[c][i]);

        bool in_win = (p.avg_window > 0.0 && t >= p.tend - p.avg_window - 1e-12);
        if (it % log_every == 0 || it == Nt - 1 || in_win) {
            calc_diag(st, Lf, min_tr2, max_tr2, avg_tr2, max_row_err, min_P, Pv_cur);
            if (it % log_every == 0 || it == Nt - 1)
                fhist << t << "," << (Lf[0]-L0[0]) << "," << (Lf[1]-L0[1]) << "," << (Lf[2]-L0[2])
                      << "," << min_tr2 << "," << max_tr2 << "," << avg_tr2 << "," << min_P << "\n";
            if (in_win) { for (int iv = 0; iv < Nv; ++iv) for (int k = 0; k < 9; ++k) Pv_win[iv][k] += Pv_cur[iv][k]; n_win++; }
            if (it == Nt - 1) Pv_fin = Pv_cur;
        }
    }
    if (n_win > 0) for (auto& P : Pv_win) for (double& x : P) x /= n_win; else Pv_win = Pv_fin;

    std::ofstream fp(p.out_prefix + "_Pv3.csv");
    fp << std::setprecision(12) << "v,ge,gm,gt,Pee,Pem,Pet,Pme,Pmm,Pmt,Pte,Ptm,Ptt\n";
    for (int iv = 0; iv < Nv; ++iv) {
        fp << v[iv] << "," << ge[iv] << "," << gm[iv] << "," << gt[iv];
        for (int k = 0; k < 9; ++k) fp << "," << Pv_win[iv][k];
        fp << "\n";
    }
    std::ofstream fm(p.out_prefix + "_meta.json");
    fm << std::setprecision(12) << "{\n"
       << "  \"mode\": \"3f-pure\", \"adv\": \"" << p.adv << "\", \"Nr\": " << Nr << ", \"Nv\": " << Nv << ", \"NE\": " << NE
       << ", \"L\": " << p.L << ", \"tend\": " << p.tend << ", \"Nt\": " << Nt << ", \"dt\": " << dt
       << ", \"mu\": " << p.mu << ", \"eps_ko\": " << p.eps_ko << ", \"seed\": " << p.seed
       << ", \"dLe\": " << (Lf[0]-L0[0]) << ", \"dLm\": " << (Lf[1]-L0[1]) << ", \"dLt\": " << (Lf[2]-L0[2])
       << ", \"min_tr2\": " << min_tr2 << ", \"max_tr2\": " << max_tr2 << ", \"avg_tr2\": " << avg_tr2
       << ", \"max_row_err\": " << max_row_err << ", \"min_P\": " << min_P << ", \"n_win\": " << n_win << "\n}\n";
    std::cout << "[3f-pure/" << p.adv << "] done: Nt=" << Nt << " dL=(" << (Lf[0]-L0[0]) << "," << (Lf[1]-L0[1]) << "," << (Lf[2]-L0[2])
              << ") tr2=[" << min_tr2 << "," << max_tr2 << ",avg=" << avg_tr2 << "] min_P=" << min_P << "\n";
}

// =========================================================================
// MODE 3: 2f-full (SoA: 6 arrays of size Nv * NE * Nr, unit stride in r)
// =========================================================================
void run_2f_full(const Params& p) {
    const int Nr = p.Nr, Nv = p.Nv, NE = p.NE;
    const bool use_weno = (p.adv == "weno5");
    const double dr = p.L / Nr, dv = 2.0 / Nv;
    std::vector<double> v(Nv), E, dE, omega(NE);
    for (int iv = 0; iv < Nv; ++iv) v[iv] = -1.0 + (iv + 0.5) * dv;
    build_energy_grid(NE, E, dE);
    double w_max = 0.0;
    for (int ie = 0; ie < NE; ++ie) { omega[ie] = OMEGA_CONV * p.dm2 / E[ie]; w_max = std::max(w_max, omega[ie]); }

    std::vector<double> fe, feb, fx, fxb;
    build_2f_ic(p, v, dv, E, dE, fe, feb, fx, fxb);

    std::vector<double> P0(Nv * NE), Pb0(Nv * NE), Pz0(Nv * NE), Pbz0(Nv * NE);
    double D_scale = 0.0, Etot0 = 0.0, Ipos = 0.0, Ineg = 0.0;
    for (int iv = 0; iv < Nv; ++iv) {
        double g = 0.0;
        for (int ie = 0; ie < NE; ++ie) {
            int i = iv * NE + ie;
            P0[i] = fe[i] + fx[i]; Pb0[i] = feb[i] + fxb[i];
            Pz0[i] = fe[i] - fx[i]; Pbz0[i] = feb[i] - fxb[i];
            g += (Pz0[i] - Pbz0[i]) * dE[ie];
            Etot0 += E[ie] * (P0[i] + Pb0[i]) * dv * dE[ie];
        }
        D_scale += std::abs(g) * dv;
        if (g > 0) Ipos += g * dv; else Ineg += (-g) * dv;
    }

    const size_t Ntot = (size_t)Nv * NE * Nr;
    using State = std::array<std::vector<double>, 6>;
    auto alloc_st = [&]() { State s; for (int c = 0; c < 6; ++c) s[c].assign(Ntot, 0.0); return s; };
    State y = alloc_st(), k1 = alloc_st(), k2 = alloc_st(), k3 = alloc_st(), k4 = alloc_st(), tmp = alloc_st();
    // D0, D1 stored as [3][Nr]
    std::array<std::vector<double>, 3> D0, D1;
    for (int c = 0; c < 3; ++c) { D0[c].assign(Nr, 0.0); D1[c].assign(Nr, 0.0); }

    std::mt19937_64 rng(p.seed);
    std::uniform_real_distribution<double> u_ang(0.0, 2.0 * PI);
    std::uniform_real_distribution<double> u_amp(0.0, 1.0);
    for (int iv = 0; iv < Nv; ++iv) {
        for (int ie = 0; ie < NE; ++ie) {
            int i = iv * NE + ie;
            double pz = Pz0[i], pbz = Pbz0[i];
            size_t off = (size_t)i * Nr;
            for (int ir = 0; ir < Nr; ++ir) {
                double a1 = p.seed_amp * u_amp(rng), ph1 = u_ang(rng);
                double a2 = p.seed_amp * u_amp(rng), ph2 = u_ang(rng);
                y[0][off + ir] = pz * a1 * std::cos(ph1);
                y[1][off + ir] = pz * a1 * std::sin(ph1);
                y[2][off + ir] = pz * std::sqrt(std::max(0.0, 1.0 - a1 * a1));
                y[3][off + ir] = pbz * a2 * std::cos(ph2);
                y[4][off + ir] = pbz * a2 * std::sin(ph2);
                y[5][off + ir] = pbz * std::sqrt(std::max(0.0, 1.0 - a2 * a2));
            }
        }
    }

    double Hmax_est = p.mu * D_scale * 2.0 + w_max;
    double dt = std::min(p.cfl * dr, p.cfl_h / std::max(Hmax_est, 1e-6));
    int Nt = (int)std::ceil(p.tend / dt);
    dt = p.tend / Nt;
    double s2t = std::sin(2.0 * p.theta), c2t = std::cos(2.0 * p.theta);

    auto compute_rhs = [&](const State& st, State& rhs) {
        // Thread-local moment reduction for speed & determinism
        int nthr = omp_get_max_threads();
        std::vector<double> d0_loc((size_t)nthr * 3 * Nr, 0.0);
        std::vector<double> d1_loc((size_t)nthr * 3 * Nr, 0.0);
        #pragma omp parallel
        {
            int tid = omp_get_thread_num();
            double* d0t = d0_loc.data() + (size_t)tid * 3 * Nr;
            double* d1t = d1_loc.data() + (size_t)tid * 3 * Nr;
            #pragma omp for schedule(static)
            for (int iv = 0; iv < Nv; ++iv) {
                double vv = v[iv];
                for (int ie = 0; ie < NE; ++ie) {
                    double w = dv * dE[ie], wv = w * vv;
                    size_t off = ((size_t)iv * NE + ie) * Nr;
                    const double *p0 = st[0].data() + off, *p1 = st[1].data() + off, *p2 = st[2].data() + off;
                    const double *p3 = st[3].data() + off, *p4 = st[4].data() + off, *p5 = st[5].data() + off;
                    for (int ir = 0; ir < Nr; ++ir) {
                        double dx = p0[ir] - p3[ir], dy = p1[ir] - p4[ir], dz = p2[ir] - p5[ir];
                        d0t[0 * Nr + ir] += w * dx;  d0t[1 * Nr + ir] += w * dy;  d0t[2 * Nr + ir] += w * dz;
                        d1t[0 * Nr + ir] += wv * dx; d1t[1 * Nr + ir] += wv * dy; d1t[2 * Nr + ir] += wv * dz;
                    }
                }
            }
        }
        for (int c = 0; c < 3; ++c) {
            for (int ir = 0; ir < Nr; ++ir) {
                double s0 = 0.0, s1 = 0.0;
                for (int t = 0; t < nthr; ++t) {
                    s0 += d0_loc[((size_t)t * 3 + c) * Nr + ir];
                    s1 += d1_loc[((size_t)t * 3 + c) * Nr + ir];
                }
                D0[c][ir] = s0; D1[c][ir] = s1;
            }
        }
        #pragma omp parallel
        {
            std::vector<double> flux(Nr);
            #pragma omp for collapse(2) schedule(static)
            for (int iv = 0; iv < Nv; ++iv) {
                for (int ie = 0; ie < NE; ++ie) {
                    double vv = v[iv];
                    double wv = p.mo * omega[ie];
                    double hvx = wv * s2t, hvz = -wv * c2t;
                    size_t off = ((size_t)iv * NE + ie) * Nr;
                    const double *px = st[0].data() + off, *py = st[1].data() + off, *pz = st[2].data() + off;
                    const double *pbx = st[3].data() + off, *pby = st[4].data() + off, *pbz = st[5].data() + off;
                    double *rx = rhs[0].data() + off, *ry = rhs[1].data() + off, *rz = rhs[2].data() + off;
                    double *rbx = rhs[3].data() + off, *rby = rhs[4].data() + off, *rbz = rhs[5].data() + off;
                    for (int ir = 0; ir < Nr; ++ir) {
                        double hnx = p.mu * (D0[0][ir] - vv * D1[0][ir]);
                        double hny = p.mu * (D0[1][ir] - vv * D1[1][ir]);
                        double hnz = p.mu * (D0[2][ir] - vv * D1[2][ir]);
                        double hx = hnx + hvx, hz = hnz + hvz;
                        double hbx = hnx - hvx, hbz = hnz - hvz;
                        rx[ir] = hny * pz[ir] - hz * py[ir];
                        ry[ir] = hz * px[ir] - hx * pz[ir];
                        rz[ir] = hx * py[ir] - hny * px[ir];
                        rbx[ir] = hny * pbz[ir] - hbz * pby[ir];
                        rby[ir] = hbz * pbx[ir] - hbx * pbz[ir];
                        rbz[ir] = hbx * pby[ir] - hny * pbx[ir];
                    }
                    for (int c = 0; c < 6; ++c)
                        add_adv_row(st[c].data() + off, rhs[c].data() + off, Nr, vv, dr, use_weno, p.eps_ko, flux.data());
                }
            }
        }
    };

    auto calc_diag = [&](const State& st, double& Lz, double& min_eig, double& E_ave, double& E_aveb,
                         std::vector<double>& fe_a, std::vector<double>& feb_a,
                         std::vector<double>& fx_a, std::vector<double>& fxb_a) {
        Lz = 0.0; min_eig = 1e9;
        double ne = 0.0, ee = 0.0, neb = 0.0, eeb = 0.0;
        fe_a.assign(Nv * NE, 0.0); feb_a.assign(Nv * NE, 0.0);
        fx_a.assign(Nv * NE, 0.0); fxb_a.assign(Nv * NE, 0.0);
        for (int iv = 0; iv < Nv; ++iv) {
            for (int ie = 0; ie < NE; ++ie) {
                int i = iv * NE + ie;
                size_t off = (size_t)i * Nr;
                double pza = 0.0, pbza = 0.0;
                for (int ir = 0; ir < Nr; ++ir) {
                    double n1 = std::sqrt(st[0][off+ir]*st[0][off+ir] + st[1][off+ir]*st[1][off+ir] + st[2][off+ir]*st[2][off+ir]);
                    double n2 = std::sqrt(st[3][off+ir]*st[3][off+ir] + st[4][off+ir]*st[4][off+ir] + st[5][off+ir]*st[5][off+ir]);
                    min_eig = std::min(min_eig, 0.5 * (P0[i] - n1));
                    min_eig = std::min(min_eig, 0.5 * (Pb0[i] - n2));
                    pza += st[2][off + ir]; pbza += st[5][off + ir];
                }
                pza /= Nr; pbza /= Nr;
                fe_a[i] = 0.5 * (P0[i] + pza); fx_a[i] = 0.5 * (P0[i] - pza);
                feb_a[i] = 0.5 * (Pb0[i] + pbza); fxb_a[i] = 0.5 * (Pb0[i] - pbza);
                double w = dv * dE[ie];
                Lz += (pza - pbza) * w;
                ne += fe_a[i] * w; ee += E[ie] * fe_a[i] * w;
                neb += feb_a[i] * w; eeb += E[ie] * feb_a[i] * w;
            }
        }
        E_ave = (ne > 0) ? ee / ne : 0.0; E_aveb = (neb > 0) ? eeb / neb : 0.0;
    };

    double Lz0, min_eig, Eae0, Eaeb0, Eae, Eaeb;
    std::vector<double> fe_a, feb_a, fx_a, fxb_a;
    std::vector<double> fe_w(Nv * NE, 0.0), feb_w(Nv * NE, 0.0), fx_w(Nv * NE, 0.0), fxb_w(Nv * NE, 0.0);
    std::vector<double> fe_f, feb_f, fx_f, fxb_f;
    calc_diag(y, Lz0, min_eig, Eae0, Eaeb0, fe_a, feb_a, fx_a, fxb_a);

    std::ofstream fhist(p.out_prefix + "_hist.csv");
    fhist << std::setprecision(10) << "t,Lz_drift,min_eig,E_ave,E_aveb\n";
    int n_win = 0, log_every = std::max(1, Nt / 40);

    for (int it = 0; it < Nt; ++it) {
        double t = (it + 1) * dt;
        compute_rhs(y, k1);
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < Ntot; ++i) for (int c = 0; c < 6; ++c) tmp[c][i] = y[c][i] + 0.5 * dt * k1[c][i];
        compute_rhs(tmp, k2);
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < Ntot; ++i) for (int c = 0; c < 6; ++c) tmp[c][i] = y[c][i] + 0.5 * dt * k2[c][i];
        compute_rhs(tmp, k3);
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < Ntot; ++i) for (int c = 0; c < 6; ++c) tmp[c][i] = y[c][i] + dt * k3[c][i];
        compute_rhs(tmp, k4);
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < Ntot; ++i) for (int c = 0; c < 6; ++c) y[c][i] += (dt / 6.0) * (k1[c][i] + 2.0 * k2[c][i] + 2.0 * k3[c][i] + k4[c][i]);

        bool in_win = (p.avg_window > 0.0 && t >= p.tend - p.avg_window - 1e-12);
        if (it % log_every == 0 || it == Nt - 1 || in_win) {
            double Lz; calc_diag(y, Lz, min_eig, Eae, Eaeb, fe_a, feb_a, fx_a, fxb_a);
            if (it % log_every == 0 || it == Nt - 1)
                fhist << t << "," << (Lz - Lz0) << "," << min_eig << "," << Eae << "," << Eaeb << "\n";
            if (in_win) {
                for (int i = 0; i < Nv * NE; ++i) {
                    fe_w[i] += fe_a[i]; feb_w[i] += feb_a[i]; fx_w[i] += fx_a[i]; fxb_w[i] += fxb_a[i];
                }
                n_win++;
            }
            if (it == Nt - 1) { fe_f = fe_a; feb_f = feb_a; fx_f = fx_a; fxb_f = fxb_a; }
        }
    }
    if (n_win > 0) for (int i = 0; i < Nv * NE; ++i) { fe_w[i] /= n_win; feb_w[i] /= n_win; fx_w[i] /= n_win; fxb_w[i] /= n_win; }
    else { fe_w = fe_f; feb_w = feb_f; fx_w = fx_f; fxb_w = fxb_f; }

    double Lzf; calc_diag(y, Lzf, min_eig, Eae, Eaeb, fe_a, feb_a, fx_a, fxb_a);
    double Etotf = 0.0;
    for (int iv = 0; iv < Nv; ++iv) for (int ie = 0; ie < NE; ++ie) {
        int i = iv * NE + ie;
        Etotf += E[ie] * (fe_w[i] + fx_w[i] + feb_w[i] + fxb_w[i]) * dv * dE[ie];
    }

    std::ofstream ff(p.out_prefix + "_dist.csv");
    ff << std::setprecision(12) << "v,E,dE,fe0,feb0,fx0,fxb0,fe,feb,fx,fxb,fe_fin,feb_fin\n";
    for (int iv = 0; iv < Nv; ++iv)
        for (int ie = 0; ie < NE; ++ie) {
            int i = iv * NE + ie;
            ff << v[iv] << "," << E[ie] << "," << dE[ie] << ","
               << fe[i] << "," << feb[i] << "," << fx[i] << "," << fxb[i] << ","
               << fe_w[i] << "," << feb_w[i] << "," << fx_w[i] << "," << fxb_w[i] << ","
               << fe_f[i] << "," << feb_f[i] << "\n";
        }
    std::ofstream fm(p.out_prefix + "_meta.json");
    fm << std::setprecision(12) << "{\n"
       << "  \"mode\": \"2f-full\", \"adv\": \"" << p.adv << "\", \"Nr\": " << Nr << ", \"Nv\": " << Nv << ", \"NE\": " << NE
       << ", \"L\": " << p.L << ", \"tend\": " << p.tend << ", \"Nt\": " << Nt << ", \"dt\": " << dt
       << ", \"mu\": " << p.mu << ", \"dm2\": " << p.dm2 << ", \"theta\": " << p.theta
       << ", \"mo\": \"" << (p.mo > 0 ? "NO" : "IO") << "\", \"eps_ko\": " << p.eps_ko
       << ", \"seed_amp\": " << p.seed_amp << ", \"seed\": " << p.seed
       << ", \"Ipos\": " << Ipos << ", \"Ineg\": " << Ineg
       << ", \"Lz0\": " << Lz0 << ", \"Lz_drift\": " << (Lzf - Lz0)
       << ", \"min_eig\": " << min_eig << ", \"Etot0\": " << Etot0 << ", \"Etot_drift\": " << (Etotf - Etot0)
       << ", \"E_ave0\": " << Eae0 << ", \"E_aveb0\": " << Eaeb0
       << ", \"E_ave_fin\": " << Eae << ", \"E_aveb_fin\": " << Eaeb << ", \"n_win\": " << n_win << "\n}\n";
    std::cout << "[2f-full/" << p.adv << "] done: Nt=" << Nt << " I+=" << Ipos << " I-=" << Ineg
              << " Lz_drift=" << (Lzf - Lz0) << " min_eig=" << min_eig
              << " <Ee>:" << Eae0 << "->" << Eae << " <Eeb>:" << Eaeb0 << "->" << Eaeb << "\n";
}

} // namespace

int main(int argc, char** argv) {
    try {
        Params p = parse_args(argc, argv);
        omp_set_num_threads(std::min(3, std::max(1, p.threads)));
        if (p.mode == "2f-pure") run_2f_pure(p);
        else if (p.mode == "3f-pure") run_3f_pure(p);
        else if (p.mode == "2f-full") run_2f_full(p);
        else throw std::runtime_error("Unknown mode: " + p.mode);
    } catch (const std::exception& e) {
        std::cerr << "ERROR: " << e.what() << "\n";
        return 1;
    }
    return 0;
}
