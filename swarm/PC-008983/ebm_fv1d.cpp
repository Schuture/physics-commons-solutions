// Independent Conservative Shock-Capturing Finite-Volume (MUSCL-TVD + Rusanov + SSPRK2)
// 1.5D Oblique Compressible Expanding-Box MHD Solver (cross-check for spectral ebm_mhd)
//
// Conserved variables U = (rho_t, mx, my, mz, Btx, Bty, Btz, E_t):
//   rho_t = a^2 * rho, m = rho_t * u, B_t = (a^2 Bx, a By, a Bz), E_t = a^2 * E_tot
// Exact conservative 1.5D oblique equations along xi in [0, 2*pi), k' = (kx, ky, 0):
//   d_t U + d_xi F(U, a) = S(U, a)
// where div'(B_t) = d_xi(kx*Btx + ky*Bty) = 0 is satisfied identically at every cell face!
//
// Compile: g++ -O3 -std=c++17 ebm_fv1d.cpp -lm -o ebm_fv1d

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <array>
#include <algorithm>
#include <fstream>
#include <iomanip>
#include <random>

constexpr double PI = 3.14159265358979323846;
using Vec8 = std::array<double, 8>;

inline double minmod(double a, double b) {
    if (a * b <= 0.0) return 0.0;
    return (std::abs(a) < std::abs(b)) ? a : b;
}

inline double mc_limiter(double a, double b) {
    if (a * b <= 0.0) return 0.0;
    double c = 0.5 * (a + b);
    double s = (a > 0.0) ? 1.0 : -1.0;
    return s * std::min({2.0 * std::abs(a), 2.0 * std::abs(b), std::abs(c)});
}

struct FVParams {
    int Nx = 1024;
    double Lx = 2.0 * PI;
    double kx = 1.0, ky = 4.0;
    double gamma = 5.0 / 3.0;
    double beta0 = 0.5;
    double psi0_deg = 0.0;
    double a_dot = 0.1;
    double a_end = 12.0;
    double A0 = 0.5;
    int k_pkt = 1;
    double noise = 0.0;
    int seed = 77;
    double cfl = 0.4;
    std::string out_ts = "";
    std::string out_snap = "";
};

// Convert conservative U to primitive (rho_t, ux, uy, uz, Btx, Bty, Btz, p_phys) and wave speed
inline void cons_to_prim(const Vec8& U, double a, double gamma,
                         double& rt, double& ux, double& uy, double& uz,
                         double& Btx, double& Bty, double& Btz, double& p_phys) {
    rt = std::max(U[0], 1e-8);
    double inv_rt = 1.0 / rt;
    ux = U[1] * inv_rt; uy = U[2] * inv_rt; uz = U[3] * inv_rt;
    Btx = U[4]; Bty = U[5]; Btz = U[6];
    double inv_a = 1.0 / a, inv_a2 = inv_a * inv_a;
    double Bx = Btx * inv_a2, By = Bty * inv_a, Bz = Btz * inv_a;
    double E_phys = U[7] * inv_a2;
    double rho = rt * inv_a2;
    double ke = 0.5 * rho * (ux * ux + uy * uy + uz * uz);
    double me = 0.5 * (Bx * Bx + By * By + Bz * Bz);
    p_phys = std::max((gamma - 1.0) * (E_phys - ke - me), 1e-10 * inv_a2);
}

inline Vec8 flux_1d(const Vec8& U, double a, const FVParams& P, double& max_lam) {
    double rt, ux, uy, uz, Btx, Bty, Btz, p;
    cons_to_prim(U, a, P.gamma, rt, ux, uy, uz, Btx, Bty, Btz, p);
    double inv_a = 1.0 / a, inv_a2 = inv_a * inv_a, a2 = a * a;
    double Bx = Btx * inv_a2, By = Bty * inv_a, Bz = Btz * inv_a;
    double B2 = Bx * Bx + By * By + Bz * Bz;
    double Ptot = p + 0.5 * B2;
    double rho = rt * inv_a2;
    double E_phys = U[7] * inv_a2;
    double utx = ux, uty = uy * inv_a, utz = uz * inv_a;
    double u_n = P.kx * utx + P.ky * uty; // k' . u_t
    double Bt_n = P.kx * Btx + P.ky * Bty; // k' . B_t = const!
    double udotB = ux * Bx + uy * By + uz * Bz;

    double kphys = std::hypot(P.kx, P.ky * inv_a);
    double cf = std::sqrt((P.gamma * p + B2) / rho);
    max_lam = std::abs(u_n) + kphys * cf;

    Vec8 F;
    F[0] = rt * u_n;
    F[1] = rt * ux * u_n + a2 * Ptot * P.kx - Bx * Bt_n;
    F[2] = rt * uy * u_n + a  * Ptot * P.ky - By * Bt_n;
    F[3] = rt * uz * u_n                    - Bz * Bt_n;
    F[4] = u_n * Btx - Bt_n * utx;
    F[5] = u_n * Bty - Bt_n * uty;
    F[6] = u_n * Btz - Bt_n * utz;
    F[7] = a2 * (E_phys + Ptot) * u_n - udotB * Bt_n;
    return F;
}

inline Vec8 source_1d(const Vec8& U, double a, const FVParams& P) {
    double rt, ux, uy, uz, Btx, Bty, Btz, p;
    cons_to_prim(U, a, P.gamma, rt, ux, uy, uz, Btx, Bty, Btz, p);
    double inv_a = 1.0 / a, inv_a2 = inv_a * inv_a, a2 = a * a;
    double Bx = Btx * inv_a2;
    double fac = -P.a_dot * inv_a;
    Vec8 S = {0, 0, 0, 0, 0, 0, 0, 0};
    S[2] = fac * rt * uy;
    S[3] = fac * rt * uz;
    S[7] = fac * (rt * (uy * uy + uz * uz) + 2.0 * a2 * p + a2 * Bx * Bx);
    return S;
}

void rhs_fv(const std::vector<Vec8>& U, double a, const FVParams& P, std::vector<Vec8>& dU, double& max_lam_all) {
    int N = P.Nx;
    double inv_dx = N / P.Lx;
    // Compute cell slopes in primitive variables for positivity-preserving MUSCL reconstruction
    std::vector<Vec8> W(N), dW(N);
    for (int i = 0; i < N; ++i) {
        double rt, ux, uy, uz, Btx, Bty, Btz, p;
        cons_to_prim(U[i], a, P.gamma, rt, ux, uy, uz, Btx, Bty, Btz, p);
        W[i] = {rt, ux, uy, uz, Btx, Bty, Btz, p};
    }
    for (int i = 0; i < N; ++i) {
        int im = (i - 1 + N) % N, ip = (i + 1) % N;
        for (int v = 0; v < 8; ++v) dW[i][v] = mc_limiter(W[i][v] - W[im][v], W[ip][v] - W[i][v]);
    }
    auto prim_to_cons = [&](const Vec8& w) -> Vec8 {
        double rt = std::max(w[0], 1e-8), ux = w[1], uy = w[2], uz = w[3];
        double Btx = w[4], Bty = w[5], Btz = w[6], p = std::max(w[7], 1e-10 / (a * a));
        double inv_a = 1.0 / a, inv_a2 = inv_a * inv_a, a2 = a * a;
        double Bx = Btx * inv_a2, By = Bty * inv_a, Bz = Btz * inv_a;
        double E_t = 0.5 * rt * (ux * ux + uy * uy + uz * uz) + a2 * p / (P.gamma - 1.0)
                   + 0.5 * a2 * (Bx * Bx + By * By + Bz * Bz);
        return {rt, rt * ux, rt * uy, rt * uz, Btx, Bty, Btz, E_t};
    };

    std::vector<Vec8> F_face(N);
    max_lam_all = 0.0;
    for (int i = 0; i < N; ++i) {
        int ip = (i + 1) % N;
        Vec8 wL, wR;
        for (int v = 0; v < 8; ++v) {
            wL[v] = W[i][v]  + 0.5 * dW[i][v];
            wR[v] = W[ip][v] - 0.5 * dW[ip][v];
        }
        Vec8 UL = prim_to_cons(wL), UR = prim_to_cons(wR);
        double lamL = 0.0, lamR = 0.0;
        Vec8 FL = flux_1d(UL, a, P, lamL);
        Vec8 FR = flux_1d(UR, a, P, lamR);
        double smax = std::max(lamL, lamR);
        if (smax > max_lam_all) max_lam_all = smax;
        for (int v = 0; v < 8; ++v) F_face[i][v] = 0.5 * (FL[v] + FR[v]) - 0.5 * smax * (UR[v] - UL[v]);
    }
    for (int i = 0; i < N; ++i) {
        int im = (i - 1 + N) % N;
        Vec8 S = source_1d(U[i], a, P);
        for (int v = 0; v < 8; ++v) dU[i][v] = -inv_dx * (F_face[i][v] - F_face[im][v]) + S[v];
    }
}

int main(int argc, char** argv) {
    FVParams P;
    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        auto gd = [&]() { return std::atof(argv[++i]); };
        auto gi = [&]() { return std::atoi(argv[++i]); };
        if (arg == "--Nx") P.Nx = gi();
        else if (arg == "--alpha0") P.ky = gd() * P.kx;
        else if (arg == "--beta0") P.beta0 = gd();
        else if (arg == "--psi0") P.psi0_deg = gd();
        else if (arg == "--a_dot") P.a_dot = gd();
        else if (arg == "--a_end") P.a_end = gd();
        else if (arg == "--A0") P.A0 = gd();
        else if (arg == "--k_pkt") P.k_pkt = gi();
        else if (arg == "--noise") P.noise = gd();
        else if (arg == "--seed") P.seed = gi();
        else if (arg == "--cfl") P.cfl = gd();
        else if (arg == "--out_ts") P.out_ts = argv[++i];
        else if (arg == "--out_snap") P.out_snap = argv[++i];
    }

    int N = P.Nx;
    double psi = P.psi0_deg * PI / 180.0;
    double B0x = std::cos(psi), B0y = std::sin(psi);
    double p0 = 0.5 * P.beta0;
    std::mt19937_64 rng(P.seed);
    std::normal_distribution<double> gd(0.0, 1.0);

    std::vector<Vec8> U(N), U1(N), dU(N);
    for (int i = 0; i < N; ++i) {
        double xi = P.Lx * (i + 0.5) / N;
        double dBz = std::sqrt(2.0) * P.A0 * std::cos(P.k_pkt * xi);
        double rt = 1.0 + (P.noise > 0.0 ? P.noise * gd(rng) : 0.0);
        double ux = 0.0, uy = 0.0, uz = -dBz;
        double Btx = B0x, Bty = B0y, Btz = dBz;
        double E = 0.5 * rt * uz * uz + p0 / (P.gamma - 1.0) + 0.5 * (Btx * Btx + Bty * Bty + Btz * Btz);
        U[i] = {rt, rt * ux, rt * uy, rt * uz, Btx, Bty, Btz, E};
    }

    double t = 0.0, a = 1.0, target_t = (P.a_end - 1.0) / P.a_dot;
    double dx = P.Lx / N;
    double peak_theta = 0.0, a_peak = 1.0, CB_peak = 0.0, sc_peak = 0.0, peak_fsb90 = 0.0, a_onset90 = -1.0;

    auto diag = [&](double a_cur) {
        double inv_a = 1.0 / a_cur, inv_a2 = inv_a * inv_a;
        double b0x = B0x * inv_a2, b0y = B0y * inv_a;
        double B0m = std::hypot(b0x, b0y);
        double bxu = b0x / B0m, byu = b0y / B0m;
        double rho0 = inv_a2;
        double sum_dB2 = 0, sum_Bm = 0, sum_Bm2 = 0, sum_zp2 = 0, sum_zm2 = 0;
        double max_th = 0; int c90 = 0;
        for (int i = 0; i < N; ++i) {
            double rt, ux, uy, uz, Btx, Bty, Btz, p;
            cons_to_prim(U[i], a_cur, P.gamma, rt, ux, uy, uz, Btx, Bty, Btz, p);
            double Bx = Btx * inv_a2, By = Bty * inv_a, Bz = Btz * inv_a;
            double dBx = Bx - b0x, dBy = By - b0y, dBz = Bz;
            double Bm = std::sqrt(Bx * Bx + By * By + Bz * Bz);
            double Bpar = Bx * bxu + By * byu;
            double th = std::acos(std::clamp(Bpar / std::max(Bm, 1e-30), -1.0, 1.0)) * 180.0 / PI;
            if (th > max_th) max_th = th;
            if (th > 90.0) c90++;
            sum_dB2 += dBx * dBx + dBy * dBy + dBz * dBz;
            sum_Bm += Bm; sum_Bm2 += Bm * Bm;
            double isr = 1.0 / std::sqrt(rho0);
            double dbx = dBx * isr, dby = dBy * isr, dbz = dBz * isr;
            sum_zp2 += (ux - dbx) * (ux - dbx) + (uy - dby) * (uy - dby) + (uz - dbz) * (uz - dbz);
            sum_zm2 += (ux + dbx) * (ux + dbx) + (uy + dby) * (uy + dby) + (uz + dbz) * (uz + dbz);
        }
        double dB_rms = std::sqrt(sum_dB2 / N);
        double mean_Bm = sum_Bm / N;
        double std_Bm = std::sqrt(std::max(0.0, sum_Bm2 / N - mean_Bm * mean_Bm));
        double CB = std_Bm / std::max(dB_rms, 1e-12);
        double sc = (sum_zp2 - sum_zm2) / std::max(sum_zp2 + sum_zm2, 1e-30);
        double f90 = (double)c90 / N;
        if (max_th > peak_theta) { peak_theta = max_th; a_peak = a_cur; CB_peak = CB; sc_peak = sc; }
        if (f90 > peak_fsb90) peak_fsb90 = f90;
        if (max_th >= 90.0 && a_onset90 < 0.0) a_onset90 = a_cur;
    };

    int step = 0;
    diag(a);
    while (t < target_t - 1e-12 && step < 1000000) {
        double ml1 = 1.0, ml2 = 1.0;
        rhs_fv(U, a, P, dU, ml1);
        double dt = std::min(0.05, P.cfl * dx / std::max(ml1, 1e-6));
        if (t + dt > target_t) dt = target_t - t;
        for (int i = 0; i < N; ++i)
            for (int v = 0; v < 8; ++v) U1[i][v] = U[i][v] + dt * dU[i][v];
        double a1 = 1.0 + P.a_dot * (t + dt);
        rhs_fv(U1, a1, P, dU, ml2);
        for (int i = 0; i < N; ++i)
            for (int v = 0; v < 8; ++v) U[i][v] = 0.5 * (U[i][v] + U1[i][v] + dt * dU[i][v]);
        t += dt; a = 1.0 + P.a_dot * t; step++;
        if (step % 20 == 0 || t >= target_t - 1e-12) diag(a);
    }

    std::printf("FV_SUMMARY: {\"steps\":%d,\"Nx\":%d,\"A0\":%.4f,\"alpha0\":%.3f,\"beta0\":%.3f,\"a_dot\":%.4f,"
                "\"peak_theta\":%.4f,\"a_peak\":%.4f,\"CB_peak\":%.5f,\"sc_peak\":%.5f,\"peak_fsb90\":%.5f,\"a_onset90\":%.4f}\n",
                step, N, P.A0, P.ky / P.kx, P.beta0, P.a_dot, peak_theta, a_peak, CB_peak, sc_peak, peak_fsb90, a_onset90);
    return 0;
}
