// pic2d_fast.cpp — Optimized 2D3V (and 1D3V when Ny==1) electromagnetic PIC
// Identical physics & exact discretization to pic2d.cpp:
//   Units: c = 1, eps0 = 1, mu0 = 1, m_e = 1, |q_e| = q_i = 1, n0 = 1
//     => omega_pe = 1, d_e = 1, m_i = mi_me, omega_pi = 1/sqrt(mi_me), d_i = sqrt(mi_me).
//   Scheme: Yee FDTD + relativistic Boris pusher + Esirkepov (2001) exact
//           charge-conserving quadratic B-spline (TSC) current deposition.
// Optimizations:
//   - Reuses 2 x-stencils + 2 y-stencils for all 6 field interpolations (3x fewer stencils)
//   - Reuses Sx/Sy arrays for Esirkepov Jx, Jy and midpoint Jz
//   - Ghost-free fast branchless periodic wrap (guaranteed |d| <= 2)
//   - Parallel moment/energy diagnostics
//   - Adds --damp_B_until (optional controlled suppression of self-generated EM fields
//     during electron stage), --out directory check, --init_Ey_from_gamma (optional).
//
// Compile: g++ -O3 -march=native -fopenmp -std=c++17 pic2d_fast.cpp -o pic2d_fast

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>
#include <omp.h>

static constexpr double PI = 3.14159265358979323846;

struct RNG {
    uint64_t s;
    explicit RNG(uint64_t seed) : s(seed) {}
    inline uint64_t next_u64() {
        uint64_t z = (s += 0x9e3779b97f4a7c15ULL);
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        return z ^ (z >> 31);
    }
    inline double uniform() {
        return (next_u64() >> 11) * (1.0 / 9007199254740992.0);
    }
    inline double gauss() {
        double u1 = std::max(1e-15, uniform());
        double u2 = uniform();
        return std::sqrt(-2.0 * std::log(u1)) * std::cos(2.0 * PI * u2);
    }
};

static void fft1d(std::vector<std::complex<double>>& a, bool invert = false) {
    int n = (int)a.size();
    for (int i = 1, j = 0; i < n; i++) {
        int bit = n >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) std::swap(a[i], a[j]);
    }
    for (int len = 2; len <= n; len <<= 1) {
        double ang = 2.0 * PI / len * (invert ? 1.0 : -1.0);
        std::complex<double> wlen(std::cos(ang), std::sin(ang));
        for (int i = 0; i < n; i += len) {
            std::complex<double> w(1.0, 0.0);
            for (int j = 0; j < len / 2; j++) {
                auto u = a[i + j];
                auto v = a[i + j + len / 2] * w;
                a[i + j] = u + v;
                a[i + j + len / 2] = u - v;
                w *= wlen;
            }
        }
    }
    if (invert) for (auto& x : a) x /= n;
}

static bool is_pow2(int n) { return n > 0 && (n & (n - 1)) == 0; }

static void dft1d_gen(std::vector<std::complex<double>>& a) {
    int n = (int)a.size();
    if (is_pow2(n)) { fft1d(a, false); return; }
    std::vector<std::complex<double>> out(n, 0.0);
    for (int k = 0; k < n; k++) {
        double c = -2.0 * PI * k / n;
        std::complex<double> s(0.0, 0.0);
        for (int j = 0; j < n; j++) s += a[j] * std::polar(1.0, c * j);
        out[k] = s;
    }
    a.swap(out);
}

static void fft2d_power(const std::vector<double>& f, int Nx, int Ny, std::vector<double>& pwr) {
    std::vector<std::complex<double>> buf(Nx * Ny);
    for (int i = 0; i < Nx * Ny; i++) buf[i] = f[i];
    std::vector<std::complex<double>> row(Nx);
    for (int j = 0; j < Ny; j++) {
        for (int i = 0; i < Nx; i++) row[i] = buf[i * Ny + j];
        dft1d_gen(row);
        for (int i = 0; i < Nx; i++) buf[i * Ny + j] = row[i];
    }
    if (Ny > 1) {
        std::vector<std::complex<double>> col(Ny);
        for (int i = 0; i < Nx; i++) {
            for (int j = 0; j < Ny; j++) col[j] = buf[i * Ny + j];
            dft1d_gen(col);
            for (int j = 0; j < Ny; j++) buf[i * Ny + j] = col[j];
        }
    }
    double norm = 1.0 / (double(Nx) * double(Ny));
    norm *= norm;
    pwr.resize(Nx * Ny);
    for (int i = 0; i < Nx * Ny; i++) pwr[i] = std::norm(buf[i]) * norm;
}

inline int fast_wrap(int i, int N) {
    if (i < 0) i += N;
    else if (i >= N) i -= N;
    return i;
}

// Fast round-to-nearest integer for moderate x (exact for |x| < 1e7)
inline void tsc_fast(double u, int& k, double w[3]) {
    k = (int)std::floor(u + 0.5);
    double d = u - double(k);
    double d2 = d * d;
    w[0] = 0.5 * (0.25 - d + d2);
    w[1] = 0.75 - d2;
    w[2] = 0.5 * (0.25 + d + d2);
}

// Precompute periodic indices for 3-point stencil around k
inline void idx3(int k, int N, int idx[3]) {
    int im = k - 1, ic = k, ip = k + 1;
    if (im < 0) im += N; else if (im >= N) im -= N;
    if (ic < 0) ic += N; else if (ic >= N) ic -= N;
    if (ip < 0) ip += N; else if (ip >= N) ip -= N;
    idx[0] = im; idx[1] = ic; idx[2] = ip;
}

struct Params {
    int Nx = 128, Ny = 128;
    double Lx = 64.0, Ly = 64.0;
    double mi_me = 25.0;
    double vthe = 0.25;
    double Ti_Te = 1.0;
    int ppc = 64;
    double dt_fac = 0.45;
    double t_end = 500.0;
    double S0 = 0.2;
    double a0_override = -1.0;
    int shear_mode = 1;
    double u_beam_i = 0.0;
    double u_beam_e = 0.0;
    double aniso_e = 1.0;
    double aniso_i = 1.0;
    double beta_e_seed = 0.0;     // <Bz^2/2> / (n0 Te)
    double k_seed_de = 0.3;
    double dk_seed_frac = 0.25;
    int seed_1d = 0;
    double seed_by_aniso = 0.0;
    double seed_k_mode = 0.0;
    double seed_ey_ratio = 0.0;   // optional Ey(x) = -ratio * Bz(x) to match pure growing eigenmode
    double nu_e_iso = 0.0;
    double damp_B_until = -1.0;   // if >=0, zero B (and Ey, Ez) while t < damp_B_until (keeps longitudinal Ex!)
    double diag_dt = 2.0;
    double spec_dt = 50.0;
    int smooth_passes = 0;
    int freeze_ions = 0;
    int freeze_electrons = 0;
    double zero_force_after_t = -1.0;
    int order = 2;                // 2 = TSC (default), 1 = CIC (faster, check convergence vs TSC)
    uint64_t seed = 12345ULL;
    std::string out_dir = ".";
    int dump_gauss = 0;
    int dump_fields = 0;
};

static Params parse_args(int argc, char** argv) {
    Params p;
    for (int i = 1; i < argc; i++) {
        std::string a = argv[i];
        auto need = [&]() -> std::string {
            if (i + 1 >= argc) { std::cerr << "Missing value for " << a << "\n"; std::exit(1); }
            return argv[++i];
        };
        if (a == "--Nx") p.Nx = std::stoi(need());
        else if (a == "--Ny") p.Ny = std::stoi(need());
        else if (a == "--Lx") p.Lx = std::stod(need());
        else if (a == "--Ly") p.Ly = std::stod(need());
        else if (a == "--mi_me") p.mi_me = std::stod(need());
        else if (a == "--vthe") p.vthe = std::stod(need());
        else if (a == "--Ti_Te") p.Ti_Te = std::stod(need());
        else if (a == "--ppc") p.ppc = std::stoi(need());
        else if (a == "--dt_fac") p.dt_fac = std::stod(need());
        else if (a == "--t_end") p.t_end = std::stod(need());
        else if (a == "--S0") p.S0 = std::stod(need());
        else if (a == "--a0") p.a0_override = std::stod(need());
        else if (a == "--shear_mode") p.shear_mode = std::stoi(need());
        else if (a == "--u_beam_i") p.u_beam_i = std::stod(need());
        else if (a == "--u_beam_e") p.u_beam_e = std::stod(need());
        else if (a == "--aniso_e") p.aniso_e = std::stod(need());
        else if (a == "--aniso_i") p.aniso_i = std::stod(need());
        else if (a == "--beta_e_seed") p.beta_e_seed = std::stod(need());
        else if (a == "--k_seed_de") p.k_seed_de = std::stod(need());
        else if (a == "--dk_seed_frac") p.dk_seed_frac = std::stod(need());
        else if (a == "--seed_1d") p.seed_1d = std::stoi(need());
        else if (a == "--seed_by_aniso") p.seed_by_aniso = std::stod(need());
        else if (a == "--seed_k_mode") p.seed_k_mode = std::stod(need());
        else if (a == "--seed_ey_ratio") p.seed_ey_ratio = std::stod(need());
        else if (a == "--nu_e_iso") p.nu_e_iso = std::stod(need());
        else if (a == "--damp_B_until") p.damp_B_until = std::stod(need());
        else if (a == "--diag_dt") p.diag_dt = std::stod(need());
        else if (a == "--spec_dt") p.spec_dt = std::stod(need());
        else if (a == "--smooth") p.smooth_passes = std::stoi(need());
        else if (a == "--freeze_ions") p.freeze_ions = std::stoi(need());
        else if (a == "--freeze_electrons") p.freeze_electrons = std::stoi(need());
        else if (a == "--zero_force_after_t") p.zero_force_after_t = std::stod(need());
        else if (a == "--order") p.order = std::stoi(need());
        else if (a == "--seed") p.seed = std::stoull(need());
        else if (a == "--out") p.out_dir = need();
        else if (a == "--dump_gauss") p.dump_gauss = std::stoi(need());
        else if (a == "--dump_fields") p.dump_fields = std::stoi(need());
        else { std::cerr << "Unknown arg: " << a << "\n"; std::exit(1); }
    }
    return p;
}

static void binomial_smooth(std::vector<double>& f, int Nx, int Ny, int passes) {
    if (passes <= 0) return;
    std::vector<double> tmp(Nx * Ny);
    for (int pass = 0; pass < passes; pass++) {
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < Nx; i++) {
            int im = (i == 0) ? Nx - 1 : i - 1;
            int ip = (i == Nx - 1) ? 0 : i + 1;
            for (int j = 0; j < Ny; j++) {
                tmp[i * Ny + j] = 0.25 * f[im * Ny + j] + 0.5 * f[i * Ny + j] + 0.25 * f[ip * Ny + j];
            }
        }
        if (Ny > 1) {
            #pragma omp parallel for schedule(static)
            for (int i = 0; i < Nx; i++) {
                for (int j = 0; j < Ny; j++) {
                    int jm = (j == 0) ? Ny - 1 : j - 1;
                    int jp = (j == Ny - 1) ? 0 : j + 1;
                    f[i * Ny + j] = 0.25 * tmp[i * Ny + jm] + 0.5 * tmp[i * Ny + j] + 0.25 * tmp[i * Ny + jp];
                }
            }
        } else {
            f.swap(tmp);
        }
    }
}

int main(int argc, char** argv) {
    Params p = parse_args(argc, argv);
    if (p.Ny == 1) p.Ly = p.Lx;
    std::filesystem::create_directories(p.out_dir);

    const int Nx = p.Nx, Ny = p.Ny;
    const int Nc = Nx * Ny;
    const double dx = p.Lx / Nx;
    const double dy = (Ny > 1) ? (p.Ly / Ny) : 1.0;
    const double inv_dx = 1.0 / dx;
    const double inv_dy = (Ny > 1) ? (1.0 / dy) : 0.0;
    const double cfl_dt = (Ny > 1) ? (1.0 / std::sqrt(inv_dx * inv_dx + inv_dy * inv_dy)) : dx;
    const double dt = p.dt_fac * cfl_dt;

    const double me = 1.0;
    const double mi = p.mi_me;
    const double Te = p.vthe * p.vthe;
    const double Ti = p.Ti_Te * Te;
    const double vthi = std::sqrt(Ti / mi);
    const double di = std::sqrt(mi);
    const double Pe0 = Te;
    const double Pi0 = Ti;
    const double a0 = (p.a0_override >= 0.0)
                          ? p.a0_override
                          : (p.S0 * PI * PI * p.vthe * vthi / p.Lx);
    const double a0_hat_i = a0 * p.Lx / (vthi * vthi);
    const double a0_hat_e = a0 * p.Lx / (p.vthe * p.vthe);
    const int nsteps = (int)std::ceil(p.t_end / dt);
    const int nthreads = omp_get_max_threads();

    std::cout << "# pic2d_fast: Nx=" << Nx << " Ny=" << Ny << " Lx=" << p.Lx << " Ly=" << p.Ly
              << " dx=" << dx << " dt=" << dt << " nsteps=" << nsteps
              << " mi/me=" << mi << " d_i=" << di << " L/d_i=" << p.Lx / di
              << " vthe=" << p.vthe << " vthi=" << vthi << " Ti/Te=" << p.Ti_Te
              << " S0=" << p.S0 << " a0=" << a0 << " a0_hat_i=" << a0_hat_i
              << " ppc=" << p.ppc << " order=" << p.order << " smooth=" << p.smooth_passes
              << " beta_e_seed=" << p.beta_e_seed << " k_seed_de=" << p.k_seed_de
              << " nu_e_iso=" << p.nu_e_iso << " damp_B_until=" << p.damp_B_until
              << " threads=" << nthreads << std::endl;

    std::vector<double> Ex(Nc, 0.0), Ey(Nc, 0.0), Ez(Nc, 0.0);
    std::vector<double> Bx(Nc, 0.0), By(Nc, 0.0), Bz(Nc, 0.0);
    std::vector<double> Jx(Nc, 0.0), Jy(Nc, 0.0), Jz(Nc, 0.0);

    // Optional initial divergence-free Bz(x,y) seed
    if (p.seed_by_aniso > 0.0 && p.seed_k_mode > 0.0) {
        double k = 2.0 * PI * p.seed_k_mode / p.Lx;
        for (int i = 0; i < Nx; i++) {
            double xc = (i + 0.5) * dx;
            double v = p.seed_by_aniso * std::sin(k * xc);
            double ev = -p.seed_ey_ratio * p.seed_by_aniso * std::cos(k * i * dx);
            for (int j = 0; j < Ny; j++) {
                Bz[i * Ny + j] = v;
                Ey[i * Ny + j] = ev;
            }
        }
    } else if (p.beta_e_seed > 0.0) {
        RNG rng_b(p.seed ^ 0xB5EED1234ULL);
        double k0 = p.k_seed_de;
        double dk = std::max(0.05 * k0, p.dk_seed_frac * k0);
        int mx_max = std::min(Nx / 3, (int)std::ceil((k0 + 3.0 * dk) * p.Lx / (2.0 * PI)));
        int my_max = (Ny > 1 && !p.seed_1d)
                         ? std::min(Ny / 3, (int)std::ceil((k0 + 3.0 * dk) * p.Ly / (2.0 * PI)))
                         : 0;
        struct Mode { double kx, ky, amp, phi; };
        std::vector<Mode> modes;
        for (int mx = -mx_max; mx <= mx_max; mx++) {
            for (int my = -my_max; my <= my_max; my++) {
                if (mx == 0 && my == 0) continue;
                if (mx < 0 || (mx == 0 && my < 0)) continue;
                double kx = 2.0 * PI * mx / p.Lx;
                double ky = (Ny > 1) ? (2.0 * PI * my / p.Ly) : 0.0;
                double km = std::sqrt(kx * kx + ky * ky);
                double w = std::exp(-0.5 * std::pow((km - k0) / dk, 2.0));
                if (w > 1e-3) modes.push_back({kx, ky, w * std::abs(rng_b.gauss()), 2.0 * PI * rng_b.uniform()});
            }
        }
        double sum_b2 = 0.0;
        for (int i = 0; i < Nx; i++) {
            double xc = (i + 0.5) * dx;
            for (int j = 0; j < Ny; j++) {
                double yc = (Ny > 1) ? ((j + 0.5) * dy) : 0.0;
                double val = 0.0;
                for (const auto& m : modes) val += m.amp * std::cos(m.kx * xc + m.ky * yc + m.phi);
                Bz[i * Ny + j] = val;
                sum_b2 += val * val;
            }
        }
        double mean_b2 = sum_b2 / Nc;
        if (mean_b2 > 0.0) {
            double scale = std::sqrt(2.0 * p.beta_e_seed * Pe0 / mean_b2);
            for (auto& v : Bz) v *= scale;
        }
        std::cout << "# Seeded Bz modes=" << modes.size() << " target_beta_e_inv=" << p.beta_e_seed << std::endl;
    }

    const int64_t Npair = int64_t(Nc) * int64_t(p.ppc);
    const int64_t Np = 2 * Npair;
    const double q_mag = 1.0 / double(p.ppc);
    std::vector<double> px(Np), py(Np), ux(Np), uy(Np), uz(Np);
    std::vector<uint8_t> sp(Np);

    const double sx_e = p.vthe / std::sqrt(std::sqrt(p.aniso_e));
    const double sy_e = p.vthe * std::sqrt(std::sqrt(p.aniso_e));
    const double sx_i = vthi / std::sqrt(std::sqrt(p.aniso_i));
    const double sy_i = vthi * std::sqrt(std::sqrt(p.aniso_i));

    #pragma omp parallel for schedule(static)
    for (int cell = 0; cell < Nc; cell++) {
        int ix = cell / Ny;
        int iy = cell % Ny;
        RNG rng(p.seed + uint64_t(cell) * 1000003ULL + 7ULL);
        for (int k = 0; k < p.ppc; k++) {
            int64_t ie = int64_t(cell) * p.ppc + k;
            int64_t ii = Npair + ie;
            double x = (ix + rng.uniform()) * dx;
            double y = (Ny > 1) ? ((iy + rng.uniform()) * dy) : 0.0;
            px[ie] = x; py[ie] = y; sp[ie] = 0;
            px[ii] = x; py[ii] = y; sp[ii] = 1;

            double sgn_e = (k % 2 == 0) ? 1.0 : -1.0;
            double sgn_i = ((k / 2) % 2 == 0) ? 1.0 : -1.0;
            double vxe = sx_e * rng.gauss();
            double vye = sy_e * rng.gauss() + sgn_e * p.u_beam_e;
            double vze = sx_e * rng.gauss();
            double v2e = std::min(0.99, vxe * vxe + vye * vye + vze * vze);
            double ge = 1.0 / std::sqrt(1.0 - v2e);
            ux[ie] = ge * vxe; uy[ie] = ge * vye; uz[ie] = ge * vze;

            double vxi = sx_i * rng.gauss();
            double vyi = sy_i * rng.gauss() + sgn_i * p.u_beam_i;
            double vzi = sx_i * rng.gauss();
            double v2i = std::min(0.99, vxi * vxi + vyi * vyi + vzi * vzi);
            double gi = 1.0 / std::sqrt(1.0 - v2i);
            ux[ii] = gi * vxi; uy[ii] = gi * vyi; uz[ii] = gi * vzi;
        }
    }

    auto push_B = [&](double hdt) {
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < Nx; i++) {
            int ip = (i == Nx - 1) ? 0 : i + 1;
            int row = i * Ny, rowp = ip * Ny;
            for (int j = 0; j < Ny; j++) {
                int jp = (j == Ny - 1) ? 0 : j + 1;
                int idx = row + j;
                double dEy_dx = (Ey[rowp + j] - Ey[idx]) * inv_dx;
                double dEz_dx = (Ez[rowp + j] - Ez[idx]) * inv_dx;
                double dEx_dy = (Ny > 1) ? (Ex[row + jp] - Ex[idx]) * inv_dy : 0.0;
                double dEz_dy = (Ny > 1) ? (Ez[row + jp] - Ez[idx]) * inv_dy : 0.0;
                Bx[idx] -= hdt * dEz_dy;
                By[idx] += hdt * dEz_dx;
                Bz[idx] -= hdt * (dEy_dx - dEx_dy);
            }
        }
    };

    auto push_E = [&](double fdt) {
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < Nx; i++) {
            int im = (i == 0) ? Nx - 1 : i - 1;
            int row = i * Ny, rowm = im * Ny;
            for (int j = 0; j < Ny; j++) {
                int jm = (j == 0) ? Ny - 1 : j - 1;
                int idx = row + j;
                double dBz_dy = (Ny > 1) ? (Bz[idx] - Bz[row + jm]) * inv_dy : 0.0;
                double dBz_dx = (Bz[idx] - Bz[rowm + j]) * inv_dx;
                double dBy_dx = (By[idx] - By[rowm + j]) * inv_dx;
                double dBx_dy = (Ny > 1) ? (Bx[idx] - Bx[row + jm]) * inv_dy : 0.0;
                Ex[idx] += fdt * (dBz_dy - Jx[idx]);
                Ey[idx] += fdt * (-dBz_dx - Jy[idx]);
                Ez[idx] += fdt * (dBy_dx - dBx_dy - Jz[idx]);
            }
        }
    };

    // Half-backward Boris push (t = 0 -> -dt/2)
    {
        double hdt_b = -0.5 * dt;
        #pragma omp parallel for schedule(static)
        for (int64_t m = 0; m < Np; m++) {
            double qm = (sp[m] == 0) ? -1.0 : (1.0 / mi);
            double x = px[m] * inv_dx;
            double y = (Ny > 1) ? (py[m] * inv_dy) : 0.0;
            int kx0, kx1, ky0, ky1;
            double wx0[3], wx1[3], wy0[3], wy1[3];
            int ix0[3], ix1[3], iy0[3], iy1[3];
            tsc_fast(x, kx0, wx0); idx3(kx0, Nx, ix0);
            tsc_fast(x - 0.5, kx1, wx1); idx3(kx1, Nx, ix1);
            double ex = 0, ey = 0, ez = 0, bx = 0, by = 0, bz = 0;
            if (Ny > 1) {
                tsc_fast(y, ky0, wy0); idx3(ky0, Ny, iy0);
                tsc_fast(y - 0.5, ky1, wy1); idx3(ky1, Ny, iy1);
                for (int a = 0; a < 3; a++) {
                    int r0 = ix0[a] * Ny, r1 = ix1[a] * Ny;
                    double wxa = wx0[a], wxh = wx1[a];
                    double sey = 0, sez = 0, sbx = 0, sex = 0, sby = 0, sbz = 0;
                    for (int b = 0; b < 3; b++) {
                        int j0 = iy0[b], j1 = iy1[b];
                        double wya = wy0[b], wyh = wy1[b];
                        sey += wyh * Ey[r0 + j1];
                        sez += wya * Ez[r0 + j0];
                        sbx += wyh * Bx[r0 + j1];
                        sex += wya * Ex[r1 + j0];
                        sby += wya * By[r1 + j0];
                        sbz += wyh * Bz[r1 + j1];
                    }
                    ey += wxa * sey; ez += wxa * sez; bx += wxa * sbx;
                    ex += wxh * sex; by += wxh * sby; bz += wxh * sbz;
                }
            } else {
                for (int a = 0; a < 3; a++) {
                    ey += wx0[a] * Ey[ix0[a]]; ez += wx0[a] * Ez[ix0[a]]; bx += wx0[a] * Bx[ix0[a]];
                    ex += wx1[a] * Ex[ix1[a]]; by += wx1[a] * By[ix1[a]]; bz += wx1[a] * Bz[ix1[a]];
                }
            }
            double hqm = hdt_b * qm;
            double umx = ux[m] + hqm * ex, umy = uy[m] + hqm * ey, umz = uz[m] + hqm * ez;
            double gam = std::sqrt(1.0 + umx*umx + umy*umy + umz*umz);
            double c_rot = hqm / gam;
            double tx = c_rot * bx, ty = c_rot * by, tz = c_rot * bz;
            double sfac = 2.0 / (1.0 + tx*tx + ty*ty + tz*tz);
            double sx = sfac * tx, sy = sfac * ty, sz = sfac * tz;
            double upx = umx + (umy*tz - umz*ty);
            double upy = umy + (umz*tx - umx*tz);
            double upz = umz + (umx*ty - umy*tx);
            ux[m] = umx + (upy*sz - upz*sy) + hqm * ex;
            uy[m] = umy + (upz*sx - upx*sz) + hqm * ey;
            uz[m] = umz + (upx*sy - upy*sx) + hqm * ez;
        }
    }

    std::vector<std::vector<double>> tJx(nthreads, std::vector<double>(Nc, 0.0));
    std::vector<std::vector<double>> tJy(nthreads, std::vector<double>(Nc, 0.0));
    std::vector<std::vector<double>> tJz(nthreads, std::vector<double>(Nc, 0.0));
    std::vector<RNG> trngs;
    for (int t = 0; t < nthreads; t++) trngs.emplace_back(p.seed ^ (0x5CA77E2000ULL + uint64_t(t) * 9973ULL));

    std::ofstream fhist(p.out_dir + "/history.csv");
    std::ofstream fspec(p.out_dir + "/spectra.csv");
    if (!fhist.is_open() || !fspec.is_open()) { std::cerr << "Failed to open output files\n"; return 1; }
    fhist << std::setprecision(8)
          << "t,t_vthi_L,EB,EE,EEx,EEy,EEz,EBx,EBy,EBz,EKe,EKi,Etot,"
          << "beta_inv_i,beta_inv_e,Me,Mi,Delta_e,Delta_i,Delta_e_glob,Delta_i_glob,"
          << "k_peak,k_mean,k_rms,rho_e_eff,rho_i_eff,gauss_max\n";
    fspec << std::setprecision(7) << "t,k_de,MB_tot,MB_z,MB_xy\n";

    std::vector<double> rho_cur(Nc), Bz_pow(Nc), Bx_pow(Nc), By_pow(Nc);
    const double dk_bin = 2.0 * PI / ((Ny > 1) ? std::max(p.Lx, p.Ly) : p.Lx);
    const double k_nyq = PI / std::min(dx, (Ny > 1 ? dy : dx));
    const int nbins = std::max(1, (int)std::floor(k_nyq / dk_bin));

    auto deposit_rho = [&](std::vector<double>& rho) {
        std::fill(rho.begin(), rho.end(), 0.0);
        std::vector<std::vector<double>> loc(nthreads, std::vector<double>(Nc, 0.0));
        #pragma omp parallel
        {
            auto& rl = loc[omp_get_thread_num()];
            #pragma omp for schedule(static)
            for (int64_t m = 0; m < Np; m++) {
                double q = (sp[m] == 0) ? -q_mag : q_mag;
                int kx, ky; double wx[3], wy[3]; int ix[3], iy[3];
                if (p.order == 2) {
                    tsc_fast(px[m] * inv_dx, kx, wx); idx3(kx, Nx, ix);
                    if (Ny > 1) {
                        tsc_fast(py[m] * inv_dy, ky, wy); idx3(ky, Ny, iy);
                        for (int a = 0; a < 3; a++)
                            for (int b = 0; b < 3; b++) rl[ix[a] * Ny + iy[b]] += q * wx[a] * wy[b];
                    } else {
                        for (int a = 0; a < 3; a++) rl[ix[a]] += q * wx[a];
                    }
                } else {
                    double fx = px[m] * inv_dx; int i0 = (int)std::floor(fx); double d = fx - i0;
                    int j0x = fast_wrap(i0, Nx), j1x = fast_wrap(i0 + 1, Nx);
                    if (Ny > 1) {
                        double fy = py[m] * inv_dy; int j0 = (int)std::floor(fy); double dyf = fy - j0;
                        int k0 = fast_wrap(j0, Ny), k1 = fast_wrap(j0 + 1, Ny);
                        rl[j0x * Ny + k0] += q * (1 - d) * (1 - dyf);
                        rl[j1x * Ny + k0] += q * d * (1 - dyf);
                        rl[j0x * Ny + k1] += q * (1 - d) * dyf;
                        rl[j1x * Ny + k1] += q * d * dyf;
                    } else {
                        rl[j0x] += q * (1 - d);
                        rl[j1x] += q * d;
                    }
                }
            }
        }
        for (int t = 0; t < nthreads; t++)
            for (int c = 0; c < Nc; c++) rho[c] += loc[t][c];
    };

    auto max_eig_ratio = [](double axx, double ayy, double azz, double axy, double axz, double ayz) -> double {
        double A[3][3] = {{axx, axy, axz}, {axy, ayy, ayz}, {axz, ayz, azz}};
        for (int it = 0; it < 15; it++) {
            int r = 0, c = 1;
            double mx = std::fabs(A[0][1]);
            if (std::fabs(A[0][2]) > mx) { mx = std::fabs(A[0][2]); r = 0; c = 2; }
            if (std::fabs(A[1][2]) > mx) { mx = std::fabs(A[1][2]); r = 1; c = 2; }
            if (mx < 1e-14) break;
            double phi = 0.5 * std::atan2(2.0 * A[r][c], A[r][r] - A[c][c]);
            double cs = std::cos(phi), sn = std::sin(phi);
            double arr = cs*cs*A[r][r] + 2*cs*sn*A[r][c] + sn*sn*A[c][c];
            double acc = sn*sn*A[r][r] - 2*cs*sn*A[r][c] + cs*cs*A[c][c];
            A[r][r] = arr; A[c][c] = acc; A[r][c] = A[c][r] = 0.0;
            int k = 3 - r - c;
            double ark = cs*A[r][k] + sn*A[c][k];
            double ack = -sn*A[r][k] + cs*A[c][k];
            A[r][k] = A[k][r] = ark; A[c][k] = A[k][c] = ack;
        }
        double e0 = A[0][0], e1 = A[1][1], e2 = A[2][2];
        double emax = std::max({e0, e1, e2});
        double eperp = 0.5 * (e0 + e1 + e2 - emax);
        return (eperp > 1e-30) ? (emax / eperp) : 1.0;
    };

    auto compute_diagnostics = [&](double t, bool write_spec) {
        double EBx = 0, EBy = 0, EBz = 0, EEx = 0, EEy = 0, EEz = 0;
        for (int c = 0; c < Nc; c++) {
            EBx += 0.5 * Bx[c] * Bx[c]; EBy += 0.5 * By[c] * By[c]; EBz += 0.5 * Bz[c] * Bz[c];
            EEx += 0.5 * Ex[c] * Ex[c]; EEy += 0.5 * Ey[c] * Ey[c]; EEz += 0.5 * Ez[c] * Ez[c];
        }
        double invN = 1.0 / double(Nc);
        EBx *= invN; EBy *= invN; EBz *= invN; EEx *= invN; EEy *= invN; EEz *= invN;
        double EB = EBx + EBy + EBz, EE = EEx + EEy + EEz;

        int cg = (p.ppc >= 32) ? 1 : 2;
        if (Ny == 1) cg = 1;
        int gx = std::max(1, Nx / cg), gy = std::max(1, (Ny > 1) ? Ny / cg : 1);
        int Ng = gx * gy;

        double EKe = 0, EKi = 0;
        std::vector<double> ne(Ng, 0), ni(Ng, 0);
        std::vector<double> vex(Ng, 0), vey(Ng, 0), vez(Ng, 0);
        std::vector<double> vix(Ng, 0), viy(Ng, 0), viz(Ng, 0);
        #pragma omp parallel for reduction(+:EKe,EKi) schedule(static)
        for (int64_t m = 0; m < Np; m++) {
            double g = std::sqrt(1.0 + ux[m]*ux[m] + uy[m]*uy[m] + uz[m]*uz[m]);
            if (sp[m] == 0) EKe += (g - 1.0) * me;
            else EKi += (g - 1.0) * mi;
        }
        for (int64_t m = 0; m < Np; m++) {
            double g = std::sqrt(1.0 + ux[m]*ux[m] + uy[m]*uy[m] + uz[m]*uz[m]);
            double vx = ux[m] / g, vy = uy[m] / g, vz = uz[m] / g;
            int ix = std::min(gx - 1, std::max(0, int(px[m] * inv_dx) / cg));
            int iy = (Ny > 1) ? std::min(gy - 1, std::max(0, int(py[m] * inv_dy) / cg)) : 0;
            int gi = ix * gy + iy;
            if (sp[m] == 0) { ne[gi] += 1.0; vex[gi] += vx; vey[gi] += vy; vez[gi] += vz; }
            else { ni[gi] += 1.0; vix[gi] += vx; viy[gi] += vy; viz[gi] += vz; }
        }
        EKe /= double(Npair); EKi /= double(Npair);
        double U2e = 0, U2i = 0;
        for (int g = 0; g < Ng; g++) {
            if (ne[g] > 0) { vex[g] /= ne[g]; vey[g] /= ne[g]; vez[g] /= ne[g]; }
            if (ni[g] > 0) { vix[g] /= ni[g]; viy[g] /= ni[g]; viz[g] /= ni[g]; }
            U2e += vex[g]*vex[g] + vey[g]*vey[g] + vez[g]*vez[g];
            U2i += vix[g]*vix[g] + viy[g]*viy[g] + viz[g]*viz[g];
        }
        double Me = std::sqrt(U2e / Ng) / p.vthe;
        double Mi = std::sqrt(U2i / Ng) / vthi;

        std::vector<double> pe_xx(Ng, 0), pe_yy(Ng, 0), pe_zz(Ng, 0), pe_xy(Ng, 0), pe_xz(Ng, 0), pe_yz(Ng, 0);
        std::vector<double> pi_xx(Ng, 0), pi_yy(Ng, 0), pi_zz(Ng, 0), pi_xy(Ng, 0), pi_xz(Ng, 0), pi_yz(Ng, 0);
        double pe_v2 = 0, pi_v2 = 0;
        for (int64_t m = 0; m < Np; m++) {
            double g = std::sqrt(1.0 + ux[m]*ux[m] + uy[m]*uy[m] + uz[m]*uz[m]);
            double vx = ux[m] / g, vy = uy[m] / g, vz = uz[m] / g;
            int ix = std::min(gx - 1, std::max(0, int(px[m] * inv_dx) / cg));
            int iy = (Ny > 1) ? std::min(gy - 1, std::max(0, int(py[m] * inv_dy) / cg)) : 0;
            int gi = ix * gy + iy;
            if (sp[m] == 0) {
                double wx = vx - vex[gi], wy = vy - vey[gi], wz = vz - vez[gi];
                pe_xx[gi] += g*wx*wx; pe_yy[gi] += g*wy*wy; pe_zz[gi] += g*wz*wz;
                pe_xy[gi] += g*wx*wy; pe_xz[gi] += g*wx*wz; pe_yz[gi] += g*wy*wz;
                pe_v2 += wx*wx + wy*wy + wz*wz;
            } else {
                double wx = vx - vix[gi], wy = vy - viy[gi], wz = vz - viz[gi];
                pi_xx[gi] += g*wx*wx; pi_yy[gi] += g*wy*wy; pi_zz[gi] += g*wz*wz;
                pi_xy[gi] += g*wx*wy; pi_xz[gi] += g*wx*wz; pi_yz[gi] += g*wy*wz;
                pi_v2 += wx*wx + wy*wy + wz*wz;
            }
        }
        double gpe_xx = 0, gpe_yy = 0, gpe_zz = 0, gpi_xx = 0, gpi_yy = 0, gpi_zz = 0;
        double sum_de2 = 0, sum_di2 = 0; int cnt_e = 0, cnt_i = 0;
        for (int g = 0; g < Ng; g++) {
            gpe_xx += pe_xx[g]; gpe_yy += pe_yy[g]; gpe_zz += pe_zz[g];
            gpi_xx += pi_xx[g]; gpi_yy += pi_yy[g]; gpi_zz += pi_zz[g];
            if (ne[g] > 8) { double r = max_eig_ratio(pe_xx[g], pe_yy[g], pe_zz[g], pe_xy[g], pe_xz[g], pe_yz[g]); sum_de2 += r*r; cnt_e++; }
            if (ni[g] > 8) { double r = max_eig_ratio(pi_xx[g], pi_yy[g], pi_zz[g], pi_xy[g], pi_xz[g], pi_yz[g]); sum_di2 += r*r; cnt_i++; }
        }
        double Delta_e = (cnt_e > 0) ? (std::sqrt(sum_de2 / cnt_e) - 1.0) : 0.0;
        double Delta_i = (cnt_i > 0) ? (std::sqrt(sum_di2 / cnt_i) - 1.0) : 0.0;
        double Delta_e_glob = gpe_yy / std::max(1e-30, 0.5 * (gpe_xx + gpe_zz)) - 1.0;
        double Delta_i_glob = gpi_yy / std::max(1e-30, 0.5 * (gpi_xx + gpi_zz)) - 1.0;

        fft2d_power(Bx, Nx, Ny, Bx_pow);
        fft2d_power(By, Nx, Ny, By_pow);
        fft2d_power(Bz, Nx, Ny, Bz_pow);
        std::vector<double> mb_tot(nbins, 0.0), mb_z(nbins, 0.0), mb_xy(nbins, 0.0);
        double num_k = 0, num_k2 = 0, den_k = 0;
        for (int ix = 0; ix < Nx; ix++) {
            int mx = (ix <= Nx / 2) ? ix : ix - Nx;
            double kx = 2.0 * PI * mx / p.Lx;
            for (int iy = 0; iy < Ny; iy++) {
                int my = (iy <= Ny / 2) ? iy : iy - Ny;
                double ky = (Ny > 1) ? (2.0 * PI * my / p.Ly) : 0.0;
                double km = std::sqrt(kx * kx + ky * ky);
                if (km == 0.0) continue;
                int idx = ix * Ny + iy;
                double pz = 0.5 * Bz_pow[idx];
                double pxy = 0.5 * (Bx_pow[idx] + By_pow[idx]);
                double pt = pz + pxy;
                int b = (int)std::llround(km / dk_bin) - 1;
                if (b >= 0 && b < nbins) { mb_tot[b] += pt; mb_z[b] += pz; mb_xy[b] += pxy; }
                if (km <= k_nyq) { num_k += km * pt; num_k2 += km * km * pt; den_k += pt; }
            }
        }
        int bpeak = 0;
        for (int b = 1; b < nbins; b++) if (mb_tot[b] > mb_tot[bpeak]) bpeak = b;
        double k_peak = (bpeak + 1) * dk_bin;
        double k_mean = (den_k > 0) ? (num_k / den_k) : 0.0;
        double k_rms = (den_k > 0) ? std::sqrt(num_k2 / den_k) : 0.0;
        if (write_spec) {
            for (int b = 0; b < nbins; b++)
                fspec << t << "," << (b + 1) * dk_bin << "," << mb_tot[b] << "," << mb_z[b] << "," << mb_xy[b] << "\n";
            fspec.flush();
        }
        double B_rms = std::sqrt(2.0 * EB);
        double vte_rms = std::sqrt(pe_v2 / (3.0 * Npair));
        double vti_rms = std::sqrt(pi_v2 / (3.0 * Npair));
        double rho_e_eff = (B_rms > 1e-12) ? (me * vte_rms / B_rms) : 1e12;
        double rho_i_eff = (B_rms > 1e-12) ? (mi * vti_rms / B_rms) : 1e12;

        double gauss_max = 0.0;
        if (p.dump_gauss) {
            deposit_rho(rho_cur);
            for (int i = 0; i < Nx; i++) {
                int im = (i == 0) ? Nx - 1 : i - 1;
                for (int j = 0; j < Ny; j++) {
                    int jm = (j == 0) ? Ny - 1 : j - 1;
                    int idx = i * Ny + j;
                    double divE = (Ex[idx] - Ex[im * Ny + j]) * inv_dx;
                    if (Ny > 1) divE += (Ey[idx] - Ey[i * Ny + jm]) * inv_dy;
                    gauss_max = std::max(gauss_max, std::fabs(divE - rho_cur[idx]));
                }
            }
        }
        fhist << t << "," << (t * vthi / p.Lx) << ","
              << EB << "," << EE << "," << EEx << "," << EEy << "," << EEz << ","
              << EBx << "," << EBy << "," << EBz << ","
              << EKe << "," << EKi << "," << (EB + EE + EKe + EKi) << ","
              << (EB / Pi0) << "," << (EB / Pe0) << ","
              << Me << "," << Mi << ","
              << Delta_e << "," << Delta_i << "," << Delta_e_glob << "," << Delta_i_glob << ","
              << k_peak << "," << k_mean << "," << k_rms << ","
              << rho_e_eff << "," << rho_i_eff << "," << gauss_max << "\n";
        fhist.flush();
    };

    compute_diagnostics(0.0, true);
    double next_diag = p.diag_dt, next_spec = p.spec_dt;
    double t_wall0 = omp_get_wtime();
    const double nu_prob = (p.nu_e_iso > 0.0) ? (1.0 - std::exp(-p.nu_e_iso * dt)) : 0.0;
    const double inv_mi = 1.0 / mi;
    const double fx_esi = -1.0 * dx / dt;
    const double fy_esi = -1.0 * dy / dt;

    for (int step = 1; step <= nsteps; step++) {
        double t_cur = (step - 1) * dt;
        push_B(0.5 * dt);

        for (int th = 0; th < nthreads; th++) {
            std::fill(tJx[th].begin(), tJx[th].end(), 0.0);
            std::fill(tJy[th].begin(), tJy[th].end(), 0.0);
            std::fill(tJz[th].begin(), tJz[th].end(), 0.0);
        }
        bool apply_force = (p.shear_mode == 1) && (p.zero_force_after_t < 0.0 || t_cur < p.zero_force_after_t);

        #pragma omp parallel
        {
            int tid = omp_get_thread_num();
            double* __restrict__ jxl = tJx[tid].data();
            double* __restrict__ jyl = tJy[tid].data();
            double* __restrict__ jzl = tJz[tid].data();
            const double* __restrict__ pEx = Ex.data();
            const double* __restrict__ pEy = Ey.data();
            const double* __restrict__ pEz = Ez.data();
            const double* __restrict__ pBx = Bx.data();
            const double* __restrict__ pBy = By.data();
            const double* __restrict__ pBz = Bz.data();
            RNG& rng = trngs[tid];

            #pragma omp for schedule(static)
            for (int64_t m = 0; m < Np; m++) {
                uint8_t s = sp[m];
                if ((s == 0 && p.freeze_electrons) || (s == 1 && p.freeze_ions)) continue;
                const double q_eff = (s == 0) ? -q_mag : q_mag;
                const double qm = (s == 0) ? -1.0 : inv_mi;
                const double x0 = px[m], y0 = py[m];
                const double uxn = x0 * inv_dx;
                const double uyn = (Ny > 1) ? (y0 * inv_dy) : 0.0;

                double ex = 0, ey = 0, ez = 0, bx = 0, by = 0, bz = 0;
                int kx0, ky0;
                double sx0_3[3], sy0_3[3];

                if (p.order == 2) {
                    int kx1, ky1;
                    double wx1[3], wy1[3];
                    int ix0[3], ix1[3], iy0[3], iy1[3];
                    tsc_fast(uxn, kx0, sx0_3); idx3(kx0, Nx, ix0);
                    tsc_fast(uxn - 0.5, kx1, wx1); idx3(kx1, Nx, ix1);
                    if (Ny > 1) {
                        tsc_fast(uyn, ky0, sy0_3); idx3(ky0, Ny, iy0);
                        tsc_fast(uyn - 0.5, ky1, wy1); idx3(ky1, Ny, iy1);
                        for (int a = 0; a < 3; a++) {
                            int r0 = ix0[a] * Ny, r1 = ix1[a] * Ny;
                            double wxa = sx0_3[a], wxh = wx1[a];
                            double sey = 0, sez = 0, sbx = 0, sex = 0, sby = 0, sbz = 0;
                            for (int b = 0; b < 3; b++) {
                                int j0 = iy0[b], j1 = iy1[b];
                                double wya = sy0_3[b], wyh = wy1[b];
                                sey += wyh * pEy[r0 + j1];
                                sez += wya * pEz[r0 + j0];
                                sbx += wyh * pBx[r0 + j1];
                                sex += wya * pEx[r1 + j0];
                                sby += wya * pBy[r1 + j0];
                                sbz += wyh * pBz[r1 + j1];
                            }
                            ey += wxa * sey; ez += wxa * sez; bx += wxa * sbx;
                            ex += wxh * sex; by += wxh * sby; bz += wxh * sbz;
                        }
                    } else {
                        for (int a = 0; a < 3; a++) {
                            ey += sx0_3[a] * pEy[ix0[a]]; ez += sx0_3[a] * pEz[ix0[a]]; bx += sx0_3[a] * pBx[ix0[a]];
                            ex += wx1[a] * pEx[ix1[a]]; by += wx1[a] * pBy[ix1[a]]; bz += wx1[a] * pBz[ix1[a]];
                        }
                    }
                } else {
                    // CIC (order 1)
                    int i0 = (int)std::floor(uxn); double dx0 = uxn - i0;
                    int ih = (int)std::floor(uxn - 0.5); double dxh = (uxn - 0.5) - ih;
                    int xi0 = fast_wrap(i0, Nx), xi1 = fast_wrap(i0 + 1, Nx);
                    int xh0 = fast_wrap(ih, Nx), xh1 = fast_wrap(ih + 1, Nx);
                    if (Ny > 1) {
                        int j0 = (int)std::floor(uyn); double dy0 = uyn - j0;
                        int jh = (int)std::floor(uyn - 0.5); double dyh = (uyn - 0.5) - jh;
                        int yi0 = fast_wrap(j0, Ny), yi1 = fast_wrap(j0 + 1, Ny);
                        int yh0 = fast_wrap(jh, Ny), yh1 = fast_wrap(jh + 1, Ny);
                        double w00 = (1-dx0)*(1-dy0), w10 = dx0*(1-dy0), w01 = (1-dx0)*dy0, w11 = dx0*dy0;
                        double wh0 = (1-dx0)*(1-dyh), wh1 = dx0*(1-dyh), wh2 = (1-dx0)*dyh, wh3 = dx0*dyh;
                        double xh00 = (1-dxh)*(1-dy0), xh10 = dxh*(1-dy0), xh01 = (1-dxh)*dy0, xh11 = dxh*dy0;
                        double xhh0 = (1-dxh)*(1-dyh), xhh1 = dxh*(1-dyh), xhh2 = (1-dxh)*dyh, xhh3 = dxh*dyh;
                        int r0 = xi0*Ny, r1 = xi1*Ny, rh0 = xh0*Ny, rh1 = xh1*Ny;
                        ez = w00*pEz[r0+yi0] + w10*pEz[r1+yi0] + w01*pEz[r0+yi1] + w11*pEz[r1+yi1];
                        ey = wh0*pEy[r0+yh0] + wh1*pEy[r1+yh0] + wh2*pEy[r0+yh1] + wh3*pEy[r1+yh1];
                        bx = wh0*pBx[r0+yh0] + wh1*pBx[r1+yh0] + wh2*pBx[r0+yh1] + wh3*pBx[r1+yh1];
                        ex = xh00*pEx[rh0+yi0] + xh10*pEx[rh1+yi0] + xh01*pEx[rh0+yi1] + xh11*pEx[rh1+yi1];
                        by = xh00*pBy[rh0+yi0] + xh10*pBy[rh1+yi0] + xh01*pBy[rh0+yi1] + xh11*pBy[rh1+yi1];
                        bz = xhh0*pBz[rh0+yh0] + xhh1*pBz[rh1+yh0] + xhh2*pBz[rh0+yh1] + xhh3*pBz[rh1+yh1];
                    } else {
                        ey = (1-dx0)*pEy[xi0] + dx0*pEy[xi1];
                        ez = (1-dx0)*pEz[xi0] + dx0*pEz[xi1];
                        bx = (1-dx0)*pBx[xi0] + dx0*pBx[xi1];
                        ex = (1-dxh)*pEx[xh0] + dxh*pEx[xh1];
                        by = (1-dxh)*pBy[xh0] + dxh*pBy[xh1];
                        bz = (1-dxh)*pBz[xh0] + dxh*pBz[xh1];
                    }
                }

                double fext_y = apply_force ? (a0 * std::sin(2.0 * PI * x0 / p.Lx)) : 0.0;
                double hqm = 0.5 * dt * qm;
                double umx = ux[m] + hqm * ex;
                double umy = uy[m] + hqm * ey + 0.5 * dt * fext_y;
                double umz = uz[m] + hqm * ez;

                double gam = std::sqrt(1.0 + umx*umx + umy*umy + umz*umz);
                double cm = hqm / gam;
                double tx = cm * bx, ty = cm * by, tz = cm * bz;
                double sfac = 2.0 / (1.0 + tx*tx + ty*ty + tz*tz);
                double sx = sfac * tx, sy = sfac * ty, sz = sfac * tz;
                double upx = umx + (umy*tz - umz*ty);
                double upy = umy + (umz*tx - umx*tz);
                double upz = umz + (umx*ty - umy*tx);
                double unx = umx + (upy*sz - upz*sy) + hqm * ex;
                double uny = umy + (upz*sx - upx*sz) + hqm * ey + 0.5 * dt * fext_y;
                double unz = umz + (upx*sy - upy*sx) + hqm * ez;

                if (s == 0 && nu_prob > 0.0 && rng.uniform() < nu_prob) {
                    double umag = std::sqrt(unx*unx + uny*uny + unz*unz);
                    double mu = 2.0 * rng.uniform() - 1.0;
                    double phi = 2.0 * PI * rng.uniform();
                    double st = std::sqrt(std::max(0.0, 1.0 - mu*mu));
                    unx = umag * st * std::cos(phi);
                    uny = umag * st * std::sin(phi);
                    unz = umag * mu;
                }
                ux[m] = unx; uy[m] = uny; uz[m] = unz;

                double gn = std::sqrt(1.0 + unx*unx + uny*uny + unz*unz);
                double inv_gn = 1.0 / gn;
                double vx = unx * inv_gn, vy = uny * inv_gn, vz = unz * inv_gn;
                double x1 = x0 + vx * dt;
                double y1 = (Ny > 1) ? (y0 + vy * dt) : 0.0;

                if (p.order == 2) {
                    int kx1; double sx1_3[3];
                    tsc_fast(x1 * inv_dx, kx1, sx1_3);
                    int ix_base = std::min(kx0, kx1) - 1;
                    double Sx0[4] = {0,0,0,0}, Sx1[4] = {0,0,0,0};
                    for (int a = 0; a < 3; a++) { Sx0[(kx0 - 1 + a) - ix_base] = sx0_3[a]; Sx1[(kx1 - 1 + a) - ix_base] = sx1_3[a]; }
                    int ixw[4];
                    for (int a = 0; a < 4; a++) ixw[a] = fast_wrap(ix_base + a, Nx);

                    if (Ny > 1) {
                        int ky1; double sy1_3[3];
                        tsc_fast(y1 * inv_dy, ky1, sy1_3);
                        int iy_base = std::min(ky0, ky1) - 1;
                        double Sy0[4] = {0,0,0,0}, Sy1[4] = {0,0,0,0};
                        for (int b = 0; b < 3; b++) { Sy0[(ky0 - 1 + b) - iy_base] = sy0_3[b]; Sy1[(ky1 - 1 + b) - iy_base] = sy1_3[b]; }
                        int iyw[4];
                        for (int b = 0; b < 4; b++) iyw[b] = fast_wrap(iy_base + b, Ny);

                        double fx = q_eff * fx_esi;
                        double fy = q_eff * fy_esi;
                        for (int b = 0; b < 4; b++) {
                            double avg_y = 0.5 * (Sy0[b] + Sy1[b]);
                            if (avg_y == 0.0) continue;
                            int iy = iyw[b];
                            double pref = 0.0;
                            for (int a = 0; a < 3; a++) {
                                pref += (Sx1[a] - Sx0[a]) * avg_y;
                                jxl[ixw[a] * Ny + iy] += fx * pref;
                            }
                        }
                        for (int a = 0; a < 4; a++) {
                            double avg_x = 0.5 * (Sx0[a] + Sx1[a]);
                            if (avg_x == 0.0) continue;
                            int row = ixw[a] * Ny;
                            double pref = 0.0;
                            for (int b = 0; b < 3; b++) {
                                pref += (Sy1[b] - Sy0[b]) * avg_x;
                                jyl[row + iyw[b]] += fy * pref;
                            }
                        }
                        // Reuse avg_x * avg_y for Jz (consistent 2nd-order midpoint!)
                        double qvz = q_eff * vz;
                        for (int a = 0; a < 4; a++) {
                            double avg_x = 0.5 * (Sx0[a] + Sx1[a]);
                            if (avg_x == 0.0) continue;
                            int row = ixw[a] * Ny;
                            for (int b = 0; b < 4; b++) {
                                double avg_y = 0.5 * (Sy0[b] + Sy1[b]);
                                if (avg_y != 0.0) jzl[row + iyw[b]] += qvz * avg_x * avg_y;
                            }
                        }
                    } else {
                        double fx = q_eff * fx_esi, pref = 0.0;
                        for (int a = 0; a < 3; a++) { pref += (Sx1[a] - Sx0[a]); jxl[ixw[a]] += fx * pref; }
                        double qvy = q_eff * vy, qvz = q_eff * vz;
                        for (int a = 0; a < 4; a++) {
                            double avg_x = 0.5 * (Sx0[a] + Sx1[a]);
                            jyl[ixw[a]] += qvy * avg_x; jzl[ixw[a]] += qvz * avg_x;
                        }
                    }
                } else {
                    // Exact charge-conserving CIC Esirkepov (order 1, 3-node max)
                    double fx0 = uxn, fx1 = x1 * inv_dx;
                    int kx0c = (int)std::floor(fx0), kx1c = (int)std::floor(fx1);
                    int ixb = std::min(kx0c, kx1c);
                    double sx0c[3] = {0,0,0}, sx1c[3] = {0,0,0};
                    double dx0c = fx0 - kx0c, dx1c = fx1 - kx1c;
                    sx0c[kx0c - ixb] = 1 - dx0c; sx0c[kx0c - ixb + 1] = dx0c;
                    sx1c[kx1c - ixb] = 1 - dx1c; sx1c[kx1c - ixb + 1] = dx1c;
                    int ixw[3] = {fast_wrap(ixb, Nx), fast_wrap(ixb+1, Nx), fast_wrap(ixb+2, Nx)};
                    if (Ny > 1) {
                        double fy0 = uyn, fy1 = y1 * inv_dy;
                        int ky0c = (int)std::floor(fy0), ky1c = (int)std::floor(fy1);
                        int iyb = std::min(ky0c, ky1c);
                        double sy0c[3] = {0,0,0}, sy1c[3] = {0,0,0};
                        double dy0c = fy0 - ky0c, dy1c = fy1 - ky1c;
                        sy0c[ky0c - iyb] = 1 - dy0c; sy0c[ky0c - iyb + 1] = dy0c;
                        sy1c[ky1c - iyb] = 1 - dy1c; sy1c[ky1c - iyb + 1] = dy1c;
                        int iyw[3] = {fast_wrap(iyb, Ny), fast_wrap(iyb+1, Ny), fast_wrap(iyb+2, Ny)};
                        double fx = q_eff * fx_esi, fy = q_eff * fy_esi, qvz = q_eff * vz;
                        for (int b = 0; b < 3; b++) {
                            double avy = 0.5 * (sy0c[b] + sy1c[b]); if (avy == 0.0) continue;
                            double pref = 0.0;
                            for (int a = 0; a < 2; a++) { pref += (sx1c[a] - sx0c[a]) * avy; jxl[ixw[a]*Ny + iyw[b]] += fx * pref; }
                        }
                        for (int a = 0; a < 3; a++) {
                            double avx = 0.5 * (sx0c[a] + sx1c[a]); if (avx == 0.0) continue;
                            int row = ixw[a]*Ny; double pref = 0.0;
                            for (int b = 0; b < 2; b++) { pref += (sy1c[b] - sy0c[b]) * avx; jyl[row + iyw[b]] += fy * pref; }
                            for (int b = 0; b < 3; b++) { double avy = 0.5*(sy0c[b]+sy1c[b]); if (avy != 0.0) jzl[row + iyw[b]] += qvz * avx * avy; }
                        }
                    } else {
                        double fx = q_eff * fx_esi, pref = 0.0;
                        for (int a = 0; a < 2; a++) { pref += (sx1c[a] - sx0c[a]); jxl[ixw[a]] += fx * pref; }
                        double qvy = q_eff * vy, qvz = q_eff * vz;
                        for (int a = 0; a < 3; a++) { double avx = 0.5*(sx0c[a]+sx1c[a]); jyl[ixw[a]] += qvy*avx; jzl[ixw[a]] += qvz*avx; }
                    }
                }

                if (x1 < 0.0) x1 += p.Lx; else if (x1 >= p.Lx) x1 -= p.Lx;
                if (Ny > 1) { if (y1 < 0.0) y1 += p.Ly; else if (y1 >= p.Ly) y1 -= p.Ly; }
                px[m] = x1; py[m] = y1;
            }
        }

        #pragma omp parallel for schedule(static)
        for (int c = 0; c < Nc; c++) {
            double sx = 0, sy = 0, sz = 0;
            for (int th = 0; th < nthreads; th++) { sx += tJx[th][c]; sy += tJy[th][c]; sz += tJz[th][c]; }
            Jx[c] = sx; Jy[c] = sy; Jz[c] = sz;
        }
        if (p.smooth_passes > 0) {
            binomial_smooth(Jx, Nx, Ny, p.smooth_passes);
            binomial_smooth(Jy, Nx, Ny, p.smooth_passes);
            binomial_smooth(Jz, Nx, Ny, p.smooth_passes);
        }
        push_B(0.5 * dt);
        push_E(dt);

        // Optional ablation: suppress electromagnetic fields (keep longitudinal Ex!) before ion stage
        double t_new = step * dt;
        if (p.damp_B_until >= 0.0 && t_new < p.damp_B_until) {
            std::fill(Bx.begin(), Bx.end(), 0.0);
            std::fill(By.begin(), By.end(), 0.0);
            std::fill(Bz.begin(), Bz.end(), 0.0);
            std::fill(Ez.begin(), Ez.end(), 0.0);
            // Zero only mean-free curl-carrying part? Zeroing Ey removes inductive EM wave while preserving Ex charge separation!
            std::fill(Ey.begin(), Ey.end(), 0.0);
        }

        if (t_new + 1e-12 >= next_diag || step == nsteps) {
            bool ws = (t_new + 1e-12 >= next_spec || step == nsteps);
            compute_diagnostics(t_new, ws);
            while (next_diag <= t_new + 1e-12) next_diag += p.diag_dt;
            if (ws) while (next_spec <= t_new + 1e-12) next_spec += p.spec_dt;
        }
    }

    if (p.dump_fields) {
        std::ofstream fb(p.out_dir + "/Bz_final.csv");
        fb << std::setprecision(6);
        for (int i = 0; i < Nx; i++) {
            for (int j = 0; j < Ny; j++) { if (j > 0) fb << ","; fb << Bz[i * Ny + j]; }
            fb << "\n";
        }
    }

    double wall = omp_get_wtime() - t_wall0;
    double psteps = double(Np) * double(nsteps);
    std::cout << "# Done in " << wall << " s (" << (psteps / wall * 1e-6) << " Mpart-steps/s)" << std::endl;
    return 0;
}
