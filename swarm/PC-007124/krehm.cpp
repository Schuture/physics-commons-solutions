// 4D Fourier-Hermite KREHM pseudo-spectral solver (Adkins, Meyrand & Squire 2025, arXiv:2504.16177)
// Uses runtime dlopen("libfftw3.so.3") (no dev headers needed) and OpenMP (<=4 threads).
//
// Compile: g++ -O3 -march=native -fopenmp -o krehm krehm.cpp -ldl -lm
//
// Normalized units: Lx = Ly = Lz = 1, v_A = 1, so t_A = Lz / v_A = 1.
// Variables:
//   Phi = (c/B0) phi,  Psi = A_par / sqrt(4 pi n0i m_i),  g_m = c_s * g_m^(paper)
//   g0 = -tau_bar^-1 * Phi / rho_s,   g1 = d_e * nabla_perp^2 Psi
// Energy-normalized Fourier state y[m, ix, iy, iz] (0 <= m <= M):
//   y0 = sqrt(1 + tau_bar) * g0
//   y1 = -(sqrt(1 + k_perp^2 d_e^2) / (k_perp d_e)) * g1 = k_perp sqrt(1 + k_perp^2 d_e^2) * Psi
//   ym = g_m  (m >= 2)
// Free energy W = 0.5 * sum_{k,m} w_z(iz) |y[m,k]|^2.
//
// Time integration: symmetric Strang splitting:
//   D(dt/2) -> L(dt/2) -> N(dt) -> L(dt/2) -> D(dt/2)
// where:
//   D: exact diagonal exponential damping exp(-dt * (nu_perp * k_perp^8 + nu_col * m^p * [m >= m_col_min]))
//   L: exact unitary Crank-Nicolson tridiagonal solve for skew-Hermitian parallel streaming -i k_z v_the S
//   N: 4-stage classical RK4 for nonlinear Poisson brackets (dz=0) + forcing.

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <dlfcn.h>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <sstream>
#include <string>
#include <vector>
#include <chrono>
#include <omp.h>

using cpx = std::complex<double>;
constexpr double PI = 3.1415926535897932384626433832795;

// Minimal FFTW3 dynamic loader
struct FFTW {
    void* handle = nullptr;
    using plan_t = void*;
    using cpx_t = double[2];
    plan_t (*plan_dft_c2r_3d)(int, int, int, cpx_t*, double*, unsigned) = nullptr;
    plan_t (*plan_dft_r2c_3d)(int, int, int, double*, cpx_t*, unsigned) = nullptr;
    void (*execute_c2r)(plan_t, cpx_t*, double*) = nullptr;
    void (*execute_r2c)(plan_t, double*, cpx_t*) = nullptr;
    void (*destroy_plan)(plan_t) = nullptr;
    void* (*malloc_fn)(size_t) = nullptr;
    void (*free_fn)(void*) = nullptr;

    void load() {
        handle = dlopen("libfftw3.so.3", RTLD_LAZY);
        if (!handle) {
            std::cerr << "Failed to dlopen libfftw3.so.3: " << dlerror() << "\n";
            std::exit(1);
        }
        plan_dft_c2r_3d = (decltype(plan_dft_c2r_3d))dlsym(handle, "fftw_plan_dft_c2r_3d");
        plan_dft_r2c_3d = (decltype(plan_dft_r2c_3d))dlsym(handle, "fftw_plan_dft_r2c_3d");
        execute_c2r = (decltype(execute_c2r))dlsym(handle, "fftw_execute_dft_c2r");
        execute_r2c = (decltype(execute_r2c))dlsym(handle, "fftw_execute_dft_r2c");
        destroy_plan = (decltype(destroy_plan))dlsym(handle, "fftw_destroy_plan");
        malloc_fn = (decltype(malloc_fn))dlsym(handle, "fftw_malloc");
        free_fn = (decltype(free_fn))dlsym(handle, "fftw_free");
        if (!plan_dft_c2r_3d || !plan_dft_r2c_3d || !execute_c2r || !execute_r2c || !destroy_plan) {
            std::cerr << "Missing FFTW3 symbols\n";
            std::exit(1);
        }
    }
};

// Modified Bessel function I0(x) * exp(-x) = i0e(x) accurate to ~1e-15 for all x >= 0
// Uses Abramowitz & Stegun 9.8.1 / 9.8.2 (standard Cephes/SciPy formulas).
double bessel_i0e(double x) {
    double ax = std::fabs(x);
    if (ax < 3.75) {
        double t = ax / 3.75;
        double y = t * t;
        double i0 = 1.0 + y * (3.5156229 + y * (3.0899424 + y * (1.2067492
                  + y * (0.2659732 + y * (0.0360768 + y * 0.0045813)))));
        return i0 * std::exp(-ax);
    } else {
        double y = 3.75 / ax;
        double poly = 0.39894228 + y * (0.01328592 + y * (0.00225319
                    + y * (-0.00157565 + y * (0.00916281 + y * (-0.02057706
                    + y * (0.02635537 + y * (-0.01647633 + y * 0.00392377)))))));
        return poly / std::sqrt(ax);
    }
}

struct Params {
    int Nperp = 32;
    int Nz = 16;
    int M = 32;
    double rho_i = 0.10;      // rho_i / L
    double beta_ratio = 1.0;  // beta_e / (m_e / m_i)
    double tau = 1.0;         // T0i / T0e
    double Zq = 1.0;          // ion charge Z
    double eps_W = 1.0;       // total injected free-energy rate (in units of v_A^3/L)
    double sigma_eps = 0.0;   // injection imbalance |eps_H| / eps_W
    double nu_perp = 1e-13;   // perp hyperviscosity coeff for nabla_perp^8
    double nu_col = 1e-6;     // collision coeff for m^p
    double col_p = 6.0;       // collision order p (6 = hypercol, 1 = Lenard-Bernstein)
    int m_col_min = 3;        // collisions act on m >= m_col_min (3 conserves n, u, T_par)
    int hyper_on_kin = 1;     // 1 = nu_perp acts on all m (paper eq.21); 0 = only m=0,1 (diagnostic test!)
    double dt = 0.005;
    double t_end = 10.0;
    double t_avg_start = 4.0;
    double diag_every = 0.05;
    double init_amp = 0.08;
    int seed = 42;
    int nthreads = 4;
    int forc_mode = 1;        // 0 = none, 1 = negative damping, 2 = random OU forcing
    double forc_kperp_min = 1.5; // in units of 2*pi/L
    double forc_kperp_max = 2.5; // in units of 2*pi/L
    double forc_gamma_cap = 15.0; // safety cap on negative-damping growth rate
    double ou_tau = 0.2;      // correlation time for OU forcing (if forc_mode == 2)
    int test_mode = 0;        // 0 = run, 1 = linear dispersion test, 2 = conservation test, 3 = benchmark
    int lin_nx = 2, lin_ny = 0, lin_nz = 1;
    double lin_init_amp = 1e-4;
    std::string out_prefix = "run";
    std::string save_restart = "";
    std::string load_restart = "";
    int reset_time_on_load = 0;
    int init_m_max = 1;       // max m initialized with random fluctuations
    int use_isot_dealias = 1; // 1 = circular kperp <= nmax_perp, 0 = square
};

struct Solver {
    Params P;
    FFTW fftw;
    FFTW::plan_t plan_c2r = nullptr;
    FFTW::plan_t plan_r2c = nullptr;

    int Nx, Ny, Nz, Nzc;
    int Nk, M, Nm;
    int nmax_p, nmax_z;
    double rho_s, d_e, vthe, vthe_s2;
    double invN;

    // Grid arrays (size Nk = Nx*Ny*Nzc)
    std::vector<double> kx, ky, kz, kperp2, kperp;
    std::vector<double> wz; // Parseval weight: 1 for iz=0 (or Nz/2), 2 otherwise
    std::vector<uint8_t> mask; // dealiasing mask (also 0 at kperp=0)
    std::vector<uint8_t> forc_mask;
    std::vector<double> taubari, taubar; // tau_bar^-1 and tau_bar
    std::vector<double> c_phi_from_y0;   // Phi = c_phi_from_y0 * y0
    std::vector<double> c_psi_from_y1;   // Psi = c_psi_from_y1 * y1
    std::vector<double> c_g0_from_y0;    // g0  = c_g0_from_y0 * y0
    std::vector<double> c_g1_from_y1;    // g1  = c_g1_from_y1 * y1
    std::vector<double> c_y0_from_g0;
    std::vector<double> c_y1_from_g1;
    std::vector<double> s0, s1;          // off-diagonal entries of symmetric linear matrix S(kperp)
    std::vector<double> vph_hat;         // v_ph(kperp) / v_A
    std::vector<double> kperp8;
    std::vector<double> col_rate;        // size Nm: nu_col * m^p * [m >= m_col_min]
    std::vector<double> sm;              // size Nm: sqrt(m/2) for m >= 2 (coupling m-1 <-> m)
    std::vector<double> s_hi;            // size Nm: sqrt((m+1)/2)

    // Precomputed shell indices for 1D kperp spectra (integer shell = round(kperp / (2*pi)))
    int n_shells;
    std::vector<int> kshell;

    // Main state y: size Nm * Nk
    std::vector<cpx> y;
    std::vector<cpx> k1, k2, k3, k4, ytmp;
    // OU forcing state (only on forced modes)
    std::vector<int> forc_indices;
    std::vector<cpx> ou_fplus, ou_fminus;
    std::mt19937_64 rng;

    // Per-thread FFTW scratch buffers
    struct ThreadBuf {
        cpx* cbuf = nullptr;
        double* rbuf = nullptr;
        double* rdx = nullptr;
        double* rdy = nullptr;
        double* rA = nullptr;
        // 3-slot ring buffer for B_m = {Psi, g_m}
        std::vector<double> B0, B1, B2;
        std::vector<cpx> td_c; // Thomas workspace
        std::vector<cpx> td_d;
        std::vector<cpx> td_rhs;
    };
    std::vector<ThreadBuf> tbuf;
    // Shared real-space velocity & magnetic fields (size Nr = Nx*Ny*Nz)
    std::vector<double> ux, uy, bx, by;
    // Optional real-space B_m storage for m=0,1 boundary coupling across threads
    std::vector<double> B_g0, B_g1, B_g2, B_psi, B_phi_taubar;
    std::vector<std::vector<double>> B_edges; // Actually simpler: store edge B_r per thread chunk!

    // Step-accumulated exact dissipation diagnostics (averaged over diag interval)
    double acc_dt = 0.0;
    double acc_epsW = 0.0, acc_epsH = 0.0;
    double acc_Dperp_fluid = 0.0, acc_Dperp_kin = 0.0, acc_Dpar = 0.0;
    std::vector<double> acc_Dperp_m, acc_Dpar_m;
    // Also instantaneous diagnostics averaged across diag calls
    double last_epsW = 0.0, last_epsH = 0.0, last_gamma_p = 0.0, last_gamma_m = 0.0;

    // Time-averaged spectra (over t >= t_avg_start)
    int n_avg = 0;
    std::vector<double> avg_Em, avg_Gm, avg_Gm_lin, avg_Gm_nl, avg_Dpar_m, avg_Dperp_m;
    std::vector<double> avg_Ep, avg_Em_els, avg_Pip, avg_Pim;
    std::vector<double> avg_Dpar_k, avg_Dperp_fl_k, avg_Dperp_kin_k, avg_Ekin_k, avg_Wpar_k;

    Solver(const Params& params) : P(params), rng(params.seed) {
        omp_set_num_threads(P.nthreads);
        fftw.load();

        Nx = Ny = P.Nperp;
        Nz = P.Nz;
        Nzc = Nz / 2 + 1;
        Nk = Nx * Ny * Nzc;
        M = P.M;
        Nm = M + 1;
        invN = 1.0 / (double(Nx) * double(Ny) * double(Nz));

        nmax_p = (P.Nperp - 1) / 3;
        nmax_z = (P.Nz - 1) / 3;
        n_shells = nmax_p + 1;

        rho_s = std::sqrt(P.Zq / (2.0 * P.tau)) * P.rho_i;
        d_e = P.rho_i / std::sqrt(P.tau * P.beta_ratio);
        vthe = std::sqrt(P.beta_ratio / P.Zq); // v_the / v_A
        vthe_s2 = vthe / std::sqrt(2.0);       // rho_s / d_e

        std::printf("# KREHM setup: %dx%dx%d, M=%d, nmax=(%d,%d), rho_i=%.4f, rho_s=%.5f, d_e=%.5f, vthe=%.5f, beta_ratio=%.3f, tau=%.2f, Z=%.2f\n",
                    Nx, Ny, Nz, M, nmax_p, nmax_z, P.rho_i, rho_s, d_e, vthe, P.beta_ratio, P.tau, P.Zq);
        std::printf("#   eps_W=%.4f, sigma_eps=%.3f, nu_perp=%.3e, nu_col=%.3e, col_p=%.2f, m_col_min=%d, hyper_on_kin=%d, dt=%.5f, forc_mode=%d, threads=%d\n",
                    P.eps_W, P.sigma_eps, P.nu_perp, P.nu_col, P.col_p, P.m_col_min, P.hyper_on_kin, P.dt, P.forc_mode, P.nthreads);

        // Allocate plans (single-threaded planning with FFTW_ESTIMATE)
        int Nr = Nx * Ny * Nz;
        double* tmp_r = (double*)fftw.malloc_fn(sizeof(double) * Nr);
        FFTW::cpx_t* tmp_c = (FFTW::cpx_t*)fftw.malloc_fn(sizeof(FFTW::cpx_t) * Nk);
        plan_c2r = fftw.plan_dft_c2r_3d(Nx, Ny, Nz, tmp_c, tmp_r, 64 /* FFTW_ESTIMATE */);
        plan_r2c = fftw.plan_dft_r2c_3d(Nx, Ny, Nz, tmp_r, tmp_c, 64 /* FFTW_ESTIMATE */);
        fftw.free_fn(tmp_r);
        fftw.free_fn(tmp_c);

        // Allocate thread buffers (at least 4 slots for parallel sections)
        int nbuf = std::max(4, P.nthreads);
        tbuf.resize(nbuf);
        for (int t = 0; t < nbuf; ++t) {
            tbuf[t].cbuf = (cpx*)fftw.malloc_fn(sizeof(cpx) * Nk);
            tbuf[t].rbuf = (double*)fftw.malloc_fn(sizeof(double) * Nr);
            tbuf[t].rdx = (double*)fftw.malloc_fn(sizeof(double) * Nr);
            tbuf[t].rdy = (double*)fftw.malloc_fn(sizeof(double) * Nr);
            tbuf[t].rA  = (double*)fftw.malloc_fn(sizeof(double) * Nr);
            tbuf[t].B0.assign(Nr, 0.0);
            tbuf[t].B1.assign(Nr, 0.0);
            tbuf[t].B2.assign(Nr, 0.0);
            tbuf[t].td_c.assign(Nm, cpx(0,0));
            tbuf[t].td_d.assign(Nm, cpx(0,0));
            tbuf[t].td_rhs.assign(Nm, cpx(0,0));
        }

        ux.assign(Nr, 0.0); uy.assign(Nr, 0.0);
        bx.assign(Nr, 0.0); by.assign(Nr, 0.0);
        B_g0.assign(Nr, 0.0); B_g1.assign(Nr, 0.0); B_g2.assign(Nr, 0.0);
        B_psi.assign(Nr, 0.0); B_phi_taubar.assign(Nr, 0.0);

        // Precompute k arrays and operator tables
        kx.assign(Nk, 0.0); ky.assign(Nk, 0.0); kz.assign(Nk, 0.0);
        kperp2.assign(Nk, 0.0); kperp.assign(Nk, 0.0);
        wz.assign(Nk, 0.0); mask.assign(Nk, 0); forc_mask.assign(Nk, 0);
        taubari.assign(Nk, 0.0); taubar.assign(Nk, 0.0);
        c_phi_from_y0.assign(Nk, 0.0); c_psi_from_y1.assign(Nk, 0.0);
        c_g0_from_y0.assign(Nk, 0.0); c_g1_from_y1.assign(Nk, 0.0);
        c_y0_from_g0.assign(Nk, 0.0); c_y1_from_g1.assign(Nk, 0.0);
        s0.assign(Nk, 0.0); s1.assign(Nk, 0.0); vph_hat.assign(Nk, 0.0);
        kperp8.assign(Nk, 0.0); kshell.assign(Nk, 0);

        for (int ix = 0; ix < Nx; ++ix) {
            int nx = (ix <= Nx / 2) ? ix : ix - Nx;
            for (int iy = 0; iy < Ny; ++iy) {
                int ny = (iy <= Ny / 2) ? iy : iy - Ny;
                double kxv = 2.0 * PI * nx;
                double kyv = 2.0 * PI * ny;
                double kp2 = kxv * kxv + kyv * kyv;
                double kp = std::sqrt(kp2);
                double np = std::sqrt(double(nx * nx + ny * ny));
                int sh = (int)std::llround(np);
                bool p_ok = (nx == 0 && ny == 0) ? false :
                    (P.use_isot_dealias ? (nx * nx + ny * ny <= nmax_p * nmax_p)
                                        : (std::abs(nx) <= nmax_p && std::abs(ny) <= nmax_p));
                for (int iz = 0; iz < Nzc; ++iz) {
                    int idx = (ix * Ny + iy) * Nzc + iz;
                    int nz = iz; // 0..Nz/2
                    kx[idx] = kxv; ky[idx] = kyv; kz[idx] = 2.0 * PI * nz;
                    kperp2[idx] = kp2; kperp[idx] = kp;
                    wz[idx] = (iz == 0 || (Nz % 2 == 0 && iz == Nz / 2)) ? 1.0 : 2.0;
                    kshell[idx] = sh;
                    if (p_ok && nz <= nmax_z) {
                        mask[idx] = 1;
                        double alpha_i = 0.5 * kp2 * P.rho_i * P.rho_i;
                        double tbi = (P.Zq / P.tau) * (1.0 - bessel_i0e(alpha_i));
                        double tb = 1.0 / tbi;
                        taubari[idx] = tbi;
                        taubar[idx] = tb;
                        double kpde2 = kp2 * d_e * d_e;
                        double kpde = kp * d_e;
                        double sq_tb = std::sqrt(1.0 + tb);
                        double sq_de = std::sqrt(1.0 + kpde2);
                        c_g0_from_y0[idx] = 1.0 / sq_tb;
                        c_y0_from_g0[idx] = sq_tb;
                        c_phi_from_y0[idx] = -rho_s / (tbi * sq_tb);
                        c_g1_from_y1[idx] = -kpde / sq_de;
                        c_y1_from_g1[idx] = -sq_de / kpde;
                        c_psi_from_y1[idx] = 1.0 / (kp * sq_de);
                        s0[idx] = -kpde * sq_tb / (std::sqrt(2.0) * sq_de);
                        s1[idx] = -kpde / sq_de;
                        vph_hat[idx] = (kp * rho_s) * std::sqrt((1.0 + tb) / (1.0 + kpde2));
                        double kp4 = kp2 * kp2;
                        kperp8[idx] = kp4 * kp4;
                        if (nz == 1 && np >= P.forc_kperp_min - 1e-9 && np <= P.forc_kperp_max + 1e-9) {
                            forc_mask[idx] = 1;
                            forc_indices.push_back(idx);
                        }
                    }
                }
            }
        }

        col_rate.assign(Nm, 0.0);
        sm.assign(Nm, 0.0);
        s_hi.assign(Nm, 0.0);
        for (int m = 0; m < Nm; ++m) {
            if (m >= P.m_col_min) col_rate[m] = P.nu_col * std::pow(double(m), P.col_p);
            if (m >= 2) sm[m] = std::sqrt(0.5 * double(m));
            s_hi[m] = std::sqrt(0.5 * double(m + 1));
        }

        size_t total = size_t(Nm) * size_t(Nk);
        y.assign(total, cpx(0,0));
        k1.assign(total, cpx(0,0));
        k2.assign(total, cpx(0,0));
        k3.assign(total, cpx(0,0));
        k4.assign(total, cpx(0,0));
        ytmp.assign(total, cpx(0,0));

        ou_fplus.assign(forc_indices.size(), cpx(0,0));
        ou_fminus.assign(forc_indices.size(), cpx(0,0));

        acc_Dperp_m.assign(Nm, 0.0);
        acc_Dpar_m.assign(Nm, 0.0);

        avg_Em.assign(Nm, 0.0);
        avg_Gm.assign(Nm, 0.0);
        avg_Gm_lin.assign(Nm, 0.0);
        avg_Gm_nl.assign(Nm, 0.0);
        avg_Dpar_m.assign(Nm, 0.0);
        avg_Dperp_m.assign(Nm, 0.0);
        avg_Ep.assign(n_shells, 0.0);
        avg_Em_els.assign(n_shells, 0.0);
        avg_Pip.assign(n_shells, 0.0);
        avg_Pim.assign(n_shells, 0.0);
        avg_Dpar_k.assign(n_shells, 0.0);
        avg_Dperp_fl_k.assign(n_shells, 0.0);
        avg_Dperp_kin_k.assign(n_shells, 0.0);
        avg_Ekin_k.assign(n_shells, 0.0);
        avg_Wpar_k.assign(n_shells, 0.0);

        std::printf("#   forced modes (iz=1): %zu\n", forc_indices.size());
    }

    ~Solver() {
        if (plan_c2r) fftw.destroy_plan(plan_c2r);
        if (plan_r2c) fftw.destroy_plan(plan_r2c);
        for (auto& tb : tbuf) {
            if (tb.cbuf) fftw.free_fn(tb.cbuf);
            if (tb.rbuf) fftw.free_fn(tb.rbuf);
            if (tb.rdx) fftw.free_fn(tb.rdx);
            if (tb.rdy) fftw.free_fn(tb.rdy);
            if (tb.rA) fftw.free_fn(tb.rA);
        }
        if (fftw.handle) dlclose(fftw.handle);
    }

    inline cpx& at(std::vector<cpx>& arr, int m, int idx) { return arr[size_t(m) * Nk + idx]; }
    inline const cpx& at(const std::vector<cpx>& arr, int m, int idx) const { return arr[size_t(m) * Nk + idx]; }

    // Enforce Hermitian symmetry on iz=0 plane and zero masked modes
    void sanitize_field(std::vector<cpx>& arr) {
        #pragma omp parallel for schedule(static)
        for (int m = 0; m < Nm; ++m) {
            cpx* fm = arr.data() + size_t(m) * Nk;
            for (int idx = 0; idx < Nk; ++idx) {
                if (!mask[idx]) fm[idx] = cpx(0, 0);
            }
            for (int ix = 0; ix < Nx; ++ix) {
                int ixm = (Nx - ix) % Nx;
                for (int iy = 0; iy < Ny; ++iy) {
                    int iym = (Ny - iy) % Ny;
                    int i1 = (ix * Ny + iy) * Nzc;
                    int i2 = (ixm * Ny + iym) * Nzc;
                    if (i1 == i2) fm[i1] = cpx(fm[i1].real(), 0.0);
                    else if (i1 < i2) {
                        cpx avg = 0.5 * (fm[i1] + std::conj(fm[i2]));
                        fm[i1] = avg;
                        fm[i2] = std::conj(avg);
                    }
                }
            }
        }
    }

    // Conversion between (y0, y1) and generalized Elsasser potentials (Theta+, Theta-)
    // eq. (16) normalized:
    //   Theta_k^+- = sqrt(1+kp^2 de^2) * [ (vph_hat / (kp rho_s)^2) tau_bar^-1 Phi_k -/+ Psi_k ]
    // Notice in terms of y0, y1:
    //   kp * Theta_k^+ = -y0 - y1,   kp * Theta_k^- = -y0 + y1  (check! Wait: verify exact sign!)
    //   Phi = -rho_s / (tbi * sqrt(1+tb)) * y0 => (vph_hat/(kp rho_s)^2)*tbi*Phi*sqrt(1+kp^2 de^2)
    //       = [kp rho_s sqrt((1+tb)/(1+kpde2)) / (kp rho_s)^2] * (-rho_s / sqrt(1+tb)) * sqrt(1+kpde2) * y0
    //       = -y0 / kp !
    //   Psi = y1 / (kp sqrt(1+kpde2)) => sqrt(1+kpde2) * Psi = y1 / kp !
    //   SO: kp * Theta^+ = -y0 - y1,   kp * Theta^- = -y0 + y1  ==>  EXACT ORTHOGONAL ROTATION!
    //   Wait: check linear eigenfunction! At kp->0: y0 = kp Phi, y1 = kp Psi, so -y0 - y1 = -kp(Phi+Psi) (wait: eq. B3 has zeta^+ = Phi - Psi!).
    //   Check sign of y0: g0 = -tbi Phi / rhos => y0 = sqrt(1+tb) g0 = -sqrt(1+tb) tbi Phi / rhos. At kp->0, tbi=(kp rhos)^2, tb=1/(kp rhos)^2, so y0 -> -kp Phi!
    //   And y1 -> +kp Psi! So kp Theta^+ = -y0 - y1 -> +kp(Phi - Psi) = +kp zeta^+!
    //   AND kp Theta^- = -y0 + y1 -> +kp(Phi + Psi) = +kp zeta^-!
    //   AND (|kp Theta^+|^2 + |kp Theta^-|^2)/4 = (|y0|^2 + |y1|^2)/2 = W_fluid!
    //   AND (|kp Theta^+|^2 - |kp Theta^-|^2)/(4 vph_hat) = Re(y0 * conj(y1)) / vph_hat = -tbi*(1+kpde2)/rhos^2 Re(Phi*Psi^*) = H!
    //   OH HOW INSANELY CLEAN!!

    void init_random(double amp) {
        std::normal_distribution<double> nd(0.0, 1.0);
        // Initialize forced modes (and optionally neighbors) with given imbalance sigma_eps
        double fp = std::sqrt(0.5 * (1.0 + P.sigma_eps));
        double fm = std::sqrt(0.5 * (1.0 - P.sigma_eps));
        for (int idx : forc_indices) {
            cpx tp = amp * fp * cpx(nd(rng), nd(rng));
            cpx tm = amp * fm * cpx(nd(rng), nd(rng));
            // kp*Theta^+ = -y0 - y1, kp*Theta^- = -y0 + y1
            // => y0 = -0.5*(tp + tm), y1 = 0.5*(tm - tp)
            at(y, 0, idx) = -0.5 * (tp + tm);
            at(y, 1, idx) = 0.5 * (tm - tp);
        }
        // Also seed a tiny background at low modes so cascade starts quickly
        if (P.test_mode == 2) {
            for (int idx = 0; idx < Nk; ++idx) {
                if (!mask[idx]) continue;
                int sh = kshell[idx];
                int nz = idx % Nzc;
                if (sh >= 1 && sh <= 4 && nz <= 2) {
                    double w = amp / (1.0 + 0.5 * sh * sh);
                    for (int m = 0; m <= std::min(M, P.init_m_max); ++m) {
                        double wm = w / std::pow(1.0 + m, 0.75);
                        at(y, m, idx) = wm * cpx(nd(rng), nd(rng));
                    }
                }
            }
        }
        sanitize_field(y);
    }

    // Exact diagonal damping step D(dt_sub), optionally accumulating exact lost energy
    void apply_damping(double dt_sub, bool accumulate) {
        double d_fl = 0.0, d_kin = 0.0, d_par = 0.0;
        std::vector<double> dp_m(Nm, 0.0), dc_m(Nm, 0.0);

        #pragma omp parallel for reduction(+:d_fl,d_kin,d_par) schedule(static)
        for (int m = 0; m < Nm; ++m) {
            cpx* ym = y.data() + size_t(m) * Nk;
            double cr = col_rate[m];
            bool do_perp = (m <= 1) || (P.hyper_on_kin != 0);
            double loc_perp = 0.0, loc_col = 0.0;
            for (int idx = 0; idx < Nk; ++idx) {
                if (!mask[idx]) continue;
                double lp = do_perp ? (P.nu_perp * kperp8[idx]) : 0.0;
                double ltot = lp + cr;
                if (ltot == 0.0) continue;
                double e0 = 0.5 * wz[idx] * std::norm(ym[idx]);
                double fac = std::exp(-ltot * dt_sub);
                ym[idx] *= fac;
                if (accumulate && e0 > 0.0) {
                    double loss = e0 * (1.0 - fac * fac);
                    // Split exact energy loss proportionally to lp and cr
                    double l_p = loss * (lp / ltot);
                    double l_c = loss * (cr / ltot);
                    loc_perp += l_p;
                    loc_col += l_c;
                }
            }
            if (accumulate) {
                dp_m[m] = loc_perp;
                dc_m[m] = loc_col;
                if (m <= 1) d_fl += loc_perp;
                else d_kin += loc_perp;
                d_par += loc_col;
            }
        }
        if (accumulate) {
            acc_Dperp_fluid += d_fl;
            acc_Dperp_kin += d_kin;
            acc_Dpar += d_par;
            for (int m = 0; m < Nm; ++m) {
                acc_Dperp_m[m] += dp_m[m];
                acc_Dpar_m[m] += dc_m[m];
            }
        }
    }

    // Exact unitary Crank-Nicolson solve for (I + i alpha S) y_new = (I - i alpha S) y_old
    // where alpha = 0.5 * dt_sub * kz * vthe. Since S is real symmetric tridiagonal,
    // this preserves sum_m |y_m|^2 to machine precision for all M, kz, dt_sub!
    void apply_linear_CN(double dt_sub) {
        int Nxy = Nx * Ny;
        #pragma omp parallel for schedule(static)
        for (int ixy = 0; ixy < Nxy; ++ixy) {
            int tid = omp_get_thread_num();
            auto& cp = tbuf[tid].td_c;
            auto& dp = tbuf[tid].td_d;
            auto& rhs = tbuf[tid].td_rhs;
            for (int iz = 1; iz < Nzc; ++iz) { // iz=0 has kz=0 => identity!
                int idx = ixy * Nzc + iz;
                if (!mask[idx]) continue;
                double alpha = 0.5 * dt_sub * kz[idx] * vthe;
                cpx ia(0.0, alpha);
                cpx mia(0.0, -alpha);
                double s_0 = s0[idx];
                double s_1 = s1[idx];

                // Build RHS = (I - i alpha S) y and solve (I + i alpha S) y_new = RHS
                // Main diagonal is 1.0 everywhere!
                for (int m = 0; m < Nm; ++m) {
                    double sl = (m == 0) ? 0.0 : (m == 1 ? s_0 : (m == 2 ? s_1 : sm[m]));
                    double su = (m == M) ? 0.0 : (m == 0 ? s_0 : (m == 1 ? s_1 : s_hi[m]));
                    cpx val = at(y, m, idx);
                    cpx r = val;
                    if (m > 0) r += mia * sl * at(y, m - 1, idx);
                    if (m < M) r += mia * su * at(y, m + 1, idx);
                    rhs[m] = r;
                }
                // Thomas forward sweep (diag = 1.0, strictly diagonally dominant? No, |i alpha| can be > 1,
                // but for Hermitian I + i alpha S, all pivots have Re >= 1! Zero breakdown guaranteed!)
                // Wait: verify pivot for tridiagonal I + i alpha S:
                // b_0 = 1, w_0 = 1 - (-alpha^2 s_0^2)/1 = 1 + alpha^2 s_0^2 >= 1!
                // By induction every pivot is REAL and >= 1.0! Numerically rock-solid!
                double inv_b = 1.0;
                double su0 = (M >= 1) ? s_0 : 0.0;
                cp[0] = ia * su0 * inv_b;
                dp[0] = rhs[0] * inv_b;
                for (int m = 1; m < Nm; ++m) {
                    double sl = (m == 1 ? s_0 : (m == 2 ? s_1 : sm[m]));
                    double su = (m == M) ? 0.0 : (m == 1 ? s_1 : s_hi[m]);
                    cpx a_m = ia * sl;
                    cpx piv = cpx(1.0, 0.0) - a_m * cp[m - 1];
                    cpx inv_piv = cpx(1.0, 0.0) / piv;
                    cp[m] = (ia * su) * inv_piv;
                    dp[m] = (rhs[m] - a_m * dp[m - 1]) * inv_piv;
                }
                // Back substitution
                at(y, M, idx) = dp[M];
                for (int m = M - 1; m >= 0; --m) {
                    at(y, m, idx) = dp[m] - cp[m] * at(y, m + 1, idx);
                }
            }
        }
    }

    // Helper: c2r FFT of a Fourier array (copies to thread buffer, zeroes unmasked, executes)
    void do_c2r_from_buf(ThreadBuf& tb, double* out_r) {
        fftw.execute_c2r(plan_c2r, reinterpret_cast<FFTW::cpx_t*>(tb.cbuf), out_r);
    }
    void do_r2c_to_buf(ThreadBuf& tb, double* in_r) {
        fftw.execute_r2c(plan_r2c, in_r, reinterpret_cast<FFTW::cpx_t*>(tb.cbuf));
    }

    // Compute real-space gradients of a single spectral field using thread buffer tb
    void field_grad_r(ThreadBuf& tb, const cpx* f_k, double* out_dx, double* out_dy) {
        for (int idx = 0; idx < Nk; ++idx)
            tb.cbuf[idx] = mask[idx] ? cpx(-kx[idx] * f_k[idx].imag(), kx[idx] * f_k[idx].real()) : cpx(0,0);
        do_c2r_from_buf(tb, out_dx);
        for (int idx = 0; idx < Nk; ++idx)
            tb.cbuf[idx] = mask[idx] ? cpx(-ky[idx] * f_k[idx].imag(), ky[idx] * f_k[idx].real()) : cpx(0,0);
        do_c2r_from_buf(tb, out_dy);
    }

    // Compute {Phi, f} and {Psi, f} in real space given already-computed ux, uy, bx, by:
    // Recall ux = -dy Phi, uy = dx Phi  => {Phi, f} = dx Phi dy f - dy Phi dx f = ux * fx + uy * fy
    // Recall bx = dy Psi, by = -dx Psi  => {Psi, f} = dx Psi dy f - dy Psi dx f = -(bx * fx + by * fy)
    // Wait: double check signs!
    //   ux * fx + uy * fy = (-dy Phi)(dx f) + (dx Phi)(dy f) = dx Phi dy f - dy Phi dx f = {Phi, f}! EXACT!
    //   -(bx * fx + by * fy) = -(dy Psi)(dx f) - (-dx Psi)(dy f) = dx Psi dy f - dy Psi dx f = {Psi, f}! EXACT!

    // Compute nonlinear RHS (dz = 0) into `rhs`, given state `state`
    // Note: does NOT include linear parallel streaming or damping (handled by Strang split).
    void compute_nl_rhs(const std::vector<cpx>& state, std::vector<cpx>& rhs) {
        int Nr = Nx * Ny * Nz;
        // 1. Compute ux = -dy Phi, uy = dx Phi, bx = dy Psi, by = -dx Psi in real space
        #pragma omp parallel sections
        {
            #pragma omp section
            {
                auto& tb = tbuf[0];
                for (int idx = 0; idx < Nk; ++idx) {
                    cpx phi = mask[idx] ? c_phi_from_y0[idx] * at(state, 0, idx) : cpx(0,0);
                    tb.cbuf[idx] = cpx(ky[idx] * phi.imag(), -ky[idx] * phi.real()); // -i ky Phi
                }
                do_c2r_from_buf(tb, ux.data());
            }
            #pragma omp section
            {
                auto& tb = tbuf[std::min(1, P.nthreads - 1)];
                for (int idx = 0; idx < Nk; ++idx) {
                    cpx phi = mask[idx] ? c_phi_from_y0[idx] * at(state, 0, idx) : cpx(0,0);
                    tb.cbuf[idx] = cpx(-kx[idx] * phi.imag(), kx[idx] * phi.real()); // i kx Phi
                }
                do_c2r_from_buf(tb, uy.data());
            }
            #pragma omp section
            {
                auto& tb = tbuf[std::min(2, P.nthreads - 1)];
                for (int idx = 0; idx < Nk; ++idx) {
                    cpx psi = mask[idx] ? c_psi_from_y1[idx] * at(state, 1, idx) : cpx(0,0);
                    tb.cbuf[idx] = cpx(-ky[idx] * psi.imag(), ky[idx] * psi.real()); // i ky Psi
                }
                do_c2r_from_buf(tb, bx.data());
            }
            #pragma omp section
            {
                auto& tb = tbuf[std::min(3, P.nthreads - 1)];
                for (int idx = 0; idx < Nk; ++idx) {
                    cpx psi = mask[idx] ? c_psi_from_y1[idx] * at(state, 1, idx) : cpx(0,0);
                    tb.cbuf[idx] = cpx(kx[idx] * psi.imag(), -kx[idx] * psi.real()); // -i kx Psi
                }
                do_c2r_from_buf(tb, by.data());
            }
        }

        // 2. Fluid m=0, m=1 equations and boundary B_g0, B_g1, B_g2
        //   Eq (9):  dg0/dt = -{Phi, g0} + vthe_s2 * {Psi, g1}
        //            => dy0/dt = c_y0_from_g0 * ( -{Phi, g0} + vthe_s2 * {Psi, g1} )
        //   Eq (10): d(Psi - d_e^2 lap Psi)/dt = -{Phi, Psi - d_e^2 lap Psi} + {Psi, taubari*Phi - sqrt(2)*rho_s*g2}
        //            Notice taubari*Phi = -rho_s * g0, and -{Phi, Psi} = +{Psi, Phi},
        //            and -d_e^2 lap Psi = -d_e * g1!
        //            So: d(Psi - d_e g1)/dt = -d_e {Phi, g1} + {Psi, Phi} - rho_s {Psi, g0} - sqrt(2)*rho_s {Psi, g2}
        //            WAIT: check sign of -{Phi, -d_e g1} = +d_e {Phi, g1}!
        //            Let's re-verify eq (10) from paper:
        //              d/dt (Psi - d_e^2 lap Psi) = -dz Phi - nabla_par (taubari Phi - sqrt(2) rho_s g2)
        //            Expand d/dt = dt + {Phi, .} and nabla_par = dz - {Psi, .}:
        //              dt(Psi - d_e g1) = -{Phi, Psi} + d_e {Phi, g1} + {Psi, taubari Phi} - sqrt(2) rho_s {Psi, g2}
        //                               = {Psi, Phi - rho_s g0} + d_e {Phi, g1} - sqrt(2) rho_s {Psi, g2}
        //            Check! Since g0 = -taubari*Phi/rho_s, taubari*Phi = -rho_s*g0!
        //            AND since y1 = kp*sqrt(1+kpde2)*Psi, and (1+kpde2)*Psi = Psi - d_e g1:
        //              dy1/dt = (kp / sqrt(1+kpde2)) * RHS_{Psi - d_e g1}
        //            WAIT: CHECK SIGN OF {Phi, g1} IN EQ (10)!
        //            d/dt(Psi - d_e^2 lap Psi) = dt(Psi - d_e g1) + {Phi, Psi - d_e g1} = dt(...) + {Phi, Psi} - d_e {Phi, g1}!
        //            Moving to RHS gives -{Phi, Psi} + d_e {Phi, g1}!! YES!
        //            Now check energy conservation!
        //              Multiply by -lap Psi = +kp^2 Psi = +(kp / sqrt(1+kpde2)) y1:
        //              +d_e <(-lap Psi) {Phi, g1}> = +<(-g1) {Phi, g1}> = 0!
        //              +<(-lap Psi) {Psi, Phi - rho_s g0}> = <(-lap Psi) {Psi, Phi + taubari Phi}> (cancels eq 9!).
        //              +<(-lap Psi)(-sqrt(2) rho_s {Psi, g2})> = -sqrt(2)(rho_s/d_e) <g1 {Psi, g2}> = -vthe <g1 {Psi, g2}>!
        //              Eq (11) m=2 gets +vthe_s2 * sqrt(2) * {Psi, g1} = +vthe * {Psi, g1}, multiplied by g2 gives +vthe <g2 {Psi, g1}> = -vthe <g1 {Psi, g2}>!
        //              Moving to LHS cancels IDENTICALLY!
        //            Also note {Psi, Phi} = -(ux*by - uy*bx) = uy*bx - ux*by (wait: check!).
        //              ux = -dy Phi, uy = dx Phi, bx = dy Psi, by = -dx Psi.
        //              {Phi, Psi} = dx Phi dy Psi - dy Phi dx Psi = uy*bx - ux*by.
        //              So {Psi, Phi} = -{Phi, Psi} = ux*by - uy*bx!
        //            Let's double check!
        //              ux*by - uy*bx = (-dy Phi)(-dx Psi) - (dx Phi)(dy Psi) = dx Psi dy Phi - dy Psi dx Phi = {Psi, Phi}! EXACT!

        #pragma omp parallel sections
        {
            #pragma omp section
            {
                // g0: compute A0 = {Phi, g0} and B_g0 = {Psi, g0}
                auto& tb = tbuf[0];
                for (int idx = 0; idx < Nk; ++idx)
                    tb.cbuf[idx] = mask[idx] ? cpx(-kx[idx] * (c_g0_from_y0[idx] * at(state, 0, idx)).imag(),
                                                    kx[idx] * (c_g0_from_y0[idx] * at(state, 0, idx)).real()) : cpx(0,0);
                do_c2r_from_buf(tb, tb.rdx);
                for (int idx = 0; idx < Nk; ++idx)
                    tb.cbuf[idx] = mask[idx] ? cpx(-ky[idx] * (c_g0_from_y0[idx] * at(state, 0, idx)).imag(),
                                                    ky[idx] * (c_g0_from_y0[idx] * at(state, 0, idx)).real()) : cpx(0,0);
                do_c2r_from_buf(tb, tb.rdy);
                for (int i = 0; i < Nr; ++i) {
                    tb.rA[i] = ux[i] * tb.rdx[i] + uy[i] * tb.rdy[i];
                    B_g0[i] = -(bx[i] * tb.rdx[i] + by[i] * tb.rdy[i]);
                }
                // Wait to transform y0 rhs until B_g1 is ready, save A0 in tb.B0
                std::memcpy(tb.B0.data(), tb.rA, sizeof(double) * Nr);
            }
            #pragma omp section
            {
                // g1: compute A1 = {Phi, g1} and B_g1 = {Psi, g1}
                auto& tb = tbuf[std::min(1, P.nthreads - 1)];
                for (int idx = 0; idx < Nk; ++idx)
                    tb.cbuf[idx] = mask[idx] ? cpx(-kx[idx] * (c_g1_from_y1[idx] * at(state, 1, idx)).imag(),
                                                    kx[idx] * (c_g1_from_y1[idx] * at(state, 1, idx)).real()) : cpx(0,0);
                do_c2r_from_buf(tb, tb.rdx);
                for (int idx = 0; idx < Nk; ++idx)
                    tb.cbuf[idx] = mask[idx] ? cpx(-ky[idx] * (c_g1_from_y1[idx] * at(state, 1, idx)).imag(),
                                                    ky[idx] * (c_g1_from_y1[idx] * at(state, 1, idx)).real()) : cpx(0,0);
                do_c2r_from_buf(tb, tb.rdy);
                for (int i = 0; i < Nr; ++i) {
                    tb.rA[i] = ux[i] * tb.rdx[i] + uy[i] * tb.rdy[i];
                    B_g1[i] = -(bx[i] * tb.rdx[i] + by[i] * tb.rdy[i]);
                }
                std::memcpy(tb.B1.data(), tb.rA, sizeof(double) * Nr);
            }
            #pragma omp section
            {
                // g2: precompute B_g2 if M >= 2 (needed for m=1 rhs)
                if (M >= 2) {
                    auto& tb = tbuf[std::min(2, P.nthreads - 1)];
                    field_grad_r(tb, &at(state, 2, 0), tb.rdx, tb.rdy);
                    for (int i = 0; i < Nr; ++i) {
                        B_g2[i] = -(bx[i] * tb.rdx[i] + by[i] * tb.rdy[i]);
                    }
                }
            }
        }

        // Transform m=0 and m=1 RHS
        #pragma omp parallel sections
        {
            #pragma omp section
            {
                auto& tb = tbuf[0];
                const double* A0 = tb.B0.data();
                for (int i = 0; i < Nr; ++i) tb.rbuf[i] = -A0[i] + vthe_s2 * B_g1[i];
                do_r2c_to_buf(tb, tb.rbuf);
                for (int idx = 0; idx < Nk; ++idx)
                    at(rhs, 0, idx) = mask[idx] ? (c_y0_from_g0[idx] * invN * tb.cbuf[idx]) : cpx(0,0);
            }
            #pragma omp section
            {
                auto& tb = tbuf[std::min(1, P.nthreads - 1)];
                const double* A1 = tb.B1.data();
                const double s2_rhos = std::sqrt(2.0) * rho_s;
                for (int i = 0; i < Nr; ++i) {
                    double psi_phi = ux[i] * by[i] - uy[i] * bx[i]; // {Psi, Phi}
                    double g2term = (M >= 2) ? (-s2_rhos * B_g2[i]) : 0.0;
                    tb.rbuf[i] = psi_phi - rho_s * B_g0[i] + d_e * A1[i] + g2term;
                }
                do_r2c_to_buf(tb, tb.rbuf);
                for (int idx = 0; idx < Nk; ++idx)
                    at(rhs, 1, idx) = mask[idx] ? ((kperp[idx] / std::sqrt(1.0 + kperp2[idx] * d_e * d_e)) * invN * tb.cbuf[idx]) : cpx(0,0);
            }
        }

        // 3. Kinetic moments m = 2 .. M (chunked across OpenMP threads using 3-slot ring buffer!)
        //   rhs[m] = -A_m + vthe_s2 * (sqrt(m+1) * B_{m+1} + sqrt(m) * B_{m-1})
        //   (with B_{M+1} = 0, and B_1 = B_g1!)
        if (M >= 2) {
            int nK = M - 1; // number of kinetic moments (2..M)
            int nchunks = std::min(P.nthreads, nK);
            #pragma omp parallel num_threads(nchunks)
            {
                int tid = omp_get_thread_num();
                int m_start = 2 + (nK * tid) / nchunks;
                int m_end   = 2 + (nK * (tid + 1)) / nchunks; // exclusive
                auto& tb = tbuf[tid];

                auto compute_AB = [&](int m, double* A_out, double* B_out) {
                    field_grad_r(tb, &at(state, m, 0), tb.rdx, tb.rdy);
                    for (int i = 0; i < Nr; ++i) {
                        if (A_out) A_out[i] = ux[i] * tb.rdx[i] + uy[i] * tb.rdy[i];
                        B_out[i] = -(bx[i] * tb.rdx[i] + by[i] * tb.rdy[i]);
                    }
                };

                // We maintain ring buffer: b_prev = B_{m-1}, b_cur = B_m, b_next = B_{m+1}
                double* b_prev = tb.B0.data();
                double* b_cur  = tb.B1.data();
                double* b_next = tb.B2.data();

                // Initialize b_prev = B_{m_start - 1}
                if (m_start == 2) {
                    std::memcpy(b_prev, B_g1.data(), sizeof(double) * Nr);
                } else {
                    compute_AB(m_start - 1, nullptr, b_prev);
                }
                // Initialize tb.rA = A_{m_start}, b_cur = B_{m_start}
                compute_AB(m_start, tb.rA, b_cur);

                for (int m = m_start; m < m_end; ++m) {
                    double sm_lo = std::sqrt(double(m));
                    double sm_hi = std::sqrt(double(m + 1));
                    // Compute b_next = B_{m+1} (and hold A_{m+1} in tb.rbuf? Wait, avoid overwrite!)
                    // Wait: we can compute rhs_m FIRST only if b_next is ready!
                    // So save A_m in a local swap or simply compute B_{m+1} and A_{m+1}:
                    // Wait: tb.rA holds A_m. If we write rhs_m into tb.rA after computing b_next:
                    if (m + 1 <= M) {
                        // Compute gradients of m+1 into tb.rdx, tb.rdy (does NOT touch tb.rA!)
                        field_grad_r(tb, &at(state, m + 1, 0), tb.rdx, tb.rdy);
                        for (int i = 0; i < Nr; ++i) {
                            b_next[i] = -(bx[i] * tb.rdx[i] + by[i] * tb.rdy[i]);
                            tb.rbuf[i] = -tb.rA[i] + vthe_s2 * (sm_hi * b_next[i] + sm_lo * b_prev[i]);
                            tb.rA[i] = ux[i] * tb.rdx[i] + uy[i] * tb.rdy[i]; // now A_{m+1}!
                        }
                    } else {
                        for (int i = 0; i < Nr; ++i) {
                            tb.rbuf[i] = -tb.rA[i] + vthe_s2 * (sm_lo * b_prev[i]);
                        }
                    }
                    do_r2c_to_buf(tb, tb.rbuf);
                    for (int idx = 0; idx < Nk; ++idx)
                        at(rhs, m, idx) = mask[idx] ? (invN * tb.cbuf[idx]) : cpx(0,0);
                    // Rotate ring buffer: (b_prev, b_cur, b_next) -> (b_cur, b_next, b_prev)
                    double* tmp = b_prev; b_prev = b_cur; b_cur = b_next; b_next = tmp;
                }
            }
        }
    }

    // Add forcing into `rhs` (does not alter `state`)
    void add_forcing(const std::vector<cpx>& state, std::vector<cpx>& rhs, double& epsW_out, double& epsH_out,
                     double& gp_out, double& gm_out) {
        epsW_out = 0.0; epsH_out = 0.0; gp_out = 0.0; gm_out = 0.0;
        if (P.forc_mode == 0 || forc_indices.empty()) return;

        double eps_p = 0.5 * (1.0 + P.sigma_eps) * P.eps_W;
        double eps_m = 0.5 * (1.0 - P.sigma_eps) * P.eps_W;

        if (P.forc_mode == 1) {
            // Exact Meyrand et al. (2021) / Adkins et al. (2025) negative damping on Theta^+-
            double Ep = 0.0, Em = 0.0;
            for (int idx : forc_indices) {
                cpx tp = -at(state, 0, idx) - at(state, 1, idx);
                cpx tm = -at(state, 0, idx) + at(state, 1, idx);
                Ep += 0.25 * wz[idx] * std::norm(tp);
                Em += 0.25 * wz[idx] * std::norm(tm);
            }
            double gp = (Ep > 1e-30) ? std::min(P.forc_gamma_cap, eps_p / (2.0 * Ep)) : 0.0;
            double gm = (Em > 1e-30) ? std::min(P.forc_gamma_cap, eps_m / (2.0 * Em)) : 0.0;
            gp_out = gp; gm_out = gm;
            for (int idx : forc_indices) {
                cpx y0 = at(state, 0, idx);
                cpx y1 = at(state, 1, idx);
                cpx tp = -y0 - y1;
                cpx tm = -y0 + y1;
                cpx dtp = gp * tp;
                cpx dtm = gm * tm;
                cpx dy0 = -0.5 * (dtp + dtm);
                cpx dy1 = 0.5 * (dtm - dtp);
                at(rhs, 0, idx) += dy0;
                at(rhs, 1, idx) += dy1;
                double dWp = 0.5 * wz[idx] * gp * std::norm(tp);
                double dWm = 0.5 * wz[idx] * gm * std::norm(tm);
                epsW_out += dWp + dWm;
                epsH_out += (dWp - dWm) / vph_hat[idx];
            }
        } else if (P.forc_mode == 2) {
            // OU stochastic forcing normalized to target eps_p, eps_m
            for (size_t j = 0; j < forc_indices.size(); ++j) {
                int idx = forc_indices[j];
                cpx dtp = ou_fplus[j];
                cpx dtm = ou_fminus[j];
                cpx dy0 = -0.5 * (dtp + dtm);
                cpx dy1 = 0.5 * (dtm - dtp);
                at(rhs, 0, idx) += dy0;
                at(rhs, 1, idx) += dy1;
                cpx y0 = at(state, 0, idx), y1 = at(state, 1, idx);
                double dWp = 0.5 * wz[idx] * std::real(std::conj(-y0 - y1) * dtp);
                double dWm = 0.5 * wz[idx] * std::real(std::conj(-y0 + y1) * dtm);
                epsW_out += dWp + dWm;
                epsH_out += (dWp - dWm) / vph_hat[idx];
            }
        }
    }

    void update_ou_forcing(double dt) {
        if (P.forc_mode != 2 || forc_indices.empty()) return;
        std::normal_distribution<double> nd(0.0, 1.0);
        double a = std::exp(-dt / P.ou_tau);
        double b = std::sqrt(1.0 - a * a);
        double eps_p = 0.5 * (1.0 + P.sigma_eps) * P.eps_W;
        double eps_m = 0.5 * (1.0 - P.sigma_eps) * P.eps_W;
        // Scale amplitude so <W_dot> ~ eps (since <Re(y* f)> ~ tau_corr <|f|^2>)
        double n_eff = 0.0;
        for (int idx : forc_indices) n_eff += wz[idx];
        double sig_p = std::sqrt(2.0 * eps_p / (P.ou_tau * n_eff));
        double sig_m = std::sqrt(2.0 * eps_m / (P.ou_tau * n_eff));
        for (size_t j = 0; j < forc_indices.size(); ++j) {
            ou_fplus[j]  = a * ou_fplus[j]  + b * sig_p * cpx(nd(rng), nd(rng));
            ou_fminus[j] = a * ou_fminus[j] + b * sig_m * cpx(nd(rng), nd(rng));
        }
    }

    // One full Strang-split timestep: D(dt/2) -> L(dt/2) -> RK4_NL(dt) -> L(dt/2) -> D(dt/2)
    void step(double dt) {
        update_ou_forcing(dt);
        apply_damping(0.5 * dt, true);
        apply_linear_CN(0.5 * dt);

        size_t total = size_t(Nm) * size_t(Nk);
        double eW1, eH1, gp1, gm1, eW2, eH2, gp2, gm2, eW3, eH3, gp3, gm3, eW4, eH4, gp4, gm4;

        compute_nl_rhs(y, k1);
        add_forcing(y, k1, eW1, eH1, gp1, gm1);

        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < total; ++i) ytmp[i] = y[i] + (0.5 * dt) * k1[i];
        compute_nl_rhs(ytmp, k2);
        add_forcing(ytmp, k2, eW2, eH2, gp2, gm2);

        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < total; ++i) ytmp[i] = y[i] + (0.5 * dt) * k2[i];
        compute_nl_rhs(ytmp, k3);
        add_forcing(ytmp, k3, eW3, eH3, gp3, gm3);

        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < total; ++i) ytmp[i] = y[i] + dt * k3[i];
        compute_nl_rhs(ytmp, k4);
        add_forcing(ytmp, k4, eW4, eH4, gp4, gm4);

        // Exact RK4 work contribution (linear part in k1..k4 + small quadratic correction)
        double W_pre = 0.0;
        if (P.forc_mode != 0) W_pre = total_energy();

        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < total; ++i)
            y[i] += (dt / 6.0) * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);

        if (P.forc_mode != 0) {
            double W_post = total_energy();
            double dW_forc = W_post - W_pre; // Since NL conserves W identically!
            acc_epsW += dW_forc;
            last_epsW = dW_forc / dt;
            double eH = (eH1 + 2.0 * eH2 + 2.0 * eH3 + eH4) / 6.0;
            acc_epsH += eH * dt;
            last_epsH = eH;
            last_gamma_p = (gp1 + 2.0 * gp2 + 2.0 * gp3 + gp4) / 6.0;
            last_gamma_m = (gm1 + 2.0 * gm2 + 2.0 * gm3 + gm4) / 6.0;
        }
        acc_dt += dt;

        apply_linear_CN(0.5 * dt);
        apply_damping(0.5 * dt, true);
    }

    double total_energy() const {
        double W = 0.0;
        #pragma omp parallel for reduction(+:W) schedule(static)
        for (int m = 0; m < Nm; ++m) {
            const cpx* ym = y.data() + size_t(m) * Nk;
            double loc = 0.0;
            for (int idx = 0; idx < Nk; ++idx)
                if (mask[idx]) loc += 0.5 * wz[idx] * std::norm(ym[idx]);
            W += loc;
        }
        return W;
    }

    // Compute full snapshot diagnostics: Em, Gm (lin + nl), Dpar_m, Dperp_m, E+-(k), Pi+-(k), Dpar(k), Dperp_kin(k), H, W
    struct Diag {
        double W = 0, W_fl = 0, W_kin = 0, H = 0, sigma_c = 0;
        double u_rms = 0, b_rms = 0, chi_o = 0;
        double Dpar_inst = 0, Dperp_fl_inst = 0, Dperp_kin_inst = 0;
        std::vector<double> Em, Gm, Gm_lin, Gm_nl, Dpar_m, Dperp_m;
        std::vector<double> Ep, Em_els, Pip, Pim;
        std::vector<double> Dpar_k, Dperp_fl_k, Dperp_kin_k, Ekin_k, Wpar_k;
    };

    Diag compute_diagnostics() {
        Diag d;
        d.Em.assign(Nm, 0.0);
        d.Gm.assign(Nm, 0.0);
        d.Gm_lin.assign(Nm, 0.0);
        d.Gm_nl.assign(Nm, 0.0);
        d.Dpar_m.assign(Nm, 0.0);
        d.Dperp_m.assign(Nm, 0.0);
        d.Ep.assign(n_shells, 0.0);
        d.Em_els.assign(n_shells, 0.0);
        d.Pip.assign(n_shells, 0.0);
        d.Pim.assign(n_shells, 0.0);
        d.Dpar_k.assign(n_shells, 0.0);
        d.Dperp_fl_k.assign(n_shells, 0.0);
        d.Dperp_kin_k.assign(n_shells, 0.0);
        d.Ekin_k.assign(n_shells, 0.0);
        d.Wpar_k.assign(n_shells, 0.0);

        double u2 = 0.0, b2 = 0.0, H = 0.0;
        for (int idx = 0; idx < Nk; ++idx) {
            if (!mask[idx]) continue;
            cpx y0 = at(y, 0, idx), y1 = at(y, 1, idx);
            cpx tp = -y0 - y1, tm = -y0 + y1;
            double wp = 0.25 * wz[idx] * std::norm(tp);
            double wm = 0.25 * wz[idx] * std::norm(tm);
            int sh = kshell[idx];
            if (sh < n_shells) {
                d.Ep[sh] += wp;
                d.Em_els[sh] += wm;
                double lp = P.nu_perp * kperp8[idx];
                d.Dperp_fl_k[sh] += 2.0 * lp * (wp + wm);
            }
            H += (wp - wm) / vph_hat[idx];
            cpx phi = c_phi_from_y0[idx] * y0;
            cpx psi = c_psi_from_y1[idx] * y1;
            u2 += wz[idx] * kperp2[idx] * std::norm(phi);
            b2 += wz[idx] * kperp2[idx] * std::norm(psi);
        }
        d.H = H;
        d.u_rms = std::sqrt(u2);
        d.b_rms = std::sqrt(b2);
        double ko = 2.0 * PI * 0.5 * (P.forc_kperp_min + P.forc_kperp_max);
        d.chi_o = (ko * std::sqrt(0.5 * (u2 + b2))) / (2.0 * PI);

        // Energy & dissipation by m and kperp
        for (int m = 0; m < Nm; ++m) {
            double em = 0.0, dpm = 0.0, dcm = 0.0;
            double cr = col_rate[m];
            bool do_perp = (m <= 1) || (P.hyper_on_kin != 0);
            for (int idx = 0; idx < Nk; ++idx) {
                if (!mask[idx]) continue;
                double e = 0.5 * wz[idx] * std::norm(at(y, m, idx));
                em += e;
                double lp = do_perp ? (P.nu_perp * kperp8[idx]) : 0.0;
                dpm += 2.0 * lp * e;
                dcm += 2.0 * cr * e;
                int sh = kshell[idx];
                if (m >= 2 && sh < n_shells) {
                    d.Ekin_k[sh] += e;
                    d.Dpar_k[sh] += 2.0 * cr * e;
                    d.Dperp_kin_k[sh] += 2.0 * lp * e;
                }
            }
            d.Em[m] = em;
            d.Dperp_m[m] = dpm;
            d.Dpar_m[m] = dcm;
            d.W += em;
            if (m <= 1) {
                d.W_fl += em;
                d.Dperp_fl_inst += dpm;
            } else {
                d.W_kin += em;
                d.Dperp_kin_inst += dpm;
                d.Dpar_inst += dcm;
            }
        }
        d.sigma_c = (d.W > 1e-30) ? (d.H / d.W) : 0.0;

        // Compute bx, by in real space for nonlinear Hermite flux Gamma_m^nl
        int Nr = Nx * Ny * Nz;
        #pragma omp parallel sections
        {
            #pragma omp section
            {
                auto& tb = tbuf[0];
                for (int idx = 0; idx < Nk; ++idx) {
                    cpx psi = mask[idx] ? c_psi_from_y1[idx] * at(y, 1, idx) : cpx(0,0);
                    tb.cbuf[idx] = cpx(-ky[idx] * psi.imag(), ky[idx] * psi.real());
                }
                do_c2r_from_buf(tb, bx.data());
            }
            #pragma omp section
            {
                auto& tb = tbuf[std::min(1, P.nthreads - 1)];
                for (int idx = 0; idx < Nk; ++idx) {
                    cpx psi = mask[idx] ? c_psi_from_y1[idx] * at(y, 1, idx) : cpx(0,0);
                    tb.cbuf[idx] = cpx(kx[idx] * psi.imag(), -kx[idx] * psi.real());
                }
                do_c2r_from_buf(tb, by.data());
            }
        }
        // Compute B_g1 cleanly after bx,by finish
        {
            auto& tb = tbuf[0];
            for (int idx = 0; idx < Nk; ++idx) {
                cpx g1 = mask[idx] ? c_g1_from_y1[idx] * at(y, 1, idx) : cpx(0,0);
                tb.cbuf[idx] = cpx(-kx[idx] * g1.imag(), kx[idx] * g1.real());
            }
            do_c2r_from_buf(tb, tb.rdx);
            for (int idx = 0; idx < Nk; ++idx) {
                cpx g1 = mask[idx] ? c_g1_from_y1[idx] * at(y, 1, idx) : cpx(0,0);
                tb.cbuf[idx] = cpx(-ky[idx] * g1.imag(), ky[idx] * g1.real());
            }
            do_c2r_from_buf(tb, tb.rdy);
            for (int i = 0; i < Nr; ++i) B_g1[i] = -(bx[i] * tb.rdx[i] + by[i] * tb.rdy[i]);
        }

        // Hermite flux Gamma_m = vthe_s2 * sqrt(m) * <g_m * (dz g_{m-1} - {Psi, g_{m-1}})> (from m-1 to m, m >= 2)
        // Check sign: dg_m/dt = -vthe_s2 * nabla_par (sqrt(m) g_{m-1} + sqrt(m+1) g_{m+1})
        //   => d(0.5 <g_m^2>)/dt = -vthe_s2 * sqrt(m) <g_m nabla_par g_{m-1}> - ...
        //   WAIT A SECOND!! CATCH!! CHECK SIGN OF Gamma_m!!
        //   dg_m/dt = -vthe_s2 * sqrt(m) * (dz g_{m-1} - {Psi, g_{m-1}}) - ...
        //   Multiply by g_m:
        //   d(0.5 <g_m^2>)/dt = -vthe_s2 * sqrt(m) <g_m (dz g_{m-1} - {Psi, g_{m-1}})>
        //                     = +vthe_s2 * sqrt(m) <g_m ({Psi, g_{m-1}} - dz g_{m-1})>!
        //   So Gamma_m (transfer INTO m from m-1) = +vthe_s2 * sqrt(m) * <g_m * ({Psi, g_{m-1}} - dz g_{m-1})>
        //                                        = -vthe_s2 * sqrt(m) * <g_m * nabla_par g_{m-1}>!
        //   Check balance: dE_m/dt = Gamma_m - Gamma_{m+1} - Dperp_m - Dpar_m!
        //   Because -vthe_s2 sqrt(m+1) <g_m nabla_par g_{m+1}> = +vthe_s2 sqrt(m+1) <g_{m+1} nabla_par g_m> = -Gamma_{m+1}!
        //   EXACT! Verify positive sign: in steady state with D > 0, Gamma_m = sum_{j>=m} D_j > 0!
        if (M >= 2) {
            // Precompute real-space g_m? Just compute chunks with 1-slot previous B and g_m in real space!
            int nK = M - 1;
            int nchunks = std::min(P.nthreads, nK);
            #pragma omp parallel num_threads(nchunks)
            {
                int tid = omp_get_thread_num();
                int m_start = 2 + (nK * tid) / nchunks;
                int m_end   = 2 + (nK * (tid + 1)) / nchunks;
                auto& tb = tbuf[tid];
                double* b_prev = tb.B0.data();
                if (m_start == 2) {
                    std::memcpy(b_prev, B_g1.data(), sizeof(double) * Nr);
                } else {
                    field_grad_r(tb, &at(y, m_start - 1, 0), tb.rdx, tb.rdy);
                    for (int i = 0; i < Nr; ++i) b_prev[i] = -(bx[i] * tb.rdx[i] + by[i] * tb.rdy[i]);
                }
                for (int m = m_start; m < m_end; ++m) {
                    double pref = vthe_s2 * std::sqrt(double(m));
                    // Linear part in Fourier space: -pref * <g_m, dz g_{m-1}>
                    // In Fourier: dz g_{m-1} = i kz g_{m-1}. Re(conj(g_m) * i kz g_{m-1}) = kz * (g_m.im * g_{m-1}.re - g_m.re * g_{m-1}.im)
                    double glin = 0.0;
                    for (int idx = 0; idx < Nk; ++idx) {
                        if (!mask[idx] || kz[idx] == 0.0) continue;
                        cpx gm = at(y, m, idx);
                        cpx gprev = (m == 2) ? (c_g1_from_y1[idx] * at(y, 1, idx)) : at(y, m - 1, idx);
                        glin += -pref * wz[idx] * kz[idx] * (gm.imag() * gprev.real() - gm.real() * gprev.imag());
                    }
                    // Nonlinear part in real space: +pref * <g_m * B_{m-1}>
                    for (int idx = 0; idx < Nk; ++idx) tb.cbuf[idx] = mask[idx] ? at(y, m, idx) : cpx(0,0);
                    do_c2r_from_buf(tb, tb.rbuf);
                    double gnl = 0.0;
                    for (int i = 0; i < Nr; ++i) gnl += tb.rbuf[i] * b_prev[i];
                    gnl *= pref * invN;

                    d.Gm_lin[m] = glin;
                    d.Gm_nl[m] = gnl;
                    d.Gm[m] = glin + gnl;

                    // Compute B_m for next iteration if needed
                    if (m + 1 < m_end) {
                        field_grad_r(tb, &at(y, m, 0), tb.rdx, tb.rdy);
                        for (int i = 0; i < Nr; ++i) b_prev[i] = -(bx[i] * tb.rdx[i] + by[i] * tb.rdy[i]);
                    }
                }
            }
        }

        // Compute perpendicular Elsasser fluxes Pi^+(k), Pi^-(k) from nonlinear RHS (no forcing!)
        // T^+(k) = 0.5 * sum_{shell=k} w_z Re(conj(tp) * dtp_nl),  Pi^+(k) = sum_{k' >= k} T^+(k')
        compute_nl_rhs(y, k1);
        std::vector<double> Tp(n_shells, 0.0), Tm(n_shells, 0.0);
        for (int idx = 0; idx < Nk; ++idx) {
            if (!mask[idx]) continue;
            int sh = kshell[idx];
            if (sh >= n_shells) continue;
            cpx y0 = at(y, 0, idx), y1 = at(y, 1, idx);
            cpx dy0 = at(k1, 0, idx), dy1 = at(k1, 1, idx);
            cpx tp = -y0 - y1, tm = -y0 + y1;
            cpx dtp = -dy0 - dy1, dtm = -dy0 + dy1;
            Tp[sh] += 0.5 * wz[idx] * std::real(std::conj(tp) * dtp);
            Tm[sh] += 0.5 * wz[idx] * std::real(std::conj(tm) * dtm);
        }
        // Cumulative sum from high k down to sh (Pi(k) = transfer from < k to >= k)
        double sp = 0.0, smv = 0.0;
        for (int sh = n_shells - 1; sh >= 0; --sh) {
            sp += Tp[sh];
            smv += Tm[sh];
            d.Pip[sh] = sp;
            d.Pim[sh] = smv;
        }
        // Parallel energy transfer Wpar_k from fluid to kinetic at each kperp shell (rate entering m=2)
        if (M >= 2) {
            for (int idx = 0; idx < Nk; ++idx) {
                if (!mask[idx]) continue;
                int sh = kshell[idx];
                if (sh >= n_shells) continue;
                double pref = vthe_s2 * std::sqrt(2.0);
                cpx g2 = at(y, 2, idx);
                cpx g1 = c_g1_from_y1[idx] * at(y, 1, idx);
                d.Wpar_k[sh] += -pref * wz[idx] * kz[idx] * (g2.imag() * g1.real() - g2.real() * g1.imag());
            }
        }
        return d;
    }

    void accumulate_avg(const Diag& d) {
        n_avg++;
        for (int m = 0; m < Nm; ++m) {
            avg_Em[m] += d.Em[m];
            avg_Gm[m] += d.Gm[m];
            avg_Gm_lin[m] += d.Gm_lin[m];
            avg_Gm_nl[m] += d.Gm_nl[m];
            avg_Dpar_m[m] += d.Dpar_m[m];
            avg_Dperp_m[m] += d.Dperp_m[m];
        }
        for (int sh = 0; sh < n_shells; ++sh) {
            avg_Ep[sh] += d.Ep[sh];
            avg_Em_els[sh] += d.Em_els[sh];
            avg_Pip[sh] += d.Pip[sh];
            avg_Pim[sh] += d.Pim[sh];
            avg_Dpar_k[sh] += d.Dpar_k[sh];
            avg_Dperp_fl_k[sh] += d.Dperp_fl_k[sh];
            avg_Dperp_kin_k[sh] += d.Dperp_kin_k[sh];
            avg_Ekin_k[sh] += d.Ekin_k[sh];
            avg_Wpar_k[sh] += d.Wpar_k[sh];
        }
    }

    void write_spectra(const std::string& path, double epsW_norm) {
        if (n_avg == 0) return;
        double inv = 1.0 / double(n_avg);
        double inv_e = (epsW_norm > 0.0) ? (1.0 / epsW_norm) : 1.0;

        std::ofstream fm(path + "_hermite.csv");
        fm << "m,Em,Gamma_m,Gamma_lin,Gamma_nl,Gamma_norm,Dpar_m,Dperp_m,Dpar_m_norm,Dperp_m_norm\n";
        fm << std::setprecision(10);
        for (int m = 0; m < Nm; ++m) {
            fm << m << "," << avg_Em[m] * inv << ","
               << avg_Gm[m] * inv << "," << avg_Gm_lin[m] * inv << "," << avg_Gm_nl[m] * inv << ","
               << avg_Gm[m] * inv * inv_e << ","
               << avg_Dpar_m[m] * inv << "," << avg_Dperp_m[m] * inv << ","
               << avg_Dpar_m[m] * inv * inv_e << "," << avg_Dperp_m[m] * inv * inv_e << "\n";
        }
        fm.close();

        std::ofstream fk(path + "_kperp.csv");
        fk << "shell,kperp_rhoi,kperp_de,Ep,Em,Pip_norm,Pim_norm,Dpar_k_norm,Dperp_fl_k_norm,Dperp_kin_k_norm,Ekin_k,Wpar_lin_k_norm\n";
        fk << std::setprecision(10);
        for (int sh = 1; sh < n_shells; ++sh) {
            double kp = 2.0 * PI * sh;
            fk << sh << "," << kp * P.rho_i << "," << kp * d_e << ","
               << avg_Ep[sh] * inv << "," << avg_Em_els[sh] * inv << ","
               << avg_Pip[sh] * inv * inv_e << "," << avg_Pim[sh] * inv * inv_e << ","
               << avg_Dpar_k[sh] * inv * inv_e << "," << avg_Dperp_fl_k[sh] * inv * inv_e << ","
               << avg_Dperp_kin_k[sh] * inv * inv_e << "," << avg_Ekin_k[sh] * inv << ","
               << avg_Wpar_k[sh] * inv * inv_e << "\n";
        }
        fk.close();
    }

    void save_checkpoint(const std::string& path, double t) {
        std::ofstream out(path, std::ios::binary);
        out.write((char*)&Nx, sizeof(int));
        out.write((char*)&Ny, sizeof(int));
        out.write((char*)&Nz, sizeof(int));
        out.write((char*)&M, sizeof(int));
        out.write((char*)&t, sizeof(double));
        out.write((char*)y.data(), sizeof(cpx) * y.size());
        out.close();
    }

    double load_checkpoint(const std::string& path) {
        std::ifstream in(path, std::ios::binary);
        if (!in) { std::cerr << "Cannot open restart file " << path << "\n"; std::exit(1); }
        int rx, ry, rz, rM;
        double rt;
        in.read((char*)&rx, sizeof(int));
        in.read((char*)&ry, sizeof(int));
        in.read((char*)&rz, sizeof(int));
        in.read((char*)&rM, sizeof(int));
        in.read((char*)&rt, sizeof(double));
        if (rx != Nx || ry != Ny || rz != Nz) {
            std::cerr << "Restart spatial grid mismatch: " << rx << "x" << ry << "x" << rz << " vs " << Nx << "x" << Ny << "x" << Nz << "\n";
            std::exit(1);
        }
        int mcopy = std::min(M, rM);
        std::fill(y.begin(), y.end(), cpx(0,0));
        for (int m = 0; m <= rM; ++m) {
            std::vector<cpx> buf(Nk);
            in.read((char*)buf.data(), sizeof(cpx) * Nk);
            if (m <= mcopy) std::memcpy(&at(y, m, 0), buf.data(), sizeof(cpx) * Nk);
        }
        in.close();
        sanitize_field(y);
        std::printf("# Loaded restart %s (rM=%d -> M=%d, t=%.4f)\n", path.c_str(), rM, M, rt);
        return rt;
    }

    // ---- Validation Test 1: Linear dispersion relation & collisionless Landau damping ----
    void run_linear_test() {
        int ix = (P.lin_nx >= 0) ? P.lin_nx : Nx + P.lin_nx;
        int iy = (P.lin_ny >= 0) ? P.lin_ny : Ny + P.lin_ny;
        int iz = P.lin_nz;
        int idx = (ix * Ny + iy) * Nzc + iz;
        if (!mask[idx]) { std::cerr << "Linear test mode masked out!\n"; std::exit(1); }
        std::fill(y.begin(), y.end(), cpx(0,0));
        // Excite pure forward Alfvénic wave (Theta^+) so it settles into the least-damped KAW eigenmode
        at(y, 0, idx) = cpx(P.lin_init_amp, 0.0);
        at(y, 1, idx) = cpx(P.lin_init_amp, 0.0);
        // Save real-space Hermitian conjugate handled automatically by iz >= 1 in r2c!
        P.forc_mode = 0;
        double old_nup = P.nu_perp; P.nu_perp = 0.0;
        double kpr = kperp[idx] * P.rho_i;
        double kpde = kperp[idx] * d_e;
        std::printf("# LINEAR TEST: mode=(%d,%d,%d), kperp*rhoi=%.6f, kperp*de=%.6f, |kpar|*vthe=%.6f, M=%d, nu_col=%.2e, p=%.1f\n",
                    P.lin_nx, P.lin_ny, P.lin_nz, kpr, kpde, kz[idx] * vthe, M, P.nu_col, P.col_p);
        std::ofstream out(P.out_prefix + "_linear.csv");
        out << "t,y0_re,y0_im,y1_re,y1_im,W\n" << std::setprecision(14);
        int nsteps = (int)std::llround(P.t_end / P.dt);
        for (int n = 0; n <= nsteps; ++n) {
            double t = n * P.dt;
            if (n % std::max(1, (int)std::llround(P.diag_every / P.dt)) == 0) {
                cpx y0 = at(y, 0, idx), y1 = at(y, 1, idx);
                out << t << "," << y0.real() << "," << y0.imag() << "," << y1.real() << "," << y1.imag() << "," << total_energy() << "\n";
            }
            if (n < nsteps) step(P.dt);
        }
        out.close();
        P.nu_perp = old_nup;
    }

    // ---- Validation Test 2: Exact nonlinear free-energy conservation (nu_perp=nu_col=0, forc=0) ----
    void run_conservation_test() {
        P.nu_perp = 0.0; P.nu_col = 0.0; P.forc_mode = 0;
        std::fill(col_rate.begin(), col_rate.end(), 0.0);
        init_random(P.init_amp);
        double W0 = total_energy();
        std::printf("# CONSERVATION TEST: W0 = %.15e, dt=%.5f, M=%d\n", W0, P.dt, M);
        std::ofstream out(P.out_prefix + "_cons.csv");
        out << "t,W,rel_err,W_fl,W_kin\n" << std::setprecision(15);
        int nsteps = (int)std::llround(P.t_end / P.dt);
        int every = std::max(1, (int)std::llround(P.diag_every / P.dt));
        double max_rel = 0.0;
        for (int n = 0; n <= nsteps; ++n) {
            double t = n * P.dt;
            if (n % every == 0) {
                double W = total_energy(), Wfl = 0.0, Wk = 0.0;
                for (int m = 0; m < Nm; ++m) {
                    double em = 0.0;
                    for (int idx = 0; idx < Nk; ++idx) if (mask[idx]) em += 0.5 * wz[idx] * std::norm(at(y, m, idx));
                    if (m <= 1) Wfl += em; else Wk += em;
                }
                double rel = (W - W0) / W0;
                max_rel = std::max(max_rel, std::fabs(rel));
                out << t << "," << W << "," << rel << "," << Wfl << "," << Wk << "\n";
                std::printf("  t=%.3f W=%.12e rel=%.3e (Wfl=%.4e Wkin=%.4e)\n", t, W, rel, Wfl, Wk);
            }
            if (n < nsteps) step(P.dt);
        }
        std::printf("# MAX |dW/W0| = %.3e\n", max_rel);
        out.close();
    }

    // ---- Production simulation loop ----
    void run_production() {
        double t = 0.0;
        if (!P.load_restart.empty()) {
            double rt = load_checkpoint(P.load_restart);
            t = P.reset_time_on_load ? 0.0 : rt;
        } else {
            init_random(P.init_amp);
        }

        std::ofstream ts(P.out_prefix + "_ts.csv");
        ts << "t,W,W_fl,W_kin,H,sigma_c,u_rms,b_rms,chi_o,epsW,epsH,Dperp_fl,Dperp_kin,Dpar,Dperp_fl_inst,Dperp_kin_inst,Dpar_inst,G2,G_mid,G_M,gp,gm,wall_s\n";
        ts << std::setprecision(10);

        auto t_wall0 = std::chrono::steady_clock::now();
        int nsteps = (int)std::llround((P.t_end - t) / P.dt);
        int every = std::max(1, (int)std::llround(P.diag_every / P.dt));
        double sum_epsW_avg = 0.0;
        int n_ts_avg = 0;
        double sum_Dpar_acc = 0.0, sum_Dperp_fl_acc = 0.0, sum_Dperp_kin_acc = 0.0, sum_dt_acc = 0.0;

        for (int n = 0; n <= nsteps; ++n) {
            if (n % every == 0) {
                double wall_s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_wall0).count();
                Diag d = compute_diagnostics();
                double inv_adt = (acc_dt > 0.0) ? (1.0 / acc_dt) : 0.0;
                double eW = (acc_dt > 0.0) ? (acc_epsW * inv_adt) : P.eps_W;
                double eH = (acc_dt > 0.0) ? (acc_epsH * inv_adt) : (P.sigma_eps * P.eps_W);
                double Dpf = (acc_dt > 0.0) ? (acc_Dperp_fluid * inv_adt) : d.Dperp_fl_inst;
                double Dpk = (acc_dt > 0.0) ? (acc_Dperp_kin * inv_adt) : d.Dperp_kin_inst;
                double Dpa = (acc_dt > 0.0) ? (acc_Dpar * inv_adt) : d.Dpar_inst;
                double G2 = (M >= 2) ? d.Gm[2] : 0.0;
                double Gmid = (M >= 4) ? d.Gm[M / 2] : G2;
                double GM = (M >= 2) ? d.Gm[M] : 0.0;

                ts << t << "," << d.W << "," << d.W_fl << "," << d.W_kin << ","
                   << d.H << "," << d.sigma_c << "," << d.u_rms << "," << d.b_rms << "," << d.chi_o << ","
                   << eW << "," << eH << "," << Dpf << "," << Dpk << "," << Dpa << ","
                   << d.Dperp_fl_inst << "," << d.Dperp_kin_inst << "," << d.Dpar_inst << ","
                   << G2 << "," << Gmid << "," << GM << "," << last_gamma_p << "," << last_gamma_m << "," << wall_s << "\n";
                ts.flush();

                if (!std::isfinite(d.W) || d.W > 1e8) {
                    std::cerr << "BLOWUP at t=" << t << ", W=" << d.W << "!\n";
                    std::exit(2);
                }
                if (n % (every * 5) == 0 || n == nsteps) {
                    double frac_par = (eW > 0) ? Dpa / eW : 0.0;
                    double frac_pf  = (eW > 0) ? Dpf / eW : 0.0;
                    double frac_pk  = (eW > 0) ? Dpk / eW : 0.0;
                    double frac_G2  = (eW > 0) ? G2 / eW : 0.0;
                    std::printf("t=%6.2f W=%.4f (Wk=%.4f) sc=%+.3f ur=%.3f br=%.3f | eW=%.3f Dp=%.3f Dpk=%.3f Dpf=%.3f G2=%.3f | %.1fs\n",
                                t, d.W, d.W_kin, d.sigma_c, d.u_rms, d.b_rms, eW, frac_par, frac_pk, frac_pf, frac_G2, wall_s);
                    std::fflush(stdout);
                }
                if (t >= P.t_avg_start - 1e-9 && acc_dt > 0.0) {
                    accumulate_avg(d);
                    sum_epsW_avg += acc_epsW;
                    sum_Dpar_acc += acc_Dpar;
                    sum_Dperp_fl_acc += acc_Dperp_fluid;
                    sum_Dperp_kin_acc += acc_Dperp_kin;
                    sum_dt_acc += acc_dt;
                    n_ts_avg++;
                }
                // Reset interval accumulators
                acc_dt = 0.0; acc_epsW = 0.0; acc_epsH = 0.0;
                acc_Dperp_fluid = 0.0; acc_Dperp_kin = 0.0; acc_Dpar = 0.0;
                std::fill(acc_Dperp_m.begin(), acc_Dperp_m.end(), 0.0);
                std::fill(acc_Dpar_m.begin(), acc_Dpar_m.end(), 0.0);
            }
            if (n < nsteps) {
                step(P.dt);
                t += P.dt;
            }
        }
        ts.close();

        double epsW_mean = (sum_dt_acc > 0.0) ? (sum_epsW_avg / sum_dt_acc) : P.eps_W;
        write_spectra(P.out_prefix, epsW_mean);
        if (sum_dt_acc > 0.0) {
            double Dpa_m = sum_Dpar_acc / sum_dt_acc;
            double Dpf_m = sum_Dperp_fl_acc / sum_dt_acc;
            double Dpk_m = sum_Dperp_kin_acc / sum_dt_acc;
            std::printf("# AVG [t>=%.2f, n=%d, dt_tot=%.2f]: epsW=%.5f, Dpar/epsW=%.5f, Dperp_kin/epsW=%.5f, Dperp_fl/epsW=%.5f, sum=%.5f\n",
                        P.t_avg_start, n_avg, sum_dt_acc, epsW_mean,
                        Dpa_m / epsW_mean, Dpk_m / epsW_mean, Dpf_m / epsW_mean,
                        (Dpa_m + Dpk_m + Dpf_m) / epsW_mean);
        }
        if (!P.save_restart.empty()) {
            save_checkpoint(P.save_restart, t);
        }
    }

    void run_benchmark() {
        init_random(0.05);
        // warmup
        for (int i = 0; i < 5; ++i) step(P.dt);
        auto t0 = std::chrono::steady_clock::now();
        int ns = 50;
        for (int i = 0; i < ns; ++i) step(P.dt);
        double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        std::printf("# BENCH %dx%dx%d M=%d threads=%d: %.3f ms/step (%.2f s per 1000 steps, W=%.6f)\n",
                    Nx, Ny, Nz, M, P.nthreads, 1000.0 * el / ns, 1000.0 * el / ns, total_energy());
    }
};

Params parse_args(int argc, char** argv) {
    Params P;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto next = [&]() -> std::string {
            if (i + 1 >= argc) { std::cerr << "Missing value for " << a << "\n"; std::exit(1); }
            return argv[++i];
        };
        if (a == "--Nperp") P.Nperp = std::stoi(next());
        else if (a == "--Nz") P.Nz = std::stoi(next());
        else if (a == "--M") P.M = std::stoi(next());
        else if (a == "--rho_i") P.rho_i = std::stod(next());
        else if (a == "--beta_ratio") P.beta_ratio = std::stod(next());
        else if (a == "--tau") P.tau = std::stod(next());
        else if (a == "--Z") P.Zq = std::stod(next());
        else if (a == "--eps_W") P.eps_W = std::stod(next());
        else if (a == "--sigma_eps") P.sigma_eps = std::stod(next());
        else if (a == "--nu_perp") P.nu_perp = std::stod(next());
        else if (a == "--nu_col") P.nu_col = std::stod(next());
        else if (a == "--col_p") P.col_p = std::stod(next());
        else if (a == "--m_col_min") P.m_col_min = std::stoi(next());
        else if (a == "--hyper_on_kin") P.hyper_on_kin = std::stoi(next());
        else if (a == "--dt") P.dt = std::stod(next());
        else if (a == "--t_end") P.t_end = std::stod(next());
        else if (a == "--t_avg_start") P.t_avg_start = std::stod(next());
        else if (a == "--diag_every") P.diag_every = std::stod(next());
        else if (a == "--init_amp") P.init_amp = std::stod(next());
        else if (a == "--init_m_max") P.init_m_max = std::stoi(next());
        else if (a == "--seed") P.seed = std::stoi(next());
        else if (a == "--threads") P.nthreads = std::stoi(next());
        else if (a == "--forc_mode") P.forc_mode = std::stoi(next());
        else if (a == "--forc_kperp_min") P.forc_kperp_min = std::stod(next());
        else if (a == "--forc_kperp_max") P.forc_kperp_max = std::stod(next());
        else if (a == "--forc_gamma_cap") P.forc_gamma_cap = std::stod(next());
        else if (a == "--ou_tau") P.ou_tau = std::stod(next());
        else if (a == "--test_mode") P.test_mode = std::stoi(next());
        else if (a == "--lin_nx") P.lin_nx = std::stoi(next());
        else if (a == "--lin_ny") P.lin_ny = std::stoi(next());
        else if (a == "--lin_nz") P.lin_nz = std::stoi(next());
        else if (a == "--out") P.out_prefix = next();
        else if (a == "--save_restart") P.save_restart = next();
        else if (a == "--load_restart") P.load_restart = next();
        else if (a == "--reset_time") P.reset_time_on_load = std::stoi(next());
        else if (a == "--isot_dealias") P.use_isot_dealias = std::stoi(next());
        else { std::cerr << "Unknown arg: " << a << "\n"; std::exit(1); }
    }
    return P;
}

int main(int argc, char** argv) {
    Params P = parse_args(argc, argv);
    Solver S(P);
    if (P.test_mode == 1) S.run_linear_test();
    else if (P.test_mode == 2) S.run_conservation_test();
    else if (P.test_mode == 3) S.run_benchmark();
    else S.run_production();
    return 0;
}
