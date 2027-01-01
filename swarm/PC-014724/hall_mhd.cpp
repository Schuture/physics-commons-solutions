#include "fft.hpp"
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <sstream>
#include <string>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

// Incompressible resistive Hall-MHD solver (2.5D and 3D) on [0, 2*pi]^d
// with uniform guide field B0 = (0, 0, B0), 2/3 dealiasing, exact Leray
// projection, and integrating-factor RK4 (IF-RK4) using the exact 2x2
// helical-basis matrix exponential for linear Alfven + Hall + nu + eta terms.
//
// Units: L0 = 1 (box length 2*pi), rho0 = 1, B0 = 1 -> v_A = 1, tau_A = 1.
// Equations:
//   du/dt = P[u x omega + J x b] + (B0.grad) b + nu lap(u)
//   db/dt = curl(u x b - d_i J x b) + (B0.grad) u - d_i (B0.grad) J + eta lap(b)
// where b = B - B0*zhat, omega = curl(u), J = curl(b).

using fft::cd;
using fft::PI;

struct Config {
    int dim = 2;          // 2 (2.5D: nx x ny, kz=0) or 3 (nx x ny x nz)
    int N = 128;
    double d_i = 0.08;
    double nu = 2e-3;
    double eta = 2e-3;
    double B0 = 1.0;
    double dt = 0.005;
    double t_end = 8.0;
    double t_save_start = 2.0;
    double t_save_dt = 0.05;
    double db_rms = 0.30; // initial fluctuating b_rms (and u_rms = db_rms unless du_rms >= 0)
    double du_rms = -1.0; // optional initial fluctuating u_rms (<0 => equals db_rms)
    double k_init_min = 1.0;
    double k_init_max = 3.0;
    double cross_hel = 0.0; // target normalized cross helicity in (-1, 1)
    int seed = 42;
    std::string mode = "turb"; // "turb", "wave", "ideal_test"
    std::string outdir = ".";
    bool save_frames = true;
    int save_spec_every = 10;
    int wave_kx = 0, wave_ky = 1, wave_kz = 1;
    int wave_pol = 1; // +1 or -1 helicity
};

static inline double sqr(double x) { return x * x; }

// Exact 2x2 matrix exponential of
//   M = [[ -nu*k2,         i*kz*B0                 ],
//        [  i*kz*B0,      -eta*k2 - i*s*di*B0*k*kz ]]
// stored as row-major 4 complex numbers [m00, m01, m10, m11].
static inline std::array<cd, 4> exp_linear_2x2(
    double k, double k2, double kz, int sigma,
    double B0, double di, double nu, double eta, double h)
{
    if (k2 == 0.0) return {cd(1,0), cd(0,0), cd(0,0), cd(1,0)};
    cd m00(-nu * k2, 0.0);
    cd m11(-eta * k2, -static_cast<double>(sigma) * di * B0 * k * kz);
    cd m01(0.0, kz * B0);
    cd m10(0.0, kz * B0);
    if (kz == 0.0 || B0 == 0.0) {
        return {std::exp(m00 * h), cd(0,0), cd(0,0), std::exp(m11 * h)};
    }
    cd a = 0.5 * (m00 + m11);
    cd d00 = 0.5 * (m00 - m11);
    cd d11 = -d00;
    cd disc = d00 * d00 + m01 * m10;
    cd lam = std::sqrt(disc);
    cd z = lam * h;
    cd c = std::cosh(z);
    cd s_over_lam = (std::abs(z) < 1e-6) ? (h * (1.0 + z * z / 6.0)) : (std::sinh(z) / lam);
    cd ea = std::exp(a * h);
    return {
        ea * (c + s_over_lam * d00),
        ea * (s_over_lam * m01),
        ea * (s_over_lam * m10),
        ea * (c + s_over_lam * d11)
    };
}

// Apply exact linear propagator E(h) to mode (ux,uy,uz, bx,by,bz) in helical basis.
static inline void apply_lin_mode(
    cd& ux, cd& uy, cd& uz, cd& bx, cd& by, cd& bz,
    double kx, double ky, double kz,
    double B0, double di, double nu, double eta, double h)
{
    double k2 = kx*kx + ky*ky + kz*kz;
    if (k2 == 0.0) {
        ux = uy = uz = bx = by = bz = cd(0,0);
        return;
    }
    double k = std::sqrt(k2);
    double invk = 1.0 / k;
    double khx = kx * invk, khy = ky * invk, khz = kz * invk;

    // Build orthonormal basis (e1, e2, khat)
    double e1x, e1y, e1z;
    if (std::abs(khx) < 0.9) {
        // ref = (1,0,0), e1 = ref x khat
        e1x = 0.0; e1y = khz; e1z = -khy;
    } else {
        // ref = (0,1,0), e1 = ref x khat
        e1x = -khz; e1y = 0.0; e1z = khx;
    }
    double n1 = 1.0 / std::sqrt(e1x*e1x + e1y*e1y + e1z*e1z);
    e1x *= n1; e1y *= n1; e1z *= n1;
    // e2 = khat x e1
    double e2x = khy*e1z - khz*e1y;
    double e2y = khz*e1x - khx*e1z;
    double e2z = khx*e1y - khy*e1x;

    // Project onto h_+ = (e1 + i e2)/sqrt(2), h_- = (e1 - i e2)/sqrt(2)
    // Inner product <h_s, v> = (e1.v - i*s*e2.v)/sqrt(2)
    constexpr double invs2 = 0.70710678118654752440;
    cd u1 = e1x*ux + e1y*uy + e1z*uz;
    cd u2 = e2x*ux + e2y*uy + e2z*uz;
    cd b1 = e1x*bx + e1y*by + e1z*bz;
    cd b2 = e2x*bx + e2y*by + e2z*bz;

    cd up = (u1 - cd(0,1)*u2) * invs2;
    cd um = (u1 + cd(0,1)*u2) * invs2;
    cd bp = (b1 - cd(0,1)*b2) * invs2;
    cd bm = (b1 + cd(0,1)*b2) * invs2;

    auto Ep = exp_linear_2x2(k, k2, kz, +1, B0, di, nu, eta, h);
    auto Em = exp_linear_2x2(k, k2, kz, -1, B0, di, nu, eta, h);

    cd upn = Ep[0]*up + Ep[1]*bp;
    cd bpn = Ep[2]*up + Ep[3]*bp;
    cd umn = Em[0]*um + Em[1]*bm;
    cd bmn = Em[2]*um + Em[3]*bm;

    cd u1n = (upn + umn) * invs2;
    cd u2n = cd(0,1) * (upn - umn) * invs2;
    cd b1n = (bpn + bmn) * invs2;
    cd b2n = cd(0,1) * (bpn - bmn) * invs2;

    ux = e1x*u1n + e2x*u2n;
    uy = e1y*u1n + e2y*u2n;
    uz = e1z*u1n + e2z*u2n;
    bx = e1x*b1n + e2x*b2n;
    by = e1y*b1n + e2y*b2n;
    bz = e1z*b1n + e2z*b2n;
}

struct State {
    std::array<std::vector<cd>, 6> f; // ux, uy, uz, bx, by, bz (Fourier space)
    explicit State(size_t M) {
        for (int c = 0; c < 6; ++c) f[c].assign(M, cd(0,0));
    }
};

struct Solver {
    Config cfg;
    int nx, ny, nz;
    size_t M;
    double k_dealias;
    fft::FFT2D* f2 = nullptr;
    fft::FFT3D* f3 = nullptr;

    // Precomputed wavenumbers (integer wave indices since L = 2*pi)
    std::vector<double> kx_arr, ky_arr, kz_arr;

    // Scratch buffers
    std::array<std::vector<cd>, 6> ub_phys; // u, b
    std::array<std::vector<cd>, 6> wj_spec; // omega, J in k-space
    std::array<std::vector<cd>, 6> wj_phys; // omega, J in x-space
    std::array<std::vector<cd>, 6> nl_phys; // (u x w + J x b), (u x b - di J x b)

    explicit Solver(const Config& c) : cfg(c) {
        nx = c.N;
        ny = c.N;
        nz = (c.dim == 3) ? c.N : 1;
        M = static_cast<size_t>(nx) * ny * nz;
        k_dealias = (c.N / 3.0);
        if (c.dim == 2) f2 = new fft::FFT2D(nx, ny);
        else f3 = new fft::FFT3D(nx, ny, nz);

        auto fill_k = [](int n, std::vector<double>& kv) {
            kv.resize(n);
            for (int i = 0; i < n; ++i) kv[i] = (i <= n / 2) ? i : (i - n);
        };
        fill_k(nx, kx_arr);
        fill_k(ny, ky_arr);
        fill_k(nz, kz_arr);

        for (int j = 0; j < 6; ++j) {
            ub_phys[j].assign(M, cd(0,0));
            wj_spec[j].assign(M, cd(0,0));
            wj_phys[j].assign(M, cd(0,0));
            nl_phys[j].assign(M, cd(0,0));
        }
    }

    ~Solver() { delete f2; delete f3; }

    inline void do_fft(std::vector<cd>& a, bool inverse) const {
        if (cfg.dim == 2) f2->exec(a, inverse);
        else f3->exec(a, inverse);
    }

    inline size_t idx(int ix, int iy, int iz) const {
        return (static_cast<size_t>(ix) * ny + iy) * nz + iz;
    }

    inline bool is_dealiased(double kx, double ky, double kz) const {
        return (std::abs(kx) >= k_dealias) || (std::abs(ky) >= k_dealias) ||
               (cfg.dim == 3 && std::abs(kz) >= k_dealias);
    }

    void project_and_dealias(State& s) const {
        #pragma omp parallel for collapse(2) schedule(static)
        for (int ix = 0; ix < nx; ++ix) {
            for (int iy = 0; iy < ny; ++iy) {
                double kx = kx_arr[ix], ky = ky_arr[iy];
                for (int iz = 0; iz < nz; ++iz) {
                    double kz = kz_arr[iz];
                    size_t id = idx(ix, iy, iz);
                    double k2 = kx*kx + ky*ky + kz*kz;
                    if (k2 == 0.0 || is_dealiased(kx, ky, kz)) {
                        for (int c = 0; c < 6; ++c) s.f[c][id] = cd(0,0);
                        continue;
                    }
                    double invk2 = 1.0 / k2;
                    cd ku = kx*s.f[0][id] + ky*s.f[1][id] + kz*s.f[2][id];
                    cd kb = kx*s.f[3][id] + ky*s.f[4][id] + kz*s.f[5][id];
                    s.f[0][id] -= kx * ku * invk2;
                    s.f[1][id] -= ky * ku * invk2;
                    s.f[2][id] -= kz * ku * invk2;
                    s.f[3][id] -= kx * kb * invk2;
                    s.f[4][id] -= ky * kb * invk2;
                    s.f[5][id] -= kz * kb * invk2;
                }
            }
        }
    }

    void enforce_reality(State& s) {
        // Transform to physical space, take real part, transform back
        for (int c = 0; c < 6; ++c) {
            do_fft(s.f[c], true);
            #pragma omp parallel for schedule(static)
            for (size_t i = 0; i < M; ++i) s.f[c][i] = cd(s.f[c][i].real(), 0.0);
            do_fft(s.f[c], false);
        }
    }

    void apply_linear(const State& in, State& out, double h) const {
        #pragma omp parallel for collapse(2) schedule(static)
        for (int ix = 0; ix < nx; ++ix) {
            for (int iy = 0; iy < ny; ++iy) {
                double kx = kx_arr[ix], ky = ky_arr[iy];
                for (int iz = 0; iz < nz; ++iz) {
                    double kz = kz_arr[iz];
                    size_t id = idx(ix, iy, iz);
                    cd ux=in.f[0][id], uy=in.f[1][id], uz=in.f[2][id];
                    cd bx=in.f[3][id], by=in.f[4][id], bz=in.f[5][id];
                    apply_lin_mode(ux, uy, uz, bx, by, bz, kx, ky, kz,
                                   cfg.B0, cfg.d_i, cfg.nu, cfg.eta, h);
                    out.f[0][id]=ux; out.f[1][id]=uy; out.f[2][id]=uz;
                    out.f[3][id]=bx; out.f[4][id]=by; out.f[5][id]=bz;
                }
            }
        }
    }

    // Compute nonlinear RHS N(s) -> rhs (in Fourier space, dealiased & projected)
    void compute_nl(const State& s, State& rhs) {
        // Compute omega = i k x u and J = i k x b in Fourier space
        #pragma omp parallel for collapse(2) schedule(static)
        for (int ix = 0; ix < nx; ++ix) {
            for (int iy = 0; iy < ny; ++iy) {
                double kx = kx_arr[ix], ky = ky_arr[iy];
                for (int iz = 0; iz < nz; ++iz) {
                    double kz = kz_arr[iz];
                    size_t id = idx(ix, iy, iz);
                    cd ux=s.f[0][id], uy=s.f[1][id], uz=s.f[2][id];
                    cd bx=s.f[3][id], by=s.f[4][id], bz=s.f[5][id];
                    ub_phys[0][id]=ux; ub_phys[1][id]=uy; ub_phys[2][id]=uz;
                    ub_phys[3][id]=bx; ub_phys[4][id]=by; ub_phys[5][id]=bz;
                    cd I(0,1);
                    wj_phys[0][id] = I * (ky*uz - kz*uy);
                    wj_phys[1][id] = I * (kz*ux - kx*uz);
                    wj_phys[2][id] = I * (kx*uy - ky*ux);
                    wj_phys[3][id] = I * (ky*bz - kz*by);
                    wj_phys[4][id] = I * (kz*bx - kx*bz);
                    wj_phys[5][id] = I * (kx*by - ky*bx);
                }
            }
        }
        for (int c = 0; c < 6; ++c) {
            do_fft(ub_phys[c], true);
            do_fft(wj_phys[c], true);
        }

        double di = cfg.d_i;
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < M; ++i) {
            double ux = ub_phys[0][i].real(), uy = ub_phys[1][i].real(), uz = ub_phys[2][i].real();
            double bx = ub_phys[3][i].real(), by = ub_phys[4][i].real(), bz = ub_phys[5][i].real();
            double wx = wj_phys[0][i].real(), wy = wj_phys[1][i].real(), wz = wj_phys[2][i].real();
            double jx = wj_phys[3][i].real(), jy = wj_phys[4][i].real(), jz = wj_phys[5][i].real();

            // u x w + J x b
            nl_phys[0][i] = cd((uy*wz - uz*wy) + (jy*bz - jz*by), 0.0);
            nl_phys[1][i] = cd((uz*wx - ux*wz) + (jz*bx - jx*bz), 0.0);
            nl_phys[2][i] = cd((ux*wy - uy*wx) + (jx*by - jy*bx), 0.0);

            // (u - di * J) x b
            double vex = ux - di * jx;
            double vey = uy - di * jy;
            double vez = uz - di * jz;
            nl_phys[3][i] = cd(vey*bz - vez*by, 0.0);
            nl_phys[4][i] = cd(vez*bx - vex*bz, 0.0);
            nl_phys[5][i] = cd(vex*by - vey*bx, 0.0);
        }

        for (int c = 0; c < 6; ++c) do_fft(nl_phys[c], false);

        #pragma omp parallel for collapse(2) schedule(static)
        for (int ix = 0; ix < nx; ++ix) {
            for (int iy = 0; iy < ny; ++iy) {
                double kx = kx_arr[ix], ky = ky_arr[iy];
                for (int iz = 0; iz < nz; ++iz) {
                    double kz = kz_arr[iz];
                    size_t id = idx(ix, iy, iz);
                    double k2 = kx*kx + ky*ky + kz*kz;
                    if (k2 == 0.0 || is_dealiased(kx, ky, kz)) {
                        for (int c = 0; c < 6; ++c) rhs.f[c][id] = cd(0,0);
                        continue;
                    }
                    double invk2 = 1.0 / k2;
                    cd fx = nl_phys[0][id], fy = nl_phys[1][id], fz = nl_phys[2][id];
                    cd kf = kx*fx + ky*fy + kz*fz;
                    rhs.f[0][id] = fx - kx * kf * invk2;
                    rhs.f[1][id] = fy - ky * kf * invk2;
                    rhs.f[2][id] = fz - kz * kf * invk2;

                    cd ex = nl_phys[3][id], ey = nl_phys[4][id], ez = nl_phys[5][id];
                    cd I(0,1);
                    rhs.f[3][id] = I * (ky*ez - kz*ey);
                    rhs.f[4][id] = I * (kz*ex - kx*ez);
                    rhs.f[5][id] = I * (kx*ey - ky*ex);
                }
            }
        }
    }

    void step_ifrk4(State& y, State& k1, State& k2, State& k3, State& k4, State& tmp, State& ehy, double h) {
        // Compute N(y)
        compute_nl(y, k1);

        // y1 = E(h/2) (y + 0.5*h*k1)
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < M; ++i)
            for (int c = 0; c < 6; ++c) tmp.f[c][i] = y.f[c][i] + 0.5 * h * k1.f[c][i];
        apply_linear(tmp, k2, 0.5 * h); // reuse k2 as y1 temporarily? No, save ehy!
        apply_linear(y, ehy, 0.5 * h);
        // k2 currently holds y1; compute N(y1) into tmp
        compute_nl(k2, tmp);
        // Wait: preserve k2 = N(y1)
        for (int c = 0; c < 6; ++c) k2.f[c].swap(tmp.f[c]);

        // y2 = E(h/2) y + 0.5*h*k2
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < M; ++i)
            for (int c = 0; c < 6; ++c) tmp.f[c][i] = ehy.f[c][i] + 0.5 * h * k2.f[c][i];
        compute_nl(tmp, k3);

        // y3 = E(h) y + h*E(h/2) k3  = E(h/2) (E(h/2) y + h*k3)
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < M; ++i)
            for (int c = 0; c < 6; ++c) tmp.f[c][i] = ehy.f[c][i] + h * k3.f[c][i];
        apply_linear(tmp, k4, 0.5 * h);
        compute_nl(k4, tmp);
        for (int c = 0; c < 6; ++c) k4.f[c].swap(tmp.f[c]);

        // y_new = E(h) y + (h/6)*(E(h) k1 + 2 E(h/2)(k2 + k3) + k4)
        //       = E(h/2) [ E(h/2) (y + (h/6) k1) + (h/3)(k2 + k3) ] + (h/6) k4
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < M; ++i)
            for (int c = 0; c < 6; ++c) tmp.f[c][i] = y.f[c][i] + (h / 6.0) * k1.f[c][i];
        apply_linear(tmp, ehy, 0.5 * h); // ehy = E(h/2)(y + (h/6)k1)
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < M; ++i)
            for (int c = 0; c < 6; ++c) tmp.f[c][i] = ehy.f[c][i] + (h / 3.0) * (k2.f[c][i] + k3.f[c][i]);
        apply_linear(tmp, y, 0.5 * h);
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < M; ++i)
            for (int c = 0; c < 6; ++c) y.f[c][i] += (h / 6.0) * k4.f[c][i];
    }

    struct Diag {
        double E_k, E_b, E_tot, H_m, H_g, diss_k, diss_b;
        double u_rms, b_rms, J_rms, divB_max, ell_corr, ell_J, k_peak_B, max_speed;
        double max_u_plus_whistler;
    };

    Diag compute_diag(const State& s, std::vector<double>* spec_k = nullptr,
                      std::vector<double>* spec_b = nullptr) {
        Diag d{};
        double invM2 = 1.0 / (static_cast<double>(M) * M);
        double Ek=0, Eb=0, Hm=0, Hg=0, dk=0, db=0, j2sum=0, divb_max=0;
        double kinv_eb = 0.0;
        int nbins = cfg.N / 2 + 1;
        if (spec_k) spec_k->assign(nbins, 0.0);
        if (spec_b) spec_b->assign(nbins, 0.0);

        #pragma omp parallel for collapse(2) reduction(+:Ek,Eb,Hm,Hg,dk,db,j2sum,kinv_eb) reduction(max:divb_max)
        for (int ix = 0; ix < nx; ++ix) {
            for (int iy = 0; iy < ny; ++iy) {
                double kx = kx_arr[ix], ky = ky_arr[iy];
                for (int iz = 0; iz < nz; ++iz) {
                    double kz = kz_arr[iz];
                    size_t id = idx(ix, iy, iz);
                    double k2 = kx*kx + ky*ky + kz*kz;
                    if (k2 == 0.0) continue;
                    double k = std::sqrt(k2);
                    cd ux=s.f[0][id], uy=s.f[1][id], uz=s.f[2][id];
                    cd bx=s.f[3][id], by=s.f[4][id], bz=s.f[5][id];
                    double u2 = std::norm(ux)+std::norm(uy)+std::norm(uz);
                    double b2 = std::norm(bx)+std::norm(by)+std::norm(bz);
                    Ek += 0.5 * u2 * invM2;
                    Eb += 0.5 * b2 * invM2;
                    dk += cfg.nu * k2 * u2 * invM2;
                    db += cfg.eta * k2 * b2 * invM2;
                    j2sum += k2 * b2 * invM2;
                    kinv_eb += (0.5 * b2 * invM2) / k;

                    // div B
                    double divb = std::abs(kx*bx + ky*by + kz*bz) / M;
                    if (divb > divb_max) divb_max = divb;

                    // A = i k x b / k2 (Coulomb gauge), H_m = Re(A . B*)
                    cd I(0,1);
                    cd ax = I*(ky*bz - kz*by)/k2;
                    cd ay = I*(kz*bx - kx*bz)/k2;
                    cd az = I*(kx*by - ky*bx)/k2;
                    Hm += (ax*std::conj(bx) + ay*std::conj(by) + az*std::conj(bz)).real() * invM2;

                    // H_g = u.b + 0.5 * d_i * u.omega
                    cd wx = I*(ky*uz - kz*uy);
                    cd wy = I*(kz*ux - kx*uz);
                    cd wz = I*(kx*uy - ky*ux);
                    double ub = (ux*std::conj(bx) + uy*std::conj(by) + uz*std::conj(bz)).real();
                    double uw = (ux*std::conj(wx) + uy*std::conj(wy) + uz*std::conj(wz)).real();
                    Hg += (ub + 0.5 * cfg.d_i * uw) * invM2;
                }
            }
        }
        // spectra (serial reduction for simplicity)
        if (spec_k && spec_b) {
            for (int ix = 0; ix < nx; ++ix) {
                double kx = kx_arr[ix];
                for (int iy = 0; iy < ny; ++iy) {
                    double ky = ky_arr[iy];
                    for (int iz = 0; iz < nz; ++iz) {
                        double kz = kz_arr[iz];
                        double k = std::sqrt(kx*kx + ky*ky + kz*kz);
                        int bin = static_cast<int>(std::llround(k));
                        if (bin >= 0 && bin < nbins) {
                            size_t id = idx(ix, iy, iz);
                            double u2 = std::norm(s.f[0][id])+std::norm(s.f[1][id])+std::norm(s.f[2][id]);
                            double b2 = std::norm(s.f[3][id])+std::norm(s.f[4][id])+std::norm(s.f[5][id]);
                            (*spec_k)[bin] += 0.5 * u2 * invM2;
                            (*spec_b)[bin] += 0.5 * b2 * invM2;
                        }
                    }
                }
            }
            double best = -1; int bk = 0;
            for (int b = 1; b < nbins; ++b) {
                if ((*spec_b)[b] > best) { best = (*spec_b)[b]; bk = b; }
            }
            d.k_peak_B = bk;
        }
        // Physical-space max speed for CFL sanity
        double umax = 0.0, bmax = 0.0;
        for (int c = 0; c < 6; ++c) {
            ub_phys[c] = s.f[c];
            do_fft(ub_phys[c], true);
        }
        for (size_t i = 0; i < M; ++i) {
            double um = std::sqrt(sqr(ub_phys[0][i].real())+sqr(ub_phys[1][i].real())+sqr(ub_phys[2][i].real()));
            double bm = std::sqrt(sqr(ub_phys[3][i].real())+sqr(ub_phys[4][i].real())+sqr(ub_phys[5][i].real()));
            if (um > umax) umax = um;
            if (bm > bmax) bmax = bm;
        }

        d.E_k = Ek; d.E_b = Eb; d.E_tot = Ek + Eb;
        d.H_m = Hm; d.H_g = Hg; d.diss_k = dk; d.diss_b = db;
        d.u_rms = std::sqrt(2.0 * Ek);
        d.b_rms = std::sqrt(2.0 * Eb);
        d.J_rms = std::sqrt(j2sum);
        d.divB_max = divb_max;
        d.ell_corr = (Eb > 0) ? (kinv_eb / Eb) : 0.0; // magnetic integral scale <k^-1>
        d.ell_J = (j2sum > 0) ? std::sqrt(2.0 * Eb / j2sum) : 0.0; // b_rms / J_rms (current-sheet scale!)
        d.max_speed = umax;
        d.max_u_plus_whistler = umax + cfg.d_i * k_dealias * bmax;
        return d;
    }

    void save_frame(std::ofstream& ofs, const State& s) {
        // Output float32 row-major: [ux,uy,uz, Bx,By,Bz, Jx,Jy,Jz] (+ Az if dim==2)
        // where B includes guide field B0*zhat!
        #pragma omp parallel for collapse(2) schedule(static)
        for (int ix = 0; ix < nx; ++ix) {
            for (int iy = 0; iy < ny; ++iy) {
                double kx = kx_arr[ix], ky = ky_arr[iy];
                for (int iz = 0; iz < nz; ++iz) {
                    double kz = kz_arr[iz];
                    size_t id = idx(ix, iy, iz);
                    cd bx=s.f[3][id], by=s.f[4][id], bz=s.f[5][id];
                    ub_phys[0][id] = s.f[0][id];
                    ub_phys[1][id] = s.f[1][id];
                    ub_phys[2][id] = s.f[2][id];
                    ub_phys[3][id] = bx;
                    ub_phys[4][id] = by;
                    ub_phys[5][id] = bz;
                    cd I(0,1);
                    wj_phys[0][id] = I * (ky*bz - kz*by);
                    wj_phys[1][id] = I * (kz*bx - kx*bz);
                    wj_phys[2][id] = I * (kx*by - ky*bx);
                    if (cfg.dim == 2) {
                        double k2 = kx*kx + ky*ky;
                        wj_phys[3][id] = (k2 > 0) ? (I * (kx*by - ky*bx) / k2) : cd(0,0); // Az
                    }
                }
            }
        }
        int n_extra = (cfg.dim == 2) ? 4 : 3;
        for (int c = 0; c < 6; ++c) do_fft(ub_phys[c], true);
        for (int c = 0; c < n_extra; ++c) do_fft(wj_phys[c], true);

        int ncomp = (cfg.dim == 2) ? 10 : 9;
        std::vector<float> buf(M * ncomp);
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < M; ++i) {
            float* p = &buf[i * ncomp];
            p[0] = static_cast<float>(ub_phys[0][i].real());
            p[1] = static_cast<float>(ub_phys[1][i].real());
            p[2] = static_cast<float>(ub_phys[2][i].real());
            p[3] = static_cast<float>(ub_phys[3][i].real());
            p[4] = static_cast<float>(ub_phys[4][i].real());
            p[5] = static_cast<float>(ub_phys[5][i].real() + cfg.B0);
            p[6] = static_cast<float>(wj_phys[0][i].real());
            p[7] = static_cast<float>(wj_phys[1][i].real());
            p[8] = static_cast<float>(wj_phys[2][i].real());
            if (cfg.dim == 2) p[9] = static_cast<float>(wj_phys[3][i].real());
        }
        ofs.write(reinterpret_cast<const char*>(buf.data()), buf.size() * sizeof(float));
    }

    void init_turbulence(State& s) {
        std::mt19937_64 rng(cfg.seed);
        std::uniform_real_distribution<double> u01(0.0, 1.0);
        std::normal_distribution<double> g01(0.0, 1.0);

        for (int ix = 0; ix < nx; ++ix) {
            double kx = kx_arr[ix];
            for (int iy = 0; iy < ny; ++iy) {
                double ky = ky_arr[iy];
                for (int iz = 0; iz < nz; ++iz) {
                    double kz = kz_arr[iz];
                    double k = std::sqrt(kx*kx + ky*ky + kz*kz);
                    if (k < cfg.k_init_min - 1e-9 || k > cfg.k_init_max + 1e-9) continue;
                    size_t id = idx(ix, iy, iz);
                    // Random complex vector; will be Leray projected and reality-enforced
                    double amp = 1.0 / (k * (cfg.dim == 2 ? std::sqrt(k) : k));
                    for (int c = 0; c < 6; ++c) {
                        double ph = 2.0 * PI * u01(rng);
                        double mag = amp * std::abs(g01(rng));
                        s.f[c][id] = std::polar(mag, ph);
                    }
                }
            }
        }
        // Make strictly real, divergence-free, zero-mean
        enforce_reality(s);
        project_and_dealias(s);

        // Normalize u_rms and b_rms to cfg.db_rms, optionally enforce cross-helicity
        double invM2 = 1.0 / (static_cast<double>(M) * M);
        double u2=0, b2=0;
        for (size_t i = 0; i < M; ++i) {
            u2 += (std::norm(s.f[0][i])+std::norm(s.f[1][i])+std::norm(s.f[2][i])) * invM2;
            b2 += (std::norm(s.f[3][i])+std::norm(s.f[4][i])+std::norm(s.f[5][i])) * invM2;
        }
        double target_u = (cfg.du_rms >= 0.0) ? cfg.du_rms : cfg.db_rms;
        double su = target_u / std::sqrt(u2);
        double sb = cfg.db_rms / std::sqrt(b2);
        double c_h = cfg.cross_hel;
        if (std::abs(c_h) > 0.0) {
            // Mix u = sqrt(1-c^2) u + c b (approximately adjusts cross-helicity)
            for (size_t i = 0; i < M; ++i) {
                for (int c = 0; c < 3; ++c) {
                    cd ui = s.f[c][i] * su;
                    cd bi = s.f[c+3][i] * sb;
                    s.f[c][i] = std::sqrt(1.0 - c_h*c_h)*ui + c_h*bi;
                    s.f[c+3][i] = bi;
                }
            }
            u2 = 0;
            for (size_t i = 0; i < M; ++i)
                u2 += (std::norm(s.f[0][i])+std::norm(s.f[1][i])+std::norm(s.f[2][i])) * invM2;
            su = target_u / std::sqrt(u2);
            for (size_t i = 0; i < M; ++i)
                for (int c = 0; c < 3; ++c) s.f[c][i] *= su;
        } else {
            for (size_t i = 0; i < M; ++i) {
                for (int c = 0; c < 3; ++c) s.f[c][i] *= su;
                for (int c = 3; c < 6; ++c) s.f[c][i] *= sb;
            }
        }
    }

    void init_wave(State& s) {
        // Exact single helical linear eigenmode of Hall-MHD with B0*zhat
        double kx = cfg.wave_kx, ky = cfg.wave_ky, kz = cfg.wave_kz;
        double k2 = kx*kx + ky*ky + kz*kz;
        double k = std::sqrt(k2);
        int sig = cfg.wave_pol;
        double khx = kx/k, khy = ky/k, khz = kz/k;
        double e1x, e1y, e1z;
        if (std::abs(khx) < 0.9) { e1x=0; e1y=khz; e1z=-khy; }
        else { e1x=-khz; e1y=0; e1z=khx; }
        double n1 = 1.0 / std::sqrt(e1x*e1x + e1y*e1y + e1z*e1z);
        e1x*=n1; e1y*=n1; e1z*=n1;
        double e2x = khy*e1z - khz*e1y;
        double e2y = khz*e1x - khx*e1z;
        double e2z = khx*e1y - khy*e1x;
        // Exact right-hand/left-hand eigenfrequency:
        // -omega^2 + sig*di*B0*k*kz*omega + kz^2*B0^2 = 0
        double term = 0.5 * sig * cfg.d_i * cfg.B0 * k * kz;
        double omega = term + std::sqrt(term*term + sqr(kz * cfg.B0));
        // From -i*omega*u = i*kz*B0*b => u = -(kz*B0/omega)*b
        double ratio = -(kz * cfg.B0) / omega;
        double amp = cfg.db_rms; // small linear wave amplitude
        // Put mode at (kx,ky,kz) and conjugate at (-kx,-ky,-kz)
        int ix = (cfg.wave_kx + nx) % nx;
        int iy = (cfg.wave_ky + ny) % ny;
        int iz = (cfg.wave_kz + nz) % nz;
        int ixm = (-cfg.wave_kx + nx) % nx;
        int iym = (-cfg.wave_ky + ny) % ny;
        int izm = (-cfg.wave_kz + nz) % nz;
        cd hx = cd(e1x, sig*e2x) * (amp * M * 0.5);
        cd hy = cd(e1y, sig*e2y) * (amp * M * 0.5);
        cd hz = cd(e1z, sig*e2z) * (amp * M * 0.5);
        size_t id = idx(ix, iy, iz), idm = idx(ixm, iym, izm);
        s.f[3][id]=hx; s.f[4][id]=hy; s.f[5][id]=hz;
        s.f[0][id]=ratio*hx; s.f[1][id]=ratio*hy; s.f[2][id]=ratio*hz;
        s.f[3][idm]=std::conj(hx); s.f[4][idm]=std::conj(hy); s.f[5][idm]=std::conj(hz);
        s.f[0][idm]=ratio*std::conj(hx); s.f[1][idm]=ratio*std::conj(hy); s.f[2][idm]=ratio*std::conj(hz);
        std::cout << "# Exact Hall-MHD wave omega = " << std::setprecision(12) << omega
                  << " period = " << 2*PI/omega << " u/b ratio = " << ratio << "\n";
    }
};

static void print_usage() {
    std::cerr << "Usage: hall_mhd [--dim 2|3] [--N 128] [--di 0.08] [--nu 2e-3] [--eta 2e-3]\n"
                 "                [--B0 1.0] [--dt 0.005] [--t_end 8.0] [--t_save_start 2.0] [--t_save_dt 0.05]\n"
                 "                [--db 0.30] [--du -1] [--kmin 1] [--kmax 3] [--cross_hel 0] [--seed 42]\n"
                 "                [--mode turb|wave|ideal_test] [--wave_k kx,ky,kz] [--wave_pol 1|-1]\n"
                 "                [--outdir .] [--no_frames]\n";
}

int main(int argc, char** argv) {
    Config cfg;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto next = [&]() -> std::string {
            if (i + 1 >= argc) { print_usage(); std::exit(1); }
            return argv[++i];
        };
        if (a == "--dim") cfg.dim = std::stoi(next());
        else if (a == "--N") cfg.N = std::stoi(next());
        else if (a == "--di") cfg.d_i = std::stod(next());
        else if (a == "--nu") cfg.nu = std::stod(next());
        else if (a == "--eta") cfg.eta = std::stod(next());
        else if (a == "--B0") cfg.B0 = std::stod(next());
        else if (a == "--dt") cfg.dt = std::stod(next());
        else if (a == "--t_end") cfg.t_end = std::stod(next());
        else if (a == "--t_save_start") cfg.t_save_start = std::stod(next());
        else if (a == "--t_save_dt") cfg.t_save_dt = std::stod(next());
        else if (a == "--db") cfg.db_rms = std::stod(next());
        else if (a == "--du") cfg.du_rms = std::stod(next());
        else if (a == "--kmin") cfg.k_init_min = std::stod(next());
        else if (a == "--kmax") cfg.k_init_max = std::stod(next());
        else if (a == "--cross_hel") cfg.cross_hel = std::stod(next());
        else if (a == "--seed") cfg.seed = std::stoi(next());
        else if (a == "--mode") cfg.mode = next();
        else if (a == "--outdir") cfg.outdir = next();
        else if (a == "--no_frames") cfg.save_frames = false;
        else if (a == "--wave_pol") cfg.wave_pol = std::stoi(next());
        else if (a == "--wave_k") {
            std::string s = next();
            if (std::sscanf(s.c_str(), "%d,%d,%d", &cfg.wave_kx, &cfg.wave_ky, &cfg.wave_kz) != 3) {
                std::cerr << "Invalid --wave_k\n"; return 1;
            }
        } else { print_usage(); return 1; }
    }

    if (cfg.dim != 2 && cfg.dim != 3) { std::cerr << "dim must be 2 or 3\n"; return 1; }
    std::string mkcmd = "mkdir -p \"" + cfg.outdir + "\"";
    if (std::system(mkcmd.c_str()) != 0) std::cerr << "Warning: mkdir failed\n";

    Solver sol(cfg);
    State y(sol.M), k1(sol.M), k2(sol.M), k3(sol.M), k4(sol.M), tmp(sol.M), ehy(sol.M);

    if (cfg.mode == "wave") sol.init_wave(y);
    else sol.init_turbulence(y);

    std::ofstream diag_f(cfg.outdir + "/diag.csv");
    diag_f << "t,E_k,E_b,E_tot,H_m,H_g,diss_k,diss_b,cum_diss,E_bal_err,u_rms,b_rms,J_rms,divB_max,ell_corr,ell_J,k_peak_B,max_u_wh\n";
    diag_f << std::setprecision(10);

    std::ofstream spec_f(cfg.outdir + "/spectra.csv");
    spec_f << "t,k,E_k,E_b\n";
    spec_f << std::setprecision(8);

    std::ofstream frames_f;
    if (cfg.save_frames) {
        frames_f.open(cfg.outdir + "/frames.bin", std::ios::binary);
        if (!frames_f) { std::cerr << "Cannot open frames.bin\n"; return 1; }
    }

    int n_steps = static_cast<int>(std::llround(cfg.t_end / cfg.dt));
    int diag_every = std::max(1, static_cast<int>(std::llround(cfg.t_save_dt / cfg.dt)));
    double cum_diss = 0.0;
    double prev_diss = 0.0;
    double E0 = 0.0;
    int n_frames = 0;
    double next_save_t = cfg.t_save_start;
    double t_frame_actual = 0.0, t_frame_first = -1.0;

    std::vector<double> sk, sb;
    double t_start_wall = 0.0;
    #ifdef _OPENMP
    t_start_wall = omp_get_wtime();
    #endif

    // Store initial wave mode for phase verification if mode=="wave"
    cd w0_bx(0,0);
    int wix = (cfg.wave_kx + sol.nx) % sol.nx;
    int wiy = (cfg.wave_ky + sol.ny) % sol.ny;
    int wiz = (cfg.wave_kz + sol.nz) % sol.nz;
    if (cfg.mode == "wave") w0_bx = y.f[3][sol.idx(wix, wiy, wiz)];

    for (int step = 0; step <= n_steps; ++step) {
        double t = step * cfg.dt;
        bool need_save = cfg.save_frames && (t + 1e-12 >= next_save_t) && (t <= cfg.t_end + 1e-12);
        bool need_diag = (step == 0) || (step == n_steps) || (step % diag_every == 0) || need_save;

        if (need_diag) {
            bool want_spec = (step == 0) || (step == n_steps) || (step % (diag_every * cfg.save_spec_every) == 0);
            auto d = sol.compute_diag(y, want_spec ? &sk : nullptr, want_spec ? &sb : nullptr);
            if (step == 0) { E0 = d.E_tot; prev_diss = d.diss_k + d.diss_b; }
            double err = (E0 > 0) ? ((d.E_tot + cum_diss - E0) / E0) : 0.0;
            diag_f << t << "," << d.E_k << "," << d.E_b << "," << d.E_tot << ","
                   << d.H_m << "," << d.H_g << "," << d.diss_k << "," << d.diss_b << ","
                   << cum_diss << "," << err << "," << d.u_rms << "," << d.b_rms << ","
                   << d.J_rms << "," << d.divB_max << "," << d.ell_corr << "," << d.ell_J << ","
                   << d.k_peak_B << "," << d.max_u_plus_whistler << "\n";
            if (want_spec) {
                for (size_t b = 1; b < sk.size(); ++b) {
                    spec_f << t << "," << b << "," << sk[b] << "," << sb[b] << "\n";
                }
            }
            if (!std::isfinite(d.E_tot) || d.E_tot > 100.0 * E0) {
                std::cerr << "ERROR: Blow-up at t=" << t << " E_tot=" << d.E_tot << "\n";
                return 2;
            }
            if (step == 0 || step == n_steps || step % (diag_every * 20) == 0) {
                std::cout << "t=" << std::fixed << std::setprecision(3) << t
                          << " Ek=" << std::setprecision(5) << d.E_k
                          << " Eb=" << d.E_b
                          << " brms=" << d.b_rms
                          << " Jrms=" << d.J_rms
                          << " ellJ=" << d.ell_J
                          << " Eerr=" << std::scientific << std::setprecision(2) << err
                          << " divB=" << d.divB_max << std::defaultfloat << "\n";
            }
        }

        if (need_save) {
            sol.save_frame(frames_f, y);
            if (t_frame_first < 0.0) t_frame_first = t;
            t_frame_actual = t;
            ++n_frames;
            next_save_t += cfg.t_save_dt;
        }

        if (step < n_steps) {
            // Trapezoidal cumulative dissipation estimate (using step diagnostics when available)
            sol.step_ifrk4(y, k1, k2, k3, k4, tmp, ehy, cfg.dt);
            // Update dissipation accurately on every step only if ideal_test or small N, else at diag steps
            if (cfg.nu > 0 || cfg.eta > 0) {
                if ((step + 1) % diag_every == 0 || (step + 1) == n_steps) {
                    auto dn = sol.compute_diag(y);
                    double curr_diss = dn.diss_k + dn.diss_b;
                    int dstep = ((step + 1) % diag_every == 0) ? diag_every : ((step + 1) % diag_every);
                    cum_diss += 0.5 * (prev_diss + curr_diss) * (dstep * cfg.dt);
                    prev_diss = curr_diss;
                }
            }
        }
    }

    if (cfg.mode == "wave") {
        cd wf = y.f[3][sol.idx(wix, wiy, wiz)];
        double rel_amp = std::abs(wf) / std::abs(w0_bx);
        double dphi = std::arg(wf / w0_bx);
        double kx=cfg.wave_kx, ky=cfg.wave_ky, kz=cfg.wave_kz;
        double k = std::sqrt(kx*kx + ky*ky + kz*kz);
        double term = 0.5 * cfg.wave_pol * cfg.d_i * cfg.B0 * k * kz;
        double omega_exact = term + std::sqrt(term*term + sqr(kz * cfg.B0));
        double expected_phase = std::remainder(-omega_exact * cfg.t_end, 2.0 * PI);
        double phase_err = std::remainder(dphi - expected_phase, 2.0 * PI);
        std::cout << "# WAVE CHECK: |b(T)|/|b(0)| = " << std::setprecision(12) << rel_amp
                  << " phase_err = " << phase_err << " rad (omega_exact=" << omega_exact << ")\n";
    }

    double wall = 0.0;
    #ifdef _OPENMP
    wall = omp_get_wtime() - t_start_wall;
    #endif

    // Write meta.txt
    double dt_frame_eff = (n_frames > 1) ? ((t_frame_actual - t_frame_first) / (n_frames - 1)) : cfg.t_save_dt;
    std::ofstream meta(cfg.outdir + "/meta.txt");
    meta << "dim " << cfg.dim << "\n"
         << "nx " << sol.nx << "\n"
         << "ny " << sol.ny << "\n"
         << "nz " << sol.nz << "\n"
         << "ncomp " << ((cfg.dim == 2) ? 10 : 9) << "\n"
         << "n_frames " << n_frames << "\n"
         << "t_start " << std::setprecision(12) << (n_frames > 0 ? t_frame_first : 0.0) << "\n"
         << "t_end " << (n_frames > 0 ? t_frame_actual : cfg.t_end) << "\n"
         << "dt_frame " << dt_frame_eff << "\n"
         << "d_i " << cfg.d_i << "\n"
         << "nu " << cfg.nu << "\n"
         << "eta " << cfg.eta << "\n"
         << "B0 " << cfg.B0 << "\n"
         << "db_rms " << cfg.db_rms << "\n"
         << "seed " << cfg.seed << "\n"
         << "wall_s " << wall << "\n";
    std::cout << "DONE frames=" << n_frames << " dt_frame=" << dt_frame_eff
              << " wall=" << std::setprecision(2) << wall << "s\n";
    return 0;
}
