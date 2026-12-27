// 2D3V Relativistic Electromagnetic PIC code with exact per-particle Ohm's-law
// work decomposition (PC-007135: Can non-ideal electric fields alone inject
// electrons in low-beta reconnection?).
//
// Adapted from submission/PC-004845/pic2d.cpp (Yee + relativistic Boris +
// Villasenor-Buneman exact charge-conserving current deposition).
// Units: c = 1, m_e = 1, e = 1, eps0 = 1, mu0 = 1, n0 = 1, d_e = 1, w_pe0 = 1.
// In these units, exact SI generalized Ohm's law reads identically:
//   E_id   = -u x B,   u = (m_i n_i u_i + m_e n_e u_e) / (m_i n_i + m_e n_e)
//   E_ni   = E + u x B   (so E = E_id + E_ni)
//   E_nie  = E + u_e x B (electron-frame non-ideal: pressure + inertia)
//   E_hall = (u - u_e) x B = E_ni - E_nie
//   E_par  = (E . b) b,  E_perp = E - E_par  (note E_id . b = E_hall . b = 0)
//
// Per-particle work uses the exact relativistic Boris effective velocity
//   v_eff1 = (u^- + u_m)/(gamma^- + gamma_m), v_eff2 = (u_p + u^+)/(gamma_p + gamma^+)
//   v_eff  = 0.5 * (v_eff1 + v_eff2)
// so that q dt E . v_eff = m (gamma^+ - gamma^-) to machine precision (~1e-15)!
//
// Compile: g++ -O3 -std=c++17 -fopenmp -march=native pic2d_inj.cpp -o pic2d_inj

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <omp.h>
#include <random>
#include <string>
#include <sys/stat.h>
#include <vector>

static constexpr double PI = 3.14159265358979323846;
static constexpr int N_THR = 14;
static constexpr double THR_TE[N_THR] = {3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 12.0, 14.0, 15.0, 16.0, 18.0, 20.0, 25.0, 30.0};

struct Config {
    std::string eq = "ff";          // ff (force-free) | harris
    std::string outdir = "out";
    double mi = 25.0;               // m_i / m_e
    double wpe_wce = 1.0;           // w_pe0 / w_ce0 -> B0 = 1 / wpe_wce
    double bg_ratio = 0.2;          // B_g / B0
    double beta_e = 0.04;           // upstream electron beta_e = 2 n0 Te / B0^2
    double ti_te = 1.0;             // T_i / T_e
    double nb = 0.2;                // Harris background density ratio
    double Lx_di = 32.0;
    double Lz_di = 16.0;
    double delta_di = 1.0;          // half-thickness in d_i (matches 2404.08807)
    double dx = 0.5;                // in d_e
    double cfl = 0.85;
    double t_end_ci = 40.0;
    double snap_dt_ci = 5.0;
    int ppc = 50;
    double psi0_fac = 0.08;
    int smooth_passes = 2;          // current smoothing
    int mom_smooth = 2;             // smoothing of nodal u, u_e used in E_id = -u x B
    int mom_every = 1;              // steps between updating nodal u, u_e
    int diag_every = 50;
    int n_tracers = 80000;          // tracked electrons (uniform stride)
    int double_sheet = 0;           // 0 = single sheet with walls, 1 = not used
    uint64_t seed = 42;
};

static double get_arg(int& i, int argc, char** argv) {
    if (i + 1 >= argc) { std::cerr << "Missing value for " << argv[i] << "\n"; exit(1); }
    return std::atof(argv[++i]);
}
static std::string get_sarg(int& i, int argc, char** argv) {
    if (i + 1 >= argc) { std::cerr << "Missing value for " << argv[i] << "\n"; exit(1); }
    return std::string(argv[++i]);
}

Config parse_args(int argc, char** argv) {
    Config c;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--eq") c.eq = get_sarg(i, argc, argv);
        else if (a == "--outdir") c.outdir = get_sarg(i, argc, argv);
        else if (a == "--mi") c.mi = get_arg(i, argc, argv);
        else if (a == "--wpe_wce") c.wpe_wce = get_arg(i, argc, argv);
        else if (a == "--bg") c.bg_ratio = get_arg(i, argc, argv);
        else if (a == "--beta_e") c.beta_e = get_arg(i, argc, argv);
        else if (a == "--ti_te") c.ti_te = get_arg(i, argc, argv);
        else if (a == "--nb") c.nb = get_arg(i, argc, argv);
        else if (a == "--Lx_di") c.Lx_di = get_arg(i, argc, argv);
        else if (a == "--Lz_di") c.Lz_di = get_arg(i, argc, argv);
        else if (a == "--delta_di") c.delta_di = get_arg(i, argc, argv);
        else if (a == "--dx") c.dx = get_arg(i, argc, argv);
        else if (a == "--cfl") c.cfl = get_arg(i, argc, argv);
        else if (a == "--t_end") c.t_end_ci = get_arg(i, argc, argv);
        else if (a == "--snap_dt") c.snap_dt_ci = get_arg(i, argc, argv);
        else if (a == "--ppc") c.ppc = (int)get_arg(i, argc, argv);
        else if (a == "--psi0") c.psi0_fac = get_arg(i, argc, argv);
        else if (a == "--smooth") c.smooth_passes = (int)get_arg(i, argc, argv);
        else if (a == "--mom_smooth") c.mom_smooth = (int)get_arg(i, argc, argv);
        else if (a == "--mom_every") c.mom_every = (int)get_arg(i, argc, argv);
        else if (a == "--diag_every") c.diag_every = (int)get_arg(i, argc, argv);
        else if (a == "--n_tracers") c.n_tracers = (int)get_arg(i, argc, argv);
        else if (a == "--seed") c.seed = (uint64_t)std::strtoull(get_sarg(i, argc, argv).c_str(), nullptr, 10);
        else { std::cerr << "Unknown arg: " << a << "\n"; exit(1); }
    }
    return c;
}

struct Particles {
    std::vector<double> x, z, ux, uy, uz, w;
    double q = -1.0, m = 1.0;
    size_t size() const { return x.size(); }
};

struct TracerState {
    std::vector<size_t> pid;
    std::vector<uint8_t> is_up; // 1 if |z0 - zc| > 1.5*delta
    std::vector<double> eps0, z0, x0;
    // Cumulative work up to current time
    std::vector<double> Wid, Wni, Wnie, Whall, Wpar, Wperp, Wni_perp, eps_max;
    // Frozen record at first crossing of each threshold THR_TE[k] * Te0
    std::vector<uint8_t> hit;   // size Ntr * N_THR
    std::vector<double> h_Wid, h_Wni, h_Wnie, h_Whall, h_Wpar, h_Wperp, h_Wni_perp, h_t, h_eps;
    size_t size() const { return pid.size(); }
    void init(size_t n) {
        pid.resize(n); is_up.assign(n, 0);
        eps0.assign(n, 0); z0.assign(n, 0); x0.assign(n, 0);
        Wid.assign(n, 0); Wni.assign(n, 0); Wnie.assign(n, 0); Whall.assign(n, 0);
        Wpar.assign(n, 0); Wperp.assign(n, 0); Wni_perp.assign(n, 0); eps_max.assign(n, 0);
        hit.assign(n * N_THR, 0);
        h_Wid.assign(n * N_THR, 0); h_Wni.assign(n * N_THR, 0);
        h_Wnie.assign(n * N_THR, 0); h_Whall.assign(n * N_THR, 0);
        h_Wpar.assign(n * N_THR, 0); h_Wperp.assign(n * N_THR, 0);
        h_Wni_perp.assign(n * N_THR, 0); h_t.assign(n * N_THR, 0); h_eps.assign(n * N_THR, 0);
    }
};

struct Grid {
    int nx, nz, nz1;
    double dx, dz, Lx, Lz;
    std::vector<double> Ex, Ey, Ez, Bx, By, Bz;
    std::vector<double> Jx, Jy, Jz, tmp, rho;
    // Nodal bulk velocities (center-of-mass u and electron u_e) & densities
    std::vector<double> ne, ni, uex, uey, uez, ux, uy, uz;

    Grid(int nx_, int nz_, double dx_, double dz_)
        : nx(nx_), nz(nz_), nz1(nz_+1), dx(dx_), dz(dz_), Lx(nx_*dx_), Lz(nz_*dz_),
          Ex(nx_*nz1,0), Ey(nx_*nz1,0), Ez(nx_*nz1,0),
          Bx(nx_*nz1,0), By(nx_*nz1,0), Bz(nx_*nz1,0),
          Jx(nx_*nz1,0), Jy(nx_*nz1,0), Jz(nx_*nz1,0), tmp(nx_*nz1,0), rho(nx_*nz1,0),
          ne(nx_*nz1,0), ni(nx_*nz1,0),
          uex(nx_*nz1,0), uey(nx_*nz1,0), uez(nx_*nz1,0),
          ux(nx_*nz1,0), uy(nx_*nz1,0), uz(nx_*nz1,0) {}
};

static inline void deposit_subseg(
    std::vector<double>& Jx, std::vector<double>& Jy, std::vector<double>& Jz,
    int nx, int nz1, double inv_dx, double inv_dz, double inv_dt,
    int i, int j, double u0, double w0, double u1, double w1,
    double q, double vy, double frac)
{
    int ip1 = (i + 1 == nx) ? 0 : i + 1;
    double du = u1 - u0, dw = w1 - w0;
    double ubar = 0.5 * (u0 + u1), wbar = 0.5 * (w0 + w1);
    double cx = q * inv_dt * inv_dz, cz = q * inv_dt * inv_dx, cy = q * vy * frac * inv_dx * inv_dz;
    Jx[i * nz1 + j]       += cx * du * (1.0 - wbar);
    Jx[i * nz1 + j + 1]   += cx * du * wbar;
    Jz[i * nz1 + j]       += cz * dw * (1.0 - ubar);
    Jz[ip1 * nz1 + j]     += cz * dw * ubar;
    Jy[i * nz1 + j]       += cy * (1.0 - ubar) * (1.0 - wbar);
    Jy[ip1 * nz1 + j]     += cy * ubar * (1.0 - wbar);
    Jy[i * nz1 + j + 1]   += cy * (1.0 - ubar) * wbar;
    Jy[ip1 * nz1 + j + 1] += cy * ubar * wbar;
}

static inline void deposit_segment_exact(
    std::vector<double>& Jx, std::vector<double>& Jy, std::vector<double>& Jz,
    int nx, int nz, int nz1, double dx, double dz, double inv_dx, double inv_dz, double inv_dt,
    double x0, double z0, double x1, double z1, double q, double vy, double total_frac)
{
    (void)dx; (void)dz;
    double rx0 = x0 * inv_dx, rx1 = x1 * inv_dx, rz0 = z0 * inv_dz, rz1 = z1 * inv_dz;
    int ci0 = (int)std::floor(rx0), ci1 = (int)std::floor(rx1);
    int cj0 = (int)std::floor(rz0), cj1 = (int)std::floor(rz1);
    if (ci0 == ci1 && cj0 == cj1) {
        int wi = ci0 % nx; if (wi < 0) wi += nx;
        int cj = std::max(0, std::min(nz - 1, cj0));
        double u0 = std::max(0.0, std::min(1.0, rx0 - ci0)), u1 = std::max(0.0, std::min(1.0, rx1 - ci0));
        double w0 = std::max(0.0, std::min(1.0, rz0 - cj0)), w1 = std::max(0.0, std::min(1.0, rz1 - cj0));
        deposit_subseg(Jx, Jy, Jz, nx, nz1, inv_dx, inv_dz, inv_dt, wi, cj, u0, w0, u1, w1, q, vy, total_frac);
        return;
    }
    double ts[8]; int nt = 0; ts[nt++] = 0.0;
    double d_rx = rx1 - rx0, d_rz = rz1 - rz0;
    if (std::fabs(d_rx) > 1e-14) {
        int cmin = (int)std::floor(std::min(rx0, rx1)), cmax = (int)std::floor(std::max(rx0, rx1));
        for (int k = cmin + 1; k <= cmax; ++k) {
            double t = (k - rx0) / d_rx;
            if (t > 1e-12 && t < 1.0 - 1e-12 && nt < 7) ts[nt++] = t;
        }
    }
    if (std::fabs(d_rz) > 1e-14) {
        int cmin = (int)std::floor(std::min(rz0, rz1)), cmax = (int)std::floor(std::max(rz0, rz1));
        for (int k = cmin + 1; k <= cmax; ++k) {
            double t = (k - rz0) / d_rz;
            if (t > 1e-12 && t < 1.0 - 1e-12 && nt < 7) ts[nt++] = t;
        }
    }
    ts[nt++] = 1.0;
    for (int a = 1; a < nt; ++a) { double v = ts[a]; int b = a - 1; while (b >= 0 && ts[b] > v) { ts[b+1] = ts[b]; --b; } ts[b+1] = v; }
    for (int s = 0; s < nt - 1; ++s) {
        double ta = ts[s], tb = ts[s + 1], dt_frac = tb - ta;
        if (dt_frac <= 1e-14) continue;
        double ax = rx0 + ta*d_rx, bx = rx0 + tb*d_rx, az = rz0 + ta*d_rz, bz = rz0 + tb*d_rz;
        int ci = (int)std::floor(0.5*(ax+bx)), cj = (int)std::floor(0.5*(az+bz));
        double u0 = std::max(0.0, std::min(1.0, ax - ci)), u1 = std::max(0.0, std::min(1.0, bx - ci));
        double w0 = std::max(0.0, std::min(1.0, az - cj)), w1 = std::max(0.0, std::min(1.0, bz - cj));
        int wi = ci % nx; if (wi < 0) wi += nx;
        cj = std::max(0, std::min(nz - 1, cj));
        deposit_subseg(Jx, Jy, Jz, nx, nz1, inv_dx, inv_dz, inv_dt, wi, cj, u0, w0, u1, w1, q, vy, total_frac * dt_frac);
    }
}

static inline double interp_stag(
    const std::vector<double>& F, int nx, int nz, int nz1,
    double sx, double sz, bool half_x, bool half_z, bool odd_z)
{
    double fx = half_x ? (sx - 0.5) : sx;
    double fz = half_z ? (sz - 0.5) : sz;
    int i0 = (int)std::floor(fx); double ax = fx - i0;
    int iw0 = i0 % nx; if (iw0 < 0) iw0 += nx;
    int iw1 = (iw0 + 1 == nx) ? 0 : iw0 + 1;
    int j0 = (int)std::floor(fz); double az = fz - j0;
    int j1 = j0 + 1;
    auto sample = [&](int iw, int j) -> double {
        if (half_z) {
            if (j < 0) return odd_z ? -F[iw*nz1 + (-j-1)] : F[iw*nz1 + (-j-1)];
            if (j >= nz) return odd_z ? -F[iw*nz1 + (2*nz-1-j)] : F[iw*nz1 + (2*nz-1-j)];
            return F[iw*nz1 + j];
        } else {
            if (j < 0) return odd_z ? -F[iw*nz1 + (-j)] : F[iw*nz1 + (-j)];
            if (j > nz) return odd_z ? -F[iw*nz1 + (2*nz-j)] : F[iw*nz1 + (2*nz-j)];
            return F[iw*nz1 + j];
        }
    };
    return (1-ax)*(1-az)*sample(iw0,j0) + ax*(1-az)*sample(iw1,j0)
         + (1-ax)*az*sample(iw0,j1) + ax*az*sample(iw1,j1);
}

static inline double interp_node(const std::vector<double>& F, int nx, int nz, int nz1, double sx, double sz) {
    int i0 = (int)std::floor(sx); double ax = sx - i0;
    i0 %= nx; if (i0 < 0) i0 += nx;
    int i1 = (i0 + 1 == nx) ? 0 : i0 + 1;
    int j0 = (int)std::floor(sz); double az = sz - j0;
    if (j0 < 0) { j0 = 0; az = 0.0; }
    if (j0 >= nz) { j0 = nz - 1; az = 1.0; }
    return (1-ax)*(1-az)*F[i0*nz1+j0] + ax*(1-az)*F[i1*nz1+j0]
         + (1-ax)*az*F[i0*nz1+j0+1] + ax*az*F[i1*nz1+j0+1];
}

void smooth_array(std::vector<double>& F, std::vector<double>& tmp, int nx, int nz, int nz1, bool wall_zero, bool half_z) {
    #pragma omp parallel for schedule(static)
    for (int i = 0; i < nx; ++i) {
        int im = (i == 0) ? nx - 1 : i - 1;
        int ip = (i + 1 == nx) ? 0 : i + 1;
        int jmax = half_z ? nz : nz + 1;
        for (int j = 0; j < jmax; ++j)
            tmp[i*nz1+j] = 0.25*F[im*nz1+j] + 0.5*F[i*nz1+j] + 0.25*F[ip*nz1+j];
    }
    #pragma omp parallel for schedule(static)
    for (int i = 0; i < nx; ++i) {
        int b = i * nz1;
        if (half_z) {
            for (int j = 0; j < nz; ++j) {
                double fm = (j == 0) ? (wall_zero ? -tmp[b] : tmp[b]) : tmp[b+j-1];
                double fp = (j == nz-1) ? (wall_zero ? -tmp[b+nz-1] : tmp[b+nz-1]) : tmp[b+j+1];
                F[b+j] = 0.25*fm + 0.5*tmp[b+j] + 0.25*fp;
            }
        } else {
            for (int j = 0; j <= nz; ++j) {
                if (wall_zero && (j == 0 || j == nz)) { F[b+j] = 0.0; continue; }
                double fm = (j == 0) ? tmp[b+1] : tmp[b+j-1];
                double fp = (j == nz) ? tmp[b+nz-1] : tmp[b+j+1];
                F[b+j] = 0.25*fm + 0.5*tmp[b+j] + 0.25*fp;
            }
        }
    }
}

void finalize_bulk_velocities(const Particles& ele, const Particles& ion, Grid& g, int mom_smooth,
                               const std::vector<std::vector<double>>& buf_e,
                               const std::vector<std::vector<double>>& buf_i) {
    const int nx = g.nx, nz = g.nz, nz1 = g.nz1;
    const size_t M = (size_t)nx * nz1;
    const int nt = omp_get_max_threads();
    const double mi = ion.m, me = ele.m;
    #pragma omp parallel for schedule(static)
    for (size_t k = 0; k < M; ++k) {
        int j = k % nz1;
        double wf = (j == 0 || j == nz) ? 2.0 : 1.0;
        double ne = 0, ex = 0, ey = 0, ez = 0, ni = 0, ix = 0, iy = 0, iz = 0;
        size_t o = 4 * k;
        for (int t = 0; t < nt; ++t) {
            const double* Be = buf_e[t].data();
            const double* Bi = buf_i[t].data();
            ne += Be[o]; ex += Be[o+1]; ey += Be[o+2]; ez += Be[o+3];
            ni += Bi[o]; ix += Bi[o+1]; iy += Bi[o+2]; iz += Bi[o+3];
        }
        ne *= wf; ni *= wf;
        ex *= wf; ey *= wf; ez *= wf;
        ix *= wf; iy *= wf; iz *= wf;
        g.ne[k] = ne; g.ni[k] = ni;
        if (ne > 1e-8) { double inv = 1.0 / ne; g.uex[k] = ex * inv; g.uey[k] = ey * inv; g.uez[k] = ez * inv; }
        else { g.uex[k] = g.uey[k] = g.uez[k] = 0.0; }
        double rho_m = me * ne + mi * ni;
        if (rho_m > 1e-8) {
            double inv = 1.0 / rho_m;
            g.ux[k] = (me * ex + mi * ix) * inv;
            g.uy[k] = (me * ey + mi * iy) * inv;
            g.uz[k] = (me * ez + mi * iz) * inv;
        } else { g.ux[k] = g.uy[k] = g.uz[k] = 0.0; }
    }
    for (int s = 0; s < mom_smooth; ++s) {
        smooth_array(g.uex, g.tmp, nx, nz, nz1, false, false);
        smooth_array(g.uey, g.tmp, nx, nz, nz1, false, false);
        smooth_array(g.uez, g.tmp, nx, nz, nz1, true,  false);
        smooth_array(g.ux,  g.tmp, nx, nz, nz1, false, false);
        smooth_array(g.uy,  g.tmp, nx, nz, nz1, false, false);
        smooth_array(g.uz,  g.tmp, nx, nz, nz1, true,  false);
    }
}

void deposit_bulk_velocities(const Particles& ele, const Particles& ion, Grid& g, int mom_smooth,
                             std::vector<std::vector<double>>& buf_e,
                             std::vector<std::vector<double>>& buf_i) {
    const int nx = g.nx, nz = g.nz, nz1 = g.nz1;
    const size_t M = (size_t)nx * nz1;
    const double inv_dx = 1.0 / g.dx, inv_dz = 1.0 / g.dz, inv_vol = inv_dx * inv_dz;
    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        double* Be = buf_e[tid].data();
        double* Bi = buf_i[tid].data();
        std::fill(Be, Be + 4*M, 0.0);
        std::fill(Bi, Bi + 4*M, 0.0);
        #pragma omp for schedule(static)
        for (size_t p = 0; p < ele.size(); ++p) {
            double sx = ele.x[p]*inv_dx, sz = ele.z[p]*inv_dz;
            int i0 = (int)std::floor(sx); double ax = sx - i0;
            i0 %= nx; if (i0 < 0) i0 += nx;
            int i1 = (i0 + 1 == nx) ? 0 : i0 + 1;
            int j0 = (int)std::floor(sz); double az = sz - j0;
            if (j0 < 0) { j0 = 0; az = 0.0; } if (j0 >= nz) { j0 = nz - 1; az = 1.0; }
            double ig = 1.0 / std::sqrt(1.0 + ele.ux[p]*ele.ux[p] + ele.uy[p]*ele.uy[p] + ele.uz[p]*ele.uz[p]);
            double vx = ele.ux[p]*ig, vy = ele.uy[p]*ig, vz = ele.uz[p]*ig;
            double wt = ele.w[p] * inv_vol;
            double w00 = wt*(1-ax)*(1-az), w10 = wt*ax*(1-az), w01 = wt*(1-ax)*az, w11 = wt*ax*az;
            size_t o00=4*(size_t)(i0*nz1+j0), o10=4*(size_t)(i1*nz1+j0), o01=o00+4, o11=o10+4;
            Be[o00]+=w00; Be[o00+1]+=w00*vx; Be[o00+2]+=w00*vy; Be[o00+3]+=w00*vz;
            Be[o10]+=w10; Be[o10+1]+=w10*vx; Be[o10+2]+=w10*vy; Be[o10+3]+=w10*vz;
            Be[o01]+=w01; Be[o01+1]+=w01*vx; Be[o01+2]+=w01*vy; Be[o01+3]+=w01*vz;
            Be[o11]+=w11; Be[o11+1]+=w11*vx; Be[o11+2]+=w11*vy; Be[o11+3]+=w11*vz;
        }
        #pragma omp for schedule(static)
        for (size_t p = 0; p < ion.size(); ++p) {
            double sx = ion.x[p]*inv_dx, sz = ion.z[p]*inv_dz;
            int i0 = (int)std::floor(sx); double ax = sx - i0;
            i0 %= nx; if (i0 < 0) i0 += nx;
            int i1 = (i0 + 1 == nx) ? 0 : i0 + 1;
            int j0 = (int)std::floor(sz); double az = sz - j0;
            if (j0 < 0) { j0 = 0; az = 0.0; } if (j0 >= nz) { j0 = nz - 1; az = 1.0; }
            double ig = 1.0 / std::sqrt(1.0 + ion.ux[p]*ion.ux[p] + ion.uy[p]*ion.uy[p] + ion.uz[p]*ion.uz[p]);
            double vx = ion.ux[p]*ig, vy = ion.uy[p]*ig, vz = ion.uz[p]*ig;
            double wt = ion.w[p] * inv_vol;
            double w00 = wt*(1-ax)*(1-az), w10 = wt*ax*(1-az), w01 = wt*(1-ax)*az, w11 = wt*ax*az;
            size_t o00=4*(size_t)(i0*nz1+j0), o10=4*(size_t)(i1*nz1+j0), o01=o00+4, o11=o10+4;
            Bi[o00]+=w00; Bi[o00+1]+=w00*vx; Bi[o00+2]+=w00*vy; Bi[o00+3]+=w00*vz;
            Bi[o10]+=w10; Bi[o10+1]+=w10*vx; Bi[o10+2]+=w10*vy; Bi[o10+3]+=w10*vz;
            Bi[o01]+=w01; Bi[o01+1]+=w01*vx; Bi[o01+2]+=w01*vy; Bi[o01+3]+=w01*vz;
            Bi[o11]+=w11; Bi[o11+1]+=w11*vx; Bi[o11+2]+=w11*vy; Bi[o11+3]+=w11*vz;
        }
    }
    finalize_bulk_velocities(ele, ion, g, mom_smooth, buf_e, buf_i);
}

void push_and_deposit(Particles& sp, Grid& g, double dt,
                      std::vector<std::vector<double>>& Jx_t,
                      std::vector<std::vector<double>>& Jy_t,
                      std::vector<std::vector<double>>& Jz_t,
                      std::vector<std::vector<double>>* mom_t = nullptr,
                      TracerState* tr = nullptr, const std::vector<int>* p2tr = nullptr,
                      double t_ci = 0.0, double Te0 = 1.0) {
    const int nx = g.nx, nz = g.nz, nz1 = g.nz1;
    const double dx = g.dx, dz = g.dz, Lx = g.Lx, Lz = g.Lz;
    const double inv_dx = 1.0 / dx, inv_dz = 1.0 / dz, inv_dt = 1.0 / dt, inv_vol = inv_dx * inv_dz;
    const double qm_half_dt = 0.5 * (sp.q / sp.m) * dt;
    const size_t N = sp.size();

    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        auto& Jx = Jx_t[tid]; auto& Jy = Jy_t[tid]; auto& Jz = Jz_t[tid];
        double* Bm = mom_t ? (*mom_t)[tid].data() : nullptr;
        if (Bm) std::fill(Bm, Bm + 4*(size_t)nx*nz1, 0.0);
        #pragma omp for schedule(static)
        for (size_t p = 0; p < N; ++p) {
            double x0 = sp.x[p], z0 = sp.z[p];
            double sx = x0 * inv_dx, sz = z0 * inv_dz;

            double ex = interp_stag(g.Ex, nx, nz, nz1, sx, sz, true,  false, true);
            double ey = interp_stag(g.Ey, nx, nz, nz1, sx, sz, false, false, true);
            double ez = interp_stag(g.Ez, nx, nz, nz1, sx, sz, false, true,  false);
            double bx = interp_stag(g.Bx, nx, nz, nz1, sx, sz, false, true,  false);
            double by = interp_stag(g.By, nx, nz, nz1, sx, sz, true,  true,  false);
            double bz = interp_stag(g.Bz, nx, nz, nz1, sx, sz, true,  false, true);

            double ux0 = sp.ux[p], uy0 = sp.uy[p], uz0 = sp.uz[p];
            double gam0 = std::sqrt(1.0 + ux0*ux0 + uy0*uy0 + uz0*uz0);

            // Relativistic Boris push
            double uxm = ux0 + qm_half_dt * ex;
            double uym = uy0 + qm_half_dt * ey;
            double uzm = uz0 + qm_half_dt * ez;
            double gamma = std::sqrt(1.0 + uxm*uxm + uym*uym + uzm*uzm);
            double fac = qm_half_dt / gamma;
            double tx = fac * bx, ty = fac * by, tz = fac * bz;
            double sf = 2.0 / (1.0 + tx*tx + ty*ty + tz*tz);
            double uxp = uxm + (uym * tz - uzm * ty);
            double uyp = uym + (uzm * tx - uxm * tz);
            double uzp = uzm + (uxm * ty - uym * tx);
            double urx = uxm + (uyp * sf * tz - uzp * sf * ty);
            double ury = uym + (uzp * sf * tx - uxp * sf * tz);
            double urz = uzm + (uxp * sf * ty - uyp * sf * tx);
            double ux1 = urx + qm_half_dt * ex;
            double uy1 = ury + qm_half_dt * ey;
            double uz1 = urz + qm_half_dt * ez;
            double g1 = std::sqrt(1.0 + ux1*ux1 + uy1*uy1 + uz1*uz1);

            // Exact per-tracer work decomposition (electrons only)
            if (tr && p2tr) {
                int ti = (*p2tr)[p];
                if (ti >= 0) {
                    // Exact relativistic Boris effective velocity
                    double ig1 = 1.0 / (gam0 + gamma);
                    double ig2 = 1.0 / (gamma + g1); // Note |u_rot| = |u_m| so gamma_rot = gamma!
                    double vex = 0.5 * ((ux0 + uxm)*ig1 + (urx + ux1)*ig2);
                    double vey = 0.5 * ((uy0 + uym)*ig1 + (ury + uy1)*ig2);
                    double vez = 0.5 * ((uz0 + uzm)*ig1 + (urz + uz1)*ig2);
                    double qdt = sp.q * dt;

                    // Interpolate center-of-mass bulk u and electron bulk u_e
                    double bux = interp_node(g.ux, nx, nz, nz1, sx, sz);
                    double buy = interp_node(g.uy, nx, nz, nz1, sx, sz);
                    double buz = interp_node(g.uz, nx, nz, nz1, sx, sz);
                    double bex = interp_node(g.uex, nx, nz, nz1, sx, sz);
                    double bey = interp_node(g.uey, nx, nz, nz1, sx, sz);
                    double bez = interp_node(g.uez, nx, nz, nz1, sx, sz);

                    // E_id = -u x B
                    double eidx = -(buy * bz - buz * by);
                    double eidy = -(buz * bx - bux * bz);
                    double eidz = -(bux * by - buy * bx);
                    // E_ni = E - E_id = E + u x B
                    double enix = ex - eidx, eniy = ey - eidy, eniz = ez - eidz;
                    // E_nie = E + u_e x B
                    double eniex = ex + (bey * bz - bez * by);
                    double eniey = ey + (bez * bx - bex * bz);
                    double eniez = ez + (bex * by - bey * bx);
                    double ehx = enix - eniex, ehy = eniy - eniey, ehz = eniz - eniez;

                    // Parallel / perpendicular decomposition
                    double b2 = bx*bx + by*by + bz*bz;
                    double ib = (b2 > 1e-20) ? (1.0 / std::sqrt(b2)) : 0.0;
                    double bhx = bx*ib, bhy = by*ib, bhz = bz*ib;
                    double Epar = ex*bhx + ey*bhy + ez*bhz;
                    double epx = Epar*bhx, epy = Epar*bhy, epz = Epar*bhz;
                    double dW_id   = qdt * (eidx*vex + eidy*vey + eidz*vez);
                    double dW_ni   = qdt * (enix*vex + eniy*vey + eniz*vez);
                    double dW_nie  = qdt * (eniex*vex + eniey*vey + eniez*vez);
                    double dW_hall = qdt * (ehx*vex + ehy*vey + ehz*vez);
                    double dW_par  = qdt * (epx*vex + epy*vey + epz*vez);
                    double dW_perp = qdt * ((ex-epx)*vex + (ey-epy)*vey + (ez-epz)*vez);
                    double dW_nip  = dW_ni - dW_par; // since E_id . b = 0 identically!

                    tr->Wid[ti]   += dW_id;
                    tr->Wni[ti]   += dW_ni;
                    tr->Wnie[ti]  += dW_nie;
                    tr->Whall[ti] += dW_hall;
                    tr->Wpar[ti]  += dW_par;
                    tr->Wperp[ti] += dW_perp;
                    tr->Wni_perp[ti] += dW_nip;

                    double u2 = ux1*ux1 + uy1*uy1 + uz1*uz1;
                    double eps1 = sp.m * u2 / (g1 + 1.0);
                    if (eps1 > tr->eps_max[ti]) tr->eps_max[ti] = eps1;
                    for (int k = 0; k < N_THR; ++k) {
                        size_t off = (size_t)ti * N_THR + k;
                        if (!tr->hit[off] && eps1 >= THR_TE[k] * Te0) {
                            tr->hit[off] = 1;
                            tr->h_Wid[off]      = tr->Wid[ti];
                            tr->h_Wni[off]      = tr->Wni[ti];
                            tr->h_Wnie[off]     = tr->Wnie[ti];
                            tr->h_Whall[off]    = tr->Whall[ti];
                            tr->h_Wpar[off]     = tr->Wpar[ti];
                            tr->h_Wperp[off]    = tr->Wperp[ti];
                            tr->h_Wni_perp[off] = tr->Wni_perp[ti];
                            tr->h_t[off]        = t_ci;
                            tr->h_eps[off]      = eps1;
                        }
                    }
                }
            }

            double inv_g1 = 1.0 / g1;
            double vx = ux1 * inv_g1, vy = uy1 * inv_g1, vz = uz1 * inv_g1;
            double x1 = x0 + vx * dt, z1 = z0 + vz * dt;
            double qw = sp.q * sp.w[p];
            if (z1 < 0.0) {
                double f1 = z0 / (z0 - z1); double xm = x0 + f1*(x1 - x0);
                deposit_segment_exact(Jx, Jy, Jz, nx, nz, nz1, dx, dz, inv_dx, inv_dz, inv_dt, x0, z0, xm, 0.0, qw, vy, f1);
                z1 = std::min(Lz, -z1);
                deposit_segment_exact(Jx, Jy, Jz, nx, nz, nz1, dx, dz, inv_dx, inv_dz, inv_dt, xm, 0.0, x1, z1, qw, vy, 1.0 - f1);
                uz1 = -uz1;
            } else if (z1 > Lz) {
                double f1 = (Lz - z0) / (z1 - z0); double xm = x0 + f1*(x1 - x0);
                deposit_segment_exact(Jx, Jy, Jz, nx, nz, nz1, dx, dz, inv_dx, inv_dz, inv_dt, x0, z0, xm, Lz, qw, vy, f1);
                z1 = std::max(0.0, 2.0*Lz - z1);
                deposit_segment_exact(Jx, Jy, Jz, nx, nz, nz1, dx, dz, inv_dx, inv_dz, inv_dt, xm, Lz, x1, z1, qw, vy, 1.0 - f1);
                uz1 = -uz1;
            } else {
                deposit_segment_exact(Jx, Jy, Jz, nx, nz, nz1, dx, dz, inv_dx, inv_dz, inv_dt, x0, z0, x1, z1, qw, vy, 1.0);
            }
            if (x1 >= Lx) x1 -= Lx; else if (x1 < 0.0) x1 += Lx;
            if (x1 >= Lx) x1 = std::fmod(x1, Lx);
            if (x1 < 0.0) x1 = 0.0;
            z1 = std::max(0.0, std::min(Lz, z1));
            sp.x[p] = x1; sp.z[p] = z1; sp.ux[p] = ux1; sp.uy[p] = uy1; sp.uz[p] = uz1;
            if (Bm) {
                double nsx = x1*inv_dx, nsz = z1*inv_dz;
                int i0 = (int)std::floor(nsx); double ax = nsx - i0;
                i0 %= nx; if (i0 < 0) i0 += nx;
                int i1 = (i0 + 1 == nx) ? 0 : i0 + 1;
                int j0 = (int)std::floor(nsz); double az = nsz - j0;
                if (j0 < 0) { j0 = 0; az = 0.0; } if (j0 >= nz) { j0 = nz - 1; az = 1.0; }
                double wt = sp.w[p] * inv_vol;
                double w00 = wt*(1-ax)*(1-az), w10 = wt*ax*(1-az), w01 = wt*(1-ax)*az, w11 = wt*ax*az;
                size_t o00=4*(size_t)(i0*nz1+j0), o10=4*(size_t)(i1*nz1+j0), o01=o00+4, o11=o10+4;
                Bm[o00]+=w00; Bm[o00+1]+=w00*vx; Bm[o00+2]+=w00*vy; Bm[o00+3]+=w00*vz;
                Bm[o10]+=w10; Bm[o10+1]+=w10*vx; Bm[o10+2]+=w10*vy; Bm[o10+3]+=w10*vz;
                Bm[o01]+=w01; Bm[o01+1]+=w01*vx; Bm[o01+2]+=w01*vy; Bm[o01+3]+=w01*vz;
                Bm[o11]+=w11; Bm[o11+1]+=w11*vx; Bm[o11+2]+=w11*vy; Bm[o11+3]+=w11*vz;
            }
        }
    }
}

void push_vel_back_half(Particles& sp, const Grid& g, double dt) {
    const int nx = g.nx, nz = g.nz, nz1 = g.nz1;
    const double inv_dx = 1.0 / g.dx, inv_dz = 1.0 / g.dz;
    const double qm_half_dt = -0.5 * (sp.q / sp.m) * dt;
    #pragma omp parallel for schedule(static)
    for (size_t p = 0; p < sp.size(); ++p) {
        double sx = sp.x[p]*inv_dx, sz = sp.z[p]*inv_dz;
        double ex = interp_stag(g.Ex, nx, nz, nz1, sx, sz, true,  false, true);
        double ey = interp_stag(g.Ey, nx, nz, nz1, sx, sz, false, false, true);
        double ez = interp_stag(g.Ez, nx, nz, nz1, sx, sz, false, true,  false);
        double bx = interp_stag(g.Bx, nx, nz, nz1, sx, sz, false, true,  false);
        double by = interp_stag(g.By, nx, nz, nz1, sx, sz, true,  true,  false);
        double bz = interp_stag(g.Bz, nx, nz, nz1, sx, sz, true,  false, true);
        double uxm = sp.ux[p]+qm_half_dt*ex, uym = sp.uy[p]+qm_half_dt*ey, uzm = sp.uz[p]+qm_half_dt*ez;
        double gam = std::sqrt(1.0 + uxm*uxm + uym*uym + uzm*uzm);
        double fac = qm_half_dt / gam;
        double tx=fac*bx, ty=fac*by, tz=fac*bz, sf=2.0/(1.0+tx*tx+ty*ty+tz*tz);
        double uxp=uxm+(uym*tz-uzm*ty), uyp=uym+(uzm*tx-uxm*tz), uzp=uzm+(uxm*ty-uym*tx);
        sp.ux[p] = uxm + (uyp*sf*tz - uzp*sf*ty) + qm_half_dt*ex;
        sp.uy[p] = uym + (uzp*sf*tx - uxp*sf*tz) + qm_half_dt*ey;
        sp.uz[p] = uzm + (uxp*sf*ty - uyp*sf*tx) + qm_half_dt*ez;
    }
}

void deposit_rho(const Particles& sp, Grid& g, bool clear) {
    if (clear) std::fill(g.rho.begin(), g.rho.end(), 0.0);
    const int nx = g.nx, nz = g.nz, nz1 = g.nz1;
    const double inv_dx = 1.0/g.dx, inv_dz = 1.0/g.dz, inv_vol = inv_dx*inv_dz;
    int nt = omp_get_max_threads();
    std::vector<std::vector<double>> rt(nt, std::vector<double>(nx*nz1, 0.0));
    #pragma omp parallel
    {
        int tid = omp_get_thread_num(); auto& r = rt[tid];
        #pragma omp for schedule(static)
        for (size_t p = 0; p < sp.size(); ++p) {
            double sx = sp.x[p]*inv_dx, sz = sp.z[p]*inv_dz;
            int i0=(int)std::floor(sx); double ax=sx-i0; i0%=nx; if (i0<0) i0+=nx;
            int i1=(i0+1==nx)?0:i0+1;
            int j0=(int)std::floor(sz); double az=sz-j0;
            if (j0<0){j0=0;az=0.0;} if (j0>=nz){j0=nz-1;az=1.0;}
            double qw = sp.q*sp.w[p]*inv_vol;
            r[i0*nz1+j0]+=qw*(1-ax)*(1-az); r[i1*nz1+j0]+=qw*ax*(1-az);
            r[i0*nz1+j0+1]+=qw*(1-ax)*az;   r[i1*nz1+j0+1]+=qw*ax*az;
        }
    }
    for (int t = 0; t < nt; ++t) for (size_t k = 0; k < g.rho.size(); ++k) g.rho[k] += rt[t][k];
}

double compute_field_energy(const Grid& g) {
    double eE=0, eB=0; int nx=g.nx, nz=g.nz, nz1=g.nz1;
    for (int i=0;i<nx;++i) for (int j=0;j<=nz;++j) {
        double wt = (j==0||j==nz)?0.5:1.0;
        eE += wt*(g.Ex[i*nz1+j]*g.Ex[i*nz1+j]+g.Ey[i*nz1+j]*g.Ey[i*nz1+j]);
        eB += wt*(g.Bz[i*nz1+j]*g.Bz[i*nz1+j]);
        if (j<nz) { eE += g.Ez[i*nz1+j]*g.Ez[i*nz1+j]; eB += g.Bx[i*nz1+j]*g.Bx[i*nz1+j]+g.By[i*nz1+j]*g.By[i*nz1+j]; }
    }
    return 0.5*(eE+eB)*g.dx*g.dz;
}
double compute_kin_energy(const Particles& sp) {
    double K=0;
    #pragma omp parallel for reduction(+:K)
    for (size_t p=0;p<sp.size();++p){
        double u2=sp.ux[p]*sp.ux[p]+sp.uy[p]*sp.uy[p]+sp.uz[p]*sp.uz[p];
        K += sp.w[p]*sp.m*u2/(std::sqrt(1.0+u2)+1.0);
    }
    return K;
}
double max_divE_err(const Grid& g){
    double mx=0, id=1.0/g.dx, iz=1.0/g.dz;
    for(int i=0;i<g.nx;++i){int im=(i==0)?g.nx-1:i-1;for(int j=1;j<g.nz;++j){
        double d=(g.Ex[i*g.nz1+j]-g.Ex[im*g.nz1+j])*id+(g.Ez[i*g.nz1+j]-g.Ez[i*g.nz1+j-1])*iz;
        mx=std::max(mx,std::fabs(d-g.rho[i*g.nz1+j]));
    }} return mx;
}
double max_divB_err(const Grid& g){
    double mx=0, id=1.0/g.dx, iz=1.0/g.dz;
    for(int i=0;i<g.nx;++i){int ip=(i+1==g.nx)?0:i+1;for(int j=0;j<g.nz;++j){
        double d=(g.Bx[ip*g.nz1+j]-g.Bx[i*g.nz1+j])*id+(g.Bz[i*g.nz1+j+1]-g.Bz[i*g.nz1+j])*iz;
        mx=std::max(mx,std::fabs(d));
    }} return mx;
}
double compute_rec_flux(const Grid& g){
    int jm=g.nz/2; double psi=0, pmin=1e30, pmax=-1e30;
    for(int i=0;i<g.nx;++i){pmin=std::min(pmin,psi); pmax=std::max(pmax,psi); psi+=g.Bz[i*g.nz1+jm]*g.dx;}
    return 0.5*(pmax-pmin);
}

void write_spectrum(const std::string& path, const Particles& sp, double Te0, double t_ci, bool append,
                    double zc = 0.0, double z_half_max = -1.0) {
    const int NB = 120;
    const double Emin = 0.05 * Te0, Emax = 200.0 * Te0;
    double l0 = std::log(Emin), dl = (std::log(Emax) - l0) / NB;
    std::vector<double> hist(NB, 0.0);
    for (size_t p = 0; p < sp.size(); ++p) {
        if (z_half_max > 0.0 && std::fabs(sp.z[p] - zc) > z_half_max) continue;
        double u2 = sp.ux[p]*sp.ux[p]+sp.uy[p]*sp.uy[p]+sp.uz[p]*sp.uz[p];
        double eps = sp.m * u2 / (std::sqrt(1.0+u2)+1.0);
        if (eps >= Emin && eps < Emax) {
            int b = (int)((std::log(eps) - l0) / dl);
            if (b >= 0 && b < NB) hist[b] += sp.w[p];
        }
    }
    std::ofstream ofs(path, append ? std::ios::app : std::ios::out);
    if (!append) {
        ofs << "t_ci";
        for (int b = 0; b < NB; ++b) ofs << "," << std::setprecision(6) << (std::exp(l0 + (b+0.5)*dl) / Te0);
        ofs << "\n";
    }
    ofs << std::setprecision(8) << t_ci;
    for (int b = 0; b < NB; ++b) ofs << "," << hist[b];
    ofs << "\n";
}

void write_eulerian_work(const Grid& g, std::ofstream& ofs, double t_ci, double B0, double vA0) {
    (void)t_ci;
    int nx=g.nx, nz=g.nz, nz1=g.nz1;
    double p_tot=0, p_id=0, p_ni=0, p_nie=0, p_hall=0, p_par=0, p_perp=0;
    double vol = g.dx * g.dz;
    for (int i=0;i<nx;++i){
        int im = (i==0)?nx-1:i-1;
        for (int j=1;j<nz;++j){
            int k=i*nz1+j;
            double ex=0.5*(g.Ex[k]+g.Ex[im*nz1+j]), ey=g.Ey[k];
            double ez=0.5*(g.Ez[k]+g.Ez[k-1]);
            double bx=0.5*(g.Bx[k]+g.Bx[k-1]), bz=0.5*(g.Bz[k]+g.Bz[im*nz1+j]);
            double by=0.25*(g.By[im*nz1+j-1]+g.By[im*nz1+j]+g.By[k-1]+g.By[k]);
            double jx = g.ni[k]*g.ux[k] - g.ne[k]*g.uex[k]; // approx; use J_e = -n_e u_e for electron work!
            double jex = -g.ne[k]*g.uex[k], jey = -g.ne[k]*g.uey[k], jez = -g.ne[k]*g.uez[k];
            (void)jx;
            double eidx = -(g.uy[k]*bz - g.uz[k]*by);
            double eidy = -(g.uz[k]*bx - g.ux[k]*bz);
            double eidz = -(g.ux[k]*by - g.uy[k]*bx);
            double enix=ex-eidx, eniy=ey-eidy, eniz=ez-eidz;
            double eniex = ex+(g.uey[k]*bz-g.uez[k]*by), eniey=ey+(g.uez[k]*bx-g.uex[k]*bz), eniez=ez+(g.uex[k]*by-g.uey[k]*bx);
            double b2=bx*bx+by*by+bz*bz, ib=(b2>1e-20)?(1.0/std::sqrt(b2)):0.0;
            double Epar=(ex*bx+ey*by+ez*bz)*ib;
            double epx=Epar*bx*ib, epy=Epar*by*ib, epz=Epar*bz*ib;
            p_tot  += (jex*ex + jey*ey + jez*ez)*vol;
            p_id   += (jex*eidx + jey*eidy + jez*eidz)*vol;
            p_ni   += (jex*enix + jey*eniy + jez*eniz)*vol;
            p_nie  += (jex*eniex + jey*eniey + jez*eniez)*vol;
            p_hall += (jex*(enix-eniex) + jey*(eniy-eniey) + jez*(eniz-eniez))*vol;
            p_par  += (jex*epx + jey*epy + jez*epz)*vol;
            p_perp += (jex*(ex-epx) + jey*(ey-epy) + jez*(ez-epz))*vol;
        }
    }
    double norm = 1.0 / (B0 * vA0 * g.Lx + 1e-30);
    ofs << "," << p_tot*norm << "," << p_id*norm << "," << p_ni*norm << ","
        << p_nie*norm << "," << p_hall*norm << "," << p_par*norm << "," << p_perp*norm;
}

int main(int argc, char** argv) {
    Config c = parse_args(argc, argv);
    mkdir(c.outdir.c_str(), 0755);

    const double d_e = 1.0;
    const double d_i = std::sqrt(c.mi) * d_e;
    const double B0 = 1.0 / c.wpe_wce;
    const double Bg = c.bg_ratio * B0;
    const double vA0 = B0 / std::sqrt(c.mi);
    const double w_ci0 = B0 / c.mi;
    const double delta = c.delta_di * d_i;

    const double Lx = c.Lx_di * d_i, Lz = c.Lz_di * d_i;
    int nx = (int)std::round(Lx / c.dx), nz = (int)std::round(Lz / c.dx);
    if (nx % 2) nx++;
    if (nz % 2) nz++;
    double dx = Lx / nx, dz = Lz / nz;
    double dt = c.cfl / std::sqrt(1.0/(dx*dx) + 1.0/(dz*dz));
    double t_end = c.t_end_ci / w_ci0;
    int nsteps = (int)std::ceil(t_end / dt);
    int snap_every = std::max(1, (int)std::round((c.snap_dt_ci / w_ci0) / dt));

    double Te = (c.eq == "harris") ? (0.5*B0*B0/(1.0+c.ti_te)) : (0.5*c.beta_e*B0*B0);
    double Ti = c.ti_te * Te;
    double vte = std::sqrt(Te), vti = std::sqrt(Ti / c.mi);
    double lamD = vte;

    std::cout << "PIC2D_INJ eq=" << c.eq << " Bg/B0=" << c.bg_ratio << " beta_e=" << c.beta_e
              << " mi=" << c.mi << " wpe/wce=" << c.wpe_wce
              << " nx=" << nx << " nz=" << nz << " dx=" << dx << " lamD=" << lamD
              << " dx/lamD=" << dx/lamD << " dt=" << dt << " nsteps=" << nsteps
              << " ppc=" << c.ppc << " delta=" << delta << " vte=" << vte
              << " threads=" << omp_get_max_threads() << "\n";

    Grid g(nx, nz, dx, dz);
    const double zc = 0.5 * Lz;
    double psi0 = c.psi0_fac * B0 * d_i;
    for (int i = 0; i < nx; ++i) {
        double x_e = i * dx, x_m = (i + 0.5) * dx;
        for (int j = 0; j < nz; ++j) {
            double zm = (j + 0.5) * dz - zc;
            double sh = 1.0 / std::cosh(zm / delta);
            g.Bx[i*g.nz1+j] = B0*std::tanh(zm/delta) + (PI/Lz)*psi0*std::cos(2.0*PI*x_e/Lx)*std::sin(PI*zm/Lz);
            g.By[i*g.nz1+j] = (c.eq == "harris") ? Bg : std::sqrt(Bg*Bg + B0*B0*sh*sh);
        }
        for (int j = 0; j <= nz; ++j) {
            double zm = j * dz - zc;
            g.Bz[i*g.nz1+j] = -(2.0*PI/Lx)*psi0*std::sin(2.0*PI*x_m/Lx)*std::cos(PI*zm/Lz);
        }
    }

    Particles ele, ion;
    ele.q = -1.0; ele.m = 1.0;
    ion.q = +1.0; ion.m = c.mi;
    size_t est_np = (size_t)nx * nz * c.ppc;
    ele.x.reserve(est_np); ele.z.reserve(est_np); ele.ux.reserve(est_np); ele.uy.reserve(est_np); ele.uz.reserve(est_np); ele.w.reserve(est_np);
    ion.x.reserve(est_np); ion.z.reserve(est_np); ion.ux.reserve(est_np); ion.uy.reserve(est_np); ion.uz.reserve(est_np); ion.w.reserve(est_np);

    std::mt19937_64 rng(c.seed);
    std::uniform_real_distribution<double> U(0.0, 1.0);
    std::normal_distribution<double> G(0.0, 1.0);
    for (int i = 0; i < nx; ++i) {
        for (int j = 0; j < nz; ++j) {
            double zcell = (j + 0.5)*dz - zc;
            double n_loc = (c.eq == "harris") ? (c.nb + std::pow(1.0/std::cosh(zcell/delta), 2)) : 1.0;
            double w_loc = n_loc * (dx * dz) / c.ppc;
            for (int k = 0; k < c.ppc; ++k) {
                double px = (i + U(rng))*dx, pz = (j + U(rng))*dz;
                double zm = pz - zc, sh = 1.0/std::cosh(zm/delta), th = std::tanh(zm/delta);
                double udx_e = 0, udy_e = 0, udx_i = 0, udy_i = 0;
                if (c.eq == "harris") {
                    double n_hs = sh*sh, Jy = (B0/delta)*n_hs;
                    double u_tot_y = Jy / (c.nb + n_hs), fe = 1.0 / (1.0 + c.ti_te);
                    udy_e = -fe * u_tot_y; udy_i = (1.0 - fe) * u_tot_y;
                } else {
                    double Jy = (B0/delta)*sh*sh;
                    double By_loc = std::sqrt(Bg*Bg + B0*B0*sh*sh);
                    double Jx = (B0*B0/delta)*sh*sh*th/By_loc;
                    udx_e = -Jx; udy_e = -Jy;
                }
                double vxe=udx_e+vte*G(rng), vye=udy_e+vte*G(rng), vze=vte*G(rng);
                double ge = 1.0/std::sqrt(std::max(0.05, 1.0-(vxe*vxe+vye*vye+vze*vze)));
                ele.x.push_back(px); ele.z.push_back(pz); ele.ux.push_back(vxe*ge); ele.uy.push_back(vye*ge); ele.uz.push_back(vze*ge); ele.w.push_back(w_loc);
                double vxi=udx_i+vti*G(rng), vyi=udy_i+vti*G(rng), vzi=vti*G(rng);
                double gi = 1.0/std::sqrt(std::max(0.05, 1.0-(vxi*vxi+vyi*vyi+vzi*vzi)));
                ion.x.push_back(px); ion.z.push_back(pz); ion.ux.push_back(vxi*gi); ion.uy.push_back(vyi*gi); ion.uz.push_back(vzi*gi); ion.w.push_back(w_loc);
            }
        }
    }

    // Select uniformly-strided electron tracers BEFORE pushing
    size_t Np = ele.size();
    size_t stride = std::max<size_t>(1, Np / (size_t)std::max(1, c.n_tracers));
    std::vector<int> p2tr(Np, -1);
    size_t ntr = 0;
    for (size_t p = 0; p < Np; p += stride) ntr++;
    TracerState tr; tr.init(ntr);
    {
        size_t ti = 0;
        for (size_t p = 0; p < Np; p += stride) {
            p2tr[p] = (int)ti;
            tr.pid[ti] = p;
            tr.x0[ti] = ele.x[p]; tr.z0[ti] = ele.z[p];
            tr.is_up[ti] = (std::fabs(ele.z[p] - zc) > 1.5 * delta) ? 1 : 0;
            double u2 = ele.ux[p]*ele.ux[p]+ele.uy[p]*ele.uy[p]+ele.uz[p]*ele.uz[p];
            tr.eps0[ti] = u2 / (std::sqrt(1.0+u2)+1.0);
            tr.eps_max[ti] = tr.eps0[ti];
            ti++;
        }
    }
    std::cout << "Tracking " << ntr << " / " << Np << " electrons (stride=" << stride << ")\n";

    // Half-step back velocities for leapfrog alignment, then update eps0 reference cleanly
    push_vel_back_half(ele, g, dt);
    push_vel_back_half(ion, g, dt);
    for (size_t ti = 0; ti < ntr; ++ti) {
        size_t p = tr.pid[ti];
        double u2 = ele.ux[p]*ele.ux[p]+ele.uy[p]*ele.uy[p]+ele.uz[p]*ele.uz[p];
        tr.eps0[ti] = u2 / (std::sqrt(1.0+u2)+1.0);
        tr.eps_max[ti] = tr.eps0[ti];
    }

    int nt = omp_get_max_threads();
    std::vector<std::vector<double>> Jx_t(nt, std::vector<double>(nx*g.nz1, 0.0));
    std::vector<std::vector<double>> Jy_t(nt, std::vector<double>(nx*g.nz1, 0.0));
    std::vector<std::vector<double>> Jz_t(nt, std::vector<double>(nx*g.nz1, 0.0));
    std::vector<std::vector<double>> mom_e_t(nt, std::vector<double>(4*(size_t)nx*g.nz1, 0.0));
    std::vector<std::vector<double>> mom_i_t(nt, std::vector<double>(4*(size_t)nx*g.nz1, 0.0));

    deposit_bulk_velocities(ele, ion, g, c.mom_smooth, mom_e_t, mom_i_t);
    deposit_rho(ele, g, true); deposit_rho(ion, g, false);
    double E0_tot = compute_field_energy(g) + compute_kin_energy(ele) + compute_kin_energy(ion);

    std::ofstream ts_ofs(c.outdir + "/timeseries.csv");
    ts_ofs << "step,t_wpe,t_ci,psi_rec,E_field,K_e,K_i,E_tot,rel_dE,divE_err,divB_err,Pe_tot,Pe_id,Pe_ni,Pe_nie,Pe_hall,Pe_par,Pe_perp\n";
    write_spectrum(c.outdir + "/spectra.csv", ele, Te, 0.0, false);
    write_spectrum(c.outdir + "/spectra_layer.csv", ele, Te, 0.0, false, zc, 2.5 * d_i);

    double inv_dx = 1.0/dx, inv_dz = 1.0/dz, t0_wall = omp_get_wtime();
    for (int step = 1; step <= nsteps; ++step) {
        double t_wpe = step * dt, t_ci = t_wpe * w_ci0;
        // Half-step B
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < nx; ++i) {
            int ip = (i+1==nx)?0:i+1;
            for (int j = 0; j < nz; ++j) {
                int k = i*g.nz1+j;
                g.Bx[k] += 0.5*dt*(g.Ey[k+1]-g.Ey[k])*inv_dz;
                g.By[k] += 0.5*dt*(-(g.Ex[k+1]-g.Ex[k])*inv_dz + (g.Ez[ip*g.nz1+j]-g.Ez[k])*inv_dx);
            }
            for (int j = 1; j < nz; ++j)
                g.Bz[i*g.nz1+j] += -0.5*dt*(g.Ey[ip*g.nz1+j]-g.Ey[i*g.nz1+j])*inv_dx;
            g.Bz[i*g.nz1] = 0.0; g.Bz[i*g.nz1+nz] = 0.0;
        }

        bool do_mom = (step % c.mom_every == 0);

        for (int t = 0; t < nt; ++t) {
            std::fill(Jx_t[t].begin(), Jx_t[t].end(), 0.0);
            std::fill(Jy_t[t].begin(), Jy_t[t].end(), 0.0);
            std::fill(Jz_t[t].begin(), Jz_t[t].end(), 0.0);
        }
        push_and_deposit(ele, g, dt, Jx_t, Jy_t, Jz_t, do_mom ? &mom_e_t : nullptr, &tr, &p2tr, t_ci, Te);
        push_and_deposit(ion, g, dt, Jx_t, Jy_t, Jz_t, do_mom ? &mom_i_t : nullptr, nullptr, nullptr, t_ci, Te);
        if (do_mom) finalize_bulk_velocities(ele, ion, g, c.mom_smooth, mom_e_t, mom_i_t);

        #pragma omp parallel for schedule(static)
        for (size_t k = 0; k < g.Jx.size(); ++k) {
            double sx=0, sy=0, sz=0;
            for (int t = 0; t < nt; ++t) { sx += Jx_t[t][k]; sy += Jy_t[t][k]; sz += Jz_t[t][k]; }
            g.Jx[k]=sx; g.Jy[k]=sy; g.Jz[k]=sz;
        }
        for (int sp = 0; sp < c.smooth_passes; ++sp) {
            smooth_array(g.Jx, g.tmp, nx, nz, g.nz1, true,  false);
            smooth_array(g.Jy, g.tmp, nx, nz, g.nz1, true,  false);
            smooth_array(g.Jz, g.tmp, nx, nz, g.nz1, false, true);
        }

        // Update E
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < nx; ++i) {
            int im = (i==0)?nx-1:i-1;
            for (int j = 1; j < nz; ++j) {
                int k = i*g.nz1+j;
                g.Ex[k] += dt*(-(g.By[k]-g.By[k-1])*inv_dz - g.Jx[k]);
                g.Ey[k] += dt*((g.Bx[k]-g.Bx[k-1])*inv_dz - (g.Bz[k]-g.Bz[im*g.nz1+j])*inv_dx - g.Jy[k]);
            }
            g.Ex[i*g.nz1]=0.0; g.Ex[i*g.nz1+nz]=0.0; g.Ey[i*g.nz1]=0.0; g.Ey[i*g.nz1+nz]=0.0;
            for (int j = 0; j < nz; ++j) {
                int k = i*g.nz1+j;
                g.Ez[k] += dt*((g.By[k]-g.By[im*g.nz1+j])*inv_dx - g.Jz[k]);
            }
        }
        // Second half-step B
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < nx; ++i) {
            int ip = (i+1==nx)?0:i+1;
            for (int j = 0; j < nz; ++j) {
                int k = i*g.nz1+j;
                g.Bx[k] += 0.5*dt*(g.Ey[k+1]-g.Ey[k])*inv_dz;
                g.By[k] += 0.5*dt*(-(g.Ex[k+1]-g.Ex[k])*inv_dz + (g.Ez[ip*g.nz1+j]-g.Ez[k])*inv_dx);
            }
            for (int j = 1; j < nz; ++j)
                g.Bz[i*g.nz1+j] += -0.5*dt*(g.Ey[ip*g.nz1+j]-g.Ey[i*g.nz1+j])*inv_dx;
        }

        if (step % c.diag_every == 0 || step == nsteps) {
            deposit_rho(ele, g, true); deposit_rho(ion, g, false);
            double Ef=compute_field_energy(g), Ke=compute_kin_energy(ele), Ki=compute_kin_energy(ion);
            double Et=Ef+Ke+Ki, rdE=(Et-E0_tot)/E0_tot;
            double dE=max_divE_err(g), dB=max_divB_err(g), psi_r=compute_rec_flux(g)/(B0*d_i);
            ts_ofs << step << "," << t_wpe << "," << t_ci << "," << psi_r << ","
                   << Ef << "," << Ke << "," << Ki << "," << Et << "," << rdE << "," << dE << "," << dB;
            write_eulerian_work(g, ts_ofs, t_ci, B0, vA0);
            ts_ofs << "\n"; ts_ofs.flush();
            if (step % (c.diag_every * 10) == 0 || step == nsteps) {
                printf("  step %5d/%d  t_ci=%.2f  psi=%.4f  dE/E0=%+.3e  divE=%.2e  divB=%.2e  [%.1fs]\n",
                       step, nsteps, t_ci, psi_r, rdE, dE, dB, omp_get_wtime()-t0_wall);
                fflush(stdout);
            }
        }
        if (step % snap_every == 0 || step == nsteps) {
            write_spectrum(c.outdir + "/spectra.csv", ele, Te, t_ci, true);
            write_spectrum(c.outdir + "/spectra_layer.csv", ele, Te, t_ci, true, zc, 2.5 * d_i);
        }
    }
    ts_ofs.close();

    // Save compact tracer summary + work closure check
    double max_closure_err = 0.0, max_parperp_err = 0.0;
    std::ofstream tf(c.outdir + "/tracers_final.csv");
    tf << "is_up,z0_di,eps0_Te,epsf_Te,epsmax_Te,Wid_Te,Wni_Te,Wnie_Te,Whall_Te,Wpar_Te,Wperp_Te,Wniperp_Te\n" << std::setprecision(8);
    for (size_t ti = 0; ti < ntr; ++ti) {
        size_t p = tr.pid[ti];
        double u2 = ele.ux[p]*ele.ux[p]+ele.uy[p]*ele.uy[p]+ele.uz[p]*ele.uz[p];
        double epsf = u2 / (std::sqrt(1.0+u2)+1.0);
        double dE = epsf - tr.eps0[ti];
        max_closure_err = std::max(max_closure_err, std::fabs((tr.Wid[ti]+tr.Wni[ti]) - dE) / Te);
        max_parperp_err = std::max(max_parperp_err, std::fabs((tr.Wpar[ti]+tr.Wperp[ti]) - dE) / Te);
        // Save all tracers that reached >= 2.5 Te (or 1 in 4 thermal tracers for stats)
        if (tr.eps_max[ti] >= 2.5 * Te || (ti % 8 == 0)) {
            tf << (int)tr.is_up[ti] << "," << (tr.z0[ti]-zc)/d_i << "," << tr.eps0[ti]/Te << ","
               << epsf/Te << "," << tr.eps_max[ti]/Te << ","
               << tr.Wid[ti]/Te << "," << tr.Wni[ti]/Te << "," << tr.Wnie[ti]/Te << ","
               << tr.Whall[ti]/Te << "," << tr.Wpar[ti]/Te << "," << tr.Wperp[ti]/Te << "," << tr.Wni_perp[ti]/Te << "\n";
        }
    }
    tf.close();

    // Save threshold-crossing work records (exact increment from thermal up to eps_thr!)
    std::ofstream hf(c.outdir + "/tracers_thresh.csv");
    hf << "thr_Te,is_up,z0_di,t_ci,eps0_Te,eps_Te,Wid_Te,Wni_Te,Wnie_Te,Whall_Te,Wpar_Te,Wperp_Te,Wniperp_Te\n" << std::setprecision(8);
    for (int k = 0; k < N_THR; ++k) {
        for (size_t ti = 0; ti < ntr; ++ti) {
            size_t off = (size_t)ti * N_THR + k;
            if (tr.hit[off] && tr.eps0[ti] < 0.75 * THR_TE[k] * Te) { // exclude already-hot tail particles
                hf << THR_TE[k] << "," << (int)tr.is_up[ti] << "," << (tr.z0[ti]-zc)/d_i << "," << tr.h_t[off] << ","
                   << tr.eps0[ti]/Te << "," << tr.h_eps[off]/Te << ","
                   << tr.h_Wid[off]/Te << "," << tr.h_Wni[off]/Te << "," << tr.h_Wnie[off]/Te << ","
                   << tr.h_Whall[off]/Te << "," << tr.h_Wpar[off]/Te << "," << tr.h_Wperp[off]/Te << ","
                   << tr.h_Wni_perp[off]/Te << "\n";
            }
        }
    }
    hf.close();

    // Save final 2D field snapshot (coarsened by 2x if large, here exact every 2 cells) for structure plots
    {
        int stride_f = (nx >= 256) ? 2 : 1;
        std::ofstream ff(c.outdir + "/fields_end.csv");
        ff << "x_di,z_di,Bx,By,Bz,Ex,Ey,Ez,ux,uy,uz,uex,uey,uez,ne,Epar,Eid_y,Eni_y\n" << std::setprecision(6);
        for (int i = 0; i < nx; i += stride_f) {
            int im = (i == 0) ? nx - 1 : i - 1;
            for (int j = 1; j < nz; j += stride_f) {
                int k = i * g.nz1 + j;
                double ex = 0.5*(g.Ex[k]+g.Ex[im*g.nz1+j]), ey = g.Ey[k], ez = 0.5*(g.Ez[k]+g.Ez[k-1]);
                double bx = 0.5*(g.Bx[k]+g.Bx[k-1]), bz = 0.5*(g.Bz[k]+g.Bz[im*g.nz1+j]);
                double by = 0.25*(g.By[im*g.nz1+j-1]+g.By[im*g.nz1+j]+g.By[k-1]+g.By[k]);
                double b2 = bx*bx+by*by+bz*bz, ib = (b2>1e-20)?(1.0/std::sqrt(b2)):0.0;
                double Epar = (ex*bx+ey*by+ez*bz)*ib;
                double eidy = -(g.uz[k]*bx - g.ux[k]*bz);
                double eniy = ey - eidy;
                ff << (i*dx)/d_i << "," << (j*dz - zc)/d_i << ","
                   << bx/B0 << "," << by/B0 << "," << bz/B0 << ","
                   << ex/(B0*vA0) << "," << ey/(B0*vA0) << "," << ez/(B0*vA0) << ","
                   << g.ux[k]/vA0 << "," << g.uy[k]/vA0 << "," << g.uz[k]/vA0 << ","
                   << g.uex[k]/vA0 << "," << g.uey[k]/vA0 << "," << g.uez[k]/vA0 << ","
                   << g.ne[k] << "," << Epar/(B0*vA0) << "," << eidy/(B0*vA0) << "," << eniy/(B0*vA0) << "\n";
            }
        }
        ff.close();
    }

    // Save params & closure summary
    std::ofstream pf(c.outdir + "/params.json");
    pf << "{\"eq\":\"" << c.eq << "\",\"bg_ratio\":" << c.bg_ratio << ",\"beta_e\":" << c.beta_e
       << ",\"mi\":" << c.mi << ",\"wpe_wce\":" << c.wpe_wce << ",\"Lx_di\":" << c.Lx_di
       << ",\"Lz_di\":" << c.Lz_di << ",\"delta_di\":" << c.delta_di << ",\"dx\":" << dx
       << ",\"dt\":" << dt << ",\"ppc\":" << c.ppc << ",\"mom_smooth\":" << c.mom_smooth
       << ",\"mom_every\":" << c.mom_every << ",\"Te\":" << Te << ",\"n_tracers\":" << ntr
       << ",\"max_closure_err_Te\":" << max_closure_err << ",\"max_parperp_err_Te\":" << max_parperp_err << "}\n";
    pf.close();

    std::cout << "DONE in " << (omp_get_wtime()-t0_wall) << " s | max |Wid+Wni-dE|/Te = " << max_closure_err
              << " | max |Wpar+Wperp-dE|/Te = " << max_parperp_err << "\n";
    return 0;
}
