// mhd3d_ct.cpp — Stretched-grid 3D compressible resistive-viscous MHD solver
// with Evans-Hawley Constrained Transport (div B = 0 to machine precision),
// explicit uniform resistivity eta & compressible Newtonian viscosity nu,
// exact positive-definite Ohmic (Q_Ohm = eta |J|^2) and viscous (Q_visc = tau:S)
// heating diagnostics, internal-energy evolution (safe at low beta = 0.05) with
// total-energy residual audit, Poynting/kinetic flux leaving inner core,
// diffusion-region (L, w, d) extractor, and RK4 trilinear Phi = max |int E_par dl|.
//
// Shared solver for PC-004829 (energy conversion/partition across null/sep/QSL,
// beta, Pr_m) and PC-004826 (driven separator scaling of L, w, d, Phi_max vs eta).
//
// Build: g++ -O3 -fopenmp -std=c++17 mhd3d_ct.cpp -o mhd3d_ct -lm
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

struct Params {
    int nx = 64, ny = 64, nz = 64;
    double Lx = 1.5, Ly = 1.5, Lz = 2.0;
    double sx = 1.8, sy = 1.8, sz = 1.0; // sinh stretching parameters (0 = uniform)
    std::string geom = "sep";            // null | sep | qsl | alfven
    std::string mode = "relax";          // relax | driven | eq | alfven
    int geom_id = 1;                     // 0=null, 1=sep, 2=qsl, 3=alfven
    int mode_id = 0;                     // 0=relax, 1=driven, 2=eq, 3=alfven
    std::string scheme = "central";      // central | rusanov
    double gamma = 5.0 / 3.0;
    double beta = 0.1;                   // 2*p0 / B_rms_core^2
    double B0 = 1.0;                     // normalized so B_rms_core = 1 (computed at init)
    double z0 = 0.7;                     // separator null positions (0, 0, +/- z0)
    double alpha = 0.5;                  // separator asymmetry parameter
    double bg = 1.0;                     // QSL guide field (relative to x,y slope)
    double eta = 0.005;                  // uniform resistivity
    double nu = 0.005;                   // uniform kinematic viscosity (Pr_m = nu/eta)
    double a0 = 0.15;                    // relax-mode A_z perturbation amplitude
    double w0 = 0.45, h0 = 0.65;         // relax-mode perturbation Gaussian widths
    double u0 = 0.05;                    // driven-mode boundary shear amplitude
    double t_ramp = 0.5;                 // driven-mode ramp time
    double t_end = 4.0;
    double cfl = 0.30;
    double dt_out = 0.1;
    double core_r = 0.6;                 // inner core box for Poynting wave flux
    double num_damp = 0.0;               // optional gentle Rusanov coeff (0 = pure central)
    int n_seed = 31;                     // Phi = max|int E_par dl| seed grid (n_seed x n_seed)
    std::string out_csv = "diag.csv";
    std::string out_meta = "meta.txt";
    std::string out_prof = "";           // optional 1D z-profile of cumulative H_ohm(z), H_visc(z)
    int n_threads = 1;
};

static inline double arg_d(const char* s) { return std::strtod(s, nullptr); }
static inline int arg_i(const char* s) { return std::atoi(s); }

Params parse_args(int argc, char** argv) {
    Params p;
    for (int i = 1; i + 1 < argc; i += 2) {
        std::string k = argv[i];
        const char* v = argv[i + 1];
        if (k == "--nx") p.nx = arg_i(v);
        else if (k == "--ny") p.ny = arg_i(v);
        else if (k == "--nz") p.nz = arg_i(v);
        else if (k == "--Lx") p.Lx = arg_d(v);
        else if (k == "--Ly") p.Ly = arg_d(v);
        else if (k == "--Lz") p.Lz = arg_d(v);
        else if (k == "--sx") p.sx = arg_d(v);
        else if (k == "--sy") p.sy = arg_d(v);
        else if (k == "--sz") p.sz = arg_d(v);
        else if (k == "--geom") p.geom = v;
        else if (k == "--mode") p.mode = v;
        else if (k == "--scheme") p.scheme = v;
        else if (k == "--beta") p.beta = arg_d(v);
        else if (k == "--z0") p.z0 = arg_d(v);
        else if (k == "--alpha") p.alpha = arg_d(v);
        else if (k == "--bg") p.bg = arg_d(v);
        else if (k == "--eta") p.eta = arg_d(v);
        else if (k == "--nu") p.nu = arg_d(v);
        else if (k == "--a0") p.a0 = arg_d(v);
        else if (k == "--w0") p.w0 = arg_d(v);
        else if (k == "--h0") p.h0 = arg_d(v);
        else if (k == "--u0") p.u0 = arg_d(v);
        else if (k == "--t_ramp") p.t_ramp = arg_d(v);
        else if (k == "--t_end") p.t_end = arg_d(v);
        else if (k == "--cfl") p.cfl = arg_d(v);
        else if (k == "--dt_out") p.dt_out = arg_d(v);
        else if (k == "--core_r") p.core_r = arg_d(v);
        else if (k == "--num_damp") p.num_damp = arg_d(v);
        else if (k == "--n_seed") p.n_seed = arg_i(v);
        else if (k == "--out_csv") p.out_csv = v;
        else if (k == "--out_meta") p.out_meta = v;
        else if (k == "--out_prof") p.out_prof = v;
        else if (k == "--threads") p.n_threads = arg_i(v);
        else { std::cerr << "Unknown arg: " << k << "\n"; std::exit(1); }
    }
    if (p.geom == "null") p.geom_id = 0;
    else if (p.geom == "sep") p.geom_id = 1;
    else if (p.geom == "qsl") p.geom_id = 2;
    else if (p.geom == "uniform") p.geom_id = 4;
    else p.geom_id = 3;
    if (p.mode == "relax") p.mode_id = 0;
    else if (p.mode == "driven") p.mode_id = 1;
    else if (p.mode == "eq") p.mode_id = 2;
    else p.mode_id = 3;
    return p;
}

struct Grid {
    int nx, ny, nz; // interior cells (1 ghost cell on each side -> nx+2, ny+2, nz+2)
    int sx, sy, sz;
    std::vector<double> xf, yf, zf; // face coords: size n+3 (face i is left face of cell i, for i=0..n+2)
    std::vector<double> xc, yc, zc; // cell centers: size n+2
    std::vector<double> dx, dy, dz; // cell widths: size n+2
    std::vector<double> dxc, dyc, dzc; // center-to-center widths: dxc[i] = xc[i+1]-xc[i]
    double dmin;

    static void build_axis(int n, double L, double s,
                           std::vector<double>& f, std::vector<double>& c,
                           std::vector<double>& w, std::vector<double>& wc) {
        f.resize(n + 3);
        c.resize(n + 2);
        w.resize(n + 2);
        wc.resize(n + 1);
        auto map = [&](double xi) {
            if (std::abs(s) < 1e-8) return L * xi;
            return L * std::sinh(s * xi) / std::sinh(s);
        };
        for (int i = 0; i <= n; ++i) {
            double xi = -1.0 + 2.0 * double(i) / double(n);
            f[i + 1] = map(xi);
        }
        // Mirror ghost face widths
        f[0] = f[1] - (f[2] - f[1]);
        f[n + 2] = f[n + 1] + (f[n + 1] - f[n]);
        for (int i = 0; i < n + 2; ++i) {
            c[i] = 0.5 * (f[i] + f[i + 1]);
            w[i] = f[i + 1] - f[i];
        }
        for (int i = 0; i < n + 1; ++i) wc[i] = c[i + 1] - c[i];
    }

    void init(const Params& p) {
        nx = p.nx; ny = p.ny; nz = p.nz;
        sx = nx + 2; sy = ny + 2; sz = nz + 2;
        build_axis(nx, p.Lx, p.sx, xf, xc, dx, dxc);
        build_axis(ny, p.Ly, p.sy, yf, yc, dy, dyc);
        build_axis(nz, p.Lz, p.sz, zf, zc, dz, dzc);
        dmin = 1e30;
        for (int i = 1; i <= nx; ++i) dmin = std::min(dmin, dx[i]);
        for (int j = 1; j <= ny; ++j) dmin = std::min(dmin, dy[j]);
        for (int k = 1; k <= nz; ++k) dmin = std::min(dmin, dz[k]);
    }

    inline size_t id(int i, int j, int k) const { return (size_t(i) * sy + j) * sz + k; }
    inline size_t N() const { return size_t(sx) * sy * sz; }
};

struct State {
    // Cell-centered conserved (rho, mx, my, mz, eint)
    std::vector<double> rho, mx, my, mz, eint;
    // Face-centered magnetic field:
    //   Bx(i,j,k) sits on left x-face of cell (i,j,k): coords (xf[i], yc[j], zc[k])
    //   By(i,j,k) sits on left y-face of cell (i,j,k): coords (xc[i], yf[j], zc[k])
    //   Bz(i,j,k) sits on left z-face of cell (i,j,k): coords (xc[i], yc[j], zf[k])
    // Allocate (sx+1, sy, sz), etc. flattened with Grid stride +1 on face axis
    int nsx, nsy, nsz;
    std::vector<double> Bx, By, Bz;
    void alloc(const Grid& g) {
        size_t n = g.N();
        rho.assign(n, 0.0); mx.assign(n, 0.0); my.assign(n, 0.0); mz.assign(n, 0.0); eint.assign(n, 0.0);
        nsx = g.sx + 1; nsy = g.sy + 1; nsz = g.sz + 1;
        Bx.assign(size_t(nsx) * g.sy * g.sz, 0.0);
        By.assign(size_t(g.sx) * nsy * g.sz, 0.0);
        Bz.assign(size_t(g.sx) * g.sy * nsz, 0.0);
    }
    inline size_t ibx(const Grid& g, int i, int j, int k) const { return (size_t(i) * g.sy + j) * g.sz + k; }
    inline size_t iby(const Grid& g, int i, int j, int k) const { return (size_t(i) * nsy + j) * g.sz + k; }
    inline size_t ibz(const Grid& g, int i, int j, int k) const { return (size_t(i) * g.sy + j) * nsz + k; }
};

// Potential background field (exact div B = 0, curl B = 0)
static inline void B_pot(const Params& p, double x, double y, double z, double& bx, double& by, double& bz) {
    if (p.geom_id == 0) {
        bx = p.B0 * x;
        by = p.B0 * y;
        bz = -2.0 * p.B0 * z;
    } else if (p.geom_id == 1) {
        bx = p.B0 * (x * (p.z0 - z) + p.alpha * x);
        by = p.B0 * (y * (-p.z0 - z) - p.alpha * y);
        bz = p.B0 * (z * z - p.z0 * p.z0 - 0.5 * (x * x + y * y));
    } else if (p.geom_id == 2) {
        bx = p.B0 * y;
        by = p.B0 * x;
        bz = p.B0 * p.bg;
    } else { // alfven test or uniform control: uniform Bz=1
        bx = 0.0; by = 0.0; bz = 1.0;
    }
}

// Divergence-free localized initial perturbation via vector potential A = (0, 0, Az)
// (exact discrete curl on staggered faces gives div B_1 = 0 to machine precision!)
static inline double pert_Az(const Params& p, double x, double y, double z) {
    if (p.mode_id != 0) return 0.0;
    double r2 = (x * x + y * y) / (p.w0 * p.w0);
    double z2 = (z * z) / (p.h0 * p.h0);
    return p.a0 * std::exp(-r2 - z2);
}

// Driven boundary shear flow at z = +/- Lz (odd in z, vanishes smoothly near x,y walls)
static inline void boundary_shear(const Params& p, double x, double y, double sgn_z, double t, double& ux, double& uy) {
    if (p.mode_id != 1) { ux = 0.0; uy = 0.0; return; }
    double ramp = (p.t_ramp > 0.0) ? std::tanh(t / p.t_ramp) : 1.0;
    double env = std::exp(-(x * x + y * y) / (0.65 * 0.65));
    // Smooth cosine taper to strictly zero at x=+/-Lx, y=+/-Ly
    double tx = std::cos(0.5 * M_PI * std::min(1.0, std::abs(x) / p.Lx));
    double ty = std::cos(0.5 * M_PI * std::min(1.0, std::abs(y) / p.Ly));
    double amp = p.u0 * ramp * env * tx * tx * ty * ty * sgn_z;
    if (p.geom_id == 0) {
        ux = amp; uy = 0.0;
    } else {
        ux = amp; uy = -amp * 0.25;
    }
}

// Compute B_rms inside core box [-core_r, core_r]^3 with B0=1 to normalize p0 identically across geometries
double compute_Brms_core(const Params& p) {
    double sum = 0.0; int cnt = 0;
    int n = 20;
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            for (int k = 0; k < n; ++k) {
                double x = -p.core_r + 2.0 * p.core_r * (i + 0.5) / n;
                double y = -p.core_r + 2.0 * p.core_r * (j + 0.5) / n;
                double z = -p.core_r + 2.0 * p.core_r * (k + 0.5) / n;
                double bx, by, bz;
                Params tmp = p; tmp.B0 = 1.0;
                B_pot(tmp, x, y, z, bx, by, bz);
                sum += bx * bx + by * by + bz * bz;
                cnt++;
            }
    return std::sqrt(sum / std::max(1, cnt));
}

struct Aux {
    std::vector<double> bccx, bccy, bccz; // cell-centered B
    std::vector<double> ux, uy, uz, pres;
    // Edge-centered J and E (on edges (i,j,k) at corner coords):
    //   Ex/Jx at (xc[i], yf[j], zf[k])
    //   Ey/Jy at (xf[i], yc[j], zf[k])
    //   Ez/Jz at (xf[i], yf[j], zc[k])
    std::vector<double> Ex, Ey, Ez, Jx, Jy, Jz;
    // Cell-centered J and heating rates
    std::vector<double> Jcx, Jcy, Jcz, q_ohm, q_visc;
    std::vector<double> q_ohm_par, q_visc_comp, q_visc_vort;
    double Jmax_cur = 0.0;
    // Viscous stress components at cell centers (for div tau) & face fluxes
    std::vector<double> txx, tyy, tzz, txy, txz, tyz;
    void alloc(const Grid& g) {
        size_t n = g.N();
        bccx.assign(n, 0.0); bccy.assign(n, 0.0); bccz.assign(n, 0.0);
        ux.assign(n, 0.0); uy.assign(n, 0.0); uz.assign(n, 0.0); pres.assign(n, 0.0);
        Ex.assign(size_t(g.sx) * (g.sy + 1) * (g.sz + 1), 0.0);
        Ey.assign(size_t(g.sx + 1) * g.sy * (g.sz + 1), 0.0);
        Ez.assign(size_t(g.sx + 1) * (g.sy + 1) * g.sz, 0.0);
        Jx.assign(Ex.size(), 0.0); Jy.assign(Ey.size(), 0.0); Jz.assign(Ez.size(), 0.0);
        Jcx.assign(n, 0.0); Jcy.assign(n, 0.0); Jcz.assign(n, 0.0);
        q_ohm.assign(n, 0.0); q_visc.assign(n, 0.0);
        q_ohm_par.assign(n, 0.0); q_visc_comp.assign(n, 0.0); q_visc_vort.assign(n, 0.0);
        txx.assign(n, 0.0); tyy.assign(n, 0.0); tzz.assign(n, 0.0);
        txy.assign(n, 0.0); txz.assign(n, 0.0); tyz.assign(n, 0.0);
    }
    inline size_t iex(const Grid& g, int i, int j, int k) const { return (size_t(i) * (g.sy + 1) + j) * (g.sz + 1) + k; }
    inline size_t iey(const Grid& g, int i, int j, int k) const { return (size_t(i) * g.sy + j) * (g.sz + 1) + k; }
    inline size_t iez(const Grid& g, int i, int j, int k) const { return (size_t(i) * (g.sy + 1) + j) * g.sz + k; }
};

void apply_bcs(const Grid& g, const Params& p, State& s, double t) {
    if (p.mode == "alfven") {
        // Periodic in all 3 directions for exact Alfvén damping benchmark
        int nx = g.nx, ny = g.ny, nz = g.nz;
        for (int j = 1; j <= ny; ++j)
            for (int k = 1; k <= nz; ++k) {
                auto cp = [&](int dst, int src) {
                    size_t d = g.id(dst, j, k), q = g.id(src, j, k);
                    s.rho[d] = s.rho[q]; s.mx[d] = s.mx[q]; s.my[d] = s.my[q]; s.mz[d] = s.mz[q]; s.eint[d] = s.eint[q];
                };
                cp(0, nx); cp(nx + 1, 1);
            }
        for (int i = 0; i <= nx + 1; ++i)
            for (int k = 1; k <= nz; ++k) {
                auto cp = [&](int dst, int src) {
                    size_t d = g.id(i, dst, k), q = g.id(i, src, k);
                    s.rho[d] = s.rho[q]; s.mx[d] = s.mx[q]; s.my[d] = s.my[q]; s.mz[d] = s.mz[q]; s.eint[d] = s.eint[q];
                };
                cp(0, ny); cp(ny + 1, 1);
            }
        for (int i = 0; i <= nx + 1; ++i)
            for (int j = 0; j <= ny + 1; ++j) {
                auto cp = [&](int dst, int src) {
                    size_t d = g.id(i, j, dst), q2 = g.id(i, j, src);
                    s.rho[d] = s.rho[q2]; s.mx[d] = s.mx[q2]; s.my[d] = s.my[q2]; s.mz[d] = s.mz[q2]; s.eint[d] = s.eint[q2];
                };
                cp(0, nz); cp(nz + 1, 1);
            }
        // Periodic face B
        for (int j = 1; j <= ny; ++j) for (int k = 1; k <= nz; ++k) {
            s.Bx[s.ibx(g, 0, j, k)] = s.Bx[s.ibx(g, nx, j, k)];
            s.Bx[s.ibx(g, nx + 2, j, k)] = s.Bx[s.ibx(g, 2, j, k)];
            s.By[s.iby(g, 0, j, k)] = s.By[s.iby(g, nx, j, k)];
            s.By[s.iby(g, nx + 1, j, k)] = s.By[s.iby(g, 1, j, k)];
            s.Bz[s.ibz(g, 0, j, k)] = s.Bz[s.ibz(g, nx, j, k)];
            s.Bz[s.ibz(g, nx + 1, j, k)] = s.Bz[s.ibz(g, 1, j, k)];
        }
        for (int i = 0; i <= nx + 1; ++i) for (int k = 1; k <= nz; ++k) {
            s.By[s.iby(g, i, 0, k)] = s.By[s.iby(g, i, ny, k)];
            s.By[s.iby(g, i, ny + 2, k)] = s.By[s.iby(g, i, 2, k)];
            s.Bx[s.ibx(g, i, 0, k)] = s.Bx[s.ibx(g, i, ny, k)];
            s.Bx[s.ibx(g, i, ny + 1, k)] = s.Bx[s.ibx(g, i, 1, k)];
            s.Bz[s.ibz(g, i, 0, k)] = s.Bz[s.ibz(g, i, ny, k)];
            s.Bz[s.ibz(g, i, ny + 1, k)] = s.Bz[s.ibz(g, i, 1, k)];
        }
        for (int i = 0; i <= nx + 1; ++i) for (int j = 0; j <= ny + 1; ++j) {
            s.Bz[s.ibz(g, i, j, 0)] = s.Bz[s.ibz(g, i, j, nz)];
            s.Bz[s.ibz(g, i, j, nz + 2)] = s.Bz[s.ibz(g, i, j, 2)];
            s.Bx[s.ibx(g, i, j, 0)] = s.Bx[s.ibx(g, i, j, nz)];
            s.Bx[s.ibx(g, i, j, nz + 1)] = s.Bx[s.ibx(g, i, j, 1)];
            s.By[s.iby(g, i, j, 0)] = s.By[s.iby(g, i, j, nz)];
            s.By[s.iby(g, i, j, nz + 1)] = s.By[s.iby(g, i, j, 1)];
        }
        return;
    }

    int nx = g.nx, ny = g.ny, nz = g.nz;
    // Closed conducting no-slip walls (zero-gradient rho/eint, line-tied normal B & tangential B zero-grad wrt B_pot,
    // tangential u = 0 on x,y walls and u_shear(t) on z walls)
    // x boundaries (s.Bx, By, Bz store perturbed field B1 = B - B_pot!)
    #pragma omp parallel for collapse(2)
    for (int j = 1; j <= ny; ++j) {
        for (int k = 1; k <= nz; ++k) {
            size_t gl = g.id(0, j, k), il = g.id(1, j, k);
            s.rho[gl] = s.rho[il]; s.eint[gl] = s.eint[il];
            s.mx[gl] = -s.mx[il]; s.my[gl] = -s.my[il]; s.mz[gl] = -s.mz[il];
            size_t gr = g.id(nx + 1, j, k), ir = g.id(nx, j, k);
            s.rho[gr] = s.rho[ir]; s.eint[gr] = s.eint[ir];
            s.mx[gr] = -s.mx[ir]; s.my[gr] = -s.my[ir]; s.mz[gr] = -s.mz[ir];
            s.By[s.iby(g, 0, j, k)] = s.By[s.iby(g, 1, j, k)];
            s.By[s.iby(g, nx + 1, j, k)] = s.By[s.iby(g, nx, j, k)];
            s.Bz[s.ibz(g, 0, j, k)] = s.Bz[s.ibz(g, 1, j, k)];
            s.Bz[s.ibz(g, nx + 1, j, k)] = s.Bz[s.ibz(g, nx, j, k)];
        }
    }
    // y boundaries
    #pragma omp parallel for collapse(2)
    for (int i = 0; i <= nx + 1; ++i) {
        for (int k = 1; k <= nz; ++k) {
            size_t gl = g.id(i, 0, k), il = g.id(i, 1, k);
            s.rho[gl] = s.rho[il]; s.eint[gl] = s.eint[il];
            s.mx[gl] = -s.mx[il]; s.my[gl] = -s.my[il]; s.mz[gl] = -s.mz[il];
            size_t gr = g.id(i, ny + 1, k), ir = g.id(i, ny, k);
            s.rho[gr] = s.rho[ir]; s.eint[gr] = s.eint[ir];
            s.mx[gr] = -s.mx[ir]; s.my[gr] = -s.my[ir]; s.mz[gr] = -s.mz[ir];
            s.Bx[s.ibx(g, i, 0, k)] = s.Bx[s.ibx(g, i, 1, k)];
            s.Bx[s.ibx(g, i, ny + 1, k)] = s.Bx[s.ibx(g, i, ny, k)];
            s.Bz[s.ibz(g, i, 0, k)] = s.Bz[s.ibz(g, i, 1, k)];
            s.Bz[s.ibz(g, i, ny + 1, k)] = s.Bz[s.ibz(g, i, ny, k)];
        }
    }
    // z boundaries (driving applied here for mode=driven!)
    #pragma omp parallel for collapse(2)
    for (int i = 0; i <= nx + 1; ++i) {
        for (int j = 0; j <= ny + 1; ++j) {
            double uxw, uyw;
            // z = -Lz
            size_t gl = g.id(i, j, 0), il = g.id(i, j, 1);
            boundary_shear(p, g.xc[i], g.yc[j], -1.0, t, uxw, uyw);
            s.rho[gl] = s.rho[il]; s.eint[gl] = s.eint[il];
            s.mx[gl] = 2.0 * s.rho[il] * uxw - s.mx[il];
            s.my[gl] = 2.0 * s.rho[il] * uyw - s.my[il];
            s.mz[gl] = -s.mz[il];
            // z = +Lz
            size_t gr = g.id(i, j, nz + 1), ir = g.id(i, j, nz);
            boundary_shear(p, g.xc[i], g.yc[j], +1.0, t, uxw, uyw);
            s.rho[gr] = s.rho[ir]; s.eint[gr] = s.eint[ir];
            s.mx[gr] = 2.0 * s.rho[ir] * uxw - s.mx[ir];
            s.my[gr] = 2.0 * s.rho[ir] * uyw - s.my[ir];
            s.mz[gr] = -s.mz[ir];
            s.Bx[s.ibx(g, i, j, 0)] = s.Bx[s.ibx(g, i, j, 1)];
            s.Bx[s.ibx(g, i, j, nz + 1)] = s.Bx[s.ibx(g, i, j, nz)];
            s.By[s.iby(g, i, j, 0)] = s.By[s.iby(g, i, j, 1)];
            s.By[s.iby(g, i, j, nz + 1)] = s.By[s.iby(g, i, j, nz)];
        }
    }
}

void compute_aux(const Grid& g, const Params& p, const State& s, Aux& a, double t) {
    int nx = g.nx, ny = g.ny, nz = g.nz;
    // Cell-centered u, p, B
    #pragma omp parallel for collapse(2)
    for (int i = 0; i <= nx + 1; ++i)
        for (int j = 0; j <= ny + 1; ++j)
            for (int k = 0; k <= nz + 1; ++k) {
                size_t c = g.id(i, j, k);
                double r = std::max(s.rho[c], 1e-8);
                a.ux[c] = s.mx[c] / r;
                a.uy[c] = s.my[c] / r;
                a.uz[c] = s.mz[c] / r;
                a.pres[c] = std::max((p.gamma - 1.0) * s.eint[c], 1e-10);
                double bpx, bpy, bpz;
                B_pot(p, g.xc[i], g.yc[j], g.zc[k], bpx, bpy, bpz);
                a.bccx[c] = bpx + 0.5 * (s.Bx[s.ibx(g, i, j, k)] + s.Bx[s.ibx(g, i + 1, j, k)]);
                a.bccy[c] = bpy + 0.5 * (s.By[s.iby(g, i, j, k)] + s.By[s.iby(g, i, j + 1, k)]);
                a.bccz[c] = bpz + 0.5 * (s.Bz[s.ibz(g, i, j, k)] + s.Bz[s.ibz(g, i, j, k + 1)]);
            }

    // Edge-centered J = curl(B1) and E = -u x (B_pot + B1) + eta * J
    // Ex/Jx at (xc[i], yf[j], zf[k]) for i=1..nx, j=1..ny+1, k=1..nz+1
    #pragma omp parallel for collapse(2)
    for (int i = 1; i <= nx; ++i)
        for (int j = 1; j <= ny + 1; ++j)
            for (int k = 1; k <= nz + 1; ++k) {
                double dBzdy = (s.Bz[s.ibz(g, i, j, k)] - s.Bz[s.ibz(g, i, j - 1, k)]) / g.dyc[j - 1];
                double dBydz = (s.By[s.iby(g, i, j, k)] - s.By[s.iby(g, i, j, k - 1)]) / g.dzc[k - 1];
                double jx = dBzdy - dBydz;
                double bpx, bpy, bpz;
                B_pot(p, g.xc[i], g.yf[j], g.zf[k], bpx, bpy, bpz);
                double by = bpy + 0.5 * (s.By[s.iby(g, i, j, k - 1)] + s.By[s.iby(g, i, j, k)]);
                double bz = bpz + 0.5 * (s.Bz[s.ibz(g, i, j - 1, k)] + s.Bz[s.ibz(g, i, j, k)]);
                double uy = 0.25 * (a.uy[g.id(i, j - 1, k - 1)] + a.uy[g.id(i, j, k - 1)] + a.uy[g.id(i, j - 1, k)] + a.uy[g.id(i, j, k)]);
                double uz = 0.25 * (a.uz[g.id(i, j - 1, k - 1)] + a.uz[g.id(i, j, k - 1)] + a.uz[g.id(i, j - 1, k)] + a.uz[g.id(i, j, k)]);
                size_t e = a.iex(g, i, j, k);
                a.Jx[e] = jx;
                double ex = -(uy * bz - uz * by) + p.eta * jx;
                if (p.mode_id != 3 && (j == 1 || j == ny + 1 || k == 1 || k == nz + 1)) {
                    // Conducting / line-tied wall: E_tangential = 0 on x,y walls; on z walls E_x = -(u_y*B_z) from driver
                    if (j == 1 || j == ny + 1) ex = 0.0;
                    else {
                        double uxw, uyw;
                        boundary_shear(p, g.xc[i], g.yf[j], (k == 1 ? -1.0 : +1.0), t, uxw, uyw);
                        ex = -uyw * bz;
                    }
                }
                a.Ex[e] = ex;
            }
    // Ey/Jy at (xf[i], yc[j], zf[k])
    #pragma omp parallel for collapse(2)
    for (int i = 1; i <= nx + 1; ++i)
        for (int j = 1; j <= ny; ++j)
            for (int k = 1; k <= nz + 1; ++k) {
                double dBxdz = (s.Bx[s.ibx(g, i, j, k)] - s.Bx[s.ibx(g, i, j, k - 1)]) / g.dzc[k - 1];
                double dBzdx = (s.Bz[s.ibz(g, i, j, k)] - s.Bz[s.ibz(g, i - 1, j, k)]) / g.dxc[i - 1];
                double jy = dBxdz - dBzdx;
                double bpx, bpy, bpz;
                B_pot(p, g.xf[i], g.yc[j], g.zf[k], bpx, bpy, bpz);
                double bx = bpx + 0.5 * (s.Bx[s.ibx(g, i, j, k - 1)] + s.Bx[s.ibx(g, i, j, k)]);
                double bz = bpz + 0.5 * (s.Bz[s.ibz(g, i - 1, j, k)] + s.Bz[s.ibz(g, i, j, k)]);
                double ux = 0.25 * (a.ux[g.id(i - 1, j, k - 1)] + a.ux[g.id(i, j, k - 1)] + a.ux[g.id(i - 1, j, k)] + a.ux[g.id(i, j, k)]);
                double uz = 0.25 * (a.uz[g.id(i - 1, j, k - 1)] + a.uz[g.id(i, j, k - 1)] + a.uz[g.id(i - 1, j, k)] + a.uz[g.id(i, j, k)]);
                size_t e = a.iey(g, i, j, k);
                a.Jy[e] = jy;
                double ey = -(uz * bx - ux * bz) + p.eta * jy;
                if (p.mode_id != 3 && (i == 1 || i == nx + 1 || k == 1 || k == nz + 1)) {
                    if (i == 1 || i == nx + 1) ey = 0.0;
                    else {
                        double uxw, uyw;
                        boundary_shear(p, g.xf[i], g.yc[j], (k == 1 ? -1.0 : +1.0), t, uxw, uyw);
                        ey = uxw * bz;
                    }
                }
                a.Ey[e] = ey;
            }
    // Ez/Jz at (xf[i], yf[j], zc[k])
    #pragma omp parallel for collapse(2)
    for (int i = 1; i <= nx + 1; ++i)
        for (int j = 1; j <= ny + 1; ++j)
            for (int k = 1; k <= nz; ++k) {
                double dBydx = (s.By[s.iby(g, i, j, k)] - s.By[s.iby(g, i - 1, j, k)]) / g.dxc[i - 1];
                double dBxdy = (s.Bx[s.ibx(g, i, j, k)] - s.Bx[s.ibx(g, i, j - 1, k)]) / g.dyc[j - 1];
                double jz = dBydx - dBxdy;
                double bpx, bpy, bpz;
                B_pot(p, g.xf[i], g.yf[j], g.zc[k], bpx, bpy, bpz);
                double bx = bpx + 0.5 * (s.Bx[s.ibx(g, i, j - 1, k)] + s.Bx[s.ibx(g, i, j, k)]);
                double by = bpy + 0.5 * (s.By[s.iby(g, i - 1, j, k)] + s.By[s.iby(g, i, j, k)]);
                double ux = 0.25 * (a.ux[g.id(i - 1, j - 1, k)] + a.ux[g.id(i, j - 1, k)] + a.ux[g.id(i - 1, j, k)] + a.ux[g.id(i, j, k)]);
                double uy = 0.25 * (a.uy[g.id(i - 1, j - 1, k)] + a.uy[g.id(i, j - 1, k)] + a.uy[g.id(i - 1, j, k)] + a.uy[g.id(i, j, k)]);
                size_t e = a.iez(g, i, j, k);
                a.Jz[e] = jz;
                double ez = -(ux * by - uy * bx) + p.eta * jz;
                if (p.mode_id != 3 && (i == 1 || i == nx + 1 || j == 1 || j == ny + 1)) ez = 0.0;
                a.Ez[e] = ez;
            }

    // Cell-centered J, Q_Ohm, viscous stress tensor tau, and Q_visc
    double jm_cur = 0.0;
    #pragma omp parallel for collapse(2) reduction(max:jm_cur)
    for (int i = 1; i <= nx; ++i)
        for (int j = 1; j <= ny; ++j)
            for (int k = 1; k <= nz; ++k) {
                size_t c = g.id(i, j, k);
                double jx = 0.25 * (a.Jx[a.iex(g, i, j, k)] + a.Jx[a.iex(g, i, j + 1, k)] + a.Jx[a.iex(g, i, j, k + 1)] + a.Jx[a.iex(g, i, j + 1, k + 1)]);
                double jy = 0.25 * (a.Jy[a.iey(g, i, j, k)] + a.Jy[a.iey(g, i + 1, j, k)] + a.Jy[a.iey(g, i, j, k + 1)] + a.Jy[a.iey(g, i + 1, j, k + 1)]);
                double jz = 0.25 * (a.Jz[a.iez(g, i, j, k)] + a.Jz[a.iez(g, i + 1, j, k)] + a.Jz[a.iez(g, i, j + 1, k)] + a.Jz[a.iez(g, i + 1, j + 1, k)]);
                a.Jcx[c] = jx; a.Jcy[c] = jy; a.Jcz[c] = jz;
                double j2 = jx * jx + jy * jy + jz * jz;
                a.q_ohm[c] = p.eta * j2;
                double b2 = a.bccx[c] * a.bccx[c] + a.bccy[c] * a.bccy[c] + a.bccz[c] * a.bccz[c];
                double jdotb = jx * a.bccx[c] + jy * a.bccy[c] + jz * a.bccz[c];
                a.q_ohm_par[c] = (b2 > 1e-16) ? (p.eta * jdotb * jdotb / b2) : 0.0;
                jm_cur = std::max(jm_cur, std::sqrt(j2));

                // Central non-uniform velocity gradients
                double idx2 = 1.0 / (g.xc[i + 1] - g.xc[i - 1]);
                double idy2 = 1.0 / (g.yc[j + 1] - g.yc[j - 1]);
                double idz2 = 1.0 / (g.zc[k + 1] - g.zc[k - 1]);
                double duxdx = (a.ux[g.id(i + 1, j, k)] - a.ux[g.id(i - 1, j, k)]) * idx2;
                double duydx = (a.uy[g.id(i + 1, j, k)] - a.uy[g.id(i - 1, j, k)]) * idx2;
                double duzdx = (a.uz[g.id(i + 1, j, k)] - a.uz[g.id(i - 1, j, k)]) * idx2;
                double duxdy = (a.ux[g.id(i, j + 1, k)] - a.ux[g.id(i, j - 1, k)]) * idy2;
                double duydy = (a.uy[g.id(i, j + 1, k)] - a.uy[g.id(i, j - 1, k)]) * idy2;
                double duzdy = (a.uz[g.id(i, j + 1, k)] - a.uz[g.id(i, j - 1, k)]) * idy2;
                double duxdz = (a.ux[g.id(i, j, k + 1)] - a.ux[g.id(i, j, k - 1)]) * idz2;
                double duydz = (a.uy[g.id(i, j, k + 1)] - a.uy[g.id(i, j, k - 1)]) * idz2;
                double duzdz = (a.uz[g.id(i, j, k + 1)] - a.uz[g.id(i, j, k - 1)]) * idz2;
                double divu = duxdx + duydy + duzdz;
                double mu = std::max(s.rho[c], 1e-8) * p.nu;
                double sxx = 2.0 * duxdx - (2.0 / 3.0) * divu;
                double syy = 2.0 * duydy - (2.0 / 3.0) * divu;
                double szz = 2.0 * duzdz - (2.0 / 3.0) * divu;
                double sxy = duxdy + duydx;
                double sxz = duxdz + duzdx;
                double syz = duydz + duzdy;
                a.txx[c] = mu * sxx; a.tyy[c] = mu * syy; a.tzz[c] = mu * szz;
                a.txy[c] = mu * sxy; a.txz[c] = mu * sxz; a.tyz[c] = mu * syz;
                a.q_visc[c] = 0.5 * mu * (sxx * sxx + syy * syy + szz * szz + 2.0 * (sxy * sxy + sxz * sxz + syz * syz));
                a.q_visc_comp[c] = (4.0 / 3.0) * mu * divu * divu;
                double wx = duzdy - duydz, wy = duxdz - duzdx, wz = duydx - duxdy;
                a.q_visc_vort[c] = mu * (wx * wx + wy * wy + wz * wz);
            }
    a.Jmax_cur = jm_cur;
    if (p.mode == "alfven") {
        // Fill periodic ghost viscous stresses so face fluxes are consistent across periodic boundaries
        auto copy_tau = [&](size_t d, size_t q) {
            a.txx[d] = a.txx[q]; a.tyy[d] = a.tyy[q]; a.tzz[d] = a.tzz[q];
            a.txy[d] = a.txy[q]; a.txz[d] = a.txz[q]; a.tyz[d] = a.tyz[q];
        };
        for (int j = 1; j <= ny; ++j)
            for (int k = 1; k <= nz; ++k) {
                copy_tau(g.id(0, j, k), g.id(nx, j, k));
                copy_tau(g.id(nx + 1, j, k), g.id(1, j, k));
            }
        for (int i = 0; i <= nx + 1; ++i)
            for (int k = 1; k <= nz; ++k) {
                copy_tau(g.id(i, 0, k), g.id(i, ny, k));
                copy_tau(g.id(i, ny + 1, k), g.id(i, 1, k));
            }
        for (int i = 0; i <= nx + 1; ++i)
            for (int j = 0; j <= ny + 1; ++j) {
                copy_tau(g.id(i, j, 0), g.id(i, j, nz));
                copy_tau(g.id(i, j, nz + 1), g.id(i, j, 1));
            }
    }
}

struct SiteDiag {
    double ho_core = 0, hv_core = 0;   // |x|,|y|,|z| <= core_r
    double ho_rz = 0, hv_rz = 0;       // |x|,|y| <= core_r, |z| <= 0.8 (spans separator nulls +-0.7)
    double ho_wall = 0, hv_wall = 0;   // |z| >= Lz - 0.35 (z-wall boundary sheath)
    double ho_cs = 0, hv_cs = 0;       // |J| >= 0.5 * Jmax(t) (instantaneous current sheet)
    double ho_exc = 0, hv_exc = 0;     // |J| > Jmax(0) (above-initial current intensification)
    double ho_par = 0, ho_par_core = 0;// parallel Ohmic heating eta*J_par^2
    double hv_comp = 0, hv_vort = 0, hv_cross = 0; // whole-domain (4/3)mu(div u)^2, mu|curl u|^2, and exact cross/surface residual Q_visc - Q_comp - Q_vort
    double hv_comp_core = 0, hv_vort_core = 0, hv_cross_core = 0; // exact 3-term regional partition inside core cube [-core_r, core_r]^3
    std::vector<double> ho_z, hv_z;    // cumulative per z-slice (size nz)
    void init(int nz) { ho_z.assign(nz, 0.0); hv_z.assign(nz, 0.0); }
    void add_scaled(const SiteDiag& d1, const SiteDiag& d2, double half_dt) {
        ho_core += half_dt * (d1.ho_core + d2.ho_core);
        hv_core += half_dt * (d1.hv_core + d2.hv_core);
        ho_rz += half_dt * (d1.ho_rz + d2.ho_rz);
        hv_rz += half_dt * (d1.hv_rz + d2.hv_rz);
        ho_wall += half_dt * (d1.ho_wall + d2.ho_wall);
        hv_wall += half_dt * (d1.hv_wall + d2.hv_wall);
        ho_cs += half_dt * (d1.ho_cs + d2.ho_cs);
        hv_cs += half_dt * (d1.hv_cs + d2.hv_cs);
        ho_exc += half_dt * (d1.ho_exc + d2.ho_exc);
        hv_exc += half_dt * (d1.hv_exc + d2.hv_exc);
        ho_par += half_dt * (d1.ho_par + d2.ho_par);
        ho_par_core += half_dt * (d1.ho_par_core + d2.ho_par_core);
        hv_comp += half_dt * (d1.hv_comp + d2.hv_comp);
        hv_vort += half_dt * (d1.hv_vort + d2.hv_vort);
        hv_cross += half_dt * (d1.hv_cross + d2.hv_cross);
        hv_comp_core += half_dt * (d1.hv_comp_core + d2.hv_comp_core);
        hv_vort_core += half_dt * (d1.hv_vort_core + d2.hv_vort_core);
        hv_cross_core += half_dt * (d1.hv_cross_core + d2.hv_cross_core);
        for (size_t k = 0; k < ho_z.size(); ++k) {
            ho_z[k] += half_dt * (d1.ho_z[k] + d2.ho_z[k]);
            hv_z[k] += half_dt * (d1.hv_z[k] + d2.hv_z[k]);
        }
    }
};

void compute_rhs(const Grid& g, const Params& p, const State& s, const Aux& a, State& rhs,
                 double t, double Jmax_init,
                 double& dH_ohm, double& dH_visc, double& dP_wave_core, double& dP_bndy,
                 SiteDiag& sd) {
    int nx = g.nx, ny = g.ny, nz = g.nz;
    // Conservative flux divergence via 3 race-free single-pass sweeps (each face flux computed ONCE!)
    double h_ohm = 0.0, h_visc = 0.0, p_bndy = 0.0, p_wave = 0.0;
    double ho_core = 0, hv_core = 0, ho_rz = 0, hv_rz = 0, ho_wall = 0, hv_wall = 0;
    double ho_cs = 0, hv_cs = 0, ho_exc = 0, hv_exc = 0, ho_par = 0, ho_par_core = 0;
    double hv_comp = 0, hv_vort = 0, hv_cross = 0, hv_comp_core = 0, hv_vort_core = 0, hv_cross_core = 0;
    sd.init(nz);
    const double j_cs_thr = 0.5 * a.Jmax_cur;
    const double z_wall_thr = p.Lz - 0.35;
    const double nd = p.num_damp;
    const bool wall_zero = (p.mode_id != 3);

    // Helper: hydro + viscous face flux along axis (Lorentz force added directly as J_c x B_cc!)
    auto flux_x = [&](int i, int j, int k, double& fr, double& fmx, double& fmy, double& fmz, double& fe) {
        size_t L = g.id(i - 1, j, k), R = g.id(i, j, k);
        if (wall_zero && (i == 1 || i == nx + 1)) {
            int in_ = (i == 1) ? R : L;
            fr = 0.0; fe = 0.0;
            fmx = a.pres[in_] - a.txx[in_];
            fmy = -a.txy[in_];
            fmz = -a.txz[in_];
            return;
        }
        double r = 0.5 * (s.rho[L] + s.rho[R]);
        double ux = 0.5 * (a.ux[L] + a.ux[R]), uy = 0.5 * (a.uy[L] + a.uy[R]), uz = 0.5 * (a.uz[L] + a.uz[R]);
        double pr = 0.5 * (a.pres[L] + a.pres[R]);
        double bx = 0.5 * (a.bccx[L] + a.bccx[R]);
        double by = 0.5 * (a.bccy[L] + a.bccy[R]), bz = 0.5 * (a.bccz[L] + a.bccz[R]);
        double b2 = bx * bx + by * by + bz * bz;
        double mu = r * p.nu;
        double muL = std::max(s.rho[L], 1e-8) * p.nu, muR = std::max(s.rho[R], 1e-8) * p.nu;
        double idxc = 1.0 / g.dxc[i - 1];
        double duydx = (a.uy[R] - a.uy[L]) * idxc;
        double duzdx = (a.uz[R] - a.uz[L]) * idxc;
        int im2 = wall_zero ? std::max(0, i - 2) : (i == 1 ? nx - 1 : i - 2);
        int ip1 = wall_zero ? std::min(nx + 1, i + 1) : (i == nx + 1 ? 2 : i + 1);
        double spanL = wall_zero ? (g.xc[i] - g.xc[im2]) : (g.dxc[i - 1] + (i == 1 ? g.dxc[nx - 1] : g.dxc[i - 2]));
        double spanR = wall_zero ? (g.xc[ip1] - g.xc[i - 1]) : (g.dxc[i - 1] + (i == nx + 1 ? g.dxc[1] : g.dxc[i]));
        double txx = 0.5 * (a.txx[L] + a.txx[R]);
        double txy = mu * duydx + 0.5 * ((a.txy[L] - muL * (a.uy[R] - a.uy[g.id(im2, j, k)]) / spanL)
                                       + (a.txy[R] - muR * (a.uy[g.id(ip1, j, k)] - a.uy[L]) / spanR));
        double txz = mu * duzdx + 0.5 * ((a.txz[L] - muL * (a.uz[R] - a.uz[g.id(im2, j, k)]) / spanL)
                                       + (a.txz[R] - muR * (a.uz[g.id(ip1, j, k)] - a.uz[L]) / spanR));
        fr = r * ux;
        fmx = r * ux * ux + pr - txx;
        fmy = r * ux * uy - txy;
        fmz = r * ux * uz - txz;
        fe = 0.5 * (s.eint[L] + s.eint[R]) * ux;
        if (nd > 0.0) {
            double cfast = std::sqrt(p.gamma * pr / std::max(r, 1e-8) + b2 / std::max(r, 1e-8)) + std::abs(ux);
            double al = 0.5 * nd * cfast;
            fr -= al * (s.rho[R] - s.rho[L]);
            fmx -= al * (s.mx[R] - s.mx[L]);
            fmy -= al * (s.my[R] - s.my[L]);
            fmz -= al * (s.mz[R] - s.mz[L]);
            fe -= al * (s.eint[R] - s.eint[L]);
        }
    };
    auto flux_y = [&](int i, int j, int k, double& fr, double& fmx, double& fmy, double& fmz, double& fe) {
        size_t L = g.id(i, j - 1, k), R = g.id(i, j, k);
        if (wall_zero && (j == 1 || j == ny + 1)) {
            int in_ = (j == 1) ? R : L;
            fr = 0.0; fe = 0.0;
            fmx = -a.txy[in_];
            fmy = a.pres[in_] - a.tyy[in_];
            fmz = -a.tyz[in_];
            return;
        }
        double r = 0.5 * (s.rho[L] + s.rho[R]);
        double ux = 0.5 * (a.ux[L] + a.ux[R]), uy = 0.5 * (a.uy[L] + a.uy[R]), uz = 0.5 * (a.uz[L] + a.uz[R]);
        double pr = 0.5 * (a.pres[L] + a.pres[R]);
        double bx = 0.5 * (a.bccx[L] + a.bccx[R]), by = 0.5 * (a.bccy[L] + a.bccy[R]), bz = 0.5 * (a.bccz[L] + a.bccz[R]);
        double b2 = bx * bx + by * by + bz * bz;
        double mu = r * p.nu;
        double muL = std::max(s.rho[L], 1e-8) * p.nu, muR = std::max(s.rho[R], 1e-8) * p.nu;
        double idyc = 1.0 / g.dyc[j - 1];
        int jm2 = wall_zero ? std::max(0, j - 2) : (j == 1 ? ny - 1 : j - 2);
        int jp1 = wall_zero ? std::min(ny + 1, j + 1) : (j == ny + 1 ? 2 : j + 1);
        double spanL = wall_zero ? (g.yc[j] - g.yc[jm2]) : (g.dyc[j - 1] + (j == 1 ? g.dyc[ny - 1] : g.dyc[j - 2]));
        double spanR = wall_zero ? (g.yc[jp1] - g.yc[j - 1]) : (g.dyc[j - 1] + (j == ny + 1 ? g.dyc[1] : g.dyc[j]));
        double tyy = 0.5 * (a.tyy[L] + a.tyy[R]);
        double txy = mu * (a.ux[R] - a.ux[L]) * idyc + 0.5 * ((a.txy[L] - muL * (a.ux[R] - a.ux[g.id(i, jm2, k)]) / spanL)
                                                           + (a.txy[R] - muR * (a.ux[g.id(i, jp1, k)] - a.ux[L]) / spanR));
        double tyz = mu * (a.uz[R] - a.uz[L]) * idyc + 0.5 * ((a.tyz[L] - muL * (a.uz[R] - a.uz[g.id(i, jm2, k)]) / spanL)
                                                           + (a.tyz[R] - muR * (a.uz[g.id(i, jp1, k)] - a.uz[L]) / spanR));
        fr = r * uy;
        fmx = r * uy * ux - txy;
        fmy = r * uy * uy + pr - tyy;
        fmz = r * uy * uz - tyz;
        fe = 0.5 * (s.eint[L] + s.eint[R]) * uy;
        if (nd > 0.0) {
            double cfast = std::sqrt(p.gamma * pr / std::max(r, 1e-8) + b2 / std::max(r, 1e-8)) + std::abs(uy);
            double al = 0.5 * nd * cfast;
            fr -= al * (s.rho[R] - s.rho[L]);
            fmx -= al * (s.mx[R] - s.mx[L]);
            fmy -= al * (s.my[R] - s.my[L]);
            fmz -= al * (s.mz[R] - s.mz[L]);
            fe -= al * (s.eint[R] - s.eint[L]);
        }
    };
    auto flux_z = [&](int i, int j, int k, double& fr, double& fmx, double& fmy, double& fmz, double& fe) {
        size_t L = g.id(i, j, k - 1), R = g.id(i, j, k);
        if (wall_zero && (k == 1 || k == nz + 1)) {
            int in_ = (k == 1) ? R : L;
            fr = 0.0; fe = 0.0;
            fmx = -a.txz[in_];
            fmy = -a.tyz[in_];
            fmz = a.pres[in_] - a.tzz[in_];
            return;
        }
        double r = 0.5 * (s.rho[L] + s.rho[R]);
        double ux = 0.5 * (a.ux[L] + a.ux[R]), uy = 0.5 * (a.uy[L] + a.uy[R]), uz = 0.5 * (a.uz[L] + a.uz[R]);
        double pr = 0.5 * (a.pres[L] + a.pres[R]);
        double bx = 0.5 * (a.bccx[L] + a.bccx[R]), by = 0.5 * (a.bccy[L] + a.bccy[R]), bz = 0.5 * (a.bccz[L] + a.bccz[R]);
        double b2 = bx * bx + by * by + bz * bz;
        double mu = r * p.nu;
        double muL = std::max(s.rho[L], 1e-8) * p.nu, muR = std::max(s.rho[R], 1e-8) * p.nu;
        double idzc = 1.0 / g.dzc[k - 1];
        int km2 = wall_zero ? std::max(0, k - 2) : (k == 1 ? nz - 1 : k - 2);
        int kp1 = wall_zero ? std::min(nz + 1, k + 1) : (k == nz + 1 ? 2 : k + 1);
        double spanL = wall_zero ? (g.zc[k] - g.zc[km2]) : (g.dzc[k - 1] + (k == 1 ? g.dzc[nz - 1] : g.dzc[k - 2]));
        double spanR = wall_zero ? (g.zc[kp1] - g.zc[k - 1]) : (g.dzc[k - 1] + (k == nz + 1 ? g.dzc[1] : g.dzc[k]));
        double tzz = 0.5 * (a.tzz[L] + a.tzz[R]);
        double txz = mu * (a.ux[R] - a.ux[L]) * idzc + 0.5 * ((a.txz[L] - muL * (a.ux[R] - a.ux[g.id(i, j, km2)]) / spanL)
                                                           + (a.txz[R] - muR * (a.ux[g.id(i, j, kp1)] - a.ux[L]) / spanR));
        double tyz = mu * (a.uy[R] - a.uy[L]) * idzc + 0.5 * ((a.tyz[L] - muL * (a.uy[R] - a.uy[g.id(i, j, km2)]) / spanL)
                                                           + (a.tyz[R] - muR * (a.uy[g.id(i, j, kp1)] - a.uy[L]) / spanR));
        fr = r * uz;
        fmx = r * uz * ux - txz;
        fmy = r * uz * uy - tyz;
        fmz = r * uz * uz + pr - tzz;
        fe = 0.5 * (s.eint[L] + s.eint[R]) * uz;
        if (nd > 0.0) {
            double cfast = std::sqrt(p.gamma * pr / std::max(r, 1e-8) + b2 / std::max(r, 1e-8)) + std::abs(uz);
            double al = 0.5 * nd * cfast;
            fr -= al * (s.rho[R] - s.rho[L]);
            fmx -= al * (s.mx[R] - s.mx[L]);
            fmy -= al * (s.my[R] - s.my[L]);
            fmz -= al * (s.mz[R] - s.mz[L]);
            fe -= al * (s.eint[R] - s.eint[L]);
        }
    };

    // Pass 1: z-fluxes (initialize interior rhs)
    #pragma omp parallel for collapse(2)
    for (int i = 1; i <= nx; ++i)
        for (int j = 1; j <= ny; ++j) {
            double hrL, hmxL, hmyL, hmzL, heL, hrR, hmxR, hmyR, hmzR, heR;
            flux_z(i, j, 1, hrL, hmxL, hmyL, hmzL, heL);
            for (int k = 1; k <= nz; ++k) {
                flux_z(i, j, k + 1, hrR, hmxR, hmyR, hmzR, heR);
                size_t c = g.id(i, j, k);
                double idz = 1.0 / g.dz[k];
                rhs.rho[c] = -(hrR - hrL) * idz;
                rhs.mx[c] = -(hmxR - hmxL) * idz;
                rhs.my[c] = -(hmyR - hmyL) * idz;
                rhs.mz[c] = -(hmzR - hmzL) * idz;
                rhs.eint[c] = -(heR - heL) * idz;
                hrL = hrR; hmxL = hmxR; hmyL = hmyR; hmzL = hmzR; heL = heR;
            }
        }
    // Pass 2: y-fluxes (accumulate into rhs)
    #pragma omp parallel for collapse(2)
    for (int i = 1; i <= nx; ++i)
        for (int k = 1; k <= nz; ++k) {
            double grL, gmxL, gmyL, gmzL, geL, grR, gmxR, gmyR, gmzR, geR;
            flux_y(i, 1, k, grL, gmxL, gmyL, gmzL, geL);
            for (int j = 1; j <= ny; ++j) {
                flux_y(i, j + 1, k, grR, gmxR, gmyR, gmzR, geR);
                size_t c = g.id(i, j, k);
                double idy = 1.0 / g.dy[j];
                rhs.rho[c] -= (grR - grL) * idy;
                rhs.mx[c] -= (gmxR - gmxL) * idy;
                rhs.my[c] -= (gmyR - gmyL) * idy;
                rhs.mz[c] -= (gmzR - gmzL) * idy;
                rhs.eint[c] -= (geR - geL) * idy;
                grL = grR; gmxL = gmxR; gmyL = gmyR; gmzL = gmzR; geL = geR;
            }
        }
    // Pass 3: x-fluxes (accumulate into rhs)
    #pragma omp parallel for collapse(2)
    for (int j = 1; j <= ny; ++j)
        for (int k = 1; k <= nz; ++k) {
            double frL, fmxL, fmyL, fmzL, feL, frR, fmxR, fmyR, fmzR, feR;
            flux_x(1, j, k, frL, fmxL, fmyL, fmzL, feL);
            for (int i = 1; i <= nx; ++i) {
                flux_x(i + 1, j, k, frR, fmxR, fmyR, fmzR, feR);
                size_t c = g.id(i, j, k);
                double idx = 1.0 / g.dx[i];
                rhs.rho[c] -= (frR - frL) * idx;
                rhs.mx[c] -= (fmxR - fmxL) * idx;
                rhs.my[c] -= (fmyR - fmyL) * idx;
                rhs.mz[c] -= (fmzR - fmzL) * idx;
                rhs.eint[c] -= (feR - feL) * idx;
                frL = frR; fmxL = fmxR; fmyL = fmyR; fmzL = fmzR; feL = feR;
            }
        }
    // Pass 4: source terms (J x B, -p div u + Q_Ohm + Q_visc, boundary & core Poynting flux)
    #pragma omp parallel for collapse(2) reduction(+:h_ohm,h_visc,p_bndy,p_wave,ho_core,hv_core,ho_rz,hv_rz,ho_wall,hv_wall,ho_cs,hv_cs,ho_exc,hv_exc,ho_par,ho_par_core,hv_comp,hv_vort,hv_cross,hv_comp_core,hv_vort_core,hv_cross_core)
    for (int i = 1; i <= nx; ++i)
        for (int j = 1; j <= ny; ++j)
            for (int k = 1; k <= nz; ++k) {
                size_t c = g.id(i, j, k);
                rhs.mx[c] += a.Jcy[c] * a.bccz[c] - a.Jcz[c] * a.bccy[c];
                rhs.my[c] += a.Jcz[c] * a.bccx[c] - a.Jcx[c] * a.bccz[c];
                rhs.mz[c] += a.Jcx[c] * a.bccy[c] - a.Jcy[c] * a.bccx[c];

                double divu = (a.ux[g.id(i + 1, j, k)] - a.ux[g.id(i - 1, j, k)]) / (g.xc[i + 1] - g.xc[i - 1])
                            + (a.uy[g.id(i, j + 1, k)] - a.uy[g.id(i, j - 1, k)]) / (g.yc[j + 1] - g.yc[j - 1])
                            + (a.uz[g.id(i, j, k + 1)] - a.uz[g.id(i, j, k - 1)]) / (g.zc[k + 1] - g.zc[k - 1]);
                rhs.eint[c] += -a.pres[c] * divu + a.q_ohm[c] + a.q_visc[c];

                double vol = g.dx[i] * g.dy[j] * g.dz[k];
                double qo_v = a.q_ohm[c] * vol;
                double qv_v = a.q_visc[c] * vol;
                h_ohm += qo_v;
                h_visc += qv_v;
                ho_par += a.q_ohm_par[c] * vol;
                double qvc_v = a.q_visc_comp[c] * vol;
                double qvv_v = a.q_visc_vort[c] * vol;
                double qvx_v = qv_v - qvc_v - qvv_v;
                hv_comp += qvc_v;
                hv_vort += qvv_v;
                hv_cross += qvx_v;

                bool in_xy_core = (std::abs(g.xc[i]) <= p.core_r && std::abs(g.yc[j]) <= p.core_r);
                bool in_core = (in_xy_core && std::abs(g.zc[k]) <= p.core_r);
                if (in_core) {
                    ho_core += qo_v; hv_core += qv_v;
                    ho_par_core += a.q_ohm_par[c] * vol;
                    hv_comp_core += qvc_v; hv_vort_core += qvv_v; hv_cross_core += qvx_v;
                }
                if (in_xy_core && std::abs(g.zc[k]) <= 0.8) { ho_rz += qo_v; hv_rz += qv_v; }
                if (std::abs(g.zc[k]) >= z_wall_thr) { ho_wall += qo_v; hv_wall += qv_v; }
                double jmag = std::sqrt(a.Jcx[c] * a.Jcx[c] + a.Jcy[c] * a.Jcy[c] + a.Jcz[c] * a.Jcz[c]);
                if (j_cs_thr > 1e-10 && jmag >= j_cs_thr) { ho_cs += qo_v; hv_cs += qv_v; }
                if (Jmax_init > 1e-10 && jmag > Jmax_init) { ho_exc += qo_v; hv_exc += qv_v; }

                // Boundary Poynting + viscous work injected at z = +/- Lz for driven mode
                if (p.mode_id == 1 && (k == 1 || k == nz)) {
                    double sgn = (k == nz) ? +1.0 : -1.0; // outward normal
                    // Inward Poynting flux = - (E x B)_z * sgn * dx*dy; approximate at face
                    double bx0, by0, bz0;
                    B_pot(p, g.xc[i], g.yc[j], (k == nz ? p.Lz : -p.Lz), bx0, by0, bz0);
                    int kf = (k == nz) ? (nz + 1) : 1;
                    int kin = (k == nz) ? (nz - 1) : 2;
                    double efx = 0.5 * (a.Ex[a.iex(g, i, j, kf)] + a.Ex[a.iex(g, i, j + 1, kf)]);
                    double efy = 0.5 * (a.Ey[a.iey(g, i, j, kf)] + a.Ey[a.iey(g, i + 1, j, kf)]);
                    double bfx_k = 0.5 * (s.Bx[s.ibx(g, i, j, k)] + s.Bx[s.ibx(g, i + 1, j, k)]);
                    double bfx_in = 0.5 * (s.Bx[s.ibx(g, i, j, kin)] + s.Bx[s.ibx(g, i + 1, j, kin)]);
                    double bfy_k = 0.5 * (s.By[s.iby(g, i, j, k)] + s.By[s.iby(g, i, j + 1, k)]);
                    double bfy_in = 0.5 * (s.By[s.iby(g, i, j, kin)] + s.By[s.iby(g, i, j + 1, kin)]);
                    // Linear extrapolation of perturbed B1 from cell centers k, kin to wall face z = +/- Lz
                    double bfx = bx0 + 1.5 * bfx_k - 0.5 * bfx_in;
                    double bfy = by0 + 1.5 * bfy_k - 0.5 * bfy_in;
                    double Sz = efx * bfy - efy * bfx;
                    double uxw, uyw;
                    boundary_shear(p, g.xc[i], g.yc[j], sgn, t, uxw, uyw);
                    double Wv = uxw * a.txz[c] + uyw * a.tyz[c];
                    p_bndy += (-sgn * Sz + sgn * Wv) * g.dx[i] * g.dy[j];
                }
                // Outward perturbed Poynting flux leaving core cube [-core_r, core_r]^3
                if (in_core) {
                    auto S_vec = [&](int ii, int jj, int kk, double& Sx, double& Sy, double& Sz) {
                        size_t cc = g.id(ii, jj, kk);
                        double bx0, by0, bz0;
                        B_pot(p, g.xc[ii], g.yc[jj], g.zc[kk], bx0, by0, bz0);
                        double dbx = a.bccx[cc] - bx0, dby = a.bccy[cc] - by0, dbz = a.bccz[cc] - bz0;
                        double ex = -(a.uy[cc] * a.bccz[cc] - a.uz[cc] * a.bccy[cc]);
                        double ey = -(a.uz[cc] * a.bccx[cc] - a.ux[cc] * a.bccz[cc]);
                        double ez = -(a.ux[cc] * a.bccy[cc] - a.uy[cc] * a.bccx[cc]);
                        Sx = ey * dbz - ez * dby; Sy = ez * dbx - ex * dbz; Sz = ex * dby - ey * dbx;
                    };
                    double sx0, sy0, sz0;
                    if (i > 1 && std::abs(g.xc[i - 1]) > p.core_r) { S_vec(i, j, k, sx0, sy0, sz0); p_wave += -sx0 * g.dy[j] * g.dz[k]; }
                    if (i < nx && std::abs(g.xc[i + 1]) > p.core_r) { S_vec(i, j, k, sx0, sy0, sz0); p_wave += sx0 * g.dy[j] * g.dz[k]; }
                    if (j > 1 && std::abs(g.yc[j - 1]) > p.core_r) { S_vec(i, j, k, sx0, sy0, sz0); p_wave += -sy0 * g.dx[i] * g.dz[k]; }
                    if (j < ny && std::abs(g.yc[j + 1]) > p.core_r) { S_vec(i, j, k, sx0, sy0, sz0); p_wave += sy0 * g.dx[i] * g.dz[k]; }
                    if (k > 1 && std::abs(g.zc[k - 1]) > p.core_r) { S_vec(i, j, k, sx0, sy0, sz0); p_wave += -sz0 * g.dx[i] * g.dy[j]; }
                    if (k < nz && std::abs(g.zc[k + 1]) > p.core_r) { S_vec(i, j, k, sx0, sy0, sz0); p_wave += sz0 * g.dx[i] * g.dy[j]; }
                }
            }

    // Evans-Hawley Constrained Transport: dB/dt = -curl(E) on staggered faces
    #pragma omp parallel for collapse(2)
    for (int i = 1; i <= nx + 1; ++i)
        for (int j = 1; j <= ny; ++j)
            for (int k = 1; k <= nz; ++k) {
                double dEzdy = (a.Ez[a.iez(g, i, j + 1, k)] - a.Ez[a.iez(g, i, j, k)]) / g.dy[j];
                double dEydz = (a.Ey[a.iey(g, i, j, k + 1)] - a.Ey[a.iey(g, i, j, k)]) / g.dz[k];
                rhs.Bx[rhs.ibx(g, i, j, k)] = -(dEzdy - dEydz);
            }
    #pragma omp parallel for collapse(2)
    for (int i = 1; i <= nx; ++i)
        for (int j = 1; j <= ny + 1; ++j)
            for (int k = 1; k <= nz; ++k) {
                double dExdz = (a.Ex[a.iex(g, i, j, k + 1)] - a.Ex[a.iex(g, i, j, k)]) / g.dz[k];
                double dEzdx = (a.Ez[a.iez(g, i + 1, j, k)] - a.Ez[a.iez(g, i, j, k)]) / g.dx[i];
                rhs.By[rhs.iby(g, i, j, k)] = -(dExdz - dEzdx);
            }
    #pragma omp parallel for collapse(2)
    for (int i = 1; i <= nx; ++i)
        for (int j = 1; j <= ny; ++j)
            for (int k = 1; k <= nz + 1; ++k) {
                double dEydx = (a.Ey[a.iey(g, i + 1, j, k)] - a.Ey[a.iey(g, i, j, k)]) / g.dx[i];
                double dExdy = (a.Ex[a.iex(g, i, j + 1, k)] - a.Ex[a.iex(g, i, j, k)]) / g.dy[j];
                rhs.Bz[rhs.ibz(g, i, j, k)] = -(dEydx - dExdy);
            }

    if (!p.out_prof.empty()) {
        for (int k = 1; k <= nz; ++k) {
            double oz = 0.0, vz = 0.0;
            for (int i = 1; i <= nx; ++i)
                for (int j = 1; j <= ny; ++j) {
                    size_t c = g.id(i, j, k);
                    double area = g.dx[i] * g.dy[j];
                    oz += a.q_ohm[c] * area;
                    vz += a.q_visc[c] * area;
                }
            sd.ho_z[k - 1] = oz;
            sd.hv_z[k - 1] = vz;
        }
    }
    sd.ho_core = ho_core; sd.hv_core = hv_core;
    sd.ho_rz = ho_rz; sd.hv_rz = hv_rz;
    sd.ho_wall = ho_wall; sd.hv_wall = hv_wall;
    sd.ho_cs = ho_cs; sd.hv_cs = hv_cs;
    sd.ho_exc = ho_exc; sd.hv_exc = hv_exc;
    sd.ho_par = ho_par; sd.ho_par_core = ho_par_core;
    sd.hv_comp = hv_comp; sd.hv_vort = hv_vort; sd.hv_cross = hv_cross;
    sd.hv_comp_core = hv_comp_core; sd.hv_vort_core = hv_vort_core; sd.hv_cross_core = hv_cross_core;
    dH_ohm = h_ohm; dH_visc = h_visc; dP_wave_core = p_wave; dP_bndy = p_bndy;
}

double compute_dt(const Grid& g, const Params& p, const State& s, const Aux& a) {
    double max_rate = 0.0;
    #pragma omp parallel for collapse(2) reduction(max:max_rate)
    for (int i = 1; i <= g.nx; ++i)
        for (int j = 1; j <= g.ny; ++j)
            for (int k = 1; k <= g.nz; ++k) {
                size_t c = g.id(i, j, k);
                double r = std::max(s.rho[c], 1e-8);
                double b2 = a.bccx[c] * a.bccx[c] + a.bccy[c] * a.bccy[c] + a.bccz[c] * a.bccz[c];
                double cf = std::sqrt((p.gamma * a.pres[c] + b2) / r);
                double rate = (std::abs(a.ux[c]) + cf) / g.dx[i]
                            + (std::abs(a.uy[c]) + cf) / g.dy[j]
                            + (std::abs(a.uz[c]) + cf) / g.dz[k];
                max_rate = std::max(max_rate, rate);
            }
    double dt_adv = p.cfl / std::max(max_rate, 1e-12);
    double diff = std::max(p.eta, p.nu);
    double dt_dif = (diff > 0.0) ? (0.12 * g.dmin * g.dmin / diff) : 1e10;
    return std::min(dt_adv, dt_dif);
}

// Trilinear interpolation on non-uniform cell-centered grid
bool interp_vec(const Grid& g, const std::vector<double>& vx, const std::vector<double>& vy, const std::vector<double>& vz,
                double x, double y, double z, double& ox, double& oy, double& oz) {
    if (x <= g.xc[1] || x >= g.xc[g.nx] || y <= g.yc[1] || y >= g.yc[g.ny] || z <= g.zc[1] || z >= g.zc[g.nz])
        return false;
    int i = int(std::upper_bound(g.xc.begin() + 1, g.xc.begin() + g.nx, x) - g.xc.begin()) - 1;
    int j = int(std::upper_bound(g.yc.begin() + 1, g.yc.begin() + g.ny, y) - g.yc.begin()) - 1;
    int k = int(std::upper_bound(g.zc.begin() + 1, g.zc.begin() + g.nz, z) - g.zc.begin()) - 1;
    double u = (x - g.xc[i]) / (g.xc[i + 1] - g.xc[i]);
    double v = (y - g.yc[j]) / (g.yc[j + 1] - g.yc[j]);
    double w = (z - g.zc[k]) / (g.zc[k + 1] - g.zc[k]);
    auto tr = [&](const std::vector<double>& f) {
        double c00 = f[g.id(i, j, k)] * (1 - u) + f[g.id(i + 1, j, k)] * u;
        double c10 = f[g.id(i, j + 1, k)] * (1 - u) + f[g.id(i + 1, j + 1, k)] * u;
        double c01 = f[g.id(i, j, k + 1)] * (1 - u) + f[g.id(i + 1, j, k + 1)] * u;
        double c11 = f[g.id(i, j + 1, k + 1)] * (1 - u) + f[g.id(i + 1, j + 1, k + 1)] * u;
        double c0 = c00 * (1 - v) + c10 * v;
        double c1 = c01 * (1 - v) + c11 * v;
        return c0 * (1 - w) + c1 * w;
    };
    ox = tr(vx); oy = tr(vy); oz = tr(vz);
    return true;
}

// Compute Phi_max = max |int eta J_par dl| via RK4 field-line tracing from z=0 midplane
double compute_phi_max(const Grid& g, const Params& p, const Aux& a) {
    if (p.eta <= 0.0 || p.mode == "alfven") return 0.0;
    int ns = p.n_seed;
    double sr = std::min(p.core_r * 1.4, std::min(p.Lx, p.Ly) * 0.8);
    double ds = 0.6 * g.dmin;
    int max_steps = int(6.0 * p.Lz / ds);
    double phi_best = 0.0;
    #pragma omp parallel for collapse(2) reduction(max:phi_best)
    for (int si = 0; si < ns; ++si)
        for (int sj = 0; sj < ns; ++sj) {
            double x0 = -sr + 2.0 * sr * (si + 0.5) / ns;
            double y0 = -sr + 2.0 * sr * (sj + 0.5) / ns;
            double phi = 0.0;
            for (int dir = -1; dir <= 1; dir += 2) {
                double x = x0, y = y0, z = 0.0;
                double sgn = double(dir);
                for (int st = 0; st < max_steps; ++st) {
                    double bx, by, bz, jx, jy, jz;
                    if (!interp_vec(g, a.bccx, a.bccy, a.bccz, x, y, z, bx, by, bz)) break;
                    double bm = std::sqrt(bx * bx + by * by + bz * bz);
                    if (bm < 1e-8) break;
                    interp_vec(g, a.Jcx, a.Jcy, a.Jcz, x, y, z, jx, jy, jz);
                    double epar = p.eta * (jx * bx + jy * by + jz * bz) / bm;
                    // RK4 unit-b step
                    double k1x = sgn * bx / bm, k1y = sgn * by / bm, k1z = sgn * bz / bm;
                    double b2x, b2y, b2z;
                    if (!interp_vec(g, a.bccx, a.bccy, a.bccz, x + 0.5 * ds * k1x, y + 0.5 * ds * k1y, z + 0.5 * ds * k1z, b2x, b2y, b2z)) break;
                    double b2m = std::sqrt(b2x * b2x + b2y * b2y + b2z * b2z); if (b2m < 1e-8) break;
                    double k2x = sgn * b2x / b2m, k2y = sgn * b2y / b2m, k2z = sgn * b2z / b2m;
                    double b3x, b3y, b3z;
                    if (!interp_vec(g, a.bccx, a.bccy, a.bccz, x + 0.5 * ds * k2x, y + 0.5 * ds * k2y, z + 0.5 * ds * k2z, b3x, b3y, b3z)) break;
                    double b3m = std::sqrt(b3x * b3x + b3y * b3y + b3z * b3z); if (b3m < 1e-8) break;
                    double k3x = sgn * b3x / b3m, k3y = sgn * b3y / b3m, k3z = sgn * b3z / b3m;
                    double b4x, b4y, b4z;
                    if (!interp_vec(g, a.bccx, a.bccy, a.bccz, x + ds * k3x, y + ds * k3y, z + ds * k3z, b4x, b4y, b4z)) break;
                    double b4m = std::sqrt(b4x * b4x + b4y * b4y + b4z * b4z); if (b4m < 1e-8) break;
                    double k4x = sgn * b4x / b4m, k4y = sgn * b4y / b4m, k4z = sgn * b4z / b4m;
                    // Both legs carry +: on dir=-1, u=-s reverses ds=-du and cancels limit reversal!
                    phi += epar * ds;
                    x += (ds / 6.0) * (k1x + 2 * k2x + 2 * k3x + k4x);
                    y += (ds / 6.0) * (k1y + 2 * k2y + 2 * k3y + k4y);
                    z += (ds / 6.0) * (k1z + 2 * k2z + 2 * k3z + k4z);
                }
            }
            phi_best = std::max(phi_best, std::abs(phi));
        }
    return phi_best;
}

void diagnostics(const Grid& g, const Params& p, const State& s, const Aux& a,
                 double& EB, double& EK, double& Eint, double& divB_max,
                 double& Jmax, double& P_ohm, double& P_visc,
                 double& L_dim, double& w_dim, double& d_dim, double& umax) {
    (void)p;
    double eb = 0, ek = 0, ei = 0, db = 0, jm = 0, po = 0, pv = 0, um = 0;
    #pragma omp parallel for collapse(2) reduction(+:eb,ek,ei,po,pv) reduction(max:db,jm,um)
    for (int i = 1; i <= g.nx; ++i)
        for (int j = 1; j <= g.ny; ++j)
            for (int k = 1; k <= g.nz; ++k) {
                size_t c = g.id(i, j, k);
                double vol = g.dx[i] * g.dy[j] * g.dz[k];
                double b2 = a.bccx[c] * a.bccx[c] + a.bccy[c] * a.bccy[c] + a.bccz[c] * a.bccz[c];
                double u2 = a.ux[c] * a.ux[c] + a.uy[c] * a.uy[c] + a.uz[c] * a.uz[c];
                eb += 0.5 * b2 * vol;
                ek += 0.5 * s.rho[c] * u2 * vol;
                ei += s.eint[c] * vol;
                po += a.q_ohm[c] * vol;
                pv += a.q_visc[c] * vol;
                double d = std::abs((s.Bx[s.ibx(g, i + 1, j, k)] - s.Bx[s.ibx(g, i, j, k)]) / g.dx[i]
                                  + (s.By[s.iby(g, i, j + 1, k)] - s.By[s.iby(g, i, j, k)]) / g.dy[j]
                                  + (s.Bz[s.ibz(g, i, j, k + 1)] - s.Bz[s.ibz(g, i, j, k)]) / g.dz[k]);
                db = std::max(db, d);
                jm = std::max(jm, std::sqrt(a.Jcx[c] * a.Jcx[c] + a.Jcy[c] * a.Jcy[c] + a.Jcz[c] * a.Jcz[c]));
                um = std::max(um, std::sqrt(u2));
            }
    EB = eb; EK = ek; Eint = ei; divB_max = db; Jmax = jm; P_ohm = po; P_visc = pv; umax = um;

    // Diffusion-region dimensions (L along z, w/d from horizontal bounding extent at |J| >= 0.5 Jmax)
    double thr = 0.5 * jm;
    double zmin_j = 1e30, zmax_j = -1e30;
    double mxx = 0, myy = 0, mxy = 0, wsum = 0;
    if (jm > 1e-10) {
        #pragma omp parallel for collapse(2) reduction(+:mxx,myy,mxy,wsum) reduction(min:zmin_j) reduction(max:zmax_j)
        for (int i = 1; i <= g.nx; ++i)
            for (int j = 1; j <= g.ny; ++j)
                for (int k = 1; k <= g.nz; ++k) {
                    size_t c = g.id(i, j, k);
                    double jmag = std::sqrt(a.Jcx[c] * a.Jcx[c] + a.Jcy[c] * a.Jcy[c] + a.Jcz[c] * a.Jcz[c]);
                    if (jmag >= thr) {
                        zmin_j = std::min(zmin_j, g.zc[k]);
                        zmax_j = std::max(zmax_j, g.zc[k]);
                        double wt = jmag * g.dx[i] * g.dy[j] * g.dz[k];
                        mxx += wt * g.xc[i] * g.xc[i];
                        myy += wt * g.yc[j] * g.yc[j];
                        mxy += wt * g.xc[i] * g.yc[j];
                        wsum += wt;
                    }
                }
    }
    if (wsum > 0.0 && zmax_j >= zmin_j) {
        L_dim = (zmax_j - zmin_j);
        mxx /= wsum; myy /= wsum; mxy /= wsum;
        double tr = mxx + myy, disc = std::sqrt(std::max(0.0, (mxx - myy) * (mxx - myy) + 4 * mxy * mxy));
        double lmax = 0.5 * (tr + disc), lmin = std::max(0.0, 0.5 * (tr - disc));
        // Full width = 2*sqrt(3)*sigma_principal (exact for uniform rectangle of side w, d!)
        w_dim = 2.0 * std::sqrt(3.0 * lmax);
        d_dim = 2.0 * std::sqrt(3.0 * lmin);
    } else {
        L_dim = w_dim = d_dim = 0.0;
    }
}

void add_scaled(State& dst, const State& base, const State& k, double dt) {
    size_t n = dst.rho.size();
    #pragma omp parallel for
    for (size_t i = 0; i < n; ++i) {
        dst.rho[i] = std::max(1e-6, base.rho[i] + dt * k.rho[i]);
        dst.mx[i] = base.mx[i] + dt * k.mx[i];
        dst.my[i] = base.my[i] + dt * k.my[i];
        dst.mz[i] = base.mz[i] + dt * k.mz[i];
        dst.eint[i] = std::max(1e-9, base.eint[i] + dt * k.eint[i]);
    }
    size_t nbx = dst.Bx.size(), nby = dst.By.size(), nbz = dst.Bz.size();
    #pragma omp parallel for
    for (size_t i = 0; i < nbx; ++i) dst.Bx[i] = base.Bx[i] + dt * k.Bx[i];
    #pragma omp parallel for
    for (size_t i = 0; i < nby; ++i) dst.By[i] = base.By[i] + dt * k.By[i];
    #pragma omp parallel for
    for (size_t i = 0; i < nbz; ++i) dst.Bz[i] = base.Bz[i] + dt * k.Bz[i];
}

int main(int argc, char** argv) {
    Params p = parse_args(argc, argv);
#ifdef _OPENMP
    omp_set_num_threads(p.n_threads);
#endif
    double brms = (p.geom == "alfven" || p.geom == "uniform") ? 1.0 : compute_Brms_core(p);
    p.B0 = 1.0 / brms; // normalize so B_rms_core = 1.0 across null, sep, qsl!
    double p0 = 0.5 * p.beta * 1.0;

    Grid g; g.init(p);
    State s, s1, k1, k2;
    s.alloc(g); s1.alloc(g); k1.alloc(g); k2.alloc(g);
    Aux a; a.alloc(g);

    // Initialize state
    for (int i = 0; i < g.sx; ++i)
        for (int j = 0; j < g.sy; ++j)
            for (int k = 0; k < g.sz; ++k) {
                size_t c = g.id(i, j, k);
                s.rho[c] = 1.0;
                s.eint[c] = p0 / (p.gamma - 1.0);
                if (p.mode == "alfven") {
                    double k0 = 2.0 * M_PI / (2.0 * p.Lz);
                    s.my[c] = 1e-3 * std::sin(k0 * g.zc[k]);
                }
            }
    // Initialize staggered perturbed field B1 = B - B_pot (exact curl of A_z for relax, 0 otherwise!)
    for (int i = 0; i < s.nsx; ++i)
        for (int j = 0; j < g.sy; ++j)
            for (int k = 0; k < g.sz; ++k) {
                double b1x = 0.0;
                if (p.mode == "relax") {
                    double dy2 = 0.5 * g.dy[j];
                    b1x = (pert_Az(p, g.xf[i], g.yc[j] + dy2, g.zc[k]) - pert_Az(p, g.xf[i], g.yc[j] - dy2, g.zc[k])) / g.dy[j];
                }
                s.Bx[s.ibx(g, i, j, k)] = b1x;
            }
    for (int i = 0; i < g.sx; ++i)
        for (int j = 0; j < s.nsy; ++j)
            for (int k = 0; k < g.sz; ++k) {
                double b1y = 0.0;
                if (p.mode == "relax") {
                    double dx2 = 0.5 * g.dx[i];
                    b1y = -(pert_Az(p, g.xc[i] + dx2, g.yf[j], g.zc[k]) - pert_Az(p, g.xc[i] - dx2, g.yf[j], g.zc[k])) / g.dx[i];
                }
                s.By[s.iby(g, i, j, k)] = b1y;
            }
    for (int i = 0; i < g.sx; ++i)
        for (int j = 0; j < g.sy; ++j)
            for (int k = 0; k < s.nsz; ++k) {
                s.Bz[s.ibz(g, i, j, k)] = 0.0;
            }

    apply_bcs(g, p, s, 0.0);
    compute_aux(g, p, s, a, 0.0);
    double EB0, EK0, Ei0, divB0, Jmax0, Po0, Pv0, L0, w0, d0, um0;
    diagnostics(g, p, s, a, EB0, EK0, Ei0, divB0, Jmax0, Po0, Pv0, L0, w0, d0, um0);
    double Etot0 = EB0 + EK0 + Ei0;

    std::ofstream meta(p.out_meta);
    meta << "geom=" << p.geom << " mode=" << p.mode << " nx=" << p.nx << " ny=" << p.ny << " nz=" << p.nz
         << " dmin=" << g.dmin << " B0=" << p.B0 << " bg=" << p.bg << " beta=" << p.beta << " p0=" << p0
         << " eta=" << p.eta << " nu=" << p.nu << " a0=" << p.a0 << " u0=" << p.u0 << " num_damp=" << p.num_damp
         << " EB0=" << EB0 << " EK0=" << EK0 << " Ei0=" << Ei0 << " divB0=" << divB0 << "\n";
    meta.close();

    std::ofstream csv(p.out_csv);
    csv << "t,EB,EK,Eint,Etot,dEtot_rel,H_ohm,H_visc,E_wave_core,W_bndy,P_ohm,P_visc,Jmax,Phi_max,L,w,d,divB_max,umax,"
        << "H_ohm_core,H_visc_core,H_ohm_rz,H_visc_rz,H_ohm_wall,H_visc_wall,H_ohm_cs,H_visc_cs,H_ohm_exc,H_visc_exc,H_ohm_par,H_ohm_par_core,H_visc_comp,H_visc_vort,H_visc_cross,H_visc_comp_core,H_visc_vort_core,H_visc_cross_core\n";

    double t = 0.0, t_next = 0.0;
    double H_ohm = 0.0, H_visc = 0.0, E_wave = 0.0, W_bndy = 0.0;
    SiteDiag sd_tot, sd1, sd2;
    sd_tot.init(g.nz);
    int step = 0;

    while (true) {
        if (t >= t_next - 1e-12 || t >= p.t_end - 1e-12) {
            compute_aux(g, p, s, a, t);
            double EB, EK, Ei, db, jm, po, pv, Ld, wd, dd, um;
            diagnostics(g, p, s, a, EB, EK, Ei, db, jm, po, pv, Ld, wd, dd, um);
            double phi = compute_phi_max(g, p, a);
            double Etot = EB + EK + Ei;
            double dE_rel = (Etot - Etot0 - W_bndy) / std::max(Etot0, 1e-12);
            csv << t << "," << EB << "," << EK << "," << Ei << "," << Etot << "," << dE_rel << ","
                << H_ohm << "," << H_visc << "," << E_wave << "," << W_bndy << ","
                << po << "," << pv << "," << jm << "," << phi << ","
                << Ld << "," << wd << "," << dd << "," << db << "," << um << ","
                << sd_tot.ho_core << "," << sd_tot.hv_core << ","
                << sd_tot.ho_rz << "," << sd_tot.hv_rz << ","
                << sd_tot.ho_wall << "," << sd_tot.hv_wall << ","
                << sd_tot.ho_cs << "," << sd_tot.hv_cs << ","
                << sd_tot.ho_exc << "," << sd_tot.hv_exc << ","
                << sd_tot.ho_par << "," << sd_tot.ho_par_core << ","
                << sd_tot.hv_comp << "," << sd_tot.hv_vort << "," << sd_tot.hv_cross << ","
                << sd_tot.hv_comp_core << "," << sd_tot.hv_vort_core << "," << sd_tot.hv_cross_core << "\n";
            csv.flush();
            if (step == 0 || t >= p.t_end - 1e-12) {
                std::printf("[step %5d t=%.3f] EB=%.6f EK=%.6e Ei=%.6f Ho=%.4e Hv=%.4e dEr=%.2e Jm=%.3f Phi=%.4e divB=%.2e | core:(%.4e,%.4e) wall:(%.4e,%.4e) cs:(%.4e,%.4e)\n",
                            step, t, EB, EK, Ei, H_ohm, H_visc, dE_rel, jm, phi, db,
                            sd_tot.ho_core, sd_tot.hv_core, sd_tot.ho_wall, sd_tot.hv_wall, sd_tot.ho_cs, sd_tot.hv_cs);
                std::fflush(stdout);
            }
            t_next += p.dt_out;
        }
        if (t >= p.t_end - 1e-12) break;

        compute_aux(g, p, s, a, t);
        double dt = compute_dt(g, p, s, a);
        if (t + dt > p.t_end) dt = p.t_end - t;
        // RK2 Heun
        double o1, v1, w1, b1, o2, v2, w2, b2;
        compute_rhs(g, p, s, a, k1, t, Jmax0, o1, v1, w1, b1, sd1);
        add_scaled(s1, s, k1, dt);
        apply_bcs(g, p, s1, t + dt);
        compute_aux(g, p, s1, a, t + dt);
        compute_rhs(g, p, s1, a, k2, t + dt, Jmax0, o2, v2, w2, b2, sd2);
        // Average k1 and k2
        size_t n = s.rho.size();
        #pragma omp parallel for
        for (size_t i = 0; i < n; ++i) {
            s.rho[i] = std::max(1e-6, s.rho[i] + 0.5 * dt * (k1.rho[i] + k2.rho[i]));
            s.mx[i] += 0.5 * dt * (k1.mx[i] + k2.mx[i]);
            s.my[i] += 0.5 * dt * (k1.my[i] + k2.my[i]);
            s.mz[i] += 0.5 * dt * (k1.mz[i] + k2.mz[i]);
            s.eint[i] = std::max(1e-9, s.eint[i] + 0.5 * dt * (k1.eint[i] + k2.eint[i]));
        }
        size_t nbx = s.Bx.size(), nby = s.By.size(), nbz = s.Bz.size();
        #pragma omp parallel for
        for (size_t i = 0; i < nbx; ++i) s.Bx[i] += 0.5 * dt * (k1.Bx[i] + k2.Bx[i]);
        #pragma omp parallel for
        for (size_t i = 0; i < nby; ++i) s.By[i] += 0.5 * dt * (k1.By[i] + k2.By[i]);
        #pragma omp parallel for
        for (size_t i = 0; i < nbz; ++i) s.Bz[i] += 0.5 * dt * (k1.Bz[i] + k2.Bz[i]);
        apply_bcs(g, p, s, t + dt);

        H_ohm += 0.5 * dt * (o1 + o2);
        H_visc += 0.5 * dt * (v1 + v2);
        E_wave += 0.5 * dt * (w1 + w2);
        W_bndy += 0.5 * dt * (b1 + b2);
        sd_tot.add_scaled(sd1, sd2, 0.5 * dt);
        t += dt;
        step++;
    }
    if (!p.out_prof.empty()) {
        std::ofstream pf(p.out_prof);
        pf << "zc,dz,H_ohm_per_z,H_visc_per_z\n";
        for (int k = 1; k <= g.nz; ++k) {
            pf << g.zc[k] << "," << g.dz[k] << "," << sd_tot.ho_z[k - 1] << "," << sd_tot.hv_z[k - 1] << "\n";
        }
    }
    return 0;
}
