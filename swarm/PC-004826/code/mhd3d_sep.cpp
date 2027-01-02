// mhd3d_sep.cpp — Stretched-grid 3D compressible resistive-viscous MHD solver
// with Evans-Hawley Constrained Transport (div B = 0 to machine precision),
// explicit uniform resistivity eta & compressible Newtonian viscosity nu,
// exact positive-definite Ohmic (Q_Ohm = eta |J|^2) and viscous (Q_visc = tau:S)
// heating diagnostics, internal-energy evolution (safe at low beta = 0.05) with
// total-energy residual audit, Poynting/kinetic flux leaving inner core,
// centroid-subtracted single-connected-component diffusion-region (L, w, d)
// extractor, curvature-adaptive 4th-order RK4 Phi = max |int E_par dl| with
// log-polar near-null refinement, and exact inter-null axis Phi_sep integration.
//
// Build: g++ -O3 -march=native -fopenmp -std=c++17 -Wall -Wextra mhd3d_sep.cpp -o mhd3d_sep -lm
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <queue>
#include <sstream>
#include <string>
#include <tuple>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

struct Params {
    int nx = 64, ny = 64, nz = 64;
    double Lx = 1.5, Ly = 1.5, Lz = 2.0;
    double sx = 1.8, sy = 1.8, sz = 1.0; // sinh stretching parameters (0 = uniform)
    std::string geom = "sep";            // null | sep | qsl | alfven
    std::string mode = "relax";          // relax | driven | driven_side | eq | alfven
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
    double rd = 0.55;                    // driven_side Gaussian driving radius
    double zdrv = 0.7;                   // driven_side z-center (null spine footpoint)
    double t_ramp = 0.5;                 // driven-mode ramp time
    double t_end = 4.0;
    double cfl = 0.30;
    double dt_out = 0.1;
    double core_r = 0.6;                 // inner core box for Poynting wave flux
    double num_damp = 0.0;               // optional gentle Rusanov coeff (0 = pure central)
    int n_seed = 31;                     // Phi = max|int E_par dl| seed grid (n_seed x n_seed)
    double phi_ds_fac = 1.0;             // step-size scale for Phi tracing (1.0=default, <1=finer)
    std::string out_csv = "diag.csv";
    std::string out_meta = "meta.txt";
    int n_threads = 1;
    int geom_id = 1; // 0=null,1=sep,2=qsl,3=alfven
    int mode_id = 0; // 0=relax,1=driven,2=driven_side,3=eq,4=alfven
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
        else if (k == "--rd") p.rd = arg_d(v);
        else if (k == "--zdrv") p.zdrv = arg_d(v);
        else if (k == "--t_ramp") p.t_ramp = arg_d(v);
        else if (k == "--t_end") p.t_end = arg_d(v);
        else if (k == "--cfl") p.cfl = arg_d(v);
        else if (k == "--dt_out") p.dt_out = arg_d(v);
        else if (k == "--core_r") p.core_r = arg_d(v);
        else if (k == "--num_damp") p.num_damp = arg_d(v);
        else if (k == "--n_seed") p.n_seed = arg_i(v);
        else if (k == "--phi_ds_fac") p.phi_ds_fac = arg_d(v);
        else if (k == "--out_csv") p.out_csv = v;
        else if (k == "--out_meta") p.out_meta = v;
        else if (k == "--threads") p.n_threads = arg_i(v);
        else { std::cerr << "Unknown arg: " << k << "\n"; std::exit(1); }
    }
    if (p.geom == "null") p.geom_id = 0;
    else if (p.geom == "sep") p.geom_id = 1;
    else if (p.geom == "qsl") p.geom_id = 2;
    else p.geom_id = 3;
    if (p.mode == "relax") p.mode_id = 0;
    else if (p.mode == "driven") p.mode_id = 1;
    else if (p.mode == "driven_side") p.mode_id = 2;
    else if (p.mode == "eq") p.mode_id = 3;
    else p.mode_id = 4;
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
    std::vector<double> rho, mx, my, mz, eint;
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
void B_pot(const Params& p, double x, double y, double z, double& bx, double& by, double& bz) {
    if (p.geom_id == 0) {
        bx = p.B0 * x;
        by = p.B0 * y;
        bz = -2.0 * p.B0 * z;
    } else if (p.geom_id == 1) {
        // Nulls at (0, 0, +/- z0):
        //   Upper null (0, 0, +z0): spine along y, fan plane y=0 (xz-plane)
        //   Lower null (0, 0, -z0): spine along x, fan plane x=0 (yz-plane)
        //   Inter-null separator: x=y=0, |z| < z0 (intersection of the two fan planes)
        bx = p.B0 * (x * (p.z0 - z) + p.alpha * x);
        by = p.B0 * (y * (-p.z0 - z) - p.alpha * y);
        bz = p.B0 * (z * z - p.z0 * p.z0 - 0.5 * (x * x + y * y));
    } else if (p.geom_id == 2) {
        bx = p.B0 * y;
        by = p.B0 * x;
        bz = p.B0 * p.bg;
    } else { // alfven test: uniform Bz=1
        bx = 0.0; by = 0.0; bz = 1.0;
    }
}

double pert_Az(const Params& p, double x, double y, double z) {
    if (p.mode_id != 0) return 0.0;
    double r2 = (x * x + y * y) / (p.w0 * p.w0);
    double z2 = (z * z) / (p.h0 * p.h0);
    return p.a0 * std::exp(-r2 - z2);
}

// Driven boundary shear flow at z = +/- Lz (mode == "driven", used for null & qsl)
void boundary_shear(const Params& p, double x, double y, double sgn_z, double t, double& ux, double& uy) {
    if (p.mode_id != 1) { ux = 0.0; uy = 0.0; return; }
    double ramp = (p.t_ramp > 0.0) ? std::tanh(t / p.t_ramp) : 1.0;
    double env = std::exp(-(x * x + y * y) / (0.65 * 0.65));
    double tx = std::cos(0.5 * M_PI * std::min(1.0, std::abs(x) / p.Lx));
    double ty = std::cos(0.5 * M_PI * std::min(1.0, std::abs(y) / p.Ly));
    double amp = p.u0 * ramp * env * tx * tx * ty * ty * sgn_z;
    if (p.geom_id == 0) {
        ux = amp; uy = 0.0;
    } else {
        ux = amp; uy = -amp * 0.25;
    }
}

// Side-wall spine-shearing driving on x = +/- Lx and y = +/- Ly (mode == "driven_side")
// Couples directly to field lines passing through the inter-null separator (|z| < z0),
// injecting constructive E_z > 0 from all four spine footpoints with exact 180-deg symmetry
// about the line (x=y, z=0).
void boundary_shear_x(const Params& p, double y, double z, double sgn_x, double t, double& uy, double& uz) {
    uy = 0.0; uz = 0.0;
    if (p.mode_id != 2) return;
    double ramp = (p.t_ramp > 0.0) ? std::tanh(t / p.t_ramp) : 1.0;
    double dz = z + p.zdrv; // lower null spine exits x = +/- Lx near z = -z0
    double env = std::exp(-(y * y + dz * dz) / (p.rd * p.rd));
    double ty = std::cos(0.5 * M_PI * std::min(1.0, std::abs(y) / p.Ly));
    double tz = std::cos(0.5 * M_PI * std::min(1.0, std::abs(z) / p.Lz));
    uy = p.u0 * ramp * env * ty * ty * tz * tz * sgn_x;
}

void boundary_shear_y(const Params& p, double x, double z, double sgn_y, double t, double& ux, double& uz) {
    ux = 0.0; uz = 0.0;
    if (p.mode_id != 2) return;
    double ramp = (p.t_ramp > 0.0) ? std::tanh(t / p.t_ramp) : 1.0;
    double dz = z - p.zdrv; // upper null spine enters y = +/- Ly near z = +z0
    double env = std::exp(-(x * x + dz * dz) / (p.rd * p.rd));
    double tx = std::cos(0.5 * M_PI * std::min(1.0, std::abs(x) / p.Lx));
    double tz = std::cos(0.5 * M_PI * std::min(1.0, std::abs(z) / p.Lz));
    ux = p.u0 * ramp * env * tx * tx * tz * tz * sgn_y;
}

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
    std::vector<double> bccx, bccy, bccz;
    std::vector<double> ux, uy, uz, pres;
    std::vector<double> Ex, Ey, Ez, Jx, Jy, Jz;
    std::vector<double> Jcx, Jcy, Jcz, q_ohm, q_visc;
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
        txx.assign(n, 0.0); tyy.assign(n, 0.0); tzz.assign(n, 0.0);
        txy.assign(n, 0.0); txz.assign(n, 0.0); tyz.assign(n, 0.0);
    }
    inline size_t iex(const Grid& g, int i, int j, int k) const { return (size_t(i) * (g.sy + 1) + j) * (g.sz + 1) + k; }
    inline size_t iey(const Grid& g, int i, int j, int k) const { return (size_t(i) * g.sy + j) * (g.sz + 1) + k; }
    inline size_t iez(const Grid& g, int i, int j, int k) const { return (size_t(i) * (g.sy + 1) + j) * g.sz + k; }
};

void apply_bcs(const Grid& g, const Params& p, State& s, double t) {
    if (p.mode_id == 4) {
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
    // x boundaries
    #pragma omp parallel for collapse(2)
    for (int j = 1; j <= ny; ++j) {
        for (int k = 1; k <= nz; ++k) {
            double uyw, uzw;
            size_t gl = g.id(0, j, k), il = g.id(1, j, k);
            boundary_shear_x(p, g.yc[j], g.zc[k], -1.0, t, uyw, uzw);
            s.rho[gl] = s.rho[il]; s.eint[gl] = s.eint[il];
            s.mx[gl] = -s.mx[il];
            s.my[gl] = 2.0 * s.rho[il] * uyw - s.my[il];
            s.mz[gl] = 2.0 * s.rho[il] * uzw - s.mz[il];
            size_t gr = g.id(nx + 1, j, k), ir = g.id(nx, j, k);
            boundary_shear_x(p, g.yc[j], g.zc[k], +1.0, t, uyw, uzw);
            s.rho[gr] = s.rho[ir]; s.eint[gr] = s.eint[ir];
            s.mx[gr] = -s.mx[ir];
            s.my[gr] = 2.0 * s.rho[ir] * uyw - s.my[ir];
            s.mz[gr] = 2.0 * s.rho[ir] * uzw - s.mz[ir];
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
            double uxw, uzw;
            size_t gl = g.id(i, 0, k), il = g.id(i, 1, k);
            boundary_shear_y(p, g.xc[i], g.zc[k], -1.0, t, uxw, uzw);
            s.rho[gl] = s.rho[il]; s.eint[gl] = s.eint[il];
            s.mx[gl] = 2.0 * s.rho[il] * uxw - s.mx[il];
            s.my[gl] = -s.my[il];
            s.mz[gl] = 2.0 * s.rho[il] * uzw - s.mz[il];
            size_t gr = g.id(i, ny + 1, k), ir = g.id(i, ny, k);
            boundary_shear_y(p, g.xc[i], g.zc[k], +1.0, t, uxw, uzw);
            s.rho[gr] = s.rho[ir]; s.eint[gr] = s.eint[ir];
            s.mx[gr] = 2.0 * s.rho[ir] * uxw - s.mx[ir];
            s.my[gr] = -s.my[ir];
            s.mz[gr] = 2.0 * s.rho[ir] * uzw - s.mz[ir];
            s.Bx[s.ibx(g, i, 0, k)] = s.Bx[s.ibx(g, i, 1, k)];
            s.Bx[s.ibx(g, i, ny + 1, k)] = s.Bx[s.ibx(g, i, ny, k)];
            s.Bz[s.ibz(g, i, 0, k)] = s.Bz[s.ibz(g, i, 1, k)];
            s.Bz[s.ibz(g, i, ny + 1, k)] = s.Bz[s.ibz(g, i, ny, k)];
        }
    }
    // z boundaries
    #pragma omp parallel for collapse(2)
    for (int i = 0; i <= nx + 1; ++i) {
        for (int j = 0; j <= ny + 1; ++j) {
            double uxw, uyw;
            size_t gl = g.id(i, j, 0), il = g.id(i, j, 1);
            boundary_shear(p, g.xc[i], g.yc[j], -1.0, t, uxw, uyw);
            s.rho[gl] = s.rho[il]; s.eint[gl] = s.eint[il];
            s.mx[gl] = 2.0 * s.rho[il] * uxw - s.mx[il];
            s.my[gl] = 2.0 * s.rho[il] * uyw - s.my[il];
            s.mz[gl] = -s.mz[il];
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

    // Ex/Jx at (xc[i], yf[j], zf[k])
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
                if (p.mode_id != 4 && (j == 1 || j == ny + 1 || k == 1 || k == nz + 1)) {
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
                if (p.mode_id != 4 && (i == 1 || i == nx + 1 || k == 1 || k == nz + 1)) {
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
                if (p.mode_id != 4 && (i == 1 || i == nx + 1 || j == 1 || j == ny + 1)) {
                    ez = 0.0;
                    if (p.mode_id == 2) {
                        if ((i == 1 || i == nx + 1) && j > 1 && j < ny + 1) {
                            double uyw, uzw;
                            boundary_shear_x(p, g.yf[j], g.zc[k], (i == 1 ? -1.0 : +1.0), t, uyw, uzw);
                            ez = uyw * bx;
                        } else if ((j == 1 || j == ny + 1) && i > 1 && i < nx + 1) {
                            double uxw, uzw;
                            boundary_shear_y(p, g.xf[i], g.zc[k], (j == 1 ? -1.0 : +1.0), t, uxw, uzw);
                            ez = -uxw * by;
                        }
                    }
                }
                a.Ez[e] = ez;
            }

    // Cell-centered J, Q_Ohm, viscous stress tensor tau, and Q_visc
    #pragma omp parallel for collapse(2)
    for (int i = 1; i <= nx; ++i)
        for (int j = 1; j <= ny; ++j)
            for (int k = 1; k <= nz; ++k) {
                size_t c = g.id(i, j, k);
                double jx = 0.25 * (a.Jx[a.iex(g, i, j, k)] + a.Jx[a.iex(g, i, j + 1, k)] + a.Jx[a.iex(g, i, j, k + 1)] + a.Jx[a.iex(g, i, j + 1, k + 1)]);
                double jy = 0.25 * (a.Jy[a.iey(g, i, j, k)] + a.Jy[a.iey(g, i + 1, j, k)] + a.Jy[a.iey(g, i, j, k + 1)] + a.Jy[a.iey(g, i + 1, j, k + 1)]);
                double jz = 0.25 * (a.Jz[a.iez(g, i, j, k)] + a.Jz[a.iez(g, i + 1, j, k)] + a.Jz[a.iez(g, i, j + 1, k)] + a.Jz[a.iez(g, i + 1, j + 1, k)]);
                a.Jcx[c] = jx; a.Jcy[c] = jy; a.Jcz[c] = jz;
                a.q_ohm[c] = p.eta * (jx * jx + jy * jy + jz * jz);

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
            }
    if (p.mode_id == 4) {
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

void compute_rhs(const Grid& g, const Params& p, const State& s, const Aux& a, State& rhs,
                 double t, double& dH_ohm, double& dH_visc, double& dP_wave_core, double& dP_bndy) {
    int nx = g.nx, ny = g.ny, nz = g.nz;
    std::fill(rhs.rho.begin(), rhs.rho.end(), 0.0);
    std::fill(rhs.mx.begin(), rhs.mx.end(), 0.0);
    std::fill(rhs.my.begin(), rhs.my.end(), 0.0);
    std::fill(rhs.mz.begin(), rhs.mz.end(), 0.0);
    std::fill(rhs.eint.begin(), rhs.eint.end(), 0.0);
    std::fill(rhs.Bx.begin(), rhs.Bx.end(), 0.0);
    std::fill(rhs.By.begin(), rhs.By.end(), 0.0);
    std::fill(rhs.Bz.begin(), rhs.Bz.end(), 0.0);

    double h_ohm = 0.0, h_visc = 0.0, p_bndy = 0.0, p_wave = 0.0;
    const double nd = p.num_damp;
    auto wall_zero = (p.mode_id != 4);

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
            double bx = 0.5 * (a.bccx[L] + a.bccx[R]), by = 0.5 * (a.bccy[L] + a.bccy[R]), bz = 0.5 * (a.bccz[L] + a.bccz[R]);
            double b2 = bx * bx + by * by + bz * bz;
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
            double bx = 0.5 * (a.bccx[L] + a.bccx[R]), by = 0.5 * (a.bccy[L] + a.bccy[R]), bz = 0.5 * (a.bccz[L] + a.bccz[R]);
            double b2 = bx * bx + by * by + bz * bz;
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
            double bx = 0.5 * (a.bccx[L] + a.bccx[R]), by = 0.5 * (a.bccy[L] + a.bccy[R]), bz = 0.5 * (a.bccz[L] + a.bccz[R]);
            double b2 = bx * bx + by * by + bz * bz;
            double cfast = std::sqrt(p.gamma * pr / std::max(r, 1e-8) + b2 / std::max(r, 1e-8)) + std::abs(uz);
            double al = 0.5 * nd * cfast;
            fr -= al * (s.rho[R] - s.rho[L]);
            fmx -= al * (s.mx[R] - s.mx[L]);
            fmy -= al * (s.my[R] - s.my[L]);
            fmz -= al * (s.mz[R] - s.mz[L]);
            fe -= al * (s.eint[R] - s.eint[L]);
        }
    };

    // Evaluate each interior/boundary face flux once (bit-exact with cell-wise evaluation)
    const size_t nfx = size_t(nx + 2) * ny * nz;
    const size_t nfy = size_t(nx) * (ny + 2) * nz;
    static std::vector<double> Fxr, Fxmx, Fxmy, Fxmz, Fxe;
    static std::vector<double> Fyr, Fymx, Fymy, Fymz, Fye;
    if (Fxr.size() < nfx) { Fxr.resize(nfx); Fxmx.resize(nfx); Fxmy.resize(nfx); Fxmz.resize(nfx); Fxe.resize(nfx); }
    if (Fyr.size() < nfy) { Fyr.resize(nfy); Fymx.resize(nfy); Fymy.resize(nfy); Fymz.resize(nfy); Fye.resize(nfy); }
    auto ifx = [&](int i, int j, int k) -> size_t { return (size_t(i) * ny + (j - 1)) * nz + (k - 1); };
    auto ify = [&](int i, int j, int k) -> size_t { return (size_t(i - 1) * (ny + 2) + j) * nz + (k - 1); };
    #pragma omp parallel for collapse(2)
    for (int i = 1; i <= nx + 1; ++i)
        for (int j = 1; j <= ny; ++j)
            for (int k = 1; k <= nz; ++k) {
                size_t q = ifx(i, j, k);
                flux_x(i, j, k, Fxr[q], Fxmx[q], Fxmy[q], Fxmz[q], Fxe[q]);
            }
    #pragma omp parallel for collapse(2)
    for (int i = 1; i <= nx; ++i)
        for (int j = 1; j <= ny + 1; ++j)
            for (int k = 1; k <= nz; ++k) {
                size_t q = ify(i, j, k);
                flux_y(i, j, k, Fyr[q], Fymx[q], Fymy[q], Fymz[q], Fye[q]);
            }

    #pragma omp parallel for collapse(2) reduction(+:h_ohm,h_visc,p_bndy,p_wave)
    for (int i = 1; i <= nx; ++i)
        for (int j = 1; j <= ny; ++j) {
            double hrL, hmxL, hmyL, hmzL, heL, hrR, hmxR, hmyR, hmzR, heR;
            flux_z(i, j, 1, hrL, hmxL, hmyL, hmzL, heL);
            for (int k = 1; k <= nz; ++k) {
                size_t qxL = ifx(i, j, k), qxR = ifx(i + 1, j, k);
                double frL = Fxr[qxL], fmxL = Fxmx[qxL], fmyL = Fxmy[qxL], fmzL = Fxmz[qxL], feL = Fxe[qxL];
                double frR = Fxr[qxR], fmxR = Fxmx[qxR], fmyR = Fxmy[qxR], fmzR = Fxmz[qxR], feR = Fxe[qxR];
                size_t qyL = ify(i, j, k), qyR = ify(i, j + 1, k);
                double grL = Fyr[qyL], gmxL = Fymx[qyL], gmyL = Fymy[qyL], gmzL = Fymz[qyL], geL = Fye[qyL];
                double grR = Fyr[qyR], gmxR = Fymx[qyR], gmyR = Fymy[qyR], gmzR = Fymz[qyR], geR = Fye[qyR];
                flux_z(i, j, k + 1, hrR, hmxR, hmyR, hmzR, heR);

                size_t c = g.id(i, j, k);
                double idx = 1.0 / g.dx[i], idy = 1.0 / g.dy[j], idz = 1.0 / g.dz[k];
                double jxb_x = a.Jcy[c] * a.bccz[c] - a.Jcz[c] * a.bccy[c];
                double jxb_y = a.Jcz[c] * a.bccx[c] - a.Jcx[c] * a.bccz[c];
                double jxb_z = a.Jcx[c] * a.bccy[c] - a.Jcy[c] * a.bccx[c];
                rhs.rho[c] = -(frR - frL) * idx - (grR - grL) * idy - (hrR - hrL) * idz;
                rhs.mx[c] = -(fmxR - fmxL) * idx - (gmxR - gmxL) * idy - (hmxR - hmxL) * idz + jxb_x;
                rhs.my[c] = -(fmyR - fmyL) * idx - (gmyR - gmyL) * idy - (hmyR - hmyL) * idz + jxb_y;
                rhs.mz[c] = -(fmzR - fmzL) * idx - (gmzR - gmzL) * idy - (hmzR - hmzL) * idz + jxb_z;

                double divu = (a.ux[g.id(i + 1, j, k)] - a.ux[g.id(i - 1, j, k)]) / (g.xc[i + 1] - g.xc[i - 1])
                            + (a.uy[g.id(i, j + 1, k)] - a.uy[g.id(i, j - 1, k)]) / (g.yc[j + 1] - g.yc[j - 1])
                            + (a.uz[g.id(i, j, k + 1)] - a.uz[g.id(i, j, k - 1)]) / (g.zc[k + 1] - g.zc[k - 1]);
                rhs.eint[c] = -(feR - feL) * idx - (geR - geL) * idy - (heR - heL) * idz
                              - a.pres[c] * divu + a.q_ohm[c] + a.q_visc[c];

                double vol = g.dx[i] * g.dy[j] * g.dz[k];
                h_ohm += a.q_ohm[c] * vol;
                h_visc += a.q_visc[c] * vol;

                // Boundary Poynting + viscous work injected at z = +/- Lz for mode == "driven"
                if (p.mode_id == 1 && (k == 1 || k == nz)) {
                    double sgn = (k == nz) ? +1.0 : -1.0;
                    double bx0, by0, bz0;
                    B_pot(p, g.xc[i], g.yc[j], (k == nz ? p.Lz : -p.Lz), bx0, by0, bz0);
                    int kf = (k == nz) ? (nz + 1) : 1;
                    int kg = (k == nz) ? (nz + 1) : 0;
                    double efx = 0.5 * (a.Ex[a.iex(g, i, j, kf)] + a.Ex[a.iex(g, i, j + 1, kf)]);
                    double efy = 0.5 * (a.Ey[a.iey(g, i, j, kf)] + a.Ey[a.iey(g, i + 1, j, kf)]);
                    double bfx = bx0 + 0.25 * (s.Bx[s.ibx(g, i, j, k)] + s.Bx[s.ibx(g, i + 1, j, k)]
                                             + s.Bx[s.ibx(g, i, j, kg)] + s.Bx[s.ibx(g, i + 1, j, kg)]);
                    double bfy = by0 + 0.25 * (s.By[s.iby(g, i, j, k)] + s.By[s.iby(g, i, j + 1, k)]
                                             + s.By[s.iby(g, i, j, kg)] + s.By[s.iby(g, i, j + 1, kg)]);
                    double Sz = efx * bfy - efy * bfx;
                    double uxw, uyw;
                    boundary_shear(p, g.xc[i], g.yc[j], sgn, t, uxw, uyw);
                    double Wv = uxw * a.txz[c] + uyw * a.tyz[c];
                    p_bndy += (-sgn * Sz + sgn * Wv) * g.dx[i] * g.dy[j];
                }
                // Boundary Poynting + viscous work injected at x = +/- Lx and y = +/- Ly for mode == "driven_side"
                if (p.mode_id == 2 && (i == 1 || i == nx)) {
                    double sgn = (i == nx) ? +1.0 : -1.0;
                    double bx0, by0, bz0;
                    B_pot(p, (i == nx ? p.Lx : -p.Lx), g.yc[j], g.zc[k], bx0, by0, bz0);
                    int iif = (i == nx) ? (nx + 1) : 1;
                    int ig = (i == nx) ? (nx + 1) : 0;
                    double efz = 0.5 * (a.Ez[a.iez(g, iif, j, k)] + a.Ez[a.iez(g, iif, j + 1, k)]);
                    double bfy = by0 + 0.25 * (s.By[s.iby(g, i, j, k)] + s.By[s.iby(g, i, j + 1, k)]
                                             + s.By[s.iby(g, ig, j, k)] + s.By[s.iby(g, ig, j + 1, k)]);
                    double Sx = -efz * bfy;
                    double uyw, uzw;
                    boundary_shear_x(p, g.yc[j], g.zc[k], sgn, t, uyw, uzw);
                    double Wv = uyw * a.txy[c] + uzw * a.txz[c];
                    p_bndy += (-sgn * Sx + sgn * Wv) * g.dy[j] * g.dz[k];
                }
                if (p.mode_id == 2 && (j == 1 || j == ny)) {
                    double sgn = (j == ny) ? +1.0 : -1.0;
                    double bx0, by0, bz0;
                    B_pot(p, g.xc[i], (j == ny ? p.Ly : -p.Ly), g.zc[k], bx0, by0, bz0);
                    int jf = (j == ny) ? (ny + 1) : 1;
                    int jg = (j == ny) ? (ny + 1) : 0;
                    double efz = 0.5 * (a.Ez[a.iez(g, i, jf, k)] + a.Ez[a.iez(g, i + 1, jf, k)]);
                    double bfx = bx0 + 0.25 * (s.Bx[s.ibx(g, i, j, k)] + s.Bx[s.ibx(g, i + 1, j, k)]
                                             + s.Bx[s.ibx(g, i, jg, k)] + s.Bx[s.ibx(g, i + 1, jg, k)]);
                    double Sy = efz * bfx;
                    double uxw, uzw;
                    boundary_shear_y(p, g.xc[i], g.zc[k], sgn, t, uxw, uzw);
                    double Wv = uxw * a.txy[c] + uzw * a.tyz[c];
                    p_bndy += (-sgn * Sy + sgn * Wv) * g.dx[i] * g.dz[k];
                }

                // Outward perturbed Poynting flux leaving core cube [-core_r, core_r]^3
                bool in_core = (std::abs(g.xc[i]) <= p.core_r && std::abs(g.yc[j]) <= p.core_r && std::abs(g.zc[k]) <= p.core_r);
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
                hrL = hrR; hmxL = hmxR; hmyL = hmyR; hmzL = hmzR; heL = heR;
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

static inline bool eval_B_Epar(const Grid& g, const Params& p, const Aux& a,
                               double x, double y, double z,
                               double& bx, double& by, double& bz, double& bm, double& epar) {
    if (!interp_vec(g, a.bccx, a.bccy, a.bccz, x, y, z, bx, by, bz)) return false;
    bm = std::sqrt(bx * bx + by * by + bz * bz);
    if (bm < 1e-12) return false;
    double jx, jy, jz;
    interp_vec(g, a.Jcx, a.Jcy, a.Jcz, x, y, z, jx, jy, jz);
    epar = p.eta * (jx * bx + jy * by + jz * bz) / bm;
    return true;
}

// Bidirectional curvature-adaptive 4th-order RK4 field-line integrator for both x(s) and Phi = |int E_par ds|.
// Halves local step ds down to ds_min whenever field-line turning exceeds arccos(cos_tol) near a null
// or when approaching the interpolation boundary, eliminating fixed-step Euler overshoot and premature null stops.
static double trace_phi_seed(const Grid& g, const Params& p, const Aux& a,
                             double x0, double y0, double z0,
                             double ds_max, double ds_min, double cos_tol, double max_len) {
    double phi = 0.0;
    for (int dir = -1; dir <= 1; dir += 2) {
        double x = x0, y = y0, z = z0;
        double sgn = double(dir);
        double ds = ds_max;
        double len = 0.0;
        int nst = 0;
        const int max_iter = 200000;
        while (len < max_len && nst < max_iter) {
            nst++;
            double b1x, b1y, b1z, b1m, e1;
            if (!eval_B_Epar(g, p, a, x, y, z, b1x, b1y, b1z, b1m, e1) || b1m < 1e-8) break;
            double k1x = sgn * b1x / b1m, k1y = sgn * b1y / b1m, k1z = sgn * b1z / b1m;

            bool accepted = false;
            while (!accepted) {
                double b2x, b2y, b2z, b2m, e2;
                double b3x, b3y, b3z, b3m, e3;
                double b4x, b4y, b4z, b4m, e4;
                double k2x = 0, k2y = 0, k2z = 0, k3x = 0, k3y = 0, k3z = 0, k4x = 0, k4y = 0, k4z = 0;
                bool ok = eval_B_Epar(g, p, a, x + 0.5 * ds * k1x, y + 0.5 * ds * k1y, z + 0.5 * ds * k1z,
                                      b2x, b2y, b2z, b2m, e2) && b2m >= 1e-8;
                if (ok) {
                    k2x = sgn * b2x / b2m; k2y = sgn * b2y / b2m; k2z = sgn * b2z / b2m;
                    ok = eval_B_Epar(g, p, a, x + 0.5 * ds * k2x, y + 0.5 * ds * k2y, z + 0.5 * ds * k2z,
                                     b3x, b3y, b3z, b3m, e3) && b3m >= 1e-8;
                }
                if (ok) {
                    k3x = sgn * b3x / b3m; k3y = sgn * b3y / b3m; k3z = sgn * b3z / b3m;
                    ok = eval_B_Epar(g, p, a, x + ds * k3x, y + ds * k3y, z + ds * k3z,
                                     b4x, b4y, b4z, b4m, e4) && b4m >= 1e-8;
                }
                if (ok) {
                    k4x = sgn * b4x / b4m; k4y = sgn * b4y / b4m; k4z = sgn * b4z / b4m;
                }
                if (!ok) {
                    if (ds > ds_min) { ds *= 0.5; continue; }
                    break;
                }
                double c12 = k1x * k2x + k1y * k2y + k1z * k2z;
                double c23 = k2x * k3x + k2y * k3y + k2z * k3z;
                double c34 = k3x * k4x + k3y * k4y + k3z * k4z;
                double c14 = k1x * k4x + k1y * k4y + k1z * k4z;
                double cmin = std::min({c12, c23, c34, c14});
                if (cmin < cos_tol) {
                    if (ds > ds_min) { ds *= 0.5; continue; }
                    if (c14 < 0.0) break;
                }
                phi += (ds / 6.0) * (e1 + 2.0 * e2 + 2.0 * e3 + e4);
                x += (ds / 6.0) * (k1x + 2.0 * k2x + 2.0 * k3x + k4x);
                y += (ds / 6.0) * (k1y + 2.0 * k2y + 2.0 * k3y + k4y);
                z += (ds / 6.0) * (k1z + 2.0 * k2z + 2.0 * k3z + k4z);
                len += ds;
                if (cmin > 0.9995 && ds < ds_max) ds = std::min(ds_max, ds * 1.5);
                accepted = true;
            }
            if (!accepted) break;
        }
    }
    return std::abs(phi);
}

// Exact inter-null separator axis voltage Phi_sep = |int_{z_-}^{z_+} eta J_z(0,0,z) sgn(B_z) dz|
// between the exact zero crossings z_- < 0 < z_+ of B_z(0,0,z) = 0 via bisection + composite Simpson.
static double compute_phi_sep_axis(const Grid& g, const Params& p, const Aux& a) {
    auto bz_fn = [&](double z) {
        double bx, by, bz;
        if (!interp_vec(g, a.bccx, a.bccy, a.bccz, 0.0, 0.0, z, bx, by, bz)) return 0.0;
        return bz;
    };
    double bz0 = bz_fn(0.0);
    if (std::abs(bz0) < 1e-12) return 0.0;
    auto find_root = [&](double dir) {
        double z_prev = 0.0, b_prev = bz0;
        double dz = 0.25 * g.dmin;
        double zlim = (dir < 0.0) ? g.zc[1] : g.zc[g.nz];
        for (double z = dir * dz; dir * z < dir * zlim; z += dir * dz) {
            double b = bz_fn(z);
            if (b * b_prev <= 0.0) {
                double lo = z_prev, hi = z;
                for (int it = 0; it < 60; ++it) {
                    double mid = 0.5 * (lo + hi);
                    if (bz_fn(mid) * b_prev <= 0.0) hi = mid; else lo = mid;
                }
                return 0.5 * (lo + hi);
            }
            z_prev = z; b_prev = b;
        }
        return zlim;
    };
    double zm = find_root(-1.0);
    double zp = find_root(+1.0);
    const int N = 2000;
    double h = (zp - zm) / N;
    double sum = 0.0;
    for (int i = 0; i <= N; ++i) {
        double z = zm + i * h;
        if (i == 0) z += 1e-9 * (zp - zm);
        if (i == N) z -= 1e-9 * (zp - zm);
        double bx, by, bz, jx, jy, jz;
        if (!interp_vec(g, a.bccx, a.bccy, a.bccz, 0.0, 0.0, z, bx, by, bz)) continue;
        interp_vec(g, a.Jcx, a.Jcy, a.Jcz, 0.0, 0.0, z, jx, jy, jz);
        double ep = p.eta * jz * (bz >= 0.0 ? 1.0 : -1.0);
        double w = (i == 0 || i == N) ? 1.0 : ((i % 2 == 1) ? 4.0 : 2.0);
        sum += w * ep;
    }
    return std::abs(sum * h / 3.0);
}

// Multi-stage adaptive RK4 Phi_max = max |int eta J_par dl| + exact inter-null Phi_sep + argmax seed (xb_phi, yb_phi)
// Stage 1: ns x ns coarse grid on [-sr, sr]^2 (excluding exact (0,0) on sep so Phi_max tracks physical off-axis lines)
// Stage 2: 13-radius log-polar rings around origin spanning r in [1e-6, 0.15] x 16 angles
// Stage 3: 3-level local zoom around coarse peak (and 2-level zoom around off-axis best if distinct)
double compute_phi_max(const Grid& g, const Params& p, const Aux& a, double& phi_sep, double& xb_out, double& yb_out) {
    phi_sep = 0.0; xb_out = 0.0; yb_out = 0.0;
    if (p.eta <= 0.0 || p.mode_id == 4) return 0.0;
    int ns = p.n_seed;
    double sr = std::min(p.core_r * 1.4, std::min(p.Lx, p.Ly) * 0.8);
    double fac = std::max(0.01, p.phi_ds_fac);
    double ds_max = 0.25 * fac * g.dmin;
    double ds_min = 1e-4 * fac * g.dmin;
    double cos_tol = (fac < 0.5) ? 0.999 : 0.996;
    double max_len = 6.0 * p.Lz;
    bool is_sep = (p.geom_id == 1);

    phi_sep = is_sep ? compute_phi_sep_axis(g, p, a)
                     : trace_phi_seed(g, p, a, 0.0, 0.0, 0.0, ds_max, ds_min, cos_tol, max_len);

    std::vector<std::pair<double, double>> seeds;
    seeds.reserve(size_t(ns) * ns + 256);
    for (int si = 0; si < ns; ++si)
        for (int sj = 0; sj < ns; ++sj) {
            double x0 = -sr + 2.0 * sr * (si + 0.5) / ns;
            double y0 = -sr + 2.0 * sr * (sj + 0.5) / ns;
            if (is_sep && std::abs(x0) < 1e-12 && std::abs(y0) < 1e-12) continue;
            seeds.push_back({x0, y0});
        }
    size_t n_coarse = seeds.size();
    const double radii[] = {1e-6, 3e-6, 1e-5, 3e-5, 1e-4, 3e-4, 1e-3, 3e-3, 1e-2, 2e-2, 4e-2, 8e-2, 1.5e-1};
    for (double r : radii) {
        for (int ia = 0; ia < 16; ++ia) {
            double th = 2.0 * M_PI * ia / 16.0;
            seeds.push_back({r * std::cos(th), r * std::sin(th)});
        }
    }

    std::vector<double> vals(seeds.size(), 0.0);
    #pragma omp parallel for schedule(dynamic, 8)
    for (size_t idx = 0; idx < seeds.size(); ++idx) {
        vals[idx] = trace_phi_seed(g, p, a, seeds[idx].first, seeds[idx].second, 0.0, ds_max, ds_min, cos_tol, max_len);
    }

    double best_val = is_sep ? phi_sep : 0.0;
    double best_x = 0.0, best_y = 0.0;
    double best_c = 0.0, bcx = 0.0, bcy = 0.0;
    for (size_t idx = 0; idx < seeds.size(); ++idx) {
        if (vals[idx] > best_val) { best_val = vals[idx]; best_x = seeds[idx].first; best_y = seeds[idx].second; }
        if (idx < n_coarse && vals[idx] > best_c) { best_c = vals[idx]; bcx = seeds[idx].first; bcy = seeds[idx].second; }
    }

    auto do_zoom = [&](double cx, double cy, double hw, int nz) {
        std::vector<double> zv(size_t(nz) * nz, 0.0);
        #pragma omp parallel for collapse(2) schedule(dynamic, 4)
        for (int i = 0; i < nz; ++i)
            for (int j = 0; j < nz; ++j) {
                double x0 = cx - hw + 2.0 * hw * i / double(nz - 1);
                double y0 = cy - hw + 2.0 * hw * j / double(nz - 1);
                if (is_sep && std::abs(x0) < 1e-12 && std::abs(y0) < 1e-12) { zv[size_t(i) * nz + j] = 0.0; continue; }
                zv[size_t(i) * nz + j] = trace_phi_seed(g, p, a, x0, y0, 0.0, ds_max, ds_min, cos_tol, max_len);
            }
        double bv = 0.0, bx = cx, by = cy;
        for (int i = 0; i < nz; ++i)
            for (int j = 0; j < nz; ++j) {
                double v = zv[size_t(i) * nz + j];
                if (v > bv) {
                    bv = v;
                    bx = cx - hw + 2.0 * hw * i / double(nz - 1);
                    by = cy - hw + 2.0 * hw * j / double(nz - 1);
                }
            }
        if (bv > best_val) { best_val = bv; best_x = bx; best_y = by; }
        return std::make_pair(bx, by);
    };

    double hw = 4.0 * sr / ns;
    auto [zx1, zy1] = do_zoom(bcx, bcy, hw, 15);
    auto [zx2, zy2] = do_zoom(zx1, zy1, hw / 5.0, 11);
    do_zoom(zx2, zy2, hw / 25.0, 11);
    if (std::hypot(best_x - bcx, best_y - bcy) > 1e-3 && std::hypot(best_x, best_y) > 1e-5) {
        double hwb = std::min(hw, 0.5 * std::hypot(best_x, best_y));
        auto [ux, uy] = do_zoom(best_x, best_y, hwb, 11);
        do_zoom(ux, uy, hwb / 5.0, 11);
    }

    xb_out = best_x; yb_out = best_y;
    return best_val;
}

static inline void eig2_widths(double cxx, double cyy, double cxy, double& w_out, double& d_out) {
    double tr = cxx + cyy;
    double disc = std::sqrt(std::max(0.0, (cxx - cyy) * (cxx - cyy) + 4.0 * cxy * cxy));
    double lmax = std::max(0.0, 0.5 * (tr + disc));
    double lmin = std::max(0.0, 0.5 * (tr - disc));
    w_out = 2.0 * std::sqrt(3.0 * lmax);
    d_out = 2.0 * std::sqrt(3.0 * lmin);
}

struct DiagOut {
    double EB = 0, EK = 0, Eint = 0, divB_max = 0, Jmax = 0, P_ohm = 0, P_visc = 0, umax = 0;
    // Primary single connected component containing global peak (centroid-subtracted)
    double L = 0, w = 0, d = 0;
    double x_peak = 0, y_peak = 0, z_peak = 0;
    int i_peak = 1, j_peak = 1, k_peak = 1;
    double xc = 0, yc = 0, zc = 0;
    double zmin_cc = 0, zmax_cc = 0;
    int n_comp = 0, n_cells_cc = 0, n_zplanes_cc = 0;
    double frac_cc_wt = 0, frac_in_z0 = 0, frac_all_in_z0 = 0;
    // All-cell centroid-subtracted widths & peak-plane (local slice) centroid-subtracted widths
    double w_all = 0, d_all = 0;
    double w_mid = 0, d_mid = 0;
    // Inter-null separator core peak (|x|,|y| <= 0.5, |z| < z0)
    double Jmax_sep = 0;
    // Slice FWHM stats (using centroid-subtracted slice principal axes on mainCC)
    double L_fwhm = 0, w_fwhm = 0, d_fwhm = 0;
    int n_peaks_z0 = 0;
};

void compute_diagnostics(const Grid& g, const Params& p, const State& s, const Aux& a, DiagOut& out) {
    int nx = g.nx, ny = g.ny, nz = g.nz;
    double eb = 0, ek = 0, ei = 0, db = 0, po = 0, pv = 0, um = 0;
    std::vector<double> Jmag(g.N(), 0.0);

    #pragma omp parallel for collapse(2) reduction(+:eb,ek,ei,po,pv) reduction(max:db,um)
    for (int i = 1; i <= nx; ++i)
        for (int j = 1; j <= ny; ++j)
            for (int k = 1; k <= nz; ++k) {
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
                Jmag[c] = std::sqrt(a.Jcx[c] * a.Jcx[c] + a.Jcy[c] * a.Jcy[c] + a.Jcz[c] * a.Jcz[c]);
                um = std::max(um, std::sqrt(u2));
            }

    double jm = 0.0, jm_sep = 0.0;
    int im = 1, jmm = 1, km = 1;
    for (int i = 1; i <= nx; ++i)
        for (int j = 1; j <= ny; ++j)
            for (int k = 1; k <= nz; ++k) {
                double v = Jmag[g.id(i, j, k)];
                if (v > jm) { jm = v; im = i; jmm = j; km = k; }
                if (std::abs(g.xc[i]) <= 0.5 && std::abs(g.yc[j]) <= 0.5 && std::abs(g.zc[k]) < p.z0) {
                    if (v > jm_sep) jm_sep = v;
                }
            }

    out = DiagOut{};
    out.EB = eb; out.EK = ek; out.Eint = ei; out.divB_max = db;
    out.Jmax = jm; out.Jmax_sep = jm_sep; out.P_ohm = po; out.P_visc = pv; out.umax = um;
    out.i_peak = im; out.j_peak = jmm; out.k_peak = km;
    out.x_peak = g.xc[im]; out.y_peak = g.yc[jmm]; out.z_peak = g.zc[km];

    if (jm <= 1e-10) return;

    double thr = 0.5 * jm;
    std::vector<unsigned char> mask(g.N(), 0);
    double wsum_all = 0.0, win_all = 0.0, sx_all = 0.0, sy_all = 0.0, sxx_all = 0.0, syy_all = 0.0, sxy_all = 0.0;
    for (int i = 1; i <= nx; ++i)
        for (int j = 1; j <= ny; ++j)
            for (int k = 1; k <= nz; ++k) {
                size_t c = g.id(i, j, k);
                if (Jmag[c] >= thr) {
                    mask[c] = 1;
                    double wt = Jmag[c] * g.dx[i] * g.dy[j] * g.dz[k];
                    wsum_all += wt;
                    if (std::abs(g.zc[k]) < p.z0) win_all += wt;
                    sx_all += wt * g.xc[i];
                    sy_all += wt * g.yc[j];
                    sxx_all += wt * g.xc[i] * g.xc[i];
                    syy_all += wt * g.yc[j] * g.yc[j];
                    sxy_all += wt * g.xc[i] * g.yc[j];
                }
            }
    if (wsum_all <= 0.0) return;

    out.frac_all_in_z0 = win_all / wsum_all;
    double xa = sx_all / wsum_all, ya = sy_all / wsum_all;
    eig2_widths(sxx_all / wsum_all - xa * xa, syy_all / wsum_all - ya * ya, sxy_all / wsum_all - xa * ya,
                out.w_all, out.d_all);

    // 6-connected BFS from global peak (im, jmm, km) to isolate one connected diffusion layer
    std::vector<unsigned char> vis(g.N(), 0);
    std::vector<unsigned char> in_main_cc(g.N(), 0);
    std::vector<std::tuple<int, int, int, double>> cc_cells;
    auto bfs = [&](int si, int sj, int sk, bool record) {
        std::queue<std::tuple<int, int, int>> q;
        q.push({si, sj, sk});
        vis[g.id(si, sj, sk)] = 1;
        const int di[6] = {1, -1, 0, 0, 0, 0};
        const int dj[6] = {0, 0, 1, -1, 0, 0};
        const int dk[6] = {0, 0, 0, 0, 1, -1};
        while (!q.empty()) {
            auto [i, j, k] = q.front(); q.pop();
            size_t c = g.id(i, j, k);
            if (record) {
                in_main_cc[c] = 1;
                double wt = Jmag[c] * g.dx[i] * g.dy[j] * g.dz[k];
                cc_cells.push_back({i, j, k, wt});
            }
            for (int m = 0; m < 6; ++m) {
                int ni = i + di[m], nj = j + dj[m], nk = k + dk[m];
                if (ni < 1 || ni > nx || nj < 1 || nj > ny || nk < 1 || nk > nz) continue;
                size_t nc = g.id(ni, nj, nk);
                if (mask[nc] && !vis[nc]) { vis[nc] = 1; q.push({ni, nj, nk}); }
            }
        }
    };
    bfs(im, jmm, km, true);
    int ncomp = 1;
    for (int i = 1; i <= nx; ++i)
        for (int j = 1; j <= ny; ++j)
            for (int k = 1; k <= nz; ++k) {
                size_t c = g.id(i, j, k);
                if (mask[c] && !vis[c]) { bfs(i, j, k, false); ncomp++; }
            }
    out.n_comp = ncomp;
    out.n_cells_cc = int(cc_cells.size());

    double wcc = 0.0, wccin = 0.0, cx = 0.0, cy = 0.0, cz = 0.0;
    double zmin_c = 1e30, zmax_c = -1e30;
    std::vector<int> zseen(nz + 2, 0);
    for (const auto& t : cc_cells) {
        auto [i, j, k, wt] = t;
        wcc += wt;
        if (std::abs(g.zc[k]) < p.z0) wccin += wt;
        cx += wt * g.xc[i]; cy += wt * g.yc[j]; cz += wt * g.zc[k];
        zmin_c = std::min(zmin_c, g.zc[k]);
        zmax_c = std::max(zmax_c, g.zc[k]);
        zseen[k] = 1;
    }
    for (int k = 1; k <= nz; ++k) out.n_zplanes_cc += zseen[k];
    out.zmin_cc = zmin_c; out.zmax_cc = zmax_c;
    out.L = zmax_c - zmin_c;
    out.xc = cx / wcc; out.yc = cy / wcc; out.zc = cz / wcc;
    out.frac_cc_wt = wcc / wsum_all;
    out.frac_in_z0 = wccin / wcc;

    // Centroid-subtracted 3D horizontal covariance on single connected layer
    double cxx = 0.0, cyy = 0.0, cxy = 0.0;
    for (const auto& t : cc_cells) {
        auto [i, j, k, wt] = t;
        double dx = g.xc[i] - out.xc, dy = g.yc[j] - out.yc;
        cxx += wt * dx * dx; cyy += wt * dy * dy; cxy += wt * dx * dy;
    }
    eig2_widths(cxx / wcc, cyy / wcc, cxy / wcc, out.w, out.d);

    // Peak z-plane (k0 = km) local centroid-subtracted covariance & FWHM on mainCC
    int k0 = km;
    double ws0 = 0.0, mx0 = 0.0, my0 = 0.0;
    for (const auto& t : cc_cells) {
        auto [i, j, k, wt] = t;
        if (k != k0) continue;
        double wt2 = Jmag[g.id(i, j, k)] * g.dx[i] * g.dy[j];
        ws0 += wt2; mx0 += wt2 * g.xc[i]; my0 += wt2 * g.yc[j];
    }
    double ang = 0.0;
    if (ws0 > 0.0) {
        mx0 /= ws0; my0 /= ws0;
        double sxx0 = 0.0, syy0 = 0.0, sxy0 = 0.0;
        for (const auto& t : cc_cells) {
            auto [i, j, k, wt] = t;
            if (k != k0) continue;
            double wt2 = Jmag[g.id(i, j, k)] * g.dx[i] * g.dy[j];
            double dx = g.xc[i] - mx0, dy = g.yc[j] - my0;
            sxx0 += wt2 * dx * dx; syy0 += wt2 * dy * dy; sxy0 += wt2 * dx * dy;
        }
        sxx0 /= ws0; syy0 /= ws0; sxy0 /= ws0;
        eig2_widths(sxx0, syy0, sxy0, out.w_mid, out.d_mid);
        ang = 0.5 * std::atan2(2.0 * sxy0, sxx0 - syy0);
    }

    // Local 3x3 peak count in slice k0 above 0.5 Jmax (within interior cells of mainCC)
    for (int i = 2; i < nx; ++i)
        for (int j = 2; j < ny; ++j) {
            size_t c = g.id(i, j, k0);
            if (!in_main_cc[c]) continue;
            double jv = Jmag[c];
            bool pk = true;
            for (int di = -1; di <= 1 && pk; ++di)
                for (int dj = -1; dj <= 1 && pk; ++dj) {
                    if (di == 0 && dj == 0) continue;
                    if (Jmag[g.id(i + di, j + dj, k0)] > jv) pk = false;
                }
            if (pk) out.n_peaks_z0++;
        }

    // z-FWHM along vertical line through (x_peak, y_peak, z)
    double half_j = 0.5 * jm;
    double zlo = g.zc[km], zhi = g.zc[km];
    for (int k = km; k >= 1; --k) {
        if (Jmag[g.id(im, jmm, k)] < half_j) { zlo = g.zc[k]; break; }
        zlo = g.zc[k];
    }
    for (int k = km; k <= nz; ++k) {
        if (Jmag[g.id(im, jmm, k)] < half_j) { zhi = g.zc[k]; break; }
        zhi = g.zc[k];
    }
    out.L_fwhm = zhi - zlo;

    // Principal-axis ray-marched FWHM in slice k0 from (x_peak, y_peak)
    if (k0 > 1 && k0 < nz && ws0 > 0.0) {
        double cx0 = g.xc[im], cy0 = g.yc[jmm], ds = 0.25 * g.dmin;
        auto ray_half = [&](double ux, double uy) {
            double r = 0.0, rmax = std::min(g.xc[nx], g.yc[ny]);
            for (int st = 1; st * ds < rmax; ++st) {
                double jx, jy, jz;
                if (!interp_vec(g, a.Jcx, a.Jcy, a.Jcz, cx0 + st * ds * ux, cy0 + st * ds * uy, g.zc[k0], jx, jy, jz)) break;
                r = st * ds;
                if (std::sqrt(jx * jx + jy * jy + jz * jz) < half_j) break;
            }
            return r;
        };
        out.w_fwhm = ray_half(std::cos(ang), std::sin(ang)) + ray_half(-std::cos(ang), -std::sin(ang));
        out.d_fwhm = ray_half(-std::sin(ang), std::cos(ang)) + ray_half(std::sin(ang), -std::cos(ang));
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
    double brms = (p.geom == "alfven") ? 1.0 : compute_Brms_core(p);
    p.B0 = 1.0 / brms;
    double p0 = 0.5 * p.beta * 1.0;

    Grid g; g.init(p);
    State s, s1, k1, k2;
    s.alloc(g); s1.alloc(g); k1.alloc(g); k2.alloc(g);
    Aux a; a.alloc(g);

    for (int i = 0; i < g.sx; ++i)
        for (int j = 0; j < g.sy; ++j)
            for (int k = 0; k < g.sz; ++k) {
                size_t c = g.id(i, j, k);
                s.rho[c] = 1.0;
                s.eint[c] = p0 / (p.gamma - 1.0);
                if (p.mode_id == 4) {
                    double k0 = 2.0 * M_PI / (2.0 * p.Lz);
                    s.my[c] = 1e-3 * std::sin(k0 * g.zc[k]);
                }
            }
    for (int i = 0; i < s.nsx; ++i)
        for (int j = 0; j < g.sy; ++j)
            for (int k = 0; k < g.sz; ++k) {
                double b1x = 0.0;
                if (p.mode_id == 0) {
                    double dy2 = 0.5 * g.dy[j];
                    b1x = (pert_Az(p, g.xf[i], g.yc[j] + dy2, g.zc[k]) - pert_Az(p, g.xf[i], g.yc[j] - dy2, g.zc[k])) / g.dy[j];
                }
                s.Bx[s.ibx(g, i, j, k)] = b1x;
            }
    for (int i = 0; i < g.sx; ++i)
        for (int j = 0; j < s.nsy; ++j)
            for (int k = 0; k < g.sz; ++k) {
                double b1y = 0.0;
                if (p.mode_id == 0) {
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
    DiagOut d0;
    compute_diagnostics(g, p, s, a, d0);
    double Etot0 = d0.EB + d0.EK + d0.Eint;

    std::ofstream meta(p.out_meta);
    meta << "geom=" << p.geom << " mode=" << p.mode
         << " nx=" << p.nx << " ny=" << p.ny << " nz=" << p.nz
         << " sx=" << p.sx << " sy=" << p.sy << " sz=" << p.sz
         << " Lx=" << p.Lx << " Ly=" << p.Ly << " Lz=" << p.Lz
         << " dmin=" << g.dmin << " B0=" << p.B0 << " beta=" << p.beta << " p0=" << p0
         << " z0=" << p.z0 << " alpha=" << p.alpha << " bg=" << p.bg
         << " u0=" << p.u0 << " rd=" << p.rd << " zdrv=" << p.zdrv
         << " eta=" << p.eta << " nu=" << p.nu << " num_damp=" << p.num_damp
         << " EB0=" << d0.EB << " EK0=" << d0.EK << " Ei0=" << d0.Eint << " divB0=" << d0.divB_max << "\n";
    meta.close();

    std::ofstream csv(p.out_csv);
    csv << "t,EB,EK,Eint,Etot,dEtot_rel,H_ohm,H_visc,E_wave_core,W_bndy,P_ohm,P_visc,"
        << "Jmax,Phi_max,Phi_sep,L,w,d,L_fwhm,w_fwhm,d_fwhm,n_peaks_z0,divB_max,umax,"
        << "x_peak,y_peak,z_peak,xc,yc,zc,zmin_cc,zmax_cc,n_comp,n_cells_cc,n_zplanes_cc,"
        << "frac_cc_wt,frac_in_z0,frac_all_in_z0,w_all,d_all,w_mid,d_mid,Jmax_sep,xb_phi,yb_phi\n";

    double t = 0.0, t_next = 0.0;
    double H_ohm = 0.0, H_visc = 0.0, E_wave = 0.0, W_bndy = 0.0;
    int step = 0;

    while (true) {
        if (t >= t_next - 1e-12 || t >= p.t_end - 1e-12) {
            compute_aux(g, p, s, a, t);
            DiagOut dg;
            compute_diagnostics(g, p, s, a, dg);
            double phi_sep = 0.0, xb_phi = 0.0, yb_phi = 0.0;
            double phi = compute_phi_max(g, p, a, phi_sep, xb_phi, yb_phi);
            double Etot = dg.EB + dg.EK + dg.Eint;
            double dE_rel = (Etot - Etot0 - W_bndy) / std::max(Etot0, 1e-12);
            csv << t << "," << dg.EB << "," << dg.EK << "," << dg.Eint << "," << Etot << "," << dE_rel << ","
                << H_ohm << "," << H_visc << "," << E_wave << "," << W_bndy << ","
                << dg.P_ohm << "," << dg.P_visc << "," << dg.Jmax << "," << phi << "," << phi_sep << ","
                << dg.L << "," << dg.w << "," << dg.d << "," << dg.L_fwhm << "," << dg.w_fwhm << "," << dg.d_fwhm << ","
                << dg.n_peaks_z0 << "," << dg.divB_max << "," << dg.umax << ","
                << dg.x_peak << "," << dg.y_peak << "," << dg.z_peak << ","
                << dg.xc << "," << dg.yc << "," << dg.zc << ","
                << dg.zmin_cc << "," << dg.zmax_cc << ","
                << dg.n_comp << "," << dg.n_cells_cc << "," << dg.n_zplanes_cc << ","
                << dg.frac_cc_wt << "," << dg.frac_in_z0 << "," << dg.frac_all_in_z0 << ","
                << dg.w_all << "," << dg.d_all << "," << dg.w_mid << "," << dg.d_mid << ","
                << dg.Jmax_sep << "," << xb_phi << "," << yb_phi << "\n";
            csv.flush();
            if (step == 0 || t >= p.t_end - 1e-12) {
                std::printf("[step %5d t=%.3f] EB=%.6f EK=%.6e Ei=%.6f Ho=%.4e Hv=%.4e dEr=%.2e Jm=%.3f Phi=%.4e (sep=%.4e) L/w/d=(%.3f,%.3f,%.3f) fin=%.3f divB=%.2e\n",
                            step, t, dg.EB, dg.EK, dg.Eint, H_ohm, H_visc, dE_rel, dg.Jmax, phi, phi_sep, dg.L, dg.w, dg.d, dg.frac_in_z0, dg.divB_max);
                std::fflush(stdout);
            }
            t_next += p.dt_out;
        }
        if (t >= p.t_end - 1e-12) break;

        compute_aux(g, p, s, a, t);
        double dt = compute_dt(g, p, s, a);
        if (t + dt > p.t_end) dt = p.t_end - t;
        double o1, v1, w1, b1, o2, v2, w2, b2;
        compute_rhs(g, p, s, a, k1, t, o1, v1, w1, b1);
        add_scaled(s1, s, k1, dt);
        apply_bcs(g, p, s1, t + dt);
        compute_aux(g, p, s1, a, t + dt);
        compute_rhs(g, p, s1, a, k2, t + dt, o2, v2, w2, b2);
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
        t += dt;
        step++;
    }
    return 0;
}
