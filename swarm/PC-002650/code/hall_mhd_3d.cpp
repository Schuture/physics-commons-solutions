// hall_mhd_3d.cpp — 3D compressible Hall-MHD solver with Evans-Hawley CT
// Periodic in (x, y) (free X-line orientation), conducting free-slip walls at z = +-Lz/2.
// Ideal/resistive/viscous MHD + Hall term d_i*(J x B)/rho, RK2 time integration with optional
// Hall-Faraday subcycling. Includes built-in verification tests (--test=eq,whistler,ideal).
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <string>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

static constexpr double PI = 3.14159265358979323846;

struct Params {
    int nx = 32, ny = 32, nz = 32;
    double Lx = 16.0, Ly = 16.0, Lz = 8.0;
    double gamma = 5.0 / 3.0;
    double di = 1.0;
    double eta = 0.01;
    double nu = 0.01;
    double D_rho = 0.002;     // mild mass diffusion for sharp density contrast stability
    double cfl = 0.25;
    double cfl_hall = 0.20;
    double rusanov = 0.0;     // 0 = pure central + explicit visc/diff; >0 = Rusanov weight
    double t_end = 1.0;
    int max_steps = 100000;
    int diag_every = 10;
    // Asymmetric sheet params: B1 at z<0 (side 1), B2 at z>0 (side 2)
    double B1 = 1.0, b = 1.5, r = 0.3333333333, theta_deg = 82.875;
    double beta1 = 2.40;
    double delta = 0.8;
    double alpha0_deg = 0.0;  // initial coordinate rotation (0 -> B1 at angle 0 from x)
    double pert_amp = 0.0;    // localized 3D flux perturbation
    double pert_uz = 0.0;     // SO(2)-invariant converging pinch inflow uz
    double pert_wxy = 2.0, pert_wz = 1.5;
    double pert_z0 = 0.0;     // optional z offset of pinch (0 for unbiased 3D; z_s for 2D test)
    std::string test = "run"; // eq, whistler, ideal, run
    std::string out_prefix = ".tmp/pc002650/out";
    int n_sub_max = 32;
    int force_sub = 0;        // >0 forces exact Hall subcycle count (for convergence test)
    int mode2d = 0;           // 1 => quasi-2D (ny=1 or uniform in y)
};

struct State {
    int nx, ny, nz;
    double dx, dy, dz;
    // Cell-centered: size nx*ny*nz
    std::vector<double> rho, mx, my, mz, eint;
    // Face-centered staggered B:
    // Bx: (nx+1)*ny*nz  (periodic: Bx[nx]=Bx[0])
    // By: nx*(ny+1)*nz  (periodic: By[ny]=By[0])
    // Bz: nx*ny*(nz+1)  (walls: Bz[k=0]=Bz[k=nz]=0)
    std::vector<double> Bx, By, Bz;

    State(int nx_, int ny_, int nz_, double Lx, double Ly, double Lz)
        : nx(nx_), ny(ny_), nz(nz_), dx(Lx / nx_), dy(Ly / ny_), dz(Lz / nz_),
          rho(nx_ * ny_ * nz_, 1.0), mx(nx_ * ny_ * nz_, 0.0),
          my(nx_ * ny_ * nz_, 0.0), mz(nx_ * ny_ * nz_, 0.0),
          eint(nx_ * ny_ * nz_, 1.0),
          Bx((nx_ + 1) * ny_ * nz_, 0.0),
          By(nx_ * (ny_ + 1) * nz_, 0.0),
          Bz(nx_ * ny_ * (nz_ + 1), 0.0) {}

    inline int wrapx(int i) const { i %= nx; return i < 0 ? i + nx : i; }
    inline int wrapy(int j) const { j %= ny; return j < 0 ? j + ny : j; }
    inline int idxC(int i, int j, int k) const { return (i * ny + j) * nz + k; }
    inline int idxBx(int i, int j, int k) const { return (i * ny + j) * nz + k; }
    inline int idxBy(int i, int j, int k) const { return (i * (ny + 1) + j) * nz + k; }
    inline int idxBz(int i, int j, int k) const { return (i * ny + j) * (nz + 1) + k; }

    void enforce_bcs() {
        #pragma omp parallel for collapse(2)
        for (int j = 0; j < ny; ++j)
            for (int k = 0; k < nz; ++k)
                Bx[idxBx(nx, j, k)] = Bx[idxBx(0, j, k)];
        #pragma omp parallel for collapse(2)
        for (int i = 0; i < nx; ++i)
            for (int k = 0; k < nz; ++k)
                By[idxBy(i, ny, k)] = By[idxBy(i, 0, k)];
        #pragma omp parallel for collapse(2)
        for (int i = 0; i < nx; ++i)
            for (int j = 0; j < ny; ++j) {
                Bz[idxBz(i, j, 0)] = 0.0;
                Bz[idxBz(i, j, nz)] = 0.0;
            }
    }

    inline double bx_face(int i, int j, int k) const {
        i = wrapx(i); j = wrapy(j);
        k = std::max(0, std::min(nz - 1, k));
        return Bx[idxBx(i, j, k)];
    }
    inline double by_face(int i, int j, int k) const {
        i = wrapx(i); j = wrapy(j);
        k = std::max(0, std::min(nz - 1, k));
        return By[idxBy(i, j, k)];
    }
    inline double bz_face(int i, int j, int k) const {
        i = wrapx(i); j = wrapy(j);
        if (k <= 0 || k >= nz) return 0.0;
        return Bz[idxBz(i, j, k)];
    }
    inline double cell_bx(int i, int j, int k) const {
        return 0.5 * (Bx[idxBx(i, j, k)] + Bx[idxBx(i + 1, j, k)]);
    }
    inline double cell_by(int i, int j, int k) const {
        return 0.5 * (By[idxBy(i, j, k)] + By[idxBy(i, j + 1, k)]);
    }
    inline double cell_bz(int i, int j, int k) const {
        return 0.5 * (Bz[idxBz(i, j, k)] + Bz[idxBz(i, j, k + 1)]);
    }
};

struct EdgeEMF {
    int nx, ny, nz;
    // Ex: nx*(ny+1)*(nz+1), Ey: (nx+1)*ny*(nz+1), Ez: (nx+1)*(ny+1)*nz
    std::vector<double> Ex, Ey, Ez, Jx, Jy, Jz;
    EdgeEMF(int nx_, int ny_, int nz_)
        : nx(nx_), ny(ny_), nz(nz_),
          Ex(nx_ * (ny_ + 1) * (nz_ + 1), 0.0),
          Ey((nx_ + 1) * ny_ * (nz_ + 1), 0.0),
          Ez((nx_ + 1) * (ny_ + 1) * nz_, 0.0),
          Jx(nx_ * (ny_ + 1) * (nz_ + 1), 0.0),
          Jy((nx_ + 1) * ny_ * (nz_ + 1), 0.0),
          Jz((nx_ + 1) * (ny_ + 1) * nz_, 0.0) {}
    inline int iEx(int i, int j, int k) const { return (i * (ny + 1) + j) * (nz + 1) + k; }
    inline int iEy(int i, int j, int k) const { return (i * ny + j) * (nz + 1) + k; }
    inline int iEz(int i, int j, int k) const { return (i * (ny + 1) + j) * nz + k; }
};

static void compute_J_and_E(const State& s, const Params& p, EdgeEMF& emf,
                            bool include_hydro_E = true, bool periodic_z_whistler = false) {
    const int nx = s.nx, ny = s.ny, nz = s.nz;
    const double idx = 1.0 / s.dx, idy = 1.0 / s.dy, idz = 1.0 / s.dz;
    auto gz = [&](int k) -> int {
        if (periodic_z_whistler) { k %= nz; return k < 0 ? k + nz : k; }
        return std::max(0, std::min(nz - 1, k));
    };
    auto getBx = [&](int i, int j, int k) {
        return s.Bx[s.idxBx(s.wrapx(i), s.wrapy(j), gz(k))];
    };
    auto getBy = [&](int i, int j, int k) {
        return s.By[s.idxBy(s.wrapx(i), s.wrapy(j), gz(k))];
    };
    auto getBz = [&](int i, int j, int k) {
        if (periodic_z_whistler) { k %= nz; if (k < 0) k += nz; return s.Bz[s.idxBz(s.wrapx(i), s.wrapy(j), k)]; }
        if (k <= 0 || k >= nz) return 0.0;
        return s.Bz[s.idxBz(s.wrapx(i), s.wrapy(j), k)];
    };

    // Edge-centered J = curl(B)
    #pragma omp parallel for collapse(2)
    for (int i = 0; i < nx; ++i)
        for (int j = 0; j < ny + 1; ++j)
            for (int k = 0; k < nz + 1; ++k) {
                double jx = (getBz(i, j, k) - getBz(i, j - 1, k)) * idy
                          - (getBy(i, j, k) - getBy(i, j, k - 1)) * idz;
                if (!periodic_z_whistler && (k == 0 || k == nz)) jx = 0.0;
                emf.Jx[emf.iEx(i, j, k)] = jx;
            }
    #pragma omp parallel for collapse(2)
    for (int i = 0; i < nx + 1; ++i)
        for (int j = 0; j < ny; ++j)
            for (int k = 0; k < nz + 1; ++k) {
                double jy = (getBx(i, j, k) - getBx(i, j, k - 1)) * idz
                          - (getBz(i, j, k) - getBz(i - 1, j, k)) * idx;
                if (!periodic_z_whistler && (k == 0 || k == nz)) jy = 0.0;
                emf.Jy[emf.iEy(i, j, k)] = jy;
            }
    #pragma omp parallel for collapse(2)
    for (int i = 0; i < nx + 1; ++i)
        for (int j = 0; j < ny + 1; ++j)
            for (int k = 0; k < nz; ++k) {
                emf.Jz[emf.iEz(i, j, k)] = (getBy(i, j, k) - getBy(i - 1, j, k)) * idx
                                         - (getBx(i, j, k) - getBx(i, j - 1, k)) * idy;
            }

    auto jx_e = [&](int i, int j, int k) {
        return emf.Jx[emf.iEx(s.wrapx(i), s.wrapy(j), periodic_z_whistler ? (k % nz + nz) % nz : std::max(0, std::min(nz, k)))];
    };
    auto jy_e = [&](int i, int j, int k) {
        return emf.Jy[emf.iEy(s.wrapx(i), s.wrapy(j), periodic_z_whistler ? (k % nz + nz) % nz : std::max(0, std::min(nz, k)))];
    };
    auto jz_e = [&](int i, int j, int k) {
        return emf.Jz[emf.iEz(s.wrapx(i), s.wrapy(j), gz(k))];
    };

    // Edge-centered E = -(u - di*J/rho) x B + eta*J
    // Ex at (i, j-1/2, k-1/2)
    #pragma omp parallel for collapse(2)
    for (int i = 0; i < nx; ++i)
        for (int j = 0; j < ny; ++j)
            for (int k = 0; k < nz + 1; ++k) {
                if (!periodic_z_whistler && (k == 0 || k == nz)) {
                    emf.Ex[emf.iEx(i, j, k)] = 0.0;
                    continue;
                }
                double rho_e = 0.0, uy_e = 0.0, uz_e = 0.0;
                if (include_hydro_E || p.di != 0.0) {
                    int jm = s.wrapy(j - 1), km = gz(k - 1), kp = gz(k);
                    double r00 = s.rho[s.idxC(i, jm, km)], r01 = s.rho[s.idxC(i, jm, kp)];
                    double r10 = s.rho[s.idxC(i, j, km)],  r11 = s.rho[s.idxC(i, j, kp)];
                    rho_e = 0.25 * (r00 + r01 + r10 + r11);
                    if (include_hydro_E) {
                        uy_e = 0.25 * (s.my[s.idxC(i, jm, km)] / r00 + s.my[s.idxC(i, jm, kp)] / r01
                                     + s.my[s.idxC(i, j, km)] / r10  + s.my[s.idxC(i, j, kp)] / r11);
                        double sg = (!periodic_z_whistler && (k == 0 || k == nz)) ? 0.0 : 1.0;
                        uz_e = sg * 0.25 * (s.mz[s.idxC(i, jm, km)] / r00 + s.mz[s.idxC(i, jm, kp)] / r01
                                          + s.mz[s.idxC(i, j, km)] / r10  + s.mz[s.idxC(i, j, kp)] / r11);
                    }
                }
                double Jy_a = 0.25 * (jy_e(i, j - 1, k) + jy_e(i + 1, j - 1, k) + jy_e(i, j, k) + jy_e(i + 1, j, k));
                double Jz_a = 0.25 * (jz_e(i, j, k - 1) + jz_e(i + 1, j, k - 1) + jz_e(i, j, k) + jz_e(i + 1, j, k));
                double By_a = 0.5 * (getBy(i, j, k - 1) + getBy(i, j, k));
                double Bz_a = 0.5 * (getBz(i, j - 1, k) + getBz(i, j, k));
                if (p.di != 0.0) {
                    uy_e -= p.di * Jy_a / rho_e;
                    uz_e -= p.di * Jz_a / rho_e;
                }
                double ex = -(uy_e * Bz_a - uz_e * By_a) + p.eta * emf.Jx[emf.iEx(i, j, k)];
                emf.Ex[emf.iEx(i, j, k)] = ex;
            }
    // periodic copy in y for Ex
    for (int i = 0; i < nx; ++i)
        for (int k = 0; k < nz + 1; ++k)
            emf.Ex[emf.iEx(i, ny, k)] = emf.Ex[emf.iEx(i, 0, k)];
    if (periodic_z_whistler)
        for (int i = 0; i < nx; ++i)
            for (int j = 0; j <= ny; ++j)
                emf.Ex[emf.iEx(i, j, nz)] = emf.Ex[emf.iEx(i, j, 0)];

    // Ey at (i-1/2, j, k-1/2)
    #pragma omp parallel for collapse(2)
    for (int i = 0; i < nx; ++i)
        for (int j = 0; j < ny; ++j)
            for (int k = 0; k < nz + 1; ++k) {
                if (!periodic_z_whistler && (k == 0 || k == nz)) {
                    emf.Ey[emf.iEy(i, j, k)] = 0.0;
                    continue;
                }
                double rho_e = 0.0, ux_e = 0.0, uz_e = 0.0;
                if (include_hydro_E || p.di != 0.0) {
                    int im = s.wrapx(i - 1), km = gz(k - 1), kp = gz(k);
                    double r00 = s.rho[s.idxC(im, j, km)], r01 = s.rho[s.idxC(im, j, kp)];
                    double r10 = s.rho[s.idxC(i, j, km)],  r11 = s.rho[s.idxC(i, j, kp)];
                    rho_e = 0.25 * (r00 + r01 + r10 + r11);
                    if (include_hydro_E) {
                        ux_e = 0.25 * (s.mx[s.idxC(im, j, km)] / r00 + s.mx[s.idxC(im, j, kp)] / r01
                                     + s.mx[s.idxC(i, j, km)] / r10  + s.mx[s.idxC(i, j, kp)] / r11);
                        uz_e = 0.25 * (s.mz[s.idxC(im, j, km)] / r00 + s.mz[s.idxC(im, j, kp)] / r01
                                     + s.mz[s.idxC(i, j, km)] / r10  + s.mz[s.idxC(i, j, kp)] / r11);
                    }
                }
                double Jx_a = 0.25 * (jx_e(i - 1, j, k) + jx_e(i, j, k) + jx_e(i - 1, j + 1, k) + jx_e(i, j + 1, k));
                double Jz_a = 0.25 * (jz_e(i, j, k - 1) + jz_e(i, j + 1, k - 1) + jz_e(i, j, k) + jz_e(i, j + 1, k));
                double Bx_a = 0.5 * (getBx(i, j, k - 1) + getBx(i, j, k));
                double Bz_a = 0.5 * (getBz(i - 1, j, k) + getBz(i, j, k));
                if (p.di != 0.0) {
                    ux_e -= p.di * Jx_a / rho_e;
                    uz_e -= p.di * Jz_a / rho_e;
                }
                emf.Ey[emf.iEy(i, j, k)] = -(uz_e * Bx_a - ux_e * Bz_a) + p.eta * emf.Jy[emf.iEy(i, j, k)];
            }
    for (int j = 0; j < ny; ++j)
        for (int k = 0; k < nz + 1; ++k)
            emf.Ey[emf.iEy(nx, j, k)] = emf.Ey[emf.iEy(0, j, k)];
    if (periodic_z_whistler)
        for (int i = 0; i <= nx; ++i)
            for (int j = 0; j < ny; ++j)
                emf.Ey[emf.iEy(i, j, nz)] = emf.Ey[emf.iEy(i, j, 0)];

    // Ez at (i-1/2, j-1/2, k)
    #pragma omp parallel for collapse(2)
    for (int i = 0; i < nx; ++i)
        for (int j = 0; j < ny; ++j)
            for (int k = 0; k < nz; ++k) {
                int im = s.wrapx(i - 1), jm = s.wrapy(j - 1);
                double r00 = s.rho[s.idxC(im, jm, k)], r01 = s.rho[s.idxC(im, j, k)];
                double r10 = s.rho[s.idxC(i, jm, k)],  r11 = s.rho[s.idxC(i, j, k)];
                double rho_e = 0.25 * (r00 + r01 + r10 + r11);
                double ux_e = 0.0, uy_e = 0.0;
                if (include_hydro_E) {
                    ux_e = 0.25 * (s.mx[s.idxC(im, jm, k)] / r00 + s.mx[s.idxC(im, j, k)] / r01
                                 + s.mx[s.idxC(i, jm, k)] / r10  + s.mx[s.idxC(i, j, k)] / r11);
                    uy_e = 0.25 * (s.my[s.idxC(im, jm, k)] / r00 + s.my[s.idxC(im, j, k)] / r01
                                 + s.my[s.idxC(i, jm, k)] / r10  + s.my[s.idxC(i, j, k)] / r11);
                }
                double Jx_a = 0.25 * (jx_e(i - 1, j, k) + jx_e(i, j, k) + jx_e(i - 1, j, k + 1) + jx_e(i, j, k + 1));
                double Jy_a = 0.25 * (jy_e(i, j - 1, k) + jy_e(i, j, k) + jy_e(i, j - 1, k + 1) + jy_e(i, j, k + 1));
                double Bx_a = 0.5 * (getBx(i, j - 1, k) + getBx(i, j, k));
                double By_a = 0.5 * (getBy(i - 1, j, k) + getBy(i, j, k));
                if (p.di != 0.0) {
                    ux_e -= p.di * Jx_a / rho_e;
                    uy_e -= p.di * Jy_a / rho_e;
                }
                emf.Ez[emf.iEz(i, j, k)] = -(ux_e * By_a - uy_e * Bx_a) + p.eta * emf.Jz[emf.iEz(i, j, k)];
            }
    for (int j = 0; j < ny; ++j)
        for (int k = 0; k < nz; ++k)
            emf.Ez[emf.iEz(nx, j, k)] = emf.Ez[emf.iEz(0, j, k)];
    for (int i = 0; i <= nx; ++i)
        for (int k = 0; k < nz; ++k)
            emf.Ez[emf.iEz(i, ny, k)] = emf.Ez[emf.iEz(i, 0, k)];
}

static void compute_hydro_rhs(const State& s, const Params& p, const EdgeEMF& emf,
                              std::vector<double>& drho, std::vector<double>& dmx,
                              std::vector<double>& dmy, std::vector<double>& dmz,
                              std::vector<double>& deint) {
    const int nx = s.nx, ny = s.ny, nz = s.nz;
    const double idx = 1.0 / s.dx, idy = 1.0 / s.dy, idz = 1.0 / s.dz;
    const double gm1 = p.gamma - 1.0;

    // Precompute cell-centered B and J and total pressure
    int N = nx * ny * nz;
    std::vector<double> Bcx(N), Bcy(N), Bcz(N), ux(N), uy(N), uz(N), pres(N), Jcx(N), Jcy(N), Jcz(N);
    #pragma omp parallel for collapse(2)
    for (int i = 0; i < nx; ++i)
        for (int j = 0; j < ny; ++j)
            for (int k = 0; k < nz; ++k) {
                int c = s.idxC(i, j, k);
                double ri = 1.0 / s.rho[c];
                ux[c] = s.mx[c] * ri;
                uy[c] = s.my[c] * ri;
                uz[c] = s.mz[c] * ri;
                Bcx[c] = s.cell_bx(i, j, k);
                Bcy[c] = s.cell_by(i, j, k);
                Bcz[c] = s.cell_bz(i, j, k);
                pres[c] = gm1 * s.eint[c];
                Jcx[c] = 0.25 * (emf.Jx[emf.iEx(i, j, k)] + emf.Jx[emf.iEx(i, j + 1, k)]
                               + emf.Jx[emf.iEx(i, j, k + 1)] + emf.Jx[emf.iEx(i, j + 1, k + 1)]);
                Jcy[c] = 0.25 * (emf.Jy[emf.iEy(i, j, k)] + emf.Jy[emf.iEy(i + 1, j, k)]
                               + emf.Jy[emf.iEy(i, j, k + 1)] + emf.Jy[emf.iEy(i + 1, j, k + 1)]);
                Jcz[c] = 0.25 * (emf.Jz[emf.iEz(i, j, k)] + emf.Jz[emf.iEz(i + 1, j, k)]
                               + emf.Jz[emf.iEz(i, j + 1, k)] + emf.Jz[emf.iEz(i + 1, j + 1, k)]);
            }

    // Helper: ghost-cell values with conducting free-slip walls at z=0, Lz
    auto getC = [&](const std::vector<double>& a, int i, int j, int k, double zsign = 1.0) -> double {
        i = s.wrapx(i); j = s.wrapy(j);
        if (k < 0) return zsign * a[s.idxC(i, j, 0)];
        if (k >= nz) return zsign * a[s.idxC(i, j, nz - 1)];
        return a[s.idxC(i, j, k)];
    };

    // Pure central 2nd-order conservative hydrodynamics + Lorentz JxB + explicit eta*J^2 + explicit nu*lap(u) + D_rho*lap(rho)
    // Using non-conservative Lorentz force J x B? Actually in MHD, Maxwell stress tensor is
    // div(B B - 0.5 B^2 I); using central grad(p + 0.5*B^2) ensures EXACT cancellation of dp/dz + d(0.5*B^2)/dz = 0!
    #pragma omp parallel for collapse(2)
    for (int i = 0; i < nx; ++i)
        for (int j = 0; j < ny; ++j)
            for (int k = 0; k < nz; ++k) {
                int c = s.idxC(i, j, k);
                // X-fluxes (periodic)
                int im = s.wrapx(i - 1), ip = s.wrapx(i + 1);
                int jm = s.wrapy(j - 1), jp = s.wrapy(j + 1);
                int cmx = s.idxC(im, j, k), cpx = s.idxC(ip, j, k);
                int cmy = s.idxC(i, jm, k), cpy = s.idxC(i, jp, k);

                double dr = -0.5 * idx * (s.mx[cpx] - s.mx[cmx])
                            -0.5 * idy * (s.my[cpy] - s.my[cmy])
                            -0.5 * idz * (getC(s.mz, i, j, k + 1, -1.0) - getC(s.mz, i, j, k - 1, -1.0));

                // Momentum advective div(m u)
                double d_mx = -0.5 * idx * (s.mx[cpx] * ux[cpx] - s.mx[cmx] * ux[cmx])
                              -0.5 * idy * (s.mx[cpy] * uy[cpy] - s.mx[cmy] * uy[cmy])
                              -0.5 * idz * (getC(s.mx, i, j, k + 1) * getC(uz, i, j, k + 1, -1.0)
                                          - getC(s.mx, i, j, k - 1) * getC(uz, i, j, k - 1, -1.0));
                double d_my = -0.5 * idx * (s.my[cpx] * ux[cpx] - s.my[cmx] * ux[cmx])
                              -0.5 * idy * (s.my[cpy] * uy[cpy] - s.my[cmy] * uy[cmy])
                              -0.5 * idz * (getC(s.my, i, j, k + 1) * getC(uz, i, j, k + 1, -1.0)
                                          - getC(s.my, i, j, k - 1) * getC(uz, i, j, k - 1, -1.0));
                double d_mz = -0.5 * idx * (s.mz[cpx] * ux[cpx] - s.mz[cmx] * ux[cmx])
                              -0.5 * idy * (s.mz[cpy] * uy[cpy] - s.mz[cmy] * uy[cmy])
                              -0.5 * idz * (getC(s.mz, i, j, k + 1, -1.0) * getC(uz, i, j, k + 1, -1.0)
                                          - getC(s.mz, i, j, k - 1, -1.0) * getC(uz, i, j, k - 1, -1.0));

                // Total pressure gradient -grad(p + 0.5*B^2) + (B.grad)B  (exact discrete equilibrium balance in z!)
                auto ptot = [&](int ii, int jj, int kk) {
                    double pp = getC(pres, ii, jj, kk);
                    double bx = getC(Bcx, ii, jj, kk);
                    double by = getC(Bcy, ii, jj, kk);
                    double bz = getC(Bcz, ii, jj, kk, -1.0);
                    return pp + 0.5 * (bx * bx + by * by + bz * bz);
                };
                d_mx -= 0.5 * idx * (ptot(i + 1, j, k) - ptot(i - 1, j, k));
                d_my -= 0.5 * idy * (ptot(i, j + 1, k) - ptot(i, j - 1, k));
                d_mz -= 0.5 * idz * (ptot(i, j, k + 1) - ptot(i, j, k - 1));
                // Tension (B . grad) B
                double bx0 = Bcx[c], by0 = Bcy[c], bz0 = Bcz[c];
                d_mx += bx0 * 0.5 * idx * (Bcx[cpx] - Bcx[cmx])
                      + by0 * 0.5 * idy * (Bcx[cpy] - Bcx[cmy])
                      + bz0 * 0.5 * idz * (getC(Bcx, i, j, k + 1) - getC(Bcx, i, j, k - 1));
                d_my += bx0 * 0.5 * idx * (Bcy[cpx] - Bcy[cmx])
                      + by0 * 0.5 * idy * (Bcy[cpy] - Bcy[cmy])
                      + bz0 * 0.5 * idz * (getC(Bcy, i, j, k + 1) - getC(Bcy, i, j, k - 1));
                d_mz += bx0 * 0.5 * idx * (Bcz[cpx] - Bcz[cmx])
                      + by0 * 0.5 * idy * (Bcz[cpy] - Bcz[cmy])
                      + bz0 * 0.5 * idz * (getC(Bcz, i, j, k + 1, -1.0) - getC(Bcz, i, j, k - 1, -1.0));

                // Internal energy: de_int/dt = -div(e_int u) - p div(u) + eta*J^2 + rho*nu*|grad u|^2
                double div_u = 0.5 * idx * (ux[cpx] - ux[cmx])
                             + 0.5 * idy * (uy[cpy] - uy[cmy])
                             + 0.5 * idz * (getC(uz, i, j, k + 1, -1.0) - getC(uz, i, j, k - 1, -1.0));
                double d_ei = -0.5 * idx * (s.eint[cpx] * ux[cpx] - s.eint[cmx] * ux[cmx])
                              -0.5 * idy * (s.eint[cpy] * uy[cpy] - s.eint[cmy] * uy[cmy])
                              -0.5 * idz * (getC(s.eint, i, j, k + 1) * getC(uz, i, j, k + 1, -1.0)
                                          - getC(s.eint, i, j, k - 1) * getC(uz, i, j, k - 1, -1.0))
                              - pres[c] * div_u;

                // Explicit viscous term: rho*nu*lap(u) + viscous heating rho*nu*|grad u|^2
                auto lap = [&](const std::vector<double>& a, double zs = 1.0) {
                    return (a[cpx] - 2.0 * a[c] + a[cmx]) * idx * idx
                         + (a[cpy] - 2.0 * a[c] + a[cmy]) * idy * idy
                         + (getC(a, i, j, k + 1, zs) - 2.0 * a[c] + getC(a, i, j, k - 1, zs)) * idz * idz;
                };
                if (p.nu > 0.0) {
                    double rc = s.rho[c];
                    d_mx += rc * p.nu * lap(ux, 1.0);
                    d_my += rc * p.nu * lap(uy, 1.0);
                    d_mz += rc * p.nu * lap(uz, -1.0);
                    auto gr2 = [&](const std::vector<double>& a, double zs = 1.0) {
                        double gx = 0.5 * idx * (a[cpx] - a[cmx]);
                        double gy = 0.5 * idy * (a[cpy] - a[cmy]);
                        double gz_ = 0.5 * idz * (getC(a, i, j, k + 1, zs) - getC(a, i, j, k - 1, zs));
                        return gx * gx + gy * gy + gz_ * gz_;
                    };
                    d_ei += rc * p.nu * (gr2(ux, 1.0) + gr2(uy, 1.0) + gr2(uz, -1.0));
                }
                if (p.eta > 0.0) {
                    d_ei += p.eta * (Jcx[c] * Jcx[c] + Jcy[c] * Jcy[c] + Jcz[c] * Jcz[c]);
                }
                if (p.D_rho > 0.0) {
                    dr += p.D_rho * lap(s.rho, 1.0);
                    d_ei += p.D_rho * lap(s.eint, 1.0);
                }

                // Mild Rusanov-like stabilization (optional, e.g. for extreme density contrast)
                if (p.rusanov > 0.0) {
                    double cf = std::sqrt(p.gamma * pres[c] / s.rho[c] + (bx0*bx0 + by0*by0 + bz0*bz0) / s.rho[c]);
                    double a = p.rusanov * 0.5 * cf;
                    auto diff2 = [&](const std::vector<double>& q, double zs = 1.0) {
                        return a * (s.dx * (q[cpx] - 2.0 * q[c] + q[cmx]) * idx * idx
                                  + s.dy * (q[cpy] - 2.0 * q[c] + q[cmy]) * idy * idy
                                  + s.dz * (getC(q, i, j, k + 1, zs) - 2.0 * q[c] + getC(q, i, j, k - 1, zs)) * idz * idz);
                    };
                    dr += diff2(s.rho, 1.0);
                    d_mx += diff2(s.mx, 1.0);
                    d_my += diff2(s.my, 1.0);
                    d_mz += diff2(s.mz, -1.0);
                    d_ei += diff2(s.eint, 1.0);
                }

                drho[c] = dr; dmx[c] = d_mx; dmy[c] = d_my; dmz[c] = d_mz; deint[c] = d_ei;
            }
}

static void faraday_update(const State& s0, const EdgeEMF& emf, double dt, State& s1, bool periodic_z_whistler = false) {
    const int nx = s0.nx, ny = s0.ny, nz = s0.nz;
    const double idx = 1.0 / s0.dx, idy = 1.0 / s0.dy, idz = 1.0 / s0.dz;
    #pragma omp parallel for collapse(2)
    for (int i = 0; i < nx; ++i)
        for (int j = 0; j < ny; ++j)
            for (int k = 0; k < nz; ++k) {
                double dEz_dy = (emf.Ez[emf.iEz(i, j + 1, k)] - emf.Ez[emf.iEz(i, j, k)]) * idy;
                double dEy_dz = (emf.Ey[emf.iEy(i, j, k + 1)] - emf.Ey[emf.iEy(i, j, k)]) * idz;
                s1.Bx[s1.idxBx(i, j, k)] = s0.Bx[s0.idxBx(i, j, k)] - dt * (dEz_dy - dEy_dz);

                double dEx_dz = (emf.Ex[emf.iEx(i, j, k + 1)] - emf.Ex[emf.iEx(i, j, k)]) * idz;
                double dEz_dx = (emf.Ez[emf.iEz(i + 1, j, k)] - emf.Ez[emf.iEz(i, j, k)]) * idx;
                s1.By[s1.idxBy(i, j, k)] = s0.By[s0.idxBy(i, j, k)] - dt * (dEx_dz - dEz_dx);
            }
    int kz_end = periodic_z_whistler ? nz : nz;
    int kz_start = periodic_z_whistler ? 0 : 1;
    #pragma omp parallel for collapse(2)
    for (int i = 0; i < nx; ++i)
        for (int j = 0; j < ny; ++j)
            for (int k = kz_start; k < kz_end; ++k) {
                double dEy_dx = (emf.Ey[emf.iEy(i + 1, j, k)] - emf.Ey[emf.iEy(i, j, k)]) * idx;
                double dEx_dy = (emf.Ex[emf.iEx(i, j + 1, k)] - emf.Ex[emf.iEx(i, j, k)]) * idy;
                s1.Bz[s1.idxBz(i, j, k)] = s0.Bz[s0.idxBz(i, j, k)] - dt * (dEy_dx - dEx_dy);
            }
    if (periodic_z_whistler) {
        for (int i = 0; i < nx; ++i)
            for (int j = 0; j < ny; ++j)
                s1.Bz[s1.idxBz(i, j, nz)] = s1.Bz[s1.idxBz(i, j, 0)];
        for (int j = 0; j < ny; ++j)
            for (int k = 0; k < nz; ++k)
                s1.Bx[s1.idxBx(nx, j, k)] = s1.Bx[s1.idxBx(0, j, k)];
        for (int i = 0; i < nx; ++i)
            for (int k = 0; k < nz; ++k)
                s1.By[s1.idxBy(i, ny, k)] = s1.By[s1.idxBy(i, 0, k)];
    } else {
        s1.enforce_bcs();
    }
}

static double max_divB(const State& s) {
    double mx = 0.0;
    const double idx = 1.0 / s.dx, idy = 1.0 / s.dy, idz = 1.0 / s.dz;
    for (int i = 0; i < s.nx; ++i)
        for (int j = 0; j < s.ny; ++j)
            for (int k = 0; k < s.nz; ++k) {
                double d = (s.Bx[s.idxBx(i + 1, j, k)] - s.Bx[s.idxBx(i, j, k)]) * idx
                         + (s.By[s.idxBy(i, j + 1, k)] - s.By[s.idxBy(i, j, k)]) * idy
                         + (s.Bz[s.idxBz(i, j, k + 1)] - s.Bz[s.idxBz(i, j, k)]) * idz;
                if (std::abs(d) > mx) mx = std::abs(d);
            }
    return mx;
}

static void energies(const State& s, double& Ek, double& Eb, double& Ei) {
    Ek = Eb = Ei = 0.0;
    double dV = s.dx * s.dy * s.dz;
    for (int i = 0; i < s.nx; ++i)
        for (int j = 0; j < s.ny; ++j)
            for (int k = 0; k < s.nz; ++k) {
                int c = s.idxC(i, j, k);
                Ek += 0.5 * (s.mx[c]*s.mx[c] + s.my[c]*s.my[c] + s.mz[c]*s.mz[c]) / s.rho[c];
                double bx = s.cell_bx(i, j, k), by = s.cell_by(i, j, k), bz = s.cell_bz(i, j, k);
                Eb += 0.5 * (bx*bx + by*by + bz*bz);
                Ei += s.eint[c];
            }
    Ek *= dV; Eb *= dV; Ei *= dV;
}

static double compute_dt(const State& s, const Params& p, int& n_sub) {
    double dmin = std::min({s.dx, s.dy, s.dz});
    double vmax = 0.0, bmax_r = 0.0;
    const double gm1 = p.gamma - 1.0;
    for (int i = 0; i < s.nx; ++i)
        for (int j = 0; j < s.ny; ++j)
            for (int k = 0; k < s.nz; ++k) {
                int c = s.idxC(i, j, k);
                double rc = s.rho[c];
                double u = std::sqrt(s.mx[c]*s.mx[c] + s.my[c]*s.my[c] + s.mz[c]*s.mz[c]) / rc;
                double bx = s.cell_bx(i, j, k), by = s.cell_by(i, j, k), bz = s.cell_bz(i, j, k);
                double b2 = bx*bx + by*by + bz*bz;
                double cs2 = p.gamma * gm1 * s.eint[c] / rc;
                double va2 = b2 / rc;
                double cf = std::sqrt(std::max(0.0, cs2 + va2));
                if (u + cf > vmax) vmax = u + cf;
                double br = std::sqrt(b2) / rc;
                if (br > bmax_r) bmax_r = br;
            }
    double dt_mhd = p.cfl * dmin / std::max(vmax, 1e-6);
    double diff = std::max({p.eta, p.nu, p.D_rho});
    if (diff > 0.0) dt_mhd = std::min(dt_mhd, 0.12 * dmin * dmin / diff);
    if (p.di > 0.0) {
        double dt_h = p.cfl_hall * dmin * dmin / (PI * p.di * std::max(bmax_r, 1e-6));
        if (p.force_sub > 0) {
            n_sub = p.force_sub;
            dt_mhd = std::min(dt_mhd, n_sub * dt_h);
        } else {
            n_sub = std::max(1, (int)std::ceil(dt_mhd / dt_h));
            if (n_sub > p.n_sub_max) {
                n_sub = p.n_sub_max;
                dt_mhd = n_sub * dt_h;
            }
        }
    } else {
        n_sub = 1;
    }
    return dt_mhd;
}

static void init_asymmetric_sheet(State& s, const Params& p) {
    // B1 at z < 0 along angle alpha0; B2 at z > 0 along angle alpha0 + theta
    double a0 = p.alpha0_deg * PI / 180.0;
    double th = p.theta_deg * PI / 180.0;
    double B1x = p.B1 * std::cos(a0), B1y = p.B1 * std::sin(a0);
    double B2x = p.B1 * p.b * std::cos(a0 + th), B2y = p.B1 * p.b * std::sin(a0 + th);
    double Lz = s.nz * s.dz, Lx = s.nx * s.dx, Ly = s.ny * s.dy;
    double p1 = 0.5 * p.beta1 * p.B1 * p.B1;
    double ptot = p1 + 0.5 * p.B1 * p.B1;
    double gm1 = p.gamma - 1.0;

    auto Bsheet = [&](double z, double& bx, double& by) {
        double t = std::tanh(z / p.delta);
        bx = 0.5 * (B1x + B2x) + 0.5 * (B2x - B1x) * t;
        by = 0.5 * (B1y + B2y) + 0.5 * (B2y - B1y) * t;
    };

    for (int i = 0; i <= s.nx; ++i)
        for (int j = 0; j < s.ny; ++j)
            for (int k = 0; k < s.nz; ++k) {
                double z = -0.5 * Lz + (k + 0.5) * s.dz;
                double bx, by; Bsheet(z, bx, by);
                s.Bx[s.idxBx(i, j, k)] = bx;
            }
    for (int i = 0; i < s.nx; ++i)
        for (int j = 0; j <= s.ny; ++j)
            for (int k = 0; k < s.nz; ++k) {
                double z = -0.5 * Lz + (k + 0.5) * s.dz;
                double bx, by; Bsheet(z, bx, by);
                s.By[s.idxBy(i, j, k)] = by;
            }
    for (int i = 0; i < s.nx; ++i)
        for (int j = 0; j < s.ny; ++j)
            for (int k = 0; k <= s.nz; ++k)
                s.Bz[s.idxBz(i, j, k)] = 0.0;

    // Optional divergence-free localized 3D perturbation: B += curl(A), with
    // A = pert_amp * exp(-((x-Lx/2)^2+(y-Ly/2)^2)/wxy^2 - z^2/wz^2) * z_hat? No: we want dBz != 0!
    // Use A = pert_amp * exp(-(r^2/wxy^2 + z^2/wz^2)) * (cos(phi_p) x_hat + sin(phi_p) y_hat) -> isotropic!
    // Actually isotropic scalar vector potential A = A0 * g(x,y,z) -> better: axisymmetric ring!
    // Wait: a pinch of Bx, By using A_x = 0, A_y = 0 leaves Bz=0! Instead take a 3D dipole-like
    // vector potential: A_r = 0, A_phi(r,z) => curl(A) is axisymmetric around z-axis -> NO preferred angle!
    // Specifically: A_x = -A0 * (y-yc)/w * g, A_y = +A0 * (x-xc)/w * g, A_z = 0 (purely axisymmetric!).
    // Check curl(A): B_z = dAy/dx - dAx/dy = 2 A0/w * (1 - r^2/w^2) * g (axisymmetric pinch!),
    //                B_x = -dAy/dz = +A0*(x-xc)/w * (2z/wz^2)*g, B_y = +dAx/dz = -A0*(y-yc)/w * (2z/wz^2)*g!
    // Because A_phi is strictly SO(2)-invariant in (x,y), it imposes ZERO directional bias on alpha_3D!
    if (p.pert_amp != 0.0) {
        double xc = 0.5 * Lx, yc = 0.5 * Ly;
        auto g_fn = [&](double x, double y, double z) {
            double rx = x - xc, ry = y - yc;
            double cx = std::cos(PI * rx / Lx);
            double cy = std::cos(PI * ry / Ly);
            double cz = std::cos(PI * z / Lz);
            return (cx * cx) * (cy * cy) * (cz * cz)
                 * std::exp(-(rx * rx + ry * ry) / (p.pert_wxy * p.pert_wxy) - (z * z) / (p.pert_wz * p.pert_wz));
        };
        auto Ax = [&](double x, double y, double z) {
            return -p.pert_amp * (y - yc) / p.pert_wxy * g_fn(x, y, z);
        };
        auto Ay = [&](double x, double y, double z) {
            return  p.pert_amp * (x - xc) / p.pert_wxy * g_fn(x, y, z);
        };
        // Exact discrete CT curl on faces guarantees div(B) = 0 to machine precision!
        for (int i = 0; i < s.nx; ++i)
            for (int j = 0; j < s.ny; ++j)
                for (int k = 0; k < s.nz; ++k) {
                    double xf = i * s.dx, yf = (j + 0.5) * s.dy;
                    double z0 = -0.5 * Lz + k * s.dz, z1 = z0 + s.dz;
                    s.Bx[s.idxBx(i, j, k)] -= (Ay(xf, yf, z1) - Ay(xf, yf, z0)) / s.dz;
                }
        for (int i = 0; i < s.nx; ++i)
            for (int j = 0; j < s.ny; ++j)
                for (int k = 0; k < s.nz; ++k) {
                    double xf = (i + 0.5) * s.dx, yf = j * s.dy;
                    double z0 = -0.5 * Lz + k * s.dz, z1 = z0 + s.dz;
                    s.By[s.idxBy(i, j, k)] += (Ax(xf, yf, z1) - Ax(xf, yf, z0)) / s.dz;
                }
        for (int i = 0; i < s.nx; ++i)
            for (int j = 0; j < s.ny; ++j)
                for (int k = 1; k < s.nz; ++k) {
                    double x0 = i * s.dx, x1 = x0 + s.dx;
                    double y0 = j * s.dy, y1 = y0 + s.dy;
                    double zf = -0.5 * Lz + k * s.dz;
                    s.Bz[s.idxBz(i, j, k)] += (Ay(x1, y0 + 0.5 * s.dy, zf) - Ay(x0, y0 + 0.5 * s.dy, zf)) / s.dx
                                            - (Ax(x0 + 0.5 * s.dx, y1, zf) - Ax(x0 + 0.5 * s.dx, y0, zf)) / s.dy;
                }
    }
    s.enforce_bcs();

    // Density & exact discrete pressure balance using unperturbed cell-centered B
    for (int i = 0; i < s.nx; ++i)
        for (int j = 0; j < s.ny; ++j)
            for (int k = 0; k < s.nz; ++k) {
                double z = -0.5 * Lz + (k + 0.5) * s.dz;
                double t = std::tanh(z / p.delta);
                int c = s.idxC(i, j, k);
                double bx, by; Bsheet(z, bx, by);
                double pres = ptot - 0.5 * (bx * bx + by * by);
                if (pres <= 1e-6) {
                    fprintf(stderr, "ERROR: negative pressure balance p=%.6e at z=%.3f\n", pres, z);
                    exit(2);
                }
                s.rho[c] = 0.5 * (1.0 + p.r) + 0.5 * (p.r - 1.0) * t;
                s.eint[c] = pres / gm1;
                s.mx[c] = s.my[c] = s.mz[c] = 0.0;
                if (p.pert_uz != 0.0) {
                    double x = (i + 0.5) * s.dx, y = (j + 0.5) * s.dy;
                    double rx = x - 0.5 * Lx, ry = y - 0.5 * Ly, rz = z - p.pert_z0;
                    double cx = std::cos(PI * rx / Lx), cy = std::cos(PI * ry / Ly), cz = std::cos(PI * z / Lz);
                    double env = (cx * cx) * (cy * cy) * (cz * cz)
                               * std::exp(-(rx * rx + ry * ry) / (p.pert_wxy * p.pert_wxy) - (rz * rz) / (p.pert_wz * p.pert_wz));
                    // Converging pinch inflow: uz < 0 for z > z0, uz > 0 for z < z0
                    double uz0 = -p.pert_uz * (rz / p.pert_wz) * env;
                    s.mz[c] = s.rho[c] * uz0;
                }
            }
}

static void step_rk2(State& s, const Params& p, double dt, int n_sub,
                     bool include_hydro_E = true, bool periodic_z_whistler = false) {
    State s1 = s;
    EdgeEMF emf(s.nx, s.ny, s.nz);
    int N = s.nx * s.ny * s.nz;
    std::vector<double> dr0(N), dmx0(N), dmy0(N), dmz0(N), dei0(N);
    std::vector<double> dr1(N), dmx1(N), dmy1(N), dmz1(N), dei1(N);

    if (include_hydro_E) {
        compute_J_and_E(s, p, emf, true, periodic_z_whistler);
        compute_hydro_rhs(s, p, emf, dr0, dmx0, dmy0, dmz0, dei0);
        // Predictor hydro
        #pragma omp parallel for
        for (int c = 0; c < N; ++c) {
            s1.rho[c]  = s.rho[c]  + dt * dr0[c];
            s1.mx[c]   = s.mx[c]   + dt * dmx0[c];
            s1.my[c]   = s.my[c]   + dt * dmy0[c];
            s1.mz[c]   = s.mz[c]   + dt * dmz0[c];
            s1.eint[c] = s.eint[c] + dt * dei0[c];
        }
    }
    // Predictor B (subcycled RK2 on Faraday+Hall)
    double dts = dt / n_sub;
    State sb = s;
    for (int sub = 0; sub < n_sub; ++sub) {
        State sbm = sb;
        compute_J_and_E(sb, p, emf, include_hydro_E, periodic_z_whistler);
        faraday_update(sb, emf, 0.5 * dts, sbm, periodic_z_whistler);
        compute_J_and_E(sbm, p, emf, include_hydro_E, periodic_z_whistler);
        faraday_update(sb, emf, dts, sbm, periodic_z_whistler);
        sb.Bx.swap(sbm.Bx); sb.By.swap(sbm.By); sb.Bz.swap(sbm.Bz);
    }
    s1.Bx = sb.Bx; s1.By = sb.By; s1.Bz = sb.Bz;

    if (include_hydro_E) {
        compute_J_and_E(s1, p, emf, true, periodic_z_whistler);
        compute_hydro_rhs(s1, p, emf, dr1, dmx1, dmy1, dmz1, dei1);
        #pragma omp parallel for
        for (int c = 0; c < N; ++c) {
            s.rho[c]  += 0.5 * dt * (dr0[c]  + dr1[c]);
            s.mx[c]   += 0.5 * dt * (dmx0[c] + dmx1[c]);
            s.my[c]   += 0.5 * dt * (dmy0[c] + dmy1[c]);
            s.mz[c]   += 0.5 * dt * (dmz0[c] + dmz1[c]);
            s.eint[c] += 0.5 * dt * (dei0[c] + dei1[c]);
            if (s.rho[c] <= 1e-6 || s.eint[c] <= 1e-7 || !std::isfinite(s.rho[c]) || !std::isfinite(s.eint[c])) {
                fprintf(stderr, "ABORT: bad state c=%d rho=%.3e eint=%.3e\n", c, s.rho[c], s.eint[c]);
                exit(3);
            }
        }
    }
    s.Bx = s1.Bx; s.By = s1.By; s.Bz = s1.Bz;
}

static void parse_args(int argc, char** argv, Params& p) {
    for (int i = 1; i < argc; ++i) {
        std::string a(argv[i]);
        auto eq = a.find('=');
        if (eq == std::string::npos) continue;
        std::string k = a.substr(0, eq), v = a.substr(eq + 1);
        if (k == "--nx") p.nx = std::stoi(v);
        else if (k == "--ny") p.ny = std::stoi(v);
        else if (k == "--nz") p.nz = std::stoi(v);
        else if (k == "--Lx") p.Lx = std::stod(v);
        else if (k == "--Ly") p.Ly = std::stod(v);
        else if (k == "--Lz") p.Lz = std::stod(v);
        else if (k == "--di") p.di = std::stod(v);
        else if (k == "--eta") p.eta = std::stod(v);
        else if (k == "--nu") p.nu = std::stod(v);
        else if (k == "--Drho") p.D_rho = std::stod(v);
        else if (k == "--rusanov") p.rusanov = std::stod(v);
        else if (k == "--cfl") p.cfl = std::stod(v);
        else if (k == "--cfl_hall") p.cfl_hall = std::stod(v);
        else if (k == "--t_end") p.t_end = std::stod(v);
        else if (k == "--max_steps") p.max_steps = std::stoi(v);
        else if (k == "--diag_every") p.diag_every = std::stoi(v);
        else if (k == "--b") p.b = std::stod(v);
        else if (k == "--r") p.r = std::stod(v);
        else if (k == "--theta") p.theta_deg = std::stod(v);
        else if (k == "--beta1") p.beta1 = std::stod(v);
        else if (k == "--delta") p.delta = std::stod(v);
        else if (k == "--alpha0") p.alpha0_deg = std::stod(v);
        else if (k == "--pert_amp") p.pert_amp = std::stod(v);
        else if (k == "--pert_uz") p.pert_uz = std::stod(v);
        else if (k == "--pert_wxy") p.pert_wxy = std::stod(v);
        else if (k == "--pert_wz") p.pert_wz = std::stod(v);
        else if (k == "--pert_z0") p.pert_z0 = std::stod(v);
        else if (k == "--force_sub") p.force_sub = std::stoi(v);
        else if (k == "--test") p.test = v;
        else if (k == "--out") p.out_prefix = v;
    }
}

int main(int argc, char** argv) {
    Params p;
    parse_args(argc, argv, p);

    if (p.test == "whistler") {
        // Pure linear whistler dispersion: B0 = z_hat, rho = 1, u = 0, periodic in z
        // Mode k = 2*pi/Lz => exact omega = di * B0 * k^2 / rho0 (electron-MHD limit)
        State s(4, 4, p.nz, 4.0, 4.0, p.Lz);
        double kz = 2.0 * PI / p.Lz;
        double eps = 1e-4;
        double B0 = 1.0;
        p.eta = 0.0; p.nu = 0.0; p.D_rho = 0.0;
        for (int i = 0; i <= s.nx; ++i)
            for (int j = 0; j < s.ny; ++j)
                for (int k = 0; k < s.nz; ++k) {
                    double z = (k + 0.5) * s.dz;
                    s.Bx[s.idxBx(i, j, k)] = eps * std::cos(kz * z);
                }
        for (int i = 0; i < s.nx; ++i)
            for (int j = 0; j <= s.ny; ++j)
                for (int k = 0; k < s.nz; ++k) {
                    double z = (k + 0.5) * s.dz;
                    s.By[s.idxBy(i, j, k)] = eps * std::sin(kz * z);
                }
        for (int i = 0; i < s.nx; ++i)
            for (int j = 0; j < s.ny; ++j)
                for (int k = 0; k <= s.nz; ++k)
                    s.Bz[s.idxBz(i, j, k)] = B0;
        double w_exact = p.di * B0 * kz * kz;
        double dt = 0.02 * (2.0 * PI / w_exact) / 20.0; // fine check
        if (p.cfl_hall > 0) dt = std::min(dt, p.cfl_hall * s.dz * s.dz / (PI * p.di * B0));
        double T_end = 2.0 * PI / w_exact; // 1 full period
        int nsteps = (int)std::ceil(T_end / dt);
        dt = T_end / nsteps;
        int nsub = p.force_sub > 0 ? p.force_sub : 1;
        // Track phase phi(t) = atan2(By(z0), Bx(z0))
        double phi_prev = std::atan2(s.By[s.idxBy(0, 0, 0)], s.Bx[s.idxBx(0, 0, 0)]);
        double phi_acc = 0.0;
        double Eb0, Ek0, Ei0; energies(s, Ek0, Eb0, Ei0);
        for (int n = 0; n < nsteps; ++n) {
            step_rk2(s, p, dt, nsub, false, true);
            double phi = std::atan2(s.By[s.idxBy(0, 0, 0)], s.Bx[s.idxBx(0, 0, 0)]);
            double dphi = phi - phi_prev;
            while (dphi > PI) dphi -= 2.0 * PI;
            while (dphi < -PI) dphi += 2.0 * PI;
            phi_acc += dphi;
            phi_prev = phi;
        }
        double Ek1, Eb1, Ei1; energies(s, Ek1, Eb1, Ei1);
        double w_num = std::abs(phi_acc) / T_end;
        printf("TEST_WHISTLER nz=%d Lz=%.2f di=%.2f nsub=%d steps=%d w_exact=%.6f w_num=%.6f rel_err=%.4e dEb_rel=%.4e divB=%.3e\n",
               p.nz, p.Lz, p.di, nsub, nsteps, w_exact, w_num, std::abs(w_num - w_exact) / w_exact,
               std::abs(Eb1 - Eb0) / Eb0, max_divB(s));
        return 0;
    }

    State s(p.nx, p.ny, p.nz, p.Lx, p.Ly, p.Lz);
    if (p.test == "eq" || p.test == "ideal") {
        p.eta = 0.0; p.nu = 0.0; p.D_rho = 0.0; p.rusanov = 0.0;
        if (p.test == "eq") p.pert_amp = 0.0;
    }
    init_asymmetric_sheet(s, p);
    double Ek0, Eb0, Ei0; energies(s, Ek0, Eb0, Ei0);
    double Et0 = Ek0 + Eb0 + Ei0;
    double divB0 = max_divB(s);

    double t = 0.0;
    int step = 0, n_sub = 1;
    double max_u = 0.0;
    FILE* fts = fopen((p.out_prefix + "_ts.csv").c_str(), "w");
    if (fts) fprintf(fts, "step,t,dt,n_sub,Ek,Eb,Ei,Etot,dE_rel,divB,max_J,max_u,psi_rec,dpsi_dt\n");

    auto compute_psi2d = [&](const State& st) -> double {
        if (st.ny != 1) return 0.0;
        double psi_best = 0.0;
        for (int k = st.nz / 6; k <= (5 * st.nz) / 6; ++k) {
            double ay = 0.0, a_min = 0.0, a_max = 0.0;
            for (int i = 0; i < st.nx; ++i) {
                ay -= st.Bz[st.idxBz(i, 0, k)] * st.dx;
                if (ay < a_min) a_min = ay;
                if (ay > a_max) a_max = ay;
            }
            if (a_max - a_min > psi_best) psi_best = a_max - a_min;
        }
        return psi_best;
    };
    double psi_prev = compute_psi2d(s), t_prev_diag = 0.0;
    double dpsi_peak = 0.0, dpsi_avg_sum = 0.0; int dpsi_avg_cnt = 0;

    auto save_slice = [&](const std::string& path) {
        EdgeEMF emf(s.nx, s.ny, s.nz);
        compute_J_and_E(s, p, emf, true, false);
        std::ofstream fo(path);
        fo << "i,j,x,y,z_maxJ,J2_max,J2_int,J4_int,Epar_max,Bz_mid\n";
        for (int i = 0; i < s.nx; ++i)
            for (int j = 0; j < s.ny; ++j) {
                double j2m = 0.0, zm = 0.0, j2i = 0.0, j4i = 0.0, epm = 0.0;
                for (int k = 1; k < s.nz - 1; ++k) {
                    double jx = 0.25 * (emf.Jx[emf.iEx(i,j,k)] + emf.Jx[emf.iEx(i,j+1,k)] + emf.Jx[emf.iEx(i,j,k+1)] + emf.Jx[emf.iEx(i,j+1,k+1)]);
                    double jy = 0.25 * (emf.Jy[emf.iEy(i,j,k)] + emf.Jy[emf.iEy(i+1,j,k)] + emf.Jy[emf.iEy(i,j,k+1)] + emf.Jy[emf.iEy(i+1,j,k+1)]);
                    double jz = 0.25 * (emf.Jz[emf.iEz(i,j,k)] + emf.Jz[emf.iEz(i+1,j,k)] + emf.Jz[emf.iEz(i,j+1,k)] + emf.Jz[emf.iEz(i+1,j+1,k)]);
                    double j2 = jx*jx + jy*jy + jz*jz;
                    j2i += j2 * s.dz;
                    j4i += j2 * j2 * s.dz;
                    double ex = 0.25 * (emf.Ex[emf.iEx(i,j,k)] + emf.Ex[emf.iEx(i,j+1,k)] + emf.Ex[emf.iEx(i,j,k+1)] + emf.Ex[emf.iEx(i,j+1,k+1)]);
                    double ey = 0.25 * (emf.Ey[emf.iEy(i,j,k)] + emf.Ey[emf.iEy(i+1,j,k)] + emf.Ey[emf.iEy(i,j,k+1)] + emf.Ey[emf.iEy(i+1,j,k+1)]);
                    double ez = 0.25 * (emf.Ez[emf.iEz(i,j,k)] + emf.Ez[emf.iEz(i+1,j,k)] + emf.Ez[emf.iEz(i,j+1,k)] + emf.Ez[emf.iEz(i+1,j+1,k)]);
                    double bx = s.cell_bx(i, j, k), by = s.cell_by(i, j, k), bz = s.cell_bz(i, j, k);
                    double bmag = std::sqrt(bx*bx + by*by + bz*bz) + 1e-12;
                    double ep = (ex*bx + ey*by + ez*bz) / bmag;
                    if (std::abs(ep) > std::abs(epm)) epm = ep;
                    if (j2 > j2m) { j2m = j2; zm = -0.5 * p.Lz + (k + 0.5) * s.dz; }
                }
                // Pick Bz at max-current layer around center k, plus exact midplane
                double bzm = 0.0;
                for (int k = s.nz / 4; k <= (3 * s.nz) / 4; ++k) {
                    double bv = s.cell_bz(i, j, k);
                    if (std::abs(bv) > std::abs(bzm)) bzm = bv;
                }
                fo << i << "," << j << "," << (i + 0.5) * s.dx << "," << (j + 0.5) * s.dy << ","
                   << zm << "," << j2m << "," << j2i << "," << j4i << "," << epm << "," << bzm << "\n";
            }
    };
    bool saved_mid = false;
    while (t < p.t_end - 1e-12 && step < p.max_steps) {
        double dt = compute_dt(s, p, n_sub);
        if (t + dt > p.t_end) dt = p.t_end - t;
        step_rk2(s, p, dt, n_sub, true, false);
        t += dt; ++step;
        if (p.test == "run" && p.ny > 1 && !saved_mid && t >= 0.5 * p.t_end) {
            save_slice(p.out_prefix + "_mid_slice.csv");
            saved_mid = true;
        }

        if (step % p.diag_every == 0 || t >= p.t_end - 1e-12 || step == 1) {
            double Ek, Eb, Ei; energies(s, Ek, Eb, Ei);
            double Et = Ek + Eb + Ei;
            double mu = 0.0;
            for (int c = 0; c < s.nx * s.ny * s.nz; ++c) {
                double u = std::sqrt(s.mx[c]*s.mx[c] + s.my[c]*s.my[c] + s.mz[c]*s.mz[c]) / s.rho[c];
                if (u > mu) mu = u;
            }
            max_u = std::max(max_u, mu);
            EdgeEMF emf(s.nx, s.ny, s.nz);
            compute_J_and_E(s, p, emf, true, false);
            double mJ = 0.0;
            for (int c = 0; c < (int)emf.Jx.size(); ++c) mJ = std::max(mJ, std::abs(emf.Jx[c]));
            for (int c = 0; c < (int)emf.Jy.size(); ++c) mJ = std::max(mJ, std::abs(emf.Jy[c]));
            for (int c = 0; c < (int)emf.Jz.size(); ++c) mJ = std::max(mJ, std::abs(emf.Jz[c]));
            double dB = max_divB(s);
            double psi_now = compute_psi2d(s);
            double dpsi_dt = (t > t_prev_diag) ? (psi_now - psi_prev) / (t - t_prev_diag) : 0.0;
            if (step > 1 && dpsi_dt > dpsi_peak) dpsi_peak = dpsi_dt;
            if (t >= 0.3 * p.t_end && t <= 0.9 * p.t_end) { dpsi_avg_sum += dpsi_dt; dpsi_avg_cnt++; }
            psi_prev = psi_now; t_prev_diag = t;
            if (fts) {
                fprintf(fts, "%d,%.6f,%.6e,%d,%.8e,%.8e,%.8e,%.8e,%.4e,%.3e,%.6f,%.6e,%.8e,%.8e\n",
                        step, t, dt, n_sub, Ek, Eb, Ei, Et, (Et - Et0) / Et0, dB, mJ, mu, psi_now, dpsi_dt);
                fflush(fts);
            }
            if (p.test == "run" && step % (p.diag_every * 5) == 0)
                printf("step=%d t=%.3f dt=%.2e sub=%d dE=%.2e divB=%.1e maxJ=%.3f maxu=%.3f psi=%.4f dpsi=%.4f\n",
                       step, t, dt, n_sub, (Et - Et0) / Et0, dB, mJ, mu, psi_now, dpsi_dt);
        }
    }
    if (fts) fclose(fts);

    double Ek1, Eb1, Ei1; energies(s, Ek1, Eb1, Ei1);
    double Et1 = Ek1 + Eb1 + Ei1;
    double dpsi_avg = dpsi_avg_cnt > 0 ? dpsi_avg_sum / dpsi_avg_cnt : 0.0;
    printf("DONE test=%s (%dx%dx%d) steps=%d t=%.4f dE_rel=%.4e divB0=%.3e divB1=%.3e max_u=%.4e dpsi_peak=%.6f dpsi_avg=%.6f\n",
           p.test.c_str(), p.nx, p.ny, p.nz, step, t, (Et1 - Et0) / Et0, divB0, max_divB(s), max_u, dpsi_peak, dpsi_avg);

    if (p.test == "run") {
        save_slice(p.out_prefix + "_slice.csv");
    }
    return 0;
}
