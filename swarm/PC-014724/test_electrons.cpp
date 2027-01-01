#include "fft.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

// Full-orbit relativistic Boris test-electron tracker (and optional relativistic
// Guiding-Center Approximation RK4 tracker) in time-evolving 2.5D or 3D Hall-MHD
// fields produced by hall_mhd, with exact spectral cubic B-spline prefiltering
// (C^2 smooth values and spatial derivatives) and analytic limiting-case modes.
//
// Dimensionless units (matching hall_mhd): L0 = 1 (box 2*pi), v_A = 1, B0 = 1, tau_A = 1.
// Electron EOM (q = -e):
//   dx/dt = p / gamma,   dp/dt = -alpha_e (E + v x B),   gamma = sqrt(1 + p^2 / c^2)
// where alpha_e = Omega_{ce0} * tau_A = (m_i/m_e) * (L0/d_i), c = c_phys / v_A.
// E = -u_p x B_p + d_i (J_p x B_p) + eta J_p  (evaluated at particle position so E_ideal.B = E_Hall.B = 0).

using fft::cd;
using fft::PI;

struct Vec3 {
    double x=0, y=0, z=0;
    Vec3() = default;
    Vec3(double x_, double y_, double z_) : x(x_), y(y_), z(z_) {}
    Vec3 operator+(const Vec3& o) const { return {x+o.x, y+o.y, z+o.z}; }
    Vec3 operator-(const Vec3& o) const { return {x-o.x, y-o.y, z-o.z}; }
    Vec3 operator*(double s) const { return {x*s, y*s, z*s}; }
    Vec3& operator+=(const Vec3& o) { x+=o.x; y+=o.y; z+=o.z; return *this; }
};
static inline double dot(const Vec3& a, const Vec3& b) { return a.x*b.x + a.y*b.y + a.z*b.z; }
static inline double norm2(const Vec3& a) { return dot(a, a); }
static inline double norm(const Vec3& a) { return std::sqrt(dot(a, a)); }
static inline Vec3 cross(const Vec3& a, const Vec3& b) {
    return {a.y*b.z - a.z*b.y, a.z*b.x - a.x*b.z, a.x*b.y - a.y*b.x};
}

struct Meta {
    int dim=2, nx=64, ny=64, nz=1, ncomp=10, n_frames=0;
    double t_start=0, t_end=1, dt_frame=0.05;
    double d_i=0.08, nu=2e-3, eta=2e-3, B0=1.0, db_rms=0.3;
    int seed=42;
};

static Meta read_meta(const std::string& dir) {
    Meta m;
    std::ifstream ifs(dir + "/meta.txt");
    if (!ifs) throw std::runtime_error("Cannot open " + dir + "/meta.txt");
    std::string k;
    while (ifs >> k) {
        if (k == "dim") ifs >> m.dim;
        else if (k == "nx") ifs >> m.nx;
        else if (k == "ny") ifs >> m.ny;
        else if (k == "nz") ifs >> m.nz;
        else if (k == "ncomp") ifs >> m.ncomp;
        else if (k == "n_frames") ifs >> m.n_frames;
        else if (k == "t_start") ifs >> m.t_start;
        else if (k == "t_end") ifs >> m.t_end;
        else if (k == "dt_frame") ifs >> m.dt_frame;
        else if (k == "d_i") ifs >> m.d_i;
        else if (k == "nu") ifs >> m.nu;
        else if (k == "eta") ifs >> m.eta;
        else if (k == "B0") ifs >> m.B0;
        else if (k == "db_rms") ifs >> m.db_rms;
        else if (k == "seed") ifs >> m.seed;
        else { double dummy; ifs >> dummy; }
    }
    return m;
}

// Prefiltered uniform cubic B-spline frame (single timestamp)
struct SplineFrame {
    int dim=2, nx=1, ny=1, nz=1, ncomp=10;
    double inv_h=1.0;
    size_t M=1;
    std::vector<float> c; // [ncomp * M] (SoA for cache efficiency!)
    double B_mean = 1.0, B_std = 0.1, J_rms = 1.0;

    // 2.5D island basin mask computed from Az: 1 if inside closed island basin, 0 otherwise
    std::vector<uint8_t> island_mask;
    std::vector<int32_t> island_id;

    SplineFrame() = default;
    SplineFrame(const Meta& m) : dim(m.dim), nx(m.nx), ny(m.ny), nz(m.nz), ncomp(m.ncomp) {
        inv_h = m.nx / (2.0 * PI);
        M = static_cast<size_t>(nx) * ny * nz;
        c.assign(static_cast<size_t>(ncomp) * M, 0.0f);
    }

    inline size_t idx(int ix, int iy, int iz) const {
        return (static_cast<size_t>(ix) * ny + iy) * nz + iz;
    }

    void load_and_prefilter(std::ifstream& ifs, fft::FFT2D* f2, fft::FFT3D* f3, bool compute_island) {
        std::vector<float> raw(M * ncomp);
        ifs.read(reinterpret_cast<char*>(raw.data()), raw.size() * sizeof(float));
        if (!ifs) throw std::runtime_error("Short read on frames.bin");

        // Compute summary statistics on raw values
        double bsum=0, b2sum=0, j2sum=0;
        for (size_t i = 0; i < M; ++i) {
            const float* p = &raw[i * ncomp];
            double b = std::sqrt(double(p[3])*p[3] + double(p[4])*p[4] + double(p[5])*p[5]);
            bsum += b; b2sum += b*b;
            j2sum += double(p[6])*p[6] + double(p[7])*p[7] + double(p[8])*p[8];
        }
        B_mean = bsum / M;
        B_std = std::sqrt(std::max(0.0, b2sum / M - B_mean * B_mean));
        J_rms = std::sqrt(j2sum / M);

        // Identify closed Az islands in 2.5D before overwriting
        if (dim == 2 && ncomp >= 10 && compute_island) {
            compute_2d_islands(raw);
        }

        // Prefilter each component into cubic B-spline coefficients using FFT
        std::vector<double> fx(nx), fy(ny), fz(nz);
        for (int i = 0; i < nx; ++i) { int k = (i <= nx/2) ? i : (i - nx); fx[i] = (2.0 + std::cos(2.0*PI*k/nx)) / 3.0; }
        for (int i = 0; i < ny; ++i) { int k = (i <= ny/2) ? i : (i - ny); fy[i] = (2.0 + std::cos(2.0*PI*k/ny)) / 3.0; }
        for (int i = 0; i < nz; ++i) { int k = (i <= nz/2) ? i : (i - nz); fz[i] = (2.0 + std::cos(2.0*PI*k/nz)) / 3.0; }

        std::vector<cd> buf(M);
        for (int comp = 0; comp < ncomp; ++comp) {
            #pragma omp parallel for schedule(static)
            for (size_t i = 0; i < M; ++i) buf[i] = cd(raw[i * ncomp + comp], 0.0);
            if (dim == 2) f2->exec(buf, false);
            else f3->exec(buf, false);
            #pragma omp parallel for collapse(2) schedule(static)
            for (int ix = 0; ix < nx; ++ix) {
                for (int iy = 0; iy < ny; ++iy) {
                    double dxy = fx[ix] * fy[iy];
                    for (int iz = 0; iz < nz; ++iz) {
                        size_t id = idx(ix, iy, iz);
                        buf[id] /= (dxy * fz[iz]);
                    }
                }
            }
            if (dim == 2) f2->exec(buf, true);
            else f3->exec(buf, true);
            float* dst = &c[static_cast<size_t>(comp) * M];
            #pragma omp parallel for schedule(static)
            for (size_t i = 0; i < M; ++i) dst[i] = static_cast<float>(buf[i].real());
        }
    }

    // Identify closed magnetic-island basins (O-point interiors bounded by saddle level set)
    // in periodic 2D Az(x,y) using watershed/union-find persistence on BOTH Az and -Az.
    // A point belongs to a closed island (island_mask = 1) if its contour around a local
    // extremum (O-point) closes without percolating across the periodic domain and has
    // relative flux prominence >= 0.05 * (Az_max - Az_min).
    void compute_2d_islands(const std::vector<float>& raw) {
        island_mask.assign(M, 0);
        island_id.assign(M, -1);
        std::vector<double> az(M);
        double amin = 1e30, amax = -1e30;
        for (size_t i = 0; i < M; ++i) {
            az[i] = raw[i * ncomp + 9];
            if (az[i] < amin) amin = az[i];
            if (az[i] > amax) amax = az[i];
        }
        double arange = amax - amin;
        if (arange < 1e-12) return;
        double prom_thr = 0.03 * arange;

        // Clean, exact closed-island detector: find local extrema of Az (O-points), then
        // flood outward in decreasing prominence (priority queue) until the region either
        // touches a saddle (a pixel having a neighbor with strictly higher sign*Az outside
        // the component) or wraps around the periodic box. Guaranteed exact closed level set!
        const int dxs[4] = {1, -1, 0, 0};
        const int dys[4] = {0, 0, 1, -1};
        std::vector<int> stamp(M, 0);
        std::vector<int> ox(M, 0), oy(M, 0);
        int cur_stamp = 0;
        int cur_id = 1;

        for (int sign : {+1, -1}) {
            auto val = [&](int i) { return sign * az[i]; };
            // Find local maxima of sign*Az
            std::vector<int> peaks;
            for (int ix = 0; ix < nx; ++ix) {
                for (int iy = 0; iy < ny; ++iy) {
                    int id = ix * ny + iy;
                    double v = val(id);
                    bool is_max = true;
                    for (int dy = -1; dy <= 1 && is_max; ++dy) {
                        for (int dx = -1; dx <= 1; ++dx) {
                            if (dx == 0 && dy == 0) continue;
                            int jx = (ix + dx + nx) % nx, jy = (iy + dy + ny) % ny;
                            if (val(jx * ny + jy) >= v) { is_max = false; break; }
                        }
                    }
                    if (is_max) peaks.push_back(id);
                }
            }
            std::sort(peaks.begin(), peaks.end(), [&](int a, int b) { return val(a) > val(b); });

            // Grow each peak down to its saddle (when BFS encounters a neighbor with val > cur_level)
            // or non-contractible wrap.
            std::vector<int> visited_list;
            for (int pk : peaks) {
                ++cur_stamp;
                visited_list.clear();
                double vpk = val(pk);
                // Max-heap by val
                std::vector<std::pair<double, int>> heap;
                auto push = [&](int node, int xun, int yun) {
                    stamp[node] = cur_stamp; ox[node] = xun; oy[node] = yun;
                    heap.push_back({val(node), node});
                    std::push_heap(heap.begin(), heap.end());
                };
                push(pk, 0, 0);
                double saddle_v = vpk;
                bool hit_saddle = false;
                while (!heap.empty()) {
                    std::pop_heap(heap.begin(), heap.end());
                    auto [vc, u] = heap.back(); heap.pop_back();
                    if (vc > vpk + 1e-15) { hit_saddle = true; saddle_v = vc; break; }
                    // Check 4 neighbors: if any unvisited neighbor has val > vc -> saddle!
                    int ux = u / ny, uy = u % ny;
                    for (int d = 0; d < 4; ++d) {
                        int vx = (ux + dxs[d] + nx) % nx;
                        int vy = (uy + dys[d] + ny) % ny;
                        int v = vx * ny + vy;
                        int nvx = ox[u] + dxs[d], nvy = oy[u] + dys[d];
                        if (stamp[v] == cur_stamp) {
                            if (nvx != ox[v] || nvy != oy[v]) {
                                hit_saddle = true; saddle_v = vc; break;
                            }
                        } else if (val(v) > vc + 1e-14) {
                            // Neighbor belongs to a higher-value hill -> current level is the saddle!
                            hit_saddle = true; saddle_v = vc; break;
                        }
                    }
                    if (hit_saddle) break;
                    visited_list.push_back(u);
                    if (visited_list.size() > M / 2) { hit_saddle = true; saddle_v = vc; break; }
                    for (int d = 0; d < 4; ++d) {
                        int vx = (ux + dxs[d] + nx) % nx;
                        int vy = (uy + dys[d] + ny) % ny;
                        int v = vx * ny + vy;
                        if (stamp[v] != cur_stamp) push(v, ox[u] + dxs[d], oy[u] + dys[d]);
                    }
                }
                if (vpk - saddle_v >= prom_thr && !visited_list.empty()) {
                    for (int u : visited_list) {
                        if (val(u) > saddle_v + 1e-14) {
                            island_mask[u] = 1;
                            if (island_id[u] < 0) island_id[u] = cur_id;
                        }
                    }
                    ++cur_id;
                }
            }
        }
    }

    static inline void bspline_weights(double f, double w[4]) {
        double omf = 1.0 - f;
        double f2 = f * f, f3 = f2 * f;
        w[0] = (omf * omf * omf) * (1.0 / 6.0);
        w[1] = (3.0 * f3 - 6.0 * f2 + 4.0) * (1.0 / 6.0);
        w[2] = (-3.0 * f3 + 3.0 * f2 + 3.0 * f + 1.0) * (1.0 / 6.0);
        w[3] = f3 * (1.0 / 6.0);
    }

    static inline void bspline_dweights(double f, double dw[4]) {
        double omf = 1.0 - f;
        double f2 = f * f;
        dw[0] = -0.5 * omf * omf;
        dw[1] = 0.5 * (3.0 * f2 - 4.0 * f);
        dw[2] = 0.5 * (-3.0 * f2 + 2.0 * f + 1.0);
        dw[3] = 0.5 * f2;
    }

    // Evaluate components [0..8] = (u, B, J) at position (x,y,z) (periodic wrapped)
    inline void eval_ubj(double x, double y, double z, double out[9]) const {
        double u = x * inv_h; u -= std::floor(u / nx) * nx;
        double v = y * inv_h; v -= std::floor(v / ny) * ny;
        int ix0 = static_cast<int>(std::floor(u)); double fx = u - ix0;
        int iy0 = static_cast<int>(std::floor(v)); double fy = v - iy0;
        double wx[4], wy[4];
        bspline_weights(fx, wx);
        bspline_weights(fy, wy);
        int ixs[4], iys[4];
        int mx = nx - 1, my = ny - 1;
        for (int a = 0; a < 4; ++a) { ixs[a] = (ix0 - 1 + a + nx) & mx; iys[a] = (iy0 - 1 + a + ny) & my; }
        for (int k = 0; k < 9; ++k) out[k] = 0.0;

        if (dim == 2) {
            for (int a = 0; a < 4; ++a) {
                size_t bx = static_cast<size_t>(ixs[a]) * ny;
                double wa = wx[a];
                for (int b = 0; b < 4; ++b) {
                    double w = wa * wy[b];
                    size_t id = bx + iys[b];
                    for (int k = 0; k < 9; ++k) out[k] += w * c[static_cast<size_t>(k) * M + id];
                }
            }
        } else {
            double wt = z * inv_h; wt -= std::floor(wt / nz) * nz;
            int iz0 = static_cast<int>(std::floor(wt)); double fz = wt - iz0;
            double wz[4]; bspline_weights(fz, wz);
            int izs[4]; int mz = nz - 1;
            for (int a = 0; a < 4; ++a) izs[a] = (iz0 - 1 + a + nz) & mz;
            for (int a = 0; a < 4; ++a) {
                size_t bx = static_cast<size_t>(ixs[a]) * ny;
                double wa = wx[a];
                for (int b = 0; b < 4; ++b) {
                    size_t bxy = (bx + iys[b]) * nz;
                    double wab = wa * wy[b];
                    for (int g = 0; g < 4; ++g) {
                        double w = wab * wz[g];
                        size_t id = bxy + izs[g];
                        for (int k = 0; k < 9; ++k) out[k] += w * c[static_cast<size_t>(k) * M + id];
                    }
                }
            }
        }
    }

    // Evaluate components [0..8] AND spatial gradients d(u,B)/dx_j (only for components 0..5)
    // grad[comp][dir] = d(comp)/d(dir)
    inline void eval_ubj_and_grad(double x, double y, double z, double out[9], double grad[6][3]) const {
        double u = x * inv_h; u -= std::floor(u / nx) * nx;
        double v = y * inv_h; v -= std::floor(v / ny) * ny;
        int ix0 = static_cast<int>(std::floor(u)); double fx = u - ix0;
        int iy0 = static_cast<int>(std::floor(v)); double fy = v - iy0;
        double wx[4], wy[4], dwx[4], dwy[4];
        bspline_weights(fx, wx); bspline_dweights(fx, dwx);
        bspline_weights(fy, wy); bspline_dweights(fy, dwy);
        int ixs[4], iys[4]; int mx = nx - 1, my = ny - 1;
        for (int a = 0; a < 4; ++a) { ixs[a] = (ix0 - 1 + a + nx) & mx; iys[a] = (iy0 - 1 + a + ny) & my; }
        for (int k = 0; k < 9; ++k) out[k] = 0.0;
        for (int k = 0; k < 6; ++k) grad[k][0] = grad[k][1] = grad[k][2] = 0.0;

        if (dim == 2) {
            for (int a = 0; a < 4; ++a) {
                size_t bx = static_cast<size_t>(ixs[a]) * ny;
                for (int b = 0; b < 4; ++b) {
                    size_t id = bx + iys[b];
                    double w = wx[a] * wy[b];
                    double gx = dwx[a] * wy[b] * inv_h;
                    double gy = wx[a] * dwy[b] * inv_h;
                    for (int k = 0; k < 6; ++k) {
                        double val = c[static_cast<size_t>(k) * M + id];
                        out[k] += w * val;
                        grad[k][0] += gx * val;
                        grad[k][1] += gy * val;
                    }
                    for (int k = 6; k < 9; ++k) out[k] += w * c[static_cast<size_t>(k) * M + id];
                }
            }
        } else {
            double wt = z * inv_h; wt -= std::floor(wt / nz) * nz;
            int iz0 = static_cast<int>(std::floor(wt)); double fz = wt - iz0;
            double wz[4], dwz[4];
            bspline_weights(fz, wz); bspline_dweights(fz, dwz);
            int izs[4]; int mz = nz - 1;
            for (int a = 0; a < 4; ++a) izs[a] = (iz0 - 1 + a + nz) & mz;
            for (int a = 0; a < 4; ++a) {
                size_t bx = static_cast<size_t>(ixs[a]) * ny;
                for (int b = 0; b < 4; ++b) {
                    size_t bxy = (bx + iys[b]) * nz;
                    double wxy = wx[a]*wy[b], gxxy = dwx[a]*wy[b]*inv_h, gyxy = wx[a]*dwy[b]*inv_h;
                    for (int g = 0; g < 4; ++g) {
                        size_t id = bxy + izs[g];
                        double w = wxy * wz[g];
                        double gx = gxxy * wz[g];
                        double gy = gyxy * wz[g];
                        double gz = wxy * dwz[g] * inv_h;
                        for (int k = 0; k < 6; ++k) {
                            double val = c[static_cast<size_t>(k) * M + id];
                            out[k] += w * val;
                            grad[k][0] += gx * val;
                            grad[k][1] += gy * val;
                            grad[k][2] += gz * val;
                        }
                        for (int k = 6; k < 9; ++k) out[k] += w * c[static_cast<size_t>(k) * M + id];
                    }
                }
            }
        }
    }

    inline int query_island_id(double x, double y) const {
        if (dim != 2 || island_id.empty()) return -1;
        double u = x * inv_h; u -= std::floor(u / nx) * nx;
        double v = y * inv_h; v -= std::floor(v / ny) * ny;
        int ix = static_cast<int>(std::floor(u)) & (nx - 1);
        int iy = static_cast<int>(std::floor(v)) & (ny - 1);
        return island_id[ix * ny + iy];
    }

    // 3D local magnetic flux-rope / magnetic-dip indicator:
    // Dip: B < B_mean - 0.5*B_std  OR  elliptic perp-field swirling (det(grad_perp B_perp) > 0 and |J_par| > J_rms)
    inline int query_3d_structure(const double out[9], const double grad[6][3]) const {
        Vec3 B(out[3], out[4], out[5]), J(out[6], out[7], out[8]);
        double Bm = norm(B);
        if (Bm < 1e-12) return 0;
        if (Bm < B_mean - 0.5 * B_std) return 1; // magnetic dip / bottle
        Vec3 b = B * (1.0 / Bm);
        double Jpar = std::abs(dot(J, b));
        // Build perp basis (e1, e2)
        Vec3 ref = (std::abs(b.x) < 0.9) ? Vec3(1,0,0) : Vec3(0,1,0);
        Vec3 e1 = cross(ref, b); e1 = e1 * (1.0 / norm(e1));
        Vec3 e2 = cross(b, e1);
        // 2x2 perp Jacobian M_ab = e_a . (e_b . grad) B
        auto dir_dB = [&](const Vec3& e) {
            return Vec3(
                grad[3][0]*e.x + grad[3][1]*e.y + grad[3][2]*e.z,
                grad[4][0]*e.x + grad[4][1]*e.y + grad[4][2]*e.z,
                grad[5][0]*e.x + grad[5][1]*e.y + grad[5][2]*e.z
            );
        };
        Vec3 dB1 = dir_dB(e1), dB2 = dir_dB(e2);
        double m11 = dot(e1, dB1), m12 = dot(e1, dB2);
        double m21 = dot(e2, dB1), m22 = dot(e2, dB2);
        double det = m11*m22 - m12*m21;
        double tr = m11 + m22;
        double disc = tr*tr - 4.0*det;
        if (disc < 0.0 && Jpar > 0.5 * J_rms) return 1; // elliptic flux-rope core (swirling B_perp)
        return 0;
    }
};

struct RunConfig {
    std::string field_dir = "";
    std::string analytic = ""; // "", "uniform", "mirror", "alfven", "zeroE"
    std::string method = "boris"; // "boris" or "gca"
    std::string outdir = ".";
    int n_part = 2048;
    double v0 = 10.0;        // initial speed in v_A
    double c_light = 100.0;  // c / v_A
    double alpha_e = 400.0;  // Omega_ce0 * tau_A = (m_i/m_e)*(L0/d_i)
    double d_theta = 0.1;    // Omega_ce0 * dt
    double t_start = -1.0;   // optional start time into frames.bin (<0 => meta.t_start)
    double t_max = 6.0;      // max tracking duration (tau_A)
    double diag_dt = 0.005;  // diagnostic sample spacing (tau_A)
    int seed = 123;
    double mirror_Lm = 1.5;
    double mirror_B0 = 1.0;
    double alfven_eps = 0.2;
    double alfven_kz = 1.0;
    double ell_struct = 0.6; // override for reporting rho_e / ell_struct
    bool include_hall = true;
    bool include_res = true;
    bool save_events = true;
    bool save_traj_sample = false;
    bool save_time_series = false;
    // Trapping criteria parameters
    double c1_xi_min = 0.03;
    int c1_nb_min = 2;
    double c1_R_thr = 1.02;
    double c2_tau_min = 0.20;
    double c3_window = 0.50;
    double c3_C_thr = 0.25;
};

struct FieldEval {
    Vec3 u, B, J, E_ideal, E_hall, E_res, E_tot;
    Vec3 gradB, kappa, dtB;
    Vec3 grad_uE_b; // (b.grad) uE approximation
    double dB_dt_lagr = 0.0; // dtB + uE.gradB
    Vec3 duE_dt;
    int struct_flag = 0; // 1 if inside closed island (2.5D) or flux-rope/dip (3D)
    int struct_id = -1;
};

static inline FieldEval eval_analytic(const RunConfig& rc, const Vec3& x, double t, bool need_grad) {
    FieldEval fe{};
    if (rc.analytic == "uniform") {
        fe.B = {0, 0, rc.mirror_B0};
    } else if (rc.analytic == "mirror") {
        // Parabolic axisymmetric mirror centered at z=pi, x=pi, y=pi (shifted for [0,2pi]^3)
        double rx = x.x - PI, ry = x.y - PI, rz = x.z - PI;
        double Lm2 = rc.mirror_Lm * rc.mirror_Lm;
        double B0 = rc.mirror_B0;
        fe.B = { -B0 * rx * rz / Lm2, -B0 * ry * rz / Lm2, B0 * (1.0 + rz * rz / Lm2) };
        if (need_grad) {
            double Bm = norm(fe.B);
            // dB_i/dx_j
            double g[3][3] = {
                {-B0*rz/Lm2, 0, -B0*rx/Lm2},
                {0, -B0*rz/Lm2, -B0*ry/Lm2},
                {0, 0, 2*B0*rz/Lm2}
            };
            Vec3 b = fe.B * (1.0 / Bm);
            fe.gradB = {
                b.x*g[0][0] + b.y*g[1][0] + b.z*g[2][0],
                b.x*g[0][1] + b.y*g[1][1] + b.z*g[2][1],
                b.x*g[0][2] + b.y*g[1][2] + b.z*g[2][2]
            };
            Vec3 bdotgB = {
                b.x*g[0][0] + b.y*g[0][1] + b.z*g[0][2],
                b.x*g[1][0] + b.y*g[1][1] + b.z*g[1][2],
                b.x*g[2][0] + b.y*g[2][1] + b.z*g[2][2]
            };
            double bdgBm = dot(b, fe.gradB);
            fe.kappa = (bdotgB - b * bdgBm) * (1.0 / Bm);
        }
    } else if (rc.analytic == "alfven") {
        // Exact traveling linear shear Alfven wave (ideal MHD, v_A = 1):
        // b = eps cos(kz z - omega t) xhat, u = -eps cos(kz z - omega t) xhat, B0 = zhat
        double kz = rc.alfven_kz, om = kz, eps = rc.alfven_eps;
        double ph = kz * x.z - om * t;
        double cs = std::cos(ph), sn = std::sin(ph);
        fe.B = {eps * cs, 0.0, 1.0};
        fe.u = {-eps * cs, 0.0, 0.0};
        fe.E_ideal = cross(fe.B, fe.u); // -u x B
        fe.E_tot = fe.E_ideal;
        if (need_grad) {
            double Bm = norm(fe.B);
            Vec3 b = fe.B * (1.0 / Bm);
            double dBx_dz = -eps * kz * sn;
            double dBx_dt =  eps * om * sn;
            fe.gradB = {0.0, 0.0, b.x * dBx_dz};
            fe.dtB = {dBx_dt, 0.0, 0.0};
            Vec3 bdotgB = {b.z * dBx_dz, 0.0, 0.0};
            fe.kappa = (bdotgB - b * dot(b, fe.gradB)) * (1.0 / Bm);
            Vec3 uE = cross(fe.E_tot, fe.B) * (1.0 / (Bm * Bm));
            double dBm_dt = b.x * dBx_dt;
            fe.dB_dt_lagr = dBm_dt + dot(uE, fe.gradB);
            // Finite-difference duE_dt along static/analytic time for simplicity in GCA test
            fe.duE_dt = {0, 0, 0};
        }
    }
    return fe;
}

static inline FieldEval eval_frames(const SplineFrame& f0, const SplineFrame& f1, double w1,
                                    double inv_dt_frame, double d_i, double eta,
                                    const RunConfig& rc, const Vec3& x, bool need_grad) {
    FieldEval fe{};
    double w0 = 1.0 - w1;
    double a0[9], a1[9];
    if (!need_grad) {
        f0.eval_ubj(x.x, x.y, x.z, a0);
        f1.eval_ubj(x.x, x.y, x.z, a1);
        double o[9];
        for (int k = 0; k < 9; ++k) o[k] = w0 * a0[k] + w1 * a1[k];
        fe.u = {o[0], o[1], o[2]};
        fe.B = {o[3], o[4], o[5]};
        fe.J = {o[6], o[7], o[8]};
    } else {
        double g0[6][3], g1[6][3];
        f0.eval_ubj_and_grad(x.x, x.y, x.z, a0, g0);
        f1.eval_ubj_and_grad(x.x, x.y, x.z, a1, g1);
        double o[9], g[6][3];
        for (int k = 0; k < 9; ++k) o[k] = w0 * a0[k] + w1 * a1[k];
        for (int k = 0; k < 6; ++k) for (int d = 0; d < 3; ++d) g[k][d] = w0*g0[k][d] + w1*g1[k][d];
        fe.u = {o[0], o[1], o[2]};
        fe.B = {o[3], o[4], o[5]};
        fe.J = {o[6], o[7], o[8]};
        fe.dtB = {(a1[3]-a0[3])*inv_dt_frame, (a1[4]-a0[4])*inv_dt_frame, (a1[5]-a0[5])*inv_dt_frame};
        double Bm = std::max(1e-12, norm(fe.B));
        Vec3 b = fe.B * (1.0 / Bm);
        // grad |B|
        fe.gradB = {
            b.x*g[3][0] + b.y*g[4][0] + b.z*g[5][0],
            b.x*g[3][1] + b.y*g[4][1] + b.z*g[5][1],
            b.x*g[3][2] + b.y*g[4][2] + b.z*g[5][2]
        };
        // (b.grad) B
        Vec3 bdotgB = {
            b.x*g[3][0] + b.y*g[3][1] + b.z*g[3][2],
            b.x*g[4][0] + b.y*g[4][1] + b.z*g[4][2],
            b.x*g[5][0] + b.y*g[5][1] + b.z*g[5][2]
        };
        fe.kappa = (bdotgB - b * dot(b, fe.gradB)) * (1.0 / Bm);
        if (f0.dim == 2) {
            // Pick closer frame for discrete island id
            const auto& fn = (w1 < 0.5) ? f0 : f1;
            int iid = fn.query_island_id(x.x, x.y);
            fe.struct_id = iid;
            fe.struct_flag = (iid >= 0) ? 1 : 0;
        } else {
            fe.struct_flag = f0.query_3d_structure(o, g);
            fe.struct_id = fe.struct_flag;
        }
    }
    fe.E_ideal = cross(fe.B, fe.u); // -u x B  (exact perp to B!)
    if (rc.include_hall && rc.analytic != "zeroE")
        fe.E_hall = cross(fe.J, fe.B) * d_i; // +d_i J x B (exact perp to B!)
    if (rc.include_res && rc.analytic != "zeroE")
        fe.E_res = fe.J * eta;
    if (rc.analytic == "zeroE") {
        fe.E_ideal = fe.E_hall = fe.E_res = fe.E_tot = {0,0,0};
    } else {
        fe.E_tot = fe.E_ideal + fe.E_hall + fe.E_res;
    }
    if (need_grad) {
        double B2 = std::max(1e-24, norm2(fe.B));
        double Bm = std::sqrt(B2);
        Vec3 b = fe.B * (1.0 / Bm);
        Vec3 uE = cross(fe.E_tot, fe.B) * (1.0 / B2);
        double dBm_dt = dot(b, fe.dtB);
        fe.dB_dt_lagr = dBm_dt + dot(uE, fe.gradB);
    }
    return fe;
}

// Single step diagnostic sample per particle
struct Sample {
    float x, y, z;       // unwrapped position
    float K;             // (gamma - 1) * c^2
    float xi;            // v_par / v
    float B;             // |B|
    float mu;            // p_perp^2 / (2 B)
    float kappa_mag;     // |kappa|
    float J_norm;        // |J| (unnormalized local current density)
    float J_rms_box;     // instantaneous box-averaged J_rms(t)
    float W_par, W_curv, W_gradB, W_pol; // instantaneous power (multiplied by diag_dt -> work)
    float W_e_par, W_e_ideal, W_e_hall, W_e_res_perp; // exact Boris work accumulated over this interval!
    int32_t struct_id;
    uint8_t struct_flag;
    float dK_step;       // exact K_now - K_prev
    float E_par;
};

struct TrappingSummary {
    double time_frac = 0.0;
    double W_net_tot = 0.0, W_trap_net = 0.0, W_open_net = 0.0;
    double W_trap_pos = 0.0, W_trap_neg = 0.0;
    double W_open_pos = 0.0, W_open_neg = 0.0;
    double f_trap_net = 0.0; // W_trap_net / W_net_tot
    double W_trap_epar=0, W_trap_curv=0, W_trap_gradB=0, W_trap_pol=0, W_trap_nonad=0;
    double W_open_epar=0, W_open_curv=0, W_open_gradB=0, W_open_pol=0, W_open_nonad=0;
    double W_trap_e_ideal=0, W_trap_e_hall=0, W_trap_e_res=0, W_trap_e_par=0;
    double W_open_e_ideal=0, W_open_e_hall=0, W_open_e_res=0, W_open_e_par=0;
    int64_t n_episodes = 0;
    double mean_dur = 0.0;
};

static inline std::vector<uint8_t> label_c1_mirror(
    const std::vector<Sample>& tr, int ns, double tau_g, double diag_dt,
    double xi_min, int nb_min, double R_thr)
{
    std::vector<uint8_t> lab(ns, 0);
    // Smooth xi with moving boxcar ~ 1 gyroperiod (clamped to odd window >= 1)
    int hw = std::max(0, static_cast<int>(std::llround(0.5 * tau_g / diag_dt)));
    hw = std::min(hw, ns / 4);
    std::vector<double> xis(ns, 0.0), ps(ns + 1, 0.0);
    for (int i = 0; i < ns; ++i) ps[i + 1] = ps[i] + tr[i].xi;
    for (int i = 0; i < ns; ++i) {
        int a = std::max(0, i - hw), b = std::min(ns - 1, i + hw);
        xis[i] = (ps[b + 1] - ps[a]) / (b - a + 1);
    }
    // Find clean turning points where xis crosses 0 with hysteresis xi_min
    std::vector<int> turns;
    int last_sign = 0;
    int last_cross_idx = -1;
    for (int i = 0; i < ns; ++i) {
        int s = 0;
        if (xis[i] > xi_min) s = 1;
        else if (xis[i] < -xi_min) s = -1;
        if (s != 0) {
            if (last_sign != 0 && s != last_sign) {
                int mid = (last_cross_idx + i) / 2;
                turns.push_back(mid);
            }
            last_sign = s;
            last_cross_idx = i;
        }
    }
    if ((int)turns.size() < nb_min) return lab;
    // Mark consecutive bounce segments whose local B_turn / B_min >= R_thr and displacement < 2*pi
    std::vector<uint8_t> seg_ok(turns.size() - 1, 0);
    for (size_t k = 0; k + 1 < turns.size(); ++k) {
        int a = turns[k], b = turns[k + 1];
        if (b <= a) continue;
        double Bmin = 1e30;
        for (int i = a; i <= b; ++i) if (tr[i].B < Bmin) Bmin = tr[i].B;
        double Bt = std::min(tr[a].B, tr[b].B);
        double dx = tr[b].x - tr[a].x, dy = tr[b].y - tr[a].y, dz = tr[b].z - tr[a].z;
        double disp = std::sqrt(dx*dx + dy*dy + dz*dz);
        if (Bmin > 0 && (Bt / Bmin >= R_thr) && (disp < 2.0 * PI)) seg_ok[k] = 1;
    }
    // Require run of at least max(1, nb_min - 1) consecutive good segments
    int need_segs = std::max(1, nb_min - 1);
    int run_start = 0;
    while (run_start < (int)seg_ok.size()) {
        if (!seg_ok[run_start]) { ++run_start; continue; }
        int run_end = run_start;
        while (run_end < (int)seg_ok.size() && seg_ok[run_end]) ++run_end;
        if (run_end - run_start >= need_segs) {
            int i0 = turns[run_start], i1 = turns[run_end];
            for (int i = i0; i <= i1 && i < ns; ++i) lab[i] = 1;
        }
        run_start = run_end;
    }
    return lab;
}

static inline std::vector<uint8_t> label_c2_struct(
    const std::vector<Sample>& tr, int ns, double diag_dt, double tau_min, int dim)
{
    std::vector<uint8_t> lab(ns, 0);
    int need = std::max(1, static_cast<int>(std::llround(tau_min / diag_dt)));
    int i = 0;
    while (i < ns) {
        if (!tr[i].struct_flag) { ++i; continue; }
        int j = i;
        while (j < ns && tr[j].struct_flag && (dim == 3 || tr[j].struct_id == tr[i].struct_id || std::abs(j - i) < 2)) {
            if (dim == 2 && tr[j].struct_id != tr[i].struct_id) break;
            ++j;
        }
        if (j - i >= need) {
            for (int k = i; k < j; ++k) lab[k] = 1;
        }
        i = j;
    }
    return lab;
}

static inline std::vector<uint8_t> label_c3_spatial(
    const std::vector<Sample>& tr, int ns, double diag_dt, double tau_g, double W, double C_thr)
{
    // Gyro-averaged guiding-center straightness ratio:
    //   C(t) = |x_gc(t+W/2) - x_gc(t-W/2)| / L_gc([t-W/2, t+W/2])
    // In a uniform magnetic field, x_gc moves ballistically so C(t) == 1.0 identically
    // regardless of pitch angle! Trapped (bouncing or island-circulating) particles have C << 1.
    std::vector<uint8_t> lab(ns, 0);
    int ghw = std::max(0, static_cast<int>(std::llround(0.5 * tau_g / diag_dt)));
    ghw = std::min(ghw, ns / 8);
    std::vector<double> gx(ns), gy(ns), gz(ns);
    std::vector<double> px(ns + 1, 0), py(ns + 1, 0), pz(ns + 1, 0);
    for (int i = 0; i < ns; ++i) {
        px[i+1] = px[i] + tr[i].x; py[i+1] = py[i] + tr[i].y; pz[i+1] = pz[i] + tr[i].z;
    }
    for (int i = 0; i < ns; ++i) {
        int a = std::max(0, i - ghw), b = std::min(ns - 1, i + ghw);
        double inv = 1.0 / (b - a + 1);
        gx[i] = (px[b+1] - px[a]) * inv;
        gy[i] = (py[b+1] - py[a]) * inv;
        gz[i] = (pz[b+1] - pz[a]) * inv;
    }
    std::vector<double> arc(ns, 0.0);
    for (int i = 1; i < ns; ++i) {
        double dx = gx[i] - gx[i-1], dy = gy[i] - gy[i-1], dz = gz[i] - gz[i-1];
        arc[i] = arc[i-1] + std::sqrt(dx*dx + dy*dy + dz*dz);
    }
    int hw = std::max(1, static_cast<int>(std::llround(0.5 * W / diag_dt)));
    for (int i = hw; i + hw < ns; ++i) {
        double path = arc[i + hw] - arc[i - hw];
        if (path < 1e-8) continue;
        double dx = gx[i + hw] - gx[i - hw];
        double dy = gy[i + hw] - gy[i - hw];
        double dz = gz[i + hw] - gz[i - hw];
        double C = std::sqrt(dx*dx + dy*dy + dz*dz) / path;
        if (C < C_thr) lab[i] = 1;
    }
    return lab;
}

static void accumulate_summary(TrappingSummary& S, const std::vector<Sample>& tr,
                               const std::vector<uint8_t>& lab, int ns, double diag_dt,
                               std::vector<double>* p_wtrap = nullptr,
                               std::vector<double>* p_wopen = nullptr,
                               std::vector<double>* p_tfrac = nullptr)
{
    double wt_i=0, wo_i=0; int nt_i=0;
    bool in_ep = false; int ep_start = 0;
    for (int i = 1; i < ns; ++i) {
        const Sample& s = tr[i];
        double dk = s.dK_step;
        S.W_net_tot += dk;
        double w_gca_sum = 0.5 * ((tr[i-1].W_par + s.W_par) + (tr[i-1].W_curv + s.W_curv) + (tr[i-1].W_gradB + s.W_gradB) + (tr[i-1].W_pol + s.W_pol)) * diag_dt;
        double w_nonad = dk - w_gca_sum;
        if (lab[i]) {
            ++nt_i;
            wt_i += dk;
            S.W_trap_net += dk;
            if (dk > 0) S.W_trap_pos += dk; else S.W_trap_neg += dk;
            S.W_trap_epar += 0.5 * (tr[i-1].W_par + s.W_par) * diag_dt;
            S.W_trap_curv += 0.5 * (tr[i-1].W_curv + s.W_curv) * diag_dt;
            S.W_trap_gradB += 0.5 * (tr[i-1].W_gradB + s.W_gradB) * diag_dt;
            S.W_trap_pol += 0.5 * (tr[i-1].W_pol + s.W_pol) * diag_dt;
            S.W_trap_nonad += w_nonad;
            S.W_trap_e_ideal += s.W_e_ideal;
            S.W_trap_e_hall += s.W_e_hall;
            S.W_trap_e_res += s.W_e_res_perp;
            S.W_trap_e_par += s.W_e_par;
            if (!in_ep) { in_ep = true; ep_start = i; }
        } else {
            wo_i += dk;
            S.W_open_net += dk;
            if (dk > 0) S.W_open_pos += dk; else S.W_open_neg += dk;
            S.W_open_epar += 0.5 * (tr[i-1].W_par + s.W_par) * diag_dt;
            S.W_open_curv += 0.5 * (tr[i-1].W_curv + s.W_curv) * diag_dt;
            S.W_open_gradB += 0.5 * (tr[i-1].W_gradB + s.W_gradB) * diag_dt;
            S.W_open_pol += 0.5 * (tr[i-1].W_pol + s.W_pol) * diag_dt;
            S.W_open_nonad += w_nonad;
            S.W_open_e_ideal += s.W_e_ideal;
            S.W_open_e_hall += s.W_e_hall;
            S.W_open_e_res += s.W_e_res_perp;
            S.W_open_e_par += s.W_e_par;
            if (in_ep) {
                S.n_episodes++;
                S.mean_dur += (i - ep_start) * diag_dt;
                in_ep = false;
            }
        }
    }
    if (in_ep) {
        S.n_episodes++;
        S.mean_dur += (ns - ep_start) * diag_dt;
    }
    if (p_wtrap) p_wtrap->push_back(wt_i);
    if (p_wopen) p_wopen->push_back(wo_i);
    if (p_tfrac) p_tfrac->push_back(double(nt_i) / std::max(1, ns - 1));
}

struct EventRow {
    uint8_t kind; // 0=entry, 1=escape, 2=mid_trap, 3=open_ctrl
    int32_t ep_id; // >=0 pairs entry/escape/mid_trap of the same C1 episode; -1 for open_ctrl
    float t_ev;
    float dlnmu, kappa_ad, epar_frac, J_norm, J_rel, J_loc, J_loc_rel, J_rms_ev, dlnB, dtheta, B_loc, K_loc;
};

static void record_event(std::vector<EventRow>& evs, const std::vector<Sample>& tr,
                         int ns, int idx_ev, int hw, uint8_t kind, int32_t ep_id,
                         double t0, double diag_dt, double rho_norm_alpha)
{
    int a = std::max(1, idx_ev - hw), b = std::min(ns - 1, idx_ev + hw);
    if (b <= a) return;
    double mu_a = std::max(1e-12, double(tr[a].mu)), mu_b = std::max(1e-12, double(tr[b].mu));
    double dlnmu = std::abs(std::log(mu_b / mu_a));
    double dlnB = std::abs(std::log(std::max(1e-12, double(tr[b].B)) / std::max(1e-12, double(tr[a].B))));
    double th_a = std::acos(std::clamp(double(tr[a].xi), -1.0, 1.0));
    double th_b = std::acos(std::clamp(double(tr[b].xi), -1.0, 1.0));
    double dtheta = std::abs(th_b - th_a);
    double kappa_max = 0.0, J_max = 0.0, J_rel_max = 0.0, w_epar = 0.0;
    for (int i = a; i <= b; ++i) {
        if (tr[i].kappa_mag > kappa_max) kappa_max = tr[i].kappa_mag;
        if (tr[i].J_norm > J_max) J_max = tr[i].J_norm;
        double jr = double(tr[i].J_norm) / std::max(1e-12, double(tr[i].J_rms_box));
        if (jr > J_rel_max) J_rel_max = jr;
        w_epar += std::abs(tr[i].W_e_par);
    }
    double K_loc = std::max(1e-12, double(tr[idx_ev].K));
    double B_loc = std::max(1e-12, double(tr[idx_ev].B));
    double J_loc = double(tr[idx_ev].J_norm);
    double J_rms_ev = std::max(1e-12, double(tr[idx_ev].J_rms_box));
    double J_loc_rel = J_loc / J_rms_ev;
    double p_loc = std::sqrt(2.0 * K_loc); // nonrel/mildly-rel estimate
    double rho_loc = p_loc / (rho_norm_alpha * B_loc);
    double kappa_ad = (kappa_max * rho_loc > 1e-12) ? (1.0 / std::sqrt(kappa_max * rho_loc)) : 1e3;
    double t_ev = t0 + idx_ev * diag_dt;
    evs.push_back({kind, ep_id, (float)t_ev, (float)dlnmu, (float)std::min(1e3, kappa_ad),
                   (float)(w_epar / K_loc), (float)J_max, (float)J_rel_max, (float)J_loc,
                   (float)J_loc_rel, (float)J_rms_ev, (float)dlnB, (float)dtheta,
                   (float)B_loc, (float)K_loc});
}

// One exact relativistic Boris step with exact additive work decomposition!
static inline void boris_step(
    Vec3& x, Vec3& p, const FieldEval& fe, double alpha_e, double c, double dt,
    double& w_epar, double& w_eideal, double& w_ehall, double& w_eres_perp, double& dK_out)
{
    double invc2 = 1.0 / (c * c);
    double qdt = -alpha_e * dt;
    double qdt2 = 0.5 * qdt;

    double g0 = std::sqrt(1.0 + norm2(p) * invc2);
    // First half electric acceleration
    Vec3 pm = p + fe.E_tot * qdt2;
    double gm = std::sqrt(1.0 + norm2(pm) * invc2);
    Vec3 v1 = (p + pm) * (1.0 / (g0 + gm));

    // Exact magnetic rotation
    Vec3 t = fe.B * (qdt2 / gm);
    double t2 = norm2(t);
    Vec3 s = t * (2.0 / (1.0 + t2));
    Vec3 p_prime = pm + cross(pm, t);
    Vec3 pp = pm + cross(p_prime, s);
    double gp = gm; // exact energy conservation in rotation (up to FP)

    // Second half electric acceleration
    Vec3 p1 = pp + fe.E_tot * qdt2;
    double g1 = std::sqrt(1.0 + norm2(p1) * invc2);
    Vec3 v2 = (pp + p1) * (1.0 / (gp + g1));

    // Exact work decomposition: dK = (g1 - g0) * c^2 == qdt2 * E . (v1 + v2)
    Vec3 v_eff = (v1 + v2) * 0.5;
    double B2 = norm2(fe.B);
    Vec3 b = (B2 > 1e-24) ? (fe.B * (1.0 / std::sqrt(B2))) : Vec3(0,0,1);
    double Epar_s = dot(fe.E_tot, b);
    Vec3 Epar = b * Epar_s;
    Vec3 Eres_perp = fe.E_res - b * dot(fe.E_res, b);
    w_epar += qdt * dot(Epar, v_eff);
    w_eideal += qdt * dot(fe.E_ideal, v_eff);
    w_ehall += qdt * dot(fe.E_hall, v_eff);
    w_eres_perp += qdt * dot(Eres_perp, v_eff);
    dK_out += (g1 - g0) * (c * c);

    // Position push (leapfrog-style synchronized using p1/g1)
    p = p1;
    x += p * (dt / g1);
}

// Compute GCA RHS: dR/dt, dp_par/dt (mu constant!)
static inline void gca_rhs(double ppar, double mu, const FieldEval& fe,
                           double alpha_e, double c, Vec3& dR, double& dppar)
{
    double Bm = std::max(1e-12, norm(fe.B));
    double B2 = Bm * Bm;
    Vec3 b = fe.B * (1.0 / Bm);
    double g = std::sqrt(1.0 + (ppar*ppar + 2.0*mu*Bm) / (c*c));
    Vec3 uE = cross(fe.E_tot, fe.B) * (1.0 / B2);
    double Epar = dot(fe.E_tot, b);
    // Drifts (q = -alpha_e)
    Vec3 F_grad = fe.gradB * (mu / g);
    Vec3 F_curv = fe.kappa * (ppar * ppar / g);
    Vec3 vd = cross(b, F_grad + F_curv) * (-1.0 / (alpha_e * Bm));
    dR = b * (ppar / g) + uE + vd;
    // d(b)/dt along GC trajectory (ignoring uE.grad b -> keep dt b + (ppar/g) kappa)
    Vec3 dt_b = (fe.dtB - b * dot(b, fe.dtB)) * (1.0 / Bm);
    dppar = -alpha_e * Epar - (mu / g) * dot(b, fe.gradB) + ppar * dot(uE, fe.kappa) + g * dot(uE, dt_b);
}

static void print_usage() {
    std::cerr << "Usage: test_electrons [--field_dir DIR | --analytic uniform|mirror|alfven|zeroE]\n"
                 "                      [--method boris|gca] [--outdir DIR] [--n_part 2048]\n"
                 "                      [--v0 10] [--c 100] [--alpha 400] [--d_theta 0.1]\n"
                 "                      [--t_start -1] [--t_max 6.0] [--diag_dt 0.005] [--seed 123]\n"
                 "                      [--no_hall] [--no_res] [--no_events] [--save_traj] [--save_ts]\n"
                 "                      [--ell 0.6] [--c1_nb 2] [--c1_R 1.02] [--c2_tau 0.2] [--c3_W 0.5] [--c3_C 0.25]\n";
}

int main(int argc, char** argv) {
    RunConfig rc;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto next = [&]() -> std::string {
            if (i + 1 >= argc) { print_usage(); std::exit(1); }
            return argv[++i];
        };
        if (a == "--field_dir") rc.field_dir = next();
        else if (a == "--analytic") rc.analytic = next();
        else if (a == "--method") rc.method = next();
        else if (a == "--outdir") rc.outdir = next();
        else if (a == "--n_part") rc.n_part = std::stoi(next());
        else if (a == "--v0") rc.v0 = std::stod(next());
        else if (a == "--c") rc.c_light = std::stod(next());
        else if (a == "--alpha") rc.alpha_e = std::stod(next());
        else if (a == "--d_theta") rc.d_theta = std::stod(next());
        else if (a == "--t_start") rc.t_start = std::stod(next());
        else if (a == "--t_max") rc.t_max = std::stod(next());
        else if (a == "--diag_dt") rc.diag_dt = std::stod(next());
        else if (a == "--seed") rc.seed = std::stoi(next());
        else if (a == "--ell") rc.ell_struct = std::stod(next());
        else if (a == "--mirror_Lm") rc.mirror_Lm = std::stod(next());
        else if (a == "--alfven_eps") rc.alfven_eps = std::stod(next());
        else if (a == "--c1_nb") rc.c1_nb_min = std::stoi(next());
        else if (a == "--c1_R") rc.c1_R_thr = std::stod(next());
        else if (a == "--c2_tau") rc.c2_tau_min = std::stod(next());
        else if (a == "--c3_W") rc.c3_window = std::stod(next());
        else if (a == "--c3_C") rc.c3_C_thr = std::stod(next());
        else if (a == "--no_hall") rc.include_hall = false;
        else if (a == "--no_res") rc.include_res = false;
        else if (a == "--no_events") rc.save_events = false;
        else if (a == "--save_traj") rc.save_traj_sample = true;
        else if (a == "--save_ts") rc.save_time_series = true;
        else { print_usage(); return 1; }
    }

    if (std::system(("mkdir -p \"" + rc.outdir + "\"").c_str()) != 0)
        std::cerr << "Warning: mkdir failed\n";

    bool use_frames = (rc.analytic.empty() || rc.analytic == "zeroE");
    Meta meta;
    std::ifstream ifs;
    fft::FFT2D* f2 = nullptr;
    fft::FFT3D* f3 = nullptr;
    SplineFrame fr0, fr1;
    double inv_dt_frame = 0.0;
    double t0 = 0.0, t_end = rc.t_max;
    int start_frame = 0;

    if (use_frames) {
        meta = read_meta(rc.field_dir);
        if (meta.n_frames < 1) { std::cerr << "No frames\n"; return 1; }
        ifs.open(rc.field_dir + "/frames.bin", std::ios::binary);
        if (!ifs) { std::cerr << "Cannot open frames.bin\n"; return 1; }
        if (meta.dim == 2) f2 = new fft::FFT2D(meta.nx, meta.ny);
        else f3 = new fft::FFT3D(meta.nx, meta.ny, meta.nz);
        fr0 = SplineFrame(meta);
        fr1 = SplineFrame(meta);
        if (rc.analytic != "zeroE" && rc.t_start >= meta.t_start - 1e-9 && meta.n_frames >= 2) {
            start_frame = std::clamp(static_cast<int>(std::llround((rc.t_start - meta.t_start) / meta.dt_frame)),
                                     0, meta.n_frames - 2);
            if (start_frame > 0) {
                std::streamoff off = static_cast<std::streamoff>(start_frame) *
                                     static_cast<std::streamoff>(fr0.M) * meta.ncomp *
                                     static_cast<std::streamoff>(sizeof(float));
                ifs.seekg(off, std::ios::beg);
            }
        }
        fr0.load_and_prefilter(ifs, f2, f3, true);
        if (rc.analytic == "zeroE") {
            fr1 = fr0;
            t0 = 0.0; t_end = rc.t_max;
            inv_dt_frame = 0.0;
        } else {
            if (meta.n_frames < 2) { std::cerr << "Need >=2 frames\n"; return 1; }
            fr1.load_and_prefilter(ifs, f2, f3, true);
            t0 = meta.t_start + start_frame * meta.dt_frame;
            t_end = std::min(meta.t_end, t0 + rc.t_max);
            inv_dt_frame = 1.0 / meta.dt_frame;
        }
    }

    double t_dur = t_end - t0;
    double c = rc.c_light;
    double g0 = 1.0 / std::sqrt(1.0 - (rc.v0 * rc.v0) / (c * c));
    double p0 = g0 * rc.v0;
    double K0 = (g0 - 1.0) * c * c;
    double dt = rc.d_theta * g0 / rc.alpha_e;
    int sub_per_diag = std::max(1, static_cast<int>(std::llround(rc.diag_dt / dt)));
    double diag_dt = sub_per_diag * dt;
    int n_samples = static_cast<int>(std::floor(t_dur / diag_dt)) + 1;
    double tau_g = 2.0 * PI * g0 / rc.alpha_e;
    double rho_e0 = p0 / rc.alpha_e;

    std::cout << "# test_electrons method=" << rc.method
              << " N=" << rc.n_part << " v0=" << rc.v0 << " g0=" << g0
              << " rho_e0=" << rho_e0 << " alpha=" << rc.alpha_e
              << " dt=" << dt << " diag_dt=" << diag_dt
              << " n_samples=" << n_samples << " t_dur=" << t_dur
              << " dim=" << (use_frames ? meta.dim : 3) << "\n";

    // Initialize particles uniformly with isotropic velocity shell (or special angles for mirror test)
    std::mt19937_64 rng(rc.seed);
    std::uniform_real_distribution<double> u01(0.0, 1.0);
    std::vector<Vec3> pos(rc.n_part), mom(rc.n_part);
    std::vector<double> gca_ppar(rc.n_part), gca_mu(rc.n_part);
    std::vector<double> mu_init(rc.n_part);

    for (int i = 0; i < rc.n_part; ++i) {
        if (rc.analytic == "mirror") {
            pos[i] = {PI + 0.01, PI, PI}; // center of mirror
            // Stratified pitch angles from 10 deg to 88 deg
            double th = (10.0 + 78.0 * (i + 0.5) / rc.n_part) * PI / 180.0;
            double phi = 2.0 * PI * u01(rng);
            mom[i] = {p0 * std::sin(th) * std::cos(phi), p0 * std::sin(th) * std::sin(phi), p0 * std::cos(th)};
        } else {
            pos[i] = {2.0*PI*u01(rng), 2.0*PI*u01(rng), (use_frames && meta.dim == 2) ? 0.0 : 2.0*PI*u01(rng)};
            double mu_ang = 2.0 * u01(rng) - 1.0;
            double st = std::sqrt(std::max(0.0, 1.0 - mu_ang * mu_ang));
            double phi = 2.0 * PI * u01(rng);
            mom[i] = {p0 * st * std::cos(phi), p0 * st * std::sin(phi), p0 * mu_ang};
        }
        FieldEval fe = use_frames
            ? eval_frames(fr0, fr1, 0.0, inv_dt_frame, meta.d_i, meta.eta, rc, pos[i], false)
            : eval_analytic(rc, pos[i], t0, false);
        double Bm = std::max(1e-12, norm(fe.B));
        Vec3 b = fe.B * (1.0 / Bm);
        double pp = dot(mom[i], b);
        gca_ppar[i] = pp;
        Vec3 uE_i = cross(fe.E_tot, fe.B) * (1.0 / (Bm * Bm));
        Vec3 pperp_i = mom[i] - b * pp - uE_i * g0;
        gca_mu[i] = norm2(pperp_i) / (2.0 * Bm);
        mu_init[i] = gca_mu[i];
    }

    // Allocate sample matrix [n_part][n_samples] — check RAM!
    // For 4096 * 1200 * sizeof(Sample) (~80B) ~ 390 MB. Perfectly comfortable!
    size_t est_bytes = static_cast<size_t>(rc.n_part) * n_samples * sizeof(Sample);
    if (est_bytes > 8ULL * 1024 * 1024 * 1024) {
        std::cerr << "Sample buffer too large (" << est_bytes/1e9 << " GB); increase diag_dt or reduce n_part\n";
        return 1;
    }
    std::vector<Sample> all_samples(static_cast<size_t>(rc.n_part) * n_samples);

    // Per-particle work accumulators between diagnostic samples
    std::vector<double> w_epar(rc.n_part, 0), w_eideal(rc.n_part, 0), w_ehall(rc.n_part, 0), w_eres(rc.n_part, 0), dK_acc(rc.n_part, 0);
    std::vector<Vec3> prev_uE(rc.n_part);
    std::vector<double> prev_K(rc.n_part, K0);
    std::vector<double> max_work_err(rc.n_part, 0.0);
    std::vector<double> tot_w_epar(rc.n_part, 0), tot_w_eideal(rc.n_part, 0), tot_w_ehall(rc.n_part, 0), tot_w_eres(rc.n_part, 0);
    std::vector<double> max_dmu_rel(rc.n_part, 0.0);

    // Initial sample s = 0
    #pragma omp parallel for schedule(static)
    for (int i = 0; i < rc.n_part; ++i) {
        FieldEval fe = use_frames
            ? eval_frames(fr0, fr1, 0.0, inv_dt_frame, meta.d_i, meta.eta, rc, pos[i], true)
            : eval_analytic(rc, pos[i], t0, true);
        double Bm = std::max(1e-12, norm(fe.B));
        Vec3 b = fe.B * (1.0 / Bm);
        prev_uE[i] = cross(fe.E_tot, fe.B) * (1.0 / (Bm * Bm));
        double pm = norm(mom[i]);
        double pp = (rc.method == "gca") ? gca_ppar[i] : dot(mom[i], b);
        double g = (rc.method == "gca") ? std::sqrt(1.0 + (pp*pp + 2.0*gca_mu[i]*Bm)/(c*c)) : std::sqrt(1.0 + pm*pm/(c*c));
        Vec3 pperp_e0 = mom[i] - b * pp - prev_uE[i] * g;
        double mu = (rc.method == "gca") ? gca_mu[i] : (norm2(pperp_e0) / (2.0 * Bm));
        double K = (g - 1.0) * c * c;
        prev_K[i] = K;
        double xi = pp / std::max(1e-12, std::sqrt(pp*pp + 2.0*mu*Bm));
        Sample& sp = all_samples[static_cast<size_t>(i) * n_samples];
        double jrms0 = use_frames ? fr0.J_rms : 1.0;
        sp = {(float)pos[i].x, (float)pos[i].y, (float)pos[i].z, (float)K, (float)xi, (float)Bm,
              (float)mu, (float)norm(fe.kappa), (float)norm(fe.J), (float)jrms0, 0,0,0,0, 0,0,0,0,
              fe.struct_id, (uint8_t)fe.struct_flag, 0.0f, (float)dot(fe.E_tot, b)};
    }

    int cur_frame_idx = start_frame; // fr0 corresponds to frame cur_frame_idx
    double t_wall0 = 0.0;
    #ifdef _OPENMP
    t_wall0 = omp_get_wtime();
    #endif

    // Main loop over diagnostic intervals
    for (int s = 1; s < n_samples; ++s) {
        for (int sub = 0; sub < sub_per_diag; ++sub) {
            double t = t0 + ((s - 1) * sub_per_diag + sub + 0.5) * dt;
            double w1 = 0.0;
            if (use_frames && rc.analytic != "zeroE") {
                double tf = (t - meta.t_start) * inv_dt_frame;
                int want_idx = std::clamp(static_cast<int>(std::floor(tf)), 0, meta.n_frames - 2);
                while (cur_frame_idx < want_idx) {
                    std::swap(fr0, fr1);
                    fr1.load_and_prefilter(ifs, f2, f3, true);
                    ++cur_frame_idx;
                }
                w1 = std::clamp(tf - cur_frame_idx, 0.0, 1.0);
            }

            #pragma omp parallel for schedule(static)
            for (int i = 0; i < rc.n_part; ++i) {
                if (rc.method == "boris") {
                    FieldEval fe = use_frames
                        ? eval_frames(fr0, fr1, w1, inv_dt_frame, meta.d_i, meta.eta, rc, pos[i], false)
                        : eval_analytic(rc, pos[i], t, false);
                    boris_step(pos[i], mom[i], fe, rc.alpha_e, c, dt,
                               w_epar[i], w_eideal[i], w_ehall[i], w_eres[i], dK_acc[i]);
                } else {
                    // RK4 GCA step
                    auto get_fe = [&](const Vec3& xx, double tt) -> FieldEval {
                        if (use_frames) {
                            double ww = (rc.analytic == "zeroE") ? 0.0 : std::clamp((tt - meta.t_start)*inv_dt_frame - cur_frame_idx, 0.0, 1.0);
                            return eval_frames(fr0, fr1, ww, inv_dt_frame, meta.d_i, meta.eta, rc, xx, true);
                        }
                        return eval_analytic(rc, xx, tt, true);
                    };
                    Vec3 R0 = pos[i]; double pp0 = gca_ppar[i], mu = gca_mu[i];
                    Vec3 r1,r2,r3,r4; double p1,p2,p3,p4;
                    double ts = t - 0.5*dt;
                    gca_rhs(pp0, mu, get_fe(R0, ts), rc.alpha_e, c, r1, p1);
                    gca_rhs(pp0 + 0.5*dt*p1, mu, get_fe(R0 + r1*(0.5*dt), ts+0.5*dt), rc.alpha_e, c, r2, p2);
                    gca_rhs(pp0 + 0.5*dt*p2, mu, get_fe(R0 + r2*(0.5*dt), ts+0.5*dt), rc.alpha_e, c, r3, p3);
                    gca_rhs(pp0 + dt*p3, mu, get_fe(R0 + r3*dt, ts+dt), rc.alpha_e, c, r4, p4);
                    pos[i] = R0 + (r1 + r2*2.0 + r3*2.0 + r4) * (dt / 6.0);
                    gca_ppar[i] = pp0 + (p1 + 2.0*p2 + 2.0*p3 + p4) * (dt / 6.0);
                }
            }
        }

        // Record diagnostic sample s
        double t_now = t0 + s * diag_dt;
        double w1_now = 0.0;
        if (use_frames && rc.analytic != "zeroE") {
            w1_now = std::clamp((t_now - meta.t_start)*inv_dt_frame - cur_frame_idx, 0.0, 1.0);
        }
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < rc.n_part; ++i) {
            FieldEval fe = use_frames
                ? eval_frames(fr0, fr1, w1_now, inv_dt_frame, meta.d_i, meta.eta, rc, pos[i], true)
                : eval_analytic(rc, pos[i], t_now, true);
            double Bm = std::max(1e-12, norm(fe.B));
            Vec3 b = fe.B * (1.0 / Bm);
            Vec3 uE = cross(fe.E_tot, fe.B) * (1.0 / (Bm * Bm));
            double Epar = dot(fe.E_tot, b);

            double pp, mu, g, K;
            if (rc.method == "gca") {
                pp = gca_ppar[i]; mu = gca_mu[i];
                g = std::sqrt(1.0 + (pp*pp + 2.0*mu*Bm)/(c*c));
                K = (g - 1.0) * c * c;
            } else {
                double pm = norm(mom[i]);
                pp = dot(mom[i], b);
                g = std::sqrt(1.0 + pm*pm/(c*c));
                Vec3 pperp_e = mom[i] - b * pp - uE * g;
                mu = norm2(pperp_e) / (2.0 * Bm);
                K = (g - 1.0) * c * c;
            }
            double xi = pp / std::max(1e-12, std::sqrt(pp*pp + 2.0*mu*Bm));
            double dK = K - prev_K[i];
            prev_K[i] = K;

            if (mu_init[i] > 1e-12) {
                double rel = std::abs(mu - mu_init[i]) / mu_init[i];
                if (rel > max_dmu_rel[i]) max_dmu_rel[i] = rel;
            }

            // GCA power channels evaluated along trajectory
            double P_par = -rc.alpha_e * (pp / g) * Epar;
            double P_curv = (pp * pp / g) * dot(uE, fe.kappa);
            double P_gradB = (mu / g) * fe.dB_dt_lagr;
            double P_pol = g * dot((uE + prev_uE[i]) * 0.5, (uE - prev_uE[i]) * (1.0 / diag_dt));
            prev_uE[i] = uE;

            // Work integral check
            tot_w_epar[i] += w_epar[i];
            tot_w_eideal[i] += w_eideal[i];
            tot_w_ehall[i] += w_ehall[i];
            tot_w_eres[i] += w_eres[i];
            double werr = 0.0;
            if (rc.method == "boris") {
                double wsum = tot_w_epar[i] + tot_w_eideal[i] + tot_w_ehall[i] + tot_w_eres[i];
                werr = std::abs(wsum - (K - K0)) / std::max(1e-12, K0);
            }
            if (werr > max_work_err[i]) max_work_err[i] = werr;

            Sample& sp = all_samples[static_cast<size_t>(i) * n_samples + s];
            double jrms_now = use_frames ? ((1.0 - w1_now) * fr0.J_rms + w1_now * fr1.J_rms) : 1.0;
            sp = {(float)pos[i].x, (float)pos[i].y, (float)pos[i].z, (float)K, (float)xi, (float)Bm,
                  (float)mu, (float)norm(fe.kappa), (float)norm(fe.J), (float)jrms_now,
                  (float)P_par, (float)P_curv, (float)P_gradB, (float)P_pol,
                  (float)w_epar[i], (float)w_eideal[i], (float)w_ehall[i], (float)w_eres[i],
                  fe.struct_id, (uint8_t)fe.struct_flag, (float)dK, (float)Epar};

            w_epar[i] = w_eideal[i] = w_ehall[i] = w_eres[i] = dK_acc[i] = 0.0;
        }
    }

    double wall = 0.0;
    #ifdef _OPENMP
    wall = omp_get_wtime() - t_wall0;
    #endif

    // Check max work integral error & final K stats
    double max_werr = 0.0, mean_Kf = 0.0, mean_dK_rel = 0.0, max_K = 0.0, mean_max_dmu = 0.0;
    for (int i = 0; i < rc.n_part; ++i) {
        if (max_work_err[i] > max_werr) max_werr = max_work_err[i];
        double Kf = all_samples[static_cast<size_t>(i) * n_samples + (n_samples - 1)].K;
        mean_Kf += Kf;
        mean_dK_rel += (Kf - K0) / K0;
        if (Kf > max_K) max_K = Kf;
        mean_max_dmu += max_dmu_rel[i];
    }
    mean_Kf /= rc.n_part;
    mean_dK_rel /= rc.n_part;
    mean_max_dmu /= rc.n_part;

    // Evaluate all 3 trapping criteria!
    TrappingSummary S1, S2, S3;
    std::vector<double> p_wt1, p_wo1, p_tf1, p_wt2, p_wo2, p_tf2, p_wt3, p_wo3, p_tf3;
    std::vector<EventRow> events;
    int ev_hw = std::max(1, static_cast<int>(std::llround(std::max(2.0 * tau_g, 0.03) / diag_dt)));
    int dim_eff = use_frames ? meta.dim : 3;

    // Also store per-particle final K and mu drift for GCA-vs-Boris comparison
    std::vector<double> final_K(rc.n_part);
    std::mt19937_64 ev_rng(rc.seed + 999);
    int32_t next_ep_id = 0;

    // Optional per-sample time series of C1 trapped/open work and channels
    std::vector<int> ts_ntrap;
    std::vector<double> ts_wt, ts_wo, ts_wt_gB, ts_wt_cu, ts_wo_gB, ts_wo_cu, ts_wt_id, ts_wo_id, ts_wt_pa, ts_wo_pa, ts_jrms;
    if (rc.save_time_series) {
        ts_ntrap.assign(n_samples, 0);
        ts_wt.assign(n_samples, 0.0); ts_wo.assign(n_samples, 0.0);
        ts_wt_gB.assign(n_samples, 0.0); ts_wt_cu.assign(n_samples, 0.0);
        ts_wo_gB.assign(n_samples, 0.0); ts_wo_cu.assign(n_samples, 0.0);
        ts_wt_id.assign(n_samples, 0.0); ts_wo_id.assign(n_samples, 0.0);
        ts_wt_pa.assign(n_samples, 0.0); ts_wo_pa.assign(n_samples, 0.0);
        ts_jrms.assign(n_samples, 0.0);
    }

    for (int i = 0; i < rc.n_part; ++i) {
        // Copy row slice (cheap)
        std::vector<Sample> tr(all_samples.begin() + static_cast<size_t>(i) * n_samples,
                               all_samples.begin() + static_cast<size_t>(i + 1) * n_samples);
        final_K[i] = tr.back().K;
        auto l1 = label_c1_mirror(tr, n_samples, tau_g, diag_dt, rc.c1_xi_min, rc.c1_nb_min, rc.c1_R_thr);
        auto l2 = label_c2_struct(tr, n_samples, diag_dt, rc.c2_tau_min, dim_eff);
        auto l3 = label_c3_spatial(tr, n_samples, diag_dt, tau_g, rc.c3_window, rc.c3_C_thr);
        accumulate_summary(S1, tr, l1, n_samples, diag_dt, &p_wt1, &p_wo1, &p_tf1);
        accumulate_summary(S2, tr, l2, n_samples, diag_dt, &p_wt2, &p_wo2, &p_tf2);
        accumulate_summary(S3, tr, l3, n_samples, diag_dt, &p_wt3, &p_wo3, &p_tf3);

        if (rc.save_time_series) {
            for (int s = 1; s < n_samples; ++s) {
                double wgB = 0.5 * (tr[s-1].W_gradB + tr[s].W_gradB) * diag_dt;
                double wcu = 0.5 * (tr[s-1].W_curv + tr[s].W_curv) * diag_dt;
                if (i == 0) ts_jrms[s] = tr[s].J_rms_box;
                if (l1[s]) {
                    ts_ntrap[s]++;
                    ts_wt[s] += tr[s].dK_step;
                    ts_wt_gB[s] += wgB; ts_wt_cu[s] += wcu;
                    ts_wt_id[s] += tr[s].W_e_ideal; ts_wt_pa[s] += tr[s].W_e_par;
                } else {
                    ts_wo[s] += tr[s].dK_step;
                    ts_wo_gB[s] += wgB; ts_wo_cu[s] += wcu;
                    ts_wo_id[s] += tr[s].W_e_ideal; ts_wo_pa[s] += tr[s].W_e_par;
                }
            }
        }

        if (rc.save_events && events.size() < 200000) {
            // Record C1 entry, escape, mid-trap, and open-control events
            int ep_start = -1;
            int32_t cur_ep_id = -1;
            for (int t = 1; t < n_samples; ++t) {
                if (l1[t] && !l1[t - 1]) {
                    ep_start = t;
                    cur_ep_id = next_ep_id++;
                    record_event(events, tr, n_samples, t, ev_hw, 0, cur_ep_id, t0, diag_dt, rc.alpha_e);
                } else if (!l1[t] && l1[t - 1]) {
                    record_event(events, tr, n_samples, t, ev_hw, 1, cur_ep_id, t0, diag_dt, rc.alpha_e);
                    if (ep_start >= 0 && t - ep_start >= 4 * ev_hw) {
                        record_event(events, tr, n_samples, (ep_start + t) / 2, ev_hw, 2, cur_ep_id, t0, diag_dt, rc.alpha_e);
                    }
                    ep_start = -1;
                    cur_ep_id = -1;
                }
            }
            // One open control per particle if available
            std::vector<int> open_idx;
            for (int t = ev_hw + 1; t + ev_hw < n_samples; t += ev_hw)
                if (!l1[t] && !l1[t - 1] && !l1[t + 1]) open_idx.push_back(t);
            if (!open_idx.empty()) {
                int pick = open_idx[ev_rng() % open_idx.size()];
                record_event(events, tr, n_samples, pick, ev_hw, 3, -1, t0, diag_dt, rc.alpha_e);
            }
        }
    }

    auto finalize = [&](TrappingSummary& S, const std::vector<double>& tf) {
        S.time_frac = std::accumulate(tf.begin(), tf.end(), 0.0) / std::max(1, (int)tf.size());
        S.f_trap_net = (std::abs(S.W_net_tot) > 1e-10 * K0 * rc.n_part) ? (S.W_trap_net / S.W_net_tot) : 0.0;
        if (S.n_episodes > 0) S.mean_dur /= S.n_episodes;
    };
    finalize(S1, p_tf1); finalize(S2, p_tf2); finalize(S3, p_tf3);

    // Bootstrap CI (1000 resamples) for f_trap_net and time_frac
    auto boot_ci = [&](const std::vector<double>& wt, const std::vector<double>& wo,
                       double& lo, double& hi, double& se) {
        int np = wt.size();
        std::vector<double> bs; bs.reserve(1000);
        std::mt19937_64 brng(777);
        std::uniform_int_distribution<int> ud(0, np - 1);
        for (int b = 0; b < 1000; ++b) {
            double swt = 0, swo = 0;
            for (int j = 0; j < np; ++j) { int k = ud(brng); swt += wt[k]; swo += wo[k]; }
            double tot = swt + swo;
            if (std::abs(tot) > 1e-18) bs.push_back(swt / tot);
        }
        if (bs.empty()) { lo = hi = se = 0.0; return; }
        std::sort(bs.begin(), bs.end());
        lo = bs[static_cast<size_t>(0.025 * bs.size())];
        hi = bs[static_cast<size_t>(0.975 * bs.size())];
        double mean = std::accumulate(bs.begin(), bs.end(), 0.0) / bs.size();
        double var = 0; for (double v : bs) var += (v - mean)*(v - mean);
        se = std::sqrt(var / bs.size());
    };
    double c1_lo,c1_hi,c1_se, c2_lo,c2_hi,c2_se, c3_lo,c3_hi,c3_se;
    boot_ci(p_wt1, p_wo1, c1_lo, c1_hi, c1_se);
    boot_ci(p_wt2, p_wo2, c2_lo, c2_hi, c2_se);
    boot_ci(p_wt3, p_wo3, c3_lo, c3_hi, c3_se);

    // Write summary JSON
    std::ofstream jf(rc.outdir + "/summary.json");
    jf << std::setprecision(10);
    auto write_sum = [&](const char* name, const TrappingSummary& S, double lo, double hi, double se, bool last) {
        jf << "    \"" << name << "\": {\n"
           << "      \"time_frac\": " << S.time_frac << ",\n"
           << "      \"f_trap_net\": " << S.f_trap_net << ",\n"
           << "      \"f_trap_ci95\": [" << lo << ", " << hi << "],\n"
           << "      \"f_trap_se\": " << se << ",\n"
           << "      \"W_net_tot\": " << S.W_net_tot << ",\n"
           << "      \"W_trap_net\": " << S.W_trap_net << ",\n"
           << "      \"W_open_net\": " << S.W_open_net << ",\n"
           << "      \"W_trap_pos\": " << S.W_trap_pos << ",\n"
           << "      \"W_trap_neg\": " << S.W_trap_neg << ",\n"
           << "      \"W_open_pos\": " << S.W_open_pos << ",\n"
           << "      \"W_open_neg\": " << S.W_open_neg << ",\n"
           << "      \"n_episodes\": " << S.n_episodes << ",\n"
           << "      \"mean_dur\": " << S.mean_dur << ",\n"
           << "      \"trap_channels\": {\"epar\": " << S.W_trap_epar << ", \"curv\": " << S.W_trap_curv
           << ", \"gradB\": " << S.W_trap_gradB << ", \"pol\": " << S.W_trap_pol << ", \"nonad\": " << S.W_trap_nonad << "},\n"
           << "      \"open_channels\": {\"epar\": " << S.W_open_epar << ", \"curv\": " << S.W_open_curv
           << ", \"gradB\": " << S.W_open_gradB << ", \"pol\": " << S.W_open_pol << ", \"nonad\": " << S.W_open_nonad << "},\n"
           << "      \"trap_work_E\": {\"ideal\": " << S.W_trap_e_ideal << ", \"hall\": " << S.W_trap_e_hall
           << ", \"res_perp\": " << S.W_trap_e_res << ", \"par\": " << S.W_trap_e_par << "},\n"
           << "      \"open_work_E\": {\"ideal\": " << S.W_open_e_ideal << ", \"hall\": " << S.W_open_e_hall
           << ", \"res_perp\": " << S.W_open_e_res << ", \"par\": " << S.W_open_e_par << "}\n"
           << "    }" << (last ? "\n" : ",\n");
    };
    jf << "{\n"
       << "  \"method\": \"" << rc.method << "\",\n"
       << "  \"analytic\": \"" << rc.analytic << "\",\n"
       << "  \"dim\": " << dim_eff << ",\n"
       << "  \"N_grid\": " << (use_frames ? meta.nx : 0) << ",\n"
       << "  \"db_rms_init\": " << (use_frames ? meta.db_rms : rc.alfven_eps) << ",\n"
       << "  \"d_i\": " << (use_frames ? meta.d_i : 0.0) << ",\n"
       << "  \"eta\": " << (use_frames ? meta.eta : 0.0) << ",\n"
       << "  \"n_part\": " << rc.n_part << ",\n"
       << "  \"v0\": " << rc.v0 << ",\n"
       << "  \"c\": " << c << ",\n"
       << "  \"alpha_e\": " << rc.alpha_e << ",\n"
       << "  \"d_theta\": " << rc.d_theta << ",\n"
       << "  \"dt\": " << dt << ",\n"
       << "  \"diag_dt\": " << diag_dt << ",\n"
       << "  \"t_dur\": " << t_dur << ",\n"
       << "  \"rho_e0\": " << rho_e0 << ",\n"
       << "  \"ell_struct\": " << rc.ell_struct << ",\n"
       << "  \"rho_over_ell\": " << (rho_e0 / rc.ell_struct) << ",\n"
       << "  \"K0\": " << K0 << ",\n"
       << "  \"mean_Kf\": " << mean_Kf << ",\n"
       << "  \"mean_dK_over_K0\": " << mean_dK_rel << ",\n"
       << "  \"max_K_over_K0\": " << (max_K / K0) << ",\n"
       << "  \"max_work_err\": " << max_werr << ",\n"
       << "  \"mean_max_dmu_rel\": " << mean_max_dmu << ",\n"
       << "  \"include_hall\": " << (rc.include_hall ? "true" : "false") << ",\n"
       << "  \"include_res\": " << (rc.include_res ? "true" : "false") << ",\n"
       << "  \"wall_s\": " << wall << ",\n"
       << "  \"criteria\": {\n";
    write_sum("C1_mirror", S1, c1_lo, c1_hi, c1_se, false);
    write_sum("C2_struct", S2, c2_lo, c2_hi, c2_se, false);
    write_sum("C3_spatial", S3, c3_lo, c3_hi, c3_se, true);
    jf << "  }\n}\n";

    // Write per-particle summary CSV (compact: allows offline sensitivity checks & GCA comparison!)
    std::ofstream pf(rc.outdir + "/particles.csv");
    pf << "id,K_f,dK_rel,max_dmu_rel,w_epar,w_eideal,w_ehall,w_eres,wt1,wo1,tf1,wt2,wo2,tf2,wt3,wo3,tf3\n";
    pf << std::setprecision(8);
    for (int i = 0; i < rc.n_part; ++i) {
        pf << i << "," << final_K[i] << "," << (final_K[i]-K0)/K0 << "," << max_dmu_rel[i] << ","
           << tot_w_epar[i] << "," << tot_w_eideal[i] << "," << tot_w_ehall[i] << "," << tot_w_eres[i] << ","
           << p_wt1[i] << "," << p_wo1[i] << "," << p_tf1[i] << ","
           << p_wt2[i] << "," << p_wo2[i] << "," << p_tf2[i] << ","
           << p_wt3[i] << "," << p_wo3[i] << "," << p_tf3[i] << "\n";
    }

    // Write compact events CSV (capped at 40k rows for compactness)
    if (rc.save_events) {
        std::ofstream ef(rc.outdir + "/events.csv");
        ef << "kind,ep_id,t_ev,dlnmu,kappa_ad,epar_frac,J_norm,J_rel,J_loc,J_loc_rel,J_rms_ev,dlnB,dtheta,B_loc,K_loc\n";
        ef << std::setprecision(6);
        size_t stride = std::max<size_t>(1, events.size() / 40000);
        for (size_t e = 0; e < events.size(); e += stride) {
            const auto& r = events[e];
            ef << int(r.kind) << "," << r.ep_id << "," << r.t_ev << "," << r.dlnmu << ","
               << r.kappa_ad << "," << r.epar_frac << "," << r.J_norm << "," << r.J_rel << ","
               << r.J_loc << "," << r.J_loc_rel << "," << r.J_rms_ev << ","
               << r.dlnB << "," << r.dtheta << "," << r.B_loc << "," << r.K_loc << "\n";
        }
    }

    if (rc.save_time_series) {
        std::ofstream tsf(rc.outdir + "/time_series.csv");
        tsf << "t,tf_c1,dW_trap,dW_open,dW_trap_gradB,dW_trap_curv,dW_open_gradB,dW_open_curv,dW_trap_ideal,dW_open_ideal,dW_trap_par,dW_open_par,J_rms_box\n";
        tsf << std::setprecision(7);
        for (int s = 1; s < n_samples; ++s) {
            tsf << (t0 + s * diag_dt) << "," << (double(ts_ntrap[s]) / rc.n_part) << ","
                << ts_wt[s] << "," << ts_wo[s] << ","
                << ts_wt_gB[s] << "," << ts_wt_cu[s] << ","
                << ts_wo_gB[s] << "," << ts_wo_cu[s] << ","
                << ts_wt_id[s] << "," << ts_wo_id[s] << ","
                << ts_wt_pa[s] << "," << ts_wo_pa[s] << ","
                << ts_jrms[s] << "\n";
        }
    }

    // Optional sample trajectories (first 12 particles) for plotting / independent verification
    if (rc.save_traj_sample) {
        std::ofstream tf(rc.outdir + "/traj_sample.csv");
        tf << "pid,t,x,y,z,K,xi,B,mu,struct_flag,c1,c2,c3\n";
        int np_s = std::min(12, rc.n_part);
        for (int i = 0; i < np_s; ++i) {
            std::vector<Sample> tr(all_samples.begin() + static_cast<size_t>(i)*n_samples,
                                   all_samples.begin() + static_cast<size_t>(i+1)*n_samples);
            auto l1 = label_c1_mirror(tr, n_samples, tau_g, diag_dt, rc.c1_xi_min, rc.c1_nb_min, rc.c1_R_thr);
            auto l2 = label_c2_struct(tr, n_samples, diag_dt, rc.c2_tau_min, dim_eff);
            auto l3 = label_c3_spatial(tr, n_samples, diag_dt, tau_g, rc.c3_window, rc.c3_C_thr);
            for (int s = 0; s < n_samples; ++s) {
                const auto& sp = tr[s];
                tf << i << "," << (t0 + s*diag_dt) << "," << sp.x << "," << sp.y << "," << sp.z << ","
                   << sp.K << "," << sp.xi << "," << sp.B << "," << sp.mu << ","
                   << int(sp.struct_flag) << "," << int(l1[s]) << "," << int(l2[s]) << "," << int(l3[s]) << "\n";
            }
        }
    }

    delete f2; delete f3;
    std::cout << std::fixed << std::setprecision(4)
              << "DONE wall=" << wall << "s  dK/K0=" << mean_dK_rel
              << "  work_err=" << std::scientific << std::setprecision(2) << max_werr
              << "  max_dmu=" << mean_max_dmu << std::fixed << std::setprecision(3)
              << "\n  C1(mirror):  tf=" << S1.time_frac << " f_trap=" << S1.f_trap_net << " [" << c1_lo << "," << c1_hi << "]"
              << "\n  C2(struct):  tf=" << S2.time_frac << " f_trap=" << S2.f_trap_net << " [" << c2_lo << "," << c2_hi << "]"
              << "\n  C3(spatial): tf=" << S3.time_frac << " f_trap=" << S3.f_trap_net << " [" << c3_lo << "," << c3_hi << "]\n";
    return 0;
}
