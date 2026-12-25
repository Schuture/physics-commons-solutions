// Fast 2D polydisperse IPL-10 glass engine for PC-011571.
// Features:
//  - C^2-smoothed repulsive IPL-10 (x_c = 1.25, non-additivity eta = 0.2)
//  - Cell-list Swap Monte Carlo (fixed square box)
//  - FIRE2 + L-BFGS minimization to arbitrary RMS force tolerance (1e-10..1e-14)
//  - Optional area-preserving pure-shear relaxation (Extended-Hessian stability)
//  - Exact bond-data binary export -> Python constructs exact CSR Hessian H,
//    compatibility matrix S, Extended Hessian H^e, Born & non-affine moduli
//  - Harmonic wave-packet propagation for exact 2D dispersion omega_{T,L}(k), Gamma_{T,L}(k)
//  - Modes: pilot, batch, remin (re-minimize saved .bin), disp (dispersion on saved .bin)

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <random>
#include <sstream>
#include <string>
#include <vector>

static constexpr double PI = 3.14159265358979323846;
static constexpr double XC = 1.25;
static constexpr double XC2 = XC * XC;
static constexpr double ETA = 0.2;
static constexpr double SIG_MIN = 0.73;
static constexpr double SIG_MAX = 1.62;

// C^2 smoothing coefficients for (s/r)^10 + c0 + c2*(r/s)^2 + c4*(r/s)^4 at x_c
static const double C0 = -21.0 * std::pow(XC, -10.0);
static const double C2 =  35.0 * std::pow(XC, -12.0);
static const double C4 = -15.0 * std::pow(XC, -14.0);

struct Config {
    int N = 1000;
    double rho = 1.0;
    double L = 1.0;
    double invL = 1.0;
    // Unimodular box: h = L * diag(exp(eps), exp(-eps)) * [[1, gam], [0, 1]] (exact det = L^2).
    double eps = 0.0;
    double gam = 0.0;
    double h00 = 1.0, h01 = 0.0, h11 = 1.0;
    double ih00 = 1.0, ih01 = 0.0, ih11 = 1.0;
    std::vector<double> sx, sy, x, y, sig;

    void update_box() {
        double ea = std::exp(eps);
        double eb = std::exp(-eps);
        h00 = L * ea;
        h01 = L * ea * gam;
        h11 = L * eb;
        ih00 = 1.0 / h00;
        ih01 = -h01 / (h00 * h11);
        ih11 = 1.0 / h11;
    }

    void init_box(int n_, double rho_) {
        N = n_; rho = rho_;
        L = std::sqrt(double(N) / rho);
        invL = 1.0 / L;
        eps = 0.0; gam = 0.0;
        update_box();
        sx.assign(N, 0.0); sy.assign(N, 0.0);
        x.assign(N, 0.0);  y.assign(N, 0.0);
        sig.assign(N, 1.0);
    }

    void init_diameters(int Nd = 1000, uint64_t perm_seed = 42) {
        int block = std::min(N, Nd);
        double im2_min = 1.0 / (SIG_MIN * SIG_MIN);
        double im2_max = 1.0 / (SIG_MAX * SIG_MAX);
        std::vector<double> base(block);
        for (int i = 0; i < block; ++i) {
            double u = (block > 1) ? (double(i) + 0.5) / double(block) : 0.5;
            base[i] = 1.0 / std::sqrt(im2_min - u * (im2_min - im2_max));
        }
        sig.resize(N);
        for (int i = 0; i < N; ++i) sig[i] = base[i % block];
        std::mt19937_64 rng(perm_seed);
        std::shuffle(sig.begin(), sig.end(), rng);
    }

    inline void sync_cart() {
        for (int i = 0; i < N; ++i) {
            sx[i] -= std::floor(sx[i]);
            sy[i] -= std::floor(sy[i]);
            x[i] = h00 * sx[i] + h01 * sy[i];
            y[i] = h11 * sy[i];
        }
    }

    inline void cart_to_frac(int i) {
        double a = ih00 * x[i] + ih01 * y[i];
        double b = ih11 * y[i];
        a -= std::floor(a); b -= std::floor(b);
        sx[i] = a; sy[i] = b;
        x[i] = h00 * a + h01 * b;
        y[i] = h11 * b;
    }

    inline double sigma_ij(int i, int j) const {
        double si = sig[i], sj = sig[j];
        return 0.5 * (si + sj) * (1.0 - ETA * std::abs(si - sj));
    }

    inline void min_image_frac(double dx, double dy, double &ox, double &oy) const {
        double dsx = ih00 * dx + ih01 * dy;
        double dsy = ih11 * dy;
        dsx -= std::round(dsx);
        dsy -= std::round(dsy);
        ox = h00 * dsx + h01 * dsy;
        oy = h11 * dsy;
    }
};

inline double pair_e(double r2, double sij) {
    double x2 = r2 / (sij * sij);
    if (x2 >= XC2) return 0.0;
    double ix2 = 1.0 / x2;
    double ix4 = ix2 * ix2;
    return ix4 * ix4 * ix2 + C0 + C2 * x2 + C4 * x2 * x2;
}

inline void pair_ef(double r2, double sij, double &e, double &vpor) {
    double s2 = sij * sij;
    double x2 = r2 / s2;
    if (x2 >= XC2) { e = 0.0; vpor = 0.0; return; }
    double ix2 = 1.0 / x2;
    double ix4 = ix2 * ix2;
    double ix10 = ix4 * ix4 * ix2;
    e = ix10 + C0 + C2 * x2 + C4 * x2 * x2;
    vpor = (-10.0 * ix10 * ix2 + 2.0 * C2 + 4.0 * C4 * x2) / s2;
}

inline void pair_efh(double r2, double sij, double &e, double &vpor, double &vpp) {
    double s2 = sij * sij;
    double x2 = r2 / s2;
    if (x2 >= XC2) { e = 0.0; vpor = 0.0; vpp = 0.0; return; }
    double ix2 = 1.0 / x2;
    double ix4 = ix2 * ix2;
    double ix10 = ix4 * ix4 * ix2;
    double ix12 = ix10 * ix2;
    e = ix10 + C0 + C2 * x2 + C4 * x2 * x2;
    vpor = (-10.0 * ix12 + 2.0 * C2 + 4.0 * C4 * x2) / s2;
    vpp  = (110.0 * ix12 + 2.0 * C2 + 12.0 * C4 * x2) / s2;
}

struct CellList {
    int nx = 1, ny = 1;
    std::vector<int> head, next, cell_of;
    double rcut_max = XC * SIG_MAX;

    void build(const Config &c) {
        double wx = c.L * std::exp(c.eps);
        double wy = c.L * std::exp(-c.eps);
        double skew = std::sqrt(1.0 + c.gam * c.gam * std::exp(4.0 * c.eps));
        double perp_x = wx / skew;
        nx = std::max(3, int(std::floor(perp_x / (rcut_max * 1.02))));
        ny = std::max(3, int(std::floor(wy / (rcut_max * 1.02))));
        head.assign(nx * ny, -1);
        next.assign(c.N, -1);
        cell_of.assign(c.N, 0);
        for (int i = 0; i < c.N; ++i) {
            double a = c.sx[i] - std::floor(c.sx[i]);
            double b = c.sy[i] - std::floor(c.sy[i]);
            int ix = std::min(nx - 1, int(a * nx));
            int iy = std::min(ny - 1, int(b * ny));
            int cid = iy * nx + ix;
            cell_of[i] = cid;
            next[i] = head[cid];
            head[cid] = i;
        }
    }

    void move(int i, const Config &c) {
        double a = c.sx[i] - std::floor(c.sx[i]);
        double b = c.sy[i] - std::floor(c.sy[i]);
        int ix = std::min(nx - 1, int(a * nx));
        int iy = std::min(ny - 1, int(b * ny));
        int ncid = iy * nx + ix;
        int ocid = cell_of[i];
        if (ncid == ocid) return;
        int cur = head[ocid], prev = -1;
        while (cur != i) { prev = cur; cur = next[cur]; }
        if (prev == -1) head[ocid] = next[i];
        else next[prev] = next[i];
        next[i] = head[ncid];
        head[ncid] = i;
        cell_of[i] = ncid;
    }
};

inline double local_energy_sq(const Config &c, const CellList &cl, int i, double xi, double yi, double si, int skip = -1) {
    double rc_max = XC * 0.5 * (si + SIG_MAX);
    double rc_max2 = rc_max * rc_max;
    int ocid = cl.cell_of[i];
    int ix = ocid % cl.nx, iy = ocid / cl.nx;
    double e = 0.0, hL = 0.5 * c.L;
    for (int dy = -1; dy <= 1; ++dy) {
        int jy = iy + dy;
        if (jy < 0) jy += cl.ny; else if (jy >= cl.ny) jy -= cl.ny;
        int row = jy * cl.nx;
        for (int dx = -1; dx <= 1; ++dx) {
            int jx = ix + dx;
            if (jx < 0) jx += cl.nx; else if (jx >= cl.nx) jx -= cl.nx;
            for (int j = cl.head[row + jx]; j != -1; j = cl.next[j]) {
                if (j == i || j == skip) continue;
                double rx = c.x[j] - xi, ry = c.y[j] - yi;
                if (rx >  hL) rx -= c.L; else if (rx < -hL) rx += c.L;
                if (ry >  hL) ry -= c.L; else if (ry < -hL) ry += c.L;
                double r2 = rx * rx + ry * ry;
                if (r2 >= rc_max2) continue;
                double sj = c.sig[j];
                double sij = 0.5 * (si + sj) * (1.0 - ETA * std::abs(si - sj));
                if (r2 < XC2 * sij * sij) {
                    if (r2 < 1e-12) return 1e30;
                    e += pair_e(r2, sij);
                }
            }
        }
    }
    return e;
}

inline double total_energy_sq(const Config &c, const CellList &cl) {
    double e = 0.0;
    for (int i = 0; i < c.N; ++i) e += local_energy_sq(c, cl, i, c.x[i], c.y[i], c.sig[i]);
    return 0.5 * e;
}

struct Forces {
    double E = 0.0, sxx = 0.0, syy = 0.0, sxy = 0.0;
    std::vector<double> fx, fy;
};

void compute_forces(const Config &c, const CellList &cl, Forces &F) {
    F.E = 0.0; F.sxx = 0.0; F.syy = 0.0; F.sxy = 0.0;
    F.fx.assign(c.N, 0.0); F.fy.assign(c.N, 0.0);
    bool is_sq = (std::abs(c.eps) < 1e-15 && std::abs(c.gam) < 1e-15);
    double hL = 0.5 * c.L;
    for (int iy = 0; iy < cl.ny; ++iy) {
        for (int ix = 0; ix < cl.nx; ++ix) {
            int cid1 = iy * cl.nx + ix;
            for (int i = cl.head[cid1]; i != -1; i = cl.next[i]) {
                double xi = c.x[i], yi = c.y[i], si = c.sig[i];
                for (int dy = -1; dy <= 1; ++dy) {
                    int jy = iy + dy;
                    if (jy < 0) jy += cl.ny; else if (jy >= cl.ny) jy -= cl.ny;
                    for (int dx = -1; dx <= 1; ++dx) {
                        int jx = ix + dx;
                        if (jx < 0) jx += cl.nx; else if (jx >= cl.nx) jx -= cl.nx;
                        int cid2 = jy * cl.nx + jx;
                        if (cid2 < cid1) continue;
                        for (int j = cl.head[cid2]; j != -1; j = cl.next[j]) {
                            if (cid2 == cid1 && j <= i) continue;
                            double rx = c.x[j] - xi, ry = c.y[j] - yi;
                            if (is_sq) {
                                if (rx > hL) rx -= c.L; else if (rx < -hL) rx += c.L;
                                if (ry > hL) ry -= c.L; else if (ry < -hL) ry += c.L;
                            } else c.min_image_frac(rx, ry, rx, ry);
                            double sj = c.sig[j];
                            double sij = 0.5 * (si + sj) * (1.0 - ETA * std::abs(si - sj));
                            double r2 = rx * rx + ry * ry;
                            if (r2 >= XC2 * sij * sij) continue;
                            double ep, vpor;
                            pair_ef(r2, sij, ep, vpor);
                            F.E += ep;
                            double ffx = vpor * rx, ffy = vpor * ry;
                            F.fx[i] += ffx; F.fy[i] += ffy;
                            F.fx[j] -= ffx; F.fy[j] -= ffy;
                            F.sxx += vpor * rx * rx;
                            F.syy += vpor * ry * ry;
                            F.sxy += vpor * rx * ry;
                        }
                    }
                }
            }
        }
    }
    double invV = 1.0 / (c.L * c.L);
    F.sxx *= invV; F.syy *= invV; F.sxy *= invV;
}

void init_random_liquid(Config &c, uint64_t seed) {
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> uni(0.0, 1.0);
    for (int i = 0; i < c.N; ++i) { c.sx[i] = uni(rng); c.sy[i] = uni(rng); }
    c.sync_cart();
    CellList cl; Forces F;
    cl.build(c);
    for (int step = 0; step < 300; ++step) {
        if (step % 10 == 0) cl.build(c);
        compute_forces(c, cl, F);
        double fmax = 0.0;
        for (int i = 0; i < c.N; ++i) fmax = std::max(fmax, std::hypot(F.fx[i], F.fy[i]));
        if (fmax < 50.0) break;
        double alpha = std::min(0.05 / fmax, 0.002);
        for (int i = 0; i < c.N; ++i) {
            double fn = std::hypot(F.fx[i], F.fy[i]);
            double cap = (fn > 100.0) ? (100.0 / fn) : 1.0;
            c.x[i] += alpha * cap * F.fx[i];
            c.y[i] += alpha * cap * F.fy[i];
            c.cart_to_frac(i);
        }
    }
    c.sync_cart();
}

void run_swap_mc(Config &c, double T, int sweeps, uint64_t seed, double swap_prob = 0.25,
                 double dmax_init = 0.18, double *disp_acc_out = nullptr, double *swap_acc_out = nullptr) {
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> uni(0.0, 1.0);
    std::uniform_int_distribution<int> pick(0, c.N - 1);
    double beta = 1.0 / T, dmax = dmax_init;
    CellList cl; cl.build(c);
    long long d_acc = 0, d_try = 0, s_acc = 0, s_try = 0;
    for (int sw = 0; sw < sweeps; ++sw) {
        long long sd_acc = 0, sd_try = 0;
        for (int m = 0; m < c.N; ++m) {
            if (uni(rng) < swap_prob) {
                int i = pick(rng), j = pick(rng);
                if (i == j) continue;
                double si = c.sig[i], sj = c.sig[j];
                if (std::abs(si - sj) > 0.25) continue;
                ++s_try;
                double eold = local_energy_sq(c, cl, i, c.x[i], c.y[i], si, j)
                            + local_energy_sq(c, cl, j, c.x[j], c.y[j], sj, i);
                double enew = local_energy_sq(c, cl, i, c.x[i], c.y[i], sj, j)
                            + local_energy_sq(c, cl, j, c.x[j], c.y[j], si, i);
                double de = enew - eold;
                if (de <= 0.0 || uni(rng) < std::exp(-beta * de)) {
                    c.sig[i] = sj; c.sig[j] = si;
                    ++s_acc;
                }
            } else {
                int i = pick(rng);
                ++d_try; ++sd_try;
                double ox = c.x[i], oy = c.y[i], osx = c.sx[i], osy = c.sy[i];
                double eold = local_energy_sq(c, cl, i, ox, oy, c.sig[i]);
                double nx = ox + (2.0 * uni(rng) - 1.0) * dmax;
                double ny = oy + (2.0 * uni(rng) - 1.0) * dmax;
                nx -= c.L * std::floor(nx * c.invL);
                ny -= c.L * std::floor(ny * c.invL);
                c.x[i] = nx; c.y[i] = ny;
                c.sx[i] = nx * c.invL; c.sy[i] = ny * c.invL;
                cl.move(i, c);
                double enew = local_energy_sq(c, cl, i, nx, ny, c.sig[i]);
                double de = enew - eold;
                if (de <= 0.0 || uni(rng) < std::exp(-beta * de)) {
                    ++d_acc; ++sd_acc;
                } else {
                    c.x[i] = ox; c.y[i] = oy; c.sx[i] = osx; c.sy[i] = osy;
                    cl.move(i, c);
                }
            }
        }
        if (sw < sweeps / 4 && (sw + 1) % 20 == 0 && sd_try > 0) {
            double acc = double(sd_acc) / double(sd_try);
            if (acc < 0.35) dmax *= 0.90;
            else if (acc > 0.50) dmax = std::min(0.45, dmax * 1.10);
        }
    }
    if (disp_acc_out) *disp_acc_out = d_try ? double(d_acc) / double(d_try) : 0.0;
    if (swap_acc_out) *swap_acc_out = s_try ? double(s_acc) / double(s_try) : 0.0;
}

double minimize_fire_lbfgs(Config &c, double ftol = 1e-12, bool relax_box = false,
                           int max_fire = 20000, int max_lbfgs = 5000, int *iters_out = nullptr) {
    CellList cl; Forces F;
    int dof = 2 * c.N + (relax_box ? 2 : 0);
    std::vector<double> vx(c.N, 0.0), vy(c.N, 0.0);
    double ve = 0.0, vg = 0.0;
    double dt = 0.02, dt_max = 0.15, dt_min = 1e-5;
    double alpha0 = 0.25, alpha = alpha0;
    int np = 0, nn = 0;
    double box_mass = std::sqrt(double(c.N));

    cl.build(c);
    std::vector<double> refx = c.x, refy = c.y;
    double eps_ref = c.eps, gam_ref = c.gam;
    auto need_rebuild = [&]() {
        double m2 = 0.0;
        for (int i = 0; i < c.N; ++i) {
            double dx = c.x[i] - refx[i], dy = c.y[i] - refy[i];
            double d2 = dx * dx + dy * dy;
            if (d2 > m2) m2 = d2;
        }
        return m2 > 0.04;
    };

    double frms = 1e30;
    int total_it = 0;
    double V = c.L * c.L;
    for (int it = 0; it < max_fire; ++it) {
        ++total_it;
        if (it % 25 == 0 || need_rebuild() || (relax_box && (std::abs(c.eps - eps_ref) > 0.02 || std::abs(c.gam - gam_ref) > 0.02))) {
            cl.build(c); refx = c.x; refy = c.y; eps_ref = c.eps; gam_ref = c.gam;
        }
        compute_forces(c, cl, F);
        double fe = relax_box ? (-V * (F.sxx - F.syy) / box_mass) : 0.0;
        double fg = relax_box ? (-V * F.sxy * std::exp(2.0 * c.eps) / box_mass) : 0.0;
        double f2 = fe * fe + fg * fg, P = fe * ve + fg * vg, v2 = ve * ve + vg * vg;
        for (int i = 0; i < c.N; ++i) {
            f2 += F.fx[i] * F.fx[i] + F.fy[i] * F.fy[i];
            P  += F.fx[i] * vx[i]   + F.fy[i] * vy[i];
            v2 += vx[i] * vx[i]     + vy[i] * vy[i];
        }
        frms = std::sqrt(f2 / dof);
        if (frms < ftol) { if (iters_out) *iters_out = total_it; return frms; }
        if (frms < 1e-2 && it > 60) break; // hand off to L-BFGS (quadratically fast!)
        if (it >= 900 && frms < 1.0) break;

        if (P > 0.0) {
            ++np; nn = 0;
            if (np > 5) { dt = std::min(dt * 1.1, dt_max); alpha *= 0.99; }
        } else {
            np = 0; ++nn;
            dt = std::max(dt * 0.5, dt_min); alpha = alpha0;
            for (int i = 0; i < c.N; ++i) {
                c.x[i] -= 0.5 * dt * vx[i]; c.y[i] -= 0.5 * dt * vy[i];
                c.cart_to_frac(i); vx[i] = 0.0; vy[i] = 0.0;
            }
            if (relax_box) {
                c.eps -= 0.5 * dt * ve / box_mass; c.gam -= 0.5 * dt * vg / box_mass;
                c.update_box(); c.sync_cart(); ve = 0.0; vg = 0.0;
            }
            if (nn > 30 && frms < 1e-5) break;
            continue;
        }
        double fn = std::sqrt(f2), vn = std::sqrt(v2);
        double c1 = 1.0 - alpha, c2 = (fn > 0.0) ? alpha * vn / fn : 0.0;
        for (int i = 0; i < c.N; ++i) {
            vx[i] = c1 * vx[i] + c2 * F.fx[i] + dt * F.fx[i];
            vy[i] = c1 * vy[i] + c2 * F.fy[i] + dt * F.fy[i];
            c.x[i] += dt * vx[i]; c.y[i] += dt * vy[i];
            c.cart_to_frac(i);
        }
        if (relax_box) {
            ve = c1 * ve + c2 * fe + dt * fe;
            vg = c1 * vg + c2 * fg + dt * fg;
            c.eps += dt * ve / box_mass; c.gam += dt * vg / box_mass;
            c.update_box(); c.sync_cart();
        }
    }

    if (frms >= ftol && max_lbfgs > 0) {
        const int M = 12;
        int nvar = 2 * c.N + (relax_box ? 2 : 0);
        std::vector<std::vector<double>> s_hist, y_hist;
        std::vector<double> rho_hist;
        double inv_scale = 1.0 / c.L;

        auto eval_s = [&](const std::vector<double> &us, double &Ev, std::vector<double> &gs) {
            for (int i = 0; i < c.N; ++i) {
                double a = us[2 * i] * inv_scale, b = us[2 * i + 1] * inv_scale;
                c.sx[i] = a - std::floor(a);
                c.sy[i] = b - std::floor(b);
            }
            if (relax_box) { c.eps = us[2 * c.N] / box_mass; c.gam = us[2 * c.N + 1] / box_mass; c.update_box(); }
            c.sync_cart();
            compute_forces(c, cl, F);
            Ev = F.E;
            gs.resize(nvar);
            for (int i = 0; i < c.N; ++i) {
                double gx = -F.fx[i], gy = -F.fy[i];
                gs[2 * i]     = (c.h00 * gx) * inv_scale;
                gs[2 * i + 1] = (c.h01 * gx + c.h11 * gy) * inv_scale;
            }
            if (relax_box) {
                gs[2 * c.N]     = (V * (F.sxx - F.syy)) / box_mass;
                gs[2 * c.N + 1] = (V * F.sxy * std::exp(2.0 * c.eps)) / box_mass;
            }
        };

        auto cart_frms = [&]() {
            double f2 = 0.0;
            for (int i = 0; i < c.N; ++i) f2 += F.fx[i] * F.fx[i] + F.fy[i] * F.fy[i];
            if (relax_box) {
                double fe = V * (F.sxx - F.syy) / box_mass;
                double fg = V * F.sxy * std::exp(2.0 * c.eps) / box_mass;
                f2 += fe * fe + fg * fg;
            }
            return std::sqrt(f2 / dof);
        };

        std::vector<double> u(nvar), g(nvar), u_new(nvar), g_new(nvar), d(nvar), q(nvar), r(nvar);
        for (int i = 0; i < c.N; ++i) { u[2 * i] = c.sx[i] * c.L; u[2 * i + 1] = c.sy[i] * c.L; }
        if (relax_box) { u[2 * c.N] = c.eps * box_mass; u[2 * c.N + 1] = c.gam * box_mass; }
        cl.build(c);
        double E = 0.0;
        eval_s(u, E, g);

        for (int it = 0; it < max_lbfgs; ++it) {
            ++total_it;
            frms = cart_frms();
            if (frms < ftol) break;
            if (it > 0 && it % 80 == 0) { cl.build(c); eval_s(u, E, g); }
            int mcur = int(s_hist.size());
            q = g;
            std::vector<double> a(mcur);
            for (int k = mcur - 1; k >= 0; --k) {
                double dot = 0.0;
                for (int i = 0; i < nvar; ++i) dot += s_hist[k][i] * q[i];
                a[k] = rho_hist[k] * dot;
                for (int i = 0; i < nvar; ++i) q[i] -= a[k] * y_hist[k][i];
            }
            double gamma = 1.0;
            if (mcur > 0) {
                double sy_v = 0.0, yy_v = 0.0;
                for (int i = 0; i < nvar; ++i) { sy_v += s_hist.back()[i] * y_hist.back()[i]; yy_v += y_hist.back()[i] * y_hist.back()[i]; }
                if (yy_v > 0.0) gamma = sy_v / yy_v;
            } else {
                double gn = 0.0; for (double v : g) gn += v * v;
                gamma = (gn > 0.0) ? std::min(1.0 / std::sqrt(gn), 0.05) : 0.01;
            }
            for (int i = 0; i < nvar; ++i) r[i] = gamma * q[i];
            for (int k = 0; k < mcur; ++k) {
                double dot = 0.0;
                for (int i = 0; i < nvar; ++i) dot += y_hist[k][i] * r[i];
                double b = rho_hist[k] * dot;
                for (int i = 0; i < nvar; ++i) r[i] += s_hist[k][i] * (a[k] - b);
            }
            double dg = 0.0;
            for (int i = 0; i < nvar; ++i) { d[i] = -r[i]; dg += d[i] * g[i]; }
            if (dg >= 0.0) {
                s_hist.clear(); y_hist.clear(); rho_hist.clear();
                dg = 0.0;
                for (int i = 0; i < nvar; ++i) { d[i] = -g[i]; dg += d[i] * g[i]; }
                double step0 = std::min(0.01 / std::sqrt(-dg + 1e-30), 1e-3);
                for (int i = 0; i < nvar; ++i) d[i] *= step0;
                dg *= step0;
            }
            double step = 1.0, E_new = E;
            bool ok = false;
            double gn_old = 0.0; for (int i = 0; i < nvar; ++i) gn_old += g[i] * g[i];
            for (int ls = 0; ls < 30; ++ls) {
                for (int i = 0; i < nvar; ++i) u_new[i] = u[i] + step * d[i];
                eval_s(u_new, E_new, g_new);
                if (E_new <= E + 1e-4 * step * dg) { ok = true; break; }
                if (E_new <= E + 1e-13 * std::max(1.0, std::abs(E))) {
                    double gn_new = 0.0; for (int i = 0; i < nvar; ++i) gn_new += g_new[i] * g_new[i];
                    if (gn_new < gn_old) { ok = true; break; }
                }
                step *= 0.5;
            }
            if (!ok) {
                if (s_hist.empty()) break;
                s_hist.clear(); y_hist.clear(); rho_hist.clear();
                eval_s(u, E, g);
                continue;
            }
            std::vector<double> sk(nvar), yk(nvar);
            double sy_v = 0.0;
            for (int i = 0; i < nvar; ++i) { sk[i] = u_new[i] - u[i]; yk[i] = g_new[i] - g[i]; sy_v += sk[i] * yk[i]; }
            u.swap(u_new); g.swap(g_new); E = E_new;
            if (sy_v > 1e-30) {
                if (int(s_hist.size()) == M) { s_hist.erase(s_hist.begin()); y_hist.erase(y_hist.begin()); rho_hist.erase(rho_hist.begin()); }
                s_hist.push_back(std::move(sk)); y_hist.push_back(std::move(yk)); rho_hist.push_back(1.0 / sy_v);
            }
        }
        for (int i = 0; i < c.N; ++i) { c.sx[i] = u[2 * i] * inv_scale; c.sy[i] = u[2 * i + 1] * inv_scale; }
        if (relax_box) { c.eps = u[2 * c.N] / box_mass; c.gam = u[2 * c.N + 1] / box_mass; c.update_box(); }
        c.sync_cart();
        cl.build(c);
        compute_forces(c, cl, F);
        frms = cart_frms();
    }
    if (iters_out) *iters_out = total_it;
    return frms;
}

double compute_psi6(const Config &c) {
    CellList cl; cl.build(c);
    bool is_sq = (std::abs(c.eps) < 1e-15 && std::abs(c.gam) < 1e-15);
    double hL = 0.5 * c.L;
    std::vector<double> re(c.N, 0.0), im(c.N, 0.0);
    std::vector<int> cnt(c.N, 0);
    for (int iy = 0; iy < cl.ny; ++iy) {
        for (int ix = 0; ix < cl.nx; ++ix) {
            int cid1 = iy * cl.nx + ix;
            for (int i = cl.head[cid1]; i != -1; i = cl.next[i]) {
                for (int dy = -1; dy <= 1; ++dy) {
                    int jy = (iy + dy + cl.ny) % cl.ny;
                    for (int dx = -1; dx <= 1; ++dx) {
                        int jx = (ix + dx + cl.nx) % cl.nx;
                        int cid2 = jy * cl.nx + jx;
                        if (cid2 < cid1) continue;
                        for (int j = cl.head[cid2]; j != -1; j = cl.next[j]) {
                            if (cid2 == cid1 && j <= i) continue;
                            double rx = c.x[j] - c.x[i], ry = c.y[j] - c.y[i];
                            if (is_sq) {
                                if (rx > hL) rx -= c.L; else if (rx < -hL) rx += c.L;
                                if (ry > hL) ry -= c.L; else if (ry < -hL) ry += c.L;
                            } else c.min_image_frac(rx, ry, rx, ry);
                            double sij = c.sigma_ij(i, j);
                            if (rx * rx + ry * ry >= XC2 * sij * sij) continue;
                            double ang = std::atan2(ry, rx);
                            double cs = std::cos(6.0 * ang), sn = std::sin(6.0 * ang);
                            re[i] += cs; im[i] += sn; cnt[i]++;
                            re[j] += cs; im[j] += sn; cnt[j]++;
                        }
                    }
                }
            }
        }
    }
    double sr = 0.0, si = 0.0;
    for (int i = 0; i < c.N; ++i) if (cnt[i] > 0) { sr += re[i] / cnt[i]; si += im[i] / cnt[i]; }
    return std::hypot(sr, si) / c.N;
}

void export_state(const Config &c, const std::string &path) {
    CellList cl; cl.build(c);
    bool is_sq = (std::abs(c.eps) < 1e-15 && std::abs(c.gam) < 1e-15);
    double hL = 0.5 * c.L;
    std::vector<int32_t> bi, bj;
    std::vector<double> brx, bry, bvp, bvpp;
    bi.reserve(c.N * 4); bj.reserve(c.N * 4);
    brx.reserve(c.N * 4); bry.reserve(c.N * 4);
    bvp.reserve(c.N * 4); bvpp.reserve(c.N * 4);
    double E = 0.0, sxx = 0.0, syy = 0.0, sxy = 0.0;
    double Cxxxx = 0, Cyyyy = 0, Cxxyy = 0, Cxyxy = 0, Cxxxy = 0, Cyyxy = 0;
    std::vector<double> fx(c.N, 0.0), fy(c.N, 0.0);
    for (int iy = 0; iy < cl.ny; ++iy) {
        for (int ix = 0; ix < cl.nx; ++ix) {
            int cid1 = iy * cl.nx + ix;
            for (int i = cl.head[cid1]; i != -1; i = cl.next[i]) {
                double xi = c.x[i], yi = c.y[i], si = c.sig[i];
                for (int dy = -1; dy <= 1; ++dy) {
                    int jy = (iy + dy + cl.ny) % cl.ny;
                    for (int dx = -1; dx <= 1; ++dx) {
                        int jx = (ix + dx + cl.nx) % cl.nx;
                        int cid2 = jy * cl.nx + jx;
                        if (cid2 < cid1) continue;
                        for (int j = cl.head[cid2]; j != -1; j = cl.next[j]) {
                            if (cid2 == cid1 && j <= i) continue;
                            double rx = c.x[j] - xi, ry = c.y[j] - yi;
                            if (is_sq) {
                                if (rx > hL) rx -= c.L; else if (rx < -hL) rx += c.L;
                                if (ry > hL) ry -= c.L; else if (ry < -hL) ry += c.L;
                            } else c.min_image_frac(rx, ry, rx, ry);
                            double sj = c.sig[j];
                            double sij = 0.5 * (si + sj) * (1.0 - ETA * std::abs(si - sj));
                            double r2 = rx * rx + ry * ry;
                            if (r2 >= XC2 * sij * sij) continue;
                            double ep, vpor, vpp;
                            pair_efh(r2, sij, ep, vpor, vpp);
                            E += ep;
                            fx[i] += vpor * rx; fy[i] += vpor * ry;
                            fx[j] -= vpor * rx; fy[j] -= vpor * ry;
                            sxx += vpor * rx * rx; syy += vpor * ry * ry; sxy += vpor * rx * ry;
                            double ir2 = 1.0 / r2, g = vpp - vpor;
                            Cxxxx += g * rx * rx * rx * rx * ir2;
                            Cyyyy += g * ry * ry * ry * ry * ir2;
                            Cxxyy += g * rx * rx * ry * ry * ir2;
                            Cxyxy += g * rx * rx * ry * ry * ir2;
                            Cxxxy += g * rx * rx * rx * ry * ir2;
                            Cyyxy += g * rx * ry * ry * ry * ir2;
                            bi.push_back(i); bj.push_back(j);
                            brx.push_back(rx); bry.push_back(ry);
                            bvp.push_back(vpor); bvpp.push_back(vpp);
                        }
                    }
                }
            }
        }
    }
    double V = c.L * c.L, invV = 1.0 / V;
    sxx *= invV; syy *= invV; sxy *= invV;
    double p = -0.5 * (sxx + syy);
    double born[6] = {Cxxxx*invV, Cyyyy*invV, Cxxyy*invV, Cxyxy*invV, Cxxxy*invV, Cyyxy*invV};
    double psi6 = compute_psi6(c);
    double f2 = 0.0;
    for (int i = 0; i < c.N; ++i) f2 += fx[i] * fx[i] + fy[i] * fy[i];
    double frms_check = std::sqrt(f2 / (2.0 * c.N));

    FILE *fp = std::fopen(path.c_str(), "wb");
    if (!fp) { std::cerr << "Cannot write " << path << "\n"; std::exit(1); }
    int32_t magic = 0x3244474C, N32 = c.N, Nb = int32_t(bi.size());
    std::fwrite(&magic, 4, 1, fp);
    std::fwrite(&N32, 4, 1, fp);
    std::fwrite(&Nb, 4, 1, fp);
    double hdr[10] = {c.L, c.eps, c.gam, E, p, sxx, syy, sxy, frms_check, psi6};
    std::fwrite(hdr, 8, 10, fp);
    std::fwrite(born, 8, 6, fp);
    std::fwrite(c.x.data(), 8, c.N, fp);
    std::fwrite(c.y.data(), 8, c.N, fp);
    std::fwrite(c.sig.data(), 8, c.N, fp);
    std::fwrite(bi.data(), 4, Nb, fp);
    std::fwrite(bj.data(), 4, Nb, fp);
    std::fwrite(brx.data(), 8, Nb, fp);
    std::fwrite(bry.data(), 8, Nb, fp);
    std::fwrite(bvp.data(), 8, Nb, fp);
    std::fwrite(bvpp.data(), 8, Nb, fp);
    std::fclose(fp);
}

Config load_state(const std::string &path) {
    FILE *fp = std::fopen(path.c_str(), "rb");
    if (!fp) { std::cerr << "Cannot read " << path << "\n"; std::exit(1); }
    int32_t magic = 0, N32 = 0, Nb = 0;
    size_t r = 0;
    r += std::fread(&magic, 4, 1, fp);
    r += std::fread(&N32, 4, 1, fp);
    r += std::fread(&Nb, 4, 1, fp);
    if (magic != 0x3244474C) { std::cerr << "Bad magic in " << path << "\n"; std::exit(1); }
    double hdr[10], born[6];
    r += std::fread(hdr, 8, 10, fp);
    r += std::fread(born, 8, 6, fp);
    Config c;
    c.N = N32; c.L = hdr[0]; c.invL = 1.0 / c.L; c.rho = double(c.N) / (c.L * c.L);
    c.eps = hdr[1]; c.gam = hdr[2]; c.update_box();
    c.x.resize(c.N); c.y.resize(c.N); c.sig.resize(c.N); c.sx.resize(c.N); c.sy.resize(c.N);
    r += std::fread(c.x.data(), 8, c.N, fp);
    r += std::fread(c.y.data(), 8, c.N, fp);
    r += std::fread(c.sig.data(), 8, c.N, fp);
    for (int i = 0; i < c.N; ++i) c.cart_to_frac(i);
    std::fclose(fp);
    (void)r;
    return c;
}

void measure_dispersion(const Config &c, const std::vector<int> &n_list, double dt, int nsteps, int stride, const std::string &out_path) {
    CellList cl; cl.build(c);
    bool is_sq = (std::abs(c.eps) < 1e-15 && std::abs(c.gam) < 1e-15);
    double hL = 0.5 * c.L;
    std::vector<int> bi, bj;
    std::vector<double> cxx, cxy, cyy;
    for (int iy = 0; iy < cl.ny; ++iy) {
        for (int ix = 0; ix < cl.nx; ++ix) {
            int cid1 = iy * cl.nx + ix;
            for (int i = cl.head[cid1]; i != -1; i = cl.next[i]) {
                for (int dy = -1; dy <= 1; ++dy) {
                    int jy = (iy + dy + cl.ny) % cl.ny;
                    for (int dx = -1; dx <= 1; ++dx) {
                        int jx = (ix + dx + cl.nx) % cl.nx;
                        int cid2 = jy * cl.nx + jx;
                        if (cid2 < cid1) continue;
                        for (int j = cl.head[cid2]; j != -1; j = cl.next[j]) {
                            if (cid2 == cid1 && j <= i) continue;
                            double rx = c.x[j] - c.x[i], ry = c.y[j] - c.y[i];
                            if (is_sq) {
                                if (rx > hL) rx -= c.L; else if (rx < -hL) rx += c.L;
                                if (ry > hL) ry -= c.L; else if (ry < -hL) ry += c.L;
                            } else c.min_image_frac(rx, ry, rx, ry);
                            double sij = c.sigma_ij(i, j);
                            double r2 = rx * rx + ry * ry;
                            if (r2 >= XC2 * sij * sij) continue;
                            double ep, vpor, vpp;
                            pair_efh(r2, sij, ep, vpor, vpp);
                            double ir2 = 1.0 / r2, g = vpp - vpor;
                            bi.push_back(i); bj.push_back(j);
                            cxx.push_back(g * rx * rx * ir2 + vpor);
                            cxy.push_back(g * rx * ry * ir2);
                            cyy.push_back(g * ry * ry * ir2 + vpor);
                        }
                    }
                }
            }
        }
    }
    int Nb = int(bi.size()), nrec = nsteps / stride;
    std::vector<double> ux(c.N), uy(c.N), vx(c.N), vy(c.N), ax(c.N), ay(c.N), u0x(c.N), u0y(c.N);
    auto calc_acc = [&]() {
        std::fill(ax.begin(), ax.end(), 0.0);
        std::fill(ay.begin(), ay.end(), 0.0);
        for (int b = 0; b < Nb; ++b) {
            int i = bi[b], j = bj[b];
            double dux = ux[j] - ux[i], duy = uy[j] - uy[i];
            double fx = cxx[b] * dux + cxy[b] * duy;
            double fy = cxy[b] * dux + cyy[b] * duy;
            ax[i] += fx; ay[i] += fy;
            ax[j] -= fx; ay[j] -= fy;
        }
    };
    FILE *fp = std::fopen(out_path.c_str(), "w");
    for (int kn : n_list) {
        double k = 2.0 * PI * kn / c.L;
        for (int pol = 0; pol < 2; ++pol) {
            std::vector<double> Cavg(nrec, 0.0);
            for (int dir = 0; dir < 2; ++dir) {
                double norm = 0.0;
                for (int i = 0; i < c.N; ++i) {
                    double cs = std::cos(k * (dir == 0 ? c.x[i] : c.y[i]));
                    double ex = (pol == 0) ? (dir == 1 ? cs : 0.0) : (dir == 0 ? cs : 0.0);
                    double ey = (pol == 0) ? (dir == 0 ? cs : 0.0) : (dir == 1 ? cs : 0.0);
                    u0x[i] = ex; u0y[i] = ey; norm += ex * ex + ey * ey;
                }
                double invn = 1.0 / std::sqrt(norm);
                for (int i = 0; i < c.N; ++i) {
                    u0x[i] *= invn; u0y[i] *= invn;
                    ux[i] = u0x[i]; uy[i] = u0y[i]; vx[i] = 0.0; vy[i] = 0.0;
                }
                calc_acc();
                for (int s = 0; s < nsteps; ++s) {
                    if (s % stride == 0) {
                        double dot = 0.0;
                        for (int i = 0; i < c.N; ++i) dot += u0x[i] * ux[i] + u0y[i] * uy[i];
                        Cavg[s / stride] += 0.5 * dot;
                    }
                    for (int i = 0; i < c.N; ++i) {
                        vx[i] += 0.5 * dt * ax[i]; vy[i] += 0.5 * dt * ay[i];
                        ux[i] += dt * vx[i]; uy[i] += dt * vy[i];
                    }
                    calc_acc();
                    for (int i = 0; i < c.N; ++i) { vx[i] += 0.5 * dt * ax[i]; vy[i] += 0.5 * dt * ay[i]; }
                }
            }
            fprintf(fp, "META %d %.10g %d %.10g %d %d\n", kn, k, pol, dt, stride, nrec);
            for (int r = 0; r < nrec; ++r) fprintf(fp, "%.8g%c", Cavg[r], (r + 1 == nrec) ? '\n' : ' ');
        }
    }
    std::fclose(fp);
}

int main(int argc, char **argv) {
    if (argc < 2) {
        std::cerr << "Usage: glass2d pilot|batch|remin|disp ...\n";
        return 1;
    }
    std::string mode = argv[1];
    if (mode == "pilot") {
        int N = std::atoi(argv[2]);
        double rho = std::atof(argv[3]);
        double Tp = std::atof(argv[4]);
        int sweeps = std::atoi(argv[5]);
        uint64_t seed = std::strtoull(argv[6], nullptr, 10);
        Config c;
        c.init_box(N, rho);
        c.init_diameters(std::min(N, 1000), seed * 1009ULL + 7ULL);
        init_random_liquid(c, seed);
        double dacc = 0, sacc = 0;
        if (Tp < 0.12) {
            run_swap_mc(c, 0.40, std::max(200, sweeps / 10), seed + 1, 0.25);
            run_swap_mc(c, 0.18, std::max(400, sweeps / 5),  seed + 2, 0.25);
            run_swap_mc(c, Tp,   sweeps, seed + 3, 0.25, 0.15, &dacc, &sacc);
        } else {
            run_swap_mc(c, std::max(Tp, 0.4), 200, seed + 1, 0.25);
            run_swap_mc(c, Tp, sweeps, seed + 2, 0.25, 0.18, &dacc, &sacc);
        }
        CellList cl; cl.build(c);
        double e_liq = total_energy_sq(c, cl) / N;
        int iters = 0;
        double frms = minimize_fire_lbfgs(c, 1e-12, false, 1500, 4000, &iters);
        cl.build(c); Forces F; compute_forces(c, cl, F);
        double p = -0.5 * (F.sxx + F.syy);
        double psi6 = compute_psi6(c);
        std::printf("N=%d rho=%.3f Tp=%.4f sw=%d dacc=%.3f sacc=%.3f e_liq=%.6f e_IS=%.8f p=%.6f sxy=%.3e psi6=%.4f frms=%.3e it=%d\n",
                    N, rho, Tp, sweeps, dacc, sacc, e_liq, F.E / N, p, F.sxy, psi6, frms, iters);
        if (argc > 7) export_state(c, argv[7]);
        return 0;
    }
    if (mode == "batch") {
        int N = std::atoi(argv[2]);
        double rho = std::atof(argv[3]);
        double Tp = std::atof(argv[4]);
        int sweeps = std::atoi(argv[5]);
        int nsamples = std::atoi(argv[6]);
        uint64_t seed_base = std::strtoull(argv[7], nullptr, 10);
        double ftol = std::atof(argv[8]);
        bool relax_box = (std::atoi(argv[9]) != 0);
        std::string prefix = argv[10];
        int Nd = (argc > 11) ? std::atoi(argv[11]) : 1000;
        int disp_count = (argc > 12) ? std::atoi(argv[12]) : 0;

        double max_frms = 0.0;
        #pragma omp parallel for schedule(dynamic, 1) reduction(max:max_frms)
        for (int s = 0; s < nsamples; ++s) {
            uint64_t seed = seed_base + uint64_t(s) * 7919ULL + 13ULL;
            Config c;
            c.init_box(N, rho);
            c.init_diameters(Nd, seed * 1009ULL + 7ULL);
            init_random_liquid(c, seed);
            if (Tp < 0.11) {
                run_swap_mc(c, 0.40, std::max(200, sweeps / 10), seed + 1, 0.25);
                run_swap_mc(c, 0.16, std::max(400, sweeps / 5),  seed + 2, 0.25);
                run_swap_mc(c, Tp,   sweeps,                      seed + 3, 0.25, 0.12);
            } else if (Tp < 0.25) {
                run_swap_mc(c, 0.50, std::max(150, sweeps / 8),  seed + 1, 0.25);
                run_swap_mc(c, Tp,   sweeps,                      seed + 2, 0.25, 0.16);
            } else {
                run_swap_mc(c, Tp,   sweeps,                      seed + 1, 0.20, 0.22);
            }
            int iters = 0;
            double frms = minimize_fire_lbfgs(c, ftol, relax_box, 1000, 12000, &iters);
            if (frms > max_frms) max_frms = frms;
            char buf[512];
            std::snprintf(buf, sizeof(buf), "%s_s%04d.bin", prefix.c_str(), s);
            export_state(c, buf);
            if (s < disp_count) {
                std::vector<int> ns;
                int kmax = std::min(30, std::max(8, int(c.L / 2.2)));
                for (int kn = 1; kn <= kmax; ++kn) ns.push_back(kn);
                char dbuf[512];
                std::snprintf(dbuf, sizeof(dbuf), "%s_s%04d_disp.txt", prefix.c_str(), s);
                measure_dispersion(c, ns, 0.04, 2400, 3, dbuf);
            }
        }
        std::printf("[batch done] %s N=%d Tp=%.4f n=%d ftol=%.1e relax=%d max_frms=%.2e\n", prefix.c_str(), N, Tp, nsamples, ftol, int(relax_box), max_frms);
        return 0;
    }
    if (mode == "remin") {
        std::string in_bin = argv[2];
        double ftol = std::atof(argv[3]);
        bool relax_box = (std::atoi(argv[4]) != 0);
        std::string out_bin = argv[5];
        Config c = load_state(in_bin);
        int iters = 0;
        double frms = minimize_fire_lbfgs(c, ftol, relax_box, 1000, 12000, &iters);
        export_state(c, out_bin);
        std::printf("[remin] %s -> %s frms=%.3e eps=%.5f gam=%.5f it=%d\n",
                    in_bin.c_str(), out_bin.c_str(), frms, c.eps, c.gam, iters);
        return 0;
    }
    if (mode == "disp") {
        std::string in_bin = argv[2];
        double dt = std::atof(argv[3]);
        int nsteps = std::atoi(argv[4]);
        int stride = std::atoi(argv[5]);
        std::string nstr = argv[6];
        std::string out_txt = argv[7];
        std::vector<int> ns;
        std::stringstream ss(nstr);
        std::string tok;
        while (std::getline(ss, tok, ',')) ns.push_back(std::atoi(tok.c_str()));
        Config c = load_state(in_bin);
        measure_dispersion(c, ns, dt, nsteps, stride, out_txt);
        return 0;
    }
    return 1;
}
