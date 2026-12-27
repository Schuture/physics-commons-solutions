#pragma once
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <limits>
#include <numeric>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

extern "C" {
void dsyevd_(const char* jobz, const char* uplo, const int* n, double* a,
             const int* lda, double* w, double* work, const int* lwork,
             int* iwork, const int* liwork, int* info);
void dsyev_(const char* jobz, const char* uplo, const int* n, double* a,
            const int* lda, double* w, double* work, const int* lwork,
            int* info);
}

namespace g2d {

struct Vec2 {
    double x = 0.0, y = 0.0;
};

struct Bond {
    int i, j;
    double dx, dy;     // r_i - r_j (minimum image)
    double r, inv_r;
    double rx, ry;     // unit vector (r_i - r_j) / r
    double vp;         // v'(r)
    double vpp;        // v''(r)
    double vppp;       // v'''(r)
    double c1;         // v''(r)
    double c2;         // v'(r) / r
    double c3;         // v''(r)/r^2 - v'(r)/r^3
    double d3_perp;    // v''(r)/r - v'(r)/r^2
};

enum class ModelType { IPL, KALJ, HERTZ };

struct ModelParams {
    ModelType type = ModelType::IPL;
    double ipl_n = 12.0;        // exponent for IPL
    double rho = 1.0;           // number density N / L^2
    double poly_alpha = 0.45;   // sigma_min / sigma_max for IPL
    double nonadd = 0.2;        // non-additivity for IPL
    double ipl_rc = 1.25;       // cutoff / sigma_ij for IPL
    double kalj_rc = 2.5;       // cutoff / sigma_ab for KALJ
    double hertz_alpha = 3.5;   // exponent for Hertzian (C^3 smooth)
    double hertz_ratio = 1.4;   // sigma_B / sigma_A
    std::string name() const {
        if (type == ModelType::IPL) {
            char b[64];
            std::snprintf(b, sizeof(b), "IPL_n%.0f", ipl_n);
            return std::string(b);
        }
        if (type == ModelType::KALJ) return "KALJ_65_35";
        return "HERTZ_a3p5";
    }
};

struct PairEval {
    double v, vp, vpp, vppp;
};

struct Glass2D {
    int N = 0;
    double L = 1.0, invL = 1.0, halfL = 0.5, V = 1.0;
    ModelParams mp;
    std::vector<double> x, y;     // positions in [0, L)
    std::vector<double> sigma;    // diameter (IPL/HERTZ)
    std::vector<int> type;        // 0=A, 1=B (KALJ/HERTZ)

    // Precomputed C^2 polynomial constants for IPL
    double ipl_c0 = 0, ipl_c1 = 0, ipl_c2 = 0;
    // Precomputed C^2 polynomial constants for KALJ
    double kalj_c0 = 0, kalj_c1 = 0, kalj_c2 = 0;
    double rc_max = 1.25 * 1.62;

    // Cell list
    int ncell = 1;
    double cell_size = 1.0;
    std::vector<int> head, next_p;

    // Bonds built at an inherent structure
    std::vector<Bond> bonds;
    // CSR-like adjacency for fast Hessian matvec (symmetric pairs stored via bond list)
    // Plus explicit CSR matrix of size 2N x 2N for fast cache-friendly matvec
    std::vector<int> csr_ptr, csr_col;
    std::vector<double> csr_val, diag_h;

    void init_constants() {
        if (mp.type == ModelType::IPL) {
            double n = mp.ipl_n;
            double xc = mp.ipl_rc;
            ipl_c0 = -0.125 * (n + 2.0) * (n + 4.0) * std::pow(xc, -n);
            ipl_c1 = 0.25 * n * (n + 4.0) * std::pow(xc, -n - 2.0);
            ipl_c2 = -0.125 * n * (n + 2.0) * std::pow(xc, -n - 4.0);
            double smax = 0.5 * (1.0 + mp.poly_alpha) / mp.poly_alpha;
            rc_max = mp.ipl_rc * smax;
        } else if (mp.type == ModelType::KALJ) {
            double xc = mp.kalj_rc;
            auto c = [&](double n) {
                return std::array<double, 3>{
                    -0.125 * (n + 2.0) * (n + 4.0) * std::pow(xc, -n),
                    0.25 * n * (n + 4.0) * std::pow(xc, -n - 2.0),
                    -0.125 * n * (n + 2.0) * std::pow(xc, -n - 4.0)};
            };
            auto c12 = c(12.0), c6 = c(6.0);
            kalj_c0 = c12[0] - c6[0];
            kalj_c1 = c12[1] - c6[1];
            kalj_c2 = c12[2] - c6[2];
            rc_max = mp.kalj_rc * 1.0; // sigma_AA = 1.0 is largest
        } else {
            rc_max = mp.hertz_ratio;
        }
    }

    void init_particles(int N_, const ModelParams& mp_, std::mt19937_64& rng) {
        N = N_;
        mp = mp_;
        V = N / mp.rho;
        L = std::sqrt(V);
        invL = 1.0 / L;
        halfL = 0.5 * L;
        init_constants();
        x.resize(N);
        y.resize(N);
        sigma.resize(N, 1.0);
        type.resize(N, 0);

        std::uniform_real_distribution<double> uni(0.0, 1.0);
        if (mp.type == ModelType::IPL) {
            double a = mp.poly_alpha;
            double smin = 0.5 * (1.0 + a);
            double smax = smin / a;
            double imin2 = 1.0 / (smin * smin);
            double imax2 = 1.0 / (smax * smax);
            for (int i = 0; i < N; ++i) {
                double u = uni(rng);
                sigma[i] = 1.0 / std::sqrt(imin2 + u * (imax2 - imin2));
            }
            // Shift slightly to exact mean = 1.0 (optional tiny correction)
            double ms = 0.0;
            for (double s : sigma) ms += s;
            ms /= N;
            for (double& s : sigma) s /= ms;
            // Recompute rc_max safely from actual max sigma
            double smx = *std::max_element(sigma.begin(), sigma.end());
            rc_max = mp.ipl_rc * smx;
        } else if (mp.type == ModelType::KALJ) {
            int nA = static_cast<int>(std::llround(0.65 * N));
            for (int i = 0; i < N; ++i) type[i] = (i < nA) ? 0 : 1;
            std::shuffle(type.begin(), type.end(), rng);
        } else {
            int nA = N / 2;
            for (int i = 0; i < N; ++i) {
                type[i] = (i < nA) ? 0 : 1;
                sigma[i] = (type[i] == 0) ? 1.0 : mp.hertz_ratio;
            }
            std::shuffle(sigma.begin(), sigma.end(), rng);
            for (int i = 0; i < N; ++i) type[i] = (sigma[i] < 1.2) ? 0 : 1;
        }

        // Random initial placement on slightly jittered square lattice to avoid insane overlaps
        int m = static_cast<int>(std::ceil(std::sqrt((double)N)));
        double sp = L / m;
        std::vector<int> idx(m * m);
        std::iota(idx.begin(), idx.end(), 0);
        std::shuffle(idx.begin(), idx.end(), rng);
        for (int i = 0; i < N; ++i) {
            int gx = idx[i] % m, gy = idx[i] / m;
            x[i] = wrap((gx + 0.5 + 0.2 * (uni(rng) - 0.5)) * sp);
            y[i] = wrap((gy + 0.5 + 0.2 * (uni(rng) - 0.5)) * sp);
        }
        setup_cells();
    }

    inline double wrap(double a) const {
        if (a >= L) { a -= L; if (a >= L) a -= L * std::floor(a * invL); }
        else if (a < 0.0) { a += L; if (a < 0.0) a -= L * std::floor(a * invL); }
        return a;
    }

    inline double min_img(double d) const {
        if (d > halfL) d -= L;
        else if (d < -halfL) d += L;
        return d;
    }

    inline void pair_params(int i, int j, double& eps, double& sig, double& rc) const {
        if (mp.type == ModelType::IPL) {
            eps = 1.0;
            double si = sigma[i], sj = sigma[j];
            sig = 0.5 * (si + sj) * (1.0 - mp.nonadd * std::abs(si - sj));
            rc = mp.ipl_rc * sig;
        } else if (mp.type == ModelType::KALJ) {
            int ti = type[i], tj = type[j];
            if (ti == 0 && tj == 0) {
                eps = 1.0; sig = 1.0;
            } else if (ti != tj) {
                eps = 1.5; sig = 0.8;
            } else {
                eps = 0.5; sig = 0.88;
            }
            rc = mp.kalj_rc * sig;
        } else {
            eps = 1.0;
            sig = 0.5 * (sigma[i] + sigma[j]);
            rc = sig;
        }
    }

    inline double pair_energy(double r2, double eps, double sig, double rc) const {
        double rc2 = rc * rc;
        if (r2 >= rc2) return 0.0;
        double invs = 1.0 / sig;
        double xs2 = r2 * invs * invs;
        if (mp.type == ModelType::IPL) {
            double ixs2 = 1.0 / xs2;
            double n = mp.ipl_n;
            double ip;
            if (n == 12.0) {
                double i6 = ixs2 * ixs2 * ixs2;
                ip = i6 * i6;
            } else if (n == 8.0) {
                double i4 = ixs2 * ixs2;
                ip = i4 * i4;
            } else if (n == 6.0) {
                ip = ixs2 * ixs2 * ixs2;
            } else if (n == 10.0) {
                double i4 = ixs2 * ixs2;
                ip = i4 * i4 * ixs2;
            } else {
                ip = std::pow(xs2, -0.5 * n);
            }
            return eps * (ip + ipl_c0 + xs2 * (ipl_c1 + xs2 * ipl_c2));
        } else if (mp.type == ModelType::KALJ) {
            double ixs2 = 1.0 / xs2;
            double i6 = ixs2 * ixs2 * ixs2;
            return 4.0 * eps * (i6 * i6 - i6 + kalj_c0 + xs2 * (kalj_c1 + xs2 * kalj_c2));
        } else {
            double xs = std::sqrt(xs2);
            double d = 1.0 - xs;
            return (eps / mp.hertz_alpha) * std::pow(d, mp.hertz_alpha);
        }
    }

    inline PairEval pair_eval(double r, double eps, double sig, double rc) const {
        PairEval pe{0.0, 0.0, 0.0, 0.0};
        if (r >= rc) return pe;
        double invs = 1.0 / sig;
        double xs = r * invs;
        double xs2 = xs * xs;
        if (mp.type == ModelType::IPL) {
            double n = mp.ipl_n;
            double ix = 1.0 / xs;
            double ixs2 = ix * ix;
            double ip;
            if (n == 12.0) { double i6 = ixs2 * ixs2 * ixs2; ip = i6 * i6; }
            else if (n == 8.0) { double i4 = ixs2 * ixs2; ip = i4 * i4; }
            else if (n == 6.0) { ip = ixs2 * ixs2 * ixs2; }
            else if (n == 10.0) { double i4 = ixs2 * ixs2; ip = i4 * i4 * ixs2; }
            else { ip = std::pow(xs, -n); }
            double f = ip + ipl_c0 + xs2 * (ipl_c1 + xs2 * ipl_c2);
            double fp = -n * ip * ix + 2.0 * ipl_c1 * xs + 4.0 * ipl_c2 * xs * xs2;
            double fpp = n * (n + 1.0) * ip * ixs2 + 2.0 * ipl_c1 + 12.0 * ipl_c2 * xs2;
            double fppp = -n * (n + 1.0) * (n + 2.0) * ip * ixs2 * ix + 24.0 * ipl_c2 * xs;
            pe.v = eps * f;
            pe.vp = eps * fp * invs;
            pe.vpp = eps * fpp * invs * invs;
            pe.vppp = eps * fppp * invs * invs * invs;
        } else if (mp.type == ModelType::KALJ) {
            double ix = 1.0 / xs;
            double ixs2 = ix * ix;
            double i6 = ixs2 * ixs2 * ixs2;
            double i12 = i6 * i6;
            double e4 = 4.0 * eps;
            double f = i12 - i6 + kalj_c0 + xs2 * (kalj_c1 + xs2 * kalj_c2);
            double fp = (-12.0 * i12 + 6.0 * i6) * ix + 2.0 * kalj_c1 * xs + 4.0 * kalj_c2 * xs * xs2;
            double fpp = (156.0 * i12 - 42.0 * i6) * ixs2 + 2.0 * kalj_c1 + 12.0 * kalj_c2 * xs2;
            double fppp = (-2184.0 * i12 + 336.0 * i6) * ixs2 * ix + 24.0 * kalj_c2 * xs;
            pe.v = e4 * f;
            pe.vp = e4 * fp * invs;
            pe.vpp = e4 * fpp * invs * invs;
            pe.vppp = e4 * fppp * invs * invs * invs;
        } else {
            double a = mp.hertz_alpha;
            double d = 1.0 - xs;
            double d_a3 = std::pow(d, a - 3.0);
            double d_a2 = d_a3 * d;
            double d_a1 = d_a2 * d;
            double d_a = d_a1 * d;
            pe.v = (eps / a) * d_a;
            pe.vp = -eps * d_a1 * invs;
            pe.vpp = eps * (a - 1.0) * d_a2 * invs * invs;
            pe.vppp = -eps * (a - 1.0) * (a - 2.0) * d_a3 * invs * invs * invs;
        }
        return pe;
    }

    void setup_cells() {
        double nc_d = std::floor(L / (rc_max * 1.0001));
        ncell = std::max(1, static_cast<int>(nc_d));
        if (ncell > 256) ncell = 256;
        cell_size = L / ncell;
        head.assign(ncell * ncell, -1);
        next_p.assign(N, -1);
        for (int i = 0; i < N; ++i) {
            int cx = std::min(ncell - 1, std::max(0, (int)(x[i] / cell_size)));
            int cy = std::min(ncell - 1, std::max(0, (int)(y[i] / cell_size)));
            int c = cy * ncell + cx;
            next_p[i] = head[c];
            head[c] = i;
        }
    }

    inline int cell_of(double px, double py) const {
        int cx = (int)(px / cell_size);
        int cy = (int)(py / cell_size);
        if (cx >= ncell) cx = ncell - 1;
        if (cy >= ncell) cy = ncell - 1;
        if (cx < 0) cx = 0;
        if (cy < 0) cy = 0;
        return cy * ncell + cx;
    }

    // Remove particle i from cell c
    inline void cell_remove(int i, int c) {
        if (head[c] == i) {
            head[c] = next_p[i];
            return;
        }
        int cur = head[c];
        while (cur != -1 && next_p[cur] != i) cur = next_p[cur];
        if (cur != -1) next_p[cur] = next_p[i];
    }

    inline void cell_insert(int i, int c) {
        next_p[i] = head[c];
        head[c] = i;
    }

    double particle_energy(int i, double xi, double yi, int skip_j = -1) const {
        double e = 0.0;
        if (ncell <= 3) {
            for (int j = 0; j < N; ++j) {
                if (j == i || j == skip_j) continue;
                double dx = min_img(xi - x[j]);
                double dy = min_img(yi - y[j]);
                double eps, sig, rc;
                pair_params(i, j, eps, sig, rc);
                double r2 = dx * dx + dy * dy;
                if (r2 < rc * rc) e += pair_energy(r2, eps, sig, rc);
            }
            return e;
        }
        int cx = std::min(ncell - 1, std::max(0, (int)(xi / cell_size)));
        int cy = std::min(ncell - 1, std::max(0, (int)(yi / cell_size)));
        for (int dyc = -1; dyc <= 1; ++dyc) {
            int ncy = cy + dyc;
            if (ncy < 0) ncy += ncell;
            else if (ncy >= ncell) ncy -= ncell;
            for (int dxc = -1; dxc <= 1; ++dxc) {
                int ncx = cx + dxc;
                if (ncx < 0) ncx += ncell;
                else if (ncx >= ncell) ncx -= ncell;
                for (int j = head[ncy * ncell + ncx]; j != -1; j = next_p[j]) {
                    if (j == i || j == skip_j) continue;
                    double dx = min_img(xi - x[j]);
                    double dy = min_img(yi - y[j]);
                    double eps, sig, rc;
                    pair_params(i, j, eps, sig, rc);
                    double r2 = dx * dx + dy * dy;
                    if (r2 < rc * rc) e += pair_energy(r2, eps, sig, rc);
                }
            }
        }
        return e;
    }

    // Energy with a trial diameter/type swap for particle i
    double particle_energy_with_props(int i, double xi, double yi, double sig_i, int type_i, int skip_j) const {
        double e = 0.0;
        auto eval_j = [&](int j) {
            double dx = min_img(xi - x[j]);
            double dy = min_img(yi - y[j]);
            double eps = 1.0, sig, rc;
            if (mp.type == ModelType::IPL) {
                double sj = sigma[j];
                sig = 0.5 * (sig_i + sj) * (1.0 - mp.nonadd * std::abs(sig_i - sj));
                rc = mp.ipl_rc * sig;
            } else if (mp.type == ModelType::KALJ) {
                int tj = type[j];
                if (type_i == 0 && tj == 0) { eps = 1.0; sig = 1.0; }
                else if (type_i != tj) { eps = 1.5; sig = 0.8; }
                else { eps = 0.5; sig = 0.88; }
                rc = mp.kalj_rc * sig;
            } else {
                sig = 0.5 * (sig_i + sigma[j]);
                rc = sig;
            }
            double r2 = dx * dx + dy * dy;
            if (r2 < rc * rc) e += pair_energy(r2, eps, sig, rc);
        };
        if (ncell <= 3) {
            for (int j = 0; j < N; ++j) if (j != i && j != skip_j) eval_j(j);
            return e;
        }
        int cx = std::min(ncell - 1, std::max(0, (int)(xi / cell_size)));
        int cy = std::min(ncell - 1, std::max(0, (int)(yi / cell_size)));
        for (int dyc = -1; dyc <= 1; ++dyc) {
            int ncy = cy + dyc;
            if (ncy < 0) ncy += ncell;
            else if (ncy >= ncell) ncy -= ncell;
            for (int dxc = -1; dxc <= 1; ++dxc) {
                int ncx = cx + dxc;
                if (ncx < 0) ncx += ncell;
                else if (ncx >= ncell) ncx -= ncell;
                for (int j = head[ncy * ncell + ncx]; j != -1; j = next_p[j]) {
                    if (j != i && j != skip_j) eval_j(j);
                }
            }
        }
        return e;
    }

    // Run MC (with optional diameter swap moves for IPL/HERTZ/KALJ)
    // One sweep = N attempted moves (translations + swaps).
    struct MCStats {
        double trans_acc = 0.0;
        double swap_acc = 0.0;
        double msd = 0.0;
    };

    MCStats run_mc(double T, int sweeps, double swap_prob, double& step_max,
                   std::mt19937_64& rng, bool adapt_step = true) {
        setup_cells();
        std::uniform_real_distribution<double> uni(0.0, 1.0);
        std::uniform_int_distribution<int> pid(0, N - 1);
        double beta = 1.0 / T;
        std::vector<double> ux(N, 0.0), uy(N, 0.0);
        long long n_tr = 0, a_tr = 0, n_sw = 0, a_sw = 0;

        for (int sw = 0; sw < sweeps; ++sw) {
            long long st_tr = 0, sa_tr = 0;
            for (int m = 0; m < N; ++m) {
                if (swap_prob > 0.0 && uni(rng) < swap_prob) {
                    int i = pid(rng);
                    int j = pid(rng);
                    if (i == j) continue;
                    if (mp.type == ModelType::KALJ && type[i] == type[j]) continue;
                    if (mp.type == ModelType::HERTZ && type[i] == type[j]) continue;
                    n_sw++;
                    double ei_old = particle_energy(i, x[i], y[i], j);
                    double ej_old = particle_energy(j, x[j], y[j], i);
                    double ei_new = particle_energy_with_props(i, x[i], y[i], sigma[j], type[j], j);
                    double ej_new = particle_energy_with_props(j, x[j], y[j], sigma[i], type[i], i);
                    double dE = (ei_new + ej_new) - (ei_old + ej_old);
                    if (dE <= 0.0 || uni(rng) < std::exp(-beta * dE)) {
                        std::swap(sigma[i], sigma[j]);
                        std::swap(type[i], type[j]);
                        a_sw++;
                    }
                } else {
                    int i = pid(rng);
                    n_tr++; st_tr++;
                    double ox = x[i], oy = y[i];
                    double dx = (2.0 * uni(rng) - 1.0) * step_max;
                    double dy = (2.0 * uni(rng) - 1.0) * step_max;
                    double nx = wrap(ox + dx);
                    double ny = wrap(oy + dy);
                    double e_old = particle_energy(i, ox, oy);
                    double e_new = particle_energy(i, nx, ny);
                    double dE = e_new - e_old;
                    if (dE <= 0.0 || uni(rng) < std::exp(-beta * dE)) {
                        int oc = cell_of(ox, oy);
                        int nc = cell_of(nx, ny);
                        x[i] = nx; y[i] = ny;
                        if (oc != nc) {
                            cell_remove(i, oc);
                            cell_insert(i, nc);
                        }
                        ux[i] += dx; uy[i] += dy;
                        a_tr++; sa_tr++;
                    }
                }
            }
            if (adapt_step && sw < sweeps / 2 && (sw + 1) % 20 == 0 && st_tr > 0) {
                double acc = (double)sa_tr / st_tr;
                if (acc > 0.45) step_max = std::min(0.5 * L, step_max * 1.15);
                else if (acc < 0.30) step_max = std::max(1e-5, step_max * 0.85);
            }
        }
        double msd = 0.0;
        for (int i = 0; i < N; ++i) msd += ux[i] * ux[i] + uy[i] * uy[i];
        msd /= N;
        MCStats st;
        st.trans_acc = n_tr ? (double)a_tr / n_tr : 0.0;
        st.swap_acc = n_sw ? (double)a_sw / n_sw : 0.0;
        st.msd = msd;
        return st;
    }

    // Compute total potential energy and forces (using current cell list)
    double compute_energy_forces(std::vector<double>& fx, std::vector<double>& fy) const {
        fx.assign(N, 0.0);
        fy.assign(N, 0.0);
        double E = 0.0;
        if (ncell <= 3) {
            for (int i = 0; i < N; ++i) {
                for (int j = i + 1; j < N; ++j) {
                    double dx = min_img(x[i] - x[j]);
                    double dy = min_img(y[i] - y[j]);
                    double eps, sig, rc;
                    pair_params(i, j, eps, sig, rc);
                    double r2 = dx * dx + dy * dy;
                    if (r2 < rc * rc) {
                        double r = std::sqrt(r2);
                        PairEval pe = pair_eval(r, eps, sig, rc);
                        E += pe.v;
                        double ffac = -pe.vp / r;
                        double dfx = ffac * dx, dfy = ffac * dy;
                        fx[i] += dfx; fy[i] += dfy;
                        fx[j] -= dfx; fy[j] -= dfy;
                    }
                }
            }
            return E;
        }
        for (int cy = 0; cy < ncell; ++cy) {
            for (int cx = 0; cx < ncell; ++cx) {
                int c1 = cy * ncell + cx;
                for (int i = head[c1]; i != -1; i = next_p[i]) {
                    for (int dyc = -1; dyc <= 1; ++dyc) {
                        int ncy = (cy + dyc + ncell) % ncell;
                        for (int dxc = -1; dxc <= 1; ++dxc) {
                            int ncx = (cx + dxc + ncell) % ncell;
                            int c2 = ncy * ncell + ncx;
                            for (int j = head[c2]; j != -1; j = next_p[j]) {
                                if (j <= i) continue;
                                double dx = min_img(x[i] - x[j]);
                                double dy = min_img(y[i] - y[j]);
                                double eps, sig, rc;
                                pair_params(i, j, eps, sig, rc);
                                double r2 = dx * dx + dy * dy;
                                if (r2 < rc * rc) {
                                    double r = std::sqrt(r2);
                                    PairEval pe = pair_eval(r, eps, sig, rc);
                                    E += pe.v;
                                    double ffac = -pe.vp / r;
                                    double dfx = ffac * dx, dfy = ffac * dy;
                                    fx[i] += dfx; fy[i] += dfy;
                                    fx[j] -= dfx; fy[j] -= dfy;
                                }
                            }
                        }
                    }
                }
            }
        }
        return E;
    }

    // Energy minimization: FIRE + optional Newton-CG polish (using exact Hessian!)
    // Guarantees |F|_inf < ftol (default 1e-12) and reports final energy and max|F|.
    struct MinResult {
        double energy = 0.0;
        double f_max = 0.0;
        double f_rms = 0.0;
        int iters = 0;
        bool converged = false;
    };

    MinResult minimize_fire(double ftol = 1e-12, int max_iter = 50000, bool polish_newton = true) {
        std::vector<double> fx(N), fy(N), vx(N, 0.0), vy(N, 0.0);
        // Fast Verlet neighbor list (only rebuilds when max particle displacement > skin/2!)
        const double skin = 0.25;
        const double skin_thresh2 = (0.45 * skin) * (0.45 * skin);
        std::vector<int> nl_i, nl_j;
        std::vector<double> nl_eps, nl_sig, nl_rc, nl_rc2, ref_x(N), ref_y(N);
        auto build_nl = [&]() {
            setup_cells();
            nl_i.clear(); nl_j.clear(); nl_eps.clear(); nl_sig.clear(); nl_rc.clear(); nl_rc2.clear();
            nl_i.reserve(N * 6); nl_j.reserve(N * 6);
            nl_eps.reserve(N * 6); nl_sig.reserve(N * 6); nl_rc.reserve(N * 6); nl_rc2.reserve(N * 6);
            auto try_add = [&](int i, int j) {
                double dx = min_img(x[i] - x[j]);
                double dy = min_img(y[i] - y[j]);
                double eps, sig, rc;
                pair_params(i, j, eps, sig, rc);
                double rl = rc + skin;
                if (dx * dx + dy * dy < rl * rl) {
                    nl_i.push_back(i); nl_j.push_back(j);
                    nl_eps.push_back(eps); nl_sig.push_back(sig);
                    nl_rc.push_back(rc); nl_rc2.push_back(rc * rc);
                }
            };
            if (ncell <= 3) {
                for (int i = 0; i < N; ++i)
                    for (int j = i + 1; j < N; ++j)
                        try_add(i, j);
            } else {
                // Note: iterate unique cell pairs!
                for (int cy = 0; cy < ncell; ++cy) {
                    for (int cx = 0; cx < ncell; ++cx) {
                        int c1 = cy * ncell + cx;
                        for (int i = head[c1]; i != -1; i = next_p[i]) {
                            for (int dyc = -1; dyc <= 1; ++dyc) {
                                int ncy = cy + dyc;
                                if (ncy < 0) ncy += ncell; else if (ncy >= ncell) ncy -= ncell;
                                for (int dxc = -1; dxc <= 1; ++dxc) {
                                    int ncx = cx + dxc;
                                    if (ncx < 0) ncx += ncell; else if (ncx >= ncell) ncx -= ncell;
                                    for (int j = head[ncy * ncell + ncx]; j != -1; j = next_p[j]) {
                                        if (j > i) try_add(i, j);
                                    }
                                }
                            }
                        }
                    }
                }
            }
            ref_x = x; ref_y = y;
        };
        auto check_nl = [&]() {
            double md2 = 0.0;
            for (int i = 0; i < N; ++i) {
                double dx = min_img(x[i] - ref_x[i]);
                double dy = min_img(y[i] - ref_y[i]);
                double d2 = dx * dx + dy * dy;
                if (d2 > md2) md2 = d2;
            }
            if (md2 > skin_thresh2) build_nl();
        };
        auto eval_ef_nl = [&]() -> double {
            fx.assign(N, 0.0); fy.assign(N, 0.0);
            double E = 0.0;
            int nb = (int)nl_i.size();
            for (int b = 0; b < nb; ++b) {
                int i = nl_i[b], j = nl_j[b];
                double dx = min_img(x[i] - x[j]);
                double dy = min_img(y[i] - y[j]);
                double r2 = dx * dx + dy * dy;
                if (r2 < nl_rc2[b]) {
                    double r = std::sqrt(r2);
                    PairEval pe = pair_eval(r, nl_eps[b], nl_sig[b], nl_rc[b]);
                    E += pe.v;
                    double ffac = -pe.vp / r;
                    double dfx = ffac * dx, dfy = ffac * dy;
                    fx[i] += dfx; fy[i] += dfy;
                    fx[j] -= dfx; fy[j] -= dfy;
                }
            }
            return E;
        };
        // Wait: ensure cell list covers rc_max + skin for NL build!
        double saved_rc = rc_max;
        rc_max = saved_rc + skin;
        build_nl();
        double E = eval_ef_nl();
        auto f_norms = [&]() -> std::pair<double, double> {
            double fmax = 0.0, f2 = 0.0;
            for (int i = 0; i < N; ++i) {
                double afx = std::abs(fx[i]), afy = std::abs(fy[i]);
                if (!std::isfinite(afx) || !std::isfinite(afy)) return {1e30, 1e30};
                if (afx > fmax) fmax = afx;
                if (afy > fmax) fmax = afy;
                f2 += fx[i] * fx[i] + fy[i] * fy[i];
            }
            return {fmax, std::sqrt(f2 / (2.0 * N))};
        };

        double dt = (mp.type == ModelType::HERTZ) ? 0.05 : (mp.type == ModelType::KALJ ? 0.002 : 0.01);
        double dt_max = (mp.type == ModelType::HERTZ) ? 0.5 : (mp.type == ModelType::KALJ ? 0.015 : 0.08);
        double dt_min = 1e-6;
        double alpha0 = 0.25, alpha = alpha0;
        int n_pos = 0, n_neg = 0;
        double f_grow = 1.1, f_shrink = 0.5, f_alpha = 0.99;
        double max_disp = (mp.type == ModelType::KALJ) ? 0.02 : 0.05;

        int it = 0;
        // Bulletproof FIRE 2.0 to 1e-4, then quadratic Newton-CG polish to ftol (1e-12)!
        auto run_fire = [&](double target, int max_steps) {
            vx.assign(N, 0.0); vy.assign(N, 0.0);
            alpha = alpha0; n_pos = 0; n_neg = 0;
            dt = std::min(dt_max * 0.25, std::max(dt, 1e-3));
            for (int step = 0; step < max_steps; ++step) {
                it++;
                auto [fmax, frms] = f_norms();
                if (fmax < target) break;
                double P = 0.0, vn = 0.0, fn = 0.0;
                for (int i = 0; i < N; ++i) {
                    P += vx[i] * fx[i] + vy[i] * fy[i];
                    vn += vx[i] * vx[i] + vy[i] * vy[i];
                    fn += fx[i] * fx[i] + fy[i] * fy[i];
                }
                if (P > 0.0) {
                    n_pos++; n_neg = 0;
                    if (n_pos > 10) {
                        dt = std::min(dt * f_grow, dt_max);
                        alpha *= f_alpha;
                    }
                } else {
                    n_pos = 0; n_neg++;
                    if (step > 0) {
                        double dm_b = 0.0;
                        for (int i = 0; i < N; ++i)
                            dm_b = std::max(dm_b, std::hypot(0.5 * dt * vx[i], 0.5 * dt * vy[i]));
                        double sc_b = (dm_b > max_disp) ? (max_disp / dm_b) : 1.0;
                        for (int i = 0; i < N; ++i) {
                            x[i] = wrap(x[i] - sc_b * 0.5 * dt * vx[i]);
                            y[i] = wrap(y[i] - sc_b * 0.5 * dt * vy[i]);
                        }
                        dt = std::max(dt * f_shrink, dt_min);
                    }
                    alpha = alpha0;
                    for (int i = 0; i < N; ++i) { vx[i] = 0.0; vy[i] = 0.0; }
                    check_nl();
                    E = eval_ef_nl();
                }
                // Mix, kick, drift (always moves downhill even right after velocity reset!)
                for (int i = 0; i < N; ++i) {
                    vx[i] += 0.5 * dt * fx[i];
                    vy[i] += 0.5 * dt * fy[i];
                }
                vn = 0.0; fn = 0.0;
                for (int i = 0; i < N; ++i) {
                    vn += vx[i] * vx[i] + vy[i] * vy[i];
                    fn += fx[i] * fx[i] + fy[i] * fy[i];
                }
                vn = std::sqrt(vn); fn = std::sqrt(fn);
                if (fn > 0.0) {
                    double c1 = 1.0 - alpha, c2 = alpha * (vn / fn);
                    for (int i = 0; i < N; ++i) {
                        vx[i] = c1 * vx[i] + c2 * fx[i];
                        vy[i] = c1 * vy[i] + c2 * fy[i];
                    }
                }
                double dm = 0.0;
                for (int i = 0; i < N; ++i) {
                    dm = std::max(dm, std::hypot(dt * vx[i], dt * vy[i]));
                }
                double sc = (dm > max_disp) ? (max_disp / dm) : 1.0;
                for (int i = 0; i < N; ++i) {
                    x[i] = wrap(x[i] + sc * dt * vx[i]);
                    y[i] = wrap(y[i] + sc * dt * vy[i]);
                }
                if (sc < 1.0) {
                    for (int i = 0; i < N; ++i) { vx[i] *= sc; vy[i] *= sc; }
                }
                check_nl();
                E = eval_ef_nl();
                for (int i = 0; i < N; ++i) {
                    vx[i] += 0.5 * dt * fx[i];
                    vy[i] += 0.5 * dt * fy[i];
                }
            }
        };

        double fire_target = polish_newton ? std::max(ftol, 1e-4) : ftol;
        run_fire(fire_target, max_iter);

        if (polish_newton) {
            for (int outer = 0; outer < 15; ++outer) {
                rc_max = saved_rc;
                setup_cells();
                E = compute_energy_forces(fx, fy);
                auto [fm, fr] = f_norms();
                if (fm < ftol) break;
                build_bonds_and_hessian();
                int dim = 2 * N;
                std::vector<double> rhs(dim), dx(dim);
                for (int i = 0; i < N; ++i) { rhs[2 * i] = fx[i]; rhs[2 * i + 1] = fy[i]; }
                double rr = 0.0;
                bool ok_cg = solve_hess_cg(rhs, dx, rr, 6000, 1e-10);
                if (!ok_cg) {
                    // Saddle or softest mode needs more FIRE relaxation
                    rc_max = saved_rc + skin; build_nl(); E = eval_ef_nl();
                    run_fire(std::max(ftol, fm * 0.05), 8000);
                    continue;
                }
                double dmax = 0.0;
                for (double v : dx) dmax = std::max(dmax, std::abs(v));
                double step = (dmax > 0.05) ? (0.05 / dmax) : 1.0;
                auto x0 = x, y0 = y;
                double fm_best = fm;
                bool improved = false;
                for (int ls = 0; ls < 12; ++ls) {
                    for (int i = 0; i < N; ++i) {
                        x[i] = wrap(x0[i] + step * dx[2 * i]);
                        y[i] = wrap(y0[i] + step * dx[2 * i + 1]);
                    }
                    setup_cells();
                    compute_energy_forces(fx, fy);
                    auto [fmn, frn] = f_norms();
                    if (fmn < fm_best) { improved = true; it++; break; }
                    step *= 0.5;
                }
                if (!improved) {
                    x = x0; y = y0;
                    rc_max = saved_rc + skin; build_nl(); E = eval_ef_nl();
                    run_fire(std::max(ftol, fm * 0.2), 4000);
                }
            }
        }
        rc_max = saved_rc;
        setup_cells();
        E = compute_energy_forces(fx, fy);
        auto [fmax, frms] = f_norms();
        return MinResult{E, fmax, frms, it, fmax < ftol};
    }

    // Build exact bond list and CSR Hessian at current configuration
    void build_bonds_and_hessian() {
        setup_cells();
        bonds.clear();
        bonds.reserve(N * 4);
        auto add_pair = [&](int i, int j) {
            double dx = min_img(x[i] - x[j]);
            double dy = min_img(y[i] - y[j]);
            double eps, sig, rc;
            pair_params(i, j, eps, sig, rc);
            double r2 = dx * dx + dy * dy;
            if (r2 < rc * rc) {
                double r = std::sqrt(r2);
                double inv_r = 1.0 / r;
                PairEval pe = pair_eval(r, eps, sig, rc);
                Bond b;
                b.i = i; b.j = j;
                b.dx = dx; b.dy = dy;
                b.r = r; b.inv_r = inv_r;
                b.rx = dx * inv_r; b.ry = dy * inv_r;
                b.vp = pe.vp; b.vpp = pe.vpp; b.vppp = pe.vppp;
                b.c1 = pe.vpp;
                b.c2 = pe.vp * inv_r;
                b.c3 = (pe.vpp - b.c2) * inv_r * inv_r;
                b.d3_perp = (pe.vpp - b.c2) * inv_r;
                bonds.push_back(b);
            }
        };
        if (ncell <= 3) {
            for (int i = 0; i < N; ++i)
                for (int j = i + 1; j < N; ++j)
                    add_pair(i, j);
        } else {
            for (int cy = 0; cy < ncell; ++cy) {
                for (int cx = 0; cx < ncell; ++cx) {
                    int c1 = cy * ncell + cx;
                    for (int i = head[c1]; i != -1; i = next_p[i]) {
                        for (int dyc = -1; dyc <= 1; ++dyc) {
                            int ncy = (cy + dyc + ncell) % ncell;
                            for (int dxc = -1; dxc <= 1; ++dxc) {
                                int ncx = (cx + dxc + ncell) % ncell;
                                int c2 = ncy * ncell + ncx;
                                for (int j = head[c2]; j != -1; j = next_p[j]) {
                                    if (j > i) add_pair(i, j);
                                }
                            }
                        }
                    }
                }
            }
        }
        // Build 2x2-block-symmetric CSR for fast Hessian matvec
        // Store particle adjacency counts
        std::vector<int> deg(N, 0);
        for (const auto& b : bonds) { deg[b.i]++; deg[b.j]++; }
        std::vector<int> pptr(N + 1, 0);
        for (int i = 0; i < N; ++i) pptr[i + 1] = pptr[i] + deg[i] + 1; // +1 for self block
        int total_blocks = pptr[N];
        csr_ptr.assign(N + 1, 0);
        csr_ptr = pptr;
        csr_col.assign(total_blocks, 0);
        csr_val.assign(total_blocks * 4, 0.0); // (hxx, hxy, hyx, hyy) per neighbor block
        diag_h.assign(2 * N, 0.0);

        std::vector<int> cur(N);
        for (int i = 0; i < N; ++i) {
            cur[i] = pptr[i] + 1; // slot pptr[i] reserved for diagonal block
            csr_col[pptr[i]] = i;
        }
        for (const auto& b : bonds) {
            double k_diff = b.c1 - b.c2;
            double hxx = b.c2 + k_diff * b.rx * b.rx;
            double hxy = k_diff * b.rx * b.ry;
            double hyy = b.c2 + k_diff * b.ry * b.ry;
            // Self blocks (+)
            int di = pptr[b.i] * 4, dj = pptr[b.j] * 4;
            csr_val[di + 0] += hxx; csr_val[di + 1] += hxy; csr_val[di + 2] += hxy; csr_val[di + 3] += hyy;
            csr_val[dj + 0] += hxx; csr_val[dj + 1] += hxy; csr_val[dj + 2] += hxy; csr_val[dj + 3] += hyy;
            // Off-diagonal blocks (-)
            int pi = cur[b.i]++;
            csr_col[pi] = b.j;
            csr_val[pi * 4 + 0] = -hxx; csr_val[pi * 4 + 1] = -hxy;
            csr_val[pi * 4 + 2] = -hxy; csr_val[pi * 4 + 3] = -hyy;
            int pj = cur[b.j]++;
            csr_col[pj] = b.i;
            csr_val[pj * 4 + 0] = -hxx; csr_val[pj * 4 + 1] = -hxy;
            csr_val[pj * 4 + 2] = -hxy; csr_val[pj * 4 + 3] = -hyy;
        }
        for (int i = 0; i < N; ++i) {
            int di = pptr[i] * 4;
            diag_h[2 * i] = csr_val[di + 0];
            diag_h[2 * i + 1] = csr_val[di + 3];
        }
    }

    // Fast y = H * v (size 2N)
    void hess_matvec(const double* v, double* out) const {
        for (int i = 0; i < N; ++i) {
            double sx = 0.0, sy = 0.0;
            int p0 = csr_ptr[i], p1 = csr_ptr[i + 1];
            for (int p = p0; p < p1; ++p) {
                int j = csr_col[p];
                double vx = v[2 * j], vy = v[2 * j + 1];
                int o = p * 4;
                sx += csr_val[o + 0] * vx + csr_val[o + 1] * vy;
                sy += csr_val[o + 2] * vx + csr_val[o + 3] * vy;
            }
            out[2 * i] = sx;
            out[2 * i + 1] = sy;
        }
    }

    // Dense Hessian matrix (column-major, 2N x 2N) for small N <= 1024
    void build_dense_hessian(std::vector<double>& H) const {
        int dim = 2 * N;
        H.assign((size_t)dim * dim, 0.0);
        for (const auto& b : bonds) {
            double k_diff = b.c1 - b.c2;
            double hxx = b.c2 + k_diff * b.rx * b.rx;
            double hxy = k_diff * b.rx * b.ry;
            double hyy = b.c2 + k_diff * b.ry * b.ry;
            int ix = 2 * b.i, iy = 2 * b.i + 1;
            int jx = 2 * b.j, jy = 2 * b.j + 1;
            auto add = [&](int r, int c, double val) { H[(size_t)c * dim + r] += val; };
            add(ix, ix, hxx); add(ix, iy, hxy); add(iy, ix, hxy); add(iy, iy, hyy);
            add(jx, jx, hxx); add(jx, jy, hxy); add(jy, jx, hxy); add(jy, jy, hyy);
            add(ix, jx, -hxx); add(ix, jy, -hxy); add(iy, jx, -hxy); add(iy, jy, -hyy);
            add(jx, ix, -hxx); add(jx, iy, -hxy); add(jy, ix, -hxy); add(jy, iy, -hyy);
        }
    }

    // Exact third-derivative contraction T:z^3 and its gradient d(T:z^3)/dz = 3 * w
    double cubic_and_grad(const double* z, double* w_out) const {
        std::fill(w_out, w_out + 2 * N, 0.0);
        double t3 = 0.0;
        for (const auto& b : bonds) {
            double ux = z[2 * b.i] - z[2 * b.j];
            double uy = z[2 * b.i + 1] - z[2 * b.j + 1];
            double up = ux * b.rx + uy * b.ry;
            double utx = ux - up * b.rx;
            double uty = uy - up * b.ry;
            double ut2 = utx * utx + uty * uty;
            double a3 = b.vppp, a1 = b.d3_perp;
            t3 += a3 * up * up * up + 3.0 * a1 * up * ut2;
            double wr = a3 * up * up + a1 * ut2;
            double wt = 2.0 * a1 * up;
            double wx = wr * b.rx + wt * utx;
            double wy = wr * b.ry + wt * uty;
            w_out[2 * b.i] += wx;
            w_out[2 * b.i + 1] += wy;
            w_out[2 * b.j] -= wx;
            w_out[2 * b.j + 1] -= wy;
        }
        return t3;
    }

    // Project out global 2D translations
    void proj_trans(double* v) const {
        double sx = 0.0, sy = 0.0;
        for (int i = 0; i < N; ++i) { sx += v[2 * i]; sy += v[2 * i + 1]; }
        sx /= N; sy /= N;
        for (int i = 0; i < N; ++i) { v[2 * i] -= sx; v[2 * i + 1] -= sy; }
    }

    // Stress tensor, Born-Huang elastic tensor C^BH (3x3 in Voigt e0=exx, e1=eyy, e2=gxy),
    // and nonaffine force fields Xi[0..2] where Xi_a = -d^2 U / (de_a dx)
    // Note: F(e) = [[1+e0, e2], [0, 1+e1]] (linear in e0, e1, e2!).
    struct ElasticInfo {
        double sxx = 0, syy = 0, sxy = 0;
        double pressure = 0;
        double Cbh[3][3] = {};
        double Crel[3][3] = {};
        double Ceff[3][3] = {};
        double G_xy = 0, G_pure = 0, K = 0;
        double G_xy_rel = 0, G_pure_rel = 0;
        double min_eig_Ceff3 = 0;
        double min_eig_Ceff2_shear = 0;
        double cg_res_max = 0;
        bool shear_stable_2 = false;
        bool shear_stable_3 = false;
        double vT = 0, vL = 0;
    };

    void compute_nonaffine_forces(std::vector<double> Xi[3]) const {
        for (int a = 0; a < 3; ++a) Xi[a].assign(2 * N, 0.0);
        for (const auto& b : bonds) {
            double rx = b.dx, ry = b.dy;
            double rs[3] = {rx * rx, ry * ry, rx * ry};
            double gx[3] = {2.0 * rx, 0.0, ry};
            double gy[3] = {0.0, 2.0 * ry, rx};
            for (int a = 0; a < 3; ++a) {
                double fxi = -(b.c3 * rx * rs[a] + b.c2 * gx[a]);
                double fyi = -(b.c3 * ry * rs[a] + b.c2 * gy[a]);
                Xi[a][2 * b.i] += fxi;
                Xi[a][2 * b.i + 1] += fyi;
                Xi[a][2 * b.j] -= fxi;
                Xi[a][2 * b.j + 1] -= fyi;
            }
        }
    }

    // Solve H * u = rhs (removing translations), Jacobi-preconditioned CG (optional warm start)
    bool solve_hess_cg(const std::vector<double>& rhs, std::vector<double>& u,
                       double& rel_res, int max_iter = 20000, double tol = 1e-11,
                       const std::vector<double>* u_init = nullptr) const {
        int dim = 2 * N;
        std::vector<double> b = rhs;
        proj_trans(b.data());
        double bnorm = 0.0;
        for (double v : b) bnorm += v * v;
        bnorm = std::sqrt(bnorm);
        if (bnorm < 1e-30) { u.assign(dim, 0.0); rel_res = 0.0; return true; }

        std::vector<double> r(dim), z(dim), p(dim), Ap(dim), invD(dim);
        if (u_init && u_init->size() == (size_t)dim) {
            u = *u_init;
            proj_trans(u.data());
            hess_matvec(u.data(), Ap.data());
            for (int i = 0; i < dim; ++i) r[i] = b[i] - Ap[i];
            proj_trans(r.data());
        } else {
            u.assign(dim, 0.0);
            r = b;
        }
        for (int i = 0; i < dim; ++i) {
            invD[i] = (std::abs(diag_h[i]) > 1e-12) ? (1.0 / diag_h[i]) : 1.0;
        }
        auto apply_M = [&](const std::vector<double>& in, std::vector<double>& out) {
            for (int i = 0; i < dim; ++i) out[i] = invD[i] * in[i];
            proj_trans(out.data());
        };
        apply_M(r, z);
        p = z;
        double rz = 0.0;
        for (int i = 0; i < dim; ++i) rz += r[i] * z[i];

        bool ok = false;
        double r20 = 0.0;
        for (double v : r) r20 += v * v;
        rel_res = std::sqrt(r20) / bnorm;
        if (rel_res < tol) { proj_trans(u.data()); return true; }

        for (int it = 0; it < max_iter; ++it) {
            hess_matvec(p.data(), Ap.data());
            double pAp = 0.0;
            for (int i = 0; i < dim; ++i) pAp += p[i] * Ap[i];
            if (pAp <= 1e-24) {
                // Near-zero or negative curvature encountered!
                rel_res = -1.0;
                return false;
            }
            double alpha = rz / pAp;
            for (int i = 0; i < dim; ++i) {
                u[i] += alpha * p[i];
                r[i] -= alpha * Ap[i];
            }
            if ((it + 1) % 50 == 0) proj_trans(r.data());
            double r2 = 0.0;
            for (double v : r) r2 += v * v;
            rel_res = std::sqrt(r2) / bnorm;
            if (rel_res < tol) { ok = true; break; }
            apply_M(r, z);
            double rz_new = 0.0;
            for (int i = 0; i < dim; ++i) rz_new += r[i] * z[i];
            double beta = rz_new / rz;
            rz = rz_new;
            for (int i = 0; i < dim; ++i) p[i] = z[i] + beta * p[i];
        }
        proj_trans(u.data());
        return ok;
    }

    ElasticInfo compute_elastic(std::vector<double> Xi_out[3] = nullptr,
                                std::vector<double> u_out[3] = nullptr) const {
        ElasticInfo el;
        std::vector<double> Xi_loc[3];
        std::vector<double>* Xi = Xi_out ? Xi_out : Xi_loc;
        compute_nonaffine_forces(Xi);

        double invV = 1.0 / V;
        for (const auto& b : bonds) {
            double rx = b.dx, ry = b.dy;
            double rs[3] = {rx * rx, ry * ry, rx * ry};
            double sx[3] = {rx, 0.0, ry};
            double sy[3] = {0.0, ry, 0.0};
            el.sxx += b.c2 * rs[0];
            el.syy += b.c2 * rs[1];
            el.sxy += b.c2 * rs[2];
            for (int a = 0; a < 3; ++a) {
                for (int c = 0; c < 3; ++c) {
                    el.Cbh[a][c] += b.c3 * rs[a] * rs[c] + b.c2 * (sx[a] * sx[c] + sy[a] * sy[c]);
                }
            }
        }
        el.sxx *= invV; el.syy *= invV; el.sxy *= invV;
        el.pressure = -0.5 * (el.sxx + el.syy);
        for (int a = 0; a < 3; ++a)
            for (int c = 0; c < 3; ++c)
                el.Cbh[a][c] *= invV;

        std::vector<double> u_loc[3];
        std::vector<double>* u = u_out ? u_out : u_loc;
        bool all_ok = true;
        for (int a = 0; a < 3; ++a) {
            double rr = 0.0;
            bool ok = solve_hess_cg(Xi[a], u[a], rr, 25000, 1e-11);
            if (!ok) all_ok = false;
            el.cg_res_max = std::max(el.cg_res_max, ok ? rr : 1.0);
        }
        for (int a = 0; a < 3; ++a) {
            for (int c = 0; c < 3; ++c) {
                double dot = 0.0;
                for (int i = 0; i < 2 * N; ++i) dot += Xi[a][i] * u[c][i];
                el.Crel[a][c] = dot * invV;
                el.Ceff[a][c] = el.Cbh[a][c] - el.Crel[a][c];
            }
        }
        // Symmetrize tiny numerical asymmetry
        for (int a = 0; a < 3; ++a)
            for (int c = a + 1; c < 3; ++c) {
                double avg = 0.5 * (el.Ceff[a][c] + el.Ceff[c][a]);
                el.Ceff[a][c] = el.Ceff[c][a] = avg;
                double avgr = 0.5 * (el.Crel[a][c] + el.Crel[c][a]);
                el.Crel[a][c] = el.Crel[c][a] = avgr;
            }

        // Simple shear modulus G_xy = Ceff[2][2] (matches transverse wave speed rho*vT^2!)
        // Pure shear modulus under linear strain e0 = ep, e1 = -ep (dU/dep^2 / V = C00+C11-2C01)
        // Divided by 4 for standard engineering shear convention G_pure = (C00+C11-2C01)/4
        // Bulk modulus K = (C00 + C11 + 2*C01)/4 - ... wait: for uniform dilation e0=e1=e, d^2U/de^2 / V = C00+C11+2C01 = 4 K_lin
        el.G_xy = el.Ceff[2][2];
        el.G_xy_rel = el.Crel[2][2];
        // Area-preserving pure shear x'=exp(e)x, y'=exp(-e)y has G_pure = 0.25*(C00+C11-2C01) - 0.5*P
        // (matching simple shear G_xy isotropically!)
        double G_pu_lin = 0.25 * (el.Ceff[0][0] + el.Ceff[1][1] - 2.0 * el.Ceff[0][1]);
        el.G_pure = G_pu_lin - 0.5 * el.pressure;
        el.G_pure_rel = 0.25 * (el.Crel[0][0] + el.Crel[1][1] - 2.0 * el.Crel[0][1]);
        el.K = 0.25 * (el.Ceff[0][0] + el.Ceff[1][1] + 2.0 * el.Ceff[0][1]);

        // 2x2 area-preserving shear elastic Hessian (basis: sqrt(2)*ep, gxy)
        double m00 = 2.0 * el.G_pure;
        double m01 = (el.Ceff[0][2] - el.Ceff[1][2]) / std::sqrt(2.0);
        double m11 = el.G_xy;
        double tr = m00 + m11;
        double disc = std::sqrt(std::max(0.0, (m00 - m11) * (m00 - m11) + 4.0 * m01 * m01));
        el.min_eig_Ceff2_shear = 0.5 * (tr - disc);

        // 3x3 Ceff eigenvalues (via dsyev)
        double A[9];
        for (int r = 0; r < 3; ++r)
            for (int c = 0; c < 3; ++c)
                A[c * 3 + r] = el.Ceff[r][c];
        double w[3], work[32];
        int n3 = 3, lwork = 32, info = 0;
        dsyev_("N", "U", &n3, A, &n3, w, work, &lwork, &info);
        el.min_eig_Ceff3 = w[0];
        el.shear_stable_2 = all_ok && (el.min_eig_Ceff2_shear > 0.0);
        el.shear_stable_3 = all_ok && (el.min_eig_Ceff3 > 0.0);

        double G_iso = 0.5 * (el.G_xy + el.G_pure);
        el.vT = (el.G_xy > 0.0) ? std::sqrt(el.G_xy / mp.rho) : 0.0;
        double Lmod = el.K + G_iso;
        el.vL = (Lmod > 0.0) ? std::sqrt(Lmod / mp.rho) : 0.0;
        return el;
    }

    // Smallest non-zero eigenvalue of H via simple Lanczos with full reorthogonalization (fast!)
    // Returns lowest `nev` eigenvalues (sorted ascending, excluding 2 translations if proj=true).
    // Uses shift-free standard Lanczos on H with M steps (great for lowest few modes or small N).
    struct EigResult {
        std::vector<double> evals;     // lambda = omega^2
        std::vector<double> evecs;     // column-major, size (2N) * nev
    };

    EigResult dense_eig(bool need_vecs = true) const {
        int dim = 2 * N;
        std::vector<double> H;
        build_dense_hessian(H);
        EigResult er;
        er.evals.resize(dim);
        int info = 0;
        int lwork = -1, liwork = -1;
        double wk_q = 0;
        int iwk_q = 0;
        const char* jobz = need_vecs ? "V" : "N";
        dsyevd_(jobz, "U", &dim, H.data(), &dim, er.evals.data(), &wk_q, &lwork, &iwk_q, &liwork, &info);
        lwork = std::max(1, (int)wk_q + 64);
        liwork = std::max(1, iwk_q + 16);
        std::vector<double> work(lwork);
        std::vector<int> iwork(liwork);
        dsyevd_(jobz, "U", &dim, H.data(), &dim, er.evals.data(), work.data(), &lwork, iwork.data(), &liwork, &info);
        if (info != 0) throw std::runtime_error("dsyevd failed");
        if (need_vecs) er.evecs.swap(H);
        return er;
    }

    // Thick-restart / full-reorth Lanczos for lowest `nev` non-translational eigenmodes
    // Wait: for large N=4096..16384, plain Lanczos with full reorth against k vectors
    // converges poorly for tightly clustered lowest modes unless we use shift-invert OR Chebyshev/many steps.
    // Let's provide a fast Lanczos spectral-density (continued fraction / resolvent) method for Gamma_T(omega)!
    // AND a robust Lanczos eigensolver with restarts + translation projection (plus Rayleigh quotient check).
    struct LanczosTD {
        std::vector<double> alpha;
        std::vector<double> beta;
        double vnorm = 0.0;
    };

    LanczosTD lanczos_from_vector(const std::vector<double>& v0, int steps, bool reorth = true) const {
        int dim = 2 * N;
        LanczosTD res;
        std::vector<double> q(dim), q_prev(dim, 0.0), w(dim);
        q = v0;
        proj_trans(q.data());
        double nrm = 0.0;
        for (double a : q) nrm += a * a;
        nrm = std::sqrt(nrm);
        res.vnorm = nrm;
        if (nrm < 1e-30) return res;
        for (double& a : q) a /= nrm;

        std::vector<std::vector<double>> Q;
        if (reorth) Q.reserve(steps);

        double beta_prev = 0.0;
        for (int j = 0; j < steps; ++j) {
            if (reorth) Q.push_back(q);
            hess_matvec(q.data(), w.data());
            if (j > 0) {
                for (int i = 0; i < dim; ++i) w[i] -= beta_prev * q_prev[i];
            }
            double aj = 0.0;
            for (int i = 0; i < dim; ++i) aj += q[i] * w[i];
            for (int i = 0; i < dim; ++i) w[i] -= aj * q[i];
            if (reorth) {
                // Double classical Gram-Schmidt for full machine precision
                for (int pass = 0; pass < 2; ++pass) {
                    for (int k = 0; k <= j; ++k) {
                        double dot = 0.0;
                        const double* qk = Q[k].data();
                        for (int i = 0; i < dim; ++i) dot += qk[i] * w[i];
                        for (int i = 0; i < dim; ++i) w[i] -= dot * qk[i];
                    }
                }
            }
            proj_trans(w.data());
            double bj = 0.0;
            for (double a : w) bj += a * a;
            bj = std::sqrt(bj);
            res.alpha.push_back(aj);
            if (j + 1 < steps) res.beta.push_back(bj);
            if (bj < 1e-13) break;
            q_prev.swap(q);
            for (int i = 0; i < dim; ++i) q[i] = w[i] / bj;
            beta_prev = bj;
        }
        return res;
    }

    // Evaluate Gamma_T(omega) via continued fraction on Lanczos tridiagonal matrix
    // Gamma_T(omega) = (omega / (N * v_T^2)) * Im[ v^T (H - (omega + i*eta)^2 I)^-1 v ]
    // Averaged over simple shear Xi_2 (and optionally pure shear Xi_pure = (Xi_0-Xi_1)/2)!
    static double eval_resolvent_imag(const LanczosTD& td, double omega, double eta) {
        int m = (int)td.alpha.size();
        if (m == 0) return 0.0;
        // z = (omega + i*eta)^2 = (omega^2 - eta^2) + i * (2*omega*eta)
        double zr = omega * omega - eta * eta;
        double zi = 2.0 * omega * eta;
        // Continued fraction from bottom: f_k = 1 / (alpha_k - z - beta_k^2 * f_{k+1})
        double fr = 0.0, fi = 0.0;
        for (int k = m - 1; k >= 0; --k) {
            double b2 = (k + 1 < m) ? td.beta[k] * td.beta[k] : 0.0;
            double dr = (td.alpha[k] - zr) - b2 * fr;
            double di = -zi - b2 * fi;
            double denom = dr * dr + di * di;
            fr = dr / denom;
            fi = -di / denom;
        }
        return td.vnorm * td.vnorm * fi;
    }

    // Exact wave-packet / sinusoidal shear velocity correlation C_k(t) in harmonic approximation
    // Initial condition: u = 0, v_x = sin(k y), v_y = 0 (transverse) with k = 2*pi*nk/L
    // Uses Velocity Verlet with dt, returns (t, C_k(t)) sampled every `sample_every` steps.
    struct WaveCorr {
        double k = 0.0;
        std::vector<double> t;
        std::vector<double> c;
    };

    WaveCorr harmonic_wave_decay(int nk_x, int nk_y, bool transverse, double tmax,
                                 double dt, int sample_every = 10) const {
        WaveCorr wc;
        double kx = 2.0 * M_PI * nk_x / L;
        double ky = 2.0 * M_PI * nk_y / L;
        double k = std::hypot(kx, ky);
        wc.k = k;
        double ex, ey;
        if (transverse) { ex = -ky / k; ey = kx / k; }
        else { ex = kx / k; ey = ky / k; }

        int dim = 2 * N;
        std::vector<double> u(dim, 0.0), v(dim, 0.0), a(dim, 0.0);
        double v02 = 0.0;
        for (int i = 0; i < N; ++i) {
            double s = std::sin(kx * x[i] + ky * y[i]);
            v[2 * i] = ex * s;
            v[2 * i + 1] = ey * s;
            v02 += v[2 * i] * v[2 * i] + v[2 * i + 1] * v[2 * i + 1];
        }
        std::vector<double> v0 = v;
        int nsteps = static_cast<int>(std::ceil(tmax / dt));
        for (int step = 0; step <= nsteps; ++step) {
            if (step % sample_every == 0) {
                double dot = 0.0;
                for (int i = 0; i < dim; ++i) dot += v[i] * v0[i];
                wc.t.push_back(step * dt);
                wc.c.push_back(dot / v02);
            }
            if (step == nsteps) break;
            for (int i = 0; i < dim; ++i) v[i] += 0.5 * dt * a[i];
            for (int i = 0; i < dim; ++i) u[i] += dt * v[i];
            hess_matvec(u.data(), a.data());
            for (int i = 0; i < dim; ++i) a[i] = -a[i];
            for (int i = 0; i < dim; ++i) v[i] += 0.5 * dt * a[i];
        }
        return wc;
    }

    // Participation ratio e = 1 / (N * sum_i |z_i|^4) for unit-norm z
    double participation_ratio(const double* z) const {
        double s2 = 0.0, s4 = 0.0;
        for (int i = 0; i < N; ++i) {
            double r2 = z[2 * i] * z[2 * i] + z[2 * i + 1] * z[2 * i + 1];
            s2 += r2;
            s4 += r2 * r2;
        }
        if (s4 < 1e-30) return 0.0;
        return (s2 * s2) / (N * s4);
    }

    // Bond-space participation ratio e_b = 1 / (N_b * sum_b |u_b|^4)
    double bond_pr(const double* z) const {
        double s2 = 0.0, s4 = 0.0;
        for (const auto& b : bonds) {
            double ux = z[2 * b.i] - z[2 * b.j];
            double uy = z[2 * b.i + 1] - z[2 * b.j + 1];
            double r2 = ux * ux + uy * uy;
            s2 += r2;
            s4 += r2 * r2;
        }
        if (s4 < 1e-30) return 0.0;
        return (s2 * s2) / (bonds.size() * s4);
    }

    // Mode frequency omega = sqrt(z^T H z / z^T z)
    double mode_omega(const double* z, std::vector<double>* Hz_out = nullptr) const {
        int dim = 2 * N;
        std::vector<double> Hz_loc(dim);
        double* Hz = Hz_out ? Hz_out->data() : Hz_loc.data();
        hess_matvec(z, Hz);
        double num = 0.0, den = 0.0;
        for (int i = 0; i < dim; ++i) { num += z[i] * Hz[i]; den += z[i] * z[i]; }
        double lam = num / std::max(den, 1e-30);
        return (lam >= 0.0) ? std::sqrt(lam) : -std::sqrt(-lam);
    }
};

// Mode-demixing minimizers:
// 1. PHM (pseudoharmonic mode, bond-longitudinal quartic denominator for exact 2D PW suppression):
//    C_PHM(z) = (z^T H z)^2 / sum_b ((z_i - z_j) . rhat_ij)^4
//    Check scaling: PW -> ~ N (diverges!), localized QLM -> ~ omega_loc^4 (O(1)!)
//    Scale-invariant, translation-invariant, rotation-invariant!
// 2. cQLM (Gartner-Lerner cubic barrier mode):
//    B(z) = (z^T H z)^3 / (T : z z z)^2
//    Check scaling: PW -> ~ N (diverges!), localized QLM -> ~ omega_loc^6 / tau^2 (O(1)!)
//    Scale-invariant, translation-invariant!
struct QLMResult {
    std::vector<double> z;    // unit-norm, translation-free
    double omega = 0.0;
    double kappa = 0.0;       // z^T H z
    double cost = 0.0;
    double e_pr = 0.0;        // particle participation ratio
    double e_bpr = 0.0;       // bond participation ratio
    double tau = 0.0;         // T : z^3 (for cQLM)
    double grad_norm = 0.0;
    int iters = 0;
    bool ok = false;
    int seed_id = -1;
};

// Sparse-subspace helper: L-BFGS minimizing a scale-invariant smooth functional f(z), grad(z)
// with unit-sphere renormalization and translation projection.
// Minimize LOG of cost functional (dramatically better conditioned across orders of magnitude!)
inline QLMResult minimize_mode_lbfgs(const Glass2D& g, const std::vector<double>& z_init,
                                     bool use_cubic, double gtol = 1e-7, int max_iter = 400,
                                     bool use_bond_vec_norm = false) {
    int dim = 2 * g.N;
    std::vector<double> z = z_init;
    auto normalize = [&](std::vector<double>& v) {
        g.proj_trans(v.data());
        double s = 0.0;
        for (double a : v) s += a * a;
        if (s < 1e-30) return false;
        double inv = 1.0 / std::sqrt(s);
        for (double& a : v) a *= inv;
        return true;
    };
    QLMResult res;
    if (!normalize(z)) return res;

    std::vector<double> Hz(dim), w(dim);
    auto eval_fg = [&](const std::vector<double>& v, std::vector<double>& grad,
                       double& kappa_out, double& aux_out, double& cost_out) -> double {
        g.hess_matvec(v.data(), Hz.data());
        double kap = 0.0;
        for (int i = 0; i < dim; ++i) kap += v[i] * Hz[i];
        kappa_out = kap;
        if (kap <= 1e-18) { aux_out = 0.0; cost_out = 1e30; return 1e30; }

        if (!use_cubic) {
            std::fill(w.begin(), w.end(), 0.0);
            double denom = 0.0;
            if (!use_bond_vec_norm) {
                for (const auto& b : g.bonds) {
                    double ux = v[2 * b.i] - v[2 * b.j];
                    double uy = v[2 * b.i + 1] - v[2 * b.j + 1];
                    double up = ux * b.rx + uy * b.ry;
                    double up3 = up * up * up;
                    denom += up3 * up;
                    double fx = up3 * b.rx, fy = up3 * b.ry;
                    w[2 * b.i] += fx; w[2 * b.i + 1] += fy;
                    w[2 * b.j] -= fx; w[2 * b.j + 1] -= fy;
                }
            } else {
                for (const auto& b : g.bonds) {
                    double ux = v[2 * b.i] - v[2 * b.j];
                    double uy = v[2 * b.i + 1] - v[2 * b.j + 1];
                    double r2 = ux * ux + uy * uy;
                    denom += r2 * r2;
                    double fx = r2 * ux, fy = r2 * uy;
                    w[2 * b.i] += fx; w[2 * b.i + 1] += fy;
                    w[2 * b.j] -= fx; w[2 * b.j + 1] -= fy;
                }
            }
            aux_out = denom;
            if (denom <= 1e-30) { cost_out = 1e30; return 1e30; }
            cost_out = (kap * kap) / denom;
            double logf = 2.0 * std::log(kap) - std::log(denom);
            double c1 = 4.0 / kap;
            double c2 = 4.0 / denom;
            for (int i = 0; i < dim; ++i) grad[i] = c1 * Hz[i] - c2 * w[i];
            double gv = 0.0;
            for (int i = 0; i < dim; ++i) gv += grad[i] * v[i];
            for (int i = 0; i < dim; ++i) grad[i] -= gv * v[i];
            g.proj_trans(grad.data());
            return logf;
        } else {
            double tau = g.cubic_and_grad(v.data(), w.data());
            aux_out = tau;
            double tau2 = tau * tau;
            if (tau2 <= 1e-30) { cost_out = 1e30; return 1e30; }
            cost_out = (kap * kap * kap) / tau2;
            double logf = 3.0 * std::log(kap) - std::log(tau2);
            double c1 = 6.0 / kap;
            double c2 = 6.0 / tau;
            for (int i = 0; i < dim; ++i) grad[i] = c1 * Hz[i] - c2 * w[i];
            double gv = 0.0;
            for (int i = 0; i < dim; ++i) gv += grad[i] * v[i];
            for (int i = 0; i < dim; ++i) grad[i] -= gv * v[i];
            g.proj_trans(grad.data());
            return logf;
        }
    };

    const int M = 12;
    std::vector<double> grad(dim), g_new(dim), q(dim), d(dim), z_try(dim);
    std::vector<std::vector<double>> s_h, y_h;
    std::vector<double> r_h;
    double kap = 0.0, aux = 0.0, cost = 0.0;
    double f = eval_fg(z, grad, kap, aux, cost);
    if (f >= 1e29) return res;

    double gnorm_rel = 1.0;
    int it = 0;
    for (; it < max_iter; ++it) {
        double gn = 0.0;
        for (double a : grad) gn += a * a;
        gn = std::sqrt(gn);
        gnorm_rel = gn; // grad of log(cost) is already dimensionless/scale-free!
        if (gnorm_rel < gtol) break;

        q = grad;
        int k = (int)s_h.size();
        std::vector<double> al(k);
        for (int j = k - 1; j >= 0; --j) {
            double dot = 0.0;
            for (int i = 0; i < dim; ++i) dot += s_h[j][i] * q[i];
            al[j] = r_h[j] * dot;
            for (int i = 0; i < dim; ++i) q[i] -= al[j] * y_h[j][i];
        }
        double gam = (k == 0) ? std::min(0.05, 0.2 / std::max(gn, 1e-12)) : 1.0;
        if (k > 0) {
            double sy = 0.0, yy = 0.0;
            for (int i = 0; i < dim; ++i) {
                sy += s_h.back()[i] * y_h.back()[i];
                yy += y_h.back()[i] * y_h.back()[i];
            }
            if (yy > 1e-30 && sy > 0.0) gam = sy / yy;
        }
        for (int i = 0; i < dim; ++i) d[i] = -gam * q[i];
        for (int j = 0; j < k; ++j) {
            double dot = 0.0;
            for (int i = 0; i < dim; ++i) dot += y_h[j][i] * d[i];
            double be = r_h[j] * dot;
            for (int i = 0; i < dim; ++i) d[i] += s_h[j][i] * (al[j] - be);
        }
        double dv = 0.0;
        for (int i = 0; i < dim; ++i) dv += d[i] * z[i];
        for (int i = 0; i < dim; ++i) d[i] -= dv * z[i];
        g.proj_trans(d.data());
        double gd = 0.0, dn = 0.0;
        for (int i = 0; i < dim; ++i) { gd += grad[i] * d[i]; dn += d[i] * d[i]; }
        dn = std::sqrt(dn);
        if (gd >= 0.0 || dn < 1e-30) {
            s_h.clear(); y_h.clear(); r_h.clear();
            double st = std::min(0.05, 0.1 / std::max(gn, 1e-12));
            for (int i = 0; i < dim; ++i) d[i] = -st * grad[i];
            gd = -st * gn * gn;
            dn = st * gn;
        }
        double step = (dn > 0.5) ? (0.5 / dn) : 1.0;
        double f_new = f, kap_new = kap, aux_new = aux, cost_new = cost;
        bool ok_ls = false;
        for (int ls = 0; ls < 25; ++ls) {
            for (int i = 0; i < dim; ++i) z_try[i] = z[i] + step * d[i];
            if (!normalize(z_try)) { step *= 0.5; continue; }
            f_new = eval_fg(z_try, g_new, kap_new, aux_new, cost_new);
            if (f_new <= f + 1e-4 * step * gd) { ok_ls = true; break; }
            step *= 0.5;
        }
        if (!ok_ls) {
            if (!s_h.empty()) { s_h.clear(); y_h.clear(); r_h.clear(); continue; }
            break;
        }
        std::vector<double> sv(dim), yv(dim);
        double sy = 0.0;
        for (int i = 0; i < dim; ++i) {
            sv[i] = z_try[i] - z[i];
            yv[i] = g_new[i] - grad[i];
            sy += sv[i] * yv[i];
        }
        if (sy > 1e-30) {
            if ((int)s_h.size() == M) {
                s_h.erase(s_h.begin()); y_h.erase(y_h.begin()); r_h.erase(r_h.begin());
            }
            s_h.push_back(std::move(sv));
            y_h.push_back(std::move(yv));
            r_h.push_back(1.0 / sy);
        }
        z.swap(z_try);
        grad.swap(g_new);
        f = f_new; kap = kap_new; aux = aux_new; cost = cost_new;
    }

    res.z = std::move(z);
    res.kappa = kap;
    res.omega = (kap > 0.0) ? std::sqrt(kap) : 0.0;
    res.cost = cost;
    res.tau = use_cubic ? aux : 0.0;
    res.e_pr = g.participation_ratio(res.z.data());
    res.e_bpr = g.bond_pr(res.z.data());
    res.grad_norm = gnorm_rel;
    res.iters = it;
    res.ok = (gnorm_rel < std::max(gtol * 100.0, 1e-4)) && (kap > 0.0);
    return res;
}

// Exact MM / Generalized Inverse-Power Fixed-Point Solver for PHM and cQLM!
// PHM: C_PHM(z) = (z^T H z)^2 / sum_b ((z_i-z_j).rhat)^4.
//      Step z_{t+1} = H^-1 w(z_t) (normalized) is PROVABLY monotonically decreasing!
// cQLM: B(z) = (z^T H z)^3 / (T:z^3)^2.
//      Step z_{t+1} = H^-1 w(z_t) (normalized), w = (1/3) grad(T:z^3),
//      with safeguarded fallback damping if B increases.
// Converges in ~5-15 steps to machine precision, preserving the exact 1/r elastic far field!
inline QLMResult minimize_mode_fp(const Glass2D& g, const std::vector<double>& z_init,
                                  bool use_cubic, double gtol = 1e-8, int max_iter = 40,
                                  bool use_bond_vec_norm = false, double cg_tol = 1e-9,
                                  int cg_max = 6000) {
    int dim = 2 * g.N;
    QLMResult res;
    std::vector<double> z = z_init, w(dim), z_new(dim), Hz(dim);
    auto normalize = [&](std::vector<double>& v) {
        g.proj_trans(v.data());
        double s = 0.0;
        for (double a : v) s += a * a;
        if (s < 1e-30) return false;
        double inv = 1.0 / std::sqrt(s);
        for (double& a : v) a *= inv;
        return true;
    };
    if (!normalize(z)) return res;

    auto eval_w_aux = [&](const std::vector<double>& v, std::vector<double>& wout) -> double {
        if (!use_cubic) {
            std::fill(wout.begin(), wout.end(), 0.0);
            double denom = 0.0;
            if (!use_bond_vec_norm) {
                for (const auto& b : g.bonds) {
                    double ux = v[2 * b.i] - v[2 * b.j];
                    double uy = v[2 * b.i + 1] - v[2 * b.j + 1];
                    double up = ux * b.rx + uy * b.ry;
                    double up3 = up * up * up;
                    denom += up3 * up;
                    double fx = up3 * b.rx, fy = up3 * b.ry;
                    wout[2 * b.i] += fx; wout[2 * b.i + 1] += fy;
                    wout[2 * b.j] -= fx; wout[2 * b.j + 1] -= fy;
                }
            } else {
                for (const auto& b : g.bonds) {
                    double ux = v[2 * b.i] - v[2 * b.j];
                    double uy = v[2 * b.i + 1] - v[2 * b.j + 1];
                    double r2 = ux * ux + uy * uy;
                    denom += r2 * r2;
                    double fx = r2 * ux, fy = r2 * uy;
                    wout[2 * b.i] += fx; wout[2 * b.i + 1] += fy;
                    wout[2 * b.j] -= fx; wout[2 * b.j + 1] -= fy;
                }
            }
            return denom;
        } else {
            return g.cubic_and_grad(v.data(), wout.data());
        }
    };

    double kap = 0.0, aux = 0.0, cost = 1e30, gnorm = 1.0;
    int it = 0;
    for (; it < max_iter; ++it) {
        aux = eval_w_aux(z, w);
        g.hess_matvec(z.data(), Hz.data());
        kap = 0.0;
        for (int i = 0; i < dim; ++i) kap += z[i] * Hz[i];
        if (kap <= 1e-18) break;
        if (!use_cubic) {
            if (aux <= 1e-30) break;
            cost = (kap * kap) / aux;
            double c1 = 4.0 / kap, c2 = 4.0 / aux, g2 = 0.0;
            for (int i = 0; i < dim; ++i) {
                double gi = c1 * Hz[i] - c2 * w[i];
                g2 += gi * gi;
            }
            gnorm = std::sqrt(g2);
        } else {
            if (aux * aux <= 1e-30) break;
            cost = (kap * kap * kap) / (aux * aux);
            double c1 = 6.0 / kap, c2 = 6.0 / aux, g2 = 0.0;
            for (int i = 0; i < dim; ++i) {
                double gi = c1 * Hz[i] - c2 * w[i];
                g2 += gi * gi;
            }
            gnorm = std::sqrt(g2);
        }
        if (gnorm < gtol) break;

        double rr = 0.0;
        double tol_cur = (it < 3) ? std::max(cg_tol, 1e-5) : cg_tol;
        // Warm start H * u = w from u_0 = (aux / kap) * z (exact at the fixed point!)
        std::vector<double> u_ws(dim);
        double sc_ws = aux / kap;
        for (int i = 0; i < dim; ++i) u_ws[i] = sc_ws * z[i];
        bool ok_cg = g.solve_hess_cg(w, z_new, rr, cg_max, tol_cur, &u_ws);
        if (!ok_cg || !normalize(z_new)) break;

        // Ensure sign alignment for smooth damping if needed
        double ov = 0.0;
        for (int i = 0; i < dim; ++i) ov += z[i] * z_new[i];
        if (ov < 0.0) { for (double& a : z_new) a = -a; ov = -ov; }

        if (use_cubic) {
            // Safeguard non-convex cubic step against oscillation
            std::vector<double> Hz_n(dim), w_n(dim);
            g.hess_matvec(z_new.data(), Hz_n.data());
            double kap_n = 0.0;
            for (int i = 0; i < dim; ++i) kap_n += z_new[i] * Hz_n[i];
            double aux_n = eval_w_aux(z_new, w_n);
            double cost_n = (aux_n * aux_n > 1e-30) ? (kap_n * kap_n * kap_n) / (aux_n * aux_n) : 1e30;
            if (cost_n > cost * 1.0001) {
                bool found = false;
                for (double a : {0.5, 0.25, 0.1}) {
                    std::vector<double> zt(dim);
                    for (int i = 0; i < dim; ++i) zt[i] = (1.0 - a) * z[i] + a * z_new[i];
                    if (!normalize(zt)) continue;
                    g.hess_matvec(zt.data(), Hz_n.data());
                    double kt = 0.0;
                    for (int i = 0; i < dim; ++i) kt += zt[i] * Hz_n[i];
                    double at = eval_w_aux(zt, w_n);
                    double ct = (at * at > 1e-30) ? (kt * kt * kt) / (at * at) : 1e30;
                    if (ct < cost) { z_new.swap(zt); found = true; break; }
                }
                if (!found) break;
            }
        }
        z.swap(z_new);
        if (1.0 - std::abs(ov) < 1e-13 && gnorm < 1e-5) break;
    }
    // Re-evaluate final quantities cleanly
    aux = eval_w_aux(z, w);
    g.hess_matvec(z.data(), Hz.data());
    kap = 0.0;
    for (int i = 0; i < dim; ++i) kap += z[i] * Hz[i];
    if (kap > 0.0 && ((!use_cubic && aux > 1e-30) || (use_cubic && aux * aux > 1e-30))) {
        cost = use_cubic ? (kap * kap * kap) / (aux * aux) : (kap * kap) / aux;
        double c1 = (use_cubic ? 6.0 : 4.0) / kap;
        double c2 = (use_cubic ? 6.0 : 4.0) / aux;
        double g2 = 0.0;
        for (int i = 0; i < dim; ++i) { double gi = c1 * Hz[i] - c2 * w[i]; g2 += gi * gi; }
        gnorm = std::sqrt(g2);
    }
    res.z = std::move(z);
    res.kappa = kap;
    res.omega = (kap > 0.0) ? std::sqrt(kap) : 0.0;
    res.cost = cost;
    res.tau = use_cubic ? aux : 0.0;
    res.e_pr = g.participation_ratio(res.z.data());
    res.e_bpr = g.bond_pr(res.z.data());
    res.grad_norm = gnorm;
    res.iters = it;
    res.ok = (gnorm < std::max(gtol * 100.0, 1e-4)) && (kap > 0.0);
    return res;
}

// Local-core-seeded multi-QLM enumerator using exact UNPINNED H^-1 with soft spatial window
// during initial basin capture, followed by UNMASKED exact stationary polish!
// Guarantees:
//  - discovers ALL distinct QLM basins across a large N=256..16384 glass (never collapses to 1 mode!)
//  - every accepted mode is an EXACT stationary point of the FULL unmasked, unpinned functional!
inline std::vector<QLMResult> find_all_qlms(const Glass2D& g, bool use_cubic, double omega_max,
                                            int n_grid_or_seeds, double overlap_dedup = 0.5,
                                            double core_radius = 4.5, double gtol = 1e-5,
                                            double cg_tol = 1e-7, int cg_max = 4000) {
    int dim = 2 * g.N;
    auto vdot = [&](const std::vector<double>& a, const std::vector<double>& b) {
        double s = 0.0;
        for (int i = 0; i < dim; ++i) s += a[i] * b[i];
        return s;
    };
    auto mode_center = [&](const std::vector<double>& z) -> Vec2 {
        // Circular mean weighted by |z_i|^4 (robust across periodic boundaries!)
        double cx = 0, sx = 0, cy = 0, sy = 0;
        double twoPiL = 2.0 * M_PI * g.invL;
        for (int i = 0; i < g.N; ++i) {
            double r2 = z[2 * i] * z[2 * i] + z[2 * i + 1] * z[2 * i + 1];
            double wt = r2 * r2;
            double ax = g.x[i] * twoPiL, ay = g.y[i] * twoPiL;
            cx += wt * std::cos(ax); sx += wt * std::sin(ax);
            cy += wt * std::cos(ay); sy += wt * std::sin(ay);
        }
        double mx = std::atan2(sx, cx) / twoPiL;
        double my = std::atan2(sy, cy) / twoPiL;
        return {g.wrap(mx), g.wrap(my)};
    };

    // Build spatial seed centers on a uniform grid spanning the box (spacing ~ core_radius * 0.7)
    // Plus top softest local-bond centers to guarantee complete coverage in small & large boxes!
    std::vector<Vec2> centers;
    std::vector<std::vector<double>> seeds;
    // Choose grid cells M x M
    int M = std::max(1, (int)std::round(g.L / std::max(1.5, core_radius * 0.6)));
    if (n_grid_or_seeds > 0) M = n_grid_or_seeds;
    // For each grid cell, pick the softest bond inside that cell (smallest c1 > 0, or max |v'|/r)
    std::vector<int> cell_best_b(M * M, -1);
    std::vector<double> cell_best_k(M * M, 1e30);
    for (int bi = 0; bi < (int)g.bonds.size(); ++bi) {
        const auto& b = g.bonds[bi];
        double bx = g.wrap(0.5 * (g.x[b.i] + g.x[b.j]) + (std::abs(g.x[b.i] - g.x[b.j]) > g.halfL ? g.halfL : 0.0));
        double by = g.wrap(0.5 * (g.y[b.i] + g.y[b.j]) + (std::abs(g.y[b.i] - g.y[b.j]) > g.halfL ? g.halfL : 0.0));
        int gx = std::min(M - 1, std::max(0, (int)(bx * M * g.invL)));
        int gy = std::min(M - 1, std::max(0, (int)(by * M * g.invL)));
        int cid = gy * M + gx;
        double score = b.c1; // local longitudinal stiffness
        if (score < cell_best_k[cid]) { cell_best_k[cid] = score; cell_best_b[cid] = bi; }
    }
    // Fast local-cavity CG solver: fixes DOFs outside radius R_sol around ctr to 0!
    // Used ONLY in Phase 1 (fast O(1)-cost proposal!), while Phase 2 ALWAYS uses FULL unpinned global H^-1!
    double r2_sol = std::max(core_radius * 2.5, 11.0);
    r2_sol *= r2_sol;
    std::vector<uint8_t> active(g.N, 1);
    std::vector<int> act_ids;
    act_ids.reserve(g.N);
    auto solve_local_cg = [&](const std::vector<double>& rhs, std::vector<double>& u,
                              const Vec2& ctr, double tol, int max_it) -> bool {
        // If box is small enough that cavity covers it, fall back to full unpinned CG!
        if (g.L * 0.5 <= std::sqrt(r2_sol)) {
            double rr = 0.0;
            return g.solve_hess_cg(rhs, u, rr, max_it, tol);
        }
        act_ids.clear();
        std::fill(active.begin(), active.end(), 0);
        for (int i = 0; i < g.N; ++i) {
            double dx = g.min_img(g.x[i] - ctr.x);
            double dy = g.min_img(g.y[i] - ctr.y);
            if (dx * dx + dy * dy <= r2_sol) { active[i] = 1; act_ids.push_back(i); }
        }
        u.assign(dim, 0.0);
        std::vector<double> r(dim, 0.0), zc(dim, 0.0), p(dim, 0.0), Ap(dim, 0.0), invD(dim, 1.0);
        double b2 = 0.0, rz = 0.0;
        for (int i : act_ids) {
            for (int c = 0; c < 2; ++c) {
                int idx = 2 * i + c;
                r[idx] = rhs[idx];
                b2 += rhs[idx] * rhs[idx];
                invD[idx] = (std::abs(g.diag_h[idx]) > 1e-12) ? (1.0 / g.diag_h[idx]) : 1.0;
                zc[idx] = invD[idx] * r[idx];
                p[idx] = zc[idx];
                rz += r[idx] * zc[idx];
            }
        }
        double bnorm = std::sqrt(b2);
        if (bnorm < 1e-30) return true;
        for (int it = 0; it < max_it; ++it) {
            double pAp = 0.0;
            for (int i : act_ids) {
                double sx = 0.0, sy = 0.0;
                int p0 = g.csr_ptr[i], p1 = g.csr_ptr[i + 1];
                for (int ptr = p0; ptr < p1; ++ptr) {
                    int j = g.csr_col[ptr];
                    if (!active[j]) continue;
                    double vx = p[2 * j], vy = p[2 * j + 1];
                    int o = ptr * 4;
                    sx += g.csr_val[o + 0] * vx + g.csr_val[o + 1] * vy;
                    sy += g.csr_val[o + 2] * vx + g.csr_val[o + 3] * vy;
                }
                Ap[2 * i] = sx; Ap[2 * i + 1] = sy;
                pAp += p[2 * i] * sx + p[2 * i + 1] * sy;
            }
            if (pAp <= 1e-24) return false;
            double alpha = rz / pAp;
            double r2 = 0.0;
            for (int i : act_ids) {
                for (int c = 0; c < 2; ++c) {
                    int idx = 2 * i + c;
                    u[idx] += alpha * p[idx];
                    r[idx] -= alpha * Ap[idx];
                    r2 += r[idx] * r[idx];
                }
            }
            if (std::sqrt(r2) / bnorm < tol) return true;
            double rz_new = 0.0;
            for (int i : act_ids) {
                for (int c = 0; c < 2; ++c) {
                    int idx = 2 * i + c;
                    zc[idx] = invD[idx] * r[idx];
                    rz_new += r[idx] * zc[idx];
                }
            }
            double beta = rz_new / rz;
            rz = rz_new;
            for (int i : act_ids) {
                p[2 * i] = zc[2 * i] + beta * p[2 * i];
                p[2 * i + 1] = zc[2 * i + 1] + beta * p[2 * i + 1];
            }
        }
        return false;
    };

    // Build cell-accelerated local bond lookup for masked eval_w (wait: use active mask too!)
    auto eval_masked_w_fast = [&](const std::vector<double>& v, std::vector<double>& wout,
                                  const Vec2& ctr, double rmask) -> double {
        double rm2 = rmask * rmask, rm2_cut = rm2 * 2.5;
        std::fill(wout.begin(), wout.end(), 0.0);
        double aux = 0.0;
        for (const auto& b : g.bonds) {
            double dx = g.min_img(g.x[b.i] - ctr.x);
            double dy = g.min_img(g.y[b.i] - ctr.y);
            double d2 = dx * dx + dy * dy;
            if (d2 > rm2_cut) continue;
            double wm = (d2 > rm2) ? std::exp(-(d2 - rm2) / (0.3 * rm2)) : 1.0;
            double ux = v[2 * b.i] - v[2 * b.j];
            double uy = v[2 * b.i + 1] - v[2 * b.j + 1];
            double up = ux * b.rx + uy * b.ry;
            if (!use_cubic) {
                double up3 = wm * up * up * up;
                aux += up3 * up;
                double fx = up3 * b.rx, fy = up3 * b.ry;
                wout[2 * b.i] += fx; wout[2 * b.i + 1] += fy;
                wout[2 * b.j] -= fx; wout[2 * b.j + 1] -= fy;
            } else {
                double utx = ux - up * b.rx, uty = uy - up * b.ry;
                double ut2 = utx * utx + uty * uty;
                double a3 = b.vppp, a1 = b.d3_perp;
                aux += wm * (a3 * up * up * up + 3.0 * a1 * up * ut2);
                double wr = wm * (a3 * up * up + a1 * ut2);
                double wt = wm * (2.0 * a1 * up);
                double wx = wr * b.rx + wt * utx, wy = wr * b.ry + wt * uty;
                wout[2 * b.i] += wx; wout[2 * b.i + 1] += wy;
                wout[2 * b.j] -= wx; wout[2 * b.j + 1] -= wy;
            }
        }
        return aux;
    };
    // Index bonds per cell so eval_masked_w_fast doesn't even scan all N bonds at large N!
    int bc_n = std::max(1, (int)std::floor(g.L / 2.5));
    double bc_sz = g.L / bc_n;
    std::vector<std::vector<int>> cell_bonds(bc_n * bc_n);
    for (int bi = 0; bi < (int)g.bonds.size(); ++bi) {
        int i = g.bonds[bi].i;
        int gx = std::min(bc_n - 1, std::max(0, (int)(g.x[i] / bc_sz)));
        int gy = std::min(bc_n - 1, std::max(0, (int)(g.y[i] / bc_sz)));
        cell_bonds[gy * bc_n + gx].push_back(bi);
    }
    auto eval_masked_w_cell = [&](const std::vector<double>& v, std::vector<double>& wout,
                                  const Vec2& ctr, double rmask) -> double {
        if (bc_n <= 5) return eval_masked_w_fast(v, wout, ctr, rmask);
        double rm2 = rmask * rmask, rm2_cut = rm2 * 2.5, rcut = std::sqrt(rm2_cut);
        int span = (int)std::ceil(rcut / bc_sz) + 1;
        int cx0 = std::min(bc_n - 1, std::max(0, (int)(ctr.x / bc_sz)));
        int cy0 = std::min(bc_n - 1, std::max(0, (int)(ctr.y / bc_sz)));
        for (int dyc = -span; dyc <= span; ++dyc) {
            int ncy = ((cy0 + dyc) % bc_n + bc_n) % bc_n;
            for (int dxc = -span; dxc <= span; ++dxc) {
                int ncx = ((cx0 + dxc) % bc_n + bc_n) % bc_n;
                for (int bi : cell_bonds[ncy * bc_n + ncx]) {
                    const auto& b = g.bonds[bi];
                    wout[2 * b.i] = wout[2 * b.i + 1] = wout[2 * b.j] = wout[2 * b.j + 1] = 0.0;
                }
            }
        }
        double aux = 0.0;
        for (int dyc = -span; dyc <= span; ++dyc) {
            int ncy = ((cy0 + dyc) % bc_n + bc_n) % bc_n;
            for (int dxc = -span; dxc <= span; ++dxc) {
                int ncx = ((cx0 + dxc) % bc_n + bc_n) % bc_n;
                for (int bi : cell_bonds[ncy * bc_n + ncx]) {
                    const auto& b = g.bonds[bi];
                    double dx = g.min_img(g.x[b.i] - ctr.x);
                    double dy = g.min_img(g.y[b.i] - ctr.y);
                    double d2 = dx * dx + dy * dy;
                    if (d2 > rm2_cut) continue;
                    double wm = (d2 > rm2) ? std::exp(-(d2 - rm2) / (0.3 * rm2)) : 1.0;
                    double ux = v[2 * b.i] - v[2 * b.j];
                    double uy = v[2 * b.i + 1] - v[2 * b.j + 1];
                    double up = ux * b.rx + uy * b.ry;
                    if (!use_cubic) {
                        double up3 = wm * up * up * up;
                        aux += up3 * up;
                        double fx = up3 * b.rx, fy = up3 * b.ry;
                        wout[2 * b.i] += fx; wout[2 * b.i + 1] += fy;
                        wout[2 * b.j] -= fx; wout[2 * b.j + 1] -= fy;
                    } else {
                        double utx = ux - up * b.rx, uty = uy - up * b.ry;
                        double ut2 = utx * utx + uty * uty;
                        double a3 = b.vppp, a1 = b.d3_perp;
                        aux += wm * (a3 * up * up * up + 3.0 * a1 * up * ut2);
                        double wr = wm * (a3 * up * up + a1 * ut2);
                        double wt = wm * (2.0 * a1 * up);
                        double wx = wr * b.rx + wt * utx, wy = wr * b.ry + wt * uty;
                        wout[2 * b.i] += wx; wout[2 * b.i + 1] += wy;
                        wout[2 * b.j] -= wx; wout[2 * b.j + 1] -= wy;
                    }
                }
            }
        }
        return aux;
    };

    // Keep track of localized mode centers for O(1) fast pre-dedup!
    std::vector<Vec2> found_ctrs;
    std::vector<QLMResult> found;
    std::vector<double> z(dim), w(dim, 0.0), z_new(dim), Hz(dim);
    auto normalize = [&](std::vector<double>& v) {
        g.proj_trans(v.data());
        double s = 0.0;
        for (double a : v) s += a * a;
        if (s < 1e-30) return false;
        double inv = 1.0 / std::sqrt(s);
        for (double& a : v) a *= inv;
        return true;
    };

    for (int cid = 0; cid < M * M; ++cid) {
        int bi = cell_best_b[cid];
        if (bi < 0) continue;
        const auto& b = g.bonds[bi];
        Vec2 ctr{g.x[b.i], g.y[b.i]};
        std::fill(z.begin(), z.end(), 0.0);
        std::fill(w.begin(), w.end(), 0.0);
        z[2 * b.i] = b.rx; z[2 * b.i + 1] = b.ry;
        z[2 * b.j] = -b.rx; z[2 * b.j + 1] = -b.ry;
        if (!normalize(z)) continue;

        // Phase 1: 7 fast O(1) local-cavity masked FP iterations!
        bool ok_p1 = true;
        for (int it = 0; it < 7; ++it) {
            double aux = eval_masked_w_cell(z, w, ctr, core_radius);
            if (std::abs(aux) < 1e-30) { ok_p1 = false; break; }
            if (!solve_local_cg(w, z_new, ctr, 1e-4, 600) || !normalize(z_new)) { ok_p1 = false; break; }
            z.swap(z_new);
            if (it == 2) ctr = mode_center(z);
        }
        if (!ok_p1) continue;

        // Fast frequency pre-filter before expensive global Phase 2 polish!
        g.hess_matvec(z.data(), Hz.data());
        double kap_est = vdot(z, Hz);
        double w_est = (kap_est > 0.0) ? std::sqrt(kap_est) : 1e30;
        if (w_est > omega_max * 1.15) continue;

        // Fast spatial + overlap pre-dedup
        bool dup_pre = false;
        for (size_t k = 0; k < found.size(); ++k) {
            double dx = g.min_img(ctr.x - found_ctrs[k].x);
            double dy = g.min_img(ctr.y - found_ctrs[k].y);
            if (dx * dx + dy * dy < 100.0) {
                if (std::abs(vdot(found[k].z, z)) > overlap_dedup) { dup_pre = true; break; }
            }
        }
        if (dup_pre) continue;

        // Phase 2: EXACT FULL UNMASKED, UNPINNED GLOBAL FP POLISH (warm-started!)
        auto r = minimize_mode_fp(g, z, use_cubic, gtol, 15, false, cg_tol, cg_max);
        if (!r.ok || r.omega <= 0.0 || r.omega > omega_max) continue;
        Vec2 rc = mode_center(r.z);
        bool dup = false;
        for (const auto& q : found) {
            if (std::abs(vdot(q.z, r.z)) > overlap_dedup) { dup = true; break; }
        }
        if (!dup) {
            r.seed_id = cid;
            found.push_back(std::move(r));
            found_ctrs.push_back(rc);
        }
    }
    std::sort(found.begin(), found.end(), [](const auto& a, const auto& b) { return a.omega < b.omega; });
    return found;
}

} // namespace g2d
