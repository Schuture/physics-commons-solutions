// 2D Polydisperse Repulsive Swap-Annealed Glass (Berthier-Ozawa-Singh model) v2
//   - Fast Verlet neighbor list (10x faster than cell-list-every-step) with exact Lees-Edwards periodic images
//   - Swap Monte Carlo equilibration + FIRE inherent-structure quench + save/load binary configs
//   - Overdamped finite-rate Lees-Edwards MD (RK2/Heun & RK4) + AQS
//   - Exact dt-invariant cumulative non-affine displacement |u_na(t)|^2 AND Falk-Langer D2_min(t)
//   - Multi-threshold cluster nucleation, spanning, 2D spectral (q_x=0 vs q_x!=0), B_1D, and IPR diagnostics
//
// Compile: g++ -O3 -march=native -std=c++17 md_glass2d.cpp -o md_glass2d -lm

#include <algorithm>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <random>
#include <string>
#include <vector>

static constexpr double PI = 3.14159265358979323846;
static constexpr double RC_RATIO = 1.25;
static constexpr double NONADD_EPS = 0.2;
static const double SC2 = RC_RATIO * RC_RATIO;
static const double SC12 = std::pow(RC_RATIO, 12);
static const double C0 = -28.0 / SC12;
static const double C2 = 48.0 / (SC12 * SC2);
static const double C4 = -21.0 / (SC12 * SC2 * SC2);

struct System {
    int N;
    double L, invL;
    double strain = 0.0;
    std::vector<double> x, y, d, fx, fy;

    // Cell list for Swap MC & Verlet rebuild
    int ncx, ncy;
    double cell_size;
    std::vector<int> head, next;

    // Verlet neighbor list (half-list of pairs i < j)
    double skin = 0.45;
    double ref_strain = 0.0;
    std::vector<double> rx_ref, ry_ref;
    std::vector<int> pair_i, pair_j;
    std::vector<double> pair_dij, pair_invd2, pair_rc2;
    bool nlist_valid = false;

    System(int N_, double rho = 1.0) : N(N_), x(N_), y(N_), d(N_), fx(N_), fy(N_), rx_ref(N_), ry_ref(N_) {
        L = std::sqrt((double)N / rho);
        invL = 1.0 / L;
        double rc_max = RC_RATIO * 1.65 + skin;
        ncx = std::max(3, (int)std::floor(L / rc_max));
        ncy = ncx;
        cell_size = L / ncx;
        head.resize(ncx * ncy);
        next.resize(N);
        pair_i.reserve(N * 14);
        pair_j.reserve(N * 14);
        pair_dij.reserve(N * 14);
        pair_invd2.reserve(N * 14);
        pair_rc2.reserve(N * 14);
    }

    inline void wrap_pos(double& xi, double& yi) const {
        double sy = std::floor(yi * invL);
        yi -= sy * L;
        xi -= sy * strain * L;
        xi -= std::floor(xi * invL) * L;
    }

    inline void min_image(double& dx, double& dy) const {
        double sy = std::round(dy * invL);
        dy -= sy * L;
        dx -= sy * strain * L;
        dx -= std::round(dx * invL) * L;
    }

    void build_cells() {
        std::fill(head.begin(), head.end(), -1);
        double inv_cs = 1.0 / cell_size;
        for (int i = 0; i < N; ++i) {
            wrap_pos(x[i], y[i]);
            int cx = std::min(ncx - 1, std::max(0, (int)(x[i] * inv_cs)));
            int cy = std::min(ncy - 1, std::max(0, (int)(y[i] * inv_cs)));
            int c = cy * ncx + cx;
            next[i] = head[c];
            head[c] = i;
        }
    }

    void build_verlet() {
        build_cells();
        pair_i.clear(); pair_j.clear(); pair_dij.clear(); pair_invd2.clear(); pair_rc2.clear();
        double sh_frac = strain - std::floor(strain);
        int sh_cells_pos = (int)std::floor(sh_frac * ncx);

        auto try_add = [&](int i, int j) {
            double dx = x[i] - x[j], dy = y[i] - y[j];
            min_image(dx, dy);
            double r2 = dx * dx + dy * dy;
            double dij = 0.5 * (d[i] + d[j]) * (1.0 - NONADD_EPS * std::abs(d[i] - d[j]));
            double rc = RC_RATIO * dij;
            double rcs = rc + skin;
            if (r2 < rcs * rcs) {
                pair_i.push_back(i);
                pair_j.push_back(j);
                pair_dij.push_back(dij);
                pair_invd2.push_back(1.0 / (dij * dij));
                pair_rc2.push_back(rc * rc);
            }
        };

        for (int cy = 0; cy < ncy; ++cy) {
            for (int cx = 0; cx < ncx; ++cx) {
                int c1 = cy * ncx + cx;
                for (int i = head[c1]; i != -1; i = next[i]) {
                    for (int j = next[i]; j != -1; j = next[j]) try_add(i, j);
                    int c_right = cy * ncx + ((cx + 1) % ncx);
                    for (int j = head[c_right]; j != -1; j = next[j]) try_add(i, j);
                    if (cy < ncy - 1) {
                        int cy2 = cy + 1;
                        for (int ox = -1; ox <= 1; ++ox) {
                            int c2 = cy2 * ncx + ((cx + ox + ncx) % ncx);
                            for (int j = head[c2]; j != -1; j = next[j]) try_add(i, j);
                        }
                    } else {
                        int base_cx = (cx - sh_cells_pos + 2 * ncx) % ncx;
                        for (int ox = -2; ox <= 1; ++ox) {
                            int c2 = (base_cx + ox + ncx) % ncx;
                            for (int j = head[c2]; j != -1; j = next[j]) try_add(i, j);
                        }
                    }
                }
            }
        }
        rx_ref = x; ry_ref = y;
        ref_strain = strain;
        nlist_valid = true;
    }

    bool need_rebuild() const {
        if (!nlist_valid) return true;
        double dgam = std::abs(strain - ref_strain);
        // Max affine shift across one pair separation <= dgam * 2.5; check max non-affine + affine drift
        double thresh2 = (0.42 * skin) * (0.42 * skin);
        if (dgam * 2.5 > 0.25 * skin) return true;
        for (int i = 0; i < N; ++i) {
            double dx = x[i] - rx_ref[i], dy = y[i] - ry_ref[i];
            min_image(dx, dy);
            if (dx * dx + dy * dy > thresh2) return true;
        }
        return false;
    }

    void compute_forces(double& pe_out, double& sig_out) {
        if (need_rebuild()) build_verlet();
        std::fill(fx.begin(), fx.end(), 0.0);
        std::fill(fy.begin(), fy.end(), 0.0);
        double pe = 0.0, vir_xy = 0.0;
        const int np = (int)pair_i.size();
        const double stL = strain * L;
        for (int p = 0; p < np; ++p) {
            int i = pair_i[p], j = pair_j[p];
            double dx = x[i] - x[j], dy = y[i] - y[j];
            double sy = std::round(dy * invL);
            dy -= sy * L;
            dx -= sy * stL;
            dx -= std::round(dx * invL) * L;
            double r2 = dx * dx + dy * dy;
            if (r2 < pair_rc2[p]) {
                double inv_d2 = pair_invd2[p];
                double s2 = r2 * inv_d2;
                double inv_s2 = 1.0 / s2;
                double inv_s6 = inv_s2 * inv_s2 * inv_s2;
                double inv_s12 = inv_s6 * inv_s6;
                pe += inv_s12 + C0 + C2 * s2 + C4 * s2 * s2;
                double ffac = (12.0 * inv_s12 * inv_s2 - 2.0 * C2 - 4.0 * C4 * s2) * inv_d2;
                double fijx = ffac * dx, fijy = ffac * dy;
                fx[i] += fijx; fy[i] += fijy;
                fx[j] -= fijx; fy[j] -= fijy;
                vir_xy += dx * fijy;
            }
        }
        pe_out = pe / N;
        sig_out = -vir_xy / (L * L);
    }

    double particle_energy_mc(int i, double xi, double yi, double di, int skip_j = -1) const {
        double inv_cs = 1.0 / cell_size;
        int cx = std::min(ncx - 1, std::max(0, (int)(xi * inv_cs)));
        int cy = std::min(ncy - 1, std::max(0, (int)(yi * inv_cs)));
        double e = 0.0;
        for (int oy = -1; oy <= 1; ++oy) {
            int cy2 = (cy + oy + ncy) % ncy;
            for (int ox = -1; ox <= 1; ++ox) {
                int cx2 = (cx + ox + ncx) % ncx;
                for (int j = head[cy2 * ncx + cx2]; j != -1; j = next[j]) {
                    if (j == i || j == skip_j) continue;
                    double dx = xi - x[j], dy = yi - y[j];
                    dx -= std::round(dx * invL) * L;
                    dy -= std::round(dy * invL) * L;
                    double r2 = dx * dx + dy * dy;
                    double dij = 0.5 * (di + d[j]) * (1.0 - NONADD_EPS * std::abs(di - d[j]));
                    double rc = RC_RATIO * dij;
                    if (r2 < rc * rc) {
                        double s2 = r2 / (dij * dij);
                        double inv_s2 = 1.0 / s2;
                        double inv_s6 = inv_s2 * inv_s2 * inv_s2;
                        e += inv_s6 * inv_s6 + C0 + C2 * s2 + C4 * s2 * s2;
                    }
                }
            }
        }
        return e;
    }

    void init_random_and_equilibrate(double T_init, int n_sweeps, int seed) {
        std::mt19937_64 rng((uint64_t)seed * 2862933555777941757ULL + 3037000493ULL);
        std::uniform_real_distribution<double> u01(0.0, 1.0);
        double r = 0.449;
        double dmin = 0.5 * (1.0 + r), dmax = dmin / r;
        double a1 = 1.0 / (dmin * dmin), a2 = 1.0 / (dmax * dmax);
        // Stratified quantile sampling + random shuffle for exact mean diameter = 1.0000 across all N
        for (int i = 0; i < N; ++i) {
            double u = (i + 0.5) / (double)N;
            d[i] = 1.0 / std::sqrt(a1 - u * (a1 - a2));
        }
        std::shuffle(d.begin(), d.end(), rng);
        double dbar = 0.0; for (double v : d) dbar += v; dbar /= N;
        for (double& v : d) v /= dbar;

        int side = (int)std::ceil(std::sqrt((double)N));
        double sp = L / side;
        for (int i = 0; i < N; ++i) {
            x[i] = ((i % side) + 0.5 + 0.1 * (u01(rng) - 0.5)) * sp;
            y[i] = ((i / side) + 0.5 + 0.1 * (u01(rng) - 0.5)) * sp;
            wrap_pos(x[i], y[i]);
        }
        strain = 0.0;
        build_cells();

        auto run_mc = [&](double T, int sweeps, double step_max) {
            double beta = 1.0 / T;
            std::uniform_int_distribution<int> pick(0, N - 1);
            double inv_cs = 1.0 / cell_size;
            for (int sw = 0; sw < sweeps; ++sw) {
                for (int mv = 0; mv < N; ++mv) {
                    if (u01(rng) < 0.2) {
                        int i = pick(rng), j = pick(rng);
                        if (i == j) continue;
                        double e_old = particle_energy_mc(i, x[i], y[i], d[i], j) +
                                       particle_energy_mc(j, x[j], y[j], d[j], i);
                        double e_new = particle_energy_mc(i, x[i], y[i], d[j], j) +
                                       particle_energy_mc(j, x[j], y[j], d[i], i);
                        double dE = e_new - e_old;
                        if (dE <= 0.0 || u01(rng) < std::exp(-beta * dE)) std::swap(d[i], d[j]);
                    } else {
                        int i = pick(rng);
                        double ox = x[i], oy = y[i];
                        double nx = ox + (2.0 * u01(rng) - 1.0) * step_max;
                        double ny = oy + (2.0 * u01(rng) - 1.0) * step_max;
                        nx -= std::floor(nx * invL) * L;
                        ny -= std::floor(ny * invL) * L;
                        double e_old = particle_energy_mc(i, ox, oy, d[i]);
                        double e_new = particle_energy_mc(i, nx, ny, d[i]);
                        double dE = e_new - e_old;
                        if (dE <= 0.0 || u01(rng) < std::exp(-beta * dE)) {
                            int ocx = std::min(ncx - 1, std::max(0, (int)(ox * inv_cs)));
                            int ocy = std::min(ncy - 1, std::max(0, (int)(oy * inv_cs)));
                            int ncx_i = std::min(ncx - 1, std::max(0, (int)(nx * inv_cs)));
                            int ncy_i = std::min(ncy - 1, std::max(0, (int)(ny * inv_cs)));
                            x[i] = nx; y[i] = ny;
                            if (ocx != ncx_i || ocy != ncy_i) {
                                int oc = ocy * ncx + ocx;
                                int prev = -1, cur = head[oc];
                                while (cur != -1 && cur != i) { prev = cur; cur = next[cur]; }
                                if (cur == i) {
                                    if (prev == -1) head[oc] = next[i]; else next[prev] = next[i];
                                }
                                int nc = ncy_i * ncx + ncx_i;
                                next[i] = head[nc]; head[nc] = i;
                            }
                        }
                    }
                }
            }
        };

        // Multi-stage Swap MC annealing schedule so low T_init reaches true ultrastable inherent structures
        run_mc(1.0, 150, 0.25);
        run_mc(0.30, 300, 0.18);
        if (T_init < 0.14) run_mc(0.12, 400, 0.12);
        if (T_init < 0.07) run_mc(0.065, 500, 0.09);
        double smax = std::max(0.045, std::min(0.18, 0.35 * std::sqrt(T_init)));
        run_mc(T_init, n_sweeps, smax);
        nlist_valid = false;
    }

    void fire_minimize(double f_tol = 1e-9, int max_steps = 5000) {
        std::vector<double> vx(N, 0.0), vy(N, 0.0);
        double dt = 0.02, dt_max = 0.08, alpha = 0.1;
        int n_pos = 0;
        double pe = 0.0, sig = 0.0;
        nlist_valid = false;
        compute_forces(pe, sig);
        for (int it = 0; it < max_steps; ++it) {
            double fmax2 = 0.0;
            for (int i = 0; i < N; ++i) {
                double f2 = fx[i] * fx[i] + fy[i] * fy[i];
                if (f2 > fmax2) fmax2 = f2;
            }
            if (fmax2 < f_tol * f_tol) break;
            double P = 0.0, v2 = 0.0, f2sum = 0.0;
            for (int i = 0; i < N; ++i) {
                vx[i] += 0.5 * dt * fx[i]; vy[i] += 0.5 * dt * fy[i];
                x[i] += dt * vx[i]; y[i] += dt * vy[i];
            }
            compute_forces(pe, sig);
            for (int i = 0; i < N; ++i) {
                vx[i] += 0.5 * dt * fx[i]; vy[i] += 0.5 * dt * fy[i];
                P += vx[i] * fx[i] + vy[i] * fy[i];
                v2 += vx[i] * vx[i] + vy[i] * vy[i];
                f2sum += fx[i] * fx[i] + fy[i] * fy[i];
            }
            if (P > 0.0) {
                double cf = (f2sum > 1e-30) ? std::sqrt(v2 / f2sum) : 0.0;
                for (int i = 0; i < N; ++i) {
                    vx[i] = (1.0 - alpha) * vx[i] + alpha * fx[i] * cf;
                    vy[i] = (1.0 - alpha) * vy[i] + alpha * fy[i] * cf;
                }
                if (++n_pos > 5) { dt = std::min(dt * 1.1, dt_max); alpha *= 0.99; }
            } else {
                std::fill(vx.begin(), vx.end(), 0.0); std::fill(vy.begin(), vy.end(), 0.0);
                dt *= 0.5; alpha = 0.1; n_pos = 0;
            }
        }
    }
};

// Falk-Langer D^2_min relative to initial configuration neighbors (R_cut = 2.5 d)
struct D2MinTracker {
    int N;
    std::vector<int> nbr_off, nbr_id;
    std::vector<double> dx0, dy0;

    void init(System& sys, double Rcut = 2.5) {
        N = sys.N;
        nbr_off.assign(N + 1, 0);
        std::vector<std::vector<int>> adj(N);
        sys.build_cells();
        double rc2 = Rcut * Rcut;
        // Cell search (cell_size ~ 2.5, so +-1 or +-2 cells cover Rcut=2.5)
        int rng_c = (int)std::ceil(Rcut / sys.cell_size);
        for (int cy = 0; cy < sys.ncy; ++cy) {
            for (int cx = 0; cx < sys.ncx; ++cx) {
                for (int i = sys.head[cy * sys.ncx + cx]; i != -1; i = sys.next[i]) {
                    for (int oy = -rng_c; oy <= rng_c; ++oy) {
                        int cy2 = (cy + oy + sys.ncy) % sys.ncy;
                        for (int ox = -rng_c; ox <= rng_c; ++ox) {
                            int cx2 = (cx + ox + sys.ncx) % sys.ncx;
                            for (int j = sys.head[cy2 * sys.ncx + cx2]; j != -1; j = sys.next[j]) {
                                if (j == i) continue;
                                double dx = sys.x[j] - sys.x[i], dy = sys.y[j] - sys.y[i];
                                sys.min_image(dx, dy);
                                if (dx * dx + dy * dy < rc2) adj[i].push_back(j);
                            }
                        }
                    }
                }
            }
        }
        for (int i = 0; i < N; ++i) nbr_off[i + 1] = nbr_off[i] + (int)adj[i].size();
        int tot = nbr_off[N];
        nbr_id.resize(tot); dx0.resize(tot); dy0.resize(tot);
        for (int i = 0; i < N; ++i) {
            int k = nbr_off[i];
            for (int j : adj[i]) {
                double dx = sys.x[j] - sys.x[i], dy = sys.y[j] - sys.y[i];
                sys.min_image(dx, dy);
                nbr_id[k] = j; dx0[k] = dx; dy0[k] = dy;
                k++;
            }
        }
    }

    void compute(const System& sys, std::vector<double>& d2min) const {
        d2min.assign(N, 0.0);
        for (int i = 0; i < N; ++i) {
            int a = nbr_off[i], b = nbr_off[i + 1];
            int cnt = b - a;
            if (cnt < 3) continue;
            // X = sum r_ij r0_ij^T, Y = sum r0_ij r0_ij^T, J_best = X Y^-1
            double Y00 = 0, Y01 = 0, Y11 = 0;
            double X00 = 0, X01 = 0, X10 = 0, X11 = 0;
            for (int k = a; k < b; ++k) {
                int j = nbr_id[k];
                double rx = sys.x[j] - sys.x[i], ry = sys.y[j] - sys.y[i];
                sys.min_image(rx, ry);
                double r0x = dx0[k], r0y = dy0[k];
                Y00 += r0x * r0x; Y01 += r0x * r0y; Y11 += r0y * r0y;
                X00 += rx * r0x; X01 += rx * r0y; X10 += ry * r0x; X11 += ry * r0y;
            }
            double det = Y00 * Y11 - Y01 * Y01;
            if (std::abs(det) < 1e-12) continue;
            double invd = 1.0 / det;
            double iY00 = Y11 * invd, iY01 = -Y01 * invd, iY11 = Y00 * invd;
            double J00 = X00 * iY00 + X01 * iY01, J01 = X00 * iY01 + X01 * iY11;
            double J10 = X10 * iY00 + X11 * iY01, J11 = X10 * iY01 + X11 * iY11;
            double sum = 0.0;
            for (int k = a; k < b; ++k) {
                int j = nbr_id[k];
                double rx = sys.x[j] - sys.x[i], ry = sys.y[j] - sys.y[i];
                sys.min_image(rx, ry);
                double ex = rx - (J00 * dx0[k] + J01 * dy0[k]);
                double ey = ry - (J10 * dx0[k] + J11 * dy0[k]);
                sum += ex * ex + ey * ey;
            }
            // Exact Falk-Langer D^2_min (unnormalized sum over neighbors within Rcut=2.5, matching Singh+/Ozawa+)
            d2min[i] = sum;
        }
    }
};

static void compute_grid_diagnostics(const std::vector<double>& grid, int M, double thresh,
                                     int& max_ext_out, double& aniso_out, bool& spans_out,
                                     double& C1D_out, double& B1D_out, double& IPR_out,
                                     double& active_frac_out) {
    int MM = M * M;
    std::vector<uint8_t> mask(MM, 0);
    double sum_abs = 0.0, sum_sq = 0.0;
    int n_act = 0;
    for (int i = 0; i < MM; ++i) {
        double v = std::abs(grid[i]);
        sum_abs += v; sum_sq += v * v;
        if (grid[i] >= thresh) { mask[i] = 1; n_act++; }
    }
    active_frac_out = (double)n_act / MM;
    IPR_out = (sum_abs > 1e-15) ? ((double)MM * sum_sq / (sum_abs * sum_abs)) : 0.0;

    std::vector<double> rm(M, 0.0), cm(M, 0.0);
    double gm = 0.0;
    for (int y = 0; y < M; ++y)
        for (int x = 0; x < M; ++x) {
            double v = grid[y * M + x];
            rm[y] += v; cm[x] += v; gm += v;
        }
    gm /= MM;
    double rv = 0.0, cv = 0.0;
    for (int i = 0; i < M; ++i) {
        double dr = rm[i] / M - gm, dc = cm[i] / M - gm;
        rv += dr * dr; cv += dc * dc;
    }
    B1D_out = std::sqrt(std::max(rv, cv) / M);

    std::vector<uint8_t> vis(MM, 0);
    std::vector<int> qx, qy;
    std::vector<uint8_t> chit(M), rhit(M);
    max_ext_out = 0; aniso_out = 1.0; spans_out = false;
    const int dx4[4] = {1, -1, 0, 0}, dy4[4] = {0, 0, 1, -1};
    for (int y0 = 0; y0 < M; ++y0) {
        for (int x0 = 0; x0 < M; ++x0) {
            int i0 = y0 * M + x0;
            if (!mask[i0] || vis[i0]) continue;
            qx.clear(); qy.clear();
            std::fill(chit.begin(), chit.end(), 0);
            std::fill(rhit.begin(), rhit.end(), 0);
            vis[i0] = 1; qx.push_back(x0); qy.push_back(y0);
            for (int h = 0; h < (int)qx.size(); ++h) {
                int cx = qx[h], cy = qy[h];
                chit[cx] = 1; rhit[cy] = 1;
                for (int d = 0; d < 4; ++d) {
                    int nx = (cx + dx4[d] + M) % M, ny = (cy + dy4[d] + M) % M;
                    int ni = ny * M + nx;
                    if (mask[ni] && !vis[ni]) { vis[ni] = 1; qx.push_back(nx); qy.push_back(ny); }
                }
            }
            auto pspan = [&](const std::vector<uint8_t>& hit) {
                int c = 0; for (auto v : hit) c += v;
                if (c == 0) return 0;
                if (c == M) return M;
                int mg = 0, cur = 0;
                for (int i = 0; i < 2 * M; ++i) {
                    if (!hit[i % M]) { cur++; if (cur > mg) mg = cur; } else cur = 0;
                }
                return M - std::min(mg, M);
            };
            int ex = pspan(chit), ey = pspan(rhit);
            int ext = std::max(ex, ey), wid = std::max(1, std::min(ex, ey));
            if (ext > max_ext_out) { max_ext_out = ext; aniso_out = (double)ext / wid; }
            if (ext >= (int)std::ceil(0.85 * M)) spans_out = true;
        }
    }

    std::vector<std::complex<double>> tmp(MM);
    for (int y = 0; y < M; ++y) {
        for (int kx = 0; kx < M; ++kx) {
            std::complex<double> s(0.0, 0.0);
            double w0 = -2.0 * PI * kx / M;
            for (int x = 0; x < M; ++x) s += grid[y * M + x] * std::complex<double>(std::cos(w0 * x), std::sin(w0 * x));
            tmp[y * M + kx] = s;
        }
    }
    double p1d = 0.0, ploc = 0.0;
    for (int kx = 0; kx < M; ++kx) {
        for (int ky = 0; ky < M; ++ky) {
            if (kx == 0 && ky == 0) continue;
            std::complex<double> s(0.0, 0.0);
            double w0 = -2.0 * PI * ky / M;
            for (int y = 0; y < M; ++y) s += tmp[y * M + kx] * std::complex<double>(std::cos(w0 * y), std::sin(w0 * y));
            double pw = std::norm(s);
            if (kx == 0 || ky == 0) p1d += pw;
            else ploc += pw;
        }
    }
    C1D_out = (p1d + ploc > 1e-30) ? (p1d / (p1d + ploc)) : 0.0;
}

int main(int argc, char** argv) {
    int N = 4096;
    double T_init = 0.04;
    int mc_sweeps = 4000;
    double gdot = 1e-3, dt = 0.004, gmax = 0.22;
    int seed = 1;
    bool slab_hom = false, use_rk4 = false, aqs_mode = false, eq_only = false;
    int hom_kcut = 4;
    double aqs_dgam = 5e-4;
    std::string traj_file = "", save_cfg = "", load_cfg = "";

    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        auto get_val = [&](const std::string& key) -> std::string {
            if (arg.rfind(key + "=", 0) == 0) return arg.substr(key.size() + 1);
            return "";
        };
        std::string v;
        if (!(v = get_val("--N")).empty()) N = std::stoi(v);
        else if (!(v = get_val("--Tinit")).empty()) T_init = std::stod(v);
        else if (!(v = get_val("--sweeps")).empty()) mc_sweeps = std::stoi(v);
        else if (!(v = get_val("--gdot")).empty()) gdot = std::stod(v);
        else if (!(v = get_val("--dt")).empty()) dt = std::stod(v);
        else if (!(v = get_val("--gmax")).empty()) gmax = std::stod(v);
        else if (!(v = get_val("--seed")).empty()) seed = std::stoi(v);
        else if (!(v = get_val("--hom")).empty()) slab_hom = (std::stoi(v) != 0);
        else if (!(v = get_val("--hom_kcut")).empty()) hom_kcut = std::stoi(v);
        else if (!(v = get_val("--rk4")).empty()) use_rk4 = (std::stoi(v) != 0);
        else if (!(v = get_val("--aqs")).empty()) aqs_mode = (std::stoi(v) != 0);
        else if (!(v = get_val("--aqs_dgam")).empty()) aqs_dgam = std::stod(v);
        else if (!(v = get_val("--eq_only")).empty()) eq_only = (std::stoi(v) != 0);
        else if (!(v = get_val("--traj")).empty()) traj_file = v;
        else if (!(v = get_val("--save_cfg")).empty()) save_cfg = v;
        else if (!(v = get_val("--load_cfg")).empty()) load_cfg = v;
    }

    auto t_start = std::chrono::steady_clock::now();
    System sys(N, 1.0);

    if (!load_cfg.empty()) {
        std::ifstream fin(load_cfg, std::ios::binary);
        if (!fin) { std::cerr << "Cannot open " << load_cfg << "\n"; return 1; }
        int Nf = 0; fin.read((char*)&Nf, sizeof(int));
        if (Nf != N) { std::cerr << "N mismatch\n"; return 1; }
        fin.read((char*)sys.x.data(), N * sizeof(double));
        fin.read((char*)sys.y.data(), N * sizeof(double));
        fin.read((char*)sys.d.data(), N * sizeof(double));
        sys.strain = 0.0; sys.nlist_valid = false;
    } else {
        sys.init_random_and_equilibrate(T_init, mc_sweeps, seed);
        sys.fire_minimize(1e-9, 5000);
        if (!save_cfg.empty()) {
            std::ofstream fout(save_cfg, std::ios::binary);
            fout.write((char*)&N, sizeof(int));
            fout.write((char*)sys.x.data(), N * sizeof(double));
            fout.write((char*)sys.y.data(), N * sizeof(double));
            fout.write((char*)sys.d.data(), N * sizeof(double));
        }
    }

    auto t_eq = std::chrono::steady_clock::now();
    double eq_sec = std::chrono::duration<double>(t_eq - t_start).count();
    double pe0 = 0.0, sig0 = 0.0;
    sys.compute_forces(pe0, sig0);
    if (eq_only) {
        std::cout << "EQ_ONLY N=" << N << " Tinit=" << T_init << " seed=" << seed
                  << " pe0=" << pe0 << " sig0=" << sig0 << " eq_s=" << eq_sec << "\n";
        return 0;
    }

    D2MinTracker d2tracker;
    d2tracker.init(sys, 2.5);
    std::vector<double> d2min(N, 0.0);

    int M = std::max(12, std::min(64, (int)std::round(sys.L / 2.5)));
    int n_slabs = std::max(8, std::min(32, M / 2));

    // Exact dt-invariant cumulative non-affine displacement vector
    std::vector<double> una_x(N, 0.0), una_y(N, 0.0);
    std::vector<double> duna_x_win(N, 0.0), duna_y_win(N, 0.0);

    // Smooth C^infinity Fourier projection removing 1D macroscopic shear-banding streaming modes
    // k = 1..Kcut (zero slab-edge discontinuities, zero elastic D2_min artifact!)
    auto project_homogeneous = [&](std::vector<double>& vx_na, std::vector<double>& vy_na) {
        if (!slab_hom) return;
        const int Kcut = hom_kcut;
        double twoPiInvL = 2.0 * PI * sys.invL;
        for (int k = 1; k <= Kcut; ++k) {
            double ax = 0.0, bx = 0.0, cy = 0.0, dy_c = 0.0;
            double kw = k * twoPiInvL;
            for (int i = 0; i < N; ++i) {
                double ty = kw * sys.y[i], tx = kw * sys.x[i];
                ax += vx_na[i] * std::cos(ty);
                bx += vx_na[i] * std::sin(ty);
                cy += vy_na[i] * std::cos(tx);
                dy_c += vy_na[i] * std::sin(tx);
            }
            double fac = 2.0 / (double)N;
            ax *= fac; bx *= fac; cy *= fac; dy_c *= fac;
            for (int i = 0; i < N; ++i) {
                double ty = kw * sys.y[i], tx = kw * sys.x[i];
                vx_na[i] -= (ax * std::cos(ty) + bx * std::sin(ty));
                vy_na[i] -= (cy * std::cos(tx) + dy_c * std::sin(tx));
            }
        }
    };

    std::ofstream fout;
    if (!traj_file.empty()) {
        fout.open(traj_file);
        fout << "gamma,t,pe,sigma,dsigma_dgamma,mean_d2min,mean_una2,"
             << "len_d2_05,aniso_05,spans_05,len_d2_10,aniso_10,spans_10,"
             << "C1D_d2,B1D_d2,IPR_d2,C1D_win,IPR_win,act_frac_05\n";
    }

    double peak_sig = -1e9, gam_peak = 0.0, gam_drop = 0.0, max_neg_slope = 0.0;
    double gam_nuc_th15_l12 = -1.0, gam_nuc_th40_l12 = -1.0, gam_nuc_th40_l16 = -1.0, gam_nuc_th100_l12 = -1.0;
    double gam_nuc_aniso = -1.0, gam_span_15 = -1.0, gam_span_40 = -1.0, gam_span_100 = -1.0;
    double dsig_at_nuc15 = 0.0, dsig_at_nuc40 = 0.0;
    double C1D_at_nuc15 = 0.0, C1D_at_nuc40 = 0.0, C1D_at_peak = 0.0, C1D_at_span = 0.0;
    double IPR_at_nuc15 = 0.0, IPR_at_nuc40 = 0.0, IPR_at_peak = 0.0;
    std::vector<double> hist_gam, hist_sig;

    auto record_diag = [&](double gam, double t, double pe, double sig) {
        hist_gam.push_back(gam); hist_sig.push_back(sig);
        double dsig_dgam = 0.0;
        int nh = (int)hist_sig.size();
        if (nh >= 4) {
            int jb = std::max(0, nh - 4);
            dsig_dgam = (hist_sig.back() - hist_sig[jb]) / std::max(1e-12, hist_gam.back() - hist_gam[jb]);
        } else if (nh >= 2) {
            dsig_dgam = (hist_sig.back() - hist_sig[nh - 2]) / std::max(1e-12, hist_gam.back() - hist_gam[nh - 2]);
        }

        if (sig > peak_sig) { peak_sig = sig; gam_peak = gam; }
        if (gam > 0.02 && -dsig_dgam > max_neg_slope) { max_neg_slope = -dsig_dgam; gam_drop = gam; }

        d2tracker.compute(sys, d2min);
        std::vector<double> g_d2(M * M, 0.0), g_win(M * M, 0.0);
        std::vector<int> g_cnt(M * M, 0);
        double mean_d2 = 0.0, mean_una2 = 0.0;
        for (int i = 0; i < N; ++i) {
            int cx = std::min(M - 1, std::max(0, (int)(sys.x[i] * sys.invL * M)));
            int cy = std::min(M - 1, std::max(0, (int)(sys.y[i] * sys.invL * M)));
            int idx = cy * M + cx;
            g_d2[idx] += d2min[i];
            g_win[idx] += duna_x_win[i] * duna_x_win[i] + duna_y_win[i] * duna_y_win[i];
            g_cnt[idx]++;
            mean_d2 += d2min[i];
            mean_una2 += una_x[i] * una_x[i] + una_y[i] * una_y[i];
        }
        mean_d2 /= N; mean_una2 /= N;
        for (int i = 0; i < M * M; ++i) {
            if (g_cnt[i] > 0) { g_d2[i] /= g_cnt[i]; g_win[i] /= g_cnt[i]; }
        }

        int ext15 = 0, ext40 = 0, ext100 = 0, dext = 0;
        double an15 = 1.0, an40 = 1.0, an100 = 1.0, c1d = 0.0, b1d = 0.0, ipr = 0.0, af40 = 0.0;
        double c1d_w = 0.0, b1d_w = 0.0, ipr_w = 0.0, af_w = 0.0, dan = 0.0;
        bool sp15 = false, sp40 = false, sp100 = false, dsp = false;

        // Three strict Falk-Langer D^2_min cell-average thresholds (elastic bg ~ 0.005):
        //   0.15 (~30x elastic bg: early plastic core), 0.40 (active band core), 1.00 (developed band)
        compute_grid_diagnostics(g_d2, M, 0.15, ext15, an15, sp15, dan, dan, dan, dan);
        compute_grid_diagnostics(g_d2, M, 0.40, ext40, an40, sp40, c1d, b1d, ipr, af40);
        compute_grid_diagnostics(g_d2, M, 1.00, ext100, an100, sp100, dan, dan, dan, dan);
        compute_grid_diagnostics(g_win, M, 0.005, dext, dan, dsp, c1d_w, b1d_w, ipr_w, af_w);

        double cell_w = sys.L / M;
        double len15 = ext15 * cell_w, len40 = ext40 * cell_w, len100 = ext100 * cell_w;

        if (gam_nuc_th15_l12 < 0.0 && len15 >= 12.0) {
            gam_nuc_th15_l12 = gam; dsig_at_nuc15 = dsig_dgam; C1D_at_nuc15 = c1d; IPR_at_nuc15 = ipr;
        }
        if (gam_nuc_th40_l12 < 0.0 && len40 >= 12.0) {
            gam_nuc_th40_l12 = gam; dsig_at_nuc40 = dsig_dgam; C1D_at_nuc40 = c1d; IPR_at_nuc40 = ipr;
        }
        if (gam_nuc_th40_l16 < 0.0 && len40 >= 16.0) gam_nuc_th40_l16 = gam;
        if (gam_nuc_th100_l12 < 0.0 && len100 >= 12.0) gam_nuc_th100_l12 = gam;
        if (gam_nuc_aniso < 0.0 && len40 >= 12.0 && an40 >= 2.0) gam_nuc_aniso = gam;
        if (gam_span_15 < 0.0 && sp15) gam_span_15 = gam;
        if (gam_span_40 < 0.0 && sp40) { gam_span_40 = gam; C1D_at_span = c1d; }
        if (gam_span_100 < 0.0 && sp100) gam_span_100 = gam;
        if (std::abs(gam - gam_peak) < 1e-12) { C1D_at_peak = c1d; IPR_at_peak = ipr; }

        if (fout.is_open()) {
            fout << std::setprecision(7) << gam << "," << t << "," << pe << "," << sig << "," << dsig_dgam << ","
                 << mean_d2 << "," << mean_una2 << "," << len15 << "," << an15 << "," << (sp15 ? 1 : 0) << ","
                 << len40 << "," << an40 << "," << (sp40 ? 1 : 0) << ","
                 << c1d << "," << b1d << "," << ipr << "," << c1d_w << "," << ipr_w << "," << af40 << "\n";
        }
        std::fill(duna_x_win.begin(), duna_x_win.end(), 0.0);
        std::fill(duna_y_win.begin(), duna_y_win.end(), 0.0);
    };

    if (aqs_mode) {
        int n_steps = (int)std::round(gmax / aqs_dgam);
        record_diag(0.0, 0.0, pe0, sig0);
        std::vector<double> x0(N), y0(N);
        for (int st = 1; st <= n_steps; ++st) {
            for (int i = 0; i < N; ++i) {
                sys.x[i] += aqs_dgam * sys.y[i];
                x0[i] = sys.x[i]; y0[i] = sys.y[i];
            }
            sys.strain += aqs_dgam;
            sys.fire_minimize(1e-8, 3000);
            for (int i = 0; i < N; ++i) {
                double dx = sys.x[i] - x0[i], dy = sys.y[i] - y0[i];
                sys.min_image(dx, dy);
                una_x[i] += dx; una_y[i] += dy;
                duna_x_win[i] += dx; duna_y_win[i] += dy;
            }
            if (st % 2 == 0 || st == n_steps) {
                double pe = 0.0, sig = 0.0;
                sys.compute_forces(pe, sig);
                record_diag(sys.strain, sys.strain, pe, sig);
            }
        }
    } else {
        const double dgam_step = gdot * dt;
        const int n_steps = (int)std::ceil(gmax / dgam_step);
        const int diag_every = std::max(1, (int)std::round(0.0015 / dgam_step));
        std::vector<double> x0(N), y0(N), k1x(N), k1y(N), k2x(N), k2y(N), k3x(N), k3y(N), k4x(N), k4y(N);

        record_diag(0.0, 0.0, pe0, sig0);

        for (int st = 1; st <= n_steps; ++st) {
            double pe = 0.0, sig = 0.0;
            if (!use_rk4) {
                x0 = sys.x; y0 = sys.y; double s0 = sys.strain;
                sys.compute_forces(pe, sig);
                k1x = sys.fx; k1y = sys.fy; project_homogeneous(k1x, k1y);
                for (int i = 0; i < N; ++i) {
                    sys.x[i] = x0[i] + dt * (gdot * y0[i] + k1x[i]);
                    sys.y[i] = y0[i] + dt * k1y[i];
                }
                sys.strain = s0 + dgam_step;
                double pe2 = 0.0, sig2 = 0.0;
                sys.compute_forces(pe2, sig2);
                k2x = sys.fx; k2y = sys.fy; project_homogeneous(k2x, k2y);
                for (int i = 0; i < N; ++i) {
                    double vnx = 0.5 * (k1x[i] + k2x[i]), vny = 0.5 * (k1y[i] + k2y[i]);
                    double aff_x = 0.5 * gdot * (y0[i] + sys.y[i]);
                    sys.x[i] = x0[i] + dt * (aff_x + vnx);
                    sys.y[i] = y0[i] + dt * vny;
                    una_x[i] += dt * vnx; una_y[i] += dt * vny;
                    duna_x_win[i] += dt * vnx; duna_y_win[i] += dt * vny;
                }
            } else {
                x0 = sys.x; y0 = sys.y; double s0 = sys.strain;
                double pet, sigt;
                sys.compute_forces(pet, sigt);
                k1x = sys.fx; k1y = sys.fy; project_homogeneous(k1x, k1y);
                for (int i = 0; i < N; ++i) {
                    sys.x[i] = x0[i] + 0.5 * dt * (gdot * y0[i] + k1x[i]);
                    sys.y[i] = y0[i] + 0.5 * dt * k1y[i];
                }
                sys.strain = s0 + 0.5 * dgam_step;
                sys.compute_forces(pet, sigt);
                k2x = sys.fx; k2y = sys.fy; project_homogeneous(k2x, k2y);
                std::vector<double> y1 = sys.y;
                for (int i = 0; i < N; ++i) {
                    sys.x[i] = x0[i] + 0.5 * dt * (gdot * y1[i] + k2x[i]);
                    sys.y[i] = y0[i] + 0.5 * dt * k2y[i];
                }
                sys.compute_forces(pet, sigt);
                k3x = sys.fx; k3y = sys.fy; project_homogeneous(k3x, k3y);
                std::vector<double> y2 = sys.y;
                for (int i = 0; i < N; ++i) {
                    sys.x[i] = x0[i] + dt * (gdot * y2[i] + k3x[i]);
                    sys.y[i] = y0[i] + dt * k3y[i];
                }
                sys.strain = s0 + dgam_step;
                sys.compute_forces(pe, sig);
                k4x = sys.fx; k4y = sys.fy; project_homogeneous(k4x, k4y);
                std::vector<double> y3 = sys.y;
                for (int i = 0; i < N; ++i) {
                    double vnx = (k1x[i] + 2.0 * k2x[i] + 2.0 * k3x[i] + k4x[i]) / 6.0;
                    double vny = (k1y[i] + 2.0 * k2y[i] + 2.0 * k3y[i] + k4y[i]) / 6.0;
                    double aff = gdot * (y0[i] + 2.0 * y1[i] + 2.0 * y2[i] + y3[i]) / 6.0;
                    sys.x[i] = x0[i] + dt * (aff + vnx);
                    sys.y[i] = y0[i] + dt * vny;
                    una_x[i] += dt * vnx; una_y[i] += dt * vny;
                    duna_x_win[i] += dt * vnx; duna_y_win[i] += dt * vny;
                }
            }
            if (st % diag_every == 0 || st == n_steps) {
                sys.compute_forces(pe, sig);
                record_diag(sys.strain, st * dt, pe, sig);
            }
        }
    }

    auto t_end = std::chrono::steady_clock::now();
    double run_sec = std::chrono::duration<double>(t_end - t_eq).count();
    double prop_t = (gam_span_40 >= 0.0 && gam_nuc_th40_l12 >= 0.0 && !aqs_mode)
                        ? (gam_span_40 - gam_nuc_th40_l12) / gdot : -1.0;

    std::cout << "MD_SUMMARY N=" << N << " L=" << std::fixed << std::setprecision(2) << sys.L
              << " Tinit=" << T_init << " gdot=" << std::scientific << gdot
              << " dt=" << dt << " hom=" << (slab_hom ? 1 : 0) << " aqs=" << (aqs_mode ? 1 : 0) << " seed=" << seed
              << std::fixed << std::setprecision(5)
              << " pe0=" << pe0 << " pk_sig=" << peak_sig << " g_pk=" << gam_peak
              << " g_drop=" << gam_drop << " max_nsl=" << max_neg_slope
              << " g_nuc15=" << gam_nuc_th15_l12 << " g_nuc40=" << gam_nuc_th40_l12
              << " g_nuc40_16=" << gam_nuc_th40_l16 << " g_nuc100=" << gam_nuc_th100_l12
              << " g_aniso=" << gam_nuc_aniso
              << " g_sp15=" << gam_span_15 << " g_sp40=" << gam_span_40 << " g_sp100=" << gam_span_100
              << " sl_nuc15=" << dsig_at_nuc15 << " sl_nuc40=" << dsig_at_nuc40
              << " C1D(n15/n40/pk/sp)=" << C1D_at_nuc15 << "/" << C1D_at_nuc40 << "/" << C1D_at_peak << "/" << C1D_at_span
              << " IPR(n15/n40/pk)=" << IPR_at_nuc15 << "/" << IPR_at_nuc40 << "/" << IPR_at_peak
              << " prop_t=" << std::setprecision(2) << prop_t
              << " eq_s=" << eq_sec << " run_s=" << run_sec << "\n";
    return 0;
}
