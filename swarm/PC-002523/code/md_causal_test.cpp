// Causal-Isolation & Stress-Drop Attribution Suite for the 2D Swap-Annealed Glass MD
// Exact same potential, Lees-Edwards Verlet list, RK2 integrator, and Falk-Langer D^2_min as md_glass2d.cpp.
//
// Protocol (--test=arrest):
//   1. Load equilibrated glass config (or equilibrate & save).
//   2. Run unperturbed overdamped shear until first D^2_min cluster crosses len >= len_thresh
//      at threshold th_nuc (default th_nuc=0.15, len_thresh=12.0), saving exact microscopic state.
//   3. Record nucleus morphology (active cell fraction, cluster concentration, anisotropy, orientation, line_center).
//   4. Continue from exact t_nuc state along 3 branches:
//      (a) ctrl       : unperturbed MD + exact incremental post-peak D^2_min & |du_na|^2 corridor attribution
//      (b) clamp_nuc  : enforce affine motion (v_na = 0) ONLY on particles in the nucleus cluster + R_pad halo
//      (c) clamp_rand : matched-geometry/size control patch shifted by (L/2, L/2) mod L
//
// Compile: g++ -O3 -march=native -std=c++17 md_causal_test.cpp -o md_causal_test -lm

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
    int ncx, ncy;
    double cell_size;
    std::vector<int> head, next;
    double skin = 0.45, ref_strain = 0.0;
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
        pair_i.reserve(N * 14); pair_j.reserve(N * 14);
        pair_dij.reserve(N * 14); pair_invd2.reserve(N * 14); pair_rc2.reserve(N * 14);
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
                pair_i.push_back(i); pair_j.push_back(j);
                pair_dij.push_back(dij); pair_invd2.push_back(1.0 / (dij * dij)); pair_rc2.push_back(rc * rc);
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
        rx_ref = x; ry_ref = y; ref_strain = strain; nlist_valid = true;
    }

    bool need_rebuild() const {
        if (!nlist_valid) return true;
        double dgam = std::abs(strain - ref_strain);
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
            dy -= sy * L; dx -= sy * stL;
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
};

struct D2MinTracker {
    int N = 0;
    std::vector<int> nbr_off, nbr_id;
    std::vector<double> dx0, dy0;

    void init(System& sys, double Rcut = 2.5) {
        N = sys.N;
        nbr_off.assign(N + 1, 0);
        std::vector<std::vector<int>> adj(N);
        sys.build_cells();
        double rc2 = Rcut * Rcut;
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
            if (b - a < 3) continue;
            double Y00 = 0, Y01 = 0, Y11 = 0, X00 = 0, X01 = 0, X10 = 0, X11 = 0;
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
            d2min[i] = sum;
        }
    }
};

struct GridCluster {
    int max_ext = 0;
    double aniso = 1.0;
    bool spans = false;
    int orient = 0;      // 0 = horizontal (along x, fixed y), 1 = vertical (along y, fixed x)
    double line_pos = 0; // in real units [0, L)
    double cx_mean = 0, cy_mean = 0;
    double act_frac = 0.0;
    double clust_d2_frac = 0.0;
    std::vector<int> best_cells;
};

static double circ_mean_real(const std::vector<double>& vals, double L) {
    double sx = 0.0, cy = 0.0, fac = 2.0 * PI / L;
    for (double v : vals) { sx += std::sin(fac * v); cy += std::cos(fac * v); }
    double ang = std::atan2(sx, cy);
    if (ang < 0.0) ang += 2.0 * PI;
    return ang / fac;
}

static GridCluster analyze_grid(const std::vector<double>& grid, int M, double L, double thresh) {
    int MM = M * M;
    std::vector<uint8_t> mask(MM, 0);
    double tot_val = 0.0;
    int n_act = 0;
    for (int i = 0; i < MM; ++i) {
        tot_val += grid[i];
        if (grid[i] >= thresh) { mask[i] = 1; n_act++; }
    }
    GridCluster gc;
    gc.act_frac = (double)n_act / MM;
    std::vector<uint8_t> vis(MM, 0), chit(M), rhit(M);
    std::vector<int> qx, qy;
    const int dx4[4] = {1, -1, 0, 0}, dy4[4] = {0, 0, 1, -1};
    double cell_w = L / M;

    for (int y0 = 0; y0 < M; ++y0) {
        for (int x0 = 0; x0 < M; ++x0) {
            int i0 = y0 * M + x0;
            if (!mask[i0] || vis[i0]) continue;
            qx.clear(); qy.clear();
            std::fill(chit.begin(), chit.end(), 0);
            std::fill(rhit.begin(), rhit.end(), 0);
            vis[i0] = 1; qx.push_back(x0); qy.push_back(y0);
            double csum = 0.0;
            for (int h = 0; h < (int)qx.size(); ++h) {
                int cx = qx[h], cy = qy[h];
                chit[cx] = 1; rhit[cy] = 1;
                csum += grid[cy * M + cx];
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
            if (ext > gc.max_ext) {
                gc.max_ext = ext;
                gc.aniso = (double)ext / wid;
                gc.orient = (ex >= ey) ? 0 : 1;
                std::vector<double> xs, ys;
                xs.reserve(qx.size()); ys.reserve(qy.size());
                for (size_t k = 0; k < qx.size(); ++k) {
                    xs.push_back(qx[k] * cell_w + 0.5 * cell_w);
                    ys.push_back(qy[k] * cell_w + 0.5 * cell_w);
                }
                gc.cx_mean = circ_mean_real(xs, L);
                gc.cy_mean = circ_mean_real(ys, L);
                gc.line_pos = (gc.orient == 0) ? gc.cy_mean : gc.cx_mean;
                gc.clust_d2_frac = (tot_val > 1e-15) ? (csum / tot_val) : 0.0;
                gc.best_cells.resize(qx.size());
                for (size_t k = 0; k < qx.size(); ++k) gc.best_cells[k] = qy[k] * M + qx[k];
            }
            if (ext >= (int)std::ceil(0.85 * M)) gc.spans = true;
        }
    }
    return gc;
}

static inline double per_dist_real(double a, double b, double L) {
    double d = std::abs(a - b);
    return std::min(d, L - d);
}

struct MDContOut {
    double pk_sig = 0.0, g_pk = 0.0, g_drop = 0.0, max_nsl = 0.0;
    double sig_at_pk_plus03 = 0.0, sig_at_ref_drop = 0.0;
    double frac_inc_d2_dom = -1.0, frac_inc_d2_corr = -1.0, frac_inc_d2_cross = -1.0;
    double frac_inc_una_dom = -1.0, frac_inc_una_corr = -1.0, frac_inc_una_cross = -1.0;
    double corr_area_frac = 0.0;
    int band_match_same = 0, band_match_either = 0;
    int dom_orient = -1;
    double dom_line_drop = -1.0;
};

static MDContOut run_md_branch(System sys, int start_step, int n_steps, double gdot, double dt,
                               int diag_every, std::vector<double> hist_gam, std::vector<double> hist_sig,
                               double peak_sig, double gam_peak, double gam_drop, double max_nsl,
                               const std::vector<uint8_t>& clamp_mask,
                               int nuc_orient, double nuc_cx, double nuc_cy, double ref_gam_drop,
                               bool do_drop_attrib, double ctrl_g_pk = -1.0) {
    const int N = sys.N;
    const double dgam_step = gdot * dt;
    std::vector<double> x0(N), y0(N), k1x(N), k1y(N), k2x(N), k2y(N);
    std::vector<double> una_x_post(N, 0.0), una_y_post(N, 0.0);

    // For exact incremental post-peak attribution in ctrl run:
    // record snapshot at g_pk (known from first pass, or tracked cleanly on second pass)
    bool track_post_pk = do_drop_attrib && (ctrl_g_pk > 0.0);
    bool snapped_pk = false, finished_drop_win = false;
    D2MinTracker inc_d2;
    std::vector<double> d2_inc(N, 0.0);
    std::vector<double> x_at_end(N), y_at_end(N);
    double sig_at_pk_plus03 = 0.0, sig_at_ref = 0.0;
    bool got_pkp = false, got_ref = false;

    for (int st = start_step + 1; st <= n_steps; ++st) {
        double pe = 0.0, sig = 0.0;
        x0 = sys.x; y0 = sys.y; double s0 = sys.strain;
        sys.compute_forces(pe, sig);
        k1x = sys.fx; k1y = sys.fy;
        if (!clamp_mask.empty()) {
            for (int i = 0; i < N; ++i) if (clamp_mask[i]) { k1x[i] = 0.0; k1y[i] = 0.0; }
        }
        for (int i = 0; i < N; ++i) {
            sys.x[i] = x0[i] + dt * (gdot * y0[i] + k1x[i]);
            sys.y[i] = y0[i] + dt * k1y[i];
        }
        sys.strain = s0 + dgam_step;
        double pe2 = 0.0, sig2 = 0.0;
        sys.compute_forces(pe2, sig2);
        k2x = sys.fx; k2y = sys.fy;
        if (!clamp_mask.empty()) {
            for (int i = 0; i < N; ++i) if (clamp_mask[i]) { k2x[i] = 0.0; k2y[i] = 0.0; }
        }
        for (int i = 0; i < N; ++i) {
            double vnx = 0.5 * (k1x[i] + k2x[i]), vny = 0.5 * (k1y[i] + k2y[i]);
            double aff_x = 0.5 * gdot * (y0[i] + sys.y[i]);
            sys.x[i] = x0[i] + dt * (aff_x + vnx);
            sys.y[i] = y0[i] + dt * vny;
            if (snapped_pk && !finished_drop_win) {
                una_x_post[i] += dt * vnx;
                una_y_post[i] += dt * vny;
            }
        }

        if (st % diag_every == 0 || st == n_steps) {
            sys.compute_forces(pe, sig);
            double gam = sys.strain;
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
            if (gam > 0.02 && -dsig_dgam > max_nsl) { max_nsl = -dsig_dgam; gam_drop = gam; }

            if (ref_gam_drop > 0.0 && !got_ref && gam >= ref_gam_drop - 1e-12) {
                sig_at_ref = sig; got_ref = true;
            }
            if (ctrl_g_pk > 0.0 && !got_pkp && gam >= ctrl_g_pk + 0.03 - 1e-12) {
                sig_at_pk_plus03 = sig; got_pkp = true;
            }
            if (track_post_pk && !snapped_pk && gam >= ctrl_g_pk - 1e-12) {
                System tmp = sys;
                inc_d2.init(tmp, 2.5);
                std::fill(una_x_post.begin(), una_x_post.end(), 0.0);
                std::fill(una_y_post.begin(), una_y_post.end(), 0.0);
                snapped_pk = true;
            }
            if (track_post_pk && snapped_pk && !finished_drop_win && gam >= ctrl_g_pk + 0.03 - 1e-12) {
                inc_d2.compute(sys, d2_inc);
                x_at_end = sys.x; y_at_end = sys.y;
                for (int i = 0; i < N; ++i) sys.wrap_pos(x_at_end[i], y_at_end[i]);
                finished_drop_win = true;
            }
        }
    }

    MDContOut out;
    out.pk_sig = peak_sig; out.g_pk = gam_peak; out.g_drop = gam_drop; out.max_nsl = max_nsl;
    out.sig_at_pk_plus03 = got_pkp ? sig_at_pk_plus03 : hist_sig.back();
    out.sig_at_ref_drop = got_ref ? sig_at_ref : hist_sig.back();

    if (finished_drop_win && nuc_orient >= 0) {
        double half_w = 5.0;
        out.corr_area_frac = std::min(1.0, (2.0 * half_w) / sys.L);
        double tot_d2 = 0.0, corr_d2 = 0.0, cross_d2 = 0.0;
        double tot_u = 0.0, corr_u = 0.0, cross_u = 0.0;
        int nbins = std::max(8, (int)std::round(sys.L / 2.5));
        std::vector<double> bin_y(nbins, 0.0), bin_x(nbins, 0.0);
        double nuc_line = (nuc_orient == 0) ? nuc_cy : nuc_cx;
        for (int i = 0; i < N; ++i) {
            double u2 = una_x_post[i] * una_x_post[i] + una_y_post[i] * una_y_post[i];
            tot_d2 += d2_inc[i];
            tot_u += u2;
            double coord = (nuc_orient == 0) ? y_at_end[i] : x_at_end[i];
            if (per_dist_real(coord, nuc_line, sys.L) <= half_w) {
                corr_d2 += d2_inc[i]; corr_u += u2;
            }
            if (per_dist_real(y_at_end[i], nuc_cy, sys.L) <= half_w ||
                per_dist_real(x_at_end[i], nuc_cx, sys.L) <= half_w) {
                cross_d2 += d2_inc[i]; cross_u += u2;
            }
            int by = std::min(nbins - 1, std::max(0, (int)(y_at_end[i] * sys.invL * nbins)));
            int bx = std::min(nbins - 1, std::max(0, (int)(x_at_end[i] * sys.invL * nbins)));
            bin_y[by] += d2_inc[i];
            bin_x[bx] += d2_inc[i];
        }
        int best_y = (int)(std::max_element(bin_y.begin(), bin_y.end()) - bin_y.begin());
        int best_x = (int)(std::max_element(bin_x.begin(), bin_x.end()) - bin_x.begin());
        out.dom_orient = (bin_y[best_y] >= bin_x[best_x]) ? 0 : 1;
        out.dom_line_drop = ((out.dom_orient == 0) ? best_y : best_x) * (sys.L / nbins) + 0.5 * (sys.L / nbins);
        double dom_d2 = 0.0, dom_u = 0.0;
        for (int i = 0; i < N; ++i) {
            double c = (out.dom_orient == 0) ? y_at_end[i] : x_at_end[i];
            if (per_dist_real(c, out.dom_line_drop, sys.L) <= half_w) {
                dom_d2 += d2_inc[i];
                dom_u += una_x_post[i] * una_x_post[i] + una_y_post[i] * una_y_post[i];
            }
        }
        if (tot_d2 > 1e-12) {
            out.frac_inc_d2_dom = dom_d2 / tot_d2;
            out.frac_inc_d2_corr = corr_d2 / tot_d2;
            out.frac_inc_d2_cross = cross_d2 / tot_d2;
        }
        if (tot_u > 1e-12) {
            out.frac_inc_una_dom = dom_u / tot_u;
            out.frac_inc_una_corr = corr_u / tot_u;
            out.frac_inc_una_cross = cross_u / tot_u;
        }
        if (out.dom_orient == nuc_orient && per_dist_real(out.dom_line_drop, nuc_line, sys.L) <= half_w)
            out.band_match_same = 1;
        double match_coord = (out.dom_orient == 0) ? nuc_cy : nuc_cx;
        if (per_dist_real(out.dom_line_drop, match_coord, sys.L) <= half_w)
            out.band_match_either = 1;
    }
    return out;
}

int main(int argc, char** argv) {
    int N = 4096, seed = 1, R_pad = 1;
    double T_init = 0.04, gdot = 3e-3, dt = 0.004, gmax = 0.17, th_nuc = 0.15, len_nuc = 12.0;
    std::string load_cfg = "", out_csv = "";

    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        auto get_val = [&](const std::string& key) -> std::string {
            if (arg.rfind(key + "=", 0) == 0) return arg.substr(key.size() + 1);
            return "";
        };
        std::string v;
        if (!(v = get_val("--N")).empty()) N = std::stoi(v);
        else if (!(v = get_val("--Tinit")).empty()) T_init = std::stod(v);
        else if (!(v = get_val("--gdot")).empty()) gdot = std::stod(v);
        else if (!(v = get_val("--dt")).empty()) dt = std::stod(v);
        else if (!(v = get_val("--gmax")).empty()) gmax = std::stod(v);
        else if (!(v = get_val("--seed")).empty()) seed = std::stoi(v);
        else if (!(v = get_val("--Rpad")).empty()) R_pad = std::stoi(v);
        else if (!(v = get_val("--th_nuc")).empty()) th_nuc = std::stod(v);
        else if (!(v = get_val("--len_nuc")).empty()) len_nuc = std::stod(v);
        else if (!(v = get_val("--load_cfg")).empty()) load_cfg = v;
        else if (!(v = get_val("--out")).empty()) out_csv = v;
    }

    System sys(N, 1.0);
    {
        std::ifstream fin(load_cfg, std::ios::binary);
        if (!fin) { std::cerr << "Cannot open " << load_cfg << "\n"; return 1; }
        int Nf = 0; fin.read((char*)&Nf, sizeof(int));
        if (Nf != N) { std::cerr << "N mismatch\n"; return 1; }
        fin.read((char*)sys.x.data(), N * sizeof(double));
        fin.read((char*)sys.y.data(), N * sizeof(double));
        fin.read((char*)sys.d.data(), N * sizeof(double));
        sys.strain = 0.0; sys.nlist_valid = false;
    }

    D2MinTracker d2tracker;
    d2tracker.init(sys, 2.5);
    std::vector<double> d2min(N, 0.0);
    int M = std::max(12, std::min(64, (int)std::round(sys.L / 2.5)));
    double cell_w = sys.L / M;

    const double dgam_step = gdot * dt;
    const int n_steps = (int)std::ceil(gmax / dgam_step);
    const int diag_every = std::max(1, (int)std::round(0.0015 / dgam_step));

    double pe0 = 0.0, sig0 = 0.0;
    sys.compute_forces(pe0, sig0);
    std::vector<double> hist_gam = {0.0}, hist_sig = {sig0};
    double peak_sig = sig0, gam_peak = 0.0, gam_drop = 0.0, max_nsl = 0.0;
    double gam_nuc = -1.0, dsig_nuc = 0.0;
    GridCluster nuc_gc;
    int nuc_step = -1;

    std::vector<double> x0(N), y0(N), k1x(N), k1y(N), k2x(N), k2y(N);
    for (int st = 1; st <= n_steps; ++st) {
        double pe = 0.0, sig = 0.0;
        x0 = sys.x; y0 = sys.y; double s0 = sys.strain;
        sys.compute_forces(pe, sig);
        k1x = sys.fx; k1y = sys.fy;
        for (int i = 0; i < N; ++i) {
            sys.x[i] = x0[i] + dt * (gdot * y0[i] + k1x[i]);
            sys.y[i] = y0[i] + dt * k1y[i];
        }
        sys.strain = s0 + dgam_step;
        double pe2 = 0.0, sig2 = 0.0;
        sys.compute_forces(pe2, sig2);
        k2x = sys.fx; k2y = sys.fy;
        for (int i = 0; i < N; ++i) {
            double vnx = 0.5 * (k1x[i] + k2x[i]), vny = 0.5 * (k1y[i] + k2y[i]);
            double aff_x = 0.5 * gdot * (y0[i] + sys.y[i]);
            sys.x[i] = x0[i] + dt * (aff_x + vnx);
            sys.y[i] = y0[i] + dt * vny;
        }
        if (st % diag_every == 0 || st == n_steps) {
            sys.compute_forces(pe, sig);
            double gam = sys.strain;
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
            if (gam > 0.02 && -dsig_dgam > max_nsl) { max_nsl = -dsig_dgam; gam_drop = gam; }

            d2tracker.compute(sys, d2min);
            std::vector<double> g_d2(M * M, 0.0);
            std::vector<int> g_cnt(M * M, 0);
            for (int i = 0; i < N; ++i) {
                double wx = sys.x[i], wy = sys.y[i];
                sys.wrap_pos(wx, wy);
                int cx = std::min(M - 1, std::max(0, (int)(wx * sys.invL * M)));
                int cy = std::min(M - 1, std::max(0, (int)(wy * sys.invL * M)));
                g_d2[cy * M + cx] += d2min[i];
                g_cnt[cy * M + cx]++;
            }
            for (int i = 0; i < M * M; ++i) if (g_cnt[i] > 0) g_d2[i] /= g_cnt[i];
            GridCluster gc = analyze_grid(g_d2, M, sys.L, th_nuc);
            if (gc.max_ext * cell_w >= len_nuc) {
                gam_nuc = gam; dsig_nuc = dsig_dgam; nuc_gc = gc; nuc_step = st;
                break;
            }
        }
    }

    if (nuc_step < 0) {
        std::cerr << "Nucleation threshold not reached!\n";
        return 1;
    }

    // Build cell patch around nucleus cluster + Chebyshev halo R_pad
    std::vector<uint8_t> cell_patch(M * M, 0);
    for (int ci : nuc_gc.best_cells) {
        int cx = ci % M, cy = ci / M;
        for (int dy = -R_pad; dy <= R_pad; ++dy) {
            int ny = (cy + dy + M) % M;
            for (int dx = -R_pad; dx <= R_pad; ++dx) {
                int nx = (cx + dx + M) % M;
                cell_patch[ny * M + nx] = 1;
            }
        }
    }
    std::vector<uint8_t> mask_nuc(N, 0), mask_rnd(N, 0);
    int n_clamped_nuc = 0, n_clamped_rnd = 0;
    for (int i = 0; i < N; ++i) {
        double wx = sys.x[i], wy = sys.y[i];
        sys.wrap_pos(wx, wy);
        int cx = std::min(M - 1, std::max(0, (int)(wx * sys.invL * M)));
        int cy = std::min(M - 1, std::max(0, (int)(wy * sys.invL * M)));
        if (cell_patch[cy * M + cx]) { mask_nuc[i] = 1; n_clamped_nuc++; }
        int rx = (cx + M / 2) % M, ry = (cy + M / 2) % M;
        if (cell_patch[ry * M + rx]) { mask_rnd[i] = 1; n_clamped_rnd++; }
    }

    std::vector<uint8_t> empty_mask;
    // Pass 1 ctrl: find g_pk, g_drop
    MDContOut ctrl1 = run_md_branch(sys, nuc_step, n_steps, gdot, dt, diag_every,
                                    hist_gam, hist_sig, peak_sig, gam_peak, gam_drop, max_nsl,
                                    empty_mask, nuc_gc.orient, nuc_gc.cx_mean, nuc_gc.cy_mean, -1.0, false, -1.0);
    // Pass 2 ctrl: compute exact incremental drop attribution [ctrl_g_pk, ctrl_g_pk + 0.03]
    MDContOut ctrl = run_md_branch(sys, nuc_step, n_steps, gdot, dt, diag_every,
                                   hist_gam, hist_sig, peak_sig, gam_peak, gam_drop, max_nsl,
                                   empty_mask, nuc_gc.orient, nuc_gc.cx_mean, nuc_gc.cy_mean, ctrl1.g_drop, true, ctrl1.g_pk);
    // Branch 2: clamp_nuc
    MDContOut br_nuc = run_md_branch(sys, nuc_step, n_steps, gdot, dt, diag_every,
                                     hist_gam, hist_sig, peak_sig, gam_peak, gam_drop, max_nsl,
                                     mask_nuc, nuc_gc.orient, nuc_gc.cx_mean, nuc_gc.cy_mean, ctrl1.g_drop, false, ctrl1.g_pk);
    // Branch 3: clamp_rand
    MDContOut br_rnd = run_md_branch(sys, nuc_step, n_steps, gdot, dt, diag_every,
                                     hist_gam, hist_sig, peak_sig, gam_peak, gam_drop, max_nsl,
                                     mask_rnd, nuc_gc.orient, nuc_gc.cx_mean, nuc_gc.cy_mean, ctrl1.g_drop, false, ctrl1.g_pk);

    std::cout << "MD_CAUSAL N=" << N << " Tinit=" << T_init << " gdot=" << gdot << " seed=" << seed
              << " th=" << th_nuc << " g_nuc=" << std::fixed << std::setprecision(5) << gam_nuc
              << " act_frac=" << nuc_gc.act_frac << " c_conc=" << nuc_gc.clust_d2_frac
              << " aniso=" << std::setprecision(2) << nuc_gc.aniso
              << " clamp=" << std::setprecision(4) << (double)n_clamped_nuc / N << "/" << (double)n_clamped_rnd / N
              << " | ctrl(pk=" << std::setprecision(5) << ctrl.pk_sig << "@" << ctrl.g_pk
              << ",nsl=" << std::setprecision(2) << ctrl.max_nsl
              << ",f_dom=" << std::setprecision(3) << ctrl.frac_inc_d2_dom
              << ",f_nuc=" << ctrl.frac_inc_d2_corr << ",f_crs=" << ctrl.frac_inc_d2_cross
              << ",hit=" << ctrl.band_match_same << "/" << ctrl.band_match_either << ")"
              << " | nuc(pk=" << std::setprecision(5) << br_nuc.pk_sig << "@" << br_nuc.g_pk << ",ref=" << br_nuc.sig_at_pk_plus03 << ")"
              << " | rnd(pk=" << br_rnd.pk_sig << "@" << br_rnd.g_pk << ",ref=" << br_rnd.sig_at_pk_plus03 << ")"
              << " | ctrl_ref=" << ctrl.sig_at_pk_plus03 << "\n";

    if (!out_csv.empty()) {
        bool write_hdr = false;
        { std::ifstream chk(out_csv); write_hdr = !chk.good() || chk.peek() == std::ifstream::traits_type::eof(); }
        std::ofstream fout(out_csv, std::ios::app);
        if (write_hdr) {
            fout << "N,Tinit,gdot,seed,th_nuc,R_pad,gam_nuc,dsig_nuc,act_frac_nuc,clust_conc_nuc,aniso_nuc,"
                 << "clamp_frac_nuc,clamp_frac_rnd,"
                 << "ctrl_pk_sig,ctrl_g_pk,ctrl_g_drop,ctrl_max_nsl,ctrl_sig_pk03,ctrl_sig_ref,"
                 << "ctrl_f_inc_d2_dom,ctrl_f_inc_d2_nuc,ctrl_f_inc_d2_cross,"
                 << "ctrl_f_inc_u2_dom,ctrl_f_inc_u2_nuc,ctrl_f_inc_u2_cross,"
                 << "corr_area_frac,ctrl_hit_same,ctrl_hit_either,"
                 << "nuc_pk_sig,nuc_g_pk,nuc_max_nsl,nuc_sig_pk03,nuc_sig_ref,"
                 << "rnd_pk_sig,rnd_g_pk,rnd_max_nsl,rnd_sig_pk03,rnd_sig_ref\n";
        }
        fout << N << "," << T_init << "," << gdot << "," << seed << "," << th_nuc << "," << R_pad << ","
             << std::setprecision(7) << gam_nuc << "," << dsig_nuc << "," << nuc_gc.act_frac << ","
             << nuc_gc.clust_d2_frac << "," << nuc_gc.aniso << ","
             << (double)n_clamped_nuc / N << "," << (double)n_clamped_rnd / N << ","
             << ctrl.pk_sig << "," << ctrl.g_pk << "," << ctrl.g_drop << "," << ctrl.max_nsl << ","
             << ctrl.sig_at_pk_plus03 << "," << ctrl.sig_at_ref_drop << ","
             << ctrl.frac_inc_d2_dom << "," << ctrl.frac_inc_d2_corr << "," << ctrl.frac_inc_d2_cross << ","
             << ctrl.frac_inc_una_dom << "," << ctrl.frac_inc_una_corr << "," << ctrl.frac_inc_una_cross << ","
             << ctrl.corr_area_frac << "," << ctrl.band_match_same << "," << ctrl.band_match_either << ","
             << br_nuc.pk_sig << "," << br_nuc.g_pk << "," << br_nuc.max_nsl << ","
             << br_nuc.sig_at_pk_plus03 << "," << br_nuc.sig_at_ref_drop << ","
             << br_rnd.pk_sig << "," << br_rnd.g_pk << "," << br_rnd.max_nsl << ","
             << br_rnd.sig_at_pk_plus03 << "," << br_rnd.sig_at_ref_drop << "\n";
    }
    return 0;
}
