// Zero-Rigid-Inclusion Causal Sufficiency Test in Finite-Rate 2D Swap-Annealed Glass MD
// Exact Berthier-Ozawa-Singh model, Verlet neighbor list, FIRE quench, RK2 Lees-Edwards MD, Falk-Langer D^2_min.
//
// Protocol:
//   Starting from an equilibrated inherent-structure glass (unperturbed 'unp'):
//   1. 'strip' (localized band embryo): randomly shuffle diameters ONLY among particles inside a thin
//      strip centered at y = L/2, x in [L/2 - Wx/2, L/2 + Wx/2], y in [L/2 - Wy/2, L/2 + Wy/2]
//      (default 16 d x 3 d => ~48 particles = 1.17% of N=4096), then FIRE-quench to exact force balance.
//   2. 'scat'  (matched-count scattered control): randomly shuffle diameters among the EXACT SAME
//      number k_seed of particles drawn uniformly at random across the box, then FIRE-quench.
//   Both 'strip' and 'scat' preserve exact polydispersity, density, force balance (|F|<1e-8), and have
//   zero rigid-inclusion clamping artifacts.
//   Shear all three branches at finite rate gdot and measure:
//     - pe0, G_el (initial energy & modulus check), pk_sig, g_pk, max_nsl, drop_amp_03
//     - Post-peak incremental D^2_min [g_pk, g_pk+0.03] fraction in the seeded strip row (|y - L/2| <= 5 d)
//       and whether the dominant post-peak shear band locks onto the seeded strip row (hit_seed_row).
//
// Compile: g++ -O3 -march=native -std=c++17 md_seed_test.cpp -o md_seed_test -lm

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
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
    double L, invL, strain = 0.0;
    std::vector<double> x, y, d, fx, fy;
    int ncx, ncy;
    double cell_size;
    std::vector<int> head, next;
    double skin = 0.45, ref_strain = 0.0;
    std::vector<double> rx_ref, ry_ref;
    std::vector<int> pair_i, pair_j;
    std::vector<double> pair_invd2, pair_rc2;
    bool nlist_valid = false;

    System(int N_, double rho = 1.0) : N(N_), x(N_), y(N_), d(N_), fx(N_), fy(N_), rx_ref(N_), ry_ref(N_) {
        L = std::sqrt((double)N / rho);
        invL = 1.0 / L;
        double rc_max = RC_RATIO * 1.65 + skin;
        ncx = std::max(3, (int)std::floor(L / rc_max));
        ncy = ncx;
        cell_size = L / ncx;
        head.resize(ncx * ncy); next.resize(N);
        pair_i.reserve(N * 14); pair_j.reserve(N * 14);
        pair_invd2.reserve(N * 14); pair_rc2.reserve(N * 14);
    }

    inline void wrap_pos(double& xi, double& yi) const {
        double sy = std::floor(yi * invL);
        yi -= sy * L; xi -= sy * strain * L;
        xi -= std::floor(xi * invL) * L;
    }

    inline void min_image(double& dx, double& dy) const {
        double sy = std::round(dy * invL);
        dy -= sy * L; dx -= sy * strain * L;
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
            next[i] = head[c]; head[c] = i;
        }
    }

    void build_verlet() {
        build_cells();
        pair_i.clear(); pair_j.clear(); pair_invd2.clear(); pair_rc2.clear();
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
                pair_invd2.push_back(1.0 / (dij * dij)); pair_rc2.push_back(rc * rc);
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
        if (std::abs(strain - ref_strain) * 2.5 > 0.25 * skin) return true;
        double thresh2 = (0.42 * skin) * (0.42 * skin);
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

    void fire_minimize(double f_tol = 1e-8, int max_steps = 4000) {
        std::vector<double> vx(N, 0.0), vy(N, 0.0);
        double dt = 0.015, dt_max = 0.06, alpha = 0.1;
        int n_pos = 0;
        double pe = 0.0, sig = 0.0;
        nlist_valid = false;
        compute_forces(pe, sig);
        for (int it = 0; it < max_steps; ++it) {
            double fmax2 = 0.0;
            for (int i = 0; i < N; ++i) fmax2 = std::max(fmax2, fx[i] * fx[i] + fy[i] * fy[i]);
            if (fmax2 < f_tol * f_tol) break;
            double P = 0.0, v2 = 0.0, f2sum = 0.0;
            for (int i = 0; i < N; ++i) {
                vx[i] += 0.5 * dt * fx[i]; vy[i] += 0.5 * dt * fy[i];
                // Cap single step displacement to handle high-overlap swapped pairs safely
                double step_x = dt * vx[i], step_y = dt * vy[i];
                double mag = std::hypot(step_x, step_y);
                if (mag > 0.05) { step_x *= 0.05 / mag; step_y *= 0.05 / mag; }
                x[i] += step_x; y[i] += step_y;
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
                dt = std::max(1e-4, dt * 0.5); alpha = 0.1; n_pos = 0;
            }
        }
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

static inline double per_dist_real(double a, double b, double L) {
    double d = std::abs(a - b);
    return std::min(d, L - d);
}

struct SeedRunOut {
    double pe0 = 0, G_el = 0, pk_sig = 0, g_pk = 0, max_nsl = 0, drop_amp_03 = 0;
    double f_d2_seedrow = -1.0, f_d2_dom = -1.0;
    int hit_seedrow = 0;
};

static SeedRunOut shear_and_measure(System sys, double gdot, double dt, double gmax, double seed_y) {
    const int N = sys.N;
    const double dgam_step = gdot * dt;
    const int n_steps = (int)std::ceil(gmax / dgam_step);
    const int diag_every = std::max(1, (int)std::round(0.0015 / dgam_step));

    double pe0 = 0.0, sig0 = 0.0;
    sys.nlist_valid = false;
    sys.compute_forces(pe0, sig0);

    // Save snapshots of positions at peak dynamically by storing state whenever new peak is reached!
    std::vector<double> x0(N), y0(N), k1x(N), k1y(N), k2x(N), k2y(N);
    std::vector<double> hist_gam = {0.0}, hist_sig = {sig0};
    double pk_sig = sig0, g_pk = 0.0, max_nsl = 0.0;

    // Keep ring/snapshot of system state at peak so we only need ONE pass!
    System sys_at_pk = sys;
    double sig_after_pk = sig0;
    bool captured_post = false;
    std::vector<double> d2_inc(N, 0.0);
    std::vector<double> x_post(N), y_post(N);
    D2MinTracker d2t;
    double peak_snap_gam = -1.0;

    // Two lightweight passes? Even simpler: track system state at every diag around peak in a small vector,
    // then compute incremental D^2_min between g_pk and min(gmax, g_pk + 0.03)!
    struct Snap { double gam; double sig; std::vector<double> x, y; };
    std::vector<Snap> snaps;
    snaps.reserve(130);
    snaps.push_back({0.0, sig0, sys.x, sys.y});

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
            }
            if (sig > pk_sig) { pk_sig = sig; g_pk = gam; }
            if (gam > 0.02 && -dsig_dgam > max_nsl) max_nsl = -dsig_dgam;
            snaps.push_back({gam, sig, sys.x, sys.y});
        }
    }

    SeedRunOut out;
    out.pe0 = pe0; out.pk_sig = pk_sig; out.g_pk = g_pk; out.max_nsl = max_nsl;

    // Elastic modulus G_el on [0.005, 0.025]
    double sx = 0, sy = 0, sxx = 0, sxy = 0; int cnt = 0;
    for (size_t i = 0; i < hist_gam.size(); ++i) {
        if (hist_gam[i] >= 0.005 && hist_gam[i] <= 0.025) {
            sx += hist_gam[i]; sy += hist_sig[i];
            sxx += hist_gam[i] * hist_gam[i]; sxy += hist_gam[i] * hist_sig[i]; cnt++;
        }
    }
    if (cnt >= 3) out.G_el = (cnt * sxy - sx * sy) / std::max(1e-15, cnt * sxx - sx * sx);

    // Find peak snapshot and snapshot at g_pk + 0.03 (or last snapshot)
    int idx_pk = 0;
    for (int i = 1; i < (int)snaps.size(); ++i) if (snaps[i].sig > snaps[idx_pk].sig) idx_pk = i;
    int idx_end = (int)snaps.size() - 1;
    for (int i = idx_pk; i < (int)snaps.size(); ++i) {
        if (snaps[i].gam >= snaps[idx_pk].gam + 0.03 - 1e-12) { idx_end = i; break; }
    }
    out.drop_amp_03 = snaps[idx_pk].sig - snaps[idx_end].sig;

    if (idx_end > idx_pk) {
        System s_ref(N, 1.0); s_ref.d = sys.d;
        s_ref.x = snaps[idx_pk].x; s_ref.y = snaps[idx_pk].y; s_ref.strain = snaps[idx_pk].gam;
        d2t.init(s_ref, 2.5);
        System s_fin(N, 1.0); s_fin.d = sys.d;
        s_fin.x = snaps[idx_end].x; s_fin.y = snaps[idx_end].y; s_fin.strain = snaps[idx_end].gam;
        d2t.compute(s_fin, d2_inc);

        double half_w = 5.0; // 10 d wide horizontal corridor (area = 10/L = 15.6% at L=64)
        double tot_d2 = 0.0, row_d2 = 0.0;
        int nbins = std::max(8, (int)std::round(sys.L / 2.5));
        std::vector<double> bin_y(nbins, 0.0), bin_x(nbins, 0.0);
        for (int i = 0; i < N; ++i) {
            double wx = s_fin.x[i], wy = s_fin.y[i];
            s_fin.wrap_pos(wx, wy);
            tot_d2 += d2_inc[i];
            if (per_dist_real(wy, seed_y, sys.L) <= half_w) row_d2 += d2_inc[i];
            int by = std::min(nbins - 1, std::max(0, (int)(wy * sys.invL * nbins)));
            int bx = std::min(nbins - 1, std::max(0, (int)(wx * sys.invL * nbins)));
            bin_y[by] += d2_inc[i]; bin_x[bx] += d2_inc[i];
        }
        int best_y = (int)(std::max_element(bin_y.begin(), bin_y.end()) - bin_y.begin());
        int best_x = (int)(std::max_element(bin_x.begin(), bin_x.end()) - bin_x.begin());
        int dom_orient = (bin_y[best_y] >= bin_x[best_x]) ? 0 : 1;
        double dom_pos = ((dom_orient == 0) ? best_y : best_x) * (sys.L / nbins) + 0.5 * (sys.L / nbins);
        double dom_d2 = 0.0;
        for (int i = 0; i < N; ++i) {
            double wx = s_fin.x[i], wy = s_fin.y[i];
            s_fin.wrap_pos(wx, wy);
            double c = (dom_orient == 0) ? wy : wx;
            if (per_dist_real(c, dom_pos, sys.L) <= half_w) dom_d2 += d2_inc[i];
        }
        if (tot_d2 > 1e-12) {
            out.f_d2_seedrow = row_d2 / tot_d2;
            out.f_d2_dom = dom_d2 / tot_d2;
        }
        if (dom_orient == 0 && per_dist_real(dom_pos, seed_y, sys.L) <= half_w) out.hit_seedrow = 1;
    }
    return out;
}

int main(int argc, char** argv) {
    int N = 4096, seed = 1;
    double T_init = 0.04, gdot = 3e-3, dt = 0.004, gmax = 0.165;
    double wx = 16.0, wy = 3.0;
    std::string load_cfg = "", out_csv = "";

    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        auto gv = [&](const std::string& key) -> std::string {
            return (arg.rfind(key + "=", 0) == 0) ? arg.substr(key.size() + 1) : "";
        };
        std::string v;
        if (!(v = gv("--N")).empty()) N = std::stoi(v);
        else if (!(v = gv("--Tinit")).empty()) T_init = std::stod(v);
        else if (!(v = gv("--gdot")).empty()) gdot = std::stod(v);
        else if (!(v = gv("--dt")).empty()) dt = std::stod(v);
        else if (!(v = gv("--gmax")).empty()) gmax = std::stod(v);
        else if (!(v = gv("--seed")).empty()) seed = std::stoi(v);
        else if (!(v = gv("--wx")).empty()) wx = std::stod(v);
        else if (!(v = gv("--wy")).empty()) wy = std::stod(v);
        else if (!(v = gv("--load_cfg")).empty()) load_cfg = v;
        else if (!(v = gv("--out")).empty()) out_csv = v;
    }

    System base(N, 1.0);
    {
        std::ifstream fin(load_cfg, std::ios::binary);
        if (!fin) { std::cerr << "Cannot open " << load_cfg << "\n"; return 1; }
        int Nf = 0; fin.read((char*)&Nf, sizeof(int));
        if (Nf != N) { std::cerr << "N mismatch\n"; return 1; }
        fin.read((char*)base.x.data(), N * sizeof(double));
        fin.read((char*)base.y.data(), N * sizeof(double));
        fin.read((char*)base.d.data(), N * sizeof(double));
        base.strain = 0.0; base.nlist_valid = false;
    }

    double cx = 0.5 * base.L, cy = 0.5 * base.L;
    std::vector<int> strip_idx;
    for (int i = 0; i < N; ++i) {
        double px = base.x[i], py = base.y[i];
        base.wrap_pos(px, py);
        if (per_dist_real(px, cx, base.L) <= 0.5 * wx && per_dist_real(py, cy, base.L) <= 0.5 * wy) {
            strip_idx.push_back(i);
        }
    }
    int k_seed = (int)strip_idx.size();

    // 1. Localized rejuvenated strip embryo: shuffle diameters within strip + FIRE quench
    System sys_strip = base;
    {
        std::mt19937_64 rng(77777ULL + seed * 131ULL);
        std::vector<double> ds(k_seed);
        for (int k = 0; k < k_seed; ++k) ds[k] = sys_strip.d[strip_idx[k]];
        std::shuffle(ds.begin(), ds.end(), rng);
        for (int k = 0; k < k_seed; ++k) sys_strip.d[strip_idx[k]] = ds[k];
        sys_strip.fire_minimize(1e-8, 4000);
    }

    // 2. Matched-count scattered rejuvenation: shuffle diameters among k_seed random particles + FIRE quench
    System sys_scat = base;
    {
        std::mt19937_64 rng(88888ULL + seed * 131ULL);
        std::vector<int> perm(N);
        std::iota(perm.begin(), perm.end(), 0);
        std::shuffle(perm.begin(), perm.end(), rng);
        std::vector<double> ds(k_seed);
        for (int k = 0; k < k_seed; ++k) ds[k] = sys_scat.d[perm[k]];
        std::shuffle(ds.begin(), ds.end(), rng);
        for (int k = 0; k < k_seed; ++k) sys_scat.d[perm[k]] = ds[k];
        sys_scat.fire_minimize(1e-8, 4000);
    }

    SeedRunOut r_unp = shear_and_measure(base, gdot, dt, gmax, cy);
    SeedRunOut r_str = shear_and_measure(sys_strip, gdot, dt, gmax, cy);
    SeedRunOut r_sca = shear_and_measure(sys_scat, gdot, dt, gmax, cy);

    std::cout << "MD_SEED N=" << N << " T=" << T_init << " g=" << gdot << " s=" << seed
              << " k=" << k_seed << " (" << std::fixed << std::setprecision(2) << 100.0 * k_seed / N << "%)"
              << " | pe0=" << std::setprecision(5) << r_unp.pe0 << "/" << r_str.pe0 << "/" << r_sca.pe0
              << " G=" << std::setprecision(2) << r_unp.G_el << "/" << r_str.G_el << "/" << r_sca.G_el
              << " | pk=" << std::setprecision(4) << r_unp.pk_sig << "/" << r_str.pk_sig << "/" << r_sca.pk_sig
              << " g_pk=" << r_unp.g_pk << "/" << r_str.g_pk << "/" << r_sca.g_pk
              << " | f_row=" << std::setprecision(3) << r_unp.f_d2_seedrow << "/" << r_str.f_d2_seedrow << "/" << r_sca.f_d2_seedrow
              << " hit=" << r_unp.hit_seedrow << "/" << r_str.hit_seedrow << "/" << r_sca.hit_seedrow << "\n";

    if (!out_csv.empty()) {
        bool hdr = false;
        { std::ifstream c(out_csv); hdr = !c.good() || c.peek() == std::ifstream::traits_type::eof(); }
        std::ofstream f(out_csv, std::ios::app);
        if (hdr) {
            f << "N,Tinit,gdot,seed,wx,wy,k_seed,seed_frac,"
              << "unp_pe0,unp_Gel,unp_pk_sig,unp_g_pk,unp_nsl,unp_drop03,unp_f_row,unp_hit,"
              << "str_pe0,str_Gel,str_pk_sig,str_g_pk,str_nsl,str_drop03,str_f_row,str_hit,"
              << "sca_pe0,sca_Gel,sca_pk_sig,sca_g_pk,sca_nsl,sca_drop03,sca_f_row,sca_hit\n";
        }
        f << N << "," << T_init << "," << gdot << "," << seed << "," << wx << "," << wy << ","
          << k_seed << "," << std::setprecision(6) << (double)k_seed / N << "," << std::setprecision(7)
          << r_unp.pe0 << "," << r_unp.G_el << "," << r_unp.pk_sig << "," << r_unp.g_pk << "," << r_unp.max_nsl << "," << r_unp.drop_amp_03 << "," << r_unp.f_d2_seedrow << "," << r_unp.hit_seedrow << ","
          << r_str.pe0 << "," << r_str.G_el << "," << r_str.pk_sig << "," << r_str.g_pk << "," << r_str.max_nsl << "," << r_str.drop_amp_03 << "," << r_str.f_d2_seedrow << "," << r_str.hit_seedrow << ","
          << r_sca.pe0 << "," << r_sca.G_el << "," << r_sca.pk_sig << "," << r_sca.g_pk << "," << r_sca.max_nsl << "," << r_sca.drop_amp_03 << "," << r_sca.f_d2_seedrow << "," << r_sca.hit_seedrow << "\n";
    }
    return 0;
}
