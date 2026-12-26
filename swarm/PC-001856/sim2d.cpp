// sim2d.cpp: High-performance 2D overdamped DPD soft-disk shear simulator with kinetic short-range attractive bonds.
// Features:
//   - Lees-Edwards PBC with Verlet neighbor list + inline bond states (verified against O(N^2) to machine precision)
//   - Constant shear-rate OR constant shear-stress (overdamped LEBC barostat, zero wall slip)
//   - Momentum-conserving pairwise radial DPD drag on repulsive overlaps
//   - Exact CTMC kinetic bonds (k_plus, k_minus, kappa_b, ell2, ell1) + static-bond limit
//   - Initial protocols: relaxed, annealed (thermal quench), prefluidized, seeded_band
//   - Spatial slab profiles (vx, gdot, alpha, phi, sxy, satt), transverse MSD_y, pair bond stats
//
// Compile: g++ -O3 -march=native -std=c++20 sim2d.cpp -o sim2d

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <random>
#include <string>
#include <vector>

static constexpr double PI = 3.14159265358979323846;

// Fast splitmix64 + xoshiro256** PRNG
struct FastRNG {
    uint64_t s[4];
    explicit FastRNG(uint64_t seed) {
        uint64_t z = seed + 0x9e3779b97f4a7c15ULL;
        for (int i = 0; i < 4; ++i) {
            z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
            z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
            s[i] = z ^ (z >> 31);
            z += 0x9e3779b97f4a7c15ULL;
        }
    }
    static inline uint64_t rotl(const uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
    inline uint64_t next_u64() {
        const uint64_t result = rotl(s[1] * 5, 7) * 9;
        const uint64_t t = s[1] << 17;
        s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3];
        s[2] ^= t; s[3] = rotl(s[3], 45);
        return result;
    }
    inline double uniform() { return (next_u64() >> 11) * (1.0 / 9007199254740992.0); }
    inline double normal() {
        double u1 = std::max(1e-15, uniform());
        double u2 = uniform();
        return std::sqrt(-2.0 * std::log(u1)) * std::cos(2.0 * PI * u2);
    }
};

struct Params {
    double Lx = 20.0;
    double Ly = 20.0;
    double phi = 1.0;
    double ratio = 1.4;
    double kappa = 0.5;
    double kappa_b = 0.5;
    double ell2 = 0.10;
    double ell1 = 0.09;
    double zeta = 2.0;
    double mass = 1.0;
    double k_plus = 0.0;
    double k_minus = 0.0;
    int static_bonds = 0;
    double gdot = 1e-3;
    int stress_ctrl = 0;
    double sigma_target = 0.01;
    double baro_eta = 1.5;
    double dt = 0.03;
    double skin = 0.35;
    int bond_stride = 10;    // update stochastic bond flips every bond_stride steps (auto clamped if lam*dt*stride > 0.01)
    double gamma_total = 40.0;
    double gamma_avg_start = 10.0;
    double t_max = -1.0;
    double out_every = 0.5;
    int nbins = 0;
    std::string init_mode = "relaxed"; // relaxed, annealed, prefluidized, seeded_band
    double anneal_T0 = 0.15;
    int anneal_steps = 30000;
    double pre_gdot = 0.05;
    double pre_gamma = 10.0;
    double init_gdot = -1.0;
    int init_bonded = -1;
    double seed_band_frac = 0.25;
    uint64_t seed = 12345;
    std::string out_prefix = "run";
    int write_profiles = 1;
    int measure_msd = 0;
    int measure_bonds = 0;
    int selftest = 0;
};

struct Sim {
    Params P;
    int N = 0;
    double dS = 0.0, dL = 0.0;
    double invLx = 0.0, invLy = 0.0;
    double max_rc = 0.0, max_rlist = 0.0;

    std::vector<double> x, y, ux, uy, d;
    std::vector<double> fx, fy, ux_pred, uy_pred;
    std::vector<double> x_unwrap, y_unwrap;

    // Verlet pair list with inline bond states
    std::vector<int> pi, pj;
    std::vector<double> pdij, prc, prc2;
    std::vector<uint8_t> pbond;
    double skin_accum = 1e9;
    long long n_rebuilds = 0;

    // Temporary adjacency list used ONLY during neighbor-list rebuilds to preserve bonds
    static constexpr int MAX_BONDS = 24;
    std::vector<int> nbonds;
    std::vector<int> bond_list;

    // Cell list for neighbor-list rebuilds
    int ncx = 1, ncy = 1;
    double cell_w = 1.0, cell_h = 1.0;
    std::vector<int> head, next;

    // Box / time state
    double le_shift = 0.0;
    double gamma_cum = 0.0;
    double gdot = 0.0;
    double t_sim = 0.0;

    // Instantaneous observables
    double s_rep = 0.0, s_att = 0.0, s_dpd = 0.0, s_kin = 0.0, s_tot = 0.0;
    double alpha_inst = 0.0, z_rep = 0.0, z_el = 0.0, T_kin = 0.0;
    int n_elig_inst = 0, n_bond_inst = 0;

    // Slab accumulators
    int nbins = 10;
    std::vector<double> slab_sxy, slab_satt, slab_srep, slab_sdpd;
    std::vector<double> slab_alpha_num, slab_alpha_den;
    std::vector<double> slab_phi, slab_vx, slab_cnt;
    long long slab_samples = 0;

    // Bond stretch/angle histograms
    static constexpr int NBINS_R = 20;
    static constexpr int NBINS_TH = 18;
    std::vector<double> hist_bond_r, hist_elig_r, hist_bond_th, hist_elig_th;
    double sum_bond_fxy = 0.0, sum_bond_stretch = 0.0, sum_bond_cnt = 0.0;
    long long bond_stat_samples = 0;

    FastRNG rng;

    explicit Sim(const Params& params) : P(params), rng(params.seed) {
        dS = 2.0 / (1.0 + P.ratio);
        dL = P.ratio * dS;
        double mean_a = 0.5 * PI * 0.25 * (dS * dS + dL * dL);
        N = static_cast<int>(std::round(P.phi * P.Lx * P.Ly / mean_a));
        if (N % 2 != 0) N += 1;
        double phi_raw = (N * mean_a) / (P.Lx * P.Ly);
        double scale = std::sqrt(P.phi / phi_raw);
        dS *= scale; dL *= scale;

        invLx = 1.0 / P.Lx;
        invLy = 1.0 / P.Ly;
        max_rc = dL + P.ell2;
        max_rlist = max_rc + P.skin;

        x.resize(N); y.resize(N);
        ux.assign(N, 0.0); uy.assign(N, 0.0);
        ux_pred.assign(N, 0.0); uy_pred.assign(N, 0.0);
        fx.assign(N, 0.0); fy.assign(N, 0.0);
        d.resize(N);
        x_unwrap.assign(N, 0.0); y_unwrap.assign(N, 0.0);

        for (int i = 0; i < N; ++i) d[i] = (i < N / 2) ? dS : dL;
        for (int i = N - 1; i > 0; --i) {
            int j = static_cast<int>(rng.next_u64() % (i + 1));
            std::swap(d[i], d[j]);
        }

        nbonds.assign(N, 0);
        bond_list.assign(N * MAX_BONDS, -1);

        ncx = std::max(3, static_cast<int>(std::floor(P.Lx / (max_rlist * 1.02))));
        ncy = std::max(3, static_cast<int>(std::floor(P.Ly / (max_rlist * 1.02))));
        cell_w = P.Lx / ncx;
        cell_h = P.Ly / ncy;
        head.resize(ncx * ncy);
        next.resize(N);

        pi.reserve(N * 6); pj.reserve(N * 6);
        pdij.reserve(N * 6); prc.reserve(N * 6); prc2.reserve(N * 6);
        pbond.reserve(N * 6);

        nbins = (P.nbins > 0) ? P.nbins : std::max(4, static_cast<int>(std::round(P.Ly / 2.0)));
        slab_sxy.assign(nbins, 0.0); slab_satt.assign(nbins, 0.0);
        slab_srep.assign(nbins, 0.0); slab_sdpd.assign(nbins, 0.0);
        slab_alpha_num.assign(nbins, 0.0); slab_alpha_den.assign(nbins, 0.0);
        slab_phi.assign(nbins, 0.0); slab_vx.assign(nbins, 0.0); slab_cnt.assign(nbins, 0.0);

        hist_bond_r.assign(NBINS_R, 0.0); hist_elig_r.assign(NBINS_R, 0.0);
        hist_bond_th.assign(NBINS_TH, 0.0); hist_elig_th.assign(NBINS_TH, 0.0);

        gdot = (P.stress_ctrl && P.init_gdot >= 0.0) ? P.init_gdot : P.gdot;
    }

    inline void min_image(double dx, double dy, double& mdx, double& mdy) const {
        double cy_img = std::round(dy * invLy);
        mdy = dy - cy_img * P.Ly;
        dx -= cy_img * le_shift;
        mdx = dx - std::round(dx * invLx) * P.Lx;
    }

    inline void wrap_coords() {
        for (int i = 0; i < N; ++i) {
            if (y[i] >= P.Ly || y[i] < 0.0) {
                double nwrap = std::floor(y[i] * invLy);
                y[i] -= nwrap * P.Ly;
                x[i] -= nwrap * le_shift;
            }
            x[i] -= std::floor(x[i] * invLx) * P.Lx;
            if (y[i] >= P.Ly) y[i] -= P.Ly;
            if (y[i] < 0.0) y[i] += P.Ly;
            if (x[i] >= P.Lx) x[i] -= P.Lx;
            if (x[i] < 0.0) x[i] += P.Lx;
        }
    }

    inline bool has_saved_bond(int a, int b) const {
        if (a > b) std::swap(a, b);
        const int base = a * MAX_BONDS;
        const int cnt = nbonds[a];
        for (int k = 0; k < cnt; ++k) if (bond_list[base + k] == b) return true;
        return false;
    }

    inline void save_bond(int a, int b) {
        if (a > b) std::swap(a, b);
        const int base = a * MAX_BONDS;
        const int cnt = nbonds[a];
        if (cnt < MAX_BONDS) {
            bond_list[base + cnt] = b;
            nbonds[a] = cnt + 1;
        }
    }

    void rebuild_nlist(bool preserve_bonds) {
        std::fill(nbonds.begin(), nbonds.end(), 0);
        if (preserve_bonds && !P.static_bonds) {
            const size_t M = pi.size();
            for (size_t k = 0; k < M; ++k) {
                if (pbond[k]) save_bond(pi[k], pj[k]);
            }
        }

        // Build cell list
        std::fill(head.begin(), head.end(), -1);
        const double inv_cw = 1.0 / cell_w;
        const double inv_ch = 1.0 / cell_h;
        for (int i = 0; i < N; ++i) {
            int cx = static_cast<int>(x[i] * inv_cw);
            int cy = static_cast<int>(y[i] * inv_ch);
            if (cx >= ncx) cx = ncx - 1; else if (cx < 0) cx = 0;
            if (cy >= ncy) cy = ncy - 1; else if (cy < 0) cy = 0;
            int c = cy * ncx + cx;
            next[i] = head[c];
            head[c] = i;
        }

        pi.clear(); pj.clear(); pdij.clear(); prc.clear(); prc2.clear(); pbond.clear();

        auto try_add = [&](int i, int j) {
            double dx, dy;
            min_image(x[i] - x[j], y[i] - y[j], dx, dy);
            double dij = 0.5 * (d[i] + d[j]);
            double rc = dij + P.ell2;
            double rl = rc + P.skin;
            double r2 = dx * dx + dy * dy;
            if (r2 < rl * rl) {
                pi.push_back(i);
                pj.push_back(j);
                pdij.push_back(dij);
                prc.push_back(rc);
                prc2.push_back(rc * rc);
                uint8_t b = 0;
                if (preserve_bonds && !P.static_bonds && r2 < rc * rc && has_saved_bond(i, j)) {
                    b = 1;
                }
                pbond.push_back(b);
            }
        };

        for (int cy = 0; cy < ncy; ++cy) {
            for (int cx = 0; cx < ncx; ++cx) {
                int c0 = cy * ncx + cx;
                if (head[c0] == -1) continue;

                // Same cell
                for (int i = head[c0]; i != -1; i = next[i])
                    for (int j = next[i]; j != -1; j = next[j])
                        try_add(i, j);

                // Right neighbor (cx+1, cy)
                {
                    int nx = (cx + 1 == ncx) ? 0 : cx + 1;
                    int c1 = cy * ncx + nx;
                    for (int i = head[c0]; i != -1; i = next[i])
                        for (int j = head[c1]; j != -1; j = next[j])
                            try_add(i, j);
                }

                // Upper row
                if (cy + 1 < ncy) {
                    int ny = cy + 1;
                    for (int dcx = -1; dcx <= 1; ++dcx) {
                        int nx = cx + dcx;
                        if (nx < 0) nx += ncx; else if (nx >= ncx) nx -= ncx;
                        int c1 = ny * ncx + nx;
                        for (int i = head[c0]; i != -1; i = next[i])
                            for (int j = head[c1]; j != -1; j = next[j])
                                try_add(i, j);
                    }
                } else {
                    double x_left = cx * cell_w - le_shift - max_rlist;
                    double x_right = (cx + 1) * cell_w - le_shift + max_rlist;
                    int ix0 = static_cast<int>(std::floor(x_left / cell_w));
                    int ix1 = static_cast<int>(std::floor(x_right / cell_w));
                    int span = std::min(ncx, ix1 - ix0 + 1);
                    for (int k = 0; k < span; ++k) {
                        int nx = ((ix0 + k) % ncx + ncx) % ncx;
                        int c1 = nx;
                        for (int i = head[c0]; i != -1; i = next[i])
                            for (int j = head[c1]; j != -1; j = next[j])
                                try_add(i, j);
                    }
                }
            }
        }
        skin_accum = 0.0;
        n_rebuilds++;
    }

    void initialize_bonds_prob(double prob_bulk, bool seeded_band = false) {
        rebuild_nlist(false);
        if (P.static_bonds) return;
        const size_t M = pi.size();
        for (size_t k = 0; k < M; ++k) {
            int i = pi[k], j = pj[k];
            double dx, dy;
            min_image(x[i] - x[j], y[i] - y[j], dx, dy);
            if (dx * dx + dy * dy < prc2[k]) {
                double p = prob_bulk;
                if (seeded_band) {
                    double ymid = 0.5 * (y[i] + y[j]);
                    if (std::abs(y[i] - y[j]) > 0.5 * P.Ly) ymid = std::fmod(ymid + 0.5 * P.Ly, P.Ly);
                    double y0 = (0.5 - 0.5 * P.seed_band_frac) * P.Ly;
                    double y1 = (0.5 + 0.5 * P.seed_band_frac) * P.Ly;
                    if (ymid >= y0 && ymid <= y1) p = 0.0;
                }
                pbond[k] = (p >= 1.0 || (p > 0.0 && rng.uniform() < p)) ? 1 : 0;
            } else {
                pbond[k] = 0;
            }
        }
    }

    void compute_forces(const std::vector<double>& vx_use, const std::vector<double>& vy_use,
                        bool do_bond_kinetics, double dt_bond,
                        bool record_obs, bool record_slabs, bool record_bond_stats) {
        std::fill(fx.begin(), fx.end(), 0.0);
        std::fill(fy.begin(), fy.end(), 0.0);

        double w_rep = 0.0, w_att = 0.0, w_dpd = 0.0;
        int n_rep = 0, n_elig = 0, n_bnd = 0;

        const double k2_rep = 2.0 * P.kappa;
        const double k2_att = 2.0 * P.kappa_b;
        const double att_slope2 = (P.ell2 > P.ell1) ? (k2_att * P.ell1 / (P.ell2 - P.ell1)) : 0.0;
        const double area = P.Lx * P.Ly;
        const double slab_h = P.Ly / nbins;
        const double slab_area = P.Lx * slab_h;
        const double inv_sh = 1.0 / slab_h;

        double p_bind = 0.0, p_unbind = 0.0;
        if (do_bond_kinetics && !P.static_bonds) {
            double lam = P.k_plus + P.k_minus;
            if (lam > 0.0) {
                double p0 = P.k_plus / lam;
                double fac = -std::expm1(-lam * dt_bond);
                p_bind = p0 * fac;
                p_unbind = (1.0 - p0) * fac;
            }
        }

        const size_t M = pi.size();
        const double Lx = P.Lx, Ly = P.Ly;
        for (size_t k = 0; k < M; ++k) {
            const int i = pi[k], j = pj[k];
            double dy = y[i] - y[j];
            double cy_img = std::round(dy * invLy);
            dy -= cy_img * Ly;
            double dx = (x[i] - x[j]) - cy_img * le_shift;
            dx -= std::round(dx * invLx) * Lx;

            const double r2 = dx * dx + dy * dy;
            if (r2 >= prc2[k]) {
                pbond[k] = 0; // deterministic rupture on every step
                continue;
            }

            if (do_bond_kinetics && !P.static_bonds) {
                if (pbond[k]) {
                    if (p_unbind > 0.0 && rng.uniform() < p_unbind) pbond[k] = 0;
                } else {
                    if (p_bind > 0.0 && rng.uniform() < p_bind) pbond[k] = 1;
                }
            }

            const bool bonded = (P.static_bonds != 0) || (pbond[k] != 0);
            const double dij = pdij[k];
            if (record_obs) {
                n_elig++;
                if (bonded) n_bnd++;
            }

            const bool in_rep = (r2 < dij * dij);
            if (!in_rep && !bonded) {
                // Eligible but unbonded and non-overlapping: zero force!
                if (record_bond_stats) {
                    double r = std::sqrt(r2);
                    int br = static_cast<int>((r - dij) / P.ell2 * NBINS_R);
                    if (br >= 0 && br < NBINS_R) hist_elig_r[br] += 1.0;
                    double th = std::atan2(dy, dx); if (th < 0.0) th += PI;
                    int bt = static_cast<int>(th / PI * NBINS_TH);
                    if (bt >= NBINS_TH) bt = NBINS_TH - 1; else if (bt < 0) bt = 0;
                    hist_elig_th[bt] += 1.0;
                }
                if (record_slabs) {
                    int bi = static_cast<int>(y[i] * inv_sh); if (bi >= nbins) bi = nbins - 1; else if (bi < 0) bi = 0;
                    int bj = static_cast<int>(y[j] * inv_sh); if (bj >= nbins) bj = nbins - 1; else if (bj < 0) bj = 0;
                    slab_alpha_den[bi] += 0.5; slab_alpha_den[bj] += 0.5;
                }
                continue;
            }

            const double r = std::sqrt(r2);
            if (r < 1e-12) continue;
            const double invr = 1.0 / r;
            const double nx = dx * invr;
            const double ny = dy * invr;

            double f_rep = 0.0, f_att = 0.0, f_dpd = 0.0;
            if (in_rep) {
                f_rep = k2_rep * (dij - r);
                double dvx = (vx_use[i] - vx_use[j]) + gdot * dy;
                double dvy = (vy_use[i] - vy_use[j]);
                f_dpd = -P.zeta * (dvx * nx + dvy * ny);
                if (record_obs) n_rep++;
            } else {
                // bonded && r >= dij
                double ext = r - dij;
                f_att = (ext <= P.ell1) ? (-k2_att * ext) : (-att_slope2 * (prc[k] - r));
            }

            const double f_tot = f_rep + f_att + f_dpd;
            const double fxij = f_tot * nx;
            const double fyij = f_tot * ny;
            fx[i] += fxij; fy[i] += fyij;
            fx[j] -= fxij; fy[j] -= fyij;

            if (record_obs) {
                double s_r = -dy * (f_rep * nx);
                double s_a = -dy * (f_att * nx);
                double s_d = -dy * (f_dpd * nx);
                w_rep += s_r; w_att += s_a; w_dpd += s_d;

                if (record_slabs) {
                    int bi = static_cast<int>(y[i] * inv_sh); if (bi >= nbins) bi = nbins - 1; else if (bi < 0) bi = 0;
                    int bj = static_cast<int>(y[j] * inv_sh); if (bj >= nbins) bj = nbins - 1; else if (bj < 0) bj = 0;
                    double hs = 0.5 / slab_area;
                    double sr_h = s_r * hs, sa_h = s_a * hs, sd_h = s_d * hs;
                    double st_h = sr_h + sa_h + sd_h;
                    slab_sxy[bi] += st_h; slab_sxy[bj] += st_h;
                    slab_srep[bi] += sr_h; slab_srep[bj] += sr_h;
                    slab_satt[bi] += sa_h; slab_satt[bj] += sa_h;
                    slab_sdpd[bi] += sd_h; slab_sdpd[bj] += sd_h;
                    slab_alpha_den[bi] += 0.5; slab_alpha_den[bj] += 0.5;
                    if (bonded) { slab_alpha_num[bi] += 0.5; slab_alpha_num[bj] += 0.5; }
                }

                if (record_bond_stats && !in_rep) {
                    int br = static_cast<int>((r - dij) / P.ell2 * NBINS_R);
                    if (br >= 0 && br < NBINS_R) {
                        hist_elig_r[br] += 1.0;
                        hist_bond_r[br] += 1.0;
                    }
                    double th = std::atan2(dy, dx); if (th < 0.0) th += PI;
                    int bt = static_cast<int>(th / PI * NBINS_TH);
                    if (bt >= NBINS_TH) bt = NBINS_TH - 1; else if (bt < 0) bt = 0;
                    hist_elig_th[bt] += 1.0;
                    hist_bond_th[bt] += 1.0;
                    sum_bond_fxy += s_a;
                    sum_bond_stretch += (r - dij);
                    sum_bond_cnt += 1.0;
                }
            }
        }

        if (record_obs) {
            double kin_xy = 0.0, ke_y = 0.0;
            for (int i = 0; i < N; ++i) {
                kin_xy -= P.mass * vx_use[i] * vy_use[i];
                ke_y += 0.5 * P.mass * vy_use[i] * vy_use[i];
            }
            s_rep = w_rep / area; s_att = w_att / area; s_dpd = w_dpd / area; s_kin = kin_xy / area;
            s_tot = s_rep + s_att + s_dpd + s_kin;
            z_rep = 2.0 * n_rep / N; z_el = 2.0 * n_elig / N;
            n_elig_inst = n_elig; n_bond_inst = n_bnd;
            alpha_inst = (n_elig > 0) ? (static_cast<double>(n_bnd) / n_elig) : 0.0;
            T_kin = 2.0 * ke_y / N;

            if (record_slabs) {
                for (int i = 0; i < N; ++i) {
                    int bi = static_cast<int>(y[i] * inv_sh); if (bi >= nbins) bi = nbins - 1; else if (bi < 0) bi = 0;
                    slab_phi[bi] += 0.25 * PI * d[i] * d[i] / slab_area;
                    slab_vx[bi] += vx_use[i] + gdot * y[i];
                    slab_cnt[bi] += 1.0;
                }
                slab_samples++;
            }
            if (record_bond_stats) bond_stat_samples++;
        }
    }

    void step(bool do_bond_kinetics, double dt_bond,
              bool record_obs, bool record_slabs, bool record_bond_stats) {
        const double dt = P.dt;
        const double hdt = 0.5 * dt;
        const double invm = 1.0 / P.mass;

        double max_du2 = 0.0;
        for (int i = 0; i < N; ++i) {
            double ax = fx[i] * invm - gdot * uy[i];
            double ay = fy[i] * invm;
            double dux_step = ux[i] * dt + 0.5 * ax * dt * dt;
            double duy_step = uy[i] * dt + 0.5 * ay * dt * dt;
            double du2 = dux_step * dux_step + duy_step * duy_step;
            if (du2 > max_du2) max_du2 = du2;

            double dx_step = dux_step + gdot * y[i] * dt;
            x[i] += dx_step;
            y[i] += duy_step;
            x_unwrap[i] += dx_step;
            y_unwrap[i] += duy_step;

            ux_pred[i] = ux[i] + dt * ax;
            uy_pred[i] = uy[i] + dt * ay;
            ux[i] += hdt * ax;
            uy[i] += hdt * ay;
        }

        double dgamma = gdot * dt;
        gamma_cum += dgamma;
        le_shift += dgamma * P.Ly;
        le_shift -= std::floor(le_shift * invLx + 0.5) * P.Lx;
        t_sim += dt;

        wrap_coords();

        skin_accum += 2.0 * std::sqrt(max_du2) + std::abs(gdot) * max_rlist * dt;
        if (skin_accum >= 0.85 * P.skin) {
            rebuild_nlist(true);
        }

        compute_forces(ux_pred, uy_pred, do_bond_kinetics, dt_bond, record_obs, record_slabs, record_bond_stats);

        for (int i = 0; i < N; ++i) {
            double ax = fx[i] * invm - gdot * uy_pred[i];
            double ay = fy[i] * invm;
            ux[i] += hdt * ax;
            uy[i] += hdt * ay;
        }

        if (P.stress_ctrl) {
            double dgdot = (P.sigma_target - s_tot) / P.baro_eta * dt;
            gdot += dgdot;
            if (gdot < -0.05) gdot = -0.05;
            if (gdot > 0.5) gdot = 0.5;
        }
    }

    void prepare_initial_state() {
        int nx = static_cast<int>(std::ceil(std::sqrt(N * P.Lx / P.Ly)));
        int ny = static_cast<int>(std::ceil(static_cast<double>(N) / nx));
        double dx0 = P.Lx / nx, dy0 = P.Ly / ny;
        int idx = 0;
        for (int iy = 0; iy < ny && idx < N; ++iy) {
            for (int ix = 0; ix < nx && idx < N; ++ix) {
                x[idx] = (ix + 0.5 + 0.2 * (rng.uniform() - 0.5)) * dx0;
                y[idx] = (iy + 0.5 + 0.2 * (rng.uniform() - 0.5)) * dy0;
                ux[idx] = uy[idx] = 0.0;
                idx++;
            }
        }
        wrap_coords();

        double saved_gdot = gdot;
        int saved_sb = P.static_bonds;
        double saved_kp = P.k_plus, saved_km = P.k_minus;
        int saved_sc = P.stress_ctrl;
        double saved_dt = P.dt;

        gdot = 0.0; P.static_bonds = 0; P.k_plus = 0.0; P.k_minus = 0.0; P.stress_ctrl = 0;
        double dt_init = 0.025;
        P.dt = dt_init;
        double gam_lang = 1.0;

        auto langevin_steps = [&](int nsteps, double T_start, double T_end) {
            rebuild_nlist(false);
            compute_forces(ux, uy, false, 0.0, false, false, false);
            for (int s = 0; s < nsteps; ++s) {
                double frac = (nsteps > 1) ? static_cast<double>(s) / (nsteps - 1) : 1.0;
                double T = T_start + frac * (T_end - T_start);
                double noise = (T > 0.0) ? std::sqrt(2.0 * gam_lang * T / dt_init) : 0.0;
                double max_du2 = 0.0;
                for (int i = 0; i < N; ++i) {
                    double ax = (fx[i] - gam_lang * ux[i] + (noise > 0.0 ? noise * rng.normal() : 0.0)) / P.mass;
                    double ay = (fy[i] - gam_lang * uy[i] + (noise > 0.0 ? noise * rng.normal() : 0.0)) / P.mass;
                    ux[i] += 0.5 * dt_init * ax;
                    uy[i] += 0.5 * dt_init * ay;
                    double dx_s = ux[i] * dt_init;
                    double dy_s = uy[i] * dt_init;
                    x[i] += dx_s; y[i] += dy_s;
                    double d2 = dx_s * dx_s + dy_s * dy_s;
                    if (d2 > max_du2) max_du2 = d2;
                }
                wrap_coords();
                skin_accum += 2.0 * std::sqrt(max_du2);
                if (skin_accum >= 0.85 * P.skin) rebuild_nlist(false);
                compute_forces(ux, uy, false, 0.0, false, false, false);
                for (int i = 0; i < N; ++i) {
                    double ax = (fx[i] - gam_lang * ux[i] + (noise > 0.0 ? noise * rng.normal() : 0.0)) / P.mass;
                    double ay = (fy[i] - gam_lang * uy[i] + (noise > 0.0 ? noise * rng.normal() : 0.0)) / P.mass;
                    ux[i] += 0.5 * dt_init * ax;
                    uy[i] += 0.5 * dt_init * ay;
                }
            }
        };

        // Melt and randomize
        langevin_steps(2000, 0.08, 0.08);
        if (P.init_mode == "annealed") {
            langevin_steps(P.anneal_steps, P.anneal_T0, 1e-4);
        } else {
            langevin_steps(1500, 0.04, 1e-4);
        }
        langevin_steps(1500, 0.0, 0.0);

        P.dt = saved_dt; P.static_bonds = saved_sb; P.k_plus = saved_kp; P.k_minus = saved_km;
        P.stress_ctrl = saved_sc; gdot = saved_gdot;
        std::fill(ux.begin(), ux.end(), 0.0);
        std::fill(uy.begin(), uy.end(), 0.0);
        le_shift = 0.0; gamma_cum = 0.0; t_sim = 0.0;

        double p_eq = 0.0;
        if (P.init_bonded == 0) p_eq = 0.0;
        else if (P.init_bonded == 1) p_eq = 1.0;
        else if (P.static_bonds) p_eq = 1.0;
        else if (P.k_plus + P.k_minus > 0.0) p_eq = P.k_plus / (P.k_plus + P.k_minus);

        if (P.init_mode == "prefluidized") {
            double target_gdot = gdot;
            int target_sc = P.stress_ctrl;
            P.stress_ctrl = 0; gdot = P.pre_gdot;
            initialize_bonds_prob(0.0, false);
            compute_forces(ux, uy, false, 0.0, false, false, false);
            long long pre_steps = static_cast<long long>(std::ceil(P.pre_gamma / (P.pre_gdot * P.dt)));
            int bstride = std::max(1, P.bond_stride);
            double lam = P.k_plus + P.k_minus;
            if (lam * P.dt * bstride > 0.01) bstride = std::max(1, static_cast<int>(0.01 / (lam * P.dt)));
            for (long long s = 1; s <= pre_steps; ++s) {
                bool do_bk = (s % bstride == 0);
                step(do_bk, bstride * P.dt, false, false, false);
            }
            gamma_cum = 0.0; t_sim = 0.0;
            P.stress_ctrl = target_sc;
            gdot = (target_sc && P.init_gdot >= 0.0) ? P.init_gdot : target_gdot;
        } else if (P.init_mode == "seeded_band") {
            initialize_bonds_prob(p_eq, true);
            double f = P.seed_band_frac;
            double y0 = (0.5 - 0.5 * f) * P.Ly;
            double y1 = (0.5 + 0.5 * f) * P.Ly;
            for (int i = 0; i < N; ++i) {
                double v_targ = 0.0;
                if (y[i] < y0) v_targ = 0.0;
                else if (y[i] <= y1) v_targ = (gdot / f) * (y[i] - y0);
                else v_targ = gdot * P.Ly;
                ux[i] = v_targ - gdot * y[i];
                uy[i] = 0.0;
            }
        } else {
            initialize_bonds_prob(p_eq, false);
            if (p_eq > 0.0 || P.static_bonds) {
                double tmp_g = gdot; int tmp_sc = P.stress_ctrl;
                gdot = 0.0; P.stress_ctrl = 0;
                compute_forces(ux, uy, false, 0.0, false, false, false);
                for (int s = 0; s < 400; ++s) {
                    double max_du2 = 0.0;
                    for (int i = 0; i < N; ++i) {
                        double ax = (fx[i] - 2.0 * ux[i]) / P.mass;
                        double ay = (fy[i] - 2.0 * uy[i]) / P.mass;
                        ux[i] += 0.5 * P.dt * ax; uy[i] += 0.5 * P.dt * ay;
                        double dx_s = ux[i] * P.dt, dy_s = uy[i] * P.dt;
                        x[i] += dx_s; y[i] += dy_s;
                        double d2 = dx_s * dx_s + dy_s * dy_s;
                        if (d2 > max_du2) max_du2 = d2;
                    }
                    wrap_coords();
                    skin_accum += 2.0 * std::sqrt(max_du2);
                    if (skin_accum >= 0.85 * P.skin) rebuild_nlist(true);
                    compute_forces(ux, uy, false, 0.0, false, false, false);
                    for (int i = 0; i < N; ++i) {
                        double ax = (fx[i] - 2.0 * ux[i]) / P.mass;
                        double ay = (fy[i] - 2.0 * uy[i]) / P.mass;
                        ux[i] += 0.5 * P.dt * ax; uy[i] += 0.5 * P.dt * ay;
                    }
                }
                std::fill(ux.begin(), ux.end(), 0.0);
                std::fill(uy.begin(), uy.end(), 0.0);
                gdot = tmp_g; P.stress_ctrl = tmp_sc;
            }
        }

        // Remove any residual COM peculiar velocity
        double mx = 0.0, my = 0.0;
        for (int i = 0; i < N; ++i) { mx += ux[i]; my += uy[i]; }
        mx /= N; my /= N;
        for (int i = 0; i < N; ++i) { ux[i] -= mx; uy[i] -= my; }

        std::fill(x_unwrap.begin(), x_unwrap.end(), 0.0);
        std::fill(y_unwrap.begin(), y_unwrap.end(), 0.0);
        compute_forces(ux, uy, false, 0.0, true, false, false);
    }

    void run() {
        prepare_initial_state();

        std::ofstream f_ts(P.out_prefix + "_ts.dat");
        f_ts << "# t gamma gdot s_tot s_rep s_att s_dpd s_kin alpha z_rep z_el T_kin\n";

        std::ofstream f_st;
        if (P.write_profiles) {
            f_st.open(P.out_prefix + "_spacetime.dat");
            f_st << "# gamma bin y_center vx_loc gdot_loc alpha_loc phi_loc sxy_loc satt_loc\n";
        }

        long long nsteps = 0;
        if (P.stress_ctrl) {
            double tmax = (P.t_max > 0.0) ? P.t_max : (P.gamma_total / std::max(1e-5, P.gdot));
            nsteps = static_cast<long long>(std::ceil(tmax / P.dt));
        } else {
            nsteps = static_cast<long long>(std::ceil(P.gamma_total / (P.gdot * P.dt)));
        }

        long long out_steps = P.stress_ctrl
            ? std::max(1LL, static_cast<long long>(std::round(P.out_every / P.dt)))
            : std::max(1LL, static_cast<long long>(std::round(P.out_every / (P.gdot * P.dt))));
        long long obs_stride = std::max(1LL, out_steps / 20);

        int bstride = std::max(1, P.bond_stride);
        double lam = P.k_plus + P.k_minus;
        if (lam > 0.0 && lam * P.dt * bstride > 0.01) {
            bstride = std::max(1, static_cast<int>(0.01 / (lam * P.dt)));
        }
        double dt_bond = bstride * P.dt;

        double sum_s = 0.0, sum_s2 = 0.0, sum_srep = 0.0, sum_satt = 0.0, sum_sdpd = 0.0;
        double sum_alpha = 0.0, sum_zrep = 0.0, sum_zel = 0.0, sum_Tkin = 0.0, sum_gdot = 0.0;
        long long ss_cnt = 0;

        bool msd_started = false;
        std::vector<double> y_msd0(N, 0.0);
        double t_msd0 = 0.0, g_msd0 = 0.0;
        std::ofstream f_msd;
        if (P.measure_msd) {
            f_msd.open(P.out_prefix + "_msd.dat");
            f_msd << "# dt dgamma msd_y\n";
        }

        bool ss_started = false;
        std::vector<double> ss_vx(nbins, 0.0), ss_cnt_arr(nbins, 0.0);
        std::vector<double> ss_anum(nbins, 0.0), ss_aden(nbins, 0.0);
        std::vector<double> ss_phi(nbins, 0.0), ss_sxy(nbins, 0.0), ss_satt(nbins, 0.0);
        std::vector<double> ss_srep(nbins, 0.0), ss_sdpd(nbins, 0.0);
        long long ss_slab_samples = 0;

        auto reset_slabs = [&]() {
            std::fill(slab_sxy.begin(), slab_sxy.end(), 0.0);
            std::fill(slab_satt.begin(), slab_satt.end(), 0.0);
            std::fill(slab_srep.begin(), slab_srep.end(), 0.0);
            std::fill(slab_sdpd.begin(), slab_sdpd.end(), 0.0);
            std::fill(slab_alpha_num.begin(), slab_alpha_num.end(), 0.0);
            std::fill(slab_alpha_den.begin(), slab_alpha_den.end(), 0.0);
            std::fill(slab_phi.begin(), slab_phi.end(), 0.0);
            std::fill(slab_vx.begin(), slab_vx.end(), 0.0);
            std::fill(slab_cnt.begin(), slab_cnt.end(), 0.0);
            slab_samples = 0;
        };
        reset_slabs();

        for (long long s = 1; s <= nsteps; ++s) {
            bool in_ss = P.stress_ctrl ? (t_sim >= P.gamma_avg_start) : (gamma_cum >= P.gamma_avg_start);
            bool do_bk = (s % bstride == 0);
            bool do_obs = (P.stress_ctrl || (s % obs_stride == 0) || (s % out_steps == 0));
            bool do_slabs = (P.write_profiles && ((s % obs_stride == 0) || (s % out_steps == 0)));
            bool do_bstat = (P.measure_bonds && in_ss && (s % obs_stride == 0));

            step(do_bk, dt_bond, do_obs, do_slabs, do_bstat);

            if (do_obs && (s % obs_stride == 0)) {
                if (in_ss) {
                    if (!ss_started) {
                        ss_started = true;
                        if (P.measure_msd) {
                            msd_started = true;
                            y_msd0 = y_unwrap;
                            t_msd0 = t_sim; g_msd0 = gamma_cum;
                        }
                    }
                    sum_s += s_tot; sum_s2 += s_tot * s_tot;
                    sum_srep += s_rep; sum_satt += s_att; sum_sdpd += s_dpd;
                    sum_alpha += alpha_inst; sum_zrep += z_rep; sum_zel += z_el;
                    sum_Tkin += T_kin; sum_gdot += gdot;
                    ss_cnt++;
                }
            }

            if (s % out_steps == 0) {
                f_ts << t_sim << " " << gamma_cum << " " << gdot << " "
                     << s_tot << " " << s_rep << " " << s_att << " " << s_dpd << " " << s_kin << " "
                     << alpha_inst << " " << z_rep << " " << z_el << " " << T_kin << "\n";

                if (P.measure_msd && msd_started) {
                    double msd_y = 0.0;
                    for (int i = 0; i < N; ++i) {
                        double dy = y_unwrap[i] - y_msd0[i];
                        msd_y += dy * dy;
                    }
                    f_msd << (t_sim - t_msd0) << " " << (gamma_cum - g_msd0) << " " << (msd_y / N) << "\n";
                }

                if (P.write_profiles && slab_samples > 0) {
                    double dy_bin = P.Ly / nbins;
                    std::vector<double> vx_prof(nbins, 0.0);
                    for (int b = 0; b < nbins; ++b)
                        vx_prof[b] = (slab_cnt[b] > 0.0) ? (slab_vx[b] / slab_cnt[b]) : 0.0;
                    for (int b = 0; b < nbins; ++b) {
                        int bp = (b + 1) % nbins, bm = (b - 1 + nbins) % nbins;
                        double v_plus = vx_prof[bp] + ((b + 1 == nbins) ? gdot * P.Ly : 0.0);
                        double v_minus = vx_prof[bm] - ((b == 0) ? gdot * P.Ly : 0.0);
                        double gdot_loc = (v_plus - v_minus) / (2.0 * dy_bin);
                        double aloc = (slab_alpha_den[b] > 0.0) ? (slab_alpha_num[b] / slab_alpha_den[b]) : 0.0;
                        f_st << gamma_cum << " " << b << " " << (b + 0.5) * dy_bin << " "
                             << vx_prof[b] << " " << gdot_loc << " " << aloc << " "
                             << (slab_phi[b] / slab_samples) << " "
                             << (slab_sxy[b] / slab_samples) << " "
                             << (slab_satt[b] / slab_samples) << "\n";
                    }
                    if (in_ss) {
                        for (int b = 0; b < nbins; ++b) {
                            ss_vx[b] += slab_vx[b]; ss_cnt_arr[b] += slab_cnt[b];
                            ss_anum[b] += slab_alpha_num[b]; ss_aden[b] += slab_alpha_den[b];
                            ss_phi[b] += slab_phi[b]; ss_sxy[b] += slab_sxy[b];
                            ss_satt[b] += slab_satt[b]; ss_srep[b] += slab_srep[b]; ss_sdpd[b] += slab_sdpd[b];
                        }
                        ss_slab_samples += slab_samples;
                    }
                    reset_slabs();
                }
            }
        }

        if (P.write_profiles && ss_slab_samples > 0) {
            std::ofstream f_prof(P.out_prefix + "_profile.dat");
            f_prof << "# bin y_center vx gdot_loc alpha phi sxy srep satt sdpd\n";
            double dy_bin = P.Ly / nbins;
            double gdot_mean = (ss_cnt > 0) ? (sum_gdot / ss_cnt) : gdot;
            std::vector<double> vx_prof(nbins, 0.0);
            for (int b = 0; b < nbins; ++b)
                vx_prof[b] = (ss_cnt_arr[b] > 0.0) ? (ss_vx[b] / ss_cnt_arr[b]) : 0.0;
            for (int b = 0; b < nbins; ++b) {
                int bp = (b + 1) % nbins, bm = (b - 1 + nbins) % nbins;
                double v_plus = vx_prof[bp] + ((b + 1 == nbins) ? gdot_mean * P.Ly : 0.0);
                double v_minus = vx_prof[bm] - ((b == 0) ? gdot_mean * P.Ly : 0.0);
                double gdot_loc = (v_plus - v_minus) / (2.0 * dy_bin);
                double aloc = (ss_aden[b] > 0.0) ? (ss_anum[b] / ss_aden[b]) : 0.0;
                f_prof << b << " " << (b + 0.5) * dy_bin << " "
                       << vx_prof[b] << " " << gdot_loc << " " << aloc << " "
                       << (ss_phi[b] / ss_slab_samples) << " "
                       << (ss_sxy[b] / ss_slab_samples) << " "
                       << (ss_srep[b] / ss_slab_samples) << " "
                       << (ss_satt[b] / ss_slab_samples) << " "
                       << (ss_sdpd[b] / ss_slab_samples) << "\n";
            }
        }

        if (P.measure_bonds && bond_stat_samples > 0) {
            std::ofstream f_bs(P.out_prefix + "_bondstats.dat");
            f_bs << "# bond_stat_samples=" << bond_stat_samples
                 << " mean_bond_stretch=" << (sum_bond_cnt > 0 ? sum_bond_stretch / sum_bond_cnt : 0.0)
                 << " mean_sxy_per_bond=" << (sum_bond_cnt > 0 ? sum_bond_fxy / sum_bond_cnt : 0.0)
                 << " mean_nbond_stretched=" << (sum_bond_cnt / bond_stat_samples) << "\n";
            for (int b = 0; b < NBINS_R; ++b)
                f_bs << "R " << b << " " << (b + 0.5) * P.ell2 / NBINS_R << " "
                     << hist_elig_r[b] / bond_stat_samples << " " << hist_bond_r[b] / bond_stat_samples << "\n";
            for (int b = 0; b < NBINS_TH; ++b)
                f_bs << "TH " << b << " " << (b + 0.5) * PI / NBINS_TH << " "
                     << hist_elig_th[b] / bond_stat_samples << " " << hist_bond_th[b] / bond_stat_samples << "\n";
        }

        double m_s = ss_cnt ? sum_s / ss_cnt : s_tot;
        double std_s = ss_cnt ? std::sqrt(std::max(0.0, sum_s2 / ss_cnt - m_s * m_s)) : 0.0;
        std::printf("SUMMARY N=%d Lx=%.2f Ly=%.2f kp=%.6g km=%.6g sb=%d kb=%.4g ell2=%.4g gdot=%.6g "
                    "sigma=%.8g std=%.6g s_rep=%.8g s_att=%.8g s_dpd=%.8g alpha=%.6g z_rep=%.5g z_el=%.5g T_kin=%.4g gamma_end=%.4g rebuilds=%lld\n",
                    N, P.Lx, P.Ly, P.k_plus, P.k_minus, P.static_bonds, P.kappa_b, P.ell2,
                    ss_cnt ? sum_gdot / ss_cnt : gdot,
                    m_s, std_s,
                    ss_cnt ? sum_srep / ss_cnt : s_rep,
                    ss_cnt ? sum_satt / ss_cnt : s_att,
                    ss_cnt ? sum_sdpd / ss_cnt : s_dpd,
                    ss_cnt ? sum_alpha / ss_cnt : alpha_inst,
                    ss_cnt ? sum_zrep / ss_cnt : z_rep,
                    ss_cnt ? sum_zel / ss_cnt : z_el,
                    ss_cnt ? sum_Tkin / ss_cnt : T_kin,
                    gamma_cum, n_rebuilds);
    }
};

int main(int argc, char** argv) {
    Params P;
    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        auto get_next = [&]() -> std::string {
            if (i + 1 >= argc) { std::cerr << "Missing value for " << arg << "\n"; std::exit(1); }
            return argv[++i];
        };
        if (arg == "--Lx") P.Lx = std::stod(get_next());
        else if (arg == "--Ly") P.Ly = std::stod(get_next());
        else if (arg == "--phi") P.phi = std::stod(get_next());
        else if (arg == "--kappa") P.kappa = std::stod(get_next());
        else if (arg == "--kappa_b") P.kappa_b = std::stod(get_next());
        else if (arg == "--ell2") { P.ell2 = std::stod(get_next()); P.ell1 = 0.9 * P.ell2; }
        else if (arg == "--ell1") P.ell1 = std::stod(get_next());
        else if (arg == "--zeta") P.zeta = std::stod(get_next());
        else if (arg == "--kp") P.k_plus = std::stod(get_next());
        else if (arg == "--km") P.k_minus = std::stod(get_next());
        else if (arg == "--static_bonds") P.static_bonds = std::stoi(get_next());
        else if (arg == "--gdot") P.gdot = std::stod(get_next());
        else if (arg == "--stress_ctrl") P.stress_ctrl = std::stoi(get_next());
        else if (arg == "--sigma_target") P.sigma_target = std::stod(get_next());
        else if (arg == "--baro_eta") P.baro_eta = std::stod(get_next());
        else if (arg == "--dt") P.dt = std::stod(get_next());
        else if (arg == "--skin") P.skin = std::stod(get_next());
        else if (arg == "--bond_stride") P.bond_stride = std::stoi(get_next());
        else if (arg == "--gamma") P.gamma_total = std::stod(get_next());
        else if (arg == "--gamma_avg") P.gamma_avg_start = std::stod(get_next());
        else if (arg == "--t_max") P.t_max = std::stod(get_next());
        else if (arg == "--out_every") P.out_every = std::stod(get_next());
        else if (arg == "--nbins") P.nbins = std::stoi(get_next());
        else if (arg == "--init") P.init_mode = get_next();
        else if (arg == "--anneal_T0") P.anneal_T0 = std::stod(get_next());
        else if (arg == "--anneal_steps") P.anneal_steps = std::stoi(get_next());
        else if (arg == "--pre_gdot") P.pre_gdot = std::stod(get_next());
        else if (arg == "--pre_gamma") P.pre_gamma = std::stod(get_next());
        else if (arg == "--init_gdot") P.init_gdot = std::stod(get_next());
        else if (arg == "--init_bonded") P.init_bonded = std::stoi(get_next());
        else if (arg == "--seed_band_frac") P.seed_band_frac = std::stod(get_next());
        else if (arg == "--seed") P.seed = std::stoull(get_next());
        else if (arg == "--out") P.out_prefix = get_next();
        else if (arg == "--write_profiles") P.write_profiles = std::stoi(get_next());
        else if (arg == "--measure_msd") P.measure_msd = std::stoi(get_next());
        else if (arg == "--measure_bonds") P.measure_bonds = std::stoi(get_next());
        else if (arg == "--selftest") P.selftest = std::stoi(get_next());
        else { std::cerr << "Unknown arg: " << arg << "\n"; return 1; }
    }
    Sim sim(P);
    if (P.selftest) {
        sim.prepare_initial_state();
        sim.le_shift = 0.37 * P.Lx;
        sim.gdot = 0.013;
        for (int i = 0; i < sim.N; ++i) {
            sim.ux[i] = 0.05 * (sim.rng.uniform() - 0.5);
            sim.uy[i] = 0.05 * (sim.rng.uniform() - 0.5);
        }
        sim.initialize_bonds_prob(0.6, false);
        // Also test rebuild preserving bonds!
        sim.rebuild_nlist(true);
        sim.compute_forces(sim.ux, sim.uy, false, 0.0, true, false, false);
        auto fx_vl = sim.fx, fy_vl = sim.fy;
        double s_vl = sim.s_tot;

        // Build lookup of active bonds from pbond
        std::vector<std::vector<int>> bmap(sim.N);
        for (size_t k = 0; k < sim.pi.size(); ++k) {
            if (sim.pbond[k]) {
                int a = std::min(sim.pi[k], sim.pj[k]), b = std::max(sim.pi[k], sim.pj[k]);
                bmap[a].push_back(b);
            }
        }
        auto is_b = [&](int i, int j) {
            if (i > j) std::swap(i, j);
            for (int v : bmap[i]) if (v == j) return true;
            return false;
        };

        std::vector<double> fx_bf(sim.N, 0.0), fy_bf(sim.N, 0.0);
        double w_tot = 0.0;
        const double k2_rep = 2.0 * P.kappa, k2_att = 2.0 * P.kappa_b;
        const double att_slope2 = (P.ell2 > P.ell1) ? (k2_att * P.ell1 / (P.ell2 - P.ell1)) : 0.0;
        int np_bf = 0;
        for (int i = 0; i < sim.N; ++i) {
            for (int j = i + 1; j < sim.N; ++j) {
                double dx, dy;
                sim.min_image(sim.x[i] - sim.x[j], sim.y[i] - sim.y[j], dx, dy);
                double r2 = dx * dx + dy * dy;
                double dij = 0.5 * (sim.d[i] + sim.d[j]);
                double rc = dij + P.ell2;
                if (r2 >= rc * rc) continue;
                np_bf++;
                double r = std::sqrt(r2), nx = dx / r, ny = dy / r;
                double f = 0.0;
                if (r < dij) {
                    f += k2_rep * (dij - r);
                    double dvx = (sim.ux[i] - sim.ux[j]) + sim.gdot * dy;
                    double dvy = (sim.uy[i] - sim.uy[j]);
                    f -= P.zeta * (dvx * nx + dvy * ny);
                } else if (P.static_bonds || is_b(i, j)) {
                    double ext = r - dij;
                    f += (ext <= P.ell1) ? (-k2_att * ext) : (-att_slope2 * (rc - r));
                }
                fx_bf[i] += f * nx; fy_bf[i] += f * ny;
                fx_bf[j] -= f * nx; fy_bf[j] -= f * ny;
                w_tot += -dy * (f * nx);
            }
        }
        double kin = 0.0;
        for (int i = 0; i < sim.N; ++i) kin -= P.mass * sim.ux[i] * sim.uy[i];
        double s_bf = (w_tot + kin) / (P.Lx * P.Ly);
        double max_err = 0.0;
        for (int i = 0; i < sim.N; ++i) {
            max_err = std::max(max_err, std::abs(fx_vl[i] - fx_bf[i]));
            max_err = std::max(max_err, std::abs(fy_vl[i] - fy_bf[i]));
        }
        std::printf("SELFTEST N=%d M_nlist=%zu np_bf=%d n_elig_vl=%d max_F_err=%.3e s_err=%.3e\n",
                    sim.N, sim.pi.size(), np_bf, sim.n_elig_inst, max_err, std::abs(s_vl - s_bf));
        return (max_err < 1e-12 && np_bf == sim.n_elig_inst && std::abs(s_vl - s_bf) < 1e-12) ? 0 : 2;
    }
    sim.run();
    return 0;
}
