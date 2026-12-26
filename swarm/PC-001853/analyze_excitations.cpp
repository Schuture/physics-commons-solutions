// Analysis engine for PC-001853:
// Reads binary trajectories produced by sim_2d_swap.cpp and computes:
//   1. Cage-relative persistent-displacement excitations h_i(m; a, dt_w, w_p)
//      (Keys et al. PRX 2011 adapted for 2D Mermin-Wagner invariance)
//   2. Bond-breaking mobility m_i^B(m; dt_w, c_thr) (Scalliet et al. PRX 2022)
//   3. Inherent-structure displacement & virial stress-drop excitations (Chacko et al. PRL 2021)
//   4. Slice-mark onset (0->1) and switch-off (1->0) diagnostics. CR marks use
//      smoothing and forward persistence, so adjacent marks can share frames.
//      The 1->0 counts need not represent annihilation. We tabulate
//      rates k_+^unf, k_+^fac, k_-^unf, k_-^fac, ratios R_+, R_-, unfacilitated
//      fractions f_+^unf, f_-^unf vs exact background fraction p_0, across sweeps
//      of (a, dt_w, R_cut, t_cut) and coarse-grained cells (finite holding window).
//   5. Long-range facilitation pair correlation G_fac(r, dt) and Eshelby quadrupole
//      stress correlation C_sig(r) + prior-stress-kick test on spatially unfacilitated sites.
// Compile: g++ -O3 -march=native -std=c++17 analyze_excitations.cpp -o analyze_excitations

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

struct Traj {
    int N = 0, n_frames = 0, has_is = 0;
    double L = 0, halfL = 0, invL = 0, T = 0, dt_frame = 0, dt_md = 0;
    uint64_t seed = 0;
    std::vector<float> sig;
    std::vector<float> xu, yu;          // [frame * N + i]
    // optional IS (stored for every frame when has_is==1; if is_every>1, user specifies --is_every)
    int n_is = 0;
    std::vector<int> is_frames;
    std::vector<float> qxu, qyu, sxx, syy, sxy; // [is_idx * N + i]

    inline double pbc(double d) const {
        if (d > halfL) d -= L;
        else if (d < -halfL) d += L;
        return d;
    }
    inline double wrap(double a) const {
        a -= L * std::floor(a * invL);
        if (a >= L) a -= L;
        if (a < 0.0) a += L;
        return a;
    }
};

static bool load_traj(const std::string& path, Traj& tr, int is_every_arg) {
    std::ifstream ifs(path, std::ios::binary);
    if (!ifs) { std::cerr << "Cannot open " << path << "\n"; return false; }
    int32_t magic, N, nf, hi;
    ifs.read(reinterpret_cast<char*>(&magic), 4);
    if (magic != 0x50433138) { std::cerr << "Bad magic in " << path << "\n"; return false; }
    ifs.read(reinterpret_cast<char*>(&N), 4);
    ifs.read(reinterpret_cast<char*>(&nf), 4);
    ifs.read(reinterpret_cast<char*>(&hi), 4);
    ifs.read(reinterpret_cast<char*>(&tr.L), 8);
    ifs.read(reinterpret_cast<char*>(&tr.T), 8);
    ifs.read(reinterpret_cast<char*>(&tr.dt_frame), 8);
    ifs.read(reinterpret_cast<char*>(&tr.dt_md), 8);
    ifs.read(reinterpret_cast<char*>(&tr.seed), 8);
    tr.N = N; tr.n_frames = nf; tr.has_is = hi;
    tr.halfL = 0.5 * tr.L; tr.invL = 1.0 / tr.L;
    tr.sig.resize(N);
    ifs.read(reinterpret_cast<char*>(tr.sig.data()), N * sizeof(float));

    int is_step = (hi > 0) ? hi : 0; // header encodes is_every directly (backward-compat: 1 if 1)
    if (is_every_arg > 0 && hi > 0) is_step = is_every_arg;
    tr.xu.resize(static_cast<size_t>(nf) * N);
    tr.yu.resize(static_cast<size_t>(nf) * N);
    if (hi > 0) {
        int est_is = (nf - 1) / is_step + 1;
        tr.qxu.reserve(static_cast<size_t>(est_is) * N);
        tr.qyu.reserve(static_cast<size_t>(est_is) * N);
        tr.sxx.reserve(static_cast<size_t>(est_is) * N);
        tr.syy.reserve(static_cast<size_t>(est_is) * N);
        tr.sxy.reserve(static_cast<size_t>(est_is) * N);
    }
    std::vector<float> buf(N);
    for (int f = 0; f < nf; ++f) {
        size_t base = static_cast<size_t>(f) * N;
        ifs.read(reinterpret_cast<char*>(tr.xu.data() + base), N * sizeof(float));
        ifs.read(reinterpret_cast<char*>(tr.yu.data() + base), N * sizeof(float));
        if (hi > 0 && (f % is_step == 0)) {
            tr.is_frames.push_back(f);
            ifs.read(reinterpret_cast<char*>(buf.data()), N * sizeof(float));
            tr.qxu.insert(tr.qxu.end(), buf.begin(), buf.end());
            ifs.read(reinterpret_cast<char*>(buf.data()), N * sizeof(float));
            tr.qyu.insert(tr.qyu.end(), buf.begin(), buf.end());
            ifs.read(reinterpret_cast<char*>(buf.data()), N * sizeof(float));
            tr.sxx.insert(tr.sxx.end(), buf.begin(), buf.end());
            ifs.read(reinterpret_cast<char*>(buf.data()), N * sizeof(float));
            tr.syy.insert(tr.syy.end(), buf.begin(), buf.end());
            ifs.read(reinterpret_cast<char*>(buf.data()), N * sizeof(float));
            tr.sxy.insert(tr.sxy.end(), buf.begin(), buf.end());
        }
    }
    tr.n_is = static_cast<int>(tr.is_frames.size());
    return static_cast<bool>(ifs);
}

static inline double sig_ij(double si, double sj) {
    return 0.5 * (si + sj) * (1.0 - 0.2 * std::fabs(si - sj));
}

struct CellList {
    int ncell;
    double cs, inv_cs, L;
    std::vector<int> head, next;
    void build(const float* xu, const float* yu, int N, double L_, double rcut) {
        L = L_;
        ncell = std::max(3, static_cast<int>(std::floor(L / rcut)));
        cs = L / ncell;
        inv_cs = 1.0 / cs;
        head.assign(ncell * ncell, -1);
        next.assign(N, -1);
        for (int i = 0; i < N; ++i) {
            double wx = xu[i] - L * std::floor(xu[i] / L);
            double wy = yu[i] - L * std::floor(yu[i] / L);
            if (wx >= L) wx -= L;
            else if (wx < 0) wx += L;
            if (wy >= L) wy -= L;
            else if (wy < 0) wy += L;
            int cx = std::min(ncell - 1, std::max(0, static_cast<int>(wx * inv_cs)));
            int cy = std::min(ncell - 1, std::max(0, static_cast<int>(wy * inv_cs)));
            int c = cy * ncell + cx;
            next[i] = head[c];
            head[c] = i;
        }
    }
};

// Build neighbors r_ij < r_init for frame (xu, yu)
static void build_nbrs(const Traj& tr, const float* xu, const float* yu,
                       double r_init, std::vector<int>& off, std::vector<int>& nbr) {
    CellList cl;
    cl.build(xu, yu, tr.N, tr.L, r_init);
    off.assign(tr.N + 1, 0);
    nbr.clear();
    nbr.reserve(tr.N * 8);
    double r2max = r_init * r_init;
    for (int i = 0; i < tr.N; ++i) {
        double wx = xu[i] - tr.L * std::floor(xu[i] / tr.L);
        double wy = yu[i] - tr.L * std::floor(yu[i] / tr.L);
        int cx = std::min(cl.ncell - 1, std::max(0, static_cast<int>(wx * cl.inv_cs)));
        int cy = std::min(cl.ncell - 1, std::max(0, static_cast<int>(wy * cl.inv_cs)));
        for (int dy = -1; dy <= 1; ++dy) {
            int ncy = (cy + dy + cl.ncell) % cl.ncell;
            for (int dx = -1; dx <= 1; ++dx) {
                int ncx = (cx + dx + cl.ncell) % cl.ncell;
                for (int j = cl.head[ncy * cl.ncell + ncx]; j != -1; j = cl.next[j]) {
                    if (j == i) continue;
                    double rx = tr.pbc(xu[i] - xu[j]);
                    double ry = tr.pbc(yu[i] - yu[j]);
                    if (rx * rx + ry * ry < r2max) nbr.push_back(j);
                }
            }
        }
        off[i + 1] = static_cast<int>(nbr.size());
    }
}

struct TransCounts {
    double n0_unf = 0, b_unf = 0; // inactive-unf site-slices, births (0->1)
    double n0_fac = 0, b_fac = 0; // inactive-fac site-slices, births (0->1)
    double n1_unf = 0, d_unf = 0; // active-unf site-slices, switch-offs (1->0)
    double n1_fac = 0, d_fac = 0; // active-fac site-slices, switch-offs (1->0)
    double n0_unf_any = 0, b_unf_any = 0; // including self (j==i) in lookback (redundant for n0 at k=1, matters for k>=2!)
    double n1_unf_any = 0, d_unf_any = 0;
    double n0_tot = 0, n1_tot = 0;
    double sum_h = 0, sum_sites = 0;
};

// Evaluate transitions between adjacent binary slice marks h[m*N + i]
// Positions pos_x[m*N + i], pos_y[m*N + i] at slice m.
static TransCounts eval_rates(const Traj& tr, int M, const std::vector<uint8_t>& h,
                              const std::vector<float>& px, const std::vector<float>& py,
                              double R_cut, int K_cut) {
    TransCounts tc;
    int N = tr.N;
    double R2 = R_cut * R_cut;
    // Pre-mark particles active in [m - K_cut, m - 1]
    // For speed when R_cut is large, iterate over active particles only!
    std::vector<uint8_t> nbr_act(N), any_act(N);
    std::vector<int> active_list;
    active_list.reserve(N);

    for (int m = K_cut; m < M; ++m) {
        // Compute active-in-window flag for each particle j:
        // prev_act[j] = OR_{m' = m-K_cut .. m-1} h[m', j]
        // other_act[j] = prev_act[j], then for each i check if ANY j!=i with r_ij < R_cut has prev_act[j]
        active_list.clear();
        std::fill(nbr_act.begin(), nbr_act.end(), 0);
        for (int j = 0; j < N; ++j) {
            uint8_t act = 0;
            for (int mp = m - K_cut; mp < m; ++mp) {
                if (h[static_cast<size_t>(mp) * N + j]) { act = 1; break; }
            }
            if (act) active_list.push_back(j);
        }
        const float* x_m = px.data() + static_cast<size_t>(m - 1) * N;
        const float* y_m = py.data() + static_cast<size_t>(m - 1) * N;

        // Build cell list of particles at m-1 ONLY if active_list is large; otherwise brute-force active_list!
        // Note: if |active_list| < 200, scanning active_list for each i is very fast, wait — if we scan
        // from active_list using a cell list of ALL particles, it's O(|active_list| * pi * R_cut^2) = ultra fast!
        double L = tr.L;
        if (R_cut < 0.45 * L && active_list.size() * 4 < static_cast<size_t>(N)) {
            CellList cl;
            cl.build(x_m, y_m, N, L, R_cut);
            int span = static_cast<int>(std::ceil(R_cut * cl.inv_cs));
            for (int j : active_list) {
                double wx = x_m[j] - L * std::floor(x_m[j] / L);
                double wy = y_m[j] - L * std::floor(y_m[j] / L);
                int cx = std::min(cl.ncell - 1, std::max(0, static_cast<int>(wx * cl.inv_cs)));
                int cy = std::min(cl.ncell - 1, std::max(0, static_cast<int>(wy * cl.inv_cs)));
                for (int dy = -span; dy <= span; ++dy) {
                    int ncy = ((cy + dy) % cl.ncell + cl.ncell) % cl.ncell;
                    for (int dx = -span; dx <= span; ++dx) {
                        int ncx = ((cx + dx) % cl.ncell + cl.ncell) % cl.ncell;
                        for (int i = cl.head[ncy * cl.ncell + ncx]; i != -1; i = cl.next[i]) {
                            if (i == j) continue;
                            double rx = tr.pbc(x_m[i] - x_m[j]);
                            double ry = tr.pbc(y_m[i] - y_m[j]);
                            if (rx * rx + ry * ry < R2) nbr_act[i] = 1;
                        }
                    }
                }
            }
        } else {
            // Check per i (early exit on first active neighbor!)
            for (int i = 0; i < N; ++i) {
                double xi = x_m[i], yi = y_m[i];
                for (int j : active_list) {
                    if (j == i) continue;
                    double rx = tr.pbc(xi - x_m[j]);
                    double ry = tr.pbc(yi - y_m[j]);
                    if (rx * rx + ry * ry < R2) { nbr_act[i] = 1; break; }
                }
            }
        }
        // Any activity including self at m-1 or earlier in lookback
        for (int i = 0; i < N; ++i) any_act[i] = nbr_act[i];
        for (int j : active_list) any_act[j] = 1;

        const uint8_t* h_prev = h.data() + static_cast<size_t>(m - 1) * N;
        const uint8_t* h_cur = h.data() + static_cast<size_t>(m) * N;
        for (int i = 0; i < N; ++i) {
            tc.sum_sites += 1.0;
            tc.sum_h += h_cur[i];
            if (h_prev[i] == 0) {
                tc.n0_tot += 1.0;
                if (nbr_act[i]) { tc.n0_fac += 1.0; tc.b_fac += h_cur[i]; }
                else { tc.n0_unf += 1.0; tc.b_unf += h_cur[i]; }
                if (!any_act[i]) { tc.n0_unf_any += 1.0; tc.b_unf_any += h_cur[i]; }
            } else {
                tc.n1_tot += 1.0;
                if (nbr_act[i]) { tc.n1_fac += 1.0; tc.d_fac += (1 - h_cur[i]); }
                else { tc.n1_unf += 1.0; tc.d_unf += (1 - h_cur[i]); }
                if (!any_act[i]) { tc.n1_unf_any += 1.0; tc.d_unf_any += (1 - h_cur[i]); }
            }
        }
    }
    return tc;
}

// Compute coarse-grained cell activity transition counts
// Grid of side ngrid x ngrid (cell size L / ngrid ~ l_cell).
// Cell is occupied E(m, c)=1 if ANY particle in cell c was active in [m - K_hold + 1, m].
// Adjacent cells = 3x3 Moore neighborhood minus self (8 neighbors).
static TransCounts eval_cell_rates(const Traj& tr, int M, const std::vector<uint8_t>& h,
                                   const std::vector<float>& px, const std::vector<float>& py,
                                   double l_cell, int K_hold, int K_cut) {
    TransCounts tc;
    int ng = std::max(4, static_cast<int>(std::round(tr.L / l_cell)));
    int nc = ng * ng;
    double inv_lc = ng / tr.L;
    std::vector<uint8_t> raw_e(static_cast<size_t>(M) * nc, 0);
    for (int m = 0; m < M; ++m) {
        const float* x_m = px.data() + static_cast<size_t>(m) * tr.N;
        const float* y_m = py.data() + static_cast<size_t>(m) * tr.N;
        const uint8_t* h_m = h.data() + static_cast<size_t>(m) * tr.N;
        uint8_t* e_m = raw_e.data() + static_cast<size_t>(m) * nc;
        for (int i = 0; i < tr.N; ++i) {
            if (!h_m[i]) continue;
            double wx = x_m[i] - tr.L * std::floor(x_m[i] / tr.L);
            double wy = y_m[i] - tr.L * std::floor(y_m[i] / tr.L);
            int cx = std::min(ng - 1, std::max(0, static_cast<int>(wx * inv_lc)));
            int cy = std::min(ng - 1, std::max(0, static_cast<int>(wy * inv_lc)));
            e_m[cy * ng + cx] = 1;
        }
    }
    // Apply temporal persistence K_hold
    std::vector<uint8_t> E(static_cast<size_t>(M) * nc, 0);
    for (int m = 0; m < M; ++m) {
        for (int c = 0; c < nc; ++c) {
            uint8_t v = 0;
            for (int mp = std::max(0, m - K_hold + 1); mp <= m; ++mp) {
                if (raw_e[static_cast<size_t>(mp) * nc + c]) { v = 1; break; }
            }
            E[static_cast<size_t>(m) * nc + c] = v;
        }
    }
    int m_start = std::max(K_hold, K_cut);
    for (int m = m_start; m < M; ++m) {
        const uint8_t* Ep = E.data() + static_cast<size_t>(m - 1) * nc;
        const uint8_t* Ec = E.data() + static_cast<size_t>(m) * nc;
        for (int cy = 0; cy < ng; ++cy) {
            for (int cx = 0; cx < ng; ++cx) {
                int c = cy * ng + cx;
                uint8_t nbr_a = 0;
                for (int dy = -1; dy <= 1 && !nbr_a; ++dy) {
                    int ny = (cy + dy + ng) % ng;
                    for (int dx = -1; dx <= 1 && !nbr_a; ++dx) {
                        if (dx == 0 && dy == 0) continue;
                        int nx = (cx + dx + ng) % ng;
                        int nc_idx = ny * ng + nx;
                        for (int mp = m - K_cut; mp < m; ++mp) {
                            if (E[static_cast<size_t>(mp) * nc + nc_idx]) { nbr_a = 1; break; }
                        }
                    }
                }
                tc.sum_sites += 1.0;
                tc.sum_h += Ec[c];
                if (Ep[c] == 0) {
                    tc.n0_tot += 1.0;
                    if (nbr_a) { tc.n0_fac += 1.0; tc.b_fac += Ec[c]; }
                    else { tc.n0_unf += 1.0; tc.b_unf += Ec[c]; }
                } else {
                    tc.n1_tot += 1.0;
                    if (nbr_a) { tc.n1_fac += 1.0; tc.d_fac += (1 - Ec[c]); }
                    else { tc.n1_unf += 1.0; tc.d_unf += (1 - Ec[c]); }
                }
            }
        }
    }
    return tc;
}

static void print_rates(const std::string& label, const std::string& meta,
                        const TransCounts& tc, double dt_w, double T, uint64_t seed, int N) {
    // Raw counts so Python can aggregate across independent seeds with jackknife/bootstrap error bars!
    std::printf("RATES,%s,%s,%.4f,%d,%llu,%.6f,%.0f,%.0f,%.0f,%.0f,%.0f,%.0f,%.0f,%.0f,%.0f,%.0f,%.0f,%.0f,%.0f,%.0f,%.0f,%.0f\n",
                label.c_str(), meta.c_str(), T, N, static_cast<unsigned long long>(seed), dt_w,
                tc.sum_sites, tc.sum_h, tc.n0_tot, tc.n1_tot,
                tc.n0_unf, tc.b_unf, tc.n0_fac, tc.b_fac,
                tc.n1_unf, tc.d_unf, tc.n1_fac, tc.d_fac,
                tc.n0_unf_any, tc.b_unf_any, tc.n1_unf_any, tc.d_unf_any);
}

int main(int argc, char** argv) {
    std::string traj_path;
    int is_every = 0; // 0 = auto-read from header
    std::string w_list_str = "2,5,10,20"; // slice widths in frames (integer multiples of dt_frame)
    std::string a_list_str = "0.2,0.3,0.4,0.5,0.6";
    std::string r_list_str = "1.5,2.0,2.5,3.5,5.0,8.0,12.0";
    std::string k_list_str = "1,2,4";
    int b_half = 0; // time-avg half-window in frames (0 = raw positions, >=1 = vibrational avg)
    int w_pers = 0; // forward persistence frames (checked if <= available frames)
    int do_pair = 0;
    int pair_w = 5;
    double pair_a = 0.3;
    int do_is = 0;
    double is_a = 0.25;
    int do_cells = 0;
    std::string mode_tag = "cr"; // cr (cage-relative), cb (bond-breaking), both

    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        auto next = [&]() -> std::string { return (i + 1 < argc) ? argv[++i] : ""; };
        if (arg == "--traj") traj_path = next();
        else if (arg == "--is_every") is_every = std::stoi(next());
        else if (arg == "--w_list") w_list_str = next();
        else if (arg == "--a_list") a_list_str = next();
        else if (arg == "--r_list") r_list_str = next();
        else if (arg == "--k_list") k_list_str = next();
        else if (arg == "--b_half") b_half = std::stoi(next());
        else if (arg == "--w_pers") w_pers = std::stoi(next());
        else if (arg == "--do_pair") do_pair = std::stoi(next());
        else if (arg == "--pair_w") pair_w = std::stoi(next());
        else if (arg == "--pair_a") pair_a = std::stod(next());
        else if (arg == "--do_is") do_is = std::stoi(next());
        else if (arg == "--is_a") is_a = std::stod(next());
        else if (arg == "--is_Rcut") { (void)next(); } // retained for CLI compatibility; KICK sweeps R={3,5,8}
        else if (arg == "--do_cells") do_cells = std::stoi(next());
        else if (arg == "--tag") mode_tag = next();
    }

    auto parse_ints = [](const std::string& s) {
        std::vector<int> v;
        size_t p = 0;
        while (p < s.size()) {
            size_t c = s.find(',', p);
            if (c == std::string::npos) c = s.size();
            v.push_back(std::stoi(s.substr(p, c - p)));
            p = c + 1;
        }
        return v;
    };
    auto parse_dbls = [](const std::string& s) {
        std::vector<double> v;
        size_t p = 0;
        while (p < s.size()) {
            size_t c = s.find(',', p);
            if (c == std::string::npos) c = s.size();
            v.push_back(std::stod(s.substr(p, c - p)));
            p = c + 1;
        }
        return v;
    };

    Traj tr;
    if (!load_traj(traj_path, tr, is_every)) return 1;
    std::vector<int> w_list = parse_ints(w_list_str);
    std::vector<double> a_list = parse_dbls(a_list_str);
    std::vector<double> r_list = parse_dbls(r_list_str);
    std::vector<int> k_list = parse_ints(k_list_str);

    // Build time-averaged positions if b_half > 0
    int f0 = b_half;
    int f1 = tr.n_frames - 1 - b_half;
    int nf_eff = f1 - f0 + 1;
    std::vector<float> axu(static_cast<size_t>(nf_eff) * tr.N);
    std::vector<float> ayu(static_cast<size_t>(nf_eff) * tr.N);
    double inv_win = 1.0 / (2 * b_half + 1);
    for (int f = f0; f <= f1; ++f) {
        size_t ob = static_cast<size_t>(f - f0) * tr.N;
        for (int i = 0; i < tr.N; ++i) {
            double sx = 0.0, sy = 0.0;
            for (int s = -b_half; s <= b_half; ++s) {
                sx += tr.xu[static_cast<size_t>(f + s) * tr.N + i];
                sy += tr.yu[static_cast<size_t>(f + s) * tr.N + i];
            }
            axu[ob + i] = static_cast<float>(sx * inv_win);
            ayu[ob + i] = static_cast<float>(sy * inv_win);
        }
    }

    int N = tr.N;
    for (int w : w_list) {
        if (w <= 0) continue;
        // Number of nominal width-w slices (allow room for forward persistence)
        int M = (nf_eff - 1 - w_pers) / w;
        if (M < 6) continue;
        double dt_w = w * tr.dt_frame;

        // Precompute cage-relative displacements, persistence, and bond-breaking C_B for each slice m
        std::vector<float> slice_px(static_cast<size_t>(M) * N);
        std::vector<float> slice_py(static_cast<size_t>(M) * N);
        std::vector<float> dr_cr(static_cast<size_t>(M) * N);
        std::vector<float> dr_pers_min(static_cast<size_t>(M) * N);
        std::vector<float> cb_val(static_cast<size_t>(M) * N);
        std::vector<int> off, nbr;
        std::vector<double> dx(N), dy(N);

        for (int m = 0; m < M; ++m) {
            int fs = m * w;
            int fe = fs + w;
            const float* xs = axu.data() + static_cast<size_t>(fs) * N;
            const float* ys = ayu.data() + static_cast<size_t>(fs) * N;
            const float* xe = axu.data() + static_cast<size_t>(fe) * N;
            const float* ye = ayu.data() + static_cast<size_t>(fe) * N;
            std::copy(xs, xs + N, slice_px.data() + static_cast<size_t>(m) * N);
            std::copy(ys, ys + N, slice_py.data() + static_cast<size_t>(m) * N);

            // Use raw positions at exact frame fs+b_half for bond neighbors (unsmoothed)
            const float* rxs = tr.xu.data() + static_cast<size_t>(fs + b_half) * N;
            const float* rys = tr.yu.data() + static_cast<size_t>(fs + b_half) * N;
            const float* rxe = tr.xu.data() + static_cast<size_t>(fe + b_half) * N;
            const float* rye = tr.yu.data() + static_cast<size_t>(fe + b_half) * N;
            build_nbrs(tr, xs, ys, 1.45, off, nbr);

            for (int i = 0; i < N; ++i) { dx[i] = xe[i] - xs[i]; dy[i] = ye[i] - ys[i]; }
            for (int i = 0; i < N; ++i) {
                int s0 = off[i], s1 = off[i + 1];
                int ni = s1 - s0;
                double mx = 0.0, my = 0.0;
                if (ni > 0) {
                    for (int k = s0; k < s1; ++k) { int j = nbr[k]; mx += dx[j]; my += dy[j]; }
                    mx /= ni; my /= ni;
                }
                double cdx = dx[i] - mx, cdy = dy[i] - my;
                double dval = std::sqrt(cdx * cdx + cdy * cdy);
                dr_cr[static_cast<size_t>(m) * N + i] = static_cast<float>(dval);
                dr_pers_min[static_cast<size_t>(m) * N + i] = static_cast<float>(dval);
            }
            // Forward persistence check: min over s in [1..w_pers] of |dr_cr(fs, fe+s)|
            if (w_pers > 0) {
                for (int sp = 1; sp <= w_pers; ++sp) {
                    const float* xp = axu.data() + static_cast<size_t>(fe + sp) * N;
                    const float* yp = ayu.data() + static_cast<size_t>(fe + sp) * N;
                    for (int i = 0; i < N; ++i) { dx[i] = xp[i] - xs[i]; dy[i] = yp[i] - ys[i]; }
                    for (int i = 0; i < N; ++i) {
                        int s0 = off[i], s1 = off[i + 1];
                        int ni = s1 - s0;
                        double mx = 0.0, my = 0.0;
                        if (ni > 0) {
                            for (int k = s0; k < s1; ++k) { int j = nbr[k]; mx += dx[j]; my += dy[j]; }
                            mx /= ni; my /= ni;
                        }
                        double cdx = dx[i] - mx, cdy = dy[i] - my;
                        float dv = static_cast<float>(std::sqrt(cdx * cdx + cdy * cdy));
                        float& mn = dr_pers_min[static_cast<size_t>(m) * N + i];
                        if (dv < mn) mn = dv;
                    }
                }
            }
            // Bond-breaking correlation C_B^i(fs, fe) using consistent scaled cutoffs
            // (r_init/sig_ij < 1.45, r_keep/sig_ij < 1.70) so C_B(t->0) == 1.0 identically.
            build_nbrs(tr, rxs, rys, 1.45 * 1.65, off, nbr);
            for (int i = 0; i < N; ++i) {
                int s0 = off[i], s1 = off[i + 1];
                int init_cnt = 0, kept = 0;
                double xi = rxs[i], yi = rys[i], xei = rxe[i], yei = rye[i], si = tr.sig[i];
                for (int k = s0; k < s1; ++k) {
                    int j = nbr[k];
                    double sij = sig_ij(si, tr.sig[j]);
                    double rx0 = tr.pbc(xi - rxs[j]);
                    double ry0 = tr.pbc(yi - rys[j]);
                    if (rx0 * rx0 + ry0 * ry0 >= (1.45 * sij) * (1.45 * sij)) continue;
                    init_cnt++;
                    double rx = tr.pbc(xei - rxe[j]);
                    double ry = tr.pbc(yei - rye[j]);
                    if (rx * rx + ry * ry < (1.7 * sij) * (1.7 * sij)) kept++;
                }
                cb_val[static_cast<size_t>(m) * N + i] = (init_cnt == 0) ? 1.0f : static_cast<float>(kept) / init_cnt;
            }
        }

        // Sweep displacement thresholds for cage-relative persistent excitations
        if (mode_tag == "cr" || mode_tag == "both") {
            for (double a : a_list) {
                std::vector<uint8_t> h(static_cast<size_t>(M) * N);
                for (size_t idx = 0; idx < h.size(); ++idx)
                    h[idx] = (dr_pers_min[idx] > a) ? 1 : 0;

                for (int K_cut : k_list) {
                    if (K_cut >= M - 1) continue;
                    for (double R_cut : r_list) {
                        if (R_cut > 0.49 * tr.L) continue;
                        TransCounts tc = eval_rates(tr, M, h, slice_px, slice_py, R_cut, K_cut);
                        char meta[128];
                        std::snprintf(meta, sizeof(meta), "a=%.2f_R=%.2f_K=%d_b=%d_wp=%d", a, R_cut, K_cut, b_half, w_pers);
                        print_rates("CR", meta, tc, dt_w, tr.T, tr.seed, N);
                    }
                }
                // Coarse-grained cells with finite holding time at a == 0.30
                if (do_cells && std::fabs(a - 0.30) < 0.01) {
                    for (double lc : {2.0, 3.0}) {
                        for (int Kh : {1, 2, 3}) {
                            for (int Kc : {1, 2}) {
                                TransCounts tc = eval_cell_rates(tr, M, h, slice_px, slice_py, lc, Kh, Kc);
                                char meta[128];
                                std::snprintf(meta, sizeof(meta), "a=%.2f_lc=%.1f_Kh=%d_Kc=%d", a, lc, Kh, Kc);
                                print_rates("CELL", meta, tc, dt_w, tr.T, tr.seed, N);
                            }
                        }
                    }
                }
            }
        }

        // Bond-breaking mobility (Scalliet22: C_B^i < 0.5, also test 0.7)
        if (mode_tag == "cb" || mode_tag == "both") {
            for (double cthr : {0.5, 0.7}) {
                std::vector<uint8_t> h(static_cast<size_t>(M) * N);
                for (size_t idx = 0; idx < h.size(); ++idx)
                    h[idx] = (cb_val[idx] < cthr) ? 1 : 0;
                for (int K_cut : k_list) {
                    if (K_cut >= M - 1) continue;
                    for (double R_cut : r_list) {
                        if (R_cut > 0.49 * tr.L) continue;
                        TransCounts tc = eval_rates(tr, M, h, slice_px, slice_py, R_cut, K_cut);
                        char meta[128];
                        std::snprintf(meta, sizeof(meta), "cthr=%.2f_R=%.2f_K=%d", cthr, R_cut, K_cut);
                        print_rates("CB", meta, tc, dt_w, tr.T, tr.seed, N);
                    }
                }
            }
        }

        // Long-range pair correlation G_fac(r, lag) of subsequent excitations at w == pair_w
        if (do_pair && w == pair_w) {
            std::vector<uint8_t> h(static_cast<size_t>(M) * N);
            for (size_t idx = 0; idx < h.size(); ++idx)
                h[idx] = (dr_pers_min[idx] > pair_a) ? 1 : 0;

            // Log-spaced radial bins from 0.7 to L/2
            const int nbins = 24;
            double rmin = 0.7, rmax = 0.5 * tr.L;
            double log_ratio = std::log(rmax / rmin) / nbins;
            std::vector<double> edges(nbins + 1);
            for (int b = 0; b <= nbins; ++b) edges[b] = rmin * std::exp(b * log_ratio);

            for (int lag : {1, 2, 4}) {
                if (lag >= M) continue;
                std::vector<double> pair_cnt(nbins, 0.0);
                std::vector<double> birth_cnt(nbins, 0.0);
                double n_act1 = 0.0, n_act2 = 0.0, n_birth2 = 0.0, n_inact_prev = 0.0, n_slices = 0.0;
                for (int m = 0; m < M - lag; ++m) {
                    std::vector<int> a1, a2, b2;
                    const uint8_t* h1 = h.data() + static_cast<size_t>(m) * N;
                    const uint8_t* h2 = h.data() + static_cast<size_t>(m + lag) * N;
                    const uint8_t* h2p = h.data() + static_cast<size_t>(m + lag - 1) * N;
                    for (int i = 0; i < N; ++i) {
                        if (h1[i]) a1.push_back(i);
                        if (h2[i]) a2.push_back(i);
                        if (!h2p[i]) {
                            n_inact_prev += 1.0;
                            if (h2[i]) b2.push_back(i);
                        }
                    }
                    n_act1 += a1.size();
                    n_act2 += a2.size();
                    n_birth2 += b2.size();
                    n_slices += 1.0;
                    const float* x1 = slice_px.data() + static_cast<size_t>(m) * N;
                    const float* y1 = slice_py.data() + static_cast<size_t>(m) * N;
                    for (int i : a1) {
                        for (int j : a2) {
                            if (i == j) continue;
                            double rx = tr.pbc(x1[i] - x1[j]);
                            double ry = tr.pbc(y1[i] - y1[j]);
                            double r = std::sqrt(rx * rx + ry * ry);
                            if (r >= rmin && r < rmax) {
                                int b = static_cast<int>(std::log(r / rmin) / log_ratio);
                                if (b >= 0 && b < nbins) pair_cnt[b] += 1.0;
                            }
                        }
                        for (int j : b2) {
                            if (i == j) continue;
                            double rx = tr.pbc(x1[i] - x1[j]);
                            double ry = tr.pbc(y1[i] - y1[j]);
                            double r = std::sqrt(rx * rx + ry * ry);
                            if (r >= rmin && r < rmax) {
                                int b = static_cast<int>(std::log(r / rmin) / log_ratio);
                                if (b >= 0 && b < nbins) birth_cnt[b] += 1.0;
                            }
                        }
                    }
                }
                double rho1 = n_act1 / (n_slices * N);
                double rho2 = n_act2 / (n_slices * N);
                double rhob = n_birth2 / (n_slices * N);
                for (int b = 0; b < nbins; ++b) {
                    double area = 3.14159265358979323846 * (edges[b+1]*edges[b+1] - edges[b]*edges[b]);
                    double expected = n_slices * N * rho1 * rho2 * area;
                    double exp_b = n_slices * N * rho1 * rhob * area;
                    double rmid = std::sqrt(edges[b] * edges[b+1]);
                    std::printf("PAIR,%.4f,%d,%llu,%.6f,%.4f,%d,%.5f,%.0f,%.3f,%.0f,%.3f\n",
                                tr.T, N, static_cast<unsigned long long>(tr.seed), dt_w, pair_a, lag,
                                rmid, pair_cnt[b], expected, birth_cnt[b], exp_b);
                }
            }
        }
    }

    // Inherent-structure (IS) analysis:
    //  1. Compute cage-relative displacements of minimized snapshots
    //  2. Compute the quadrupolar projection C_sig(r) of the stress change
    //  3. Compute directional quadrupolar rearrangement correlation <cos(4*(theta - phi_i))>(r)
    //  4. Prior stress-kick test on spatially unfacilitated sites (r > is_Rcut)!
    if (do_is && tr.n_is >= 4) {
        int M = tr.n_is - 1;
        double dt_is = (tr.is_frames[1] - tr.is_frames[0]) * tr.dt_frame;
        std::vector<float> px(static_cast<size_t>(M) * N), py(static_cast<size_t>(M) * N);
        std::vector<float> dr_is(static_cast<size_t>(M) * N);
        std::vector<float> dtau1(static_cast<size_t>(M) * N); // 0.5*(dsxx - dsyy)
        std::vector<float> dtau2(static_cast<size_t>(M) * N); // dsxy
        std::vector<float> dtau_mag(static_cast<size_t>(M) * N);
        std::vector<float> tau0_mag(static_cast<size_t>(M) * N);
        std::vector<uint8_t> h_is(static_cast<size_t>(M) * N);
        std::vector<int> off, nbr;
        std::vector<double> dx(N), dy(N);

        for (int m = 0; m < M; ++m) {
            const float* xs = tr.qxu.data() + static_cast<size_t>(m) * N;
            const float* ys = tr.qyu.data() + static_cast<size_t>(m) * N;
            const float* xe = tr.qxu.data() + static_cast<size_t>(m + 1) * N;
            const float* ye = tr.qyu.data() + static_cast<size_t>(m + 1) * N;
            std::copy(xs, xs + N, px.data() + static_cast<size_t>(m) * N);
            std::copy(ys, ys + N, py.data() + static_cast<size_t>(m) * N);
            build_nbrs(tr, xs, ys, 1.45, off, nbr);
            for (int i = 0; i < N; ++i) { dx[i] = xe[i] - xs[i]; dy[i] = ye[i] - ys[i]; }
            for (int i = 0; i < N; ++i) {
                int s0 = off[i], s1 = off[i + 1];
                int ni = s1 - s0;
                double mx = 0.0, my = 0.0;
                if (ni > 0) {
                    for (int k = s0; k < s1; ++k) { int j = nbr[k]; mx += dx[j]; my += dy[j]; }
                    mx /= ni; my /= ni;
                }
                double cdx = dx[i] - mx, cdy = dy[i] - my;
                double d = std::sqrt(cdx * cdx + cdy * cdy);
                dr_is[static_cast<size_t>(m) * N + i] = static_cast<float>(d);
                h_is[static_cast<size_t>(m) * N + i] = (d > is_a) ? 1 : 0;

                size_t i0 = static_cast<size_t>(m) * N + i;
                size_t i1 = static_cast<size_t>(m + 1) * N + i;
                double t1_0 = 0.5 * (tr.sxx[i0] - tr.syy[i0]);
                double t2_0 = tr.sxy[i0];
                double t1_1 = 0.5 * (tr.sxx[i1] - tr.syy[i1]);
                double t2_1 = tr.sxy[i1];
                double dt1 = t1_1 - t1_0, dt2 = t2_1 - t2_0;
                dtau1[i0] = static_cast<float>(dt1);
                dtau2[i0] = static_cast<float>(dt2);
                dtau_mag[i0] = static_cast<float>(std::sqrt(dt1*dt1 + dt2*dt2));
                tau0_mag[i0] = static_cast<float>(std::sqrt(t1_0*t1_0 + t2_0*t2_0));
            }
        }
        // Print IS transition rates too
        for (double R_cut : r_list) {
            if (R_cut > 0.49 * tr.L) continue;
            TransCounts tc = eval_rates(tr, M, h_is, px, py, R_cut, 1);
            char meta[128];
            std::snprintf(meta, sizeof(meta), "isa=%.2f_R=%.2f_K=1", is_a, R_cut);
            print_rates("IS", meta, tc, dt_is, tr.T, tr.seed, N);
        }

        // Eshelby quadrupolar stress field & subsequent rearrangement alignment
        const int nbins = 16;
        double rmin = 1.0, rmax = 0.48 * tr.L;
        double lr = std::log(rmax / rmin) / nbins;
        std::vector<double> sig_num(nbins, 0.0), sig_den(nbins, 0.0);
        std::vector<double> rear_cos4(nbins, 0.0), rear_tens(nbins, 0.0), rear_cnt(nbins, 0.0);
        std::vector<double> birth_cos4(nbins, 0.0), birth_tens(nbins, 0.0), birth_cnt(nbins, 0.0);
        // Track quadrupolar alignment of stress drop around rearranging particle i:
        // In 2D, shear stress drop projected onto inclusion's shear mode:
        // With deviatoric stress drop vector (t1, t2) = T (cos 2phi, sin 2phi),
        // Eshelby response at (r, theta) is proportional to (T / r^2) * cos(4*(theta - phi)) along the same mode,
        // specifically: delta_sigma_proj(r, theta) = (dt1_j*dt1_i + dt2_j*dt2_i) / |dt_i| ~ +C*cos(4*(theta - phi_i))/r^2 (for stress-change dtau_i)
        for (int m = 0; m < M - 1; ++m) {
            std::vector<int> act_i, act_next;
            for (int i = 0; i < N; ++i) {
                if (h_is[static_cast<size_t>(m) * N + i]) act_i.push_back(i);
                if (h_is[static_cast<size_t>(m + 1) * N + i]) act_next.push_back(i);
            }
            const float* xm = px.data() + static_cast<size_t>(m) * N;
            const float* ym = py.data() + static_cast<size_t>(m) * N;
            // Stress-drop correlation around rearranging particles (sample up to 200 per slice for speed)
            int step_i = std::max(1, static_cast<int>(act_i.size() / 150));
            for (size_t idx = 0; idx < act_i.size(); idx += step_i) {
                int i = act_i[idx];
                size_t ii = static_cast<size_t>(m) * N + i;
                double t1 = dtau1[ii], t2 = dtau2[ii];
                double tm = std::sqrt(t1 * t1 + t2 * t2);
                if (tm < 1e-6) continue;
                double phi = 0.5 * std::atan2(t2, t1);
                // Measure stress field on surrounding particles j
                for (int j = 0; j < N; ++j) {
                    if (j == i) continue;
                    double rx = tr.pbc(xm[j] - xm[i]);
                    double ry = tr.pbc(ym[j] - ym[i]);
                    double r = std::sqrt(rx * rx + ry * ry);
                    if (r < rmin || r >= rmax) continue;
                    int b = static_cast<int>(std::log(r / rmin) / lr);
                    if (b < 0 || b >= nbins) continue;
                    double th = std::atan2(ry, rx);
                    double c4 = std::cos(4.0 * (th - phi));
                    size_t jj = static_cast<size_t>(m) * N + j;
                    double proj = (dtau1[jj] * t1 + dtau2[jj] * t2) / tm;
                    sig_num[b] += proj * c4;
                    sig_den[b] += c4 * c4;
                }
                // Quadrupolar angular correlation of subsequent rearrangements j in slice m+1
                // (both all active j and onsets h_j(m)==0 -> h_j(m+1)==1)
                for (int j : act_next) {
                    if (j == i) continue;
                    double rx = tr.pbc(xm[j] - xm[i]);
                    double ry = tr.pbc(ym[j] - ym[i]);
                    double r = std::sqrt(rx * rx + ry * ry);
                    if (r < rmin || r >= rmax) continue;
                    int b = static_cast<int>(std::log(r / rmin) / lr);
                    if (b < 0 || b >= nbins) continue;
                    double th = std::atan2(ry, rx);
                    double c4 = std::cos(4.0 * (th - phi));
                    rear_cos4[b] += c4;
                    size_t jn = static_cast<size_t>(m + 1) * N + j;
                    double j1 = dtau1[jn], j2 = dtau2[jn];
                    double jm = std::sqrt(j1 * j1 + j2 * j2);
                    double ten = (jm > 1e-6) ? ((j1 * t1 + j2 * t2) / (tm * jm)) * c4 : 0.0;
                    rear_tens[b] += ten;
                    rear_cnt[b] += 1.0;
                    if (!h_is[static_cast<size_t>(m) * N + j]) {
                        birth_cos4[b] += c4;
                        birth_tens[b] += ten;
                        birth_cnt[b] += 1.0;
                    }
                }
            }
        }
        for (int b = 0; b < nbins; ++b) {
            double rmid = rmin * std::exp((b + 0.5) * lr);
            std::printf("ESH,%.4f,%d,%llu,%.6f,%.5f,%.6e,%.0f,%.6f,%.6f,%.0f,%.6f,%.6f,%.0f\n",
                        tr.T, N, static_cast<unsigned long long>(tr.seed), dt_is, rmid,
                        sig_num[b], sig_den[b], rear_cos4[b], rear_tens[b], rear_cnt[b],
                        birth_cos4[b], birth_tens[b], birth_cnt[b]);
        }

        // Prior stress-kick test on SPATIALLY UNFACILITATED particles (no active neighbor within Rc in slice m):
        // Separates (1) raw measured |dtau_i(m)|, (2) STRICTLY QUIESCENT local neighborhood
        // (dr_is(m,i) < 0.05 AND max_{r<Rc} dr_is(m,j) < 0.05),
        // and (3) pure THEORETICAL far-field Eshelby stress kick |sum_{j active, r>Rc} G_Esh(r_ij) * dtau_j(m)|!
        // Also reports static |tau0_i(m+1)| and a sum of amplitudes without angles.
        for (double Rc_k : {3.0, 5.0, 8.0}) {
            if (Rc_k > 0.45 * tr.L) continue;
            double R2 = Rc_k * Rc_k;
            double sum_dtau_hop = 0, sum_dtau_qui = 0, sum_tau0_hop = 0, sum_tau0_qui = 0;
            double cnt_hop = 0, cnt_qui = 0;
            double c_dtau_hop = 0, c_dtau_qui = 0, c_tau0_hop = 0, c_tau0_qui = 0;
            double c_cnt_hop = 0, c_cnt_qui = 0;
            double e_far_hop = 0, e_far_qui = 0, e_iso_hop = 0, e_iso_qui = 0;
            const int nsb = 10;
            double s_edges[11] = {0.0, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.4, 0.8, 1.5, 1e9};
            std::vector<double> sb_tot(nsb, 0.0), sb_hop(nsb, 0.0);
            std::vector<double> cb_tot(nsb, 0.0), cb_hop(nsb, 0.0);
            std::vector<double> eb_tot(nsb, 0.0), eb_hop(nsb, 0.0);
            for (int m = 0; m < M - 1; ++m) {
                std::vector<int> act, sub;
                for (int j = 0; j < N; ++j) {
                    if (h_is[static_cast<size_t>(m) * N + j]) act.push_back(j);
                    if (dr_is[static_cast<size_t>(m) * N + j] >= 0.05f) sub.push_back(j);
                }
                const float* xm = px.data() + static_cast<size_t>(m) * N;
                const float* ym = py.data() + static_cast<size_t>(m) * N;
                std::vector<uint8_t> near_act(N, 0), near_sub(N, 0);
                for (int i = 0; i < N; ++i) {
                    if (h_is[static_cast<size_t>(m) * N + i]) { near_act[i] = 1; near_sub[i] = 1; continue; }
                    for (int j : act) {
                        double rx = tr.pbc(xm[i] - xm[j]);
                        double ry = tr.pbc(ym[i] - ym[j]);
                        if (rx * rx + ry * ry < R2) { near_act[i] = 1; break; }
                    }
                    if (!near_act[i]) {
                        if (dr_is[static_cast<size_t>(m) * N + i] >= 0.05f) near_sub[i] = 1;
                        else {
                            for (int j : sub) {
                                double rx = tr.pbc(xm[i] - xm[j]);
                                double ry = tr.pbc(ym[i] - ym[j]);
                                if (rx * rx + ry * ry < R2) { near_sub[i] = 1; break; }
                            }
                        }
                    }
                }
                for (int i = 0; i < N; ++i) {
                    if (near_act[i]) continue;
                    size_t im = static_cast<size_t>(m) * N + i;
                    size_t ip = static_cast<size_t>(m + 1) * N + i;
                    double dtmag = dtau_mag[im];
                    double t0mag = tau0_mag[ip];
                    int hop = h_is[ip];
                    if (hop) { sum_dtau_hop += dtmag; sum_tau0_hop += t0mag; cnt_hop += 1.0; }
                    else { sum_dtau_qui += dtmag; sum_tau0_qui += t0mag; cnt_qui += 1.0; }
                    int b = 0;
                    while (b < nsb - 1 && dtmag >= s_edges[b + 1]) b++;
                    sb_tot[b] += 1.0; sb_hop[b] += hop;

                    if (!near_sub[i]) {
                        if (hop) { c_dtau_hop += dtmag; c_tau0_hop += t0mag; c_cnt_hop += 1.0; }
                        else { c_dtau_qui += dtmag; c_tau0_qui += t0mag; c_cnt_qui += 1.0; }
                        cb_tot[b] += 1.0; cb_hop[b] += hop;
                    }

                    // Pure far-field Eshelby stress kick from supra-threshold rearrangements j at r > Rc_k
                    double et1 = 0.0, et2 = 0.0, eiso = 0.0;
                    for (int j : act) {
                        double rx = tr.pbc(xm[i] - xm[j]);
                        double ry = tr.pbc(ym[i] - ym[j]);
                        double r2 = rx * rx + ry * ry;
                        if (r2 < R2) continue;
                        size_t jm = static_cast<size_t>(m) * N + j;
                        double tj1 = dtau1[jm], tj2 = dtau2[jm];
                        double tjm = std::sqrt(tj1 * tj1 + tj2 * tj2);
                        if (tjm < 1e-6) continue;
                        double phij = 0.5 * std::atan2(tj2, tj1);
                        double th = std::atan2(ry, rx);
                        double ang = 4.0 * th - 2.0 * phij;
                        double amp = tjm / r2;
                        et1 -= amp * std::cos(ang);
                        et2 -= amp * std::sin(ang);
                        eiso += amp; // angle-agnostic isotropic 1/r^2 proximity sum!
                    }
                    double emag = std::sqrt(et1 * et1 + et2 * et2);
                    if (hop) { e_far_hop += emag; e_iso_hop += eiso; }
                    else { e_far_qui += emag; e_iso_qui += eiso; }
                    int eb = 0;
                    while (eb < nsb - 1 && emag >= s_edges[eb + 1]) eb++;
                    eb_tot[eb] += 1.0; eb_hop[eb] += hop;
                }
            }
            std::printf("KICK_SUM,%.4f,%d,%llu,%.6f,%.2f,%.2f,%.0f,%.6f,%.6f,%.0f,%.6f,%.6f,%.0f,%.6f,%.6f,%.0f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f\n",
                        tr.T, N, static_cast<unsigned long long>(tr.seed), dt_is, is_a, Rc_k,
                        cnt_hop, sum_dtau_hop, sum_tau0_hop, cnt_qui, sum_dtau_qui, sum_tau0_qui,
                        c_cnt_hop, c_dtau_hop, c_tau0_hop, c_cnt_qui, c_dtau_qui, c_tau0_qui,
                        e_far_hop, e_far_qui, e_iso_hop, e_iso_qui);
            for (int b = 0; b < nsb; ++b) {
                std::printf("KICK_BIN,%.4f,%d,%llu,%.6f,%.2f,%.2f,%d,%.4f,%.0f,%.0f,%.0f,%.0f,%.0f,%.0f\n",
                            tr.T, N, static_cast<unsigned long long>(tr.seed), dt_is, is_a, Rc_k,
                            b, s_edges[b], sb_tot[b], sb_hop[b], cb_tot[b], cb_hop[b], eb_tot[b], eb_hop[b]);
            }
        }
    }
    return 0;
}
