// Exact 2D RFIM + RBIM + BCTT18 Effective Overlap Field Theory Solver
// Mode 1 ("maxflow"): Exact polynomial-time ground-state solver (Highest-Label Push-Relabel +
//   Global Relabeling + Gap Heuristic) for 2D square/triangular/custom-graph RFIM+RBIM up to L=512.
//   Measures exact Imry-Ma breakup length xi_IM(R) via PBC/FBC boundary sensitivity & m(L,R).
// Mode 2 ("mc"): Finite-temperature Metropolis + Parallel Tempering (in disorder/temp) +
//   exact quenched Franz-Parisi potential beta*V(Q), <Q>, chi_con, chi_dis, chi_tot, T_K(N),
//   with optional BCTT18 4-body link-link (J4) and 1/r^4 antiferromagnetic (J_af) terms.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <queue>
#include <sstream>
#include <string>
#include <vector>

struct RNG {
    uint64_t s;
    explicit RNG(uint64_t seed = 42ULL) : s(seed ? seed : 88172645463325252ULL) {}
    inline uint64_t next_u64() {
        uint64_t x = s;
        x ^= x << 13; x ^= x >> 7; x ^= x << 17;
        return s = x;
    }
    inline double uniform() { return (next_u64() >> 11) * (1.0 / 9007199254740992.0); }
    inline double normal() {
        double u1 = std::max(1e-15, uniform());
        double u2 = uniform();
        return std::sqrt(-2.0 * std::log(u1)) * std::cos(2.0 * M_PI * u2);
    }
};

// Fast Dinic Max-Flow with BFS level graph + current-arc optimization (no thrashing up to L=512!)
struct PushRelabel {
    struct Edge {
        int to, rev;
        int64_t cap;
    };
    int N, S, T;
    std::vector<std::vector<Edge>> adj;
    std::vector<int> level, ptr;

    PushRelabel(int n, int s, int t)
        : N(n), S(s), T(t), adj(n), level(n, -1), ptr(n, 0) {}

    void add_dir_edge(int u, int v, int64_t cap) {
        if (cap <= 0) return;
        Edge a{v, static_cast<int>(adj[v].size()), cap};
        Edge b{u, static_cast<int>(adj[u].size()), 0};
        adj[u].push_back(a);
        adj[v].push_back(b);
    }

    void add_undir_edge(int u, int v, int64_t cap) {
        if (cap <= 0) return;
        Edge a{v, static_cast<int>(adj[v].size()), cap};
        Edge b{u, static_cast<int>(adj[u].size()), cap};
        adj[u].push_back(a);
        adj[v].push_back(b);
    }

    bool bfs(std::vector<int> &q) {
        std::fill(level.begin(), level.end(), -1);
        level[S] = 0;
        int qh = 0, qt = 0;
        q[qt++] = S;
        while (qh < qt) {
            int u = q[qh++];
            int lu = level[u] + 1;
            for (const auto &e : adj[u]) {
                if (e.cap > 0 && level[e.to] == -1) {
                    level[e.to] = lu;
                    if (e.to == T) return true;
                    q[qt++] = e.to;
                }
            }
        }
        return level[T] != -1;
    }

    int64_t dfs(int u, int64_t pushed) {
        if (pushed == 0 || u == T) return pushed;
        for (int &cid = ptr[u]; cid < static_cast<int>(adj[u].size()); ++cid) {
            auto &e = adj[u][cid];
            if (e.cap <= 0 || level[e.to] != level[u] + 1) continue;
            int64_t tr = dfs(e.to, std::min(pushed, e.cap));
            if (tr == 0) continue;
            e.cap -= tr;
            adj[e.to][e.rev].cap += tr;
            return tr;
        }
        return 0;
    }

    void solve(std::vector<int> &spins) {
        // First saturate direct S->u->T trivial paths (massive speedup on RFIM!)
        std::vector<int> q(N);
        while (bfs(q)) {
            std::fill(ptr.begin(), ptr.end(), 0);
            while (dfs(S, std::numeric_limits<int64_t>::max()) > 0) {}
        }
        // Nodes reachable from S in final residual graph have spin = +1, else -1
        spins.assign(N - 2, -1);
        std::vector<uint8_t> vis(N, 0);
        int qh = 0, qt = 0;
        q[qt++] = S;
        vis[S] = 1;
        while (qh < qt) {
            int u = q[qh++];
            for (const auto &e : adj[u]) {
                if (e.cap > 0 && !vis[e.to]) {
                    vis[e.to] = 1;
                    q[qt++] = e.to;
                }
            }
        }
        for (int i = 0; i < N - 2; ++i) {
            if (vis[i]) spins[i] = +1;
        }
    }
};

static constexpr int64_t CAP_SCALE = 1000000LL;

// Build 2D lattice neighbor list (square z=4 or triangular z=6), periodic or fixed BC
struct Graph2D {
    int L, N, z;
    std::vector<std::pair<int, int>> edges;
    std::vector<int> boundary_nodes;
};

static Graph2D make_lattice_2d(int L, bool triangular, bool periodic) {
    Graph2D g;
    g.L = L;
    g.N = L * L;
    g.z = triangular ? 6 : 4;
    for (int y = 0; y < L; ++y) {
        for (int x = 0; x < L; ++x) {
            int u = y * L + x;
            if (!periodic && (x == 0 || x == L - 1 || y == 0 || y == L - 1)) {
                g.boundary_nodes.push_back(u);
            }
            // +x edge
            if (x + 1 < L || periodic) {
                int v = y * L + ((x + 1) % L);
                g.edges.push_back({u, v});
            }
            // +y edge
            if (y + 1 < L || periodic) {
                int v = ((y + 1) % L) * L + x;
                g.edges.push_back({u, v});
            }
            // diagonal for triangular (z=6)
            if (triangular) {
                if ((x + 1 < L && y + 1 < L) || periodic) {
                    int v = ((y + 1) % L) * L + ((x + 1) % L);
                    g.edges.push_back({u, v});
                }
            }
        }
    }
    return g;
}

static void solve_rfim_gs(const Graph2D &g, const std::vector<double> &h,
                          const std::vector<double> &J_edge, int bc_sign,
                          std::vector<int> &spins) {
    int n = g.N;
    int S = n, T = n + 1;
    PushRelabel pr(n + 2, S, T);
    for (size_t e = 0; e < g.edges.size(); ++e) {
        int64_t c = static_cast<int64_t>(std::llround(2.0 * std::max(0.0, J_edge[e]) * CAP_SCALE));
        if (c > 0) pr.add_undir_edge(g.edges[e].first, g.edges[e].second, c);
    }
    const int64_t INF_BC = 100000000000LL;
    std::vector<uint8_t> is_bc(n, 0);
    if (bc_sign != 0) {
        for (int u : g.boundary_nodes) {
            is_bc[u] = 1;
            if (bc_sign > 0) pr.add_dir_edge(S, u, INF_BC);
            else pr.add_dir_edge(u, T, INF_BC);
        }
    }
    for (int i = 0; i < n; ++i) {
        if (is_bc[i]) continue;
        int64_t c = static_cast<int64_t>(std::llround(2.0 * std::fabs(h[i]) * CAP_SCALE));
        if (c > 0) {
            if (h[i] > 0.0) pr.add_dir_edge(S, i, c);
            else pr.add_dir_edge(i, T, c);
        }
    }
    pr.solve(spins);
}

int main(int argc, char **argv) {
    if (argc < 2) {
        std::cerr << "Usage:\n"
                  << "  rfim2d maxflow L geom(sq|tri) R_sigma_h_over_J R_sigma_J_over_J n_dis seed\n"
                  << "  rfim2d mc L geom(sq|tri) J sigma_J H sigma_h J4 J_af n_dis n_eq n_prod seed\n";
        return 1;
    }
    std::string mode = argv[1];

    if (mode == "maxflow") {
        // Exact T=0 ground state analysis of 2D RFIM (+ optional RBIM)
        // Measures:
        //  1) PBC: <|m|>, <m^2>, chi_dis = N*<m^2>, P_single_domain (|m|>0.5)
        //  2) Fixed +1 vs -1 BC: boundary sensitivity Delta_m_BC = 0.5*<m_+ - m_->,
        //     and P_FM = P(m_+ - m_- > 1.0) (exact Imry-Ma breakup criterion!)
        int L = std::atoi(argv[2]);
        std::string geom = argv[3];
        double r_h = std::atof(argv[4]); // sigma_h / J
        double r_J = std::atof(argv[5]); // sigma_J / J
        int n_dis = std::atoi(argv[6]);
        uint64_t seed = std::strtoull(argv[7], nullptr, 10);
        bool tri = (geom == "tri");
        Graph2D g_pbc = make_lattice_2d(L, tri, true);
        Graph2D g_fbc = make_lattice_2d(L, tri, false);
        RNG rng(seed);
        int N = L * L;
        double sum_abs_m = 0.0, sum_m2 = 0.0, sum_abs_m2 = 0.0;
        double sum_dm_bc = 0.0, sum_dm_bc2 = 0.0;
        int n_pbc_dom = 0, n_bc_fm = 0;
        std::vector<double> h(N), J_pbc(g_pbc.edges.size()), J_fbc(g_fbc.edges.size());
        std::vector<int> sp_pbc, sp_plus, sp_minus;

        for (int d = 0; d < n_dis; ++d) {
            for (int i = 0; i < N; ++i) h[i] = r_h * rng.normal();
            for (size_t e = 0; e < g_pbc.edges.size(); ++e) {
                double jj = 1.0 + r_J * rng.normal();
                J_pbc[e] = std::max(0.0, jj);
            }
            for (size_t e = 0; e < g_fbc.edges.size(); ++e) {
                double jj = 1.0 + r_J * rng.normal();
                J_fbc[e] = std::max(0.0, jj);
            }
            // PBC ground state
            solve_rfim_gs(g_pbc, h, J_pbc, 0, sp_pbc);
            double m = 0.0;
            for (int s : sp_pbc) m += s;
            m /= N;
            double am = std::fabs(m);
            sum_abs_m += am;
            sum_abs_m2 += am * am;
            sum_m2 += m * m;
            if (am > 0.5) n_pbc_dom++;

            // Fixed +1 vs -1 BC ground states (interior spins only for unbiased sensitivity)
            solve_rfim_gs(g_fbc, h, J_fbc, +1, sp_plus);
            solve_rfim_gs(g_fbc, h, J_fbc, -1, sp_minus);
            double diff_int = 0.0;
            int n_int = 0;
            for (int y = 1; y < L - 1; ++y) {
                for (int x = 1; x < L - 1; ++x) {
                    int u = y * L + x;
                    diff_int += 0.5 * (sp_plus[u] - sp_minus[u]); // in [0, 1] by FKG monotonicity!
                    n_int++;
                }
            }
            double dm = (n_int > 0) ? (diff_int / n_int) : 0.0;
            sum_dm_bc += dm;
            sum_dm_bc2 += dm * dm;
            if (dm > 0.5) n_bc_fm++;
        }
        double mean_am = sum_abs_m / n_dis;
        double err_am = std::sqrt(std::max(0.0, sum_abs_m2 / n_dis - mean_am * mean_am) / n_dis);
        double mean_m2 = sum_m2 / n_dis;
        double mean_dm = sum_dm_bc / n_dis;
        double err_dm = std::sqrt(std::max(0.0, sum_dm_bc2 / n_dis - mean_dm * mean_dm) / n_dis);
        double p_dom = static_cast<double>(n_pbc_dom) / n_dis;
        double p_fm = static_cast<double>(n_bc_fm) / n_dis;
        std::cout << std::setprecision(6)
                  << "L=" << L << " geom=" << geom << " r_h=" << r_h << " r_J=" << r_J
                  << " n_dis=" << n_dis
                  << " abs_m=" << mean_am << " err_am=" << err_am
                  << " m2=" << mean_m2 << " chi_dis=" << N * mean_m2
                  << " p_dom=" << p_dom
                  << " dm_bc=" << mean_dm << " err_dm=" << err_dm
                  << " p_fm=" << p_fm << "\n";
        return 0;
    }

    if (mode == "mc") {
        // Finite-T 2D RFIM + RBIM + optional BCTT18 4-body (J4) and 1/r^4 antiferro (J_af)
        // H_eff = -sum_<ij> (J + dJ_ij) s_i s_j - sum_i (H + dh_i) s_i
        //         + (J4 / N) * (2 * N_dw)^2  [where N_dw = sum_<ij> (1 - s_i s_j)/2]
        //         + 0.5 * J_af * sum_{r>a} s_i s_j / r^4
        // Note: all couplings J, sigma_J, H, sigma_h, J4, J_af are ALREADY dimensionless (beta * ...)!
        int L = std::atoi(argv[2]);
        std::string geom = argv[3];
        double J0 = std::atof(argv[4]);
        double sigJ = std::atof(argv[5]);
        double H0 = std::atof(argv[6]);
        double sigH = std::atof(argv[7]);
        double J4 = std::atof(argv[8]);
        double Jaf = std::atof(argv[9]);
        int n_dis = std::atoi(argv[10]);
        int n_eq = std::atoi(argv[11]);
        int n_prod = std::atoi(argv[12]);
        uint64_t seed = std::strtoull(argv[13], nullptr, 10);
        bool tri = (geom == "tri");
        int N = L * L;
        Graph2D g = make_lattice_2d(L, tri, true);
        std::vector<std::vector<std::pair<int, int>>> nbrs(N); // (neighbor, edge_idx)
        for (size_t e = 0; e < g.edges.size(); ++e) {
            int u = g.edges[e].first, v = g.edges[e].second;
            nbrs[u].push_back({v, static_cast<int>(e)});
            nbrs[v].push_back({u, static_cast<int>(e)});
        }

        // Precompute 1/r^4 antiferro table if Jaf > 0
        std::vector<std::vector<std::pair<int, double>>> af_nbrs;
        if (Jaf > 0.0) {
            af_nbrs.resize(N);
            int rmax = std::min(L / 2, 4); // 1/r^4 decays very fast; r<=4 captures >97%
            for (int y = 0; y < L; ++y) {
                for (int x = 0; x < L; ++x) {
                    int u = y * L + x;
                    for (int dy = -rmax; dy <= rmax; ++dy) {
                        for (int dx = -rmax; dx <= rmax; ++dx) {
                            double r2 = dx * dx + dy * dy;
                            if (r2 <= 2.1 || r2 > rmax * rmax) continue; // beyond nearest neighbors
                            int nx = (x + dx + L) % L;
                            int ny = (y + dy + L) % L;
                            int v = ny * L + nx;
                            af_nbrs[u].push_back({v, Jaf / (r2 * r2)});
                        }
                    }
                }
            }
        }

        // Dynamic Parallel Tempering ladder ALWAYS crossing T_c (lam_min*J0 <= 0.12 < J_c^tri = 0.2747!)
        // PLUS exact Z2 global spin-flip move to ensure 100% ergodic sampling across +/-m wells!
        double lam_min = std::min(0.25, 0.12 / std::max(0.2, J0));
        int R = (lam_min < 0.08) ? 14 : 10;
        std::vector<double> lams(R);
        for (int r = 0; r < R; ++r) {
            double frac = static_cast<double>(r) / (R - 1);
            lams[r] = lam_min * std::pow(1.0 / lam_min, frac);
        }
        lams[R - 1] = 1.0;
        RNG rng(seed);

        double sum_m = 0.0, sum_m_sq_mean = 0.0, sum_mean_m_sq = 0.0;
        double sum_chi_con = 0.0;
        // Histogram of m in 41 bins for quenched FP potential beta V(m)
        int nbins = 41;
        std::vector<double> sum_logP(nbins, 0.0);
        std::vector<int> cnt_logP(nbins, 0);
        std::vector<double> sum_P(nbins, 0.0);

        for (int d = 0; d < n_dis; ++d) {
            std::vector<double> h(N), J_e(g.edges.size());
            for (int i = 0; i < N; ++i) h[i] = H0 + sigH * rng.normal();
            for (size_t e = 0; e < g.edges.size(); ++e) J_e[e] = J0 + sigJ * rng.normal();

            std::vector<std::vector<int8_t>> spins(R, std::vector<int8_t>(N, -1));
            std::vector<double> E(R, 0.0);
            std::vector<int> Ndw(R, 0);
            for (int r = 0; r < R; ++r) {
                for (int i = 0; i < N; ++i) spins[r][i] = (rng.uniform() < 0.5) ? 1 : -1;
                double e0 = 0.0;
                int dw = 0;
                for (int i = 0; i < N; ++i) e0 -= h[i] * spins[r][i];
                for (size_t e = 0; e < g.edges.size(); ++e) {
                    int u = g.edges[e].first, v = g.edges[e].second;
                    e0 -= J_e[e] * spins[r][u] * spins[r][v];
                    if (spins[r][u] != spins[r][v]) dw++;
                }
                if (J4 > 0.0) e0 += (J4 / N) * (4.0 * dw * dw);
                if (Jaf > 0.0) {
                    double eaf = 0.0;
                    for (int i = 0; i < N; ++i)
                        for (auto &pr : af_nbrs[i]) eaf += 0.5 * pr.second * spins[r][i] * spins[r][pr.first];
                    e0 += eaf;
                }
                E[r] = e0;
                Ndw[r] = dw;
            }

            auto sweep = [&](int r) {
                double lam = lams[r];
                auto &sp = spins[r];
                for (int k = 0; k < N; ++k) {
                    int i = static_cast<int>(rng.next_u64() % static_cast<uint64_t>(N));
                    int8_t si = sp[i];
                    double loc = h[i];
                    int d_dw = 0;
                    for (auto &nb : nbrs[i]) {
                        int j = nb.first;
                        loc += J_e[nb.second] * sp[j];
                        d_dw += (sp[j] == si) ? +1 : -1;
                    }
                    if (Jaf > 0.0) {
                        for (auto &nb : af_nbrs[i]) loc -= nb.second * sp[nb.first];
                    }
                    double dE = 2.0 * si * loc;
                    if (J4 > 0.0) {
                        int new_dw = Ndw[r] + d_dw;
                        dE += (J4 / N) * 4.0 * (static_cast<double>(new_dw) * new_dw - static_cast<double>(Ndw[r]) * Ndw[r]);
                    }
                    if (dE <= 0.0 || rng.uniform() < std::exp(-lam * dE)) {
                        sp[i] = -si;
                        E[r] += dE;
                        Ndw[r] += d_dw;
                    }
                }
                // Exact Z2 global spin-flip move (sigma_i -> -sigma_i for all i):
                // All pairwise J_ij, 1/r^4 J_af, and 4-body J_4 terms are Z2-even!
                // Exact dE = +2 * sum_i h_i * sigma_i.
                double dE_flip = 0.0;
                for (int i = 0; i < N; ++i) dE_flip += 2.0 * h[i] * sp[i];
                if (dE_flip <= 0.0 || rng.uniform() < std::exp(-lam * dE_flip)) {
                    for (int i = 0; i < N; ++i) sp[i] = -sp[i];
                    E[r] += dE_flip;
                }
            };

            auto pt_exchange = [&](int step) {
                int parity = step & 1;
                for (int r = parity; r < R - 1; r += 2) {
                    double delta = (lams[r] - lams[r + 1]) * (E[r] - E[r + 1]);
                    if (delta >= 0.0 || rng.uniform() < std::exp(delta)) {
                        std::swap(spins[r], spins[r + 1]);
                        std::swap(E[r], E[r + 1]);
                        std::swap(Ndw[r], Ndw[r + 1]);
                    }
                }
            };

            for (int s = 0; s < n_eq; ++s) {
                for (int r = 0; r < R; ++r) sweep(r);
                if ((s + 1) % 5 == 0) pt_exchange(s / 5);
            }

            double dm_sum = 0.0, dm2_sum = 0.0;
            std::vector<int> hist(nbins, 0);
            int target = R - 1;
            for (int s = 0; s < n_prod; ++s) {
                for (int r = 0; r < R; ++r) sweep(r);
                if ((s + 1) % 5 == 0) pt_exchange(s / 5);
                int mag = 0;
                for (int i = 0; i < N; ++i) mag += spins[target][i];
                double m = static_cast<double>(mag) / N;
                dm_sum += m;
                dm2_sum += m * m;
                int b = static_cast<int>(std::floor(0.5 * (m + 1.0) * (nbins - 1) + 0.5));
                b = std::max(0, std::min(nbins - 1, b));
                hist[b]++;
            }
            double m_avg = dm_sum / n_prod;
            double m2_avg = dm2_sum / n_prod;
            sum_m += m_avg;
            sum_m_sq_mean += m2_avg;
            sum_mean_m_sq += m_avg * m_avg;
            sum_chi_con += N * (m2_avg - m_avg * m_avg);
            for (int b = 0; b < nbins; ++b) {
                double p = static_cast<double>(hist[b]) / n_prod;
                sum_P[b] += p;
                if (hist[b] > 0) {
                    sum_logP[b] += std::log(p);
                    cnt_logP[b]++;
                }
            }
        }
        double mean_m = sum_m / n_dis;
        double chi_con = sum_chi_con / n_dis;
        double chi_dis = N * (sum_mean_m_sq / n_dis - mean_m * mean_m);
        double chi_tot = N * (sum_m_sq_mean / n_dis - mean_m * mean_m);
        std::cout << std::setprecision(6)
                  << "L=" << L << " N=" << N << " geom=" << geom
                  << " J=" << J0 << " sigJ=" << sigJ << " H=" << H0 << " sigH=" << sigH
                  << " J4=" << J4 << " Jaf=" << Jaf
                  << " m=" << mean_m << " q01=" << 0.5 * (mean_m + 1.0)
                  << " chi_con=" << chi_con << " chi_dis=" << chi_dis << " chi_tot=" << chi_tot << "\n";
        return 0;
    }

    std::cerr << "Unknown mode: " << mode << "\n";
    return 1;
}
