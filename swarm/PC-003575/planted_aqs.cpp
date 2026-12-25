#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <algorithm>
#include <numeric>
#include <random>

static constexpr double PI = 3.1415926535897932384626433832795;
static constexpr double TWO_PI = 2.0 * PI;

static inline double wrap_signed(double d) {
    d -= TWO_PI * std::floor((d + PI) * (1.0 / TWO_PI));
    return d;
}
static inline double wrap_pos(double x) {
    x -= TWO_PI * std::floor(x * (1.0 / TWO_PI));
    return x;
}

struct Edge { int u, v; double w; };
struct Graph {
    int N;
    std::vector<Edge> edges;
    std::vector<std::vector<int>> adj;
};

// Quietly planted ER graph for Model R: draw x0_i ~ U[0,2pi), then each edge (u,v) with prob c_eff/N
// conditioned on d_{S^1}(x0_u - x0_v - w) >= theta0! (w uniform in allowed arc of length 2pi - 2*theta0.)
// Note: when c < c_c, quiet planting is thermodynamically indistinguishable from random ER(N, c/N)!
static Graph gen_planted_er(int N, double c, double theta0, std::vector<double>& x0, uint64_t seed) {
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> U(0.0, 1.0);
    x0.resize(N);
    for (int i = 0; i < N; ++i) x0[i] = U(rng) * TWO_PI;
    double p = std::min(1.0, c / N);
    double log1mp = std::log(1.0 - p);
    Graph G; G.N = N;
    G.edges.reserve((size_t)(c * N * 0.55) + 32);
    int v = 1, w = -1;
    while (v < N) {
        double r = std::min(U(rng), 0.9999999999999999);
        w = w + 1 + (int)std::floor(std::log(1.0 - r) / log1mp);
        while (w >= v && v < N) { w -= v; v++; }
        if (v < N) {
            // Allowed shift: d = x0[w] - x0[v] - sh in [theta0, 2pi - theta0]
            double delta = theta0 + U(rng) * (TWO_PI - 2.0 * theta0);
            double sh = wrap_pos(x0[w] - x0[v] - delta);
            G.edges.push_back({w, v, sh});
        }
    }
    G.adj.assign(N, {});
    for (int e = 0; e < (int)G.edges.size(); ++e) {
        G.adj[G.edges[e].u].push_back(e);
        G.adj[G.edges[e].v].push_back(e);
    }
    return G;
}

static inline double local_E(const Graph& G, const std::vector<double>& x, int i, double xi, double theta) {
    double e = 0.0;
    for (int ei : G.adj[i]) {
        const auto& ed = G.edges[ei];
        int j = (ed.u == i) ? ed.v : ed.u;
        double d = (ed.u == i) ? (xi - x[j] - ed.w) : (x[j] - xi - ed.w);
        double ad = std::abs(wrap_signed(d));
        if (ad < theta) { double f = theta - ad; e += 0.5 * f * f; }
    }
    return e;
}

static void hc_mc(const Graph& G, std::vector<double>& x, double theta, int sweeps, double step, uint64_t seed) {
    int N = G.N;
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> U(0.0, 1.0);
    std::uniform_int_distribution<int> UI(0, N - 1);
    int acc = 0;
    for (int sw = 0; sw < sweeps; ++sw) {
        for (int k = 0; k < N; ++k) {
            int i = UI(rng);
            double x0 = x[i];
            double x1 = wrap_pos(x0 + (2.0 * U(rng) - 1.0) * step);
            bool ok = true;
            for (int ei : G.adj[i]) {
                const auto& ed = G.edges[ei];
                int j = (ed.u == i) ? ed.v : ed.u;
                double d = (ed.u == i) ? (x1 - x[j] - ed.w) : (x[j] - x1 - ed.w);
                if (std::abs(wrap_signed(d)) < theta) { ok = false; break; }
            }
            if (ok) { x[i] = x1; acc++; }
        }
        // Adaptive step targeting ~40% acceptance
        if ((sw & 15) == 15) {
            double rate = (double)acc / (16.0 * N);
            if (rate < 0.35) step *= 0.7;
            else if (rate > 0.50) step = std::min(step * 1.3, 0.5 * PI);
            acc = 0;
        }
    }
}

static double fire_polish(const Graph& G, std::vector<double>& x, double theta,
                          int max_it = 200000, double gtol = 1e-12, double* out_gmax = nullptr) {
    int N = G.N, M = (int)G.edges.size();
    std::vector<double> v(N, 0.0), g(N, 0.0);
    auto eval = [&]() -> double {
        double E = 0.0;
        std::fill(g.begin(), g.end(), 0.0);
        for (int e = 0; e < M; ++e) {
            const auto& ed = G.edges[e];
            double d = wrap_signed(x[ed.u] - x[ed.v] - ed.w);
            double ad = std::abs(d);
            if (ad < theta) {
                double f = theta - ad;
                E += 0.5 * f * f;
                double s = (d >= 0.0) ? f : -f;
                g[ed.u] -= s; g[ed.v] += s;
            }
        }
        return E;
    };
    double E = eval();
    double dt = 0.05, dt_max = 0.35, dt_min = 1e-8, alpha0 = 0.1, alpha = alpha0;
    int n_pos = 0;
    double gmax = 0.0;
    for (int it = 0; it < max_it; ++it) {
        gmax = 0.0; double P = 0.0;
        for (int i = 0; i < N; ++i) { double fi = -g[i]; gmax = std::max(gmax, std::abs(fi)); P += fi * v[i]; }
        if (gmax < gtol * theta || E < 1e-30 * theta * theta) break;
        if (P > 0.0) { if (++n_pos > 5) { dt = std::min(dt * 1.1, dt_max); alpha *= 0.99; } }
        else { n_pos = 0; dt = std::max(dt * 0.5, dt_min); alpha = alpha0; std::fill(v.begin(), v.end(), 0.0); }
        for (int i = 0; i < N; ++i) v[i] += 0.5 * dt * (-g[i]);
        double v2 = 0.0, g2 = 0.0, Pb = 0.0;
        for (int i = 0; i < N; ++i) { double fi = -g[i]; v2 += v[i]*v[i]; g2 += fi*fi; Pb += fi*v[i]; }
        if (Pb > 0.0 && g2 > 0.0) {
            double c1 = 1.0 - alpha, c2 = alpha * std::sqrt(v2 / g2);
            for (int i = 0; i < N; ++i) v[i] = c1 * v[i] + c2 * (-g[i]);
        }
        for (int i = 0; i < N; ++i) x[i] = wrap_pos(x[i] + dt * v[i]);
        E = eval();
        for (int i = 0; i < N; ++i) v[i] += 0.5 * dt * (-g[i]);
    }
    if (out_gmax) *out_gmax = gmax / theta;
    return E;
}

static void save_raw(const char* fname, const std::vector<double>& v) {
    FILE* fp = fopen(fname, "w"); if (!fp) return;
    for (double x : v) fprintf(fp, "%.8e\n", x);
    fclose(fp);
}

int main(int argc, char** argv) {
    // planted_aqs N q c nseed [out_prefix] [hc_sweeps]
    int N = atoi(argv[1]);
    double q = atof(argv[2]);
    double c = atof(argv[3]);
    int nseed = atoi(argv[4]);
    const char* outp = (argc > 5 && argv[5][0] != '-') ? argv[5] : nullptr;
    int hc_sw = (argc > 6) ? atoi(argv[6]) : 200;
    double theta0 = TWO_PI / q;

    // Test at several fixed relative compressions eps = (theta - theta_J) / theta_J
    std::vector<double> eps_targets = {1e-3, 3e-3, 1e-2, 3e-2, 1e-1};
    // Actually first find theta_J(G) by bisection starting from planted cluster state-following!
    // At each theta, we inflate slowly from theta0 using FIRE (staying inside the planted glass basin!),
    // binary searching for exact theta_J where E drops below 1e-22 -> above 1e-22!
    printf("=== Quietly-planted state-following AQS compression: N=%d q=%.1f c=%.2f theta0=%.5f nseed=%d ===\n",
           N, q, c, theta0, nseed);

    std::vector<double> thJ_list;
    std::vector<std::vector<double>> fall_at(eps_targets.size()), fch_at(eps_targets.size()), gact_at(eps_targets.size()), gall_at(eps_targets.size());
    std::vector<double> sum_Nact(eps_targets.size(), 0), sum_z(eps_targets.size(), 0), sum_E(eps_targets.size(), 0), sum_gmax(eps_targets.size(), 0);
    std::vector<int> cnt_at(eps_targets.size(), 0);

    for (int s = 0; s < nseed; ++s) {
        std::vector<double> x0;
        Graph G = gen_planted_er(N, c, theta0, x0, 123456ULL + s * 9973ULL);
        // Optional short hard-core MC to verify inside-cluster equilibration
        auto x = x0;
        hc_mc(G, x, theta0, hc_sw, 0.05 * theta0, 654321ULL + s * 1009ULL);
        // Measure displacement from planted config
        double q_ov = 0.0;
        for (int i = 0; i < N; ++i) q_ov += std::cos(x[i] - x0[i]);
        q_ov /= N;

        // First inflate theta in small steps with FIRE to bracket theta_J
        double th_lo = theta0, th_hi = theta0;
        double dth = 0.005 * theta0;
        auto x_lo = x;
        for (int k = 0; k < 200; ++k) {
            double th_try = th_lo + dth;
            auto xt = x_lo;
            double E = fire_polish(G, xt, th_try, 80000, 1e-12);
            if (E > 1e-20 * th_try * th_try) { th_hi = th_try; break; }
            th_lo = th_try; x_lo = xt;
        }
        // Bisect theta_J to 1e-6 relative precision
        for (int b = 0; b < 18; ++b) {
            double mid = 0.5 * (th_lo + th_hi);
            auto xt = x_lo;
            double E = fire_polish(G, xt, mid, 100000, 1e-12);
            if (E > 1e-20 * mid * mid) th_hi = mid;
            else { th_lo = mid; x_lo = xt; }
        }
        double thJ = 0.5 * (th_lo + th_hi);
        thJ_list.push_back(thJ);
        printf("  seed=%d q_planted=%.4f thJ/th0=%.6f (thJ=%.6f)\n", s, q_ov, thJ / theta0, thJ);

        // Now compress to each eps above thJ
        auto xc = x_lo;
        for (size_t ei = 0; ei < eps_targets.size(); ++ei) {
            double th = thJ * (1.0 + eps_targets[ei]);
            double gmax = 0.0;
            double E = fire_polish(G, xc, th, 200000, 1e-12, &gmax);
            if (E < 1e-22 * th * th) continue;
            double f_thr = std::max(1e-10 * th, 100.0 * gmax * th);
            std::vector<int> deg(N, 0);
            std::vector<std::vector<int>> adj_act(N);
            std::vector<double> ef(G.edges.size(), 0.0);
            std::vector<char> is_act(G.edges.size(), 0);
            int Mact = 0; double fsum = 0.0;
            for (int e = 0; e < (int)G.edges.size(); ++e) {
                const auto& ed = G.edges[e];
                double ad = std::abs(wrap_signed(xc[ed.u] - xc[ed.v] - ed.w));
                if (ad < th - f_thr) {
                    is_act[e] = 1; ef[e] = th - ad; fsum += ef[e]; Mact++;
                    deg[ed.u]++; deg[ed.v]++; adj_act[ed.u].push_back(e); adj_act[ed.v].push_back(e);
                }
            }
            if (Mact == 0) continue;
            int Nact = 0; for (int i = 0; i < N; ++i) if (deg[i] > 0) Nact++;
            double mf = fsum / Mact;
            sum_Nact[ei] += (double)Nact / N;
            sum_z[ei] += 2.0 * Mact / Nact;
            sum_E[ei] += E / (N * th * th);
            sum_gmax[ei] = std::max(sum_gmax[ei], gmax);
            cnt_at[ei]++;
            for (int e = 0; e < (int)G.edges.size(); ++e) {
                const auto& ed = G.edges[e];
                if (is_act[e]) fall_at[ei].push_back(ef[e] / mf);
                else {
                    double h = std::max(0.0, std::abs(wrap_signed(xc[ed.u] - xc[ed.v] - ed.w)) - th) / th;
                    gall_at[ei].push_back(h);
                    if (deg[ed.u] > 0 && deg[ed.v] > 0) gact_at[ei].push_back(h);
                }
            }
            std::vector<char> vis_e(G.edges.size(), 0);
            for (int u = 0; u < N; ++u) if (deg[u] >= 3) {
                for (int e0 : adj_act[u]) if (!vis_e[e0]) {
                    int ce = e0, prev = u; double fc = ef[e0] / mf;
                    while (true) {
                        vis_e[ce] = 1;
                        int nxt = (G.edges[ce].u == prev) ? G.edges[ce].v : G.edges[ce].u;
                        if (deg[nxt] != 2) break;
                        int en = (adj_act[nxt][0] == ce) ? adj_act[nxt][1] : adj_act[nxt][0];
                        prev = nxt; ce = en;
                    }
                    fch_at[ei].push_back(fc);
                }
            }
        }
    }

    double mth = std::accumulate(thJ_list.begin(), thJ_list.end(), 0.0) / thJ_list.size();
    printf("Mean thJ/th0 = %.6f\n", mth / theta0);
    std::vector<double> qs = {3e-4, 1e-3, 3e-3, 1e-2, 3e-2, 1e-1, 3e-1};
    for (size_t ei = 0; ei < eps_targets.size(); ++ei) if (cnt_at[ei] > 0) {
        int nc = cnt_at[ei];
        printf("\neps=%.0e (n=%d) gmax=%.2e E/(Nth^2)=%.3e Nact/N=%.4f z=%.4f dz=%.4f\n",
               eps_targets[ei], nc, sum_gmax[ei], sum_E[ei] / nc, sum_Nact[ei] / nc, sum_z[ei] / nc, sum_z[ei] / nc - 2.0);
        auto pr = [&](const char* nm, std::vector<double>& v) {
            if (v.empty()) return;
            std::sort(v.begin(), v.end());
            printf("  %s(%zu):", nm, v.size());
            for (double qv : qs) {
                size_t idx = std::upper_bound(v.begin(), v.end(), qv) - v.begin();
                printf(" %.0e:%.3e", qv, (double)idx / v.size());
            }
            printf("\n");
        };
        pr("F_all  ", fall_at[ei]);
        pr("F_chain", fch_at[ei]);
        pr("G_actv ", gact_at[ei]);
        pr("G_all  ", gall_at[ei]);
        if (outp && (std::abs(eps_targets[ei] - 3e-2) < 1e-6 || std::abs(eps_targets[ei] - 1e-1) < 1e-6)) {
            char buf[256]; const char* tag = (eps_targets[ei] < 0.05) ? "e03" : "e10";
            snprintf(buf, sizeof(buf), "%s_%s_F_chain.txt", outp, tag); save_raw(buf, fch_at[ei]);
            snprintf(buf, sizeof(buf), "%s_%s_G_actv.txt", outp, tag); save_raw(buf, gact_at[ei]);
        }
    }
    return 0;
}
