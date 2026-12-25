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
static inline double wrap_signed(double d) { return d - TWO_PI * std::floor((d + PI) * (1.0 / TWO_PI)); }
static inline double wrap_pos(double x) { return x - TWO_PI * std::floor(x * (1.0 / TWO_PI)); }

struct Edge { int u, v; double w; };
struct Graph {
    int N;
    std::vector<Edge> edges;
    std::vector<std::vector<int>> adj;
};

static Graph gen_er(int N, double c, int rshift, uint64_t seed) {
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> U(0.0, 1.0);
    double p = std::min(1.0, c / N), log1mp = std::log(1.0 - p);
    Graph G; G.N = N;
    int v = 1, w = -1;
    while (v < N) {
        double r = std::min(U(rng), 0.9999999999999999);
        w = w + 1 + (int)std::floor(std::log(1.0 - r) / log1mp);
        while (w >= v && v < N) { w -= v; v++; }
        if (v < N) G.edges.push_back({w, v, rshift ? (U(rng) * TWO_PI) : 0.0});
    }
    G.adj.assign(N, {});
    for (int e = 0; e < (int)G.edges.size(); ++e) {
        G.adj[G.edges[e].u].push_back(e); G.adj[G.edges[e].v].push_back(e);
    }
    return G;
}

static Graph gen_planted_er(int N, double c, double th0, std::vector<double>& x0, uint64_t seed) {
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> U(0.0, 1.0);
    x0.resize(N); for (int i = 0; i < N; ++i) x0[i] = U(rng) * TWO_PI;
    double p = std::min(1.0, c / N), log1mp = std::log(1.0 - p);
    Graph G; G.N = N;
    int v = 1, w = -1;
    while (v < N) {
        double r = std::min(U(rng), 0.9999999999999999);
        w = w + 1 + (int)std::floor(std::log(1.0 - r) / log1mp);
        while (w >= v && v < N) { w -= v; v++; }
        if (v < N) {
            double delta = th0 + U(rng) * (TWO_PI - 2.0 * th0);
            G.edges.push_back({w, v, wrap_pos(x0[w] - x0[v] - delta)});
        }
    }
    G.adj.assign(N, {});
    for (int e = 0; e < (int)G.edges.size(); ++e) {
        G.adj[G.edges[e].u].push_back(e); G.adj[G.edges[e].v].push_back(e);
    }
    return G;
}

static inline double local_E(const Graph& G, const std::vector<double>& x, int i, double xi, double th) {
    double e = 0.0;
    for (int ei : G.adj[i]) {
        const auto& ed = G.edges[ei];
        int j = (ed.u == i) ? ed.v : ed.u;
        double d = (ed.u == i) ? (xi - x[j] - ed.w) : (x[j] - xi - ed.w);
        double ad = std::abs(wrap_signed(d));
        if (ad < th) { double f = th - ad; e += 0.5 * f * f; }
    }
    return e;
}

static double total_E(const Graph& G, const std::vector<double>& x, double th) {
    double E = 0.0;
    for (const auto& ed : G.edges) {
        double ad = std::abs(wrap_signed(x[ed.u] - x[ed.v] - ed.w));
        if (ad < th) { double f = th - ad; E += 0.5 * f * f; }
    }
    return E;
}

static double fire_p(const Graph& G, std::vector<double>& x, double th, int max_it = 120000) {
    int N = G.N, M = (int)G.edges.size();
    std::vector<double> v(N, 0.0), g(N, 0.0);
    auto eval = [&]() -> double {
        double E = 0.0; std::fill(g.begin(), g.end(), 0.0);
        for (int e = 0; e < M; ++e) {
            const auto& ed = G.edges[e];
            double d = wrap_signed(x[ed.u] - x[ed.v] - ed.w);
            double ad = std::abs(d);
            if (ad < th) {
                double f = th - ad; E += 0.5 * f * f;
                double s = (d >= 0.0) ? f : -f; g[ed.u] -= s; g[ed.v] += s;
            }
        }
        return E;
    };
    double E = eval(), dt = 0.05, dt_max = 0.35, dt_min = 1e-8, alpha0 = 0.1, alpha = alpha0;
    int n_pos = 0;
    for (int it = 0; it < max_it; ++it) {
        double gmax = 0.0, P = 0.0;
        for (int i = 0; i < N; ++i) { double fi = -g[i]; gmax = std::max(gmax, std::abs(fi)); P += fi * v[i]; }
        if (gmax < 1e-12 * th || E < 1e-30 * th * th) break;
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
    return E;
}

static void od_p(const Graph& G, std::vector<double>& x, double th, double dt, int max_it) {
    int N = G.N, M = (int)G.edges.size();
    std::vector<double> g(N, 0.0);
    for (int it = 0; it < max_it; ++it) {
        double E = 0.0; std::fill(g.begin(), g.end(), 0.0);
        for (int e = 0; e < M; ++e) {
            const auto& ed = G.edges[e];
            double d = wrap_signed(x[ed.u] - x[ed.v] - ed.w);
            double ad = std::abs(d);
            if (ad < th) {
                double f = th - ad; E += 0.5 * f * f;
                double s = (d >= 0.0) ? f : -f; g[ed.u] -= s; g[ed.v] += s;
            }
        }
        double gmax = 0.0; for (int i = 0; i < N; ++i) gmax = std::max(gmax, std::abs(g[i]));
        if (gmax < 1e-12 * th || E < 1e-30 * th * th) break;
        for (int i = 0; i < N; ++i) x[i] = wrap_pos(x[i] - dt * g[i]);
    }
}

static double pt_check(const Graph& G, double th, int nrep, int sweeps, uint64_t seed, double& swap_acc_min, double& swap_acc_mean) {
    int N = G.N;
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> U(0.0, 1.0);
    std::uniform_int_distribution<int> UI(0, N - 1);
    std::vector<double> T(nrep), invT(nrep), step(nrep), E(nrep);
    double T_lo = 1e-5 * th * th, T_hi = 0.25 * th * th;
    std::vector<std::vector<double>> xs(nrep, std::vector<double>(N));
    std::vector<double> xbest(N); double Ebest = 1e30;
    for (int r = 0; r < nrep; ++r) {
        double f = (double)r / (nrep - 1);
        T[r] = T_lo * std::pow(T_hi / T_lo, f);
        invT[r] = 1.0 / T[r];
        step[r] = th * (0.015 * std::pow(30.0, f));
        for (int i = 0; i < N; ++i) xs[r][i] = U(rng) * TWO_PI;
        E[r] = total_E(G, xs[r], th);
        if (E[r] < Ebest) { Ebest = E[r]; xbest = xs[r]; }
    }
    std::vector<long long> att(nrep - 1, 0), acc(nrep - 1, 0);
    int parity = 0;
    for (int sw = 0; sw < sweeps; ++sw) {
        for (int r = 0; r < nrep; ++r) {
            auto& x = xs[r]; double bt = invT[r], st = step[r];
            for (int k = 0; k < N; ++k) {
                int i = UI(rng); double x0 = x[i], e0 = local_E(G, x, i, x0, th);
                double x1 = (U(rng) < 0.35) ? (U(rng) * TWO_PI) : wrap_pos(x0 + (2.0 * U(rng) - 1.0) * st);
                double e1 = local_E(G, x, i, x1, th), de = e1 - e0;
                if (de <= 0.0 || U(rng) < std::exp(-de * bt)) { x[i] = x1; E[r] += de; }
            }
            if (E[r] < Ebest) { Ebest = E[r]; xbest = x; }
        }
        if ((sw & 3) == 3) {
            for (int r = parity; r + 1 < nrep; r += 2) {
                att[r]++;
                double d = (invT[r] - invT[r + 1]) * (E[r] - E[r + 1]);
                if (d >= 0.0 || U(rng) < std::exp(d)) { xs[r].swap(xs[r + 1]); std::swap(E[r], E[r + 1]); acc[r]++; }
            }
            parity ^= 1;
        }
        if ((sw & 127) == 127) {
            for (int r = 0; r < nrep; ++r) { E[r] = total_E(G, xs[r], th); if (E[r] < Ebest) { Ebest = E[r]; xbest = xs[r]; } }
            if (E[0] < 1e-10 * th * th) {
                auto xt = xs[0]; double Et = fire_p(G, xt, th, 40000);
                if (Et < Ebest) { Ebest = Et; xbest = xt; }
                if (Et < 1e-22 * th * th) break;
            }
        }
    }
    swap_acc_min = 1.0; swap_acc_mean = 0.0;
    for (int r = 0; r < nrep - 1; ++r) {
        double rate = att[r] ? (double)acc[r] / att[r] : 0.0;
        swap_acc_min = std::min(swap_acc_min, rate);
        swap_acc_mean += rate;
    }
    swap_acc_mean /= (nrep - 1);
    for (int r = 0; r < std::min(3, nrep); ++r) {
        auto xt = xs[r]; double Et = fire_p(G, xt, th, 100000);
        if (Et < Ebest) { Ebest = Et; xbest = xt; }
    }
    return fire_p(G, xbest, th, 120000);
}

int main() {
    // 1. Slider thermalization proof on OD_jump (q=20, c=68, th=1.10*th0)
    printf("=== 1. Slider thermalization test on OD_jump (N=2000, q=20, c=68, th=1.10*th0) ===\n");
    {
        int N = 2000; double q = 20.0, c = 68.0, th0 = TWO_PI / q, th = 1.10 * th0;
        std::vector<double> x0;
        Graph G = gen_planted_er(N, c, th0, x0, 123456ULL);
        auto x = x0;
        od_p(G, x, th, 0.005, 80000);
        std::vector<int> deg(N, 0);
        for (const auto& ed : G.edges) {
            double ad = std::abs(wrap_signed(x[ed.u] - x[ed.v] - ed.w));
            if (ad < th - 1e-10 * th) { deg[ed.u]++; deg[ed.v]++; }
        }
        auto pr_g = [&](const char* nm, const std::vector<double>& xx) {
            std::vector<double> h;
            for (const auto& ed : G.edges) {
                double ad = std::abs(wrap_signed(xx[ed.u] - xx[ed.v] - ed.w));
                if (ad >= th - 1e-10 * th) h.push_back(std::max(0.0, ad - th) / th);
            }
            std::sort(h.begin(), h.end());
            auto c0 = std::upper_bound(h.begin(), h.end(), 1e-8) - h.begin();
            printf("  %-14s G(1e-8)=%.5f | G-G(1e-8):", nm, (double)c0 / h.size());
            for (double u : {1e-5, 1e-4, 1e-3, 3e-3, 1e-2, 3e-2, 1e-1}) {
                auto ci = std::upper_bound(h.begin(), h.end(), u) - h.begin();
                printf(" %.0e:%.4e(%ld)", u, (double)(ci - c0) / h.size(), (long)(ci - c0));
            }
            printf("\n");
        };
        double E_before = total_E(G, x, th);
        pr_g("OD_before", x);
        // Zero-energy hard-core MC ONLY on deg_act == 0 vertices!
        std::mt19937_64 rng(777);
        std::uniform_real_distribution<double> U(0.0, 1.0);
        std::uniform_int_distribution<int> UI(0, N - 1);
        int n_free = 0; for (int i = 0; i < N; ++i) if (deg[i] == 0) n_free++;
        for (int sw = 0; sw < 200; ++sw) {
            for (int k = 0; k < N; ++k) {
                int i = UI(rng); if (deg[i] > 0) continue;
                double x1 = wrap_pos(x[i] + (2.0 * U(rng) - 1.0) * 0.05 * th);
                bool ok = true;
                for (int ei : G.adj[i]) {
                    const auto& ed = G.edges[ei];
                    int j = (ed.u == i) ? ed.v : ed.u;
                    double d = (ed.u == i) ? (x1 - x[j] - ed.w) : (x[j] - x1 - ed.w);
                    if (std::abs(wrap_signed(d)) < th) { ok = false; break; }
                }
                if (ok) x[i] = x1;
            }
        }
        double E_after = total_E(G, x, th);
        printf("  n_free=%d/%d E_before=%.3e E_after=%.3e\n", n_free, N, E_before, E_after);
        pr_g("OD_after_hcMC", x);
        // Exact unif reference on [th, pi]: u * th / (pi - th)
        printf("  Exact unif*u:  ");
        for (double u : {1e-5, 1e-4, 1e-3, 3e-3, 1e-2, 3e-2, 1e-1})
            printf(" %.0e:%.4e", u, u * th / (PI - th));
        printf("\n");
    }

    // 2. PT swap-rate & convergence check (nrep=10,sw=1500 vs nrep=24,sw=4000)
    printf("\n=== 2. PT convergence & swap-rate check (Model R q=3,4, N=400, 10 seeds) ===\n");
    for (auto [q, c] : std::vector<std::pair<double,double>>{{3.0, 2.2}, {3.0, 2.4}, {4.0, 4.3}, {4.0, 4.7}, {4.0, 5.5}}) {
        double th = TWO_PI / q;
        for (auto [nr, sw] : std::vector<std::pair<int,int>>{{10, 1500}, {24, 3000}}) {
            int nsat = 0; double sumE = 0, smin = 0, smean = 0;
            for (int s = 0; s < 10; ++s) {
                Graph G = gen_er(400, c, 1, 700000ULL + s * 10009ULL);
                double a_min = 0, a_mean = 0;
                double E = pt_check(G, th, nr, sw, 900000ULL + s * 9973ULL, a_min, a_mean);
                if (E < 1e-22 * th * th) nsat++;
                sumE += E / (400.0 * th * th);
                smin += a_min; smean += a_mean;
            }
            printf("  q=%.0f c=%.1f nrep=%2d sw=%4d: P_sat=%.2f(%2d/10) E/(Nth^2)=%.4e swap_min=%.3f swap_mean=%.3f\n",
                   q, c, nr, sw, (double)nsat / 10, nsat, sumE / 10, smin / 10, smean / 10);
            fflush(stdout);
        }
    }
    return 0;
}
