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
    G.edges.reserve((size_t)(c * N * 0.55) + 32);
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

static double fire_p(const Graph& G, std::vector<double>& x, double th, int max_it = 120000, double* out_gm = nullptr) {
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
    int n_pos = 0; double gmax = 0.0;
    for (int it = 0; it < max_it; ++it) {
        gmax = 0.0; double P = 0.0;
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
    if (out_gm) *out_gm = gmax / th;
    return E;
}

static void run_point(int N, double q, double chat, int rshift, int nseed) {
    double th = TWO_PI / q;
    double c = chat * PI / th; // chat = c * theta / pi = 2c / q
    double sum_Na = 0, sum_Na2 = 0, sum_dz = 0, sum_E = 0, sum_g01 = 0;
    int n_u = 0;
    std::vector<double> f_ch, g_act;
    for (int s = 0; s < nseed; ++s) {
        Graph G = gen_er(N, c, rshift, 919191ULL + (uint64_t)(q * 100) * 17 + (uint64_t)(chat * 100) * 31 + s * 10007ULL);
        std::mt19937_64 rng(818181ULL + s * 9973ULL);
        std::uniform_real_distribution<double> U(0.0, TWO_PI);
        std::vector<double> x(N); for (int i = 0; i < N; ++i) x[i] = U(rng);
        double gm = 0;
        double E = fire_p(G, x, th, 120000, &gm);
        if (E < 1e-22 * th * th) continue;
        double f_thr = std::max(1e-10 * th, 100.0 * gm * th);
        std::vector<int> deg(N, 0);
        std::vector<std::vector<int>> adj_a(N);
        std::vector<double> ef(G.edges.size(), 0.0);
        std::vector<char> isa(G.edges.size(), 0);
        int Ma = 0; double fsum = 0;
        for (int e = 0; e < (int)G.edges.size(); ++e) {
            const auto& ed = G.edges[e];
            double ad = std::abs(wrap_signed(x[ed.u] - x[ed.v] - ed.w));
            if (ad < th - f_thr) { isa[e] = 1; ef[e] = th - ad; fsum += ef[e]; Ma++; deg[ed.u]++; deg[ed.v]++; adj_a[ed.u].push_back(e); adj_a[ed.v].push_back(e); }
        }
        if (Ma == 0) continue;
        int Na = 0; for (int i = 0; i < N; ++i) if (deg[i] > 0) Na++;
        double naf = (double)Na / N;
        sum_Na += naf; sum_Na2 += naf * naf;
        sum_dz += 2.0 * Ma / Na - 2.0;
        sum_E += E / (N * th * th);
        n_u++;
        double mf = fsum / Ma;
        for (int e = 0; e < (int)G.edges.size(); ++e) {
            const auto& ed = G.edges[e];
            if (!isa[e] && deg[ed.u] > 0 && deg[ed.v] > 0) {
                g_act.push_back(std::max(0.0, std::abs(wrap_signed(x[ed.u] - x[ed.v] - ed.w)) - th) / th);
            }
        }
        std::vector<char> vis_e(G.edges.size(), 0);
        for (int u = 0; u < N; ++u) if (deg[u] >= 3) {
            for (int e0 : adj_a[u]) if (!vis_e[e0]) {
                int ce = e0, prev = u; double fc = ef[e0] / mf;
                while (true) {
                    vis_e[ce] = 1;
                    int nxt = (G.edges[ce].u == prev) ? G.edges[ce].v : G.edges[ce].u;
                    if (deg[nxt] != 2) break;
                    int en = (adj_a[nxt][0] == ce) ? adj_a[nxt][1] : adj_a[nxt][0];
                    prev = nxt; ce = en;
                }
                f_ch.push_back(fc);
            }
        }
    }
    double mna = sum_Na / nseed;
    double sena = (nseed > 1) ? std::sqrt(std::max(0.0, sum_Na2 / nseed - mna * mna) / (nseed - 1)) : 0.0;
    double g01 = 0, fc01 = 0;
    if (!g_act.empty()) { int cnt = 0; for (double v : g_act) if (v <= 0.1) cnt++; g01 = (double)cnt / g_act.size(); }
    if (!f_ch.empty()) { int cnt = 0; for (double v : f_ch) if (v <= 0.1) cnt++; fc01 = (double)cnt / f_ch.size(); }
    double pred_g01 = 0.1 * th / (PI - th);
    printf("q=%5.1f c=%6.2f chat=%.3f Na/N=%.4f+/-%.4f dz=%.4f E/(Nth^2)=%.3e Fc(.1)=%.4f Ga(.1)=%.5f(unif=%.5f)\n",
           q, c, chat, mna, sena, n_u ? sum_dz / n_u : 0.0, n_u ? sum_E / n_u : 0.0, fc01, g01, pred_g01);
    fflush(stdout);
    (void)sum_g01;
}

int main() {
    printf("=== A. c_J^GD(theta) scaling across q=3,4,6,10,20,40 (N=4000, r=1, 8 seeds) ===\n");
    for (double q : {3.0, 4.0, 6.0, 10.0, 20.0, 40.0}) {
        for (double ch : {0.80, 0.90, 1.00, 1.20, 1.50, 2.00}) {
            run_point(4000, q, ch, 1, 8);
        }
    }
    printf("=== B. Dense limit c -> inf, theta -> 0 at fixed chat=1.6, 2.5 (N=2000, r=1, 5 seeds) ===\n");
    for (double ch : {1.60, 2.50}) {
        for (double c : {10.0, 25.0, 50.0, 100.0, 200.0}) {
            double q = 2.0 * c / ch;
            run_point(2000, q, ch, 1, 5);
        }
    }
    return 0;
}
