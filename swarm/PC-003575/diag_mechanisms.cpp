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

static Graph gen_er(int N, double c, int rshift, uint64_t seed) {
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> U(0.0, 1.0);
    double p = std::min(1.0, c / N);
    double log1mp = std::log(1.0 - p);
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
        G.adj[G.edges[e].u].push_back(e);
        G.adj[G.edges[e].v].push_back(e);
    }
    return G;
}

static double fire_arc(const Graph& G, std::vector<double>& x, double theta, int max_it = 120000, double gtol = 1e-12) {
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
    for (int it = 0; it < max_it; ++it) {
        double gmax = 0.0, P = 0.0;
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
    return E;
}

static double overdamped_arc(const Graph& G, std::vector<double>& x, double theta, double dt = 0.02, int max_it = 30000) {
    int N = G.N, M = (int)G.edges.size();
    std::vector<double> g(N, 0.0);
    double E = 0.0;
    for (int it = 0; it < max_it; ++it) {
        E = 0.0;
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
        double gmax = 0.0;
        for (int i = 0; i < N; ++i) gmax = std::max(gmax, std::abs(g[i]));
        if (gmax < 1e-12 * theta || E < 1e-30 * theta * theta) break;
        for (int i = 0; i < N; ++i) x[i] = wrap_pos(x[i] - dt * g[i]);
    }
    return E;
}

static double fire_cos(const Graph& G, std::vector<double>& x, double theta, int max_it = 120000, double gtol = 1e-12) {
    int N = G.N, M = (int)G.edges.size();
    double ct = std::cos(theta);
    double st = std::sin(theta);
    std::vector<double> v(N, 0.0), g(N, 0.0);
    auto eval = [&]() -> double {
        double E = 0.0;
        std::fill(g.begin(), g.end(), 0.0);
        for (int e = 0; e < M; ++e) {
            const auto& ed = G.edges[e];
            double d = x[ed.u] - x[ed.v] - ed.w;
            double cd = std::cos(d);
            if (cd > ct) {
                double f = cd - ct;
                E += 0.5 * f * f;
                double sd = std::sin(d);
                double gij = -f * sd; // dE/dd = f * (-sd)
                g[ed.u] += gij; g[ed.v] -= gij;
            }
        }
        return E;
    };
    double E = eval();
    double dt = 0.05, dt_max = 0.35, dt_min = 1e-8, alpha0 = 0.1, alpha = alpha0;
    int n_pos = 0;
    for (int it = 0; it < max_it; ++it) {
        double gmax = 0.0, P = 0.0;
        for (int i = 0; i < N; ++i) { double fi = -g[i]; gmax = std::max(gmax, std::abs(fi)); P += fi * v[i]; }
        if (gmax < gtol * st * st || E < 1e-30) break;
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

// Solve L dx = b on a single connected component using PCG (projecting out constant vector)
static void solve_laplacian_cc(int n, const std::vector<std::pair<int,int>>& es,
                               int skip_e, const std::vector<double>& b, std::vector<double>& dx) {
    dx.assign(n, 0.0);
    std::vector<double> diag(n, 0.0), r(n), z(n), p(n), Ap(n);
    for (int ei = 0; ei < (int)es.size(); ++ei) if (ei != skip_e) {
        diag[es[ei].first] += 1.0; diag[es[ei].second] += 1.0;
    }
    double b2 = 0.0, rz = 0.0;
    for (int i = 0; i < n; ++i) {
        r[i] = b[i]; b2 += r[i] * r[i];
        z[i] = diag[i] > 0 ? r[i] / diag[i] : 0.0;
        p[i] = z[i]; rz += r[i] * z[i];
    }
    if (b2 == 0.0) return;
    double rtol2 = 1e-22 * b2;
    for (int it = 0; it < 5 * n + 200; ++it) {
        std::fill(Ap.begin(), Ap.end(), 0.0);
        for (int ei = 0; ei < (int)es.size(); ++ei) if (ei != skip_e) {
            int u = es[ei].first, v = es[ei].second;
            double d = p[u] - p[v];
            Ap[u] += d; Ap[v] -= d;
        }
        double pAp = 0.0;
        for (int i = 0; i < n; ++i) pAp += p[i] * Ap[i];
        if (pAp <= 1e-30) break;
        double a = rz / pAp;
        double r2 = 0.0;
        for (int i = 0; i < n; ++i) { dx[i] += a * p[i]; r[i] -= a * Ap[i]; r2 += r[i] * r[i]; }
        if (r2 < rtol2) break;
        double rz_new = 0.0;
        for (int i = 0; i < n; ++i) { z[i] = diag[i] > 0 ? r[i] / diag[i] : 0.0; rz_new += r[i] * z[i]; }
        double beta = rz_new / rz; rz = rz_new;
        for (int i = 0; i < n; ++i) p[i] = z[i] + beta * p[i];
    }
    double mean = std::accumulate(dx.begin(), dx.end(), 0.0) / n;
    for (double& v : dx) v -= mean;
}

int main(int argc, char** argv) {
    // 1. Overdamped vs FIRE check on G_all vs G_actv (N=2000, q=4, c=2.5, r=1)
    {
        int N = 2000; double q = 4.0, c = 2.5, theta = TWO_PI / q;
        std::vector<double> ga_fire, gact_fire, ga_od, gact_od, f_fire, f_od;
        std::vector<double> ga_od_0act; // edges with 0 active ends
        std::vector<double> ga_fire_0act, ga_fire_1act;
        for (int s = 0; s < 5; ++s) {
            Graph G = gen_er(N, c, 1, 10000 + s * 97);
            std::mt19937_64 rng(20000 + s * 53);
            std::uniform_real_distribution<double> U(0.0, TWO_PI);
            std::vector<double> x0(N);
            for (int i = 0; i < N; ++i) x0[i] = U(rng);
            auto x1 = x0; auto x2 = x0;
            fire_arc(G, x1, theta);
            overdamped_arc(G, x2, theta, 0.02, 50000);

            auto collect = [&](const std::vector<double>& x, std::vector<double>& gall,
                               std::vector<double>& gact, std::vector<double>& fall,
                               std::vector<double>* g0 = nullptr, std::vector<double>* g1 = nullptr) {
                std::vector<int> deg(N, 0);
                double fsum = 0; int m = 0;
                for (const auto& ed : G.edges) {
                    double ad = std::abs(wrap_signed(x[ed.u] - x[ed.v] - ed.w));
                    if (ad < theta - 1e-10 * theta) { deg[ed.u]++; deg[ed.v]++; fsum += (theta - ad); m++; }
                }
                double mf = m ? fsum / m : 1.0;
                for (const auto& ed : G.edges) {
                    double ad = std::abs(wrap_signed(x[ed.u] - x[ed.v] - ed.w));
                    double h = ad - theta;
                    if (h < -1e-10 * theta) fall.push_back((-h) / mf);
                    else {
                        double hn = std::max(0.0, h) / theta;
                        gall.push_back(hn);
                        int na = (deg[ed.u] > 0) + (deg[ed.v] > 0);
                        if (na == 2) gact.push_back(hn);
                        else if (na == 1 && g1) g1->push_back(hn);
                        else if (na == 0 && g0) g0->push_back(hn);
                    }
                }
            };
            collect(x1, ga_fire, gact_fire, f_fire, &ga_fire_0act, &ga_fire_1act);
            collect(x2, ga_od, gact_od, f_od, &ga_od_0act, nullptr);
        }
        auto pr = [](const char* nm, std::vector<double>& v) {
            std::sort(v.begin(), v.end());
            printf("  %-14s (n=%5zu):", nm, v.size());
            for (double qv : {1e-8, 1e-6, 1e-4, 1e-3, 1e-2, 1e-1}) {
                size_t idx = std::upper_bound(v.begin(), v.end(), qv) - v.begin();
                printf(" %.0e:%.4e", qv, v.empty() ? 0.0 : (double)idx / v.size());
            }
            printf("\n");
        };
        printf("=== 1. FIRE vs Overdamped GD (N=2000, q=4, c=2.5, r=1, 5 seeds) ===\n");
        pr("FIRE G_all", ga_fire);
        pr("FIRE G_0act", ga_fire_0act);
        pr("FIRE G_1act", ga_fire_1act);
        pr("FIRE G_actv", gact_fire);
        pr("OD   G_all", ga_od);
        pr("OD   G_0act", ga_od_0act);
        pr("OD   G_actv", gact_od);
    }

    // 2. Cosine penalty vs Arc-length penalty (N=4000, q=6 theta=pi/3 < pi/2, c=4.0, r=1, 5 seeds)
    {
        int N = 4000; double q = 6.0, c = 4.0, theta = TWO_PI / q;
        double ct = std::cos(theta), st = std::sin(theta);
        std::vector<double> fa, ga, fc, gc;
        long long Na1 = 0, Ma1 = 0, Na2 = 0, Ma2 = 0;
        for (int s = 0; s < 5; ++s) {
            Graph G = gen_er(N, c, 1, 30000 + s * 97);
            std::mt19937_64 rng(40000 + s * 53);
            std::uniform_real_distribution<double> U(0.0, TWO_PI);
            std::vector<double> x0(N); for (int i = 0; i < N; ++i) x0[i] = U(rng);
            auto x1 = x0, x2 = x0;
            fire_arc(G, x1, theta);
            fire_cos(G, x2, theta);

            std::vector<int> d1(N, 0), d2(N, 0);
            double sf1 = 0, sf2 = 0; int m1 = 0, m2 = 0;
            for (const auto& ed : G.edges) {
                double ad1 = std::abs(wrap_signed(x1[ed.u] - x1[ed.v] - ed.w));
                if (ad1 < theta - 1e-10 * theta) { d1[ed.u]++; d1[ed.v]++; sf1 += (theta - ad1); m1++; }
                double d_2 = x2[ed.u] - x2[ed.v] - ed.w;
                double cd2 = std::cos(d_2);
                if (cd2 > ct + 1e-10 * st) { d2[ed.u]++; d2[ed.v]++; sf2 += (cd2 - ct) * std::sin(std::abs(wrap_signed(d_2))); m2++; }
            }
            for (int i = 0; i < N; ++i) { if (d1[i] > 0) Na1++; if (d2[i] > 0) Na2++; }
            Ma1 += m1; Ma2 += m2;
            double mf1 = m1 ? sf1 / m1 : 1.0, mf2 = m2 ? sf2 / m2 : 1.0;
            for (const auto& ed : G.edges) {
                double ad1 = std::abs(wrap_signed(x1[ed.u] - x1[ed.v] - ed.w));
                if (ad1 < theta - 1e-10 * theta) fa.push_back((theta - ad1) / mf1);
                else if (d1[ed.u] > 0 && d1[ed.v] > 0) ga.push_back(std::max(0.0, ad1 - theta) / theta);

                double d_2 = x2[ed.u] - x2[ed.v] - ed.w;
                double cd2 = std::cos(d_2);
                double ad2 = std::abs(wrap_signed(d_2));
                if (cd2 > ct + 1e-10 * st) fc.push_back((cd2 - ct) * std::sin(ad2) / mf2);
                else if (d2[ed.u] > 0 && d2[ed.v] > 0) gc.push_back(std::max(0.0, ad2 - theta) / theta);
            }
        }
        printf("\n=== 2. Arc-length vs Cosine penalty (N=4000, q=6 theta=pi/3, c=4.0, r=1) ===\n");
        printf("  ARC: Nact/N=%.4f z=%.4f | COS: Nact/N=%.4f z=%.4f\n",
               (double)Na1 / (5 * N), 2.0 * Ma1 / Na1, (double)Na2 / (5 * N), 2.0 * Ma2 / Na2);
        auto pr = [](const char* nm, std::vector<double>& v) {
            std::sort(v.begin(), v.end());
            printf("  %-10s (n=%5zu):", nm, v.size());
            for (double qv : {1e-3, 3e-3, 1e-2, 3e-2, 1e-1, 3e-1}) {
                size_t idx = std::upper_bound(v.begin(), v.end(), qv) - v.begin();
                printf(" %.0e:%.4e", qv, (double)idx / v.size());
            }
            printf("\n");
        };
        pr("ARC F", fa); pr("COS F", fc); pr("ARC G_act", ga); pr("COS G_act", gc);
    }

    // 3. Participation ratio PR(e) of opening weak vs typical contacts + chain-length correlation
    {
        int N = 4000; double q = 4.0, c = 2.5, theta = TWO_PI / q;
        printf("\n=== 3. Exact Laplacian PR & Chain-Length vs Force (N=4000, q=4, c=2.5, r=1, 3 seeds) ===\n");
        std::vector<double> pr_weak, pr_typ, pr_weak_norm, pr_typ_norm, reff_weak, reff_typ;
        double sum_f_len[20] = {0}; int cnt_len[20] = {0};
        for (int s = 0; s < 3; ++s) {
            Graph G = gen_er(N, c, 1, 60000 + s * 97);
            std::mt19937_64 rng(70000 + s * 53);
            std::uniform_real_distribution<double> U(0.0, TWO_PI);
            std::vector<double> x(N); for (int i = 0; i < N; ++i) x[i] = U(rng);
            fire_arc(G, x, theta);

            std::vector<int> deg(N, 0);
            std::vector<std::vector<int>> adj_act(N);
            std::vector<double> ef(G.edges.size(), 0.0);
            std::vector<char> is_act(G.edges.size(), 0);
            double fsum = 0; int Mact = 0;
            for (int e = 0; e < (int)G.edges.size(); ++e) {
                const auto& ed = G.edges[e];
                double ad = std::abs(wrap_signed(x[ed.u] - x[ed.v] - ed.w));
                if (ad < theta - 1e-10 * theta) {
                    is_act[e] = 1; ef[e] = theta - ad; fsum += ef[e]; Mact++;
                    deg[ed.u]++; deg[ed.v]++; adj_act[ed.u].push_back(e); adj_act[ed.v].push_back(e);
                }
            }
            double mf = fsum / Mact;
            // Giant component relabel
            std::vector<int> comp(N, -1); int giant = -1, maxv = 0;
            std::vector<std::vector<int>> cverts;
            for (int i = 0; i < N; ++i) if (deg[i] > 0 && comp[i] == -1) {
                int id = (int)cverts.size(); cverts.emplace_back();
                std::vector<int> st = {i}; comp[i] = id;
                while (!st.empty()) {
                    int u = st.back(); st.pop_back(); cverts[id].push_back(u);
                    for (int e : adj_act[u]) {
                        int v = (G.edges[e].u == u) ? G.edges[e].v : G.edges[e].u;
                        if (comp[v] == -1) { comp[v] = id; st.push_back(v); }
                    }
                }
                if ((int)cverts[id].size() > maxv) { maxv = (int)cverts[id].size(); giant = id; }
            }
            // Chain length vs force
            std::vector<char> vis_e(G.edges.size(), 0);
            for (int u = 0; u < N; ++u) if (deg[u] >= 3) {
                for (int e0 : adj_act[u]) if (!vis_e[e0]) {
                    int ce = e0, prev = u, len = 0; double fc = ef[e0] / mf;
                    while (true) {
                        vis_e[ce] = 1; len++;
                        int nxt = (G.edges[ce].u == prev) ? G.edges[ce].v : G.edges[ce].u;
                        if (deg[nxt] != 2) break;
                        int en = (adj_act[nxt][0] == ce) ? adj_act[nxt][1] : adj_act[nxt][0];
                        prev = nxt; ce = en;
                    }
                    int lb = std::min(len, 19);
                    sum_f_len[lb] += fc; cnt_len[lb]++;
                }
            }
            // Build giant component local graph
            int ng = (int)cverts[giant].size();
            std::vector<int> gid(N, -1);
            for (int i = 0; i < ng; ++i) gid[cverts[giant][i]] = i;
            std::vector<std::pair<int,int>> es;
            std::vector<double> efn;
            for (int e = 0; e < (int)G.edges.size(); ++e) if (is_act[e] && comp[G.edges[e].u] == giant) {
                es.push_back({gid[G.edges[e].u], gid[G.edges[e].v]});
                efn.push_back(ef[e] / mf);
            }
            // Test up to 25 weak (f<0.1) and 25 typical (0.5<f<2.0) edges
            int nw = 0, nt = 0;
            std::vector<double> b(ng), dx;
            for (int ei = 0; ei < (int)es.size(); ++ei) {
                bool is_w = (efn[ei] < 0.1) && (nw < 25);
                bool is_t = (efn[ei] > 0.5 && efn[ei] < 2.0) && (nt < 25);
                if (!is_w && !is_t) continue;
                std::fill(b.begin(), b.end(), 0.0);
                b[es[ei].first] = 1.0; b[es[ei].second] = -1.0;
                // Check R_eff first on full L
                solve_laplacian_cc(ng, es, -1, b, dx);
                double reff = dx[es[ei].first] - dx[es[ei].second];
                if (reff > 0.9999) {
                    // bridge in active component -> splitting disconnects! Skip.
                    continue;
                }
                // Opening displacement on L \ e
                solve_laplacian_cc(ng, es, ei, b, dx);
                double s2 = 0, s4 = 0;
                for (double v : dx) { s2 += v * v; s4 += v * v * v * v; }
                double pr = (s4 > 0) ? (s2 * s2 / s4) : 0.0;
                if (is_w) { pr_weak.push_back(pr); pr_weak_norm.push_back(pr / ng); reff_weak.push_back(reff); nw++; }
                else { pr_typ.push_back(pr); pr_typ_norm.push_back(pr / ng); reff_typ.push_back(reff); nt++; }
            }
        }
        auto avg = [](const std::vector<double>& v) {
            return v.empty() ? 0.0 : std::accumulate(v.begin(), v.end(), 0.0) / v.size();
        };
        auto med = [](std::vector<double> v) {
            if (v.empty()) return 0.0;
            std::sort(v.begin(), v.end());
            return v[v.size() / 2];
        };
        printf("  Weak (f<0.1, n=%zu): mean PR=%.1f med PR=%.1f mean PR/Nact=%.3f mean R_eff=%.3f\n",
               pr_weak.size(), avg(pr_weak), med(pr_weak), avg(pr_weak_norm), avg(reff_weak));
        printf("  Typ (0.5<f<2, n=%zu): mean PR=%.1f med PR=%.1f mean PR/Nact=%.3f mean R_eff=%.3f\n",
               pr_typ.size(), avg(pr_typ), med(pr_typ), avg(pr_typ_norm), avg(reff_typ));
        printf("  Mean f/mf by chain length L:\n");
        for (int L = 1; L <= 12; ++L) if (cnt_len[L] > 0)
            printf("    L=%2d: n=%4d <f/mf>=%.4f\n", L, cnt_len[L], sum_f_len[L] / cnt_len[L]);
    }
    return 0;
}
