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

static double fire_p(const Graph& G, std::vector<double>& x, double th, int max_it = 150000, double* out_gm = nullptr) {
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

static void solve_lap(int n, const std::vector<std::pair<int,int>>& es, int skip_e,
                      const std::vector<double>& b, std::vector<double>& dx) {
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
            double d = p[u] - p[v]; Ap[u] += d; Ap[v] -= d;
        }
        double pAp = 0.0;
        for (int i = 0; i < n; ++i) pAp += p[i] * Ap[i];
        if (pAp <= 1e-30) break;
        double a = rz / pAp, r2 = 0.0;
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

static void save_raw(const char* fname, const std::vector<double>& v) {
    FILE* fp = fopen(fname, "w"); if (!fp) return;
    for (double x : v) fprintf(fp, "%.8e\n", x);
    fclose(fp);
}

int main(int argc, char** argv) {
    // mode: fss | pr | theta | raw
    std::string mode = argv[1];
    if (mode == "fss") {
        // fss q c rshift nseed N1 N2 ...
        double q = atof(argv[2]), c = atof(argv[3]);
        int rshift = atoi(argv[4]), nseed = atoi(argv[5]);
        double th = TWO_PI / q;
        for (int a = 6; a < argc; ++a) {
            int N = atoi(argv[a]);
            int n_unsat = 0;
            std::vector<double> e_list, na_list, dz_list, mf_list, gv_list;
            for (int s = 0; s < nseed; ++s) {
                Graph G = gen_er(N, c, rshift, 1000000ULL + N * 37ULL + s * 10007ULL);
                std::mt19937_64 rng(2000000ULL + N * 19ULL + s * 9973ULL);
                std::uniform_real_distribution<double> U(0.0, TWO_PI);
                std::vector<double> x(N); for (int i = 0; i < N; ++i) x[i] = U(rng);
                double gm = 0;
                double E = fire_p(G, x, th, 150000, &gm);
                if (E < 1e-22 * th * th) {
                    e_list.push_back(0); na_list.push_back(0); continue;
                }
                double f_thr = std::max(1e-10 * th, 100.0 * gm * th);
                std::vector<int> deg(N, 0);
                std::vector<std::vector<int>> adj_a(N);
                int Ma = 0; double fsum = 0;
                for (int e = 0; e < (int)G.edges.size(); ++e) {
                    const auto& ed = G.edges[e];
                    double ad = std::abs(wrap_signed(x[ed.u] - x[ed.v] - ed.w));
                    if (ad < th - f_thr) { deg[ed.u]++; deg[ed.v]++; adj_a[ed.u].push_back(e); adj_a[ed.v].push_back(e); Ma++; fsum += th - ad; }
                }
                if (Ma == 0) { e_list.push_back(0); na_list.push_back(0); continue; }
                n_unsat++;
                int Na = 0; for (int i = 0; i < N; ++i) if (deg[i] > 0) Na++;
                // giant comp
                std::vector<char> vis(N, 0); int gv = 0;
                for (int i = 0; i < N; ++i) if (deg[i] > 0 && !vis[i]) {
                    std::vector<int> st = {i}; vis[i] = 1; int cv = 0;
                    while (!st.empty()) {
                        int u = st.back(); st.pop_back(); cv++;
                        for (int e : adj_a[u]) {
                            int v = (G.edges[e].u == u) ? G.edges[e].v : G.edges[e].u;
                            if (!vis[v]) { vis[v] = 1; st.push_back(v); }
                        }
                    }
                    gv = std::max(gv, cv);
                }
                e_list.push_back(E / (N * th * th));
                na_list.push_back((double)Na / N);
                dz_list.push_back(2.0 * Ma / Na - 2.0);
                mf_list.push_back((fsum / Ma) / th);
                gv_list.push_back((double)gv / N);
            }
            auto stat = [](const std::vector<double>& v, double& m, double& se) {
                if (v.empty()) { m = se = 0; return; }
                m = std::accumulate(v.begin(), v.end(), 0.0) / v.size();
                if (v.size() < 2) { se = 0; return; }
                double s2 = 0; for (double x : v) s2 += (x - m) * (x - m);
                se = std::sqrt(s2 / (v.size() * (v.size() - 1)));
            };
            double me, see, mna, sena, mdz, sedz, mmf, semf, mgv, segv;
            stat(e_list, me, see); stat(na_list, mna, sena);
            stat(dz_list, mdz, sedz); stat(mf_list, mmf, semf); stat(gv_list, mgv, segv);
            printf("FSS q=%.2f c=%.4f r=%d N=%6d P_jam=%.3f(%d/%d) E/(Nth^2)=%.4e+/-%.1e Na/N=%.5f+/-%.5f gv/N=%.5f+/-%.5f dz=%.5f+/-%.5f mf/th=%.5f+/-%.5f\n",
                   q, c, rshift, N, (double)n_unsat / nseed, n_unsat, nseed, me, see, mna, sena, mgv, segv, mdz, sedz, mmf, semf);
            fflush(stdout);
        }
    } else if (mode == "pr") {
        // pr q c rshift nseed N1 N2 ...
        double q = atof(argv[2]), c = atof(argv[3]);
        int rshift = atoi(argv[4]), nseed = atoi(argv[5]);
        double th = TWO_PI / q;
        for (int a = 6; a < argc; ++a) {
            int N = atoi(argv[a]);
            std::vector<double> pr_w, pr_t, reff_w, reff_t, ng_list;
            for (int s = 0; s < nseed; ++s) {
                Graph G = gen_er(N, c, rshift, 3000000ULL + N * 13ULL + s * 10007ULL);
                std::mt19937_64 rng(4000000ULL + N * 29ULL + s * 9973ULL);
                std::uniform_real_distribution<double> U(0.0, TWO_PI);
                std::vector<double> x(N); for (int i = 0; i < N; ++i) x[i] = U(rng);
                double gm = 0; fire_p(G, x, th, 150000, &gm);
                double f_thr = std::max(1e-10 * th, 100.0 * gm * th);
                std::vector<int> deg(N, 0);
                std::vector<std::vector<int>> adj_a(N);
                std::vector<double> ef(G.edges.size(), 0.0);
                std::vector<char> isa(G.edges.size(), 0);
                double fsum = 0; int Ma = 0;
                for (int e = 0; e < (int)G.edges.size(); ++e) {
                    const auto& ed = G.edges[e];
                    double ad = std::abs(wrap_signed(x[ed.u] - x[ed.v] - ed.w));
                    if (ad < th - f_thr) { isa[e] = 1; ef[e] = th - ad; fsum += ef[e]; Ma++; deg[ed.u]++; deg[ed.v]++; adj_a[ed.u].push_back(e); adj_a[ed.v].push_back(e); }
                }
                if (Ma == 0) continue;
                double mf = fsum / Ma;
                std::vector<int> comp(N, -1); int giant = -1, maxv = 0;
                std::vector<std::vector<int>> cv;
                for (int i = 0; i < N; ++i) if (deg[i] > 0 && comp[i] == -1) {
                    int id = (int)cv.size(); cv.emplace_back();
                    std::vector<int> st = {i}; comp[i] = id;
                    while (!st.empty()) {
                        int u = st.back(); st.pop_back(); cv[id].push_back(u);
                        for (int e : adj_a[u]) {
                            int v = (G.edges[e].u == u) ? G.edges[e].v : G.edges[e].u;
                            if (comp[v] == -1) { comp[v] = id; st.push_back(v); }
                        }
                    }
                    if ((int)cv[id].size() > maxv) { maxv = (int)cv[id].size(); giant = id; }
                }
                int ng = maxv; ng_list.push_back(ng);
                std::vector<int> gid(N, -1);
                for (int i = 0; i < ng; ++i) gid[cv[giant][i]] = i;
                std::vector<std::pair<int,int>> es; std::vector<double> efn;
                for (int e = 0; e < (int)G.edges.size(); ++e) if (isa[e] && comp[G.edges[e].u] == giant) {
                    es.push_back({gid[G.edges[e].u], gid[G.edges[e].v]}); efn.push_back(ef[e] / mf);
                }
                int nw = 0, nt = 0; std::vector<double> b(ng), dx;
                for (int ei = 0; ei < (int)es.size(); ++ei) {
                    bool isw = (efn[ei] < 0.1) && (nw < 30);
                    bool ist = (efn[ei] > 0.5 && efn[ei] < 2.0) && (nt < 30);
                    if (!isw && !ist) continue;
                    std::fill(b.begin(), b.end(), 0.0); b[es[ei].first] = 1.0; b[es[ei].second] = -1.0;
                    solve_lap(ng, es, -1, b, dx);
                    double reff = dx[es[ei].first] - dx[es[ei].second];
                    if (reff > 0.9999) continue;
                    solve_lap(ng, es, ei, b, dx);
                    double s2 = 0, s4 = 0; for (double v : dx) { s2 += v * v; s4 += v * v * v * v; }
                    double pr = s2 * s2 / s4;
                    if (isw) { pr_w.push_back(pr); reff_w.push_back(reff); nw++; }
                    else { pr_t.push_back(pr); reff_t.push_back(reff); nt++; }
                }
            }
            auto stat = [](const std::vector<double>& v, double& m, double& se) {
                if (v.empty()) { m = se = 0; return; }
                m = std::accumulate(v.begin(), v.end(), 0.0) / v.size();
                if (v.size() < 2) { se = 0; return; }
                double s2 = 0; for (double x : v) s2 += (x - m) * (x - m);
                se = std::sqrt(s2 / (v.size() * (v.size() - 1)));
            };
            double mng, seng, mpw, sepw, mpt, sept, mrw, serw, mrt, sert;
            stat(ng_list, mng, seng); stat(pr_w, mpw, sepw); stat(pr_t, mpt, sept);
            stat(reff_w, mrw, serw); stat(reff_t, mrt, sert);
            printf("PR q=%.1f c=%.2f N=%5d <N_g>=%.1f | weak(n=%zu): PR=%.2f+/-%.2f R=%.4f+/-%.4f | typ(n=%zu): PR=%.2f+/-%.2f R=%.4f+/-%.4f\n",
                   q, c, N, mng, pr_w.size(), mpw, sepw, mrw, serw, pr_t.size(), mpt, sept, mrt, sert);
            fflush(stdout);
        }
    } else if (mode == "raw") {
        // raw N q c rshift nseed out_prefix
        int N = atoi(argv[2]); double q = atof(argv[3]), c = atof(argv[4]);
        int rshift = atoi(argv[5]), nseed = atoi(argv[6]); const char* outp = argv[7];
        double th = TWO_PI / q;
        std::vector<double> f_all, f_chain, f_z33, g_actv;
        for (int s = 0; s < nseed; ++s) {
            Graph G = gen_er(N, c, rshift, 5000000ULL + s * 10007ULL);
            std::mt19937_64 rng(6000000ULL + s * 9973ULL);
            std::uniform_real_distribution<double> U(0.0, TWO_PI);
            std::vector<double> x(N); for (int i = 0; i < N; ++i) x[i] = U(rng);
            double gm = 0; double E = fire_p(G, x, th, 150000, &gm);
            if (E < 1e-22 * th * th) continue;
            double f_thr = std::max(1e-10 * th, 100.0 * gm * th);
            std::vector<int> deg(N, 0);
            std::vector<std::vector<int>> adj_a(N);
            std::vector<double> ef(G.edges.size(), 0.0);
            std::vector<char> isa(G.edges.size(), 0);
            double fsum = 0; int Ma = 0;
            for (int e = 0; e < (int)G.edges.size(); ++e) {
                const auto& ed = G.edges[e];
                double ad = std::abs(wrap_signed(x[ed.u] - x[ed.v] - ed.w));
                if (ad < th - f_thr) { isa[e] = 1; ef[e] = th - ad; fsum += ef[e]; Ma++; deg[ed.u]++; deg[ed.v]++; adj_a[ed.u].push_back(e); adj_a[ed.v].push_back(e); }
            }
            if (Ma == 0) continue;
            double mf = fsum / Ma;
            for (int e = 0; e < (int)G.edges.size(); ++e) {
                const auto& ed = G.edges[e];
                if (isa[e]) {
                    double fn = ef[e] / mf;
                    f_all.push_back(fn);
                    if (deg[ed.u] >= 3 && deg[ed.v] >= 3) f_z33.push_back(fn);
                } else if (deg[ed.u] > 0 && deg[ed.v] > 0) {
                    g_actv.push_back(std::max(0.0, std::abs(wrap_signed(x[ed.u] - x[ed.v] - ed.w)) - th) / th);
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
                    f_chain.push_back(fc);
                }
            }
        }
        char buf[256];
        snprintf(buf, sizeof(buf), "%s_F_all.txt", outp); save_raw(buf, f_all);
        snprintf(buf, sizeof(buf), "%s_F_chain.txt", outp); save_raw(buf, f_chain);
        snprintf(buf, sizeof(buf), "%s_F_z33.txt", outp); save_raw(buf, f_z33);
        snprintf(buf, sizeof(buf), "%s_G_actv.txt", outp); save_raw(buf, g_actv);
        printf("RAW done: N=%d q=%.2f c=%.3f r=%d n_F=%zu n_Fc=%zu n_Fz33=%zu n_Ga=%zu\n",
               N, q, c, rshift, f_all.size(), f_chain.size(), f_z33.size(), g_actv.size());
    }
    return 0;
}
