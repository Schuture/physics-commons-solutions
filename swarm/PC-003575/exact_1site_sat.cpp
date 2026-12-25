#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <algorithm>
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

struct Event { double x; int dc; }; // +1 start forbidden, -1 end forbidden (actually slope/center)
// Exact 1-site piecewise-quadratic global minimizer on S^1!
// For each neighbor j with center c_j = wrap_pos(x_j + omega_{ij}), V_j(x) = 1/2 (th - d(x, c_j))_+^2
// is quadratic on (c_j - th, c_j) and on (c_j, c_j + th), with linear coeff switching at c_j - th, c_j, c_j + th!
static double exact_1site_min(const Graph& G, const std::vector<double>& x, int i, double th,
                              std::vector<double>& ev_pos, std::vector<double>& ev_da,
                              std::vector<double>& ev_db, std::vector<double>& ev_dc,
                              std::vector<int>& ord, double& out_x, double jitter, std::mt19937_64& rng) {
    // Represent active V(x) = 0.5 * a * x^2 + b * x + c on [0, TWO_PI)
    double a = 0.0, b = 0.0, c = 0.0;
    ev_pos.clear(); ev_da.clear(); ev_db.clear(); ev_dc.clear();
    auto add_seg = [&](double L, double R, double sa, double sb, double sc) {
        // adds 0.5*sa*x^2 + sb*x + sc on [L, R] (assuming 0 <= L < R <= TWO_PI)
        if (L == 0.0) { a += sa; b += sb; c += sc; }
        else { ev_pos.push_back(L); ev_da.push_back(sa); ev_db.push_back(sb); ev_dc.push_back(sc); }
        if (R < TWO_PI) { ev_pos.push_back(R); ev_da.push_back(-sa); ev_db.push_back(-sb); ev_dc.push_back(-sc); }
    };
    auto add_quad = [&](double L, double R, double center, double sign_side) {
        // V(x) = 0.5 * (th - sign_side*(x - center))^2 = 0.5*(x - (center + sign_side*th))^2
        double u = center + sign_side * th;
        double sa = 1.0, sb = -u, sc = 0.5 * u * u;
        if (R <= L) return;
        if (L < 0.0 && R > 0.0) {
            add_seg(L + TWO_PI, TWO_PI, 1.0, -(u + TWO_PI), 0.5 * (u + TWO_PI) * (u + TWO_PI));
            add_seg(0.0, R, sa, sb, sc);
        } else if (L < TWO_PI && R > TWO_PI) {
            add_seg(L, TWO_PI, sa, sb, sc);
            add_seg(0.0, R - TWO_PI, 1.0, -(u - TWO_PI), 0.5 * (u - TWO_PI) * (u - TWO_PI));
        } else if (R <= 0.0) {
            add_seg(L + TWO_PI, R + TWO_PI, 1.0, -(u + TWO_PI), 0.5 * (u + TWO_PI) * (u + TWO_PI));
        } else if (L >= TWO_PI) {
            add_seg(L - TWO_PI, R - TWO_PI, 1.0, -(u - TWO_PI), 0.5 * (u - TWO_PI) * (u - TWO_PI));
        } else {
            add_seg(L, R, sa, sb, sc);
        }
    };
    for (int ei : G.adj[i]) {
        const auto& ed = G.edges[ei];
        int j = (ed.u == i) ? ed.v : ed.u;
        double cj = (ed.u == i) ? wrap_pos(x[j] + ed.w) : wrap_pos(x[j] - ed.w);
        add_quad(cj - th, cj, cj, -1.0); // d = cj - x in (0, th) -> (th - (cj - x))^2 = (x - (cj - th))^2
        add_quad(cj, cj + th, cj, +1.0); // d = x - cj in (0, th) -> (th - (x - cj))^2 = (x - (cj + th))^2
    }
    int m = (int)ev_pos.size();
    ord.resize(m);
    for (int k = 0; k < m; ++k) ord[k] = k;
    std::sort(ord.begin(), ord.end(), [&](int p, int q) { return ev_pos[p] < ev_pos[q]; });

    double best_e = 1e30, best_x = x[i];
    std::uniform_real_distribution<double> U(0.0, 1.0);
    double cur = 0.0;
    int idx = 0;
    while (true) {
        double nxt = (idx < m) ? ev_pos[ord[idx]] : TWO_PI;
        if (nxt > cur) {
            auto check = [&](double xp) {
                double e = 0.5 * a * xp * xp + b * xp + c;
                if (e < 0.0) e = 0.0;
                if (e < best_e - 1e-14 || (std::abs(e - best_e) <= 1e-14 && U(rng) < 0.5)) {
                    best_e = e; best_x = xp;
                }
            };
            if (a == 0.0) {
                // exact zero-energy interval!
                if (best_e > 0.0 || U(rng) < 0.5) {
                    best_e = 0.0;
                    best_x = cur + U(rng) * (nxt - cur);
                }
            } else {
                check(cur); check(nxt);
                double xm = -b / a;
                if (xm > cur && xm < nxt) check(xm);
            }
        }
        if (idx >= m) break;
        while (idx < m && ev_pos[ord[idx]] == nxt) {
            int k = ord[idx++];
            a += ev_da[k]; b += ev_db[k]; c += ev_dc[k];
        }
        cur = nxt;
    }
    if (jitter > 0.0 && U(rng) < jitter) best_x = wrap_pos(best_x + (2.0 * U(rng) - 1.0) * 0.2 * th);
    out_x = best_x;
    return best_e;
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

// SA using exact 1-site global-minimum proposal + Metropolis acceptance!
static double sa_1site(const Graph& G, std::vector<double>& xbest, double th, int sweeps, int restarts, uint64_t seed) {
    int N = G.N;
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> U(0.0, 1.0);
    std::uniform_int_distribution<int> UI(0, N - 1);
    std::vector<double> ev_pos, ev_da, ev_db, ev_dc; std::vector<int> ord;
    double Ebest = 1e30;
    for (int r = 0; r < restarts; ++r) {
        std::vector<double> x(N);
        for (int i = 0; i < N; ++i) x[i] = U(rng) * TWO_PI;
        double E = total_E(G, x, th);
        double T_hi = 0.15 * th * th, T_lo = 1e-6 * th * th;
        for (int sw = 0; sw < sweeps; ++sw) {
            double frac = (double)sw / std::max(1, sweeps - 1);
            double T = T_hi * std::pow(T_lo / T_hi, frac);
            double invT = 1.0 / T;
            for (int k = 0; k < N; ++k) {
                int i = UI(rng);
                double x0 = x[i], e0 = local_E(G, x, i, x0, th);
                if (e0 == 0.0 && U(rng) < 0.7) continue;
                double x1 = 0.0;
                if (U(rng) < 0.5) {
                    // Exact 1-site global minimum (or random feasible point)!
                    exact_1site_min(G, x, i, th, ev_pos, ev_da, ev_db, ev_dc, ord, x1, 0.0, rng);
                } else {
                    x1 = U(rng) * TWO_PI;
                }
                double e1 = local_E(G, x, i, x1, th);
                double de = e1 - e0;
                if (de <= 0.0 || U(rng) < std::exp(-de * invT)) {
                    x[i] = x1; E += de;
                }
            }
            if ((sw & 31) == 31) {
                E = total_E(G, x, th);
                if (E < Ebest) { Ebest = E; xbest = x; }
                if (E < 1e-18 * th * th) break;
            }
        }
        double Ep = fire_p(G, x, th, 100000);
        if (Ep < Ebest) { Ebest = Ep; xbest = x; }
        if (Ebest < 1e-22 * th * th) return Ebest;
    }
    return Ebest;
}

static void save_raw(const char* fname, const std::vector<double>& v) {
    FILE* fp = fopen(fname, "w"); if (!fp) return;
    for (double x : v) fprintf(fp, "%.8e\n", x);
    fclose(fp);
}

int main(int argc, char** argv) {
    // exact_1site_sat N q c rshift nseed sweeps restarts [out_prefix]
    int N = atoi(argv[1]); double q = atof(argv[2]), c = atof(argv[3]);
    int rshift = atoi(argv[4]), nseed = atoi(argv[5]), sweeps = atoi(argv[6]), restarts = atoi(argv[7]);
    const char* outp = (argc > 8) ? argv[8] : nullptr;
    double th = TWO_PI / q;
    int nsat = 0; double sumE = 0, sumNa = 0, sumdz = 0;
    std::vector<double> f_ch, g_act;
    for (int s = 0; s < nseed; ++s) {
        Graph G = gen_er(N, c, rshift, 700000ULL + s * 10009ULL);
        std::vector<double> x;
        double E = sa_1site(G, x, th, sweeps, restarts, 900000ULL + s * 9973ULL);
        if (E < 1e-22 * th * th) { nsat++; continue; }
        sumE += E / (N * th * th);
        std::vector<int> deg(N, 0); std::vector<std::vector<int>> adj_a(N);
        std::vector<double> ef(G.edges.size(), 0.0); std::vector<char> isa(G.edges.size(), 0);
        int Ma = 0; double fsum = 0;
        for (int e = 0; e < (int)G.edges.size(); ++e) {
            const auto& ed = G.edges[e];
            double ad = std::abs(wrap_signed(x[ed.u] - x[ed.v] - ed.w));
            if (ad < th - 1e-10 * th) { isa[e] = 1; ef[e] = th - ad; fsum += ef[e]; Ma++; deg[ed.u]++; deg[ed.v]++; adj_a[ed.u].push_back(e); adj_a[ed.v].push_back(e); }
        }
        int Na = 0; for (int i = 0; i < N; ++i) if (deg[i] > 0) Na++;
        sumNa += (double)Na / N; if (Na) sumdz += 2.0 * Ma / Na - 2.0;
        double mf = Ma ? fsum / Ma : 1.0;
        for (int e = 0; e < (int)G.edges.size(); ++e) {
            const auto& ed = G.edges[e];
            if (!isa[e] && deg[ed.u] > 0 && deg[ed.v] > 0)
                g_act.push_back(std::max(0.0, std::abs(wrap_signed(x[ed.u] - x[ed.v] - ed.w)) - th) / th);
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
    int nu = nseed - nsat;
    double fc01 = 0, ga01 = 0, fc03 = 0, ga03 = 0;
    for (double v : f_ch) { if (v <= 0.1) fc01++; if (v <= 0.3) fc03++; }
    for (double v : g_act) { if (v <= 0.1) ga01++; if (v <= 0.3) ga03++; }
    if (!f_ch.empty()) { fc01 /= f_ch.size(); fc03 /= f_ch.size(); }
    if (!g_act.empty()) { ga01 /= g_act.size(); ga03 /= g_act.size(); }
    printf("1SITE N=%d q=%.1f c=%.2f r=%d P_sat=%.3f(%d/%d) E/(Nth^2)=%.3e Na/N=%.4f dz=%.4f Fc(.1)=%.3f(.3)=%.3f Ga(.1)=%.4f(.3)=%.4f (nFc=%zu nGa=%zu)\n",
           N, q, c, rshift, (double)nsat / nseed, nsat, nseed, nu ? sumE / nu : 0.0,
           nu ? sumNa / nu : 0.0, nu ? sumdz / nu : 0.0, fc01, fc03, ga01, ga03, f_ch.size(), g_act.size());
    if (outp) {
        char buf[256];
        snprintf(buf, sizeof(buf), "%s_F_chain.txt", outp); save_raw(buf, f_ch);
        snprintf(buf, sizeof(buf), "%s_G_actv.txt", outp); save_raw(buf, g_act);
    }
    fflush(stdout);
    return 0;
}
