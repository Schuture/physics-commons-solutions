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

struct Edge { int u, v; };
struct Graph {
    int N;
    std::vector<Edge> edges;
    std::vector<std::vector<int>> adj;
};

static Graph gen_er(int N, double c, uint64_t seed) {
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> U(0.0, 1.0);
    double p = std::min(1.0, c / N), log1mp = std::log(1.0 - p);
    Graph G; G.N = N;
    int v = 1, w = -1;
    while (v < N) {
        double r = std::min(U(rng), 0.9999999999999999);
        w = w + 1 + (int)std::floor(std::log(1.0 - r) / log1mp);
        while (w >= v && v < N) { w -= v; v++; }
        if (v < N) G.edges.push_back({w, v});
    }
    G.adj.assign(N, {});
    for (int e = 0; e < (int)G.edges.size(); ++e) {
        G.adj[G.edges[e].u].push_back(e); G.adj[G.edges[e].v].push_back(e);
    }
    return G;
}

static double fire_h(const Graph& G, std::vector<double>& x, double th, int max_it = 200000, double* out_gm = nullptr) {
    int N = G.N, M = (int)G.edges.size();
    std::vector<double> v(N, 0.0), g(N, 0.0);
    auto eval = [&]() -> double {
        double E = 0.0; std::fill(g.begin(), g.end(), 0.0);
        for (int e = 0; e < M; ++e) {
            const auto& ed = G.edges[e];
            double d = wrap_signed(x[ed.u] - x[ed.v]);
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

// High-accuracy discrete q-coloring SA (using WalkSAT/Metropolis hybrid!)
static int potts_min(const Graph& G, std::vector<int>& col, int q, int sweeps, uint64_t seed) {
    int N = G.N;
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> U(0.0, 1.0);
    std::uniform_int_distribution<int> UI(0, N - 1), UC(0, q - 1);
    col.resize(N);
    for (int i = 0; i < N; ++i) col[i] = UC(rng);
    int bad = 0;
    for (const auto& ed : G.edges) if (col[ed.u] == col[ed.v]) bad++;
    int best_bad = bad; auto best_col = col;
    for (int sw = 0; sw < sweeps; ++sw) {
        double frac = (double)sw / std::max(1, sweeps - 1);
        double T = 1.0 * std::pow(0.03 / 1.0, frac);
        for (int k = 0; k < N; ++k) {
            int i = UI(rng);
            int c0 = col[i], c1 = UC(rng);
            if (c1 == c0) continue;
            int e0 = 0, e1 = 0;
            for (int ei : G.adj[i]) {
                const auto& ed = G.edges[ei];
                int j = (ed.u == i) ? ed.v : ed.u;
                if (col[j] == c0) e0++;
                else if (col[j] == c1) e1++;
            }
            int de = e1 - e0;
            if (de <= 0 || U(rng) < std::exp(-de / T)) {
                col[i] = c1; bad += de;
                if (bad < best_bad) { best_bad = bad; best_col = col; if (bad == 0) return 0; }
            }
        }
    }
    col = best_col;
    return best_bad;
}

static void save_bin_cdfs(const char* fname, std::vector<double>& vals, int nbins, double xmin, double xmax) {
    FILE* fp = fopen(fname, "w"); if (!fp) return;
    if (vals.empty()) { fclose(fp); return; }
    std::sort(vals.begin(), vals.end());
    double lmin = std::log10(xmin), lmax = std::log10(xmax);
    fprintf(fp, "# x cdf pdf_approx count N_total=%zu\n", vals.size());
    size_t prev = 0;
    for (int b = 0; b <= nbins; ++b) {
        double x = std::pow(10.0, lmin + (lmax - lmin) * b / nbins);
        size_t idx = std::upper_bound(vals.begin(), vals.end(), x) - vals.begin();
        double cdf = (double)idx / vals.size();
        double pdf = (b > 0) ? (double)(idx - prev) / (vals.size() * (x - std::pow(10.0, lmin + (lmax - lmin) * (b - 1) / nbins))) : 0.0;
        fprintf(fp, "%.8e %.8e %.8e %zu\n", x, cdf, pdf, idx - prev);
        prev = idx;
    }
    fclose(fp);
}

static void save_raw(const char* fname, const std::vector<double>& v) {
    FILE* fp = fopen(fname, "w"); if (!fp) return;
    for (double x : v) fprintf(fp, "%.8e\n", x);
    fclose(fp);
}

int main(int argc, char** argv) {
    // modelH_exact N q_potts q_cont c nseed sweeps restarts [out_prefix] [dump_raw]
    // q_potts: discrete color count used to seed crystal branch (e.g. 3 for q_cont=3 or 3.5; 4 for q_cont=4)
    int N = atoi(argv[1]);
    int q_p = atoi(argv[2]);
    double q_c = atof(argv[3]);
    double c = atof(argv[4]);
    int nseed = atoi(argv[5]);
    int sweeps = atoi(argv[6]);
    int restarts = atoi(argv[7]);
    const char* outp = (argc > 8) ? argv[8] : nullptr;
    int dump_raw = (argc > 9) ? atoi(argv[9]) : 0;
    double th = TWO_PI / q_c;

    std::vector<double> f_all, f_chain, f_z33, g_actv, g_all;
    int n_sat_disc = 0, n_sat_cont = 0, n_unsat = 0;
    double tot_bad = 0, tot_E = 0, tot_mf = 0, tot_psi = 0, max_gm = 0;
    long long tot_Na = 0, tot_Ma = 0, tot_z2 = 0, tot_z1 = 0;

    for (int s = 0; s < nseed; ++s) {
        Graph G = gen_er(N, c, 314159ULL + s * 10009ULL);
        int best_bad = 1 << 30;
        std::vector<int> best_col;
        for (int r = 0; r < restarts; ++r) {
            std::vector<int> col;
            int b = potts_min(G, col, q_p, sweeps, 888888ULL + s * 9973ULL + r * 313ULL);
            if (b < best_bad) { best_bad = b; best_col = col; }
            if (b == 0) break;
        }
        if (best_bad == 0) n_sat_disc++;
        tot_bad += (double)best_bad / N;

        std::mt19937_64 rng(444444ULL + s * 173ULL);
        std::uniform_real_distribution<double> U(-1e-6, 1e-6);
        std::vector<double> x(N);
        for (int i = 0; i < N; ++i) x[i] = wrap_pos((TWO_PI * best_col[i]) / q_p + U(rng));
        double gm = 0.0;
        double E = fire_h(G, x, th, 200000, &gm);
        max_gm = std::max(max_gm, gm);
        if (E < 1e-22 * th * th) { n_sat_cont++; continue; }
        n_unsat++;
        tot_E += E / (N * th * th);

        double cr = 0, ci = 0;
        for (int i = 0; i < N; ++i) { cr += std::cos(q_p * x[i]); ci += std::sin(q_p * x[i]); }
        tot_psi += std::hypot(cr, ci) / N;

        double f_thr = std::max(1e-10 * th, 100.0 * gm * th);
        std::vector<int> deg(N, 0);
        std::vector<std::vector<int>> adj_a(N);
        std::vector<double> ef(G.edges.size(), 0.0);
        std::vector<char> isa(G.edges.size(), 0);
        int Ma = 0; double fsum = 0.0;
        for (int e = 0; e < (int)G.edges.size(); ++e) {
            const auto& ed = G.edges[e];
            double ad = std::abs(wrap_signed(x[ed.u] - x[ed.v]));
            if (ad < th - f_thr) {
                isa[e] = 1; ef[e] = th - ad; fsum += ef[e]; Ma++;
                deg[ed.u]++; deg[ed.v]++; adj_a[ed.u].push_back(e); adj_a[ed.v].push_back(e);
            }
        }
        int Na = 0, nz2 = 0, nz1 = 0;
        for (int i = 0; i < N; ++i) if (deg[i] > 0) { Na++; if (deg[i] == 2) nz2++; if (deg[i] == 1) nz1++; }
        tot_Na += Na; tot_Ma += Ma; tot_z2 += nz2; tot_z1 += nz1;
        double mf = Ma ? fsum / Ma : 1.0;
        tot_mf += mf / th;

        for (int e = 0; e < (int)G.edges.size(); ++e) {
            const auto& ed = G.edges[e];
            if (isa[e]) {
                double fn = ef[e] / mf;
                f_all.push_back(fn);
                if (deg[ed.u] >= 3 && deg[ed.v] >= 3) f_z33.push_back(fn);
            } else {
                double h = std::max(0.0, std::abs(wrap_signed(x[ed.u] - x[ed.v])) - th) / th;
                g_all.push_back(h);
                if (deg[ed.u] > 0 && deg[ed.v] > 0) g_actv.push_back(h);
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
    printf("ModelH N=%d q_p=%d q_c=%.2f c=%.3f Psat_d=%.3f Psat_c=%.3f bad/N=%.4f gm=%.2e E/(Nth^2)=%.4e mf/th=%.4e Na/N=%.4f z=%.4f z1=%lld psi=%.3f\n",
           N, q_p, q_c, c, (double)n_sat_disc / nseed, (double)n_sat_cont / nseed, tot_bad / nseed, max_gm,
           n_unsat ? tot_E / n_unsat : 0.0, n_unsat ? tot_mf / n_unsat : 0.0,
           n_unsat ? (double)tot_Na / (n_unsat * N) : 0.0,
           tot_Na ? 2.0 * tot_Ma / tot_Na : 0.0, tot_z1, n_unsat ? tot_psi / n_unsat : 0.0);
    std::vector<double> qs = {3e-4, 1e-3, 3e-3, 1e-2, 3e-2, 1e-1, 3e-1};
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
    pr("F_all  ", f_all);
    pr("F_chain", f_chain);
    pr("G_actv ", g_actv);
    pr("G_all  ", g_all);
    if (outp) {
        char buf[256];
        snprintf(buf, sizeof(buf), "%s_F_all.dat", outp); save_bin_cdfs(buf, f_all, 40, 1e-5, 5.0);
        snprintf(buf, sizeof(buf), "%s_F_chain.dat", outp); save_bin_cdfs(buf, f_chain, 40, 1e-5, 5.0);
        snprintf(buf, sizeof(buf), "%s_G_actv.dat", outp); save_bin_cdfs(buf, g_actv, 40, 1e-5, 1.0);
        snprintf(buf, sizeof(buf), "%s_G_all.dat", outp); save_bin_cdfs(buf, g_all, 40, 1e-5, 1.0);
        if (dump_raw) {
            snprintf(buf, sizeof(buf), "%s_F_chain.txt", outp); save_raw(buf, f_chain);
            snprintf(buf, sizeof(buf), "%s_F_z33.txt", outp); save_raw(buf, f_z33);
            snprintf(buf, sizeof(buf), "%s_G_actv.txt", outp); save_raw(buf, g_actv);
        }
    }
    return 0;
}
