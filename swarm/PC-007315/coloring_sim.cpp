// Equilibrium two-time correlation simulator for q-coloring / AF Potts on sparse ER graphs G(N, c/N)
// H(sigma) = sum_{(i,j) in E} delta_{sigma_i, sigma_j}
// Initial state: exact quiet-planted equilibrium sample in contiguous regime (c < c_K at T=0, T > T_K at T>0).
//
// S_q-invariant collective observables:
//   Q_M  = (q^2 * sum_{a,b} q_{ab}^2 - 1) / (q - 1)  (partition overlap)
//   Q_2  = baseline-shifted distance-2 same-color pair correlation (f_2/q baseline; see solution.md Sec. 1.3)
//   Q_3  = baseline-shifted distance-3 same-color pair correlation (f_3/q baseline; see solution.md Sec. 1.3)
//   C_e  = connected normalized edge-energy autocorrelation (for T > 0)
//   Q_s  = single-vertex overlap (NOT S_q-invariant; reference only)
//
// Algorithms (all exact detailed balance w.r.t. exp(-beta H); verified to ~1e-16 in verify_balance.py):
//   glauber      : single-vertex heat-bath
//   edge_hb      : exact q^2-state joint heat-bath on both endpoints of a random edge
//   kempe_small  : single-vertex glauber + 20 attempts of WSK 1-cluster flip rejected if |C| > Kmax
//   kempe        : single-vertex glauber + param unrestricted WSK/Kempe 1-cluster flips per sweep

#include <bits/stdc++.h>
using namespace std;

struct RNG {
    uint64_t s;
    explicit RNG(uint64_t seed) : s(seed ? seed : 88172645463325252ULL) {}
    inline uint64_t next() { uint64_t x = s; x ^= x<<13; x ^= x>>7; x ^= x<<17; return s = x; }
    inline double uniform() { return (next() >> 11) * (1.0 / 9007199254740992.0); }
    inline int randint(int n) { return (int)(((__uint128_t)next() * n) >> 64); }
    inline int poisson(double lam) {
        if (lam <= 0.0) return 0;
        static thread_local std::mt19937_64 gen(987654321ULL);
        gen.seed(next());
        std::poisson_distribution<int> d(lam);
        return d(gen);
    }
};

struct Graph {
    int N, M, q;
    vector<pair<int,int>> edges;
    vector<vector<int>> adj;
    vector<pair<int,int>> d2pairs, d3pairs;

    void plant_er(int N_, int q_, double c, double T, RNG &rng, vector<int> &sig) {
        N = N_; q = q_;
        double w = (T <= 0.0) ? 0.0 : exp(-1.0 / T);
        sig.resize(N);
        vector<vector<int>> byc(q);
        for (int i = 0; i < N; ++i) { sig[i] = rng.randint(q); byc[sig[i]].push_back(i); }
        edges.clear(); adj.assign(N, {});
        double m_tot = 0.5 * c * N, f_same = w / (q - 1.0 + w);
        int M_same = rng.poisson(m_tot * f_same);
        int M_diff = rng.poisson(m_tot * (1.0 - f_same));
        unordered_set<uint64_t> seen;
        seen.reserve((M_same + M_diff) * 2 + 16);
        auto add_edge = [&](int u, int v) {
            if (u == v) return false;
            if (u > v) swap(u, v);
            uint64_t key = ((uint64_t)u << 32) | (uint32_t)v;
            if (!seen.insert(key).second) return false;
            edges.push_back({u, v}); adj[u].push_back(v); adj[v].push_back(u); return true;
        };
        int added = 0;
        while (added < M_same) {
            int col = rng.randint(q); auto &v = byc[col];
            if (v.size() < 2) continue;
            if (add_edge(v[rng.randint((int)v.size())], v[rng.randint((int)v.size())])) added++;
        }
        added = 0;
        while (added < M_diff) {
            int c1 = rng.randint(q), c2 = rng.randint(q - 1); if (c2 >= c1) c2++;
            if (byc[c1].empty() || byc[c2].empty()) continue;
            if (add_edge(byc[c1][rng.randint((int)byc[c1].size())], byc[c2][rng.randint((int)byc[c2].size())])) added++;
        }
        M = (int)edges.size();
        d2pairs.clear(); d3pairs.clear();
        int target = min(4 * N, 16000);
        for (int t = 0; t < target; ++t) {
            int k = rng.randint(N), dk = (int)adj[k].size();
            if (dk < 2) continue;
            int a = rng.randint(dk), b = rng.randint(dk - 1); if (b >= a) b++;
            int u = adj[k][a], v = adj[k][b];
            d2pairs.push_back({u, v});
            if (adj[v].size() >= 2) {
                int w2 = adj[v][rng.randint((int)adj[v].size())];
                if (w2 != k && w2 != u) d3pairs.push_back({u, w2});
            }
        }
    }
};

vector<long long> make_times(long long tmax, int per_decade = 12) {
    vector<long long> ts; ts.push_back(0);
    double t = 1.0, fac = pow(10.0, 1.0 / per_decade);
    while (t <= tmax + 0.5) { long long ti = llround(t); if (ti > ts.back()) ts.push_back(ti); t *= fac; }
    if (ts.back() < tmax) ts.push_back(tmax);
    return ts;
}

int main(int argc, char **argv) {
    if (argc < 8) {
        cerr << "Usage: " << argv[0] << " N q c T n_inst tmax algo param [seed=501] [dump_file]\n";
        return 1;
    }
    int N = atoi(argv[1]), q = atoi(argv[2]);
    double c = atof(argv[3]), T = atof(argv[4]);
    int n_inst = atoi(argv[5]); long long tmax = atoll(argv[6]);
    string algo = argv[7]; double param = (argc > 8) ? atof(argv[8]) : 1.0;
    uint64_t base_seed = (argc > 9) ? strtoull(argv[9], nullptr, 10) : 501ULL;
    string dump_path = (argc > 10) ? argv[10] : "";

    double w = (T <= 0.0) ? 0.0 : exp(-1.0 / T);
    double p_bond = 1.0 - w;
    double p_same_eq = w / (q - 1.0 + w);
    auto times = make_times(tmax, 12);
    int nt = (int)times.size();
    vector<double> accQM(nt,0), accQM2(nt,0), accQ2(nt,0), accQ22(nt,0), accQ3(nt,0), accQ32(nt,0);
    vector<double> accQs(nt,0), accCe(nt,0), accE(nt,0), accCl(nt,0);
    double sumE0 = 0, sumD2_0 = 0, sumD3_0 = 0;

    ofstream dump;
    if (!dump_path.empty()) {
        dump.open(dump_path);
        dump << "# N=" << N << " q=" << q << " c=" << c << " T=" << T << " algo=" << algo
             << " param=" << param << " n_inst=" << n_inst << " seed=" << base_seed << "\n";
        dump << "# inst t Q_M Q_2 Q_3 Q_s C_e E cl_work\n";
    }

    for (int inst = 0; inst < n_inst; ++inst) {
        RNG rng(base_seed + inst * 1000003ULL);
        Graph g; vector<int> sig;
        g.plant_er(N, q, c, T, rng, sig);
        vector<int> sig0 = sig;
        vector<uint8_t> e0(g.M); int E0 = 0;
        for (int e = 0; e < g.M; ++e) { e0[e] = (sig0[g.edges[e].first]==sig0[g.edges[e].second])?1:0; E0 += e0[e]; }
        int nd2 = (int)g.d2pairs.size(), nd3 = (int)g.d3pairs.size();
        vector<uint8_t> d20(nd2), d30(nd3); int s20 = 0, s30 = 0;
        for (int k = 0; k < nd2; ++k) { d20[k] = (sig0[g.d2pairs[k].first]==sig0[g.d2pairs[k].second])?1:0; s20 += d20[k]; }
        for (int k = 0; k < nd3; ++k) { d30[k] = (sig0[g.d3pairs[k].first]==sig0[g.d3pairs[k].second])?1:0; s30 += d30[k]; }
        sumE0 += (double)E0 / g.M;
        double f20 = (nd2>0)?(double)s20/nd2:0.0, f30 = (nd3>0)?(double)s30/nd3:0.0;
        sumD2_0 += f20; sumD3_0 += f30;

        auto glauber_step = [&](int i) {
            int cnt[8] = {0};
            for (int nb : g.adj[i]) cnt[sig[nb]]++;
            double wt[8], Z = 0;
            if (T <= 0.0) { for (int col = 0; col < q; ++col) { wt[col] = (cnt[col]==0)?1.0:0.0; Z += wt[col]; } }
            else {
                int mn = cnt[0]; for (int col = 1; col < q; ++col) mn = min(mn, cnt[col]);
                for (int col = 0; col < q; ++col) { wt[col] = pow(w, cnt[col]-mn); Z += wt[col]; }
            }
            double r = rng.uniform() * Z, cs = 0; int nc = q - 1;
            for (int col = 0; col < q; ++col) { cs += wt[col]; if (r < cs) { nc = col; break; } }
            sig[i] = nc;
        };

        auto edge_hb_step = [&](int eidx) {
            int u = g.edges[eidx].first, v = g.edges[eidx].second;
            int cu[8] = {0}, cv[8] = {0};
            for (int nb : g.adj[u]) if (nb != v) cu[sig[nb]]++;
            for (int nb : g.adj[v]) if (nb != u) cv[sig[nb]]++;
            double wt[64], Z = 0; int ns = q * q, minE = 1000000, ev[64];
            for (int a = 0; a < q; ++a) for (int b = 0; b < q; ++b) {
                int en = cu[a] + cv[b] + (a == b ? 1 : 0);
                ev[a*q + b] = en; if (en < minE) minE = en;
            }
            for (int s = 0; s < ns; ++s) {
                wt[s] = (T <= 0.0) ? ((ev[s]==0)?1.0:0.0) : pow(w, ev[s] - minE);
                Z += wt[s];
            }
            double r = rng.uniform() * Z, cs = 0; int dest = ns - 1;
            for (int s = 0; s < ns; ++s) { cs += wt[s]; if (r < cs) { dest = s; break; } }
            sig[u] = dest / q; sig[v] = dest % q;
        };

        vector<int> vis(N, 0), stk; stk.reserve(N); int stamp = 0; double cl_work = 0;
        auto kempe_try = [&](int Kmax) {
            int i = rng.randint(N), a = sig[i];
            int b = rng.randint(q - 1); if (b >= a) b++;
            stamp++; stk.clear(); stk.push_back(i); vis[i] = stamp; bool big = false;
            for (size_t h = 0; h < stk.size(); ++h) {
                int u = stk[h], tc = (sig[u] == a) ? b : a;
                for (int v : g.adj[u]) {
                    if (vis[v] != stamp && sig[v] == tc) {
                        if (p_bond >= 1.0 || rng.uniform() < p_bond) {
                            vis[v] = stamp; stk.push_back(v);
                            if (Kmax > 0 && (int)stk.size() > Kmax) { big = true; break; }
                        }
                    }
                }
                if (big) break;
            }
            if (!big) { for (int u : stk) sig[u] = (sig[u] == a) ? b : a; cl_work += stk.size(); }
        };

        auto record = [&](int idx) {
            int qmat[8][8] = {{0}}; long sq = 0;
            for (int i = 0; i < N; ++i) { if (sig[i]==sig0[i]) sq++; qmat[sig0[i]][sig[i]]++; }
            double q2 = 0;
            for (int a = 0; a < q; ++a) for (int b = 0; b < q; ++b) { double x = (double)qmat[a][b]/N; q2 += x*x; }
            double Qs = (q * (double)sq / N - 1.0) / (q - 1.0);
            double QM = (q * q * q2 - 1.0) / (q - 1.0);
            long sEe = 0, sEc = 0;
            for (int e = 0; e < g.M; ++e) { int cur = (sig[g.edges[e].first]==sig[g.edges[e].second])?1:0; sEc += cur; sEe += cur*e0[e]; }
            double Ce = (p_same_eq > 0) ? ((double)sEe/g.M - p_same_eq*p_same_eq)/(p_same_eq*(1.0-p_same_eq)) : 0.0;
            long sd2 = 0, sd3 = 0;
            for (int k = 0; k < nd2; ++k) if (d20[k] && sig[g.d2pairs[k].first]==sig[g.d2pairs[k].second]) sd2++;
            for (int k = 0; k < nd3; ++k) if (d30[k] && sig[g.d3pairs[k].first]==sig[g.d3pairs[k].second]) sd3++;
            double Q2 = (f20 > 0) ? ((double)sd2/nd2 - f20/q) / (f20*(1.0 - 1.0/q)) : 0.0;
            double Q3 = (f30 > 0) ? ((double)sd3/nd3 - f30/q) / (f30*(1.0 - 1.0/q)) : 0.0;
            accQM[idx]+=QM; accQM2[idx]+=QM*QM; accQ2[idx]+=Q2; accQ22[idx]+=Q2*Q2;
            accQ3[idx]+=Q3; accQ32[idx]+=Q3*Q3; accQs[idx]+=Qs; accCe[idx]+=Ce;
            accE[idx]+=(double)sEc/g.M; accCl[idx]+=cl_work/N;
            if (dump.is_open()) {
                dump << inst << " " << times[idx] << " " << fixed << setprecision(6)
                     << QM << " " << Q2 << " " << Q3 << " " << Qs << " " << Ce << " "
                     << (double)sEc/g.M << " " << cl_work/N << "\n";
            }
        };

        int ti = 0;
        while (ti < nt && times[ti] == 0) { record(ti); ti++; }
        for (long long sw = 1; sw <= tmax; ++sw) {
            if (algo == "glauber") {
                for (int k = 0; k < N; ++k) glauber_step(rng.randint(N));
            } else if (algo == "edge_hb") {
                for (int k = 0; k < N; ++k) edge_hb_step(rng.randint(g.M));
            } else if (algo == "kempe") {
                for (int k = 0; k < N; ++k) glauber_step(rng.randint(N));
                int nc = (param >= 1.0) ? (int)round(param) : (rng.uniform()<param?1:0);
                for (int r = 0; r < nc; ++r) kempe_try(0);
            } else if (algo == "kempe_small") {
                int Kmax = (int)round(param);
                for (int k = 0; k < N; ++k) glauber_step(rng.randint(N));
                for (int r = 0; r < 20; ++r) kempe_try(Kmax);
            } else {
                cerr << "Unknown algo: " << algo << "\n"; return 2;
            }
            while (ti < nt && times[ti] == sw) { record(ti); ti++; }
        }
    }

    cout << "# algo=" << algo << " param=" << param << " N=" << N << " q=" << q << " c=" << c << " T=" << T
         << " n_inst=" << n_inst << " p_same_eq=" << p_same_eq << " mE0=" << sumE0/n_inst
         << " f20=" << sumD2_0/n_inst << " f30=" << sumD3_0/n_inst << "\n";
    cout << "# t Q_M QM_se Q_2 Q2_se Q_3 Q3_se Q_s C_e E cl_work\n";
    for (int i = 0; i < nt; ++i) {
        double QM=accQM[i]/n_inst, Q2=accQ2[i]/n_inst, Q3=accQ3[i]/n_inst;
        double QMs=sqrt(max(0.0,accQM2[i]/n_inst-QM*QM)/n_inst);
        double Q2s=sqrt(max(0.0,accQ22[i]/n_inst-Q2*Q2)/n_inst);
        double Q3s=sqrt(max(0.0,accQ32[i]/n_inst-Q3*Q3)/n_inst);
        cout << times[i] << " " << fixed << setprecision(6)
             << QM << " " << QMs << " " << Q2 << " " << Q2s << " " << Q3 << " " << Q3s << " "
             << accQs[i]/n_inst << " " << accCe[i]/n_inst << " " << accE[i]/n_inst << " " << accCl[i]/n_inst << "\n";
    }
    return 0;
}
