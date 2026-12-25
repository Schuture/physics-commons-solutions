// Equilibrium two-time correlation simulator for random (3, l)-regular 3-XORSAT
// H(sigma) = sum_{a=1}^M (1 - J_a * s_{a0} s_{a1} s_{a2}) / 2  (# violated clauses)
// Initial state: exact Nishimori/quiet-planted equilibrium sample in contiguous regime (T > T_K).
//
// Algorithms (all strictly preserve Boltzmann distribution exp(-beta H); verified to ~1e-16 in verify_balance.py):
//   glauber      : single-spin heat-bath (reversible, reference)
//   clause2      : 2-spin clause-preserving Glauber flip (reversible)
//   clause3      : 3-spin full-clause Glauber flip (reversible)
//   block_cl     : 8-state exact joint heat-bath on one clause (reversible)
//   block_cl_ST  : 8-state non-reversible Suwa-Todo cyclic allocation on one clause (breaks DB, preserves Boltzmann)
//   block2cl     : 32-state exact joint heat-bath on two clauses sharing a vertex (reversible)
//   ichiki       : 2-copy non-reversible coupled Suwa-Todo 4-state vortex (breaks DB, preserves product Boltzmann)
//   sequential   : deterministic cyclic-order single-spin heat-bath (non-reversible)
//
// Outputs:
//   stdout: summary table with instance-level means and standard errors
//   optional --dump <file>: per-instance rows "inst t Q Cs Qd2 Ccl Cadj E" for exact bootstrap analysis

#include <bits/stdc++.h>
using namespace std;

struct RNG {
    uint64_t s;
    explicit RNG(uint64_t seed) : s(seed ? seed : 88172645463325252ULL) {}
    inline uint64_t next() {
        uint64_t x = s;
        x ^= x << 13; x ^= x >> 7; x ^= x << 17;
        return s = x;
    }
    inline double uniform() { return (next() >> 11) * (1.0 / 9007199254740992.0); }
    inline int randint(int n) { return (int)(((__uint128_t)next() * n) >> 64); }
};

struct Xorsat {
    int N, M, l;
    vector<array<int,3>> clauses;
    vector<int8_t> J;
    vector<vector<int>> var_cl;
    vector<pair<int,int>> d2pairs; // non-clause distance-2 pairs
    vector<pair<int,int>> adjcl;   // distinct clauses sharing a variable

    void build_regular(int N_, int l_, RNG &rng) {
        N = N_; l = l_; M = (N * l) / 3;
        assert((N * l) % 3 == 0);
        vector<int> stubs(N * l);
        for (int i = 0; i < N; ++i)
            for (int r = 0; r < l; ++r) stubs[i * l + r] = i;
        while (true) {
            for (int i = (int)stubs.size() - 1; i > 0; --i) swap(stubs[i], stubs[rng.randint(i + 1)]);
            bool ok = true;
            clauses.resize(M);
            for (int a = 0; a < M; ++a) {
                int u = stubs[3*a], v = stubs[3*a+1], w = stubs[3*a+2];
                if (u == v || u == w || v == w) {
                    bool fixed = false;
                    for (int t = 0; t < 300; ++t) {
                        int b = rng.randint(M); if (b == a) continue;
                        int k = rng.randint(3);
                        int x = stubs[3*b + k];
                        int nu = u, nv = v, nw = w;
                        int old = (u == v) ? v : w;
                        if (u == v) nv = x; else nw = x;
                        int bu = stubs[3*b], bv = stubs[3*b+1], bw = stubs[3*b+2];
                        if (k == 0) bu = old; else if (k == 1) bv = old; else bw = old;
                        if (nu != nv && nu != nw && nv != nw && bu != bv && bu != bw && bv != bw) {
                            stubs[3*a]=nu; stubs[3*a+1]=nv; stubs[3*a+2]=nw;
                            stubs[3*b]=bu; stubs[3*b+1]=bv; stubs[3*b+2]=bw;
                            u=nu; v=nv; w=nw; fixed=true; break;
                        }
                    }
                    if (!fixed) { ok = false; break; }
                }
                clauses[a] = {u, v, w};
            }
            if (ok) break;
        }
        var_cl.assign(N, {});
        for (int a = 0; a < M; ++a)
            for (int r = 0; r < 3; ++r)
                var_cl[clauses[a][r]].push_back(a);
        // Sample distance-2 non-clause pairs and adjacent clause pairs
        d2pairs.clear(); adjcl.clear();
        int target = min(4 * N, 16000);
        for (int t = 0; t < target; ++t) {
            int v = rng.randint(N), d = (int)var_cl[v].size();
            if (d < 2) continue;
            int ia = rng.randint(d), ib = rng.randint(d - 1);
            if (ib >= ia) ib++;
            int a = var_cl[v][ia], b = var_cl[v][ib];
            adjcl.push_back({a, b});
            int x = clauses[a][rng.randint(3)], y = clauses[b][rng.randint(3)];
            if (x == v) x = clauses[a][(clauses[a][0] == v) ? 1 : 0];
            if (y == v) y = clauses[b][(clauses[b][0] == v) ? 1 : 0];
            if (x != y) d2pairs.push_back({x, y});
        }
    }

    void plant_equilibrium(double T, RNG &rng, vector<int8_t> &sig, vector<int8_t> &sat) {
        double eps = 1.0 / (1.0 + exp(1.0 / T));
        sig.assign(N, 1);
        J.resize(M); sat.resize(M);
        for (int a = 0; a < M; ++a) {
            int8_t s = (rng.uniform() < eps) ? -1 : 1;
            J[a] = s; sat[a] = s;
        }
    }
};

struct State {
    const Xorsat *g;
    vector<int8_t> sig, sat;
    int unsat;
    void set_from(const Xorsat &g_, const vector<int8_t> &s, const vector<int8_t> &sa) {
        g = &g_; sig = s; sat = sa; unsat = 0;
        for (int a = 0; a < g->M; ++a) if (sat[a] == -1) unsat++;
    }
    inline int dH(int i) const {
        int d = 0;
        for (int a : g->var_cl[i]) d += sat[a];
        return d;
    }
    inline void flip(int i) {
        sig[i] = -sig[i];
        for (int a : g->var_cl[i]) { unsat += sat[a]; sat[a] = -sat[a]; }
    }
};

vector<long long> make_times(long long tmax, int per_decade = 12) {
    vector<long long> ts; ts.push_back(0);
    double t = 1.0, fac = pow(10.0, 1.0 / per_decade);
    while (t <= tmax + 0.5) {
        long long ti = llround(t);
        if (ti > ts.back()) ts.push_back(ti);
        t *= fac;
    }
    if (ts.back() < tmax) ts.push_back(tmax);
    return ts;
}

int main(int argc, char **argv) {
    if (argc < 8) {
        cerr << "Usage: " << argv[0] << " N l T n_inst tmax algo param [n_burn=20] [seed=1001] [dump_file]\n";
        return 1;
    }
    int N = atoi(argv[1]);
    int l = atoi(argv[2]);
    double T = atof(argv[3]);
    int n_inst = atoi(argv[4]);
    long long tmax = atoll(argv[5]);
    string algo = argv[6];
    double param = atof(argv[7]);
    int n_burn = (argc > 8) ? atoi(argv[8]) : 20;
    uint64_t base_seed = (argc > 9) ? strtoull(argv[9], nullptr, 10) : 1001ULL;
    string dump_path = (argc > 10) ? argv[10] : "";

    double beta = 1.0 / T;
    double eps = 1.0 / (1.0 + exp(beta));
    double ms = 1.0 - 2.0 * eps;
    int maxd = 32, off = maxd;
    vector<double> pg(2 * maxd + 1);
    for (int d = -maxd; d <= maxd; ++d) pg[d + off] = 1.0 / (1.0 + exp(beta * d));
    auto accept_g = [&](int d, RNG &rng) {
        return rng.uniform() < ((d >= -maxd && d <= maxd) ? pg[d + off] : 1.0 / (1.0 + exp(beta * d)));
    };

    auto times = make_times(tmax, 12);
    int nt = (int)times.size();
    vector<double> accQ(nt,0), accQ2(nt,0), accCs(nt,0), accCs2(nt,0), accQd2(nt,0), accQd22(nt,0);
    vector<double> accCcl(nt,0), accCadj(nt,0), accE(nt,0);
    double sumE0 = 0;

    ofstream dump;
    if (!dump_path.empty()) {
        dump.open(dump_path);
        dump << "# N=" << N << " l=" << l << " T=" << T << " algo=" << algo << " param=" << param
             << " n_inst=" << n_inst << " n_burn=" << n_burn << " seed=" << base_seed << "\n";
        dump << "# inst t Q Cs Qd2 Ccl Cadj E\n";
    }

    for (int inst = 0; inst < n_inst; ++inst) {
        RNG rng(base_seed + inst * 1000003ULL);
        Xorsat g, g2;
        g.build_regular(N, l, rng);
        vector<int8_t> s1, sa1;
        g.plant_equilibrium(T, rng, s1, sa1);
        State st; st.set_from(g, s1, sa1);
        for (int sw = 0; sw < n_burn; ++sw)
            for (int k = 0; k < N; ++k) { int i = rng.randint(N); if (accept_g(st.dH(i), rng)) st.flip(i); }
        vector<int8_t> s0 = st.sig, sa0 = st.sat;
        sumE0 += (double)st.unsat / g.M;

        State st2;
        if (algo == "ichiki") {
            g2.build_regular(N, l, rng);
            vector<int8_t> s2, sa2;
            g2.plant_equilibrium(T, rng, s2, sa2);
            st2.set_from(g2, s2, sa2);
            for (int sw = 0; sw < n_burn; ++sw)
                for (int k = 0; k < N; ++k) { int i = rng.randint(N); if (accept_g(st2.dH(i), rng)) st2.flip(i); }
        }

        int nd2 = (int)g.d2pairs.size(), nacl = (int)g.adjcl.size();
        auto record = [&](int idx) {
            long sumQ = 0, sumS = 0, sumCcl = 0, sumD2 = 0, sumAdj = 0;
            for (int i = 0; i < N; ++i) sumQ += st.sig[i] * s0[i];
            for (int a = 0; a < g.M; ++a) {
                sumS += st.sat[a] * sa0[a];
                auto c = g.clauses[a];
                int t0 = st.sig[c[0]]*s0[c[0]], t1 = st.sig[c[1]]*s0[c[1]], t2 = st.sig[c[2]]*s0[c[2]];
                sumCcl += t0*t1 + t1*t2 + t2*t0;
            }
            for (auto &p : g.d2pairs) sumD2 += (st.sig[p.first]*s0[p.first]) * (st.sig[p.second]*s0[p.second]);
            for (auto &p : g.adjcl) sumAdj += (st.sat[p.first]*sa0[p.first]) * (st.sat[p.second]*sa0[p.second]);
            double Q = (double)sumQ / N;
            double Cs = ((double)sumS / g.M - ms*ms) / (1.0 - ms*ms);
            double Qd2 = (double)sumD2 / nd2;
            double Ccl = (double)sumCcl / (3.0 * g.M);
            double Cadj = ((double)sumAdj / nacl - ms*ms*ms*ms) / (1.0 - ms*ms*ms*ms);
            double E = (double)st.unsat / g.M;
            accQ[idx]+=Q; accQ2[idx]+=Q*Q; accCs[idx]+=Cs; accCs2[idx]+=Cs*Cs;
            accQd2[idx]+=Qd2; accQd22[idx]+=Qd2*Qd2; accCcl[idx]+=Ccl; accCadj[idx]+=Cadj; accE[idx]+=E;
            if (dump.is_open()) {
                dump << inst << " " << times[idx] << " " << fixed << setprecision(6)
                     << Q << " " << Cs << " " << Qd2 << " " << Ccl << " " << Cadj << " " << E << "\n";
            }
        };

        int ti = 0;
        while (ti < nt && times[ti] == 0) { record(ti); ti++; }
        int active = 0;
        for (long long sw = 1; sw <= tmax; ++sw) {
            if (algo == "glauber") {
                for (int k = 0; k < N; ++k) { int i = rng.randint(N); if (accept_g(st.dH(i), rng)) st.flip(i); }
            } else if (algo == "sequential") {
                for (int k = 0; k < N; ++k) {
                    int i = active++; if (active == N) active = 0;
                    if (accept_g(st.dH(i), rng)) st.flip(i);
                }
            } else if (algo == "clause2") {
                for (int k = 0; k < N; ++k) {
                    if (rng.uniform() >= param) {
                        int i = rng.randint(N); if (accept_g(st.dH(i), rng)) st.flip(i);
                    } else {
                        int a = rng.randint(g.M), sk = rng.randint(3);
                        int i = g.clauses[a][(sk+1)%3], j = g.clauses[a][(sk+2)%3];
                        int d = st.dH(i); st.flip(i); d += st.dH(j);
                        if (accept_g(d, rng)) st.flip(j); else st.flip(i);
                    }
                }
            } else if (algo == "clause3") {
                for (int k = 0; k < N; ++k) {
                    if (rng.uniform() >= param) {
                        int i = rng.randint(N); if (accept_g(st.dH(i), rng)) st.flip(i);
                    } else {
                        int a = rng.randint(g.M);
                        int v0 = g.clauses[a][0], v1 = g.clauses[a][1], v2 = g.clauses[a][2];
                        int d = st.dH(v0); st.flip(v0); d += st.dH(v1); st.flip(v1); d += st.dH(v2);
                        if (accept_g(d, rng)) st.flip(v2); else { st.flip(v1); st.flip(v0); }
                    }
                }
            } else if (algo == "block_cl") {
                for (int k = 0; k < N; ++k) {
                    if (rng.uniform() >= param) {
                        int i = rng.randint(N); if (accept_g(st.dH(i), rng)) st.flip(i);
                    } else {
                        int a = rng.randint(g.M);
                        int v0 = g.clauses[a][0], v1 = g.clauses[a][1], v2 = g.clauses[a][2];
                        int e[8], gray[8] = {0,1,3,2,6,7,5,4}, cur = 0, curE = 0; e[0] = 0;
                        for (int s = 1; s < 8; ++s) {
                            int nxt = gray[s], bit = cur ^ nxt;
                            int v = (bit == 1) ? v0 : ((bit == 2) ? v1 : v2);
                            curE += st.dH(v); st.flip(v); e[nxt] = curE; cur = nxt;
                        }
                        st.flip(v2);
                        int emin = e[0]; for (int s = 1; s < 8; ++s) emin = min(emin, e[s]);
                        double w[8], Z = 0;
                        for (int s = 0; s < 8; ++s) { w[s] = exp(-beta * (e[s] - emin)); Z += w[s]; }
                        double r = rng.uniform() * Z, cs = 0; int dest = 7;
                        for (int s = 0; s < 8; ++s) { cs += w[s]; if (r < cs) { dest = s; break; } }
                        if (dest & 1) st.flip(v0);
                        if (dest & 2) st.flip(v1);
                        if (dest & 4) st.flip(v2);
                    }
                }
            } else if (algo == "block_cl_ST") {
                for (int k = 0; k < N; ++k) {
                    int a = rng.randint(g.M);
                    int v0 = g.clauses[a][0], v1 = g.clauses[a][1], v2 = g.clauses[a][2];
                    int c_cur = (st.sig[v0]>0?1:0) | (st.sig[v1]>0?2:0) | (st.sig[v2]>0?4:0);
                    int e[8], gray[8] = {0,1,3,2,6,7,5,4}, cur = 0, curE = 0; e[c_cur] = 0;
                    for (int s = 1; s < 8; ++s) {
                        int nxt = gray[s], bit = cur ^ nxt;
                        int v = (bit == 1) ? v0 : ((bit == 2) ? v1 : v2);
                        curE += st.dH(v); st.flip(v); e[c_cur ^ nxt] = curE; cur = nxt;
                    }
                    st.flip(v2);
                    int emin = e[0]; for (int s = 1; s < 8; ++s) emin = min(emin, e[s]);
                    double w[8], Z = 0;
                    for (int s = 0; s < 8; ++s) { w[s] = exp(-beta * (e[s] - emin)); Z += w[s]; }
                    for (int s = 0; s < 8; ++s) w[s] /= Z;
                    double r = rng.uniform();
                    int dest = c_cur;
                    if (param <= 0.0 || rng.uniform() >= param) {
                        double cs = 0;
                        for (int s = 0; s < 8; ++s) { cs += w[s]; if (r < cs || s == 7) { dest = s; break; } }
                    } else {
                        int k0 = 0; for (int s = 1; s < 8; ++s) if (w[s] > w[k0]) k0 = s;
                        int a_cur = (c_cur - k0 + 8) % 8;
                        double Sa[9]; Sa[0] = 0.0;
                        for (int u = 0; u < 8; ++u) Sa[u+1] = Sa[u] + w[(k0 + u) % 8];
                        double pos = Sa[a_cur] + r * w[c_cur] + w[k0];
                        while (pos >= 1.0) pos -= 1.0;
                        int bd = 7; for (int u = 0; u < 8; ++u) if (pos < Sa[u+1]) { bd = u; break; }
                        dest = (k0 + bd) % 8;
                    }
                    int diff = c_cur ^ dest;
                    if (diff & 1) st.flip(v0);
                    if (diff & 2) st.flip(v1);
                    if (diff & 4) st.flip(v2);
                }
            } else if (algo == "block2cl") {
                for (int k = 0; k < N; ++k) {
                    if (rng.uniform() >= param) {
                        int i = rng.randint(N); if (accept_g(st.dH(i), rng)) st.flip(i);
                    } else {
                        int v = rng.randint(N), dv = (int)g.var_cl[v].size();
                        if (dv < 2) continue;
                        int ia = rng.randint(dv), ib = rng.randint(dv - 1); if (ib >= ia) ib++;
                        int a = g.var_cl[v][ia], b = g.var_cl[v][ib];
                        int vs[5], nv = 0;
                        auto add_u = [&](int x) { for (int r = 0; r < nv; ++r) if (vs[r] == x) return; vs[nv++] = x; };
                        for (int r = 0; r < 3; ++r) add_u(g.clauses[a][r]);
                        for (int r = 0; r < 3; ++r) add_u(g.clauses[b][r]);
                        int ns = 1 << nv, e[32]; e[0] = 0;
                        int cur = 0, curE = 0;
                        for (int s = 1; s < ns; ++s) {
                            int nxt = s ^ (s >> 1), bit = cur ^ nxt, idx = __builtin_ctz(bit);
                            curE += st.dH(vs[idx]); st.flip(vs[idx]); e[nxt] = curE; cur = nxt;
                        }
                        for (int r = 0; r < nv; ++r) if (cur & (1 << r)) st.flip(vs[r]);
                        int emin = e[0]; for (int s = 1; s < ns; ++s) emin = min(emin, e[s]);
                        double w[32], Z = 0;
                        for (int s = 0; s < ns; ++s) { w[s] = exp(-beta * (e[s] - emin)); Z += w[s]; }
                        double r = rng.uniform() * Z, cs = 0; int dest = ns - 1;
                        for (int s = 0; s < ns; ++s) { cs += w[s]; if (r < cs) { dest = s; break; } }
                        for (int r2 = 0; r2 < nv; ++r2) if (dest & (1 << r2)) st.flip(vs[r2]);
                    }
                }
            } else if (algo == "ichiki") {
                for (int k = 0; k < N; ++k) {
                    int i = rng.randint(N);
                    int s1o = st.sig[i], s2o = st2.sig[i];
                    int d1 = st.dH(i), d2 = st2.dH(i);
                    int abs_s1[4] = {1,1,-1,-1}, abs_s2[4] = {1,-1,-1,1};
                    int c_cur = (s1o>0) ? ((s2o>0)?0:1) : ((s2o<0)?2:3);
                    double e[4];
                    for (int c = 0; c < 4; ++c)
                        e[c] = (abs_s1[c]!=s1o ? d1:0) + (abs_s2[c]!=s2o ? d2:0);
                    double emin = min(min(e[0],e[1]),min(e[2],e[3]));
                    double w[4], Z = 0;
                    for (int c = 0; c < 4; ++c) { w[c] = exp(-beta*(e[c]-emin)); Z += w[c]; }
                    for (int c = 0; c < 4; ++c) w[c] /= Z;
                    double r = rng.uniform(); int dest = c_cur;
                    if (param <= 0.0 || rng.uniform() >= param) {
                        double cs = 0; for (int c = 0; c < 4; ++c) { cs += w[c]; if (r < cs || c == 3) { dest = c; break; } }
                    } else {
                        int k0 = 0; for (int c = 1; c < 4; ++c) if (w[c] > w[k0]) k0 = c;
                        int a_cur = (c_cur - k0 + 4) % 4;
                        double Sa[5]; Sa[0] = 0;
                        for (int a = 0; a < 4; ++a) Sa[a+1] = Sa[a] + w[(k0+a)%4];
                        double pos = Sa[a_cur] + r * w[c_cur] + w[k0];
                        while (pos >= 1.0) pos -= 1.0;
                        int bd = 3; for (int b = 0; b < 4; ++b) if (pos < Sa[b+1]) { bd = b; break; }
                        dest = (k0 + bd) % 4;
                    }
                    if (abs_s1[dest] != s1o) st.flip(i);
                    if (abs_s2[dest] != s2o) st2.flip(i);
                }
            } else {
                cerr << "Unknown algo: " << algo << "\n"; return 2;
            }
            while (ti < nt && times[ti] == sw) { record(ti); ti++; }
        }
    }

    cout << "# N=" << N << " l=" << l << " T=" << T << " algo=" << algo << " param=" << param
         << " n_inst=" << n_inst << " n_burn=" << n_burn << " eps=" << eps << " mE0=" << sumE0/n_inst << "\n";
    cout << "# t Q Q_se C_s Cs_se Q_d2 Qd2_se C_cl C_adj chi4 E\n";
    for (int i = 0; i < nt; ++i) {
        double Q=accQ[i]/n_inst, Cs=accCs[i]/n_inst, Qd2=accQd2[i]/n_inst;
        double Qs=sqrt(max(0.0,accQ2[i]/n_inst-Q*Q)/n_inst);
        double Css=sqrt(max(0.0,accCs2[i]/n_inst-Cs*Cs)/n_inst);
        double Qd2s=sqrt(max(0.0,accQd22[i]/n_inst-Qd2*Qd2)/n_inst);
        double chi4 = N * (accQ2[i]/n_inst - Q*Q);
        cout << times[i] << " " << fixed << setprecision(6)
             << Q << " " << Qs << " " << Cs << " " << Css << " "
             << Qd2 << " " << Qd2s << " " << accCcl[i]/n_inst << " "
             << accCadj[i]/n_inst << " " << chi4 << " " << accE[i]/n_inst << "\n";
    }
    return 0;
}
