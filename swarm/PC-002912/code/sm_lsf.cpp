// sm_lsf.cpp: High-performance exact M-scheme Shell-Model + Lanczos Strength Function (LSF) engine
// Uses precompiled flat factorized p-n matvec plan + BLAS dgemv 2-pass full reorthogonalization.
// Supports exact LAPACK dsyevd diagonalization, full-reorth Lanczos, exact J^2 purification,
// orbital occupancies, discrete B(M1) verification, and exact microscopic M1 operator decompositions.
//
// Compile:
//   g++ -O3 -march=native -fopenmp sm_lsf.cpp -o sm_lsf -llapack -lblas -lm

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <numeric>
#include <omp.h>
#include <sstream>
#include <string>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

extern "C" {
void dsyevd_(const char* jobz, const char* uplo, const int* n, double* a,
             const int* lda, double* w, double* work, const int* lwork,
             int* iwork, const int* liwork, int* info);
void dgemv_(const char* trans, const int* m, const int* n, const double* alpha,
            const double* a, const int* lda, const double* x, const int* incx,
            const double* beta, double* y, const int* incy);
void dgemm_(const char* transa, const char* transb, const int* m, const int* n, const int* k,
            const double* alpha, const double* a, const int* lda, const double* b, const int* ldb,
            const double* beta, double* c, const int* ldc);
}

static constexpr double PI = 3.14159265358979323846;

// Exact factorials up to 100
static double FACT[101];
static void init_fact() {
    FACT[0] = 1.0;
    for (int i = 1; i <= 100; ++i) FACT[i] = FACT[i - 1] * i;
}

static double wigner3j(int j1, int j2, int j3, int m1, int m2, int m3) {
    if (m1 + m2 + m3 != 0) return 0.0;
    if ((j1 + j2 + j3) & 1) return 0.0;
    if (j3 < std::abs(j1 - j2) || j3 > j1 + j2) return 0.0;
    if (std::abs(m1) > j1 || std::abs(m2) > j2 || std::abs(m3) > j3) return 0.0;
    if (((j1 - m1) & 1) || ((j2 - m2) & 1) || ((j3 - m3) & 1)) return 0.0;
    int a = (j1 + j2 - j3) / 2, b = (j1 - j2 + j3) / 2, c = (-j1 + j2 + j3) / 2, d = (j1 + j2 + j3) / 2 + 1;
    double tri = FACT[a] * FACT[b] * FACT[c] / FACT[d];
    double pre = std::sqrt(tri *
        FACT[(j1 + m1) / 2] * FACT[(j1 - m1) / 2] *
        FACT[(j2 + m2) / 2] * FACT[(j2 - m2) / 2] *
        FACT[(j3 + m3) / 2] * FACT[(j3 - m3) / 2]);
    int kmin = std::max({0, (j2 - j3 - m1) / 2, (j1 - j3 + m2) / 2});
    int kmax = std::min({a, (j1 - m1) / 2, (j2 + m2) / 2});
    double sum = 0.0;
    for (int k = kmin; k <= kmax; ++k) {
        double term = FACT[k] * FACT[a - k] * FACT[(j1 - m1) / 2 - k] *
                      FACT[(j2 + m2) / 2 - k] * FACT[(j3 - j2 + m1) / 2 + k] *
                      FACT[(j3 - j1 - m2) / 2 + k];
        sum += ((k & 1) ? -1.0 : 1.0) / term;
    }
    int ph = (j1 - j2 - m3) / 2;
    return ((ph & 1) ? -1.0 : 1.0) * pre * sum;
}

static double clebsch(int j1, int m1, int j2, int m2, int J, int M) {
    if (m1 + m2 != M) return 0.0;
    double w = wigner3j(j1, j2, J, m1, m2, -M);
    int ph = (j1 - j2 + M) / 2;
    return ((ph & 1) ? -1.0 : 1.0) * std::sqrt(J + 1.0) * w;
}

static double wigner6j(int j1, int j2, int j3, int j4, int j5, int j6) {
    auto tri_ok = [](int a, int b, int c) {
        return ((a + b + c) % 2 == 0) && c >= std::abs(a - b) && c <= a + b;
    };
    if (!tri_ok(j1, j2, j3) || !tri_ok(j1, j5, j6) ||
        !tri_ok(j4, j2, j6) || !tri_ok(j4, j5, j3)) return 0.0;
    auto delta = [](int a, int b, int c) {
        return std::sqrt(FACT[(a + b - c) / 2] * FACT[(a - b + c) / 2] *
                         FACT[(-a + b + c) / 2] / FACT[(a + b + c) / 2 + 1]);
    };
    double pre = delta(j1, j2, j3) * delta(j1, j5, j6) *
                 delta(j4, j2, j6) * delta(j4, j5, j3);
    int s1 = (j1 + j2 + j3) / 2, s2 = (j1 + j5 + j6) / 2;
    int s3 = (j4 + j2 + j6) / 2, s4 = (j4 + j5 + j3) / 2;
    int p1 = (j1 + j2 + j4 + j5) / 2, p2 = (j2 + j3 + j5 + j6) / 2, p3 = (j3 + j1 + j6 + j4) / 2;
    int kmin = std::max({s1, s2, s3, s4}), kmax = std::min({p1, p2, p3});
    double sum = 0.0;
    for (int k = kmin; k <= kmax; ++k) {
        double den = FACT[k - s1] * FACT[k - s2] * FACT[k - s3] * FACT[k - s4] *
                     FACT[p1 - k] * FACT[p2 - k] * FACT[p3 - k];
        sum += ((k & 1) ? -1.0 : 1.0) * FACT[k + 1] / den;
    }
    return pre * sum;
}

static double l_redmat(int n1, int l1, int twoj1, int n2, int l2, int twoj2) {
    if (n1 != n2 || l1 != l2) return 0.0;
    int ph = l1 + 1 + (twoj2 + 1) / 2;
    double sign = (ph & 1) ? -1.0 : 1.0;
    return sign * std::sqrt(l1 * (l1 + 1.0) * (2.0 * l1 + 1.0) * (twoj1 + 1.0) * (twoj2 + 1.0)) *
           wigner6j(2 * l1, twoj1, 1, twoj2, 2 * l2, 2);
}

static double s_redmat(int n1, int l1, int twoj1, int n2, int l2, int twoj2) {
    if (n1 != n2 || l1 != l2) return 0.0;
    int ph = l1 + 1 + (twoj1 + 1) / 2;
    double sign = (ph & 1) ? -1.0 : 1.0;
    return sign * std::sqrt(1.5 * (twoj1 + 1.0) * (twoj2 + 1.0)) *
           wigner6j(1, twoj1, 2 * l1, twoj2, 1, 2);
}

struct JOrb {
    int id, n, l, twoj, tz, par, species, local_idx;
};

struct MState {
    int orb_idx, local_orb, n, l, twoj, twom, par, tz;
};

struct SntInteraction {
    int n_jorb_p = 0, n_jorb_n = 0, Z_core = 0, N_core = 0;
    std::vector<JOrb> orbs;
    std::vector<MState> mp, mn;
    std::vector<double> spe_p, spe_n;
    std::vector<std::tuple<int,int,double>> ob_p, ob_n;

    struct TBMEKey {
        int a, b, c, d, J;
        bool operator<(const TBMEKey& o) const {
            return std::tie(a,b,c,d,J) < std::tie(o.a,o.b,o.c,o.d,o.J);
        }
    };
    std::map<TBMEKey, double> vpp_j, vnn_j, vpn_j;

    struct TwoBodyM { int k1, k2, k3, k4; double val; };
    std::vector<TwoBodyM> vpp_m, vnn_m;

    struct PnChannel {
        int dtwoM, dpar;
        std::vector<std::pair<int,int>> p_ops, n_ops;
        std::vector<double> W; // [alpha * Nn + beta]
    };
    std::vector<PnChannel> pn_channels;

    static std::string strip_comment(const std::string& line) {
        size_t pos = line.find_first_of("!#");
        std::string s = (pos == std::string::npos) ? line : line.substr(0, pos);
        size_t first = s.find_first_not_of(" \t\r\n");
        if (first == std::string::npos) return "";
        size_t last = s.find_last_not_of(" \t\r\n");
        return s.substr(first, last - first + 1);
    }

    void load(const std::string& filename, int np, int nn, double alpha_pn = 1.0) {
        std::ifstream fin(filename);
        if (!fin) { std::cerr << "Cannot open " << filename << "\n"; std::exit(1); }
        std::vector<std::string> lines;
        std::string line;
        while (std::getline(fin, line)) {
            std::string s = strip_comment(line);
            if (!s.empty()) lines.push_back(s);
        }
        size_t idx = 0;
        { std::istringstream iss(lines[idx++]); iss >> n_jorb_p >> n_jorb_n >> Z_core >> N_core; }
        int A = Z_core + N_core + np + nn;
        orbs.resize(n_jorb_p + n_jorb_n);
        int lp = 0, ln = 0;
        for (int i = 0; i < n_jorb_p + n_jorb_n; ++i) {
            std::istringstream iss(lines[idx++]);
            JOrb o; iss >> o.id >> o.n >> o.l >> o.twoj >> o.tz;
            o.par = (o.l & 1) ? -1 : 1;
            o.species = (o.tz < 0) ? 0 : 1;
            o.local_idx = (o.species == 0) ? lp++ : ln++;
            orbs[o.id - 1] = o;
        }
        for (size_t i = 0; i < orbs.size(); ++i) {
            const auto& o = orbs[i];
            for (int twom = -o.twoj; twom <= o.twoj; twom += 2) {
                MState ms{(int)i, o.local_idx, o.n, o.l, o.twoj, twom, o.par, o.tz};
                if (o.species == 0) mp.push_back(ms); else mn.push_back(ms);
            }
        }
        // Self-test l+s = j
        for (const auto& o1 : orbs)
        for (const auto& o2 : orbs) {
            if (o1.species == o2.species && o1.n == o2.n && o1.l == o2.l) {
                double ls = l_redmat(o1.n, o1.l, o1.twoj, o2.n, o2.l, o2.twoj) +
                            s_redmat(o1.n, o1.l, o1.twoj, o2.n, o2.l, o2.twoj);
                double jr = (o1.id == o2.id) ? std::sqrt(0.25 * o1.twoj * (o1.twoj + 2.0) * (o1.twoj + 1.0)) : 0.0;
                if (std::abs(ls - jr) > 1e-12) { std::cerr << "FAIL l+s=j\n"; std::exit(1); }
            }
        }

        int num1 = 0, method1 = 0;
        { std::istringstream iss(lines[idx++]); iss >> num1 >> method1; }
        spe_p.assign(n_jorb_p, 0.0);
        spe_n.assign(n_jorb_n, 0.0);
        for (int i = 0; i < num1; ++i) {
            std::istringstream iss(lines[idx++]);
            int k1, k2; double v; iss >> k1 >> k2 >> v;
            const auto& o1 = orbs[k1 - 1]; const auto& o2 = orbs[k2 - 1];
            if (o1.species == 0) {
                if (k1 == k2) spe_p[o1.local_idx] = v;
                else { ob_p.emplace_back(o1.local_idx, o2.local_idx, v); ob_p.emplace_back(o2.local_idx, o1.local_idx, v); }
            } else {
                if (k1 == k2) spe_n[o1.local_idx] = v;
                else { ob_n.emplace_back(o1.local_idx, o2.local_idx, v); ob_n.emplace_back(o2.local_idx, o1.local_idx, v); }
            }
        }

        int num2 = 0, method2 = 0; double dep_mass2 = 1.0;
        {
            std::istringstream iss(lines[idx++]); iss >> num2 >> method2;
            if (method2 == 1) { double A0 = 1.0, pwr = 0.0; iss >> A0 >> pwr; dep_mass2 = std::pow((double)A / A0, pwr); }
        }
        auto add_like_sym = [&](std::map<TBMEKey,double>& m, int a, int b, int c, int d, int Jv, double val) {
            int s12 = (((orbs[a].twoj + orbs[b].twoj) / 2 - Jv + 1) & 1) ? -1 : 1;
            int s34 = (((orbs[c].twoj + orbs[d].twoj) / 2 - Jv + 1) & 1) ? -1 : 1;
            int la = orbs[a].local_idx, lb = orbs[b].local_idx, lc = orbs[c].local_idx, ld = orbs[d].local_idx;
            m[{la, lb, lc, ld, Jv}] = val;           m[{lb, la, lc, ld, Jv}] = s12 * val;
            m[{la, lb, ld, lc, Jv}] = s34 * val;     m[{lb, la, ld, lc, Jv}] = s12 * s34 * val;
            m[{lc, ld, la, lb, Jv}] = val;           m[{ld, lc, la, lb, Jv}] = s34 * val;
            m[{lc, ld, lb, la, Jv}] = s12 * val;     m[{ld, lc, lb, la, Jv}] = s12 * s34 * val;
        };
        for (int i = 0; i < num2; ++i) {
            std::istringstream iss(lines[idx++]);
            int k1, k2, k3, k4, J; double v; iss >> k1 >> k2 >> k3 >> k4 >> J >> v;
            v *= dep_mass2;
            const auto& o1 = orbs[k1 - 1]; const auto& o2 = orbs[k2 - 1];
            const auto& o3 = orbs[k3 - 1]; const auto& o4 = orbs[k4 - 1];
            if (o1.species == 0 && o2.species == 0 && o3.species == 0 && o4.species == 0)
                add_like_sym(vpp_j, k1 - 1, k2 - 1, k3 - 1, k4 - 1, J, v);
            else if (o1.species == 1 && o2.species == 1 && o3.species == 1 && o4.species == 1)
                add_like_sym(vnn_j, k1 - 1, k2 - 1, k3 - 1, k4 - 1, J, v);
            else if (o1.species == 0 && o2.species == 1 && o3.species == 0 && o4.species == 1) {
                double vp = v * alpha_pn;
                vpn_j[{o1.local_idx, o2.local_idx, o3.local_idx, o4.local_idx, J}] = vp;
                vpn_j[{o3.local_idx, o4.local_idx, o1.local_idx, o2.local_idx, J}] = vp;
            } else { std::cerr << "Bad species order\n"; std::exit(1); }
        }

        auto build_like = [](const std::vector<MState>& ms, const std::map<TBMEKey,double>& vj,
                             std::vector<TwoBodyM>& out) {
            int N = (int)ms.size();
            for (int k1 = 0; k1 < N; ++k1)
            for (int k2 = k1 + 1; k2 < N; ++k2) {
                int M = ms[k1].twom + ms[k2].twom, par12 = ms[k1].par * ms[k2].par;
                int a = ms[k1].local_orb, b = ms[k2].local_orb;
                double f12 = (a == b) ? std::sqrt(2.0) : 1.0;
                for (int k3 = 0; k3 < N; ++k3)
                for (int k4 = k3 + 1; k4 < N; ++k4) {
                    if (ms[k3].twom + ms[k4].twom != M || ms[k3].par * ms[k4].par != par12) continue;
                    int c = ms[k3].local_orb, d = ms[k4].local_orb;
                    double f34 = (c == d) ? std::sqrt(2.0) : 1.0;
                    int Jmin = std::max({std::abs(ms[k1].twoj - ms[k2].twoj),
                                         std::abs(ms[k3].twoj - ms[k4].twoj), std::abs(M)}) / 2;
                    int Jmax = std::min(ms[k1].twoj + ms[k2].twoj, ms[k3].twoj + ms[k4].twoj) / 2;
                    double val = 0.0;
                    for (int J = Jmin; J <= Jmax; ++J) {
                        auto it = vj.find({a, b, c, d, J});
                        if (it == vj.end()) continue;
                        val += f12 * f34 *
                               clebsch(ms[k1].twoj, ms[k1].twom, ms[k2].twoj, ms[k2].twom, 2 * J, M) *
                               clebsch(ms[k3].twoj, ms[k3].twom, ms[k4].twoj, ms[k4].twom, 2 * J, M) *
                               it->second;
                    }
                    if (std::abs(val) > 1e-13) out.push_back({k1, k2, k3, k4, val});
                }
            }
        };
        if (np >= 2) build_like(mp, vpp_j, vpp_m);
        if (nn >= 2) build_like(mn, vnn_j, vnn_m);

        if (np >= 1 && nn >= 1 && alpha_pn != 0.0) {
            std::map<std::pair<int,int>, std::vector<std::pair<int,int>>> p_by_ch, n_by_ch;
            for (int p1 = 0; p1 < (int)mp.size(); ++p1)
            for (int p2 = 0; p2 < (int)mp.size(); ++p2)
                p_by_ch[{mp[p1].twom - mp[p2].twom, mp[p1].par * mp[p2].par}].emplace_back(p1, p2);
            for (int n1 = 0; n1 < (int)mn.size(); ++n1)
            for (int n2 = 0; n2 < (int)mn.size(); ++n2)
                n_by_ch[{-(mn[n1].twom - mn[n2].twom), mn[n1].par * mn[n2].par}].emplace_back(n1, n2);

            for (const auto& kv : p_by_ch) {
                auto itn = n_by_ch.find(kv.first);
                if (itn == n_by_ch.end()) continue;
                const auto& pops = kv.second; const auto& nops = itn->second;
                std::vector<double> W(pops.size() * nops.size(), 0.0);
                bool any_nz = false;
                for (size_t ai = 0; ai < pops.size(); ++ai) {
                    int p1 = pops[ai].first, p2 = pops[ai].second;
                    int op1 = mp[p1].local_orb, op2 = mp[p2].local_orb;
                    for (size_t bi = 0; bi < nops.size(); ++bi) {
                        int n1 = nops[bi].first, n2 = nops[bi].second;
                        int on1 = mn[n1].local_orb, on2 = mn[n2].local_orb;
                        int M = mp[p1].twom + mn[n1].twom;
                        int Jmin = std::max({std::abs(mp[p1].twoj - mn[n1].twoj),
                                             std::abs(mp[p2].twoj - mn[n2].twoj), std::abs(M)}) / 2;
                        int Jmax = std::min(mp[p1].twoj + mn[n1].twoj, mp[p2].twoj + mn[n2].twoj) / 2;
                        double val = 0.0;
                        for (int J = Jmin; J <= Jmax; ++J) {
                            auto it = vpn_j.find({op1, on1, op2, on2, J});
                            if (it == vpn_j.end()) continue;
                            val += clebsch(mp[p1].twoj, mp[p1].twom, mn[n1].twoj, mn[n1].twom, 2 * J, M) *
                                   clebsch(mp[p2].twoj, mp[p2].twom, mn[n2].twoj, mn[n2].twom, 2 * J, M) *
                                   it->second;
                        }
                        if (std::abs(val) > 1e-13) { W[ai * nops.size() + bi] = val; any_nz = true; }
                    }
                }
                if (!any_nz) continue;
                std::vector<size_t> keep_p, keep_n;
                for (size_t ai = 0; ai < pops.size(); ++ai)
                    for (size_t bi = 0; bi < nops.size(); ++bi)
                        if (std::abs(W[ai * nops.size() + bi]) > 1e-13) { keep_p.push_back(ai); break; }
                for (size_t bi = 0; bi < nops.size(); ++bi)
                    for (size_t ai = 0; ai < pops.size(); ++ai)
                        if (std::abs(W[ai * nops.size() + bi]) > 1e-13) { keep_n.push_back(bi); break; }
                PnChannel ch; ch.dtwoM = kv.first.first; ch.dpar = kv.first.second;
                for (size_t ai : keep_p) ch.p_ops.push_back(pops[ai]);
                for (size_t bi : keep_n) ch.n_ops.push_back(nops[bi]);
                ch.W.resize(keep_p.size() * keep_n.size());
                for (size_t i = 0; i < keep_p.size(); ++i)
                    for (size_t j = 0; j < keep_n.size(); ++j)
                        ch.W[i * keep_n.size() + j] = W[keep_p[i] * nops.size() + keep_n[j]];
                pn_channels.push_back(std::move(ch));
            }
        }
    }
};

static inline int fermion_sign_below(uint32_t det, int k) {
    return (__builtin_popcount(det & ((1u << k) - 1u)) & 1) ? -1 : 1;
}

struct SpeciesBlock {
    int twoM, par, t;
    std::vector<uint32_t> dets;
    std::unordered_map<uint32_t, int> det2idx;
};

struct OneBodyJump { int op_idx, src, dst; double phase; };
struct TwoBodySparse { int src, dst; double val; };

struct SpeciesSpace {
    int n_part = 0, n_mstates = 0;
    std::vector<SpeciesBlock> blocks;
    std::map<std::pair<int,int>, std::vector<TwoBodySparse>> h_trans;
    std::vector<std::vector<double>> h_diag;
    // Grouped by op_idx (beta) for L2-cache friendly H_pn!
    struct JumpList { int src_blk; std::vector<OneBodyJump> jumps; std::vector<std::vector<TwoBodySparse>> by_op; };
    std::vector<std::vector<std::vector<JumpList>>> pn_jumps; // [ch][dst_blk] -> JumpLists

    void build(const std::vector<MState>& ms, int n,
               const std::vector<int>& max_occ, const std::vector<int>& min_occ,
               const std::vector<int>& exc_weight, int max_t) {
        n_part = n; n_mstates = (int)ms.size();
        int n_orb = (int)max_occ.size();
        std::vector<int> orb_cnt(n_orb, 0);
        std::vector<std::vector<int>> rem_orb(n_mstates + 1, std::vector<int>(n_orb, 0));
        for (int i = n_mstates - 1; i >= 0; --i) { rem_orb[i] = rem_orb[i + 1]; rem_orb[i][ms[i].local_orb]++; }
        std::map<std::tuple<int,int,int>, std::vector<uint32_t>> raw;
        auto dfs = [&](auto&& self, int pos, int cnt, uint32_t det, int twoM, int par, int t) -> void {
            if (cnt == n) {
                for (int o = 0; o < n_orb; ++o) if (orb_cnt[o] < min_occ[o]) return;
                raw[{twoM, par, t}].push_back(det); return;
            }
            if (pos == n_mstates || cnt + (n_mstates - pos) < n) return;
            for (int o = 0; o < n_orb; ++o) if (orb_cnt[o] + rem_orb[pos][o] < min_occ[o]) return;
            int o = ms[pos].local_orb, nt = t + exc_weight[o];
            if (orb_cnt[o] + 1 <= max_occ[o] && nt <= max_t) {
                orb_cnt[o]++;
                self(self, pos + 1, cnt + 1, det | (1u << pos), twoM + ms[pos].twom, par * ms[pos].par, nt);
                orb_cnt[o]--;
            }
            self(self, pos + 1, cnt, det, twoM, par, t);
        };
        dfs(dfs, 0, 0, 0u, 0, 1, 0);
        for (auto& kv : raw) {
            SpeciesBlock b; std::tie(b.twoM, b.par, b.t) = kv.first;
            b.dets = std::move(kv.second);
            std::sort(b.dets.begin(), b.dets.end());
            b.det2idx.reserve(b.dets.size() * 2 + 1);
            for (int i = 0; i < (int)b.dets.size(); ++i) b.det2idx[b.dets[i]] = i;
            blocks.push_back(std::move(b));
        }
    }

    void precompute_H(const std::vector<MState>& ms, const std::vector<double>& spe,
                      const std::vector<std::tuple<int,int,double>>& ob_off,
                      const std::vector<SntInteraction::TwoBodyM>& v2b) {
        int nb = (int)blocks.size();
        h_diag.resize(nb);
        #pragma omp parallel for schedule(dynamic, 1)
        for (int b = 0; b < nb; ++b) {
            const auto& blk = blocks[b];
            h_diag[b].assign(blk.dets.size(), 0.0);
            for (size_t i = 0; i < blk.dets.size(); ++i) {
                uint32_t tmp = blk.dets[i]; double e = 0.0;
                while (tmp) { e += spe[ms[__builtin_ctz(tmp)].local_orb]; tmp &= tmp - 1; }
                h_diag[b][i] = e;
            }
        }
        std::map<std::pair<int,int>, std::vector<int>> mp_blks_map;
        for (int b = 0; b < nb; ++b) mp_blks_map[{blocks[b].twoM, blocks[b].par}].push_back(b);
        std::vector<std::vector<int>> mp_groups;
        for (auto& kv : mp_blks_map) mp_groups.push_back(std::move(kv.second));

        // Flat lookup table for v2b indexed by k3 * 32 + k4 (no std::map in hot loop!)
        std::vector<std::vector<std::tuple<int,int,double>>> v2_by_34(32 * 32);
        for (const auto& t : v2b) v2_by_34[t.k3 * 32 + t.k4].emplace_back(t.k1, t.k2, t.val);

        #pragma omp parallel for schedule(dynamic, 1)
        for (int gi = 0; gi < (int)mp_groups.size(); ++gi) {
            const auto& blist = mp_groups[gi];
            std::unordered_map<uint32_t, std::pair<int,int>> dmap;
            size_t tot_d = 0; for (int b : blist) tot_d += blocks[b].dets.size();
            dmap.reserve(tot_d * 2 + 1);
            for (int b : blist)
                for (int i = 0; i < (int)blocks[b].dets.size(); ++i) dmap[blocks[b].dets[i]] = {b, i};

            for (int bs : blist) {
                const auto& sblk = blocks[bs];
                std::map<int, std::vector<TwoBodySparse>> local_t;
                for (int is = 0; is < (int)sblk.dets.size(); ++is) {
                    uint32_t d = sblk.dets[is];
                    int occ[32], nocc = 0;
                    uint32_t tmp = d; while (tmp) { occ[nocc++] = __builtin_ctz(tmp); tmp &= tmp - 1; }
                    for (const auto& ob : ob_off) {
                        int oa, obb; double val; std::tie(oa, obb, val) = ob;
                        for (int idx_o = 0; idx_o < nocc; ++idx_o) {
                            int k2 = occ[idx_o];
                            if (ms[k2].local_orb != obb) continue;
                            for (int k1 = 0; k1 < n_mstates; ++k1) {
                                if (ms[k1].local_orb != oa || ms[k1].twom != ms[k2].twom || (d & (1u << k1))) continue;
                                int s1 = fermion_sign_below(d, k2); uint32_t d1 = d ^ (1u << k2);
                                int s2 = fermion_sign_below(d1, k1); uint32_t d2 = d1 | (1u << k1);
                                auto it = dmap.find(d2);
                                if (it != dmap.end()) local_t[it->second.first].push_back({is, it->second.second, s1 * s2 * val});
                            }
                        }
                    }
                    for (int i3 = 0; i3 < nocc; ++i3) {
                        int k3 = occ[i3];
                        int s3 = fermion_sign_below(d, k3); uint32_t d1 = d ^ (1u << k3);
                        for (int i4 = i3 + 1; i4 < nocc; ++i4) {
                            int k4 = occ[i4];
                            const auto& vlist = v2_by_34[k3 * 32 + k4];
                            if (vlist.empty()) continue;
                            int s4 = fermion_sign_below(d1, k4); uint32_t d2 = d1 ^ (1u << k4);
                            int s34 = s3 * s4;
                            for (const auto& tup : vlist) {
                                int k1, k2; double val; std::tie(k1, k2, val) = tup;
                                if (k1 == k3 && k2 == k4) { h_diag[bs][is] += val; continue; }
                                if ((d2 & (1u << k1)) || (d2 & (1u << k2))) continue;
                                int s2 = fermion_sign_below(d2, k2); uint32_t d3 = d2 | (1u << k2);
                                int s1 = fermion_sign_below(d3, k1); uint32_t d4 = d3 | (1u << k1);
                                auto it = dmap.find(d4);
                                if (it != dmap.end()) local_t[it->second.first].push_back({is, it->second.second, s34 * s2 * s1 * val});
                            }
                        }
                    }
                }
                for (auto& lkv : local_t) {
                    auto& vec = lkv.second;
                    std::sort(vec.begin(), vec.end(), [](const TwoBodySparse& x, const TwoBodySparse& y) {
                        return (x.dst != y.dst) ? (x.dst < y.dst) : (x.src < y.src);
                    });
                    #pragma omp critical
                    { h_trans[{lkv.first, bs}] = std::move(vec); }
                }
            }
        }
    }

    void precompute_pn_jumps(const std::vector<SntInteraction::PnChannel>& chs, bool is_proton) {
        int nb = (int)blocks.size();
        pn_jumps.assign(chs.size(), std::vector<std::vector<JumpList>>(nb));
        std::map<std::pair<int,int>, std::vector<int>> mp_blks;
        for (int b = 0; b < nb; ++b) mp_blks[{blocks[b].twoM, blocks[b].par}].push_back(b);

        #pragma omp parallel for schedule(dynamic, 1)
        for (int ci = 0; ci < (int)chs.size(); ++ci) {
            size_t c = (size_t)ci;
            const auto& ops = is_proton ? chs[c].p_ops : chs[c].n_ops;
            int n_op = (int)ops.size();
            int dM = is_proton ? chs[c].dtwoM : -chs[c].dtwoM;
            int dP = chs[c].dpar;
            std::vector<std::vector<std::pair<int,int>>> by_k2(n_mstates);
            for (int op_i = 0; op_i < n_op; ++op_i)
                by_k2[ops[op_i].second].emplace_back(ops[op_i].first, op_i);

            for (int bs = 0; bs < nb; ++bs) {
                auto it_dsts = mp_blks.find({blocks[bs].twoM + dM, blocks[bs].par * dP});
                if (it_dsts == mp_blks.end()) continue;
                std::unordered_map<uint32_t, std::pair<int,int>> dmap;
                for (int bd : it_dsts->second)
                    for (int i = 0; i < (int)blocks[bd].dets.size(); ++i) dmap[blocks[bd].dets[i]] = {bd, i};

                std::map<int, std::vector<OneBodyJump>> per_bd;
                const auto& sblk = blocks[bs];
                for (int is = 0; is < (int)sblk.dets.size(); ++is) {
                    uint32_t d = sblk.dets[is], tmp = d;
                    while (tmp) {
                        int k2 = __builtin_ctz(tmp); tmp &= tmp - 1;
                        if (by_k2[k2].empty()) continue;
                        int s2 = fermion_sign_below(d, k2); uint32_t d1 = d ^ (1u << k2);
                        for (const auto& pr : by_k2[k2]) {
                            int k1 = pr.first, op_i = pr.second;
                            if (d1 & (1u << k1)) continue;
                            int s1 = fermion_sign_below(d1, k1); uint32_t d2 = d1 | (1u << k1);
                            auto it = dmap.find(d2);
                            if (it != dmap.end())
                                per_bd[it->second.first].push_back({op_i, is, it->second.second, (double)(s1 * s2)});
                        }
                    }
                }
                for (auto& kv : per_bd) {
                    JumpList jl;
                    jl.src_blk = bs;
                    if (is_proton) {
                        jl.jumps = std::move(kv.second);
                        std::sort(jl.jumps.begin(), jl.jumps.end(), [](const OneBodyJump& a, const OneBodyJump& b) {
                            return std::tie(a.dst, a.op_idx, a.src) < std::tie(b.dst, b.op_idx, b.src);
                        });
                    } else {
                        jl.by_op.resize(n_op);
                        for (const auto& j : kv.second) jl.by_op[j.op_idx].push_back({j.src, j.dst, j.phase});
                    }
                    pn_jumps[c][kv.first].push_back(std::move(jl));
                }
            }
        }
    }
};

struct Sector { int bp, bn; size_t offset; int Dp, Dn; };

// Precompiled flat matvec plan per destination sector (zero map lookups inside apply_H!)
struct SectorHPlan {
    struct LikeTask { size_t src_off; int src_Dn; const std::vector<TwoBodySparse>* trs; };
    struct PnTask {
        size_t src_off; int src_Dn;
        int Np_op, Nn_op;
        const double* W;
        const std::vector<OneBodyJump>* pj;
        const std::vector<std::vector<TwoBodySparse>>* nj_by_op;
    };
    std::vector<LikeTask> pp_tasks, nn_tasks;
    std::vector<PnTask> pn_tasks;
};

struct SectorBasis {
    int twoM, par, max_t;
    size_t dim = 0;
    std::vector<Sector> sectors;
    std::map<std::pair<int,int>, int> pair2sec;
    std::vector<SectorHPlan> hplan;

    void build(const SntInteraction& inter, const SpeciesSpace& sp, const SpeciesSpace& sn,
               int twoM_, int par_, int max_t_) {
        twoM = twoM_; par = par_; max_t = max_t_;
        dim = 0; sectors.clear(); pair2sec.clear(); hplan.clear();
        for (int bp = 0; bp < (int)sp.blocks.size(); ++bp)
        for (int bn = 0; bn < (int)sn.blocks.size(); ++bn) {
            if (sp.blocks[bp].twoM + sn.blocks[bn].twoM != twoM) continue;
            if (sp.blocks[bp].par * sn.blocks[bn].par != par) continue;
            if (sp.blocks[bp].t + sn.blocks[bn].t > max_t) continue;
            int Dp = (int)sp.blocks[bp].dets.size(), Dn = (int)sn.blocks[bn].dets.size();
            if (Dp == 0 || Dn == 0) continue;
            pair2sec[{bp, bn}] = (int)sectors.size();
            sectors.push_back({bp, bn, dim, Dp, Dn});
            dim += (size_t)Dp * Dn;
        }
        // Precompile flat H plan!
        hplan.resize(sectors.size());
        for (size_t sd = 0; sd < sectors.size(); ++sd) {
            int bp_d = sectors[sd].bp, bn_d = sectors[sd].bn;
            auto& pl = hplan[sd];
            for (int bp_s = 0; bp_s < (int)sp.blocks.size(); ++bp_s) {
                auto it_sec = pair2sec.find({bp_s, bn_d});
                if (it_sec == pair2sec.end()) continue;
                auto it_tr = sp.h_trans.find({bp_d, bp_s});
                if (it_tr != sp.h_trans.end())
                    pl.pp_tasks.push_back({sectors[it_sec->second].offset, sectors[it_sec->second].Dn, &it_tr->second});
            }
            for (int bn_s = 0; bn_s < (int)sn.blocks.size(); ++bn_s) {
                auto it_sec = pair2sec.find({bp_d, bn_s});
                if (it_sec == pair2sec.end()) continue;
                auto it_tr = sn.h_trans.find({bn_d, bn_s});
                if (it_tr != sn.h_trans.end())
                    pl.nn_tasks.push_back({sectors[it_sec->second].offset, sectors[it_sec->second].Dn, &it_tr->second});
            }
            for (size_t c = 0; c < inter.pn_channels.size(); ++c) {
                const auto& pjl_list = sp.pn_jumps[c][bp_d];
                const auto& njl_list = sn.pn_jumps[c][bn_d];
                if (pjl_list.empty() || njl_list.empty()) continue;
                const auto& ch = inter.pn_channels[c];
                for (const auto& pjl : pjl_list)
                for (const auto& njl : njl_list) {
                    auto it_sec = pair2sec.find({pjl.src_blk, njl.src_blk});
                    if (it_sec == pair2sec.end()) continue;
                    pl.pn_tasks.push_back({
                        sectors[it_sec->second].offset, sectors[it_sec->second].Dn,
                        (int)ch.p_ops.size(), (int)ch.n_ops.size(), ch.W.data(),
                        &pjl.jumps, &njl.by_op
                    });
                }
            }
        }
    }
};

static void apply_H(const SpeciesSpace& sp, const SpeciesSpace& sn,
                    const SectorBasis& bas, const double* x, double* y) {
    int nsec = (int)bas.sectors.size();
    // Special fast path when nsec == 1 (pure neutron chains like Ni, Ca: parallelize H_nn over dst chunks!)
    if (nsec == 1 && bas.dim >= 4096) {
        const auto& dst = bas.sectors[0];
        const auto& pl = bas.hplan[0];
        int Dp = dst.Dp, Dn = dst.Dn;
        double* yd = y + dst.offset;
        const double* xd = x + dst.offset;
        const double* dp_diag = sp.h_diag[dst.bp].data();
        const double* dn_diag = sn.h_diag[dst.bn].data();
        #pragma omp parallel for schedule(static)
        for (int in = 0; in < Dn; ++in) {
            for (int ip = 0; ip < Dp; ++ip)
                yd[(size_t)ip * Dn + in] = (dp_diag[ip] + dn_diag[in]) * xd[(size_t)ip * Dn + in];
        }
        // pp_tasks (if any)
        for (const auto& t : pl.pp_tasks) {
            const double* xs = x + t.src_off;
            for (const auto& tr : *t.trs) {
                const double* xr = xs + (size_t)tr.src * Dn;
                double* yr = yd + (size_t)tr.dst * Dn;
                double v = tr.val;
                #pragma omp parallel for schedule(static)
                for (int in = 0; in < Dn; ++in) yr[in] += v * xr[in];
            }
        }
        // nn_tasks (trs is sorted by dst! Split dst across threads with zero races!)
        for (const auto& t : pl.nn_tasks) {
            const double* xs = x + t.src_off;
            int Dn_s = t.src_Dn;
            const auto& trs = *t.trs;
            if (trs.empty()) continue;
            int nthr = omp_get_max_threads();
            #pragma omp parallel num_threads(nthr)
            {
                int tid = omp_get_thread_num();
                int nt = omp_get_num_threads();
                int d_lo = (Dn * tid) / nt;
                int d_hi = (Dn * (tid + 1)) / nt;
                auto it0 = std::lower_bound(trs.begin(), trs.end(), d_lo,
                    [](const TwoBodySparse& e, int val) { return e.dst < val; });
                auto it1 = std::lower_bound(trs.begin(), trs.end(), d_hi,
                    [](const TwoBodySparse& e, int val) { return e.dst < val; });
                for (int ip = 0; ip < Dp; ++ip) {
                    const double* xr = xs + (size_t)ip * Dn_s;
                    double* yr = yd + (size_t)ip * Dn;
                    for (auto it = it0; it != it1; ++it) yr[it->dst] += it->val * xr[it->src];
                }
            }
        }
        return;
    }

    bool do_par = (bas.dim >= 8192 && nsec > 1);
    #pragma omp parallel if(do_par)
    {
        std::vector<double> G_buf, A_buf;
        std::vector<int> active_a;
        active_a.reserve(64);
        #pragma omp for schedule(dynamic, 1)
        for (int sd = 0; sd < nsec; ++sd) {
            const auto& dst = bas.sectors[sd];
            const auto& pl = bas.hplan[sd];
            int Dp = dst.Dp, Dn = dst.Dn;
            double* yd = y + dst.offset;

            // 1. Diagonal
            const double* xd_self = x + dst.offset;
            const double* dp_diag = sp.h_diag[dst.bp].data();
            const double* dn_diag = sn.h_diag[dst.bn].data();
            for (int ip = 0; ip < Dp; ++ip) {
                double ep = dp_diag[ip];
                const double* xr = xd_self + (size_t)ip * Dn;
                double* yr = yd + (size_t)ip * Dn;
                for (int in = 0; in < Dn; ++in) yr[in] = (ep + dn_diag[in]) * xr[in];
            }

            // 2. H_pp
            for (const auto& t : pl.pp_tasks) {
                const double* xs = x + t.src_off;
                for (const auto& tr : *t.trs) {
                    const double* xr = xs + (size_t)tr.src * Dn;
                    double* yr = yd + (size_t)tr.dst * Dn;
                    double v = tr.val;
                    for (int in = 0; in < Dn; ++in) yr[in] += v * xr[in];
                }
            }

            // 3. H_nn (L2-cache tiled over transitions so trs is streamed from DRAM ONCE!)
            for (const auto& t : pl.nn_tasks) {
                const double* xs = x + t.src_off;
                int Dn_s = t.src_Dn;
                const auto& trs = *t.trs;
                const size_t ntr = trs.size();
                constexpr size_t TILE = 4096;
                for (size_t t0 = 0; t0 < ntr; t0 += TILE) {
                    size_t t1 = std::min(t0 + TILE, ntr);
                    for (int ip = 0; ip < Dp; ++ip) {
                        const double* xr = xs + (size_t)ip * Dn_s;
                        double* yr = yd + (size_t)ip * Dn;
                        for (size_t k = t0; k < t1; ++k) yr[trs[k].dst] += trs[k].val * xr[trs[k].src];
                    }
                }
            }

            // 4. H_pn (L2-cache resident: 1D A_b buffer of size Dn_s!)
            for (const auto& t : pl.pn_tasks) {
                const double* xs = x + t.src_off;
                int Dn_s = t.src_Dn;
                int Np_op = t.Np_op, Nn_op = t.Nn_op;
                if (G_buf.size() < (size_t)Np_op * Dn_s) G_buf.resize((size_t)Np_op * Dn_s);
                if (A_buf.size() < (size_t)Dn_s) A_buf.resize((size_t)Dn_s);
                const auto& pj = *t.pj;
                const auto& nj_by_op = *t.nj_by_op;
                const double* W = t.W;

                size_t pi = 0;
                while (pi < pj.size()) {
                    int ip_d = pj[pi].dst;
                    size_t pi_end = pi;
                    while (pi_end < pj.size() && pj[pi_end].dst == ip_d) ++pi_end;
                    active_a.clear();
                    for (size_t k = pi; k < pi_end; ++k) {
                        int a = pj[k].op_idx;
                        if (active_a.empty() || active_a.back() != a) {
                            active_a.push_back(a);
                            std::memset(G_buf.data() + (size_t)a * Dn_s, 0, sizeof(double) * Dn_s);
                        }
                        const double* xr = xs + (size_t)pj[k].src * Dn_s;
                        double ph = pj[k].phase;
                        double* gr = G_buf.data() + (size_t)a * Dn_s;
                        for (int in = 0; in < Dn_s; ++in) gr[in] += ph * xr[in];
                    }
                    double* yr = yd + (size_t)ip_d * Dn;
                    for (int b = 0; b < Nn_op; ++b) {
                        const auto& njb = nj_by_op[b];
                        if (njb.empty()) continue;
                        bool any_w = false;
                        for (int a : active_a) if (W[(size_t)a * Nn_op + b] != 0.0) { any_w = true; break; }
                        if (!any_w) continue;
                        bool first = true;
                        for (int a : active_a) {
                            double wab = W[(size_t)a * Nn_op + b];
                            if (wab == 0.0) continue;
                            const double* gr = G_buf.data() + (size_t)a * Dn_s;
                            if (first) {
                                for (int in = 0; in < Dn_s; ++in) A_buf[in] = wab * gr[in];
                                first = false;
                            } else {
                                for (int in = 0; in < Dn_s; ++in) A_buf[in] += wab * gr[in];
                            }
                        }
                        for (const auto& jn : njb) yr[jn.dst] += jn.val * A_buf[jn.src];
                    }
                    pi = pi_end;
                }
            }
        }
    }
}

struct OneBodyOpM {
    struct Elem { int k1, k2; double val; };
    std::vector<Elem> p_elems, n_elems;
};

// Precompiled flat 1-body transition plan (50x faster than on-the-fly det2idx lookup in FTLM!)
struct OneBodyPlan {
    struct PTask { size_t src_off, dst_off; int Dn; std::vector<TwoBodySparse> trs; };
    struct NTask { size_t src_off, dst_off; int Dp, Dn_s, Dn_d; std::vector<TwoBodySparse> trs; };
    std::vector<PTask> p_tasks;
    std::vector<NTask> n_tasks;
    size_t dst_dim = 0;

    void build(const SpeciesSpace& sp, const SpeciesSpace& sn,
               const SectorBasis& bsrc, const SectorBasis& bdst, const OneBodyOpM& op) {
        p_tasks.clear(); n_tasks.clear(); dst_dim = bdst.dim;
        if (bsrc.dim == 0 || bdst.dim == 0) return;
        if (!op.p_elems.empty()) {
            std::vector<std::vector<std::pair<int,double>>> by_k2(sp.n_mstates);
            for (const auto& e : op.p_elems) by_k2[e.k2].emplace_back(e.k1, e.val);
            // Precompute per-proton-block transitions (bp_s -> bp_d) once!
            std::map<std::pair<int,int>, std::vector<TwoBodySparse>> p_blk_trs;
            for (int bp_s = 0; bp_s < (int)sp.blocks.size(); ++bp_s) {
                const auto& sblk = sp.blocks[bp_s];
                for (int is = 0; is < (int)sblk.dets.size(); ++is) {
                    uint32_t d = sblk.dets[is], tmp = d;
                    while (tmp) {
                        int k2 = __builtin_ctz(tmp); tmp &= tmp - 1;
                        if (by_k2[k2].empty()) continue;
                        int s2 = fermion_sign_below(d, k2); uint32_t d1 = d ^ (1u << k2);
                        for (const auto& pr : by_k2[k2]) {
                            int k1 = pr.first; double v = pr.second;
                            if (d1 & (1u << k1)) continue;
                            int s1 = fermion_sign_below(d1, k1); uint32_t d2 = d1 | (1u << k1);
                            for (int bp_d = 0; bp_d < (int)sp.blocks.size(); ++bp_d) {
                                auto it = sp.blocks[bp_d].det2idx.find(d2);
                                if (it != sp.blocks[bp_d].det2idx.end()) {
                                    p_blk_trs[{bp_s, bp_d}].push_back({is, it->second, s1 * s2 * v});
                                    break;
                                }
                            }
                        }
                    }
                }
            }
            for (const auto& sec_s : bsrc.sectors) {
                for (const auto& sec_d : bdst.sectors) {
                    if (sec_d.bn != sec_s.bn) continue;
                    auto it = p_blk_trs.find({sec_s.bp, sec_d.bp});
                    if (it != p_blk_trs.end() && !it->second.empty())
                        p_tasks.push_back({sec_s.offset, sec_d.offset, sec_s.Dn, it->second});
                }
            }
        }
        if (!op.n_elems.empty()) {
            std::vector<std::vector<std::pair<int,double>>> by_k2(sn.n_mstates);
            for (const auto& e : op.n_elems) by_k2[e.k2].emplace_back(e.k1, e.val);
            std::map<std::pair<int,int>, std::vector<TwoBodySparse>> n_blk_trs;
            for (int bn_s = 0; bn_s < (int)sn.blocks.size(); ++bn_s) {
                const auto& sblk = sn.blocks[bn_s];
                for (int is = 0; is < (int)sblk.dets.size(); ++is) {
                    uint32_t d = sblk.dets[is], tmp = d;
                    while (tmp) {
                        int k2 = __builtin_ctz(tmp); tmp &= tmp - 1;
                        if (by_k2[k2].empty()) continue;
                        int s2 = fermion_sign_below(d, k2); uint32_t d1 = d ^ (1u << k2);
                        for (const auto& pr : by_k2[k2]) {
                            int k1 = pr.first; double v = pr.second;
                            if (d1 & (1u << k1)) continue;
                            int s1 = fermion_sign_below(d1, k1); uint32_t d2 = d1 | (1u << k1);
                            for (int bn_d = 0; bn_d < (int)sn.blocks.size(); ++bn_d) {
                                auto it = sn.blocks[bn_d].det2idx.find(d2);
                                if (it != sn.blocks[bn_d].det2idx.end()) {
                                    n_blk_trs[{bn_s, bn_d}].push_back({is, it->second, s1 * s2 * v});
                                    break;
                                }
                            }
                        }
                    }
                }
            }
            for (const auto& sec_s : bsrc.sectors) {
                for (const auto& sec_d : bdst.sectors) {
                    if (sec_d.bp != sec_s.bp) continue;
                    auto it = n_blk_trs.find({sec_s.bn, sec_d.bn});
                    if (it != n_blk_trs.end() && !it->second.empty())
                        n_tasks.push_back({sec_s.offset, sec_d.offset, sec_s.Dp, sec_s.Dn, sec_d.Dn, it->second});
                }
            }
        }
    }

    void apply(const double* x, double* y) const {
        std::memset(y, 0, sizeof(double) * dst_dim);
        for (const auto& t : p_tasks) {
            const double* xs = x + t.src_off;
            double* yd = y + t.dst_off;
            int Dn = t.Dn;
            for (const auto& tr : t.trs) {
                const double* xr = xs + (size_t)tr.src * Dn;
                double* yr = yd + (size_t)tr.dst * Dn;
                double v = tr.val;
                for (int in = 0; in < Dn; ++in) yr[in] += v * xr[in];
            }
        }
        for (const auto& t : n_tasks) {
            const double* xs = x + t.src_off;
            double* yd = y + t.dst_off;
            for (int ip = 0; ip < t.Dp; ++ip) {
                const double* xr = xs + (size_t)ip * t.Dn_s;
                double* yr = yd + (size_t)ip * t.Dn_d;
                for (const auto& tr : t.trs) yr[tr.dst] += tr.val * xr[tr.src];
            }
        }
    }
};

static void apply_1b(const SpeciesSpace& sp, const SpeciesSpace& sn,
                     const SectorBasis& bsrc, const SectorBasis& bdst,
                     const OneBodyOpM& op, const double* x, double* y) {
    std::memset(y, 0, sizeof(double) * bdst.dim);
    if (!op.p_elems.empty()) {
        std::vector<std::vector<std::pair<int,double>>> by_k2(sp.n_mstates);
        for (const auto& e : op.p_elems) by_k2[e.k2].emplace_back(e.k1, e.val);
        for (const auto& sec_s : bsrc.sectors) {
            int bp_s = sec_s.bp, bn = sec_s.bn, Dn = sec_s.Dn;
            const auto& sblk = sp.blocks[bp_s];
            const double* xs = x + sec_s.offset;
            for (int is = 0; is < sec_s.Dp; ++is) {
                uint32_t d = sblk.dets[is];
                const double* xr = xs + (size_t)is * Dn;
                uint32_t tmp = d;
                while (tmp) {
                    int k2 = __builtin_ctz(tmp); tmp &= tmp - 1;
                    if (by_k2[k2].empty()) continue;
                    int s2 = fermion_sign_below(d, k2); uint32_t d1 = d ^ (1u << k2);
                    for (const auto& pr : by_k2[k2]) {
                        int k1 = pr.first; double v = pr.second;
                        if (d1 & (1u << k1)) continue;
                        int s1 = fermion_sign_below(d1, k1); uint32_t d2 = d1 | (1u << k1);
                        for (int bp_d = 0; bp_d < (int)sp.blocks.size(); ++bp_d) {
                            auto it_sec = bdst.pair2sec.find({bp_d, bn});
                            if (it_sec == bdst.pair2sec.end()) continue;
                            auto it_d = sp.blocks[bp_d].det2idx.find(d2);
                            if (it_d == sp.blocks[bp_d].det2idx.end()) continue;
                            double* yr = y + bdst.sectors[it_sec->second].offset + (size_t)it_d->second * Dn;
                            double c = s1 * s2 * v;
                            for (int in = 0; in < Dn; ++in) yr[in] += c * xr[in];
                            break;
                        }
                    }
                }
            }
        }
    }
    if (!op.n_elems.empty()) {
        std::vector<std::vector<std::pair<int,double>>> by_k2(sn.n_mstates);
        for (const auto& e : op.n_elems) by_k2[e.k2].emplace_back(e.k1, e.val);
        for (const auto& sec_s : bsrc.sectors) {
            int bp = sec_s.bp, bn_s = sec_s.bn, Dp = sec_s.Dp, Dn_s = sec_s.Dn;
            const auto& sblk = sn.blocks[bn_s];
            const double* xs = x + sec_s.offset;
            std::map<int, std::vector<TwoBodySparse>> njumps;
            for (int is = 0; is < Dn_s; ++is) {
                uint32_t d = sblk.dets[is], tmp = d;
                while (tmp) {
                    int k2 = __builtin_ctz(tmp); tmp &= tmp - 1;
                    if (by_k2[k2].empty()) continue;
                    int s2 = fermion_sign_below(d, k2); uint32_t d1 = d ^ (1u << k2);
                    for (const auto& pr : by_k2[k2]) {
                        int k1 = pr.first; double v = pr.second;
                        if (d1 & (1u << k1)) continue;
                        int s1 = fermion_sign_below(d1, k1); uint32_t d2 = d1 | (1u << k1);
                        for (int bn_d = 0; bn_d < (int)sn.blocks.size(); ++bn_d) {
                            auto it_sec = bdst.pair2sec.find({bp, bn_d});
                            if (it_sec == bdst.pair2sec.end()) continue;
                            auto it_d = sn.blocks[bn_d].det2idx.find(d2);
                            if (it_d == sn.blocks[bn_d].det2idx.end()) continue;
                            njumps[it_sec->second].push_back({is, it_d->second, s1 * s2 * v});
                            break;
                        }
                    }
                }
            }
            for (const auto& kv : njumps) {
                const auto& sec_d = bdst.sectors[kv.first];
                double* yd = y + sec_d.offset; int Dn_d = sec_d.Dn;
                for (int ip = 0; ip < Dp; ++ip) {
                    const double* xr = xs + (size_t)ip * Dn_s;
                    double* yr = yd + (size_t)ip * Dn_d;
                    for (const auto& tr : kv.second) yr[tr.dst] += tr.val * xr[tr.src];
                }
            }
        }
    }
}

static OneBodyOpM build_Jpm(const SntInteraction& inter, int dir) {
    OneBodyOpM op;
    auto fill = [&](const std::vector<MState>& ms, std::vector<OneBodyOpM::Elem>& out) {
        for (int k2 = 0; k2 < (int)ms.size(); ++k2)
        for (int k1 = 0; k1 < (int)ms.size(); ++k1) {
            if (ms[k1].local_orb != ms[k2].local_orb || ms[k1].twom != ms[k2].twom + 2 * dir) continue;
            double j = 0.5 * ms[k2].twoj, m = 0.5 * ms[k2].twom;
            double v = (dir == +1) ? std::sqrt(j * (j + 1.0) - m * (m + 1.0))
                                   : std::sqrt(j * (j + 1.0) - m * (m - 1.0));
            if (v > 0.0) out.push_back({k1, k2, v});
        }
    };
    fill(inter.mp, op.p_elems); fill(inter.mn, op.n_elems);
    return op;
}

static OneBodyOpM build_M1_op(const SntInteraction& inter, int mu, const std::string& mode,
                              double gl_p, double gl_n, double gs_p, double gs_n) {
    OneBodyOpM op;
    double fac = std::sqrt(3.0 / (4.0 * PI));
    int target_orb = -1, pair_a = -1, pair_b = -1;
    uint32_t orb_set_mask = 0;
    bool use_orb_set = false, orb_set_diag_only = false;
    if (mode.rfind("orb:", 0) == 0) target_orb = std::stoi(mode.substr(4));
    if (mode.rfind("pair:", 0) == 0) {
        size_t comma = mode.find(',');
        pair_a = std::stoi(mode.substr(5, comma - 5));
        pair_b = std::stoi(mode.substr(comma + 1));
    }
    if (mode.rfind("orbs:", 0) == 0 || mode.rfind("diag_orbs:", 0) == 0) {
        use_orb_set = true;
        orb_set_diag_only = (mode.rfind("diag_orbs:", 0) == 0);
        std::string rest = mode.substr(orb_set_diag_only ? 10 : 5);
        std::stringstream ss(rest); std::string tok;
        while (std::getline(ss, tok, '+')) {
            if (!tok.empty()) orb_set_mask |= (1u << std::stoi(tok));
        }
    }
    auto fill = [&](const std::vector<MState>& ms, int species, std::vector<OneBodyOpM::Elem>& out) {
        double gl = (species == 0) ? gl_p : gl_n;
        double gs = (species == 0) ? gs_p : gs_n;
        if ((mode == "p" || mode == "sp") && species != 0) return;
        if (mode == "n" && species != 1) return;
        if (mode == "l") gs = 0.0;
        if (mode == "s" || mode == "sp") gl = 0.0;
        for (int k1 = 0; k1 < (int)ms.size(); ++k1)
        for (int k2 = 0; k2 < (int)ms.size(); ++k2) {
            if (ms[k1].twom != ms[k2].twom + 2 * mu) continue;
            if (ms[k1].n != ms[k2].n || ms[k1].l != ms[k2].l) continue;
            bool is_diag = (ms[k1].orb_idx == ms[k2].orb_idx);
            if ((mode == "diag" || orb_set_diag_only) && !is_diag) continue;
            if (mode == "sf" && is_diag) continue;
            int id1 = inter.orbs[ms[k1].orb_idx].id, id2 = inter.orbs[ms[k2].orb_idx].id;
            if (target_orb > 0 && !(id1 == target_orb && id2 == target_orb)) continue;
            if (pair_a > 0 && !((id1 == pair_a && id2 == pair_b) || (id1 == pair_b && id2 == pair_a))) continue;
            if (use_orb_set && (!((orb_set_mask >> id1) & 1u) || !((orb_set_mask >> id2) & 1u))) continue;
            double lr = l_redmat(ms[k1].n, ms[k1].l, ms[k1].twoj, ms[k2].n, ms[k2].l, ms[k2].twoj);
            double sr = s_redmat(ms[k1].n, ms[k1].l, ms[k1].twoj, ms[k2].n, ms[k2].l, ms[k2].twoj);
            double rme = fac * (gl * lr + gs * sr);
            if (std::abs(rme) < 1e-14) continue;
            double me = clebsch(ms[k2].twoj, ms[k2].twom, 2, 2 * mu, ms[k1].twoj, ms[k1].twom)
                        / std::sqrt(ms[k1].twoj + 1.0) * rme;
            if (std::abs(me) > 1e-14) out.push_back({k1, k2, me});
        }
    };
    fill(inter.mp, 0, op.p_elems); fill(inter.mn, 1, op.n_elems);
    return op;
}

static inline double vec_dot(size_t n, const double* a, const double* b) {
    double s = 0.0;
    if (n >= 16384) {
        #pragma omp parallel for reduction(+:s) schedule(static)
        for (size_t i = 0; i < n; ++i) s += a[i] * b[i];
    } else {
        for (size_t i = 0; i < n; ++i) s += a[i] * b[i];
    }
    return s;
}

static void diag_sym(int n, std::vector<double>& A, std::vector<double>& W) {
    W.resize(n);
    int lwork = -1, liwork = -1, info = 0; double wkopt; int iwkopt;
    dsyevd_("V", "U", &n, A.data(), &n, W.data(), &wkopt, &lwork, &iwkopt, &liwork, &info);
    lwork = (int)wkopt + 1; liwork = iwkopt + 1;
    std::vector<double> work(lwork); std::vector<int> iwork(liwork);
    dsyevd_("V", "U", &n, A.data(), &n, W.data(), work.data(), &lwork, iwork.data(), &liwork, &info);
    if (info != 0) { std::cerr << "dsyevd failed: info=" << info << "\n"; std::exit(1); }
}

// BLAS dgemv 2-pass reorthogonalization against contiguous column-major Q (D x ncols)
static void reorth_blas(int D, int ncols, const double* Q, double* w, std::vector<double>& h) {
    if (ncols <= 0) return;
    h.resize(ncols);
    int inc = 1; double one = 1.0, zero = 0.0, mone = -1.0;
    for (int pass = 0; pass < 2; ++pass) {
        dgemv_("T", &D, &ncols, &one, Q, &D, w, &inc, &zero, h.data(), &inc);
        dgemv_("N", &D, &ncols, &mone, Q, &D, h.data(), &inc, &one, w, &inc);
    }
}

static void lanczos_eig(const SpeciesSpace& sp, const SpeciesSpace& sn,
                        const SectorBasis& bas, int n_eig, int max_iter,
                        std::vector<double>& evals, std::vector<std::vector<double>>& evecs) {
    size_t D = bas.dim;
    int m = std::min((int)D, max_iter);
    std::vector<double> Q((size_t)D * m);
    uint64_t rng = 0x123456789abcdefULL ^ (uint64_t)D;
    for (size_t i = 0; i < D; ++i) {
        rng = rng * 6364136223846793005ULL + 1442695040888963407ULL;
        Q[i] = ((double)(int64_t)(rng >> 11) / (double)(1ULL << 53));
    }
    double nrm = std::sqrt(vec_dot(D, Q.data(), Q.data()));
    for (size_t i = 0; i < D; ++i) Q[i] /= nrm;

    std::vector<double> alpha, beta, w(D), h;
    int actual_m = 0;
    for (int k = 0; k < m; ++k) {
        const double* qk = Q.data() + (size_t)k * D;
        apply_H(sp, sn, bas, qk, w.data());
        double a = vec_dot(D, qk, w.data());
        alpha.push_back(a);
        reorth_blas((int)D, k + 1, Q.data(), w.data(), h);
        double b = std::sqrt(vec_dot(D, w.data(), w.data()));
        actual_m = k + 1;
        if (b < 1e-12 || actual_m == m) break;
        beta.push_back(b);
        double* qnext = Q.data() + (size_t)(k + 1) * D;
        double invb = 1.0 / b;
        if (D >= 16384) {
            #pragma omp parallel for schedule(static)
            for (size_t i = 0; i < D; ++i) qnext[i] = w[i] * invb;
        } else {
            for (size_t i = 0; i < D; ++i) qnext[i] = w[i] * invb;
        }
    }
    std::vector<double> T((size_t)actual_m * actual_m, 0.0), W;
    for (int i = 0; i < actual_m; ++i) {
        T[(size_t)i * actual_m + i] = alpha[i];
        if (i + 1 < actual_m) { T[(size_t)i * actual_m + i + 1] = beta[i]; T[(size_t)(i + 1) * actual_m + i] = beta[i]; }
    }
    diag_sym(actual_m, T, W);
    int nout = std::min(n_eig, actual_m);
    evals.assign(W.begin(), W.begin() + nout);
    evecs.assign(nout, std::vector<double>(D, 0.0));
    int Di = (int)D, inc = 1; double one = 1.0, zero = 0.0;
    for (int e = 0; e < nout; ++e) {
        dgemv_("N", &Di, &actual_m, &one, Q.data(), &Di, T.data() + (size_t)e * actual_m, &inc, &zero, evecs[e].data(), &inc);
    }
}

// Lanczos Krylov builder returning Q (D x actual_m), T_evecs U (actual_m x actual_m), and Ritz evals W
static int lanczos_krylov(const SpeciesSpace& sp, const SpeciesSpace& sn,
                          const SectorBasis& bas, const double* v0_norm, int n_lanc,
                          std::vector<double>& Q, std::vector<double>& U, std::vector<double>& W) {
    size_t D = bas.dim;
    int m = std::min((int)D, n_lanc);
    Q.resize((size_t)D * m);
    std::memcpy(Q.data(), v0_norm, sizeof(double) * D);

    std::vector<double> alpha, beta, w(D), h;
    alpha.reserve(m); beta.reserve(m);
    int actual_m = 0;
    for (int k = 0; k < m; ++k) {
        const double* qk = Q.data() + (size_t)k * D;
        apply_H(sp, sn, bas, qk, w.data());
        double a = vec_dot(D, qk, w.data());
        alpha.push_back(a);
        reorth_blas((int)D, k + 1, Q.data(), w.data(), h);
        double b = std::sqrt(vec_dot(D, w.data(), w.data()));
        actual_m = k + 1;
        if (b < 1e-12 || actual_m == m) break;
        beta.push_back(b);
        double* qnext = Q.data() + (size_t)(k + 1) * D;
        double invb = 1.0 / b;
        if (D >= 16384) {
            #pragma omp parallel for schedule(static)
            for (size_t i = 0; i < D; ++i) qnext[i] = w[i] * invb;
        } else {
            for (size_t i = 0; i < D; ++i) qnext[i] = w[i] * invb;
        }
    }
    U.assign((size_t)actual_m * actual_m, 0.0);
    for (int i = 0; i < actual_m; ++i) {
        U[(size_t)i * actual_m + i] = alpha[i];
        if (i + 1 < actual_m) { U[(size_t)i * actual_m + i + 1] = beta[i]; U[(size_t)(i + 1) * actual_m + i] = beta[i]; }
    }
    diag_sym(actual_m, U, W);
    return actual_m;
}

static std::vector<std::pair<double,double>> lanczos_strength(
    const SpeciesSpace& sp, const SpeciesSpace& sn,
    const SectorBasis& bas, const std::vector<double>& v_raw, int n_lanc, double& norm2_out) {
    size_t D = bas.dim;
    norm2_out = vec_dot(D, v_raw.data(), v_raw.data());
    if (norm2_out < 1e-20 || D == 0) return {};

    int m = std::min((int)D, n_lanc);
    std::vector<double> Q((size_t)D * m);
    double invn = 1.0 / std::sqrt(norm2_out);
    for (size_t i = 0; i < D; ++i) Q[i] = v_raw[i] * invn;

    std::vector<double> alpha, beta, w(D), h;
    int actual_m = 0;
    for (int k = 0; k < m; ++k) {
        const double* qk = Q.data() + (size_t)k * D;
        apply_H(sp, sn, bas, qk, w.data());
        double a = vec_dot(D, qk, w.data());
        alpha.push_back(a);
        reorth_blas((int)D, k + 1, Q.data(), w.data(), h);
        double b = std::sqrt(vec_dot(D, w.data(), w.data()));
        actual_m = k + 1;
        if (b < 1e-12 || actual_m == m) break;
        beta.push_back(b);
        double* qnext = Q.data() + (size_t)(k + 1) * D;
        double invb = 1.0 / b;
        if (D >= 16384) {
            #pragma omp parallel for schedule(static)
            for (size_t i = 0; i < D; ++i) qnext[i] = w[i] * invb;
        } else {
            for (size_t i = 0; i < D; ++i) qnext[i] = w[i] * invb;
        }
    }
    std::vector<double> T((size_t)actual_m * actual_m, 0.0), W;
    for (int i = 0; i < actual_m; ++i) {
        T[(size_t)i * actual_m + i] = alpha[i];
        if (i + 1 < actual_m) { T[(size_t)i * actual_m + i + 1] = beta[i]; T[(size_t)(i + 1) * actual_m + i] = beta[i]; }
    }
    diag_sym(actual_m, T, W);
    std::vector<std::pair<double,double>> poles;
    poles.reserve(actual_m);
    for (int k = 0; k < actual_m; ++k) {
        double c0 = T[(size_t)k * actual_m + 0];
        double wt = norm2_out * c0 * c0;
        if (wt > 1e-18) poles.emplace_back(W[k], wt);
    }
    return poles;
}

static double compute_J2(const SpeciesSpace& sp, const SpeciesSpace& sn,
                         const SectorBasis& bas, const SectorBasis& bas_plus,
                         const OneBodyOpM& Jplus, const double* psi, std::vector<double>& tmp) {
    double M = 0.5 * bas.twoM;
    double j2 = M * (M + 1.0);
    if (bas_plus.dim > 0) {
        tmp.resize(bas_plus.dim);
        apply_1b(sp, sn, bas, bas_plus, Jplus, psi, tmp.data());
        j2 += vec_dot(bas_plus.dim, tmp.data(), tmp.data());
    }
    return j2;
}

static void purify_spins(const SpeciesSpace& sp, const SpeciesSpace& sn,
                         const SectorBasis& bas, const SectorBasis& bas_plus,
                         const OneBodyOpM& Jplus,
                         std::vector<double>& evals, std::vector<std::vector<double>>& evecs,
                         std::vector<double>& twoJ_out) {
    int n = (int)evals.size();
    twoJ_out.assign(n, 0.0);
    double M = 0.5 * bas.twoM;
    int i = 0;
    while (i < n) {
        int j = i + 1;
        while (j < n && std::abs(evals[j] - evals[i]) < 1e-5) ++j;
        int deg = j - i;
        if (deg == 1) {
            std::vector<double> tmp;
            double j2 = compute_J2(sp, sn, bas, bas_plus, Jplus, evecs[i].data(), tmp);
            double Jval = 0.5 * (-1.0 + std::sqrt(std::max(0.0, 1.0 + 4.0 * j2)));
            twoJ_out[i] = std::round(2.0 * Jval);
        } else {
            std::vector<std::vector<double>> jpv(deg);
            for (int a = 0; a < deg; ++a) {
                if (bas_plus.dim > 0) {
                    jpv[a].resize(bas_plus.dim);
                    apply_1b(sp, sn, bas, bas_plus, Jplus, evecs[i + a].data(), jpv[a].data());
                }
            }
            std::vector<double> J2mat((size_t)deg * deg, 0.0), W;
            for (int a = 0; a < deg; ++a)
            for (int b = 0; b < deg; ++b) {
                double v = (a == b) ? M * (M + 1.0) : 0.0;
                if (bas_plus.dim > 0) v += vec_dot(bas_plus.dim, jpv[a].data(), jpv[b].data());
                J2mat[(size_t)b * deg + a] = v;
            }
            diag_sym(deg, J2mat, W);
            std::vector<std::vector<double>> new_vecs(deg, std::vector<double>(bas.dim, 0.0));
            for (int a = 0; a < deg; ++a) {
                for (int b = 0; b < deg; ++b) {
                    double c = J2mat[(size_t)a * deg + b];
                    for (size_t k = 0; k < bas.dim; ++k) new_vecs[a][k] += c * evecs[i + b][k];
                }
                double Jval = 0.5 * (-1.0 + std::sqrt(std::max(0.0, 1.0 + 4.0 * W[a])));
                twoJ_out[i + a] = std::round(2.0 * Jval);
            }
            for (int a = 0; a < deg; ++a) evecs[i + a] = std::move(new_vecs[a]);
        }
        i = j;
    }
}

static std::vector<double> compute_occ(const SntInteraction& inter, const SpeciesSpace& sp,
                                       const SpeciesSpace& sn, const SectorBasis& bas, const double* psi) {
    std::vector<double> occ(inter.n_jorb_p + inter.n_jorb_n, 0.0);
    for (const auto& sec : bas.sectors) {
        const auto& pblk = sp.blocks[sec.bp];
        const auto& nblk = sn.blocks[sec.bn];
        const double* xs = psi + sec.offset;
        for (int ip = 0; ip < sec.Dp; ++ip) {
            double prow = 0.0;
            const double* xr = xs + (size_t)ip * sec.Dn;
            for (int in = 0; in < sec.Dn; ++in) {
                double w = xr[in] * xr[in]; prow += w;
                uint32_t dn = nblk.dets[in];
                while (dn) { occ[inter.n_jorb_p + inter.mn[__builtin_ctz(dn)].local_orb] += w; dn &= dn - 1; }
            }
            uint32_t dp = pblk.dets[ip];
            while (dp) { occ[inter.mp[__builtin_ctz(dp)].local_orb] += prow; dp &= dp - 1; }
        }
    }
    return occ;
}

int main(int argc, char** argv) {
    init_fact();
    std::string snt_file, out_prefix = "out";
    int np = 0, nn = 0, twoM = 0, par = 1;
    int n_eig = 20, lanc_eig_iter = 150, n_lsf = 150;
    int ftlm_samples = 0;
    std::vector<double> ftlm_temps = {0.5, 0.75, 1.0, 1.25, 1.5, 2.0};
    std::vector<std::pair<double,double>> ftlm_exwins = {{2.0, 4.0}, {4.0, 6.0}, {6.0, 8.0}, {8.0, 10.0}, {3.0, 8.0}};
    double ftlm_dE = 0.1, ftlm_Emax = 12.0;
    int lsf_max_states = 999999;
    double lsf_ex_min = -1.0, lsf_ex_max = 1e9;
    int max_t = 999;
    double alpha_pn = 1.0;
    double gl_p = 1.0, gl_n = 0.0, gs_p = 5.5856947 * 0.7, gs_n = -3.8260855 * 0.7;
    bool exact_diag = false, benchmark_ne20 = false, dump_discrete_bm1 = false;
    std::vector<std::string> modes = {"tot"};
    std::vector<std::pair<int,int>> max_occ_p_arg, max_occ_n_arg, min_occ_p_arg, min_occ_n_arg;
    std::vector<int> exc_orbs;

    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto next = [&]() { return std::string(argv[++i]); };
        if (a == "--snt") snt_file = next();
        else if (a == "--np") np = std::stoi(next());
        else if (a == "--nn") nn = std::stoi(next());
        else if (a == "--twoM") twoM = std::stoi(next());
        else if (a == "--par") par = std::stoi(next());
        else if (a == "--neig") n_eig = std::stoi(next());
        else if (a == "--eig_iter") lanc_eig_iter = std::stoi(next());
        else if (a == "--nlsf") n_lsf = std::stoi(next());
        else if (a == "--ftlm") ftlm_samples = std::stoi(next());
        else if (a == "--lsf_max") lsf_max_states = std::stoi(next());
        else if (a == "--lsf_ex_min") lsf_ex_min = std::stod(next());
        else if (a == "--lsf_ex_max") lsf_ex_max = std::stod(next());
        else if (a == "--alpha_pn") alpha_pn = std::stod(next());
        else if (a == "--gs_quench") { double q = std::stod(next()); gs_p = 5.5856947 * q; gs_n = -3.8260855 * q; }
        else if (a == "--glp") gl_p = std::stod(next());
        else if (a == "--gln") gl_n = std::stod(next());
        else if (a == "--gsp") gs_p = std::stod(next());
        else if (a == "--gsn") gs_n = std::stod(next());
        else if (a == "--tmax") max_t = std::stoi(next());
        else if (a == "--exact") exact_diag = true;
        else if (a == "--bench_ne20") benchmark_ne20 = true;
        else if (a == "--discrete_bm1") dump_discrete_bm1 = true;
        else if (a == "--out") out_prefix = next();
        else if (a == "--modes") {
            modes.clear(); std::stringstream ss(next()); std::string tok;
            while (std::getline(ss, tok, ',')) if (!tok.empty()) modes.push_back(tok);
        } else if (a == "--max_p") {
            std::string s = next(); size_t c = s.find(':');
            max_occ_p_arg.emplace_back(std::stoi(s.substr(0, c)), std::stoi(s.substr(c + 1)));
        } else if (a == "--max_n") {
            std::string s = next(); size_t c = s.find(':');
            max_occ_n_arg.emplace_back(std::stoi(s.substr(0, c)), std::stoi(s.substr(c + 1)));
        } else if (a == "--min_p") {
            std::string s = next(); size_t c = s.find(':');
            min_occ_p_arg.emplace_back(std::stoi(s.substr(0, c)), std::stoi(s.substr(c + 1)));
        } else if (a == "--min_n") {
            std::string s = next(); size_t c = s.find(':');
            min_occ_n_arg.emplace_back(std::stoi(s.substr(0, c)), std::stoi(s.substr(c + 1)));
        } else if (a == "--exc_orb") exc_orbs.push_back(std::stoi(next()));
    }

    double t0 = omp_get_wtime();
    SntInteraction inter;
    inter.load(snt_file, np, nn, alpha_pn);

    std::vector<int> max_p(inter.n_jorb_p), min_p(inter.n_jorb_p, 0), wt_p(inter.n_jorb_p, 0);
    std::vector<int> max_n(inter.n_jorb_n), min_n(inter.n_jorb_n, 0), wt_n(inter.n_jorb_n, 0);
    for (const auto& o : inter.orbs) {
        if (o.species == 0) max_p[o.local_idx] = o.twoj + 1; else max_n[o.local_idx] = o.twoj + 1;
    }
    for (auto pr : max_occ_p_arg) { const auto& o = inter.orbs[pr.first - 1]; if (o.species == 0) max_p[o.local_idx] = pr.second; }
    for (auto pr : max_occ_n_arg) { const auto& o = inter.orbs[pr.first - 1]; if (o.species == 1) max_n[o.local_idx] = pr.second; }
    for (auto pr : min_occ_p_arg) { const auto& o = inter.orbs[pr.first - 1]; if (o.species == 0) min_p[o.local_idx] = pr.second; }
    for (auto pr : min_occ_n_arg) { const auto& o = inter.orbs[pr.first - 1]; if (o.species == 1) min_n[o.local_idx] = pr.second; }
    for (int oid : exc_orbs) { const auto& o = inter.orbs[oid - 1]; if (o.species == 0) wt_p[o.local_idx] = 1; else wt_n[o.local_idx] = 1; }

    SpeciesSpace sp, sn;
    sp.build(inter.mp, np, max_p, min_p, wt_p, max_t);
    sn.build(inter.mn, nn, max_n, min_n, wt_n, max_t);
    sp.precompute_H(inter.mp, inter.spe_p, inter.ob_p, inter.vpp_m);
    sn.precompute_H(inter.mn, inter.spe_n, inter.ob_n, inter.vnn_m);
    sp.precompute_pn_jumps(inter.pn_channels, true);
    sn.precompute_pn_jumps(inter.pn_channels, false);

    SectorBasis bas0, bas_p1, bas_m1;
    bas0.build(inter, sp, sn, twoM, par, max_t);
    bas_p1.build(inter, sp, sn, twoM + 2, par, max_t);
    bas_m1.build(inter, sp, sn, twoM - 2, par, max_t);

    std::cout << std::fixed << std::setprecision(5);
    std::cout << "# snt=" << snt_file << " Z=" << (inter.Z_core + np) << " N=" << (inter.N_core + nn)
              << " twoM=" << twoM << " par=" << (par > 0 ? "+" : "-")
              << " dim=" << bas0.dim << " dim(+1)=" << bas_p1.dim << " dim(-1)=" << bas_m1.dim
              << " alpha_pn=" << alpha_pn << " gsp=" << gs_p << " gsn=" << gs_n
              << " setup_s=" << (omp_get_wtime() - t0) << std::endl;
    if (bas0.dim == 0) return 0;

    // =================== FTLM MODE (Jaklic-Prelovsek Real-Frequency Quasicontinuum M1) ===================
    if (ftlm_samples > 0) {
        double t_ftlm = omp_get_wtime();
        OneBodyOpM Jplus = build_Jpm(inter, +1), Jminus = build_Jpm(inter, -1);
        size_t D = bas0.dim;
        int nT = (int)ftlm_temps.size();
        int nW = (int)ftlm_exwins.size();
        int nM = (int)modes.size();
        int n_orb_tot = inter.n_jorb_p + inter.n_jorb_n;
        // Histogram bins: Eg in [-ftlm_Emax, +ftlm_Emax) with width ftlm_dE
        int nbins = (int)std::round(2.0 * ftlm_Emax / ftlm_dE);
        bool use_sym_m0 = (twoM == 0);

        // First find accurate ground-state energy Egs (and lowest 10 states for E(2+_1)!)
        double Egs = 0.0;
        {
            std::vector<double> ev0; std::vector<std::vector<double>> vec0;
            if (D <= 1500) {
                std::vector<double> Hmat(D * D, 0.0), ei(D, 0.0), col(D, 0.0), W0;
                for (size_t c = 0; c < D; ++c) {
                    ei[c] = 1.0; apply_H(sp, sn, bas0, ei.data(), col.data());
                    std::memcpy(Hmat.data() + c * D, col.data(), sizeof(double) * D); ei[c] = 0.0;
                }
                diag_sym((int)D, Hmat, W0);
                int nout = std::min((int)D, 15);
                ev0.assign(W0.begin(), W0.begin() + nout);
                vec0.resize(nout);
                for (int k = 0; k < nout; ++k)
                    vec0[k].assign(Hmat.begin() + (size_t)k * D, Hmat.begin() + (size_t)(k + 1) * D);
            } else {
                lanczos_eig(sp, sn, bas0, std::min(15, (int)D), std::min(100, (int)D), ev0, vec0);
            }
            Egs = ev0[0];
            std::vector<double> twoJ0;
            purify_spins(sp, sn, bas0, bas_p1, Jplus, ev0, vec0, twoJ0);
            std::ofstream fout(out_prefix + "_states.tsv");
            fout << std::fixed << std::setprecision(6) << "idx\tE\tEx\ttwoJ\tresidual";
            for (const auto& o : inter.orbs) fout << "\tocc_" << o.id;
            fout << "\n";
            for (size_t k = 0; k < ev0.size(); ++k) {
                auto occ = compute_occ(inter, sp, sn, bas0, vec0[k].data());
                fout << k << "\t" << ev0[k] << "\t" << (ev0[k] - Egs) << "\t" << (int)twoJ0[k] << "\t0.0";
                for (double v : occ) fout << "\t" << v;
                fout << "\n";
            }
        }

        // Prebuild all mode operators AND precompile flat OneBodyPlans (50x faster apply_1b!)
        OneBodyPlan Jplus_plan, Jminus_plan;
        Jplus_plan.build(sp, sn, bas0, bas_p1, Jplus);
        if (!use_sym_m0) Jminus_plan.build(sp, sn, bas0, bas_m1, Jminus);

        std::vector<OneBodyPlan> M0_pl(nM), Mp_pl(nM), Mm_pl(nM);
        for (int mi = 0; mi < nM; ++mi) {
            M0_pl[mi].build(sp, sn, bas0, bas0, build_M1_op(inter,  0, modes[mi], gl_p, gl_n, gs_p, gs_n));
            Mp_pl[mi].build(sp, sn, bas0, bas_p1, build_M1_op(inter, +1, modes[mi], gl_p, gl_n, gs_p, gs_n));
            if (!use_sym_m0)
                Mm_pl[mi].build(sp, sn, bas0, bas_m1, build_M1_op(inter, -1, modes[mi], gl_p, gl_n, gs_p, gs_n));
        }

        // Per-sample accumulators (for exact jackknife/SEM error bars!)
        // Z_T[r][t], Ex_T[r][t], occ_T[r][t][orb]
        std::vector<std::vector<double>> Z_T(ftlm_samples, std::vector<double>(nT, 0.0));
        std::vector<std::vector<double>> Ex_T(ftlm_samples, std::vector<double>(nT, 0.0));
        std::vector<std::vector<std::vector<double>>> occ_T(
            ftlm_samples, std::vector<std::vector<double>>(nT, std::vector<double>(n_orb_tot, 0.0)));
        std::vector<std::vector<double>> Z_W(ftlm_samples, std::vector<double>(nW, 0.0));
        std::vector<std::vector<double>> Ex_W(ftlm_samples, std::vector<double>(nW, 0.0));

        // Histograms: hist_T[r][mi][t][bin], hist_W[r][mi][w][bin], sumrule_T[r][mi][t], el_T[r][mi][t]
        std::vector<double> hist_T((size_t)ftlm_samples * nM * nT * nbins, 0.0);
        std::vector<double> hist_W((size_t)ftlm_samples * nM * nW * nbins, 0.0);
        std::vector<double> sr_inel_T((size_t)ftlm_samples * nM * nT, 0.0);
        std::vector<double> sr_el_T((size_t)ftlm_samples * nM * nT, 0.0);
        std::vector<double> sr_inel_W((size_t)ftlm_samples * nM * nW, 0.0);
        auto idxT = [&](int r, int mi, int t, int b) -> size_t {
            return (((size_t)r * nM + mi) * nT + t) * nbins + b;
        };
        auto idxW = [&](int r, int mi, int w, int b) -> size_t {
            return (((size_t)r * nM + mi) * nW + w) * nbins + b;
        };

        // Exact full-trace mode when D <= 500 and ftlm_samples == 1? No, R random vectors works for any D!
        std::vector<double> rvec(D);
        for (int r = 0; r < ftlm_samples; ++r) {
            // Deterministic Rademacher +/- 1/sqrt(D)
            uint64_t rng = 0x9e3779b97f4a7c15ULL ^ ((uint64_t)(r + 1) * 0xbf58476d1ce4e5b9ULL) ^ (uint64_t)D;
            double inv_sD = 1.0 / std::sqrt((double)D);
            for (size_t i = 0; i < D; ++i) {
                rng ^= rng >> 12; rng ^= rng << 25; rng ^= rng >> 27;
                uint64_t x = rng * 0x2545F4914F6CDD1DULL;
                rvec[i] = (x >> 63) ? inv_sD : -inv_sD;
            }

            // Step 1: Lanczos on |r> in bas0
            std::vector<double> Q0, U0, W0;
            int m0 = lanczos_krylov(sp, sn, bas0, rvec.data(), n_lsf, Q0, U0, W0);

            // Keep all Ritz states with Ex <= 16.0 MeV (covers T <= 2.5 MeV and Ex_win <= 10 MeV completely!)
            int K = 0;
            for (int k = 0; k < m0; ++k) if (W0[k] - Egs <= 16.0) K = k + 1;
            if (K < std::min(m0, 10)) K = std::min(m0, 10);

            // Reconstruct Psi = Q0 * U0[:, 0:K] (D x K column-major)
            std::vector<double> Psi((size_t)D * K, 0.0);
            {
                int Di = (int)D; double one = 1.0, zero = 0.0;
                dgemm_("N", "N", &Di, &K, &m0, &one, Q0.data(), &Di, U0.data(), &m0, &zero, Psi.data(), &Di);
            }

            // Compute partition functions, mean Ex, and thermal occupancies
            std::vector<double> ck(K);
            for (int k = 0; k < K; ++k) {
                ck[k] = U0[(size_t)k * m0 + 0];
                double c2 = ck[k] * ck[k];
                double ex = W0[k] - Egs;
                auto occ = compute_occ(inter, sp, sn, bas0, Psi.data() + (size_t)k * D);
                for (int t = 0; t < nT; ++t) {
                    double boltz = c2 * std::exp(-ex / ftlm_temps[t]);
                    Z_T[r][t] += boltz;
                    Ex_T[r][t] += boltz * ex;
                    for (int o = 0; o < n_orb_tot; ++o) occ_T[r][t][o] += boltz * occ[o];
                }
                for (int w = 0; w < nW; ++w) {
                    if (ex >= ftlm_exwins[w].first && ex < ftlm_exwins[w].second) {
                        Z_W[r][w] += c2;
                        Ex_W[r][w] += c2 * ex;
                    }
                }
            }

            // Precompute normalized elastic partners |psi_{k,+1}> and |psi_{k,-1}>
            std::vector<double> Psi_p1, Psi_m1;
            std::vector<uint8_t> has_p1(K, 0), has_m1(K, 0);
            if (bas_p1.dim > 0) {
                Psi_p1.resize((size_t)bas_p1.dim * K);
                for (int k = 0; k < K; ++k) {
                    double* dst = Psi_p1.data() + (size_t)k * bas_p1.dim;
                    Jplus_plan.apply(Psi.data() + (size_t)k * D, dst);
                    double n2 = vec_dot(bas_p1.dim, dst, dst);
                    if (n2 > 1e-12) {
                        double inv = 1.0 / std::sqrt(n2);
                        for (size_t i = 0; i < bas_p1.dim; ++i) dst[i] *= inv;
                        has_p1[k] = 1;
                    }
                }
            }
            if (!use_sym_m0 && bas_m1.dim > 0) {
                Psi_m1.resize((size_t)bas_m1.dim * K);
                for (int k = 0; k < K; ++k) {
                    double* dst = Psi_m1.data() + (size_t)k * bas_m1.dim;
                    Jminus_plan.apply(Psi.data() + (size_t)k * D, dst);
                    double n2 = vec_dot(bas_m1.dim, dst, dst);
                    if (n2 > 1e-12) {
                        double inv = 1.0 / std::sqrt(n2);
                        for (size_t i = 0; i < bas_m1.dim; ++i) dst[i] *= inv;
                        has_m1[k] = 1;
                    }
                }
            }

            // Step 2: For each microscopic mode and each spherical component mu
            for (int mi = 0; mi < nM; ++mi) {
                auto process_mu = [&](int mu, const OneBodyPlan& Mpl, const SectorBasis& bdst,
                                      const double* el_basis, const uint8_t* el_ok, double mult) {
                    size_t D1 = bdst.dim;
                    if (D1 == 0) return;
                    std::vector<double> vr(D1, 0.0);
                    Mpl.apply(rvec.data(), vr.data());
                    double n2_vr = vec_dot(D1, vr.data(), vr.data());
                    if (n2_vr < 1e-20) return;
                    double norm_vr = std::sqrt(n2_vr);
                    for (size_t i = 0; i < D1; ++i) vr[i] /= norm_vr;

                    std::vector<double> Q1, U1, W1;
                    int m1 = lanczos_krylov(sp, sn, bdst, vr.data(), n_lsf, Q1, U1, W1);

                    // Apply Mpl to all K Ritz states |psi_k> and subtract exact elastic component!
                    std::vector<double> Umat((size_t)D1 * K, 0.0);
                    for (int k = 0; k < K; ++k) {
                        double* uk = Umat.data() + (size_t)k * D1;
                        Mpl.apply(Psi.data() + (size_t)k * D, uk);
                        double ov_el = 0.0;
                        if (mu == 0) {
                            const double* ek = Psi.data() + (size_t)k * D;
                            ov_el = vec_dot(D1, ek, uk);
                            for (size_t i = 0; i < D1; ++i) uk[i] -= ov_el * ek[i];
                        } else if (el_ok && el_ok[k]) {
                            const double* ek = el_basis + (size_t)k * D1;
                            ov_el = vec_dot(D1, ek, uk);
                            for (size_t i = 0; i < D1; ++i) uk[i] -= ov_el * ek[i];
                        }
                        double n2_inel = vec_dot(D1, uk, uk);
                        double c2 = ck[k] * ck[k];
                        double ex = W0[k] - Egs;
                        for (int t = 0; t < nT; ++t) {
                            double boltz = c2 * std::exp(-ex / ftlm_temps[t]);
                            sr_inel_T[((size_t)r * nM + mi) * nT + t] += boltz * mult * n2_inel;
                            sr_el_T[((size_t)r * nM + mi) * nT + t] += boltz * mult * ov_el * ov_el;
                        }
                        for (int w = 0; w < nW; ++w) {
                            if (ex >= ftlm_exwins[w].first && ex < ftlm_exwins[w].second)
                                sr_inel_W[((size_t)r * nM + mi) * nW + w] += c2 * mult * n2_inel;
                        }
                    }

                    // Compute M = U1^T * (Q1^T * Umat)  [m1 x K] via two fast BLAS dgemms!
                    std::vector<double> C((size_t)m1 * K, 0.0), M((size_t)m1 * K, 0.0);
                    int D1i = (int)D1; double one = 1.0, zero = 0.0;
                    dgemm_("T", "N", &m1, &K, &D1i, &one, Q1.data(), &D1i, Umat.data(), &D1i, &zero, C.data(), &m1);
                    dgemm_("T", "N", &m1, &K, &m1, &one, U1.data(), &m1, C.data(), &m1, &zero, M.data(), &m1);

                    // Accumulate exact Jaklic-Prelovsek FTLM weights into T and Ex histograms!
                    std::vector<double> dm(m1);
                    for (int m = 0; m < m1; ++m) dm[m] = norm_vr * U1[(size_t)m * m1 + 0];

                    for (int k = 0; k < K; ++k) {
                        double ex = W0[k] - Egs;
                        double pre_k = mult * ck[k];
                        std::vector<double> boltz_t(nT);
                        for (int t = 0; t < nT; ++t) boltz_t[t] = std::exp(-ex / ftlm_temps[t]);
                        for (int m = 0; m < m1; ++m) {
                            double eg = W1[m] - W0[k];
                            if (eg < -ftlm_Emax || eg >= ftlm_Emax) continue;
                            int bin = (int)std::floor((eg + ftlm_Emax) / ftlm_dE);
                            if (bin < 0 || bin >= nbins) continue;
                            double wt = pre_k * M[(size_t)k * m1 + m] * dm[m];
                            for (int t = 0; t < nT; ++t)
                                hist_T[idxT(r, mi, t, bin)] += boltz_t[t] * wt;
                            for (int w = 0; w < nW; ++w)
                                if (ex >= ftlm_exwins[w].first && ex < ftlm_exwins[w].second)
                                    hist_W[idxW(r, mi, w, bin)] += wt;
                        }
                    }
                };

                process_mu(0, M0_pl[mi], bas0, nullptr, nullptr, 1.0);
                if (use_sym_m0) process_mu(+1, Mp_pl[mi], bas_p1, Psi_p1.data(), has_p1.data(), 2.0);
                else {
                    process_mu(+1, Mp_pl[mi], bas_p1, Psi_p1.data(), has_p1.data(), 1.0);
                    process_mu(-1, Mm_pl[mi], bas_m1, Psi_m1.data(), has_m1.data(), 1.0);
                }
            }
        }

        // Write FTLM thermodynamics & thermal occupancies
        {
            std::ofstream ft(out_prefix + "_ftlm_thermo.tsv");
            ft << std::fixed << std::setprecision(6) << "T\tZ_mean\tEx_mean\tEx_sem";
            for (const auto& o : inter.orbs) ft << "\tocc_" << o.id;
            ft << "\n";
            for (int t = 0; t < nT; ++t) {
                double Zm = 0.0, Exm = 0.0;
                for (int r = 0; r < ftlm_samples; ++r) { Zm += Z_T[r][t]; Exm += Ex_T[r][t]; }
                double avg_Ex = (Zm > 0) ? Exm / Zm : 0.0;
                // Jackknife SEM on ratio Ex/Z
                double jk_var = 0.0;
                if (ftlm_samples > 1) {
                    std::vector<double> jv(ftlm_samples);
                    for (int r = 0; r < ftlm_samples; ++r)
                        jv[r] = (Exm - Ex_T[r][t]) / (Zm - Z_T[r][t]);
                    double jm = std::accumulate(jv.begin(), jv.end(), 0.0) / ftlm_samples;
                    for (double v : jv) jk_var += (v - jm) * (v - jm);
                    jk_var *= (double)(ftlm_samples - 1) / ftlm_samples;
                }
                ft << ftlm_temps[t] << "\t" << (Zm / ftlm_samples) << "\t" << avg_Ex << "\t" << std::sqrt(jk_var);
                for (int o = 0; o < n_orb_tot; ++o) {
                    double om = 0.0;
                    for (int r = 0; r < ftlm_samples; ++r) om += occ_T[r][t][o];
                    ft << "\t" << (Zm > 0 ? om / Zm : 0.0);
                }
                ft << "\n";
            }
        }

        // Write FTLM canonical spectra (with exact jackknife SEM per bin AND exact integrated ratio-jackknife SEMs!)
        {
            std::ofstream fh(out_prefix + "_ftlm_T.tsv");
            fh << std::fixed << std::setprecision(8) << "mode\tT\tEg_center\tS_mean\tS_sem\n";
            std::ofstream fsr(out_prefix + "_ftlm_sr_T.tsv");
            fsr << std::fixed << std::setprecision(8)
                << "mode\tT\tB_inel_exact\tB_el_exact\tB_hist_tot\tB_up_0_2\tB_up_2_5"
                << "\tB_up_01_2\tB_up_0_01\tB_sym_0_2\tB_inel_sem\tB_up_0_2_sem\tB_up_01_2_sem\tB_up_0_01_sem\tB_sym_0_2_sem\tB_up_2_5_sem\n";
            auto jk_ratio_sem = [&](const std::vector<double>& num_r, double num_sum, const std::vector<double>& den_r, double den_sum) -> double {
                if (ftlm_samples <= 1 || den_sum <= 0.0) return 0.0;
                std::vector<double> jv(ftlm_samples);
                for (int r = 0; r < ftlm_samples; ++r) {
                    double dr = den_sum - den_r[r];
                    jv[r] = (dr > 0.0) ? ((num_sum - num_r[r]) / dr) : 0.0;
                }
                double jm = std::accumulate(jv.begin(), jv.end(), 0.0) / ftlm_samples;
                double var = 0.0;
                for (double v : jv) var += (v - jm) * (v - jm);
                return std::sqrt(var * (double)(ftlm_samples - 1) / ftlm_samples);
            };
            for (int mi = 0; mi < nM; ++mi) {
                for (int t = 0; t < nT; ++t) {
                    std::vector<double> z_r(ftlm_samples), sri_r(ftlm_samples);
                    std::vector<double> b02_r(ftlm_samples, 0.0), b012_r(ftlm_samples, 0.0), b001_r(ftlm_samples, 0.0);
                    std::vector<double> bsym_r(ftlm_samples, 0.0), b25_r(ftlm_samples, 0.0);
                    double Zm = 0.0, sri = 0.0, sre = 0.0;
                    for (int r = 0; r < ftlm_samples; ++r) {
                        z_r[r] = Z_T[r][t]; Zm += z_r[r];
                        sri_r[r] = sr_inel_T[((size_t)r * nM + mi) * nT + t]; sri += sri_r[r];
                        sre += sr_el_T[((size_t)r * nM + mi) * nT + t];
                    }
                    double b_tot = 0.0;
                    for (int b = 0; b < nbins; ++b) {
                        double eg_c = -ftlm_Emax + (b + 0.5) * ftlm_dE;
                        double hm = 0.0;
                        for (int r = 0; r < ftlm_samples; ++r) {
                            double hr = hist_T[idxT(r, mi, t, b)];
                            hm += hr;
                            if (eg_c > 0.0 && eg_c < 2.0) b02_r[r] += hr;
                            if (eg_c > 0.1 && eg_c < 2.0) { b012_r[r] += hr; bsym_r[r] += hr; }
                            if (eg_c > 0.0 && eg_c < 0.1) { b001_r[r] += hr; bsym_r[r] += 0.5 * hr; }
                            if (eg_c > -0.1 && eg_c < 0.0) { bsym_r[r] += 0.5 * hr; }
                            if (eg_c >= 2.0 && eg_c < 5.0) b25_r[r] += hr;
                        }
                        double S = (Zm > 0) ? (hm / Zm) / ftlm_dE : 0.0;
                        double jk_var = 0.0;
                        if (ftlm_samples > 1 && Zm > 0) {
                            std::vector<double> jv(ftlm_samples);
                            for (int r = 0; r < ftlm_samples; ++r)
                                jv[r] = ((hm - hist_T[idxT(r, mi, t, b)]) / (Zm - Z_T[r][t])) / ftlm_dE;
                            double jm = std::accumulate(jv.begin(), jv.end(), 0.0) / ftlm_samples;
                            for (double v : jv) jk_var += (v - jm) * (v - jm);
                            jk_var *= (double)(ftlm_samples - 1) / ftlm_samples;
                        }
                        b_tot += S * ftlm_dE;
                        if (std::abs(S) > 1e-10)
                            fh << modes[mi] << "\t" << ftlm_temps[t] << "\t" << eg_c << "\t" << S << "\t" << std::sqrt(jk_var) << "\n";
                    }
                    double sum02 = std::accumulate(b02_r.begin(), b02_r.end(), 0.0);
                    double sum012 = std::accumulate(b012_r.begin(), b012_r.end(), 0.0);
                    double sum001 = std::accumulate(b001_r.begin(), b001_r.end(), 0.0);
                    double sumsym = std::accumulate(bsym_r.begin(), bsym_r.end(), 0.0);
                    double sum25 = std::accumulate(b25_r.begin(), b25_r.end(), 0.0);
                    double invZ = (Zm > 0.0) ? (1.0 / Zm) : 0.0;
                    fsr << modes[mi] << "\t" << ftlm_temps[t]
                        << "\t" << (sri * invZ) << "\t" << (sre * invZ) << "\t" << b_tot
                        << "\t" << (sum02 * invZ) << "\t" << (sum25 * invZ)
                        << "\t" << (sum012 * invZ) << "\t" << (sum001 * invZ) << "\t" << (sumsym * invZ)
                        << "\t" << jk_ratio_sem(sri_r, sri, z_r, Zm)
                        << "\t" << jk_ratio_sem(b02_r, sum02, z_r, Zm)
                        << "\t" << jk_ratio_sem(b012_r, sum012, z_r, Zm)
                        << "\t" << jk_ratio_sem(b001_r, sum001, z_r, Zm)
                        << "\t" << jk_ratio_sem(bsym_r, sumsym, z_r, Zm)
                        << "\t" << jk_ratio_sem(b25_r, sum25, z_r, Zm) << "\n";
                }
            }
        }

        // Write FTLM microcanonical Ex-window spectra
        {
            std::ofstream fw(out_prefix + "_ftlm_W.tsv");
            fw << std::fixed << std::setprecision(8) << "mode\tEx_lo\tEx_hi\tZ_W\tEg_center\tS_mean\tS_sem\n";
            for (int mi = 0; mi < nM; ++mi) {
                for (int w = 0; w < nW; ++w) {
                    double Zm = 0.0;
                    for (int r = 0; r < ftlm_samples; ++r) Zm += Z_W[r][w];
                    if (Zm < 1e-12) continue;
                    for (int b = 0; b < nbins; ++b) {
                        double eg_c = -ftlm_Emax + (b + 0.5) * ftlm_dE;
                        double hm = 0.0;
                        for (int r = 0; r < ftlm_samples; ++r) hm += hist_W[idxW(r, mi, w, b)];
                        double S = (hm / Zm) / ftlm_dE;
                        double jk_var = 0.0;
                        if (ftlm_samples > 1) {
                            std::vector<double> jv(ftlm_samples);
                            for (int r = 0; r < ftlm_samples; ++r) {
                                double zd = Zm - Z_W[r][w];
                                jv[r] = (zd > 1e-12) ? ((hm - hist_W[idxW(r, mi, w, b)]) / zd) / ftlm_dE : S;
                            }
                            double jm = std::accumulate(jv.begin(), jv.end(), 0.0) / ftlm_samples;
                            for (double v : jv) jk_var += (v - jm) * (v - jm);
                            jk_var *= (double)(ftlm_samples - 1) / ftlm_samples;
                        }
                        if (std::abs(S) > 1e-10)
                            fw << modes[mi] << "\t" << ftlm_exwins[w].first << "\t" << ftlm_exwins[w].second
                               << "\t" << (Zm / ftlm_samples) << "\t" << eg_c << "\t" << S << "\t" << std::sqrt(jk_var) << "\n";
                    }
                }
            }
        }

        std::cout << "# ftlm_s=" << (omp_get_wtime() - t_ftlm) << " R=" << ftlm_samples
                  << " nlsf=" << n_lsf << " modes=" << nM << " Egs=" << Egs << std::endl;
        std::cout << "# total_s=" << (omp_get_wtime() - t0) << std::endl;
        return 0;
    }

    std::vector<double> evals;
    std::vector<std::vector<double>> evecs;

    double t1 = omp_get_wtime();
    if (exact_diag || bas0.dim <= 2000) {
        size_t D = bas0.dim;
        std::vector<double> Hmat(D * D, 0.0), ei(D, 0.0), col(D, 0.0);
        for (size_t c = 0; c < D; ++c) {
            ei[c] = 1.0; apply_H(sp, sn, bas0, ei.data(), col.data());
            std::memcpy(Hmat.data() + c * D, col.data(), sizeof(double) * D); ei[c] = 0.0;
        }
        double max_asym = 0.0;
        for (size_t i = 0; i < D; ++i)
            for (size_t j = i + 1; j < D; ++j) max_asym = std::max(max_asym, std::abs(Hmat[i * D + j] - Hmat[j * D + i]));
        std::cout << "# exact_diag H symmetry max_asym=" << std::scientific << max_asym << std::fixed << "\n";
        std::vector<double> W; diag_sym((int)D, Hmat, W);
        int nout = std::min((int)D, n_eig);
        evals.assign(W.begin(), W.begin() + nout);
        evecs.resize(nout);
        for (int k = 0; k < nout; ++k)
            evecs[k].assign(Hmat.begin() + (size_t)k * D, Hmat.begin() + (size_t)(k + 1) * D);
    } else {
        lanczos_eig(sp, sn, bas0, n_eig, lanc_eig_iter, evals, evecs);
    }
    double t_eig = omp_get_wtime() - t1;

    OneBodyOpM Jplus = build_Jpm(inter, +1), Jminus = build_Jpm(inter, -1);
    std::vector<double> twoJ;
    purify_spins(sp, sn, bas0, bas_p1, Jplus, evals, evecs, twoJ);

    double max_res = 0.0;
    std::vector<double> hv(bas0.dim), residuals(evals.size());
    for (size_t k = 0; k < evals.size(); ++k) {
        apply_H(sp, sn, bas0, evecs[k].data(), hv.data());
        double r2 = 0.0;
        for (size_t i = 0; i < bas0.dim; ++i) { double d = hv[i] - evals[k] * evecs[k][i]; r2 += d * d; }
        residuals[k] = std::sqrt(r2);
        max_res = std::max(max_res, residuals[k]);
    }
    std::cout << "# eig_s=" << t_eig << " n_eig=" << evals.size()
              << " max_residual=" << std::scientific << max_res << std::fixed << "\n";

    {
        std::ofstream fout(out_prefix + "_states.tsv");
        fout << std::fixed << std::setprecision(6) << "idx\tE\tEx\ttwoJ\tresidual";
        for (const auto& o : inter.orbs) fout << "\tocc_" << o.id;
        fout << "\n";
        double Egs = evals[0];
        for (size_t k = 0; k < evals.size(); ++k) {
            auto occ = compute_occ(inter, sp, sn, bas0, evecs[k].data());
            fout << k << "\t" << evals[k] << "\t" << (evals[k] - Egs) << "\t"
                 << (int)twoJ[k] << "\t" << std::scientific << residuals[k] << std::fixed;
            for (double v : occ) fout << "\t" << v;
            fout << "\n";
        }
    }

    if (benchmark_ne20) {
        auto M1_0 = build_M1_op(inter, 0, "tot", gl_p, gl_n, gs_p, gs_n);
        std::vector<double> mv(bas0.dim);
        apply_1b(sp, sn, bas0, bas0, M1_0, evecs[0].data(), mv.data());
        std::cout << "# BENCHMARK B(M1; gs 0+ -> 1+ states):\n";
        for (size_t f = 0; f < evals.size(); ++f) {
            if ((int)twoJ[f] != 2) continue;
            double me = vec_dot(bas0.dim, evecs[f].data(), mv.data());
            double bm1 = 3.0 * me * me;
            if (bm1 > 1e-8)
                std::cout << "  0+ -> 1+ (E=" << evals[f] << " Ex=" << (evals[f] - evals[0])
                          << ") B(M1)->=" << std::setprecision(8) << bm1
                          << " B(M1)<-=" << (bm1 / 3.0) << std::setprecision(5) << "\n";
        }
    }

    // Optional exact discrete B(M1; i -> f) dump for exact small-space verification (twoM==0)
    if (dump_discrete_bm1 && twoM == 0) {
        auto M1_0  = build_M1_op(inter,  0, "tot", gl_p, gl_n, gs_p, gs_n);
        auto M1_p1 = build_M1_op(inter, +1, "tot", gl_p, gl_n, gs_p, gs_n);
        // Need full evecs in bas_p1 for exact M1_p1 transitions, or use Wigner-Eckart from M1_0 when CG != 0,
        // and J_+ on evecs[f] to get |f, M=+1> (exact for all Jf >= 1!)
        std::vector<std::vector<double>> evecs_p1(evals.size());
        for (size_t k = 0; k < evals.size(); ++k) {
            if ((int)twoJ[k] >= 2) {
                evecs_p1[k].resize(bas_p1.dim);
                apply_1b(sp, sn, bas0, bas_p1, Jplus, evecs[k].data(), evecs_p1[k].data());
                double nrm = std::sqrt(vec_dot(bas_p1.dim, evecs_p1[k].data(), evecs_p1[k].data()));
                if (nrm > 1e-12) for (double& v : evecs_p1[k]) v /= nrm;
            }
        }
        std::ofstream fd(out_prefix + "_discrete_bm1.tsv");
        fd << std::fixed << std::setprecision(7) << "i\tf\tEi\tEf\tEg\ttwoJi\ttwoJf\tBM1_i_to_f\n";
        std::vector<double> mv0(bas0.dim), mvp(bas_p1.dim);
        for (size_t i = 0; i < evals.size(); ++i) {
            apply_1b(sp, sn, bas0, bas0, M1_0, evecs[i].data(), mv0.data());
            apply_1b(sp, sn, bas0, bas_p1, M1_p1, evecs[i].data(), mvp.data());
            for (size_t f = 0; f < evals.size(); ++f) {
                if (i == f) continue;
                int Ji = (int)twoJ[i], Jf = (int)twoJ[f];
                if (std::abs(Ji - Jf) > 2 || (Ji == 0 && Jf == 0)) continue;
                double m0 = vec_dot(bas0.dim, evecs[f].data(), mv0.data());
                double mp = (Jf >= 2) ? vec_dot(bas_p1.dim, evecs_p1[f].data(), mvp.data()) : 0.0;
                double bm1 = m0 * m0 + 2.0 * mp * mp; // exact spherical-tensor sum!
                if (bm1 > 1e-10)
                    fd << i << "\t" << f << "\t" << evals[i] << "\t" << evals[f] << "\t"
                       << (evals[f] - evals[i]) << "\t" << Ji << "\t" << Jf << "\t" << bm1 << "\n";
            }
        }
    }

    if (n_lsf > 0 && !modes.empty()) {
        double t2 = omp_get_wtime();
        std::ofstream fpoles(out_prefix + "_poles.tsv");
        std::ofstream fsum(out_prefix + "_sumrules.tsv");
        fpoles << std::fixed << std::setprecision(7) << "state_idx\tE_state\tEx_state\ttwoJ\tmode\tEg\tweight\n";
        fsum << std::fixed << std::setprecision(8) << "state_idx\tE_state\tEx_state\ttwoJ\tmode\tB_elastic\tB_inel_exact\tB_inel_lsf\tsumrule_err\n";

        double Egs = evals[0];
        bool use_sym_m0 = (twoM == 0);
        // Select converged states inside [lsf_ex_min, lsf_ex_max]
        std::vector<size_t> sel_states;
        for (size_t s = 0; s < evals.size(); ++s) {
            if (residuals[s] > 1e-3) continue;
            double Ex = evals[s] - Egs;
            if (Ex < lsf_ex_min || Ex > lsf_ex_max) continue;
            sel_states.push_back(s);
            if ((int)sel_states.size() >= lsf_max_states) break;
        }

        for (const auto& mode : modes) {
            auto M1_0  = build_M1_op(inter,  0, mode, gl_p, gl_n, gs_p, gs_n);
            auto M1_p1 = build_M1_op(inter, +1, mode, gl_p, gl_n, gs_p, gs_n);
            auto M1_m1 = build_M1_op(inter, -1, mode, gl_p, gl_n, gs_p, gs_n);

            for (size_t s : sel_states) {
                const auto& psi = evecs[s];
                double Es = evals[s];
                double B_el = 0.0, B_inel_exact = 0.0, B_inel_lsf = 0.0;

                auto do_mu = [&](int mu, const OneBodyOpM& Mop, const SectorBasis& bdst, double mult) {
                    if (bdst.dim == 0) return;
                    std::vector<double> v(bdst.dim, 0.0);
                    apply_1b(sp, sn, bas0, bdst, Mop, psi.data(), v.data());
                    if (mu == 0) {
                        double ov = vec_dot(bdst.dim, psi.data(), v.data());
                        B_el += mult * ov * ov;
                        for (size_t i = 0; i < bdst.dim; ++i) v[i] -= ov * psi[i];
                    } else {
                        std::vector<double> el(bdst.dim, 0.0);
                        apply_1b(sp, sn, bas0, bdst, (mu == +1) ? Jplus : Jminus, psi.data(), el.data());
                        double eln2 = vec_dot(bdst.dim, el.data(), el.data());
                        if (eln2 > 1e-12) {
                            double inv = 1.0 / std::sqrt(eln2);
                            for (size_t i = 0; i < bdst.dim; ++i) el[i] *= inv;
                            double ov = vec_dot(bdst.dim, el.data(), v.data());
                            B_el += mult * ov * ov;
                            for (size_t i = 0; i < bdst.dim; ++i) v[i] -= ov * el[i];
                        }
                    }
                    double n2 = 0.0;
                    auto poles = lanczos_strength(sp, sn, bdst, v, n_lsf, n2);
                    B_inel_exact += mult * n2;
                    for (const auto& pr : poles) {
                        double Eg = pr.first - Es, w = mult * pr.second;
                        B_inel_lsf += w;
                        if (w > 1e-12)
                            fpoles << s << "\t" << Es << "\t" << (Es - Egs) << "\t"
                                   << (int)twoJ[s] << "\t" << mode << "\t" << Eg << "\t" << w << "\n";
                    }
                };

                do_mu(0, M1_0, bas0, 1.0);
                if (use_sym_m0) do_mu(+1, M1_p1, bas_p1, 2.0);
                else { do_mu(+1, M1_p1, bas_p1, 1.0); do_mu(-1, M1_m1, bas_m1, 1.0); }
                fsum << s << "\t" << Es << "\t" << (Es - Egs) << "\t" << (int)twoJ[s] << "\t"
                     << mode << "\t" << B_el << "\t" << B_inel_exact << "\t" << B_inel_lsf
                     << "\t" << std::scientific << std::abs(B_inel_exact - B_inel_lsf) << std::fixed << "\n";
            }
        }
        std::cout << "# lsf_s=" << (omp_get_wtime() - t2) << " n_states=" << sel_states.size()
                  << " modes=" << modes.size() << std::endl;
    }
    std::cout << "# total_s=" << (omp_get_wtime() - t0) << std::endl;
    return 0;
}
