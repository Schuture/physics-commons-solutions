// Explicit-particle 3D Potts Lattice-Gas model of solution crystallization
// with variable pair couplings and rotational attempt probability.
//
// Hamiltonian (units k_B T = 1):
//   H = -mu * sum_i n_i - J_iso * sum_<i,j> n_i n_j - J_cry * sum_<i,j> n_i n_j delta(s_i, s_j)
// where s_i in {0 (solvent), 1..Q (solute orientation)}, n_i = 1[s_i > 0].
//
// Order parameters for the lattice simulations:
//   A solute site is "dense" iff it has >= m_den occupied NN (default m_den = 2; eliminates tenuous gas chains).
//   A solute site is "crystal-like" iff it has >= m_cry NN of the exact same orientation (default m_cry = 4).
//   n = size of largest 6-connected cluster of dense (or crystalline) solute sites.
//   c = number of crystal-like sites inside that largest cluster.
//   a = n - c = disordered/amorphous solute molecules in that largest cluster.
//
// Compile: g++ -O3 -std=c++17 -fopenmp solute_lattice.cpp -o solute_lattice

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <omp.h>
#include <string>
#include <vector>

struct XorShift64 {
    uint64_t s;
    explicit XorShift64(uint64_t seed) : s(seed ? seed : 88172645463325252ULL) {}
    inline uint64_t next() {
        uint64_t x = s;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        s = x;
        return x;
    }
    inline double uniform() { return (next() >> 11) * (1.0 / 9007199254740992.0); }
    inline int randint(int n) { return static_cast<int>(next() % static_cast<uint64_t>(n)); }
};

struct Params {
    std::string mode = "mfpt";
    int L = 16;
    int Q = 6;
    int m_cry = 4;
    int m_den = 2;
    double J_iso = 0.55;
    double J_cry = 1.25;
    double mu = -4.55;
    double p_rot = 0.50;
    int n_paths = 120;
    int max_sweeps = 6000;
    int c_B = 25;
    int c_A = 0;
    uint64_t seed = 42;
    int n_threads = 1;
    bool audit = false;
    // US parameters
    int n_blocks = 3000;
    int eq_blocks = 600;
    int sub_moves = 64;
    int c_tgt = 0;
    int a_tgt = 0;
    double kc = 0.18;
    double ka = 0.08;
    // Shoot parameters
    int n_shoot_configs = 96;
    int m_shots = 80;
    int c_shoot = 10;
    std::string a_grid_str = "0,6,14,24";
    std::string out_prefix = "run";
};

struct Lattice {
    int L, N, Q, m_cry, m_den;
    double J_iso, J_cry, mu;
    std::vector<uint8_t> s;
    std::vector<int> nbr;
    mutable std::vector<int> seen, queue_buf, cry_flag, den_flag;
    mutable int stamp = 1;

    Lattice(int L_, int Q_, int mc_, int md_, double ji, double jc, double mu_)
        : L(L_), N(L_ * L_ * L_), Q(Q_), m_cry(mc_), m_den(md_),
          J_iso(ji), J_cry(jc), mu(mu_),
          s(N, 0), nbr(N * 6), seen(N, 0), queue_buf(N), cry_flag(N, 0), den_flag(N, 0) {
        for (int z = 0; z < L; ++z)
            for (int y = 0; y < L; ++y)
                for (int x = 0; x < L; ++x) {
                    int i = (z * L + y) * L + x;
                    nbr[i * 6 + 0] = (z * L + y) * L + ((x + 1) % L);
                    nbr[i * 6 + 1] = (z * L + y) * L + ((x - 1 + L) % L);
                    nbr[i * 6 + 2] = (z * L + ((y + 1) % L)) * L + x;
                    nbr[i * 6 + 3] = (z * L + ((y - 1 + L) % L)) * L + x;
                    nbr[i * 6 + 4] = (((z + 1) % L) * L + y) * L + x;
                    nbr[i * 6 + 5] = (((z - 1 + L) % L) * L + y) * L + x;
                }
    }

    inline int step_one(XorShift64 &rng, double p_rot, bool allow_rot = true, bool force_disordered = false,
                        int *delta_n_out = nullptr) {
        int i = rng.randint(N);
        uint8_t old_s = s[i];
        if (allow_rot && rng.uniform() < p_rot) {
            if (old_s == 0) return 1;
            uint8_t new_s = 1 + rng.randint(Q - 1);
            if (new_s >= old_s) ++new_s;
            double dE = 0.0;
            if (!force_disordered) {
                int base = i * 6, same_old = 0, same_new = 0;
                for (int k = 0; k < 6; ++k) {
                    uint8_t sj = s[nbr[base + k]];
                    if (sj == old_s) ++same_old;
                    else if (sj == new_s) ++same_new;
                }
                dE = -J_cry * (same_new - same_old);
            }
            if (dE <= 0.0 || rng.uniform() < std::exp(-dE)) {
                s[i] = new_s;
                if (delta_n_out) *delta_n_out = 1; // accepted rot
            }
            return 1;
        } else {
            if (old_s == 0) {
                uint8_t new_s = 1 + rng.randint(Q);
                double dE = -mu;
                int base = i * 6, n_occ = 0, n_same = 0;
                for (int k = 0; k < 6; ++k) {
                    uint8_t sj = s[nbr[base + k]];
                    if (sj) { ++n_occ; if (sj == new_s) ++n_same; }
                }
                if (force_disordered) dE -= (J_iso + J_cry / Q) * n_occ;
                else dE -= J_iso * n_occ + J_cry * n_same;
                double acc = Q * std::exp(-dE);
                if (acc >= 1.0 || rng.uniform() < acc) {
                    s[i] = new_s;
                    if (delta_n_out) *delta_n_out = 1;
                }
            } else {
                double dE = mu;
                int base = i * 6, n_occ = 0, n_same = 0;
                for (int k = 0; k < 6; ++k) {
                    uint8_t sj = s[nbr[base + k]];
                    if (sj) { ++n_occ; if (sj == old_s) ++n_same; }
                }
                if (force_disordered) dE += (J_iso + J_cry / Q) * n_occ;
                else dE += J_iso * n_occ + J_cry * n_same;
                double acc = (1.0 / Q) * std::exp(-dE);
                if (acc >= 1.0 || rng.uniform() < acc) {
                    s[i] = 0;
                    if (delta_n_out) *delta_n_out = -1;
                }
            }
            return 0;
        }
    }

    // Returns (n_max, c_in_max) for largest connected dense solute cluster.
    // Note: also stores n_tot_solute if requested.
    void largest_cluster(int &n_max, int &c_in_max, int *n_tot_out = nullptr) const {
        if (++stamp > 2000000000) {
            std::fill(seen.begin(), seen.end(), 0);
            stamp = 1;
        }
        int st = stamp;
        int n_tot = 0;
        for (int i = 0; i < N; ++i) {
            uint8_t si = s[i];
            if (!si) { den_flag[i] = 0; cry_flag[i] = 0; continue; }
            ++n_tot;
            int n_occ = 0, n_same = 0;
            int base = i * 6;
            for (int k = 0; k < 6; ++k) {
                uint8_t sj = s[nbr[base + k]];
                if (sj) { ++n_occ; if (sj == si) ++n_same; }
            }
            int cf = (n_same >= m_cry) ? 1 : 0;
            cry_flag[i] = cf;
            den_flag[i] = (n_occ >= m_den || cf) ? 1 : 0;
        }
        if (n_tot_out) *n_tot_out = n_tot;
        n_max = 0;
        c_in_max = 0;
        for (int i = 0; i < N; ++i) {
            if (!den_flag[i] || seen[i] == st) continue;
            int qh = 0, qt = 0, c_cnt = 0;
            queue_buf[qt++] = i;
            seen[i] = st;
            while (qh < qt) {
                int u = queue_buf[qh++];
                c_cnt += cry_flag[u];
                int base = u * 6;
                for (int k = 0; k < 6; ++k) {
                    int v = nbr[base + k];
                    if (den_flag[v] && seen[v] != st) {
                        seen[v] = st;
                        queue_buf[qt++] = v;
                    }
                }
            }
            if (qt > n_max || (qt == n_max && c_cnt > c_in_max)) {
                n_max = qt;
                c_in_max = c_cnt;
            }
        }
    }

    int count_solute() const {
        int c = 0;
        for (int i = 0; i < N; ++i) if (s[i]) ++c;
        return c;
    }

    void fill_empty() { std::fill(s.begin(), s.end(), 0); }
    void fill_random_dense(XorShift64 &rng) {
        for (int i = 0; i < N; ++i) s[i] = 1 + rng.randint(Q);
    }

    void seed_cluster(int ct, int at, XorShift64 &rng) {
        fill_empty();
        int cx = L / 2;
        if (ct > 0) {
            int Rc = std::max(1, (int)std::ceil(std::cbrt((double)ct)));
            std::vector<std::pair<int, int>> cands;
            for (int dx = -Rc; dx <= Rc; ++dx)
                for (int dy = -Rc; dy <= Rc; ++dy)
                    for (int dz = -Rc; dz <= Rc; ++dz) {
                        int d2 = dx * dx + dy * dy + dz * dz;
                        int idx = (((cx + dz + L) % L) * L + ((cx + dy + L) % L)) * L + ((cx + dx + L) % L);
                        cands.push_back({d2, idx});
                    }
            std::sort(cands.begin(), cands.end());
            for (int k = 0; k < ct && k < (int)cands.size(); ++k) s[cands[k].second] = 1;
        }
        if (at > 0) {
            int Ra = std::max(2, (int)std::ceil(std::cbrt((double)(ct + at) * 1.5)));
            std::vector<std::pair<int, int>> cands;
            for (int dx = -Ra; dx <= Ra; ++dx)
                for (int dy = -Ra; dy <= Ra; ++dy)
                    for (int dz = -Ra; dz <= Ra; ++dz) {
                        int d2 = dx * dx + dy * dy + dz * dz;
                        int idx = (((cx + dz + L) % L) * L + ((cx + dy + L) % L)) * L + ((cx + dx + L) % L);
                        if (s[idx] == 0) cands.push_back({d2, idx});
                    }
            std::sort(cands.begin(), cands.end());
            for (int k = 0; k < at && k < (int)cands.size(); ++k) s[cands[k].second] = 2 + rng.randint(Q - 1);
        }
    }
};

std::vector<int> parse_ints(const std::string &str) {
    std::vector<int> v;
    size_t pos = 0;
    while (pos < str.size()) {
        size_t comma = str.find(',', pos);
        if (comma == std::string::npos) comma = str.size();
        v.push_back(std::stoi(str.substr(pos, comma - pos)));
        pos = comma + 1;
    }
    return v;
}

Params parse_args(int argc, char **argv) {
    Params p;
    for (int i = 1; i + 1 < argc; i += 2) {
        std::string k = argv[i], v = argv[i + 1];
        if (k == "--mode") p.mode = v;
        else if (k == "--L") p.L = std::stoi(v);
        else if (k == "--Q") p.Q = std::stoi(v);
        else if (k == "--mcry") p.m_cry = std::stoi(v);
        else if (k == "--mden") p.m_den = std::stoi(v);
        else if (k == "--Jiso") p.J_iso = std::stod(v);
        else if (k == "--Jcry") p.J_cry = std::stod(v);
        else if (k == "--mu") p.mu = std::stod(v);
        else if (k == "--prot") p.p_rot = std::stod(v);
        else if (k == "--npaths") p.n_paths = std::stoi(v);
        else if (k == "--maxsw") p.max_sweeps = std::stoi(v);
        else if (k == "--cB") p.c_B = std::stoi(v);
        else if (k == "--cA") p.c_A = std::stoi(v);
        else if (k == "--seed") p.seed = std::stoull(v);
        else if (k == "--threads") p.n_threads = std::stoi(v);
        else if (k == "--audit") p.audit = std::stoi(v) != 0;
        else if (k == "--nblocks") p.n_blocks = std::stoi(v);
        else if (k == "--eqblocks") p.eq_blocks = std::stoi(v);
        else if (k == "--submoves") p.sub_moves = std::stoi(v);
        else if (k == "--ctgt") p.c_tgt = std::stoi(v);
        else if (k == "--atgt") p.a_tgt = std::stoi(v);
        else if (k == "--kc") p.kc = std::stod(v);
        else if (k == "--ka") p.ka = std::stod(v);
        else if (k == "--nconfigs") p.n_shoot_configs = std::stoi(v);
        else if (k == "--mshots") p.m_shots = std::stoi(v);
        else if (k == "--cshoot") p.c_shoot = std::stoi(v);
        else if (k == "--agrid") p.a_grid_str = v;
        else if (k == "--out") p.out_prefix = v;
    }
    return p;
}

int main(int argc, char **argv) {
    Params p = parse_args(argc, argv);
    omp_set_num_threads(std::max(1, p.n_threads));

    if (p.mode == "mfpt") {
        const int MAXC = 80, MAXA = 300;
        std::vector<double> fpt_all(p.n_paths, -1.0), tpt_all(p.n_paths, 0.0), amax_all(p.n_paths, 0.0);
        std::vector<double> eq_a_tot(MAXC, 0.0), tpe_a_tot(MAXC, 0.0);
        std::vector<long long> eq_w_tot(MAXC, 0), tpe_n_tot(MAXC, 0);
        std::vector<long long> cross_rot_tot(MAXC, 0), cross_ins_tot(MAXC, 0);
        std::vector<double> rho_sum(p.n_paths, 0.0);
        std::vector<long long> rho_cnt(p.n_paths, 0);
        // Preserve the original loop sample (successes among launch IDs 0..39).
        // In audit mode also retain all other successful paths and per-launch
        // sufficient statistics for the stopped-path reference.
        const int loop_launches = std::min(40, p.n_paths);
        std::vector<std::vector<std::pair<int, int>>> saved_paths(p.audit ? p.n_paths : loop_launches);
        std::vector<long long> ref_w(p.audit ? p.n_paths * MAXC : 0), ref_a(ref_w.size());
        // Store 2D (c, a) equilibrium and TPE histograms for KL divergence!
        std::vector<long long> eq_hist2d(MAXC * MAXA, 0), tpe_hist2d(MAXC * MAXA, 0);

        #pragma omp parallel
        {
            std::vector<double> eq_a_loc(MAXC, 0.0), tpe_a_loc(MAXC, 0.0);
            std::vector<long long> eq_w_loc(MAXC, 0), tpe_n_loc(MAXC, 0);
            std::vector<long long> crot_loc(MAXC, 0), cins_loc(MAXC, 0);
            std::vector<long long> eq_h_loc(MAXC * MAXA, 0), tpe_h_loc(MAXC * MAXA, 0);
            Lattice lat(p.L, p.Q, p.m_cry, p.m_den, p.J_iso, p.J_cry, p.mu);
            int fast_stride = std::max(16, lat.N / 16);

            #pragma omp for schedule(dynamic, 2)
            for (int ip = 0; ip < p.n_paths; ++ip) {
                XorShift64 rng(p.seed + 1000003ULL * (uint64_t)(ip + 1));
                lat.fill_empty();
                for (int sw = 0; sw < 20; ++sw)
                    for (int m = 0; m < lat.N; ++m) lat.step_one(rng, p.p_rot);

                int n_prev = 0, c_prev = 0, n_sol = 0;
                lat.largest_cluster(n_prev, c_prev, &n_sol);
                int a_prev = n_prev - c_prev;

                std::vector<int> tp_c, tp_a, tp_cc, tp_rot, tp_ins;
                bool in_tp = false;
                long long moves_done = 0, max_moves = (long long)p.max_sweeps * lat.N;
                while (moves_done < max_moves) {
                    int stride = (c_prev >= 1) ? fast_stride : (lat.N / 2);
                    int rot_acc = 0, ins_acc = 0;
                    for (int m = 0; m < stride; ++m) {
                        int d = 0;
                        int mt = lat.step_one(rng, p.p_rot, true, false, &d);
                        if (d != 0) { if (mt == 1) ++rot_acc; else ++ins_acc; }
                    }
                    moves_done += stride;
                    int n_cur = 0, c_cur = 0;
                    lat.largest_cluster(n_cur, c_cur, &n_sol);
                    int a_cur = n_cur - c_cur;

                    if (c_cur == 0) { rho_sum[ip] += (double)n_sol / lat.N; ++rho_cnt[ip]; }
                    if (c_cur < MAXC && a_cur < MAXA) {
                        eq_w_loc[c_cur] += stride;
                        eq_a_loc[c_cur] += (double)stride * a_cur;
                        eq_h_loc[c_cur * MAXA + a_cur] += stride;
                        if (p.audit) {
                            ref_w[ip * MAXC + c_cur] += stride;
                            ref_a[ip * MAXC + c_cur] += (long long)stride * a_cur;
                        }
                    }
                    if (c_cur <= p.c_A) {
                        in_tp = false;
                        tp_c.clear(); tp_a.clear(); tp_cc.clear(); tp_rot.clear(); tp_ins.clear();
                    } else {
                        if (!in_tp) {
                            in_tp = true;
                            tp_c.push_back(c_prev); tp_a.push_back(a_prev);
                        }
                        if (c_cur > c_prev) {
                            tp_cc.push_back(c_cur);
                            if (n_cur == n_prev || (rot_acc > 0 && ins_acc == 0)) {
                                tp_rot.push_back(1); tp_ins.push_back(0);
                            } else {
                                tp_rot.push_back(0); tp_ins.push_back(1);
                            }
                        }
                        tp_c.push_back(c_cur); tp_a.push_back(a_cur);
                    }
                    if (c_cur >= p.c_B) {
                        fpt_all[ip] = (double)moves_done / lat.N;
                        tpt_all[ip] = (double)(tp_c.size() * fast_stride) / lat.N;
                        int amax = 0;
                        for (size_t k = 0; k < tp_c.size(); ++k) {
                            int ck = tp_c[k], ak = tp_a[k];
                            if (ak > amax) amax = ak;
                            if (ck < MAXC && ak < MAXA) {
                                tpe_n_loc[ck] += 1;
                                tpe_a_loc[ck] += ak;
                                tpe_h_loc[ck * MAXA + ak] += 1;
                            }
                        }
                        amax_all[ip] = (double)amax;
                        for (size_t k = 0; k < tp_cc.size(); ++k) {
                            if (tp_cc[k] < MAXC) {
                                crot_loc[tp_cc[k]] += tp_rot[k];
                                cins_loc[tp_cc[k]] += tp_ins[k];
                            }
                        }
                        if (ip < (int)saved_paths.size()) {
                            for (size_t k = 0; k < tp_c.size(); ++k)
                                saved_paths[ip].push_back({tp_c[k], tp_a[k]});
                        }
                        break;
                    }
                    n_prev = n_cur; c_prev = c_cur; a_prev = a_cur;
                }
            }
            #pragma omp critical
            {
                for (int c = 0; c < MAXC; ++c) {
                    eq_w_tot[c] += eq_w_loc[c];
                    eq_a_tot[c] += eq_a_loc[c];
                    tpe_n_tot[c] += tpe_n_loc[c];
                    tpe_a_tot[c] += tpe_a_loc[c];
                    cross_rot_tot[c] += crot_loc[c];
                    cross_ins_tot[c] += cins_loc[c];
                }
                for (int k = 0; k < MAXC * MAXA; ++k) {
                    eq_hist2d[k] += eq_h_loc[k];
                    tpe_hist2d[k] += tpe_h_loc[k];
                }
            }
        }

        std::vector<double> fpts, tpts, amaxs;
        for (int ip = 0; ip < p.n_paths; ++ip) {
            if (fpt_all[ip] > 0) {
                fpts.push_back(fpt_all[ip]);
                tpts.push_back(tpt_all[ip]);
                amaxs.push_back(amax_all[ip]);
            }
        }
        int n_done = (int)fpts.size();
        double rho_b = 0.0; long long rcnt = 0;
        for (int ip = 0; ip < p.n_paths; ++ip) { rho_b += rho_sum[ip]; rcnt += rho_cnt[ip]; }
        if (rcnt > 0) rho_b /= rcnt;

        double mfpt = 0.0, fpt_sd = 0.0, mfpt_se = 0.0, tpt_m = 0.0, tpt_sd = 0.0, amax_m = 0.0;
        if (n_done > 0) {
            for (double x : fpts) mfpt += x; mfpt /= n_done;
            for (double x : tpts) tpt_m += x; tpt_m /= n_done;
            for (double x : amaxs) amax_m += x; amax_m /= n_done;
            if (n_done > 1) {
                for (double x : fpts) fpt_sd += (x - mfpt) * (x - mfpt);
                fpt_sd = std::sqrt(fpt_sd / (n_done - 1));
                mfpt_se = fpt_sd / std::sqrt((double)n_done);
                for (double x : tpts) tpt_sd += (x - tpt_m) * (x - tpt_m);
                tpt_sd = std::sqrt(tpt_sd / (n_done - 1));
            }
        }
        int N = p.L * p.L * p.L;
        double fpt_cv = (mfpt > 0) ? fpt_sd / mfpt : 0.0;
        double tpt_cv = (tpt_m > 0) ? tpt_sd / tpt_m : 0.0;
        // Correct censored-tail MLE for exponential rate when timeouts occur: n_done / sum(min(t, Tmax))!
        double sum_t_all = 0.0;
        for (int ip = 0; ip < p.n_paths; ++ip) sum_t_all += (fpt_all[ip] > 0) ? fpt_all[ip] : (double)p.max_sweeps;
        double mfpt_mle = (n_done > 0) ? sum_t_all / n_done : 0.0;
        double J_rate = (mfpt_mle > 0) ? 1.0 / (mfpt_mle * N) : 0.0;

        // "eq" is the observed stopped-path reference, including reactive frames.
        std::vector<double> eq_a_c(MAXC, 0.0), tpe_a_c(MAXC, 0.0), kl_c(MAXC, 0.0);
        double w_tpe_sum = 0.0, mean_da = 0.0, mean_kl = 0.0, r_seq_tot = 0.0, r_rot_sum = 0.0, r_all_sum = 0.0;
        for (int c = 0; c <= std::min(MAXC - 1, p.c_B); ++c) {
            if (eq_w_tot[c] > 0) eq_a_c[c] = eq_a_tot[c] / eq_w_tot[c];
            if (tpe_n_tot[c] > 0) {
                tpe_a_c[c] = tpe_a_tot[c] / tpe_n_tot[c];
                // Compute KL divergence for slice c
                double kl = 0.0;
                for (int a = 0; a < MAXA; ++a) {
                    long long tn = tpe_hist2d[c * MAXA + a];
                    long long en = eq_hist2d[c * MAXA + a];
                    if (tn > 0 && en > 0) {
                        double pr = (double)tn / tpe_n_tot[c];
                        double pe = (double)en / eq_w_tot[c];
                        kl += pr * std::log(pr / pe);
                    }
                }
                kl_c[c] = kl;
                if (c < p.c_B) {
                    w_tpe_sum += tpe_n_tot[c];
                    mean_da += tpe_n_tot[c] * (tpe_a_c[c] - eq_a_c[c]);
                    mean_kl += tpe_n_tot[c] * kl;
                }
            }
            if (c >= 4 && c <= p.c_B) {
                r_rot_sum += cross_rot_tot[c];
                r_all_sum += cross_rot_tot[c] + cross_ins_tot[c];
            }
        }
        if (w_tpe_sum > 0) { mean_da /= w_tpe_sum; mean_kl /= w_tpe_sum; }
        if (r_all_sum > 0) r_seq_tot = r_rot_sum / r_all_sum;

        // L_dyn across saved paths
        double Ldyn_m = 0.0; int n_sp = 0;
        for (int ip = 0; ip < loop_launches; ++ip) {
            const auto &path = saved_paths[ip];
            if (path.size() < 2) continue;
            double acc = 0.0;
            for (size_t k = 1; k < path.size(); ++k) {
                int c0 = path[k - 1].first, a0 = path[k - 1].second;
                int c1 = path[k].first, a1 = path[k].second;
                if (c0 < MAXC && c1 < MAXC) {
                    double am = 0.5 * (a0 + a1);
                    double aem = 0.5 * (eq_a_c[c0] + eq_a_c[c1]);
                    acc += (am - aem) * (c1 - c0);
                }
            }
            Ldyn_m += acc / p.c_B;
            ++n_sp;
        }
        if (n_sp > 0) Ldyn_m /= n_sp;

        if (p.audit) {
            std::ofstream paths(p.out_prefix + "_paths.txt");
            std::ofstream ref(p.out_prefix + "_reference.txt");
            for (int ip = 0; ip < p.n_paths; ++ip) {
                for (const auto &state : saved_paths[ip])
                    paths << ip << " " << state.first << " " << state.second << "\n";
                for (int c = 0; c <= std::min(MAXC - 1, p.c_B); ++c)
                    ref << ip << " " << c << " " << ref_w[ip * MAXC + c] << " "
                        << ref_a[ip * MAXC + c] << "\n";
            }
        }
        std::ofstream fs(p.out_prefix + "_summary.txt");
        fs << "L=" << p.L << " Q=" << p.Q << " mcry=" << p.m_cry << " mden=" << p.m_den
           << " Jiso=" << p.J_iso << " Jcry=" << p.J_cry << " mu=" << p.mu << " prot=" << p.p_rot
           << " cB=" << p.c_B << " n_done=" << n_done << " n_paths=" << p.n_paths
           << " rho_sol=" << rho_b << " mfpt_mle=" << mfpt_mle << " mfpt_obs=" << mfpt
           << " mfpt_se=" << mfpt_se << " fpt_cv=" << fpt_cv << " J_rate=" << J_rate
           << " tpt_mean=" << tpt_m << " tpt_cv=" << tpt_cv << " amax_tpe=" << amax_m
           << " mean_da_tpe=" << mean_da << " mean_kl_tpe=" << mean_kl
           << " L_dyn=" << Ldyn_m << " n_loop=" << n_sp << " R_seq=" << r_seq_tot << "\n";
        fs << "# c eq_w eq_a_mean tpe_n tpe_a_mean da_tpe kl_c cross_rot cross_ins\n";
        for (int c = 0; c <= std::min(MAXC - 1, p.c_B); ++c) {
            if (eq_w_tot[c] > 0 || tpe_n_tot[c] > 0)
                fs << c << " " << eq_w_tot[c] << " " << eq_a_c[c] << " " << tpe_n_tot[c]
                   << " " << tpe_a_c[c] << " " << (tpe_a_c[c] - eq_a_c[c]) << " " << kl_c[c]
                   << " " << cross_rot_tot[c] << " " << cross_ins_tot[c] << "\n";
        }
        fs.close();
        std::printf("MFPT L=%d md=%d mc=%d Ji=%.2f mu=%.2f pr=%.2f done=%d/%d rho=%.4f mfpt=%.1f fCV=%.2f J=%.2e tpt=%.1f tCV=%.2f amax=%.1f da=%.2f KL=%.3f Ldyn=%.2f Rseq=%.3f\n",
                    p.L, p.m_den, p.m_cry, p.J_iso, p.mu, p.p_rot, n_done, p.n_paths,
                    rho_b, mfpt_mle, fpt_cv, J_rate, tpt_m, tpt_cv, amax_m, mean_da, mean_kl, Ldyn_m, r_seq_tot);
        return 0;
    }

    if (p.mode == "shoot") {
        // Shooting at observed c0,a0 sampled with harmonic restraints near the targets.
        auto a_vals = parse_ints(p.a_grid_str);
        int per_a = std::max(1, p.n_shoot_configs / (int)a_vals.size());
        struct Row { int a_tgt, c0, a0, toB, toA, undec; double qh, qse; };
        int total_cfgs = per_a * (int)a_vals.size();
        std::vector<Row> rows(total_cfgs);

        #pragma omp parallel
        {
            Lattice lat(p.L, p.Q, p.m_cry, p.m_den, p.J_iso, p.J_cry, p.mu);
            std::vector<uint8_t> snap(lat.N), bak(lat.N);
            #pragma omp for schedule(dynamic, 1)
            for (int ia = 0; ia < (int)a_vals.size(); ++ia) {
                int at = a_vals[ia];
                XorShift64 rng(p.seed + 7919ULL * (uint64_t)(ia + 1));
                lat.seed_cluster(p.c_shoot, at, rng);
                int n_cur = 0, c_cur = 0;
                lat.largest_cluster(n_cur, c_cur);
                int a_cur = n_cur - c_cur;
                auto bias = [&](int c, int a) {
                    return 0.5 * 0.35 * (c - p.c_shoot) * (c - p.c_shoot) + 0.5 * 0.20 * (a - at) * (a - at);
                };
                double U_cur = bias(c_cur, a_cur);
                for (int b = 0; b < 400; ++b) {
                    bak = lat.s;
                    for (int m = 0; m < 64; ++m) lat.step_one(rng, p.p_rot);
                    int nn = 0, cc = 0;
                    lat.largest_cluster(nn, cc);
                    int aa = nn - cc;
                    double Un = bias(cc, aa);
                    if (Un <= U_cur || rng.uniform() < std::exp(-(Un - U_cur))) {
                        c_cur = cc; a_cur = aa; U_cur = Un;
                    } else lat.s = bak;
                }
                for (int ic = 0; ic < per_a; ++ic) {
                    for (int b = 0; b < 150; ++b) {
                        bak = lat.s;
                        for (int m = 0; m < 64; ++m) lat.step_one(rng, p.p_rot);
                        int nn = 0, cc = 0;
                        lat.largest_cluster(nn, cc);
                        int aa = nn - cc;
                        double Un = bias(cc, aa);
                        if (Un <= U_cur || rng.uniform() < std::exp(-(Un - U_cur))) {
                            c_cur = cc; a_cur = aa; U_cur = Un;
                        } else lat.s = bak;
                    }
                    snap = lat.s;
                    int c0 = c_cur, a0 = a_cur;
                    int toB = 0, toA = 0, undec = 0;
                    for (int sh = 0; sh < p.m_shots; ++sh) {
                        lat.s = snap;
                        bool done = false;
                        for (int sw = 0; sw < 400; ++sw) {
                            for (int m = 0; m < lat.N; ++m) lat.step_one(rng, p.p_rot);
                            int nn = 0, cc = 0;
                            lat.largest_cluster(nn, cc);
                            if (cc >= p.c_B) { ++toB; done = true; break; }
                            if (cc <= p.c_A) { ++toA; done = true; break; }
                        }
                        if (!done) ++undec;
                    }
                    lat.s = snap;
                    int td = toB + toA;
                    double qh = (td > 0) ? (double)toB / td : 0.0;
                    double qse = (td > 0) ? std::sqrt(qh * (1.0 - qh) / td) : 0.0;
                    rows[ia * per_a + ic] = {at, c0, a0, toB, toA, undec, qh, qse};
                }
            }
        }
        std::ofstream fo(p.out_prefix + "_committor.csv");
        fo << "a_tgt,c0,a0,toB,toA,undec,q_hat,q_se\n";
        for (const auto &r : rows)
            fo << r.a_tgt << "," << r.c0 << "," << r.a0 << "," << r.toB << "," << r.toA << "," << r.undec << "," << r.qh << "," << r.qse << "\n";
        fo.close();
        for (int at : a_vals) {
            double qs = 0, a0m = 0, c0m = 0; int cnt = 0;
            for (const auto &r : rows) if (r.a_tgt == at) { qs += r.qh; a0m += r.a0; c0m += r.c0; ++cnt; }
            std::printf("SHOOT Ji=%.2f mu=%.2f pr=%.2f a_tgt=%2d: <c0>=%.1f <a0>=%.1f <q>=%.3f (n=%d, m=%d)\n",
                        p.J_iso, p.mu, p.p_rot, at, c0m / cnt, a0m / cnt, qs / cnt, cnt, p.m_shots);
        }
        return 0;
    }

    if (p.mode == "us") {
        // Parallel grid of 2D US windows in (c, a) saved as sparse histogram files
        // Single window mode for easy driver script OR check single window
        XorShift64 rng(p.seed);
        Lattice lat(p.L, p.Q, p.m_cry, p.m_den, p.J_iso, p.J_cry, p.mu);
        lat.seed_cluster(p.c_tgt, p.a_tgt, rng);
        auto bias = [&](int c, int a) {
            double dc = c - p.c_tgt, da = a - p.a_tgt;
            return 0.5 * p.kc * dc * dc + 0.5 * p.ka * da * da;
        };
        int n_cur = 0, c_cur = 0;
        lat.largest_cluster(n_cur, c_cur);
        int a_cur = n_cur - c_cur;
        double U_cur = bias(c_cur, a_cur);
        std::vector<uint8_t> bak(lat.N);
        const int MAXC = 80, MAXA = 180;
        std::vector<long long> hist(MAXC * MAXA, 0);
        int n_acc = 0, tot = p.eq_blocks + p.n_blocks;
        for (int b = 0; b < tot; ++b) {
            bak = lat.s;
            for (int m = 0; m < p.sub_moves; ++m) lat.step_one(rng, p.p_rot);
            int nn = 0, cc = 0;
            lat.largest_cluster(nn, cc);
            int aa = nn - cc;
            double Un = bias(cc, aa);
            if (Un <= U_cur || rng.uniform() < std::exp(-(Un - U_cur))) {
                c_cur = cc; a_cur = aa; U_cur = Un;
                if (b >= p.eq_blocks) ++n_acc;
            } else lat.s = bak;
            if (b >= p.eq_blocks && c_cur < MAXC && a_cur < MAXA) hist[c_cur * MAXA + a_cur]++;
        }
        std::ofstream fo(p.out_prefix);
        fo << "# ctgt=" << p.c_tgt << " atgt=" << p.a_tgt << " kc=" << p.kc << " ka=" << p.ka
           << " nblocks=" << p.n_blocks << " acc=" << (double)n_acc / p.n_blocks << "\n";
        for (int c = 0; c < MAXC; ++c)
            for (int a = 0; a < MAXA; ++a)
                if (hist[c * MAXA + a] > 0) fo << c << " " << a << " " << hist[c * MAXA + a] << "\n";
        fo.close();
        return 0;
    }
    return 1;
}
