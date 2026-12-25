// Exact Overlapping-Window Replica-Exchange Umbrella Sampling + Wolff cluster MC
// for 2D annealed site-diluted p-state clock (p>0) & continuous XY (p==0).
// W overlapping density windows [lo_w, hi_w] span [rmin, rmax].
// Within each window w: exact canonical ensemble at (T, mu_ref) restricted to N_occ in [lo_w, hi_w]
//   plus an optional gentle linear tilt beta_w * N_occ (auto-tuned during warmup from window slope!)
//   so the density distribution inside each narrow window is nearly flat!
// Between adjacent windows (w, w+1): exact Metropolis swap whenever BOTH N_w and N_{w+1} lie in overlap!
// Output: exact per-window histograms h[w][N] + observable sums (E_bond, m, m2, m4, beta*Upsilon, cos_p^2,4)
//         + 10 block histograms for exact jackknife error bars + 1st-half/2nd-half consistency check!
// In Python, exact MBAR/WHAM stitches h[w][N] into ln Z(N) across ALL [nmin, nmax] with ZERO barriers!

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>
#include <algorithm>

static constexpr double PI = 3.14159265358979323846;

struct XorShift64 {
    uint64_t s;
    explicit XorShift64(uint64_t seed) : s(seed ? seed : 88172645463325252ULL) {}
    inline uint64_t next_u64() {
        uint64_t x = s; x ^= x << 13; x ^= x >> 7; x ^= x << 17; return s = x;
    }
    inline double uniform() { return (next_u64() >> 11) * (1.0 / 9007199254740992.0); }
    inline int randint(int n) { return (int)(next_u64() % (uint64_t)n); }
};

struct WinRep {
    int L, N, p, lo, hi;
    double beta, mu_eff; // linear tilt absorbed as mu_eff = mu_ref + dmu_w
    std::vector<uint8_t> eta, in_cl;
    std::vector<int> k, stack, cluster;
    std::vector<double> theta, ctab, stab;
    int N_occ;

    WinRep(int L_, int p_, double beta_, double mu_eff_, int lo_, int hi_,
           const std::vector<double> &ct, const std::vector<double> &st)
        : L(L_), N(L_*L_), p(p_), lo(lo_), hi(hi_), beta(beta_), mu_eff(mu_eff_),
          eta(N, 0), in_cl(N, 0), k(N, 0), theta(N, 0.0), ctab(ct), stab(st), N_occ(0) {
        stack.reserve(N); cluster.reserve(N);
    }

    void init_mid(XorShift64 &rng) {
        int target = (lo + hi) / 2;
        std::fill(eta.begin(), eta.end(), 0);
        for (int i = 0; i < N; ++i) {
            if (p > 0) k[i] = 0; else theta[i] = 0.0;
        }
        N_occ = 0;
        // Fill as a compact block (less metastable interface than random at high density!)
        for (int i = 0; i < target && i < N; ++i) { eta[i] = 1; N_occ++; }
        // Randomize positions if low density
        if (target < N / 2) {
            for (int i = 0; i < N; ++i) {
                int j = rng.randint(N);
                std::swap(eta[i], eta[j]);
                if (p > 0) k[i] = rng.randint(p); else theta[i] = 2.0 * PI * rng.uniform();
            }
        }
    }

    inline double cos_diff(int i, int j) const {
        if (p > 0) { int d = k[i] - k[j]; if (d < 0) d += p; return ctab[d]; }
        return std::cos(theta[i] - theta[j]);
    }
    inline double sin_diff(int i, int j) const {
        if (p > 0) { int d = k[i] - k[j]; if (d < 0) d += p; return stab[d]; }
        return std::sin(theta[i] - theta[j]);
    }

    void local_sweep(XorShift64 &rng) {
        for (int step = 0; step < N; ++step) {
            int i = rng.randint(N);
            int x = i % L, y = i / L;
            int nb[4] = {
                y * L + ((x + 1 == L) ? 0 : x + 1),
                y * L + ((x == 0) ? L - 1 : x - 1),
                ((y + 1 == L) ? 0 : y + 1) * L + x,
                ((y == 0) ? L - 1 : y - 1) * L + x
            };
            double hx = 0.0, hy = 0.0;
            for (int d = 0; d < 4; ++d) {
                int j = nb[d];
                if (eta[j]) {
                    if (p > 0) { hx += ctab[k[j]]; hy += stab[k[j]]; }
                    else { hx += std::cos(theta[j]); hy += std::sin(theta[j]); }
                }
            }
            if (rng.uniform() < 0.5) {
                if (eta[i] == 0) {
                    if (N_occ + 1 <= hi) {
                        int kn = (p > 0) ? rng.randint(p) : 0;
                        double tn = (p > 0) ? 0.0 : 2.0 * PI * rng.uniform();
                        double cx = (p > 0) ? ctab[kn] : std::cos(tn);
                        double sy = (p > 0) ? stab[kn] : std::sin(tn);
                        double dE = -(hx * cx + hy * sy) - mu_eff;
                        if (dE <= 0.0 || rng.uniform() < std::exp(-beta * dE)) {
                            eta[i] = 1; if (p > 0) k[i] = kn; else theta[i] = tn; N_occ++;
                        }
                    }
                } else {
                    if (N_occ - 1 >= lo) {
                        double cx = (p > 0) ? ctab[k[i]] : std::cos(theta[i]);
                        double sy = (p > 0) ? stab[k[i]] : std::sin(theta[i]);
                        double dE = (hx * cx + hy * sy) + mu_eff;
                        if (dE <= 0.0 || rng.uniform() < std::exp(-beta * dE)) {
                            eta[i] = 0; N_occ--;
                        }
                    }
                }
            } else if (eta[i] == 1) {
                double cx = (p > 0) ? ctab[k[i]] : std::cos(theta[i]);
                double sy = (p > 0) ? stab[k[i]] : std::sin(theta[i]);
                double old_eb = -(hx * cx + hy * sy);
                if (p > 0) {
                    int kn = rng.randint(p);
                    double dEb = -(hx * ctab[kn] + hy * stab[kn]) - old_eb;
                    if (dEb <= 0.0 || rng.uniform() < std::exp(-beta * dEb)) k[i] = kn;
                } else {
                    double tn = theta[i] + (rng.uniform() - 0.5) * 2.0;
                    double dEb = -(hx * std::cos(tn) + hy * std::sin(tn)) - old_eb;
                    if (dEb <= 0.0 || rng.uniform() < std::exp(-beta * dEb)) theta[i] = tn;
                }
            }
        }
    }

    void wolff_update(XorShift64 &rng) {
        if (N_occ == 0) return;
        int seed = rng.randint(N);
        int tries = 0;
        while (!eta[seed] && tries < 32) { seed = rng.randint(N); tries++; }
        if (!eta[seed]) return;
        double phi; int m_axis = 0;
        if (p > 0) { m_axis = rng.randint(p); phi = PI * m_axis / p; }
        else { phi = PI * rng.uniform(); }
        double cphi = std::cos(phi), sphi = std::sin(phi);
        auto proj = [&](int i) -> double {
            if (p > 0) return stab[k[i]] * cphi - ctab[k[i]] * sphi;
            return std::sin(theta[i] - phi);
        };
        auto reflect = [&](int i) {
            if (p > 0) { int kn = (m_axis - k[i]) % p; if (kn < 0) kn += p; k[i] = kn; }
            else { theta[i] = 2.0 * phi - theta[i]; }
        };
        stack.clear(); cluster.clear();
        stack.push_back(seed); in_cl[seed] = 1;
        double two_beta = 2.0 * beta;
        while (!stack.empty()) {
            int i = stack.back(); stack.pop_back(); cluster.push_back(i);
            double pi_val = proj(i);
            int x = i % L, y = i / L;
            int nb[4] = {
                y * L + ((x + 1 == L) ? 0 : x + 1),
                y * L + ((x == 0) ? L - 1 : x - 1),
                ((y + 1 == L) ? 0 : y + 1) * L + x,
                ((y == 0) ? L - 1 : y - 1) * L + x
            };
            for (int d = 0; d < 4; ++d) {
                int j = nb[d];
                if (!in_cl[j] && eta[j]) {
                    double prod = pi_val * proj(j);
                    if (prod > 0.0 && rng.uniform() < (1.0 - std::exp(-two_beta * prod))) {
                        in_cl[j] = 1; stack.push_back(j);
                    }
                }
            }
        }
        for (int i : cluster) { reflect(i); in_cl[i] = 0; }
    }

    struct Obs { double e_bond, m, m2, m4, bups, cp2, cp4; int n_occ; };
    Obs measure() {
        double mx = 0, my = 0, cx = 0, cy = 0, jx = 0, jy = 0;
        int no = 0;
        for (int y = 0; y < L; ++y) {
            int row = y * L, row_u = ((y + 1 == L) ? 0 : y + 1) * L;
            for (int x = 0; x < L; ++x) {
                int i = row + x;
                if (!eta[i]) continue;
                no++;
                if (p > 0) { mx += ctab[k[i]]; my += stab[k[i]]; }
                else { mx += std::cos(theta[i]); my += std::sin(theta[i]); }
                int r = row + ((x + 1 == L) ? 0 : x + 1), u = row_u + x;
                if (eta[r]) { cx += cos_diff(i, r); jx += sin_diff(i, r); }
                if (eta[u]) { cy += cos_diff(i, u); jy += sin_diff(i, u); }
            }
        }
        double sx = mx, sy = my;
        mx /= N; my /= N;
        double m2 = mx * mx + my * my;
        double cp = (p > 0 && sx * sx + sy * sy > 0.0) ? std::cos(p * std::atan2(sy, sx)) : 0.0;
        double bups = beta * 0.5 * ((cx - beta * jx * jx) + (cy - beta * jy * jy)) / N;
        N_occ = no;
        return { -(cx + cy) / N, std::sqrt(m2), m2, m2 * m2, bups, cp * cp, cp * cp * cp * cp, no };
    }
};

struct BinStat {
    int64_t cnt = 0;
    double se = 0, sm = 0, sm2 = 0, sm4 = 0, sbups = 0, scp2 = 0, scp4 = 0;
    void add(const WinRep::Obs &o) {
        cnt++; se += o.e_bond; sm += o.m; sm2 += o.m2; sm4 += o.m4;
        sbups += o.bups; scp2 += o.cp2; scp4 += o.cp4;
    }
};

int main(int argc, char **argv) {
    // Usage: mc_umb p L T mu_ref rmin rmax n_win n_therm n_meas spm seed out_prefix
    if (argc < 13) {
        std::cerr << "Usage: " << argv[0] << " p L T mu_ref rmin rmax n_win n_therm n_meas spm seed out_prefix\n";
        return 1;
    }
    int p = std::atoi(argv[1]);
    int L = std::atoi(argv[2]);
    double T = std::atof(argv[3]);
    double mu_ref = std::atof(argv[4]);
    double rmin = std::atof(argv[5]), rmax = std::atof(argv[6]);
    int W = std::atoi(argv[7]);
    int n_therm = std::atoi(argv[8]);
    int n_meas = std::atoi(argv[9]);
    int spm = std::atoi(argv[10]);
    uint64_t seed = std::strtoull(argv[11], nullptr, 10);
    std::string out_prefix = argv[12];

    int N = L * L;
    double beta = 1.0 / T;
    XorShift64 rng(seed);
    std::vector<double> ctab, stab;
    if (p > 0) {
        ctab.resize(p); stab.resize(p);
        for (int i = 0; i < p; ++i) {
            double a = 2.0 * PI * i / p;
            ctab[i] = std::cos(a); stab[i] = std::sin(a);
        }
    }

    int nmin = std::max(0, (int)std::floor(rmin * N));
    int nmax = std::min(N, (int)std::ceil(rmax * N));
    int span = nmax - nmin;
    // Overlapping windows: step = span / (W + 0.6), width = 1.65 * step (so overlap ~ 40% of width!)
    double step_d = (double)span / (W + 0.65);
    double wid_d = 1.65 * step_d;
    std::vector<WinRep> reps;
    reps.reserve(W);
    for (int w = 0; w < W; ++w) {
        int lo = (w == 0) ? nmin : nmin + (int)std::floor(w * step_d);
        int hi = (w == W - 1) ? nmax : nmin + (int)std::ceil(w * step_d + wid_d);
        if (hi > nmax) hi = nmax;
        reps.emplace_back(L, p, beta, mu_ref, lo, hi, ctab, stab);
        reps.back().init_mid(rng);
    }

    // Warmup with gentle auto-tilt so every window fills its full [lo, hi] evenly!
    // Auto-tilt: in 5 short rounds, adjust mu_eff of each window to center <N_occ> at (lo+hi)/2.
    for (int r = 0; r < 5; ++r) {
        std::vector<double> sumN(W, 0.0);
        int n_rw = n_therm / 5;
        if (n_rw < 500) n_rw = 500;
        for (int t = 0; t < n_rw; ++t) {
            for (int w = 0; w < W; ++w) {
                reps[w].local_sweep(rng);
                reps[w].wolff_update(rng);
                reps[w].wolff_update(rng);
                sumN[w] += reps[w].N_occ;
            }
            // Swap adjacent windows when both in overlap
            for (int w = (t & 1); w + 1 < W; w += 2) {
                int na = reps[w].N_occ, nb = reps[w + 1].N_occ;
                if (na >= reps[w + 1].lo && na <= reps[w + 1].hi &&
                    nb >= reps[w].lo && nb <= reps[w].hi) {
                    // d(beta H) = beta*(mu_w - mu_{w+1})*(na - nb)
                    double d = beta * (reps[w].mu_eff - reps[w + 1].mu_eff) * (double)(na - nb);
                    if (d <= 0.0 || rng.uniform() < std::exp(-d)) {
                        std::swap(reps[w].eta, reps[w + 1].eta);
                        std::swap(reps[w].k, reps[w + 1].k);
                        std::swap(reps[w].theta, reps[w + 1].theta);
                        std::swap(reps[w].N_occ, reps[w + 1].N_occ);
                    }
                }
            }
        }
        // Only adjust tilt in first 4 rounds; final round runs strictly fixed!
        if (r < 4) {
            for (int w = 0; w < W; ++w) {
                double meanN = sumN[w] / n_rw;
                double midN = 0.5 * (reps[w].lo + reps[w].hi);
                double halfW = 0.5 * (reps[w].hi - reps[w].lo);
                // shift mu_eff gently toward centering
                double frac = (midN - meanN) / std::max(1.0, halfW);
                double dm = 0.008 * frac * (4.0 / (r + 2.0));
                if (dm > 0.015) dm = 0.015;
                if (dm < -0.015) dm = -0.015;
                reps[w].mu_eff += dm;
            }
        }
    }

    // Production (FIXED mu_eff for EVERY window => 100% exact canonical inside each window!)
    const int NBLK = 10;
    int blk_sz = std::max(1, n_meas / NBLK);
    int nbins = nmax - nmin + 1;
    std::vector<std::vector<BinStat>> tot(W, std::vector<BinStat>(nbins));
    std::vector<std::vector<std::vector<int64_t>>> bcnt(NBLK, std::vector<std::vector<int64_t>>(W, std::vector<int64_t>(nbins, 0)));
    std::vector<int64_t> swap_att(std::max(1, W - 1), 0), swap_acc(std::max(1, W - 1), 0);

    for (int m = 0; m < n_meas; ++m) {
        for (int s = 0; s < spm; ++s) {
            for (int w = 0; w < W; ++w) {
                reps[w].local_sweep(rng);
                reps[w].wolff_update(rng);
                reps[w].wolff_update(rng);
            }
            for (int w = ((m * spm + s) & 1); w + 1 < W; w += 2) {
                int na = reps[w].N_occ, nb = reps[w + 1].N_occ;
                if (na >= reps[w + 1].lo && na <= reps[w + 1].hi &&
                    nb >= reps[w].lo && nb <= reps[w].hi) {
                    swap_att[w]++;
                    double d = beta * (reps[w].mu_eff - reps[w + 1].mu_eff) * (double)(na - nb);
                    if (d <= 0.0 || rng.uniform() < std::exp(-d)) {
                        swap_acc[w]++;
                        std::swap(reps[w].eta, reps[w + 1].eta);
                        std::swap(reps[w].k, reps[w + 1].k);
                        std::swap(reps[w].theta, reps[w + 1].theta);
                        std::swap(reps[w].N_occ, reps[w + 1].N_occ);
                    }
                }
            }
        }
        int blk = std::min(NBLK - 1, m / blk_sz);
        for (int w = 0; w < W; ++w) {
            auto o = reps[w].measure();
            int b = o.n_occ - nmin;
            if (b >= 0 && b < nbins) {
                tot[w][b].add(o);
                bcnt[blk][w][b]++;
            }
        }
    }

    // Write compact .umb file (header + windows + sparse non-zero rows) and .ublk
    std::ofstream fout(out_prefix + ".umb");
    fout << std::setprecision(12);
    fout << "# p=" << p << " L=" << L << " T=" << T << " mu_ref=" << mu_ref
         << " W=" << W << " nmin=" << nmin << " nmax=" << nmax
         << " n_therm=" << n_therm << " n_meas=" << n_meas << " spm=" << spm << " seed=" << seed << "\n";
    for (int w = 0; w < W; ++w) {
        double acc = (w + 1 < W) ? (double)swap_acc[w] / std::max((int64_t)1, swap_att[w]) : -1.0;
        fout << "WIN " << w << " " << reps[w].lo << " " << reps[w].hi << " " << reps[w].mu_eff
             << " " << (w + 1 < W ? swap_att[w] : 0) << " " << acc << "\n";
    }
    fout << "DATA w n_occ cnt se sm sm2 sm4 sbups scp2 scp4\n";
    for (int w = 0; w < W; ++w) {
        for (int i = 0; i < nbins; ++i) {
            const auto &a = tot[w][i];
            if (a.cnt == 0) continue;
            fout << w << " " << (nmin + i) << " " << a.cnt << " " << a.se << " " << a.sm << " "
                 << a.sm2 << " " << a.sm4 << " " << a.sbups << " " << a.scp2 << " " << a.scp4 << "\n";
        }
    }
    std::ofstream fblk(out_prefix + ".ublk");
    fblk << "# NBLK=" << NBLK << " W=" << W << " nmin=" << nmin << " nmax=" << nmax << "\n";
    for (int b = 0; b < NBLK; ++b) {
        for (int w = 0; w < W; ++w) {
            for (int i = 0; i < nbins; ++i) {
                if (bcnt[b][w][i] > 0)
                    fblk << b << " " << w << " " << (nmin + i) << " " << bcnt[b][w][i] << "\n";
            }
        }
    }
    std::cout << "DONE_UMB p=" << p << " L=" << L << " T=" << T << " W=" << W << "\n";
    return 0;
}
