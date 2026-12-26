#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <sstream>
#include <string>
#include <vector>

// Fast deterministic RNG (xoshiro256** seeded via SplitMix64)
struct RNG {
    uint64_t s[4];
    static uint64_t splitmix64(uint64_t &x) {
        uint64_t z = (x += 0x9e3779b97f4a7c15ULL);
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        return z ^ (z >> 31);
    }
    explicit RNG(uint64_t seed) {
        uint64_t x = seed;
        for (int i = 0; i < 4; ++i) s[i] = splitmix64(x);
    }
    static inline uint64_t rotl(uint64_t x, int k) {
        return (x << k) | (x >> (64 - k));
    }
    inline uint64_t next_u64() {
        const uint64_t result = rotl(s[1] * 5, 7) * 9;
        const uint64_t t = s[1] << 17;
        s[2] ^= s[0];
        s[3] ^= s[1];
        s[1] ^= s[2];
        s[0] ^= s[3];
        s[2] ^= t;
        s[3] = rotl(s[3], 45);
        return result;
    }
    inline double next_double() {
        return (next_u64() >> 11) * (1.0 / 9007199254740992.0);
    }
    inline uint32_t next_bounded(uint32_t bound) {
        return static_cast<uint32_t>((static_cast<unsigned __int128>(next_u64()) * bound) >> 64);
    }
};

struct FastPoisson {
    double lambda;
    bool use_table;
    std::vector<double> cdf;
    std::vector<uint64_t> cdf_u64;
    // The high 12 bits index a lower bound for the same integer inverse CDF.
    // This removes unpredictable branches without changing the variates.
    static constexpr int BITS = 12;
    uint8_t lower[1U << BITS] = {};
    std::poisson_distribution<int> fallback;
    std::mt19937_64 mt;

    FastPoisson(double lam, uint64_t seed) : lambda(lam), use_table(lam <= 20.0), fallback(lam > 0 ? lam : 1e-9), mt(seed) {
        if (use_table) {
            double p = std::exp(-lambda);
            double sum = p;
            cdf.push_back(sum);
            int k = 0;
            while (sum < 1.0 - 1e-15 && k < 200) {
                ++k;
                p *= lambda / static_cast<double>(k);
                sum += p;
                cdf.push_back(sum);
            }
            cdf.back() = 1.0;
            for (double c : cdf) {
                double scaled = std::min(1.0, c) * 18446744073709551615.0;
                cdf_u64.push_back(c >= 1.0 ? UINT64_MAX : static_cast<uint64_t>(scaled));
            }
            cdf_u64.back() = UINT64_MAX;
            int j = 0;
            for (unsigned b = 0; b < (1U << BITS); ++b) {
                uint64_t lo = static_cast<uint64_t>(b) << (64 - BITS);
                while (lo > cdf_u64[j]) ++j;
                lower[b] = static_cast<uint8_t>(j);
            }
        }
    }
    inline int table_sample(RNG &rng) const {
        uint64_t u = rng.next_u64();
        int k = lower[u >> (64 - BITS)];
        while (u > cdf_u64[k]) ++k;
        return k;
    }
    inline int sample(RNG &rng) {
        if (lambda <= 0.0) return 0;
        return use_table ? table_sample(rng) : fallback(mt);
    }
};

// Take one time step in neuron order. Keep a local copy of the RNG state
// in the loop, returning it before jitter is drawn. The two explicit FMAs
// match the original -O3 -march=native build on x86 with FMA support.
template<bool Table>
static int update_cells(int N, double *v, int *ref_left, int16_t *re_cur,
                        int16_t *ri_cur, int *fired, FastPoisson &drive,
                        RNG &rng, double decay, double J, double gJ,
                        double theta, double vr, int refractory) {
    RNG stream = rng;
    int count = 0;
    for (int i = 0; i < N; ++i) {
        const int ne = re_cur[i], ni = ri_cur[i];
        re_cur[i] = ri_cur[i] = 0;
        if (ref_left[i] > 0) {
            --ref_left[i];
            continue;
        }
        const int next = Table ? drive.table_sample(stream) : drive.sample(stream);
        double vi = std::fma(decay, v[i], J * (ne + next));
        vi = std::fma(-gJ, static_cast<double>(ni), vi);
        if (vi >= theta) {
            v[i] = vr;
            ref_left[i] = refractory;
            fired[count++] = i;
        } else {
            v[i] = vi;
        }
    }
    rng = stream;
    return count;
}

struct Params {
    int N = 5000;
    double eps = 0.1;
    int CE = -1;            // if > 0, use fixed C_E and C_I = round(0.25 * C_E)
    double g = 5.0;
    double eta = 0.9;       // nu_ext / nu_thr
    double J = 0.2;         // mV
    double D = 1.8;         // ms
    double tau = 20.0;      // ms
    double tau_rp = 2.0;    // ms
    double theta = 20.0;    // mV
    double vr = 10.0;       // mV
    double dt = 0.05;       // ms
    double T_warm = 2000.0; // ms
    double T_rec = 100000.0;// ms
    double frac = 0.1;      // sampling fraction
    uint64_t seed = 1;
    double dt_pop = 0.5;    // ms bin width for population trace output
    int jitter = 1;         // add Uniform(0, dt) to recorded spike times
    int save_spikes = 0;
    int save_pop = 0;
    int save_cells = 0;   // output per-recorded-cell ISI moments
    int scale_J_sqrtC = 0;  // optional: if 1, scale J = J_arg * sqrt(C_ref / CE)
    int C_ref = 80;
    double perturb_t = -1.0;   // relative to start of recording (ms); if >=0 apply step
    double perturb_dur = 50.0; // ms
    double perturb_deta = 2.0; // additive eta during perturbation
    int same_rec_rng = 0;
    int only_E_rec = 0;
    double dt_bin_override = -1.0; // if >0 use this bin width instead of mean ISI
    double v_floor = -1e9;     // optional lower bound (none in standard Brunel)
    std::string out_prefix = "run";
};

static void print_usage(const char *prog) {
    std::cerr << "Usage: " << prog << " [options]\n"
              << "  --N INT --eps DOUBLE --CE INT --g DOUBLE --eta DOUBLE\n"
              << "  --J DOUBLE --D DOUBLE --tau DOUBLE --tau_rp DOUBLE --theta DOUBLE --vr DOUBLE\n"
              << "  --dt DOUBLE --T_warm DOUBLE --T_rec DOUBLE --frac DOUBLE --seed UINT64\n"
              << "  --dt_pop DOUBLE --jitter 0|1 --save_spikes 0|1 --save_pop 0|1 --save_cells 0|1\n"
              << "  --scale_J_sqrtC 0|1 --C_ref INT --out_prefix STR\n"
              << "  --perturb_t DOUBLE --perturb_dur DOUBLE --perturb_deta DOUBLE\n"
              << "  --only_E_rec 0|1 --dt_bin_override DOUBLE\n";
}

static Params parse_args(int argc, char **argv) {
    Params p;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto need = [&]() -> const char* {
            if (i + 1 >= argc) { std::cerr << "Missing value for " << a << "\n"; std::exit(1); }
            return argv[++i];
        };
        if (a == "--N") p.N = std::atoi(need());
        else if (a == "--eps") p.eps = std::atof(need());
        else if (a == "--CE") p.CE = std::atoi(need());
        else if (a == "--g") p.g = std::atof(need());
        else if (a == "--eta") p.eta = std::atof(need());
        else if (a == "--J") p.J = std::atof(need());
        else if (a == "--D") p.D = std::atof(need());
        else if (a == "--tau") p.tau = std::atof(need());
        else if (a == "--tau_rp") p.tau_rp = std::atof(need());
        else if (a == "--theta") p.theta = std::atof(need());
        else if (a == "--vr") p.vr = std::atof(need());
        else if (a == "--dt") p.dt = std::atof(need());
        else if (a == "--T_warm") p.T_warm = std::atof(need());
        else if (a == "--T_rec") p.T_rec = std::atof(need());
        else if (a == "--frac") p.frac = std::atof(need());
        else if (a == "--seed") p.seed = std::strtoull(need(), nullptr, 10);
        else if (a == "--dt_pop") p.dt_pop = std::atof(need());
        else if (a == "--jitter") p.jitter = std::atoi(need());
        else if (a == "--save_spikes") p.save_spikes = std::atoi(need());
        else if (a == "--save_pop") p.save_pop = std::atoi(need());
        else if (a == "--save_cells") p.save_cells = std::atoi(need());
        else if (a == "--scale_J_sqrtC") p.scale_J_sqrtC = std::atoi(need());
        else if (a == "--C_ref") p.C_ref = std::atoi(need());
        else if (a == "--perturb_t") p.perturb_t = std::atof(need());
        else if (a == "--perturb_dur") p.perturb_dur = std::atof(need());
        else if (a == "--perturb_deta") p.perturb_deta = std::atof(need());
        else if (a == "--only_E_rec") p.only_E_rec = std::atoi(need());
        else if (a == "--dt_bin_override") p.dt_bin_override = std::atof(need());
        else if (a == "--out_prefix") p.out_prefix = need();
        else if (a == "--help" || a == "-h") { print_usage(argv[0]); std::exit(0); }
        else { std::cerr << "Unknown arg: " << a << "\n"; print_usage(argv[0]); std::exit(1); }
    }
    return p;
}

int main(int argc, char **argv) {
    Params p = parse_args(argc, argv);

    const int N = p.N;
    const int NE = static_cast<int>(std::llround(0.8 * N));
    const int NI = N - NE;

    int CE, CI;
    if (p.CE > 0) {
        CE = p.CE;
        CI = static_cast<int>(std::llround(0.25 * CE));
    } else {
        CE = static_cast<int>(std::llround(p.eps * NE));
        CI = static_cast<int>(std::llround(p.eps * NI));
    }
    if (CE >= NE) CE = NE - 1;
    if (CI >= NI) CI = NI - 1;

    double J_eff = p.J;
    if (p.scale_J_sqrtC) {
        J_eff = p.J * std::sqrt(static_cast<double>(p.C_ref) / static_cast<double>(CE));
    }
    const double gJ_eff = p.g * J_eff;

    const int d_steps = std::max(1, static_cast<int>(std::llround(p.D / p.dt)));
    const int rp_steps = std::max(0, static_cast<int>(std::llround(p.tau_rp / p.dt)));
    const int ring_len = d_steps + 1;
    const double decay = std::exp(-p.dt / p.tau);

    // Brunel (2000): nu_thr = theta / (C_E * J * tau), C_ext = C_E
    // Expected external spikes per neuron per dt: lambda_ext = C_E * nu_ext * dt = eta * theta / (J * tau) * dt
    const double lambda_ext = p.eta * (p.theta / (J_eff * p.tau)) * p.dt;
    const double lambda_ext_pert = (p.eta + p.perturb_deta) * (p.theta / (J_eff * p.tau)) * p.dt;

    const int64_t warm_steps = static_cast<int64_t>(std::llround(p.T_warm / p.dt));
    const int64_t rec_steps = static_cast<int64_t>(std::llround(p.T_rec / p.dt));
    const int64_t total_steps = warm_steps + rec_steps;
    const int64_t pert_start = (p.perturb_t >= 0.0) ? warm_steps + static_cast<int64_t>(std::llround(p.perturb_t / p.dt)) : -1;
    const int64_t pert_end = (p.perturb_t >= 0.0) ? pert_start + static_cast<int64_t>(std::llround(p.perturb_dur / p.dt)) : -1;

    const int pop_stride = std::max(1, static_cast<int>(std::llround(p.dt_pop / p.dt)));
    const int64_t n_pop_bins = (rec_steps + pop_stride - 1) / pop_stride;

    // RNG streams: graph, simulation, recording subsample
    RNG rng_graph(p.seed ^ 0xA5A5A5A55A5A5A5AULL);
    RNG rng_sim(p.seed ^ 0x123456789ABCDEF0ULL);
    RNG rng_rec(p.seed ^ 0xFEDCBA9876543210ULL);
    FastPoisson pois(lambda_ext, p.seed ^ 0x3141592653589793ULL);
    FastPoisson pois_pert(lambda_ext_pert, p.seed ^ 0x2718281828459045ULL);

    // Build outgoing CSR graph without replacement per target neuron (fixed in-degree CE, CI)
    std::vector<uint32_t> out_deg(N, 0);
    std::vector<uint32_t> stamp(N, 0);
    // Two-pass would use two RNG passes; faster: store incoming edges temporarily? Or flat pairs!
    // Wait: flat edge list (src) is N*(CE+CI) uint32_t. Actually store out_adj directly using vector<vector<uint32_t>> or pre-reserve.
    std::vector<uint32_t> in_srcs(static_cast<size_t>(N) * static_cast<size_t>(CE + CI));
    const size_t stride_in = static_cast<size_t>(CE + CI);
    for (int i = 0; i < N; ++i) {
        uint32_t cur_stamp = static_cast<uint32_t>(i + 1);
        size_t base = static_cast<size_t>(i) * stride_in;
        int cnt = 0;
        while (cnt < CE) {
            uint32_t j = rng_graph.next_bounded(static_cast<uint32_t>(NE));
            if (j == static_cast<uint32_t>(i) || stamp[j] == cur_stamp) continue;
            stamp[j] = cur_stamp;
            in_srcs[base + cnt++] = j;
            out_deg[j]++;
        }
        while (cnt < CE + CI) {
            uint32_t j = static_cast<uint32_t>(NE) + rng_graph.next_bounded(static_cast<uint32_t>(NI));
            if (j == static_cast<uint32_t>(i) || stamp[j] == cur_stamp) continue;
            stamp[j] = cur_stamp;
            in_srcs[base + cnt++] = j;
            out_deg[j]++;
        }
    }
    // Convert to flat CSR outgoing adjacency
    std::vector<uint64_t> out_off(N + 1, 0);
    for (int i = 0; i < N; ++i) out_off[i + 1] = out_off[i] + out_deg[i];
    std::vector<uint32_t> out_tgt(out_off[N]);
    std::vector<uint64_t> cursor = out_off;
    for (int i = 0; i < N; ++i) {
        size_t base = static_cast<size_t>(i) * stride_in;
        for (size_t k = 0; k < stride_in; ++k) {
            uint32_t src = in_srcs[base + k];
            out_tgt[cursor[src]++] = static_cast<uint32_t>(i);
        }
    }
    for (int i = 0; i < N; ++i) {
        std::sort(out_tgt.begin() + out_off[i], out_tgt.begin() + out_off[i + 1]);
    }
    std::vector<uint32_t>().swap(in_srcs);
    std::vector<uint64_t>().swap(cursor);
    std::vector<uint32_t>().swap(out_deg);

    // Choose recorded subset uniformly without replacement
    const int pool_n = p.only_E_rec ? NE : N;
    const int n_rec = std::max(1, std::min(pool_n, static_cast<int>(std::llround(p.frac * pool_n))));
    std::vector<int> perm(pool_n);
    for (int i = 0; i < pool_n; ++i) perm[i] = i;
    for (int i = 0; i < n_rec; ++i) {
        int j = i + static_cast<int>(rng_rec.next_bounded(static_cast<uint32_t>(pool_n - i)));
        std::swap(perm[i], perm[j]);
    }
    std::vector<uint8_t> is_rec(N, 0);
    for (int i = 0; i < n_rec; ++i) is_rec[perm[i]] = 1;

    // State vectors
    std::vector<double> v(N, 0.0);
    for (int i = 0; i < N; ++i) v[i] = rng_sim.next_double() * p.theta;
    std::vector<int> ref_left(N, 0);
    std::vector<int16_t> ring_e(static_cast<size_t>(ring_len) * static_cast<size_t>(N), 0);
    std::vector<int16_t> ring_i(static_cast<size_t>(ring_len) * static_cast<size_t>(N), 0);
    std::vector<int> fired(N);

    // Online statistics (recording period only)
    int64_t spikes_E = 0, spikes_I = 0, spikes_rec = 0;
    int64_t spikes_rec_h1 = 0, spikes_rec_h2 = 0;
    int64_t spikes_all_h1 = 0, spikes_all_h2 = 0;
    std::vector<double> last_spike(N, -1.0);
    std::vector<double> moments(p.save_cells ? 3*N : 0, 0.0);
    double sum_isi_E = 0.0, sum_isi2_E = 0.0; int64_t cnt_isi_E = 0;
    double sum_isi_I = 0.0, sum_isi2_I = 0.0; int64_t cnt_isi_I = 0;
    double sum_isi_rec = 0.0, sum_isi2_rec = 0.0; int64_t cnt_isi_rec = 0;
    double sum_isi_rec_h1 = 0.0, sum_isi2_rec_h1 = 0.0; int64_t cnt_isi_rec_h1 = 0;
    double sum_isi_rec_h2 = 0.0, sum_isi2_rec_h2 = 0.0; int64_t cnt_isi_rec_h2 = 0;

    // Online synchrony index chi (Golomb & Rinzel 1994) sampled every v_sample_stride steps (~0.5 ms)
    const int v_sample_stride = std::max(1, static_cast<int>(std::llround(0.5 / p.dt)));
    const int n_v_track = std::min(N, 500);
    std::vector<double> v_sum(n_v_track, 0.0), v_sum2(n_v_track, 0.0);
    double vpop_sum = 0.0, vpop_sum2 = 0.0;
    int64_t v_samples = 0;

    // Population counts per dt_pop bin
    std::vector<uint32_t> pop_all(n_pop_bins, 0);
    std::vector<uint32_t> pop_rec(n_pop_bins, 0);

    // Recorded spike times (only stored in RAM if save_spikes or avalanche summary needed)
    std::vector<double> rec_times;
    rec_times.reserve(static_cast<size_t>(std::min<double>(2e7, n_rec * (p.T_rec / 1000.0) * 15.0)));

    // Also track per-step population spike counts during recording? Too big if dt tiny; pop_all at dt_pop is fine.
    // Track silent steps at 1ms bins for quick metric
    const int ms_stride = std::max(1, static_cast<int>(std::llround(1.0 / p.dt)));
    int64_t ms_all_acc = 0, ms_rec_acc = 0, n_ms_bins = 0, n_ms_silent_all = 0, n_ms_silent_rec = 0;
    double sum_ms_all = 0.0, sum_ms_all2 = 0.0, sum_ms_rec = 0.0, sum_ms_rec2 = 0.0;

    const int64_t half_step = warm_steps + rec_steps / 2;

    for (int64_t step = 0; step < total_steps; ++step) {
        const int cur_slot = static_cast<int>(step % ring_len);
        const int write_slot = static_cast<int>((step + d_steps) % ring_len);
        int16_t *re_cur = ring_e.data() + static_cast<size_t>(cur_slot) * N;
        int16_t *ri_cur = ring_i.data() + static_cast<size_t>(cur_slot) * N;
        int16_t *re_wr = ring_e.data() + static_cast<size_t>(write_slot) * N;
        int16_t *ri_wr = ring_i.data() + static_cast<size_t>(write_slot) * N;

        const bool in_rec = (step >= warm_steps);
        const bool in_h1 = in_rec && (step < half_step);
        const bool in_pert = (pert_start >= 0 && step >= pert_start && step < pert_end);
        const double t_rec = static_cast<double>(step - warm_steps) * p.dt;

        auto &drive = in_pert ? pois_pert : pois;
        auto update = drive.use_table && drive.lambda > 0.0 ? update_cells<true> : update_cells<false>;
        const int n_fired = update(N, v.data(), ref_left.data(), re_cur, ri_cur,
                                   fired.data(), drive, rng_sim, decay, J_eff,
                                   gJ_eff, p.theta, p.vr, std::max(0, rp_steps - 1));

        // Propagate spikes
        for (int h = 0; h < n_fired; ++h) {
            const int src = fired[h];
            const uint64_t b = out_off[src];
            const uint64_t e = out_off[src + 1];
            if (src < NE) {
                for (uint64_t k = b; k < e; ++k) re_wr[out_tgt[k]]++;
            } else {
                for (uint64_t k = b; k < e; ++k) ri_wr[out_tgt[k]]++;
            }
        }

        if (in_rec) {
            const int64_t rstep = step - warm_steps;
            const int64_t pbin = rstep / pop_stride;
            if (pbin < n_pop_bins) pop_all[pbin] += static_cast<uint32_t>(n_fired);
            ms_all_acc += static_cast<int64_t>(n_fired);
            if (in_h1) spikes_all_h1 += static_cast<int64_t>(n_fired);
            else spikes_all_h2 += static_cast<int64_t>(n_fired);

            for (int h = 0; h < n_fired; ++h) {
                const int i = fired[h];
                double tspk = t_rec + (p.jitter ? rng_sim.next_double() * p.dt : 0.0);
                if (i < NE) {
                    spikes_E++;
                    if (last_spike[i] >= 0.0) {
                        double isi = tspk - last_spike[i];
                        sum_isi_E += isi;
                        sum_isi2_E += isi * isi;
                        cnt_isi_E++;
                    }
                } else {
                    spikes_I++;
                    if (last_spike[i] >= 0.0) {
                        double isi = tspk - last_spike[i];
                        sum_isi_I += isi;
                        sum_isi2_I += isi * isi;
                        cnt_isi_I++;
                    }
                }
                if (is_rec[i]) {
                    spikes_rec++;
                    if (in_h1) spikes_rec_h1++;
                    else spikes_rec_h2++;
                    if (pbin < n_pop_bins) pop_rec[pbin]++;
                    ms_rec_acc++;
                    rec_times.push_back(tspk);
                    if (last_spike[i] >= 0.0) {
                        double isi = tspk - last_spike[i];
                        if (p.save_cells) {
                            moments[3*i] += 1;
                            moments[3*i+1] += isi;
                            moments[3*i+2] += isi * isi;
                        }
                        sum_isi_rec += isi;
                        sum_isi2_rec += isi * isi;
                        cnt_isi_rec++;
                        if (in_h1) {
                            sum_isi_rec_h1 += isi;
                            sum_isi2_rec_h1 += isi * isi;
                            cnt_isi_rec_h1++;
                        } else {
                            sum_isi_rec_h2 += isi;
                            sum_isi2_rec_h2 += isi * isi;
                            cnt_isi_rec_h2++;
                        }
                    }
                }
                last_spike[i] = tspk;
            }

            if ((rstep + 1) % ms_stride == 0) {
                n_ms_bins++;
                if (ms_all_acc == 0) n_ms_silent_all++;
                if (ms_rec_acc == 0) n_ms_silent_rec++;
                sum_ms_all += static_cast<double>(ms_all_acc);
                sum_ms_all2 += static_cast<double>(ms_all_acc) * static_cast<double>(ms_all_acc);
                sum_ms_rec += static_cast<double>(ms_rec_acc);
                sum_ms_rec2 += static_cast<double>(ms_rec_acc) * static_cast<double>(ms_rec_acc);
                ms_all_acc = 0;
                ms_rec_acc = 0;
            }

            if (rstep % v_sample_stride == 0) {
                double vp = 0.0;
                for (int i = 0; i < n_v_track; ++i) {
                    double vi = v[i];
                    vp += vi;
                    v_sum[i] += vi;
                    v_sum2[i] += vi * vi;
                }
                vp /= static_cast<double>(n_v_track);
                vpop_sum += vp;
                vpop_sum2 += vp * vp;
                v_samples++;
            }
        }
    }

    // Sort recorded spike times (already nearly sorted except jitter within dt)
    if (p.jitter) std::sort(rec_times.begin(), rec_times.end());

    // Compute stats
    const double T_sec = p.T_rec / 1000.0;
    const double rate_E = spikes_E / (static_cast<double>(NE) * T_sec);
    const double rate_I = spikes_I / (static_cast<double>(NI) * T_sec);
    const double rate_all = (spikes_E + spikes_I) / (static_cast<double>(N) * T_sec);
    const double rate_rec = spikes_rec / (static_cast<double>(n_rec) * T_sec);
    const double rate_rec_h1 = spikes_rec_h1 / (static_cast<double>(n_rec) * 0.5 * T_sec);
    const double rate_rec_h2 = spikes_rec_h2 / (static_cast<double>(n_rec) * 0.5 * T_sec);
    const double rate_all_h1 = spikes_all_h1 / (static_cast<double>(N) * 0.5 * T_sec);
    const double rate_all_h2 = spikes_all_h2 / (static_cast<double>(N) * 0.5 * T_sec);

    auto calc_cv = [](double s, double s2, int64_t n) -> double {
        if (n < 2) return NAN;
        double m = s / n;
        double var = std::max(0.0, s2 / n - m * m);
        return m > 0 ? std::sqrt(var) / m : NAN;
    };
    const double cv_E = calc_cv(sum_isi_E, sum_isi2_E, cnt_isi_E);
    const double cv_I = calc_cv(sum_isi_I, sum_isi2_I, cnt_isi_I);
    const double cv_rec = calc_cv(sum_isi_rec, sum_isi2_rec, cnt_isi_rec);
    const double cv_rec_h1 = calc_cv(sum_isi_rec_h1, sum_isi2_rec_h1, cnt_isi_rec_h1);
    const double cv_rec_h2 = calc_cv(sum_isi_rec_h2, sum_isi2_rec_h2, cnt_isi_rec_h2);

    // Synchrony chi (Golomb & Rinzel 1994)
    double var_vpop = 0.0, mean_var_vi = 0.0;
    if (v_samples > 1) {
        double mp = vpop_sum / v_samples;
        var_vpop = std::max(0.0, vpop_sum2 / v_samples - mp * mp);
        for (int i = 0; i < n_v_track; ++i) {
            double mi = v_sum[i] / v_samples;
            mean_var_vi += std::max(0.0, v_sum2[i] / v_samples - mi * mi);
        }
        mean_var_vi /= static_cast<double>(n_v_track);
    }
    const double chi = (mean_var_vi > 0.0) ? std::sqrt(var_vpop / mean_var_vi) : NAN;

    // Fano factors at 1 ms
    auto calc_fano = [](double s, double s2, int64_t n) -> double {
        if (n < 2 || s <= 0) return NAN;
        double m = s / n;
        double var = std::max(0.0, s2 / n - m * m);
        return var / m;
    };
    const double fano1_all = calc_fano(sum_ms_all, sum_ms_all2, n_ms_bins);
    const double fano1_rec = calc_fano(sum_ms_rec, sum_ms_rec2, n_ms_bins);
    const double silent1_all = (n_ms_bins > 0) ? static_cast<double>(n_ms_silent_all) / n_ms_bins : NAN;
    const double silent1_rec = (n_ms_bins > 0) ? static_cast<double>(n_ms_silent_rec) / n_ms_bins : NAN;

    // Mean recorded population ISI (ms) and avalanche extraction
    double dt_bin = NAN;
    int64_t n_av = 0;
    std::vector<int32_t> av_S, av_T;
    if (rec_times.size() >= 2) {
        dt_bin = (rec_times.back() - rec_times.front()) / static_cast<double>(rec_times.size() - 1);
        if (p.dt_bin_override > 0.0) dt_bin = p.dt_bin_override;
        // Bin spikes into consecutive bins of width dt_bin; an avalanche is a run of nonempty bins
        int64_t cur_bin = static_cast<int64_t>(std::floor(rec_times[0] / dt_bin));
        int32_t cur_S = 1;
        int32_t cur_T = 1;
        int64_t run_start_bin = cur_bin;
        for (size_t k = 1; k < rec_times.size(); ++k) {
            int64_t b = static_cast<int64_t>(std::floor(rec_times[k] / dt_bin));
            if (b == cur_bin) {
                cur_S++;
            } else if (b == cur_bin + 1) {
                cur_bin = b;
                cur_S++;
                cur_T++;
            } else {
                av_S.push_back(cur_S);
                av_T.push_back(cur_T);
                cur_bin = b;
                run_start_bin = b;
                cur_S = 1;
                cur_T = 1;
            }
        }
        av_S.push_back(cur_S);
        av_T.push_back(cur_T);
        (void)run_start_bin;
        n_av = static_cast<int64_t>(av_S.size());
    }

    // Save avalanche arrays (compact int32 binaries)
    {
        std::ofstream fs(p.out_prefix + "_avS.bin", std::ios::binary);
        if (!av_S.empty()) fs.write(reinterpret_cast<const char*>(av_S.data()), av_S.size() * sizeof(int32_t));
        std::ofstream ft(p.out_prefix + "_avT.bin", std::ios::binary);
        if (!av_T.empty()) ft.write(reinterpret_cast<const char*>(av_T.data()), av_T.size() * sizeof(int32_t));
    }
    if (p.save_spikes) {
        std::ofstream fsp(p.out_prefix + "_rec_spikes.bin", std::ios::binary);
        if (!rec_times.empty()) fsp.write(reinterpret_cast<const char*>(rec_times.data()), rec_times.size() * sizeof(double));
    }
    if (p.save_pop) {
        std::ofstream fpa(p.out_prefix + "_pop_all.bin", std::ios::binary);
        if (!pop_all.empty()) fpa.write(reinterpret_cast<const char*>(pop_all.data()), pop_all.size() * sizeof(uint32_t));
        std::ofstream fpr(p.out_prefix + "_pop_rec.bin", std::ios::binary);
        if (!pop_rec.empty()) fpr.write(reinterpret_cast<const char*>(pop_rec.data()), pop_rec.size() * sizeof(uint32_t));
    }

    if (p.save_cells) {
        std::ofstream fcell(p.out_prefix + "_cells.bin", std::ios::binary);
        for (int i = 0; i < N; ++i) {
            if (is_rec[i]) {
                fcell.write(reinterpret_cast<const char*>(moments.data()+3*i), 3*sizeof(double));
            }
        }
    }

    // Write JSON summary
    auto jval = [](double x) -> std::string {
        if (!std::isfinite(x)) return "null";
        std::ostringstream oss;
        oss << std::setprecision(10) << x;
        return oss.str();
    };
    std::ofstream fj(p.out_prefix + "_summary.json");
    fj << "{\n"
       << "  \"N\": " << N << ", \"NE\": " << NE << ", \"NI\": " << NI << ",\n"
       << "  \"CE\": " << CE << ", \"CI\": " << CI << ", \"n_rec\": " << n_rec << ",\n"
       << "  \"frac\": " << jval(p.frac) << ", \"g\": " << jval(p.g) << ", \"eta\": " << jval(p.eta) << ",\n"
       << "  \"J\": " << jval(J_eff) << ", \"J_arg\": " << jval(p.J) << ", \"scale_J_sqrtC\": " << p.scale_J_sqrtC << ",\n"
       << "  \"D\": " << jval(p.D) << ", \"tau\": " << jval(p.tau) << ", \"tau_rp\": " << jval(p.tau_rp) << ",\n"
       << "  \"theta\": " << jval(p.theta) << ", \"vr\": " << jval(p.vr) << ", \"dt\": " << jval(p.dt) << ",\n"
       << "  \"T_warm\": " << jval(p.T_warm) << ", \"T_rec\": " << jval(p.T_rec) << ", \"seed\": " << p.seed << ",\n"
       << "  \"jitter\": " << p.jitter << ", \"dt_pop\": " << jval(p.dt_pop) << ",\n"
       << "  \"spikes_E\": " << spikes_E << ", \"spikes_I\": " << spikes_I << ", \"spikes_rec\": " << spikes_rec << ",\n"
       << "  \"rate_E\": " << jval(rate_E) << ", \"rate_I\": " << jval(rate_I) << ",\n"
       << "  \"rate_all\": " << jval(rate_all) << ", \"rate_rec\": " << jval(rate_rec) << ",\n"
       << "  \"rate_all_h1\": " << jval(rate_all_h1) << ", \"rate_all_h2\": " << jval(rate_all_h2) << ",\n"
       << "  \"rate_rec_h1\": " << jval(rate_rec_h1) << ", \"rate_rec_h2\": " << jval(rate_rec_h2) << ",\n"
       << "  \"cv_E\": " << jval(cv_E) << ", \"cv_I\": " << jval(cv_I) << ", \"cv_rec\": " << jval(cv_rec) << ",\n"
       << "  \"cv_rec_h1\": " << jval(cv_rec_h1) << ", \"cv_rec_h2\": " << jval(cv_rec_h2) << ",\n"
       << "  \"chi\": " << jval(chi) << ",\n"
       << "  \"fano1_all\": " << jval(fano1_all) << ", \"fano1_rec\": " << jval(fano1_rec) << ",\n"
       << "  \"silent1_all\": " << jval(silent1_all) << ", \"silent1_rec\": " << jval(silent1_rec) << ",\n"
       << "  \"dt_bin\": " << jval(dt_bin) << ", \"n_av\": " << n_av << ",\n"
       << "  \"max_S\": " << (av_S.empty() ? 0 : *std::max_element(av_S.begin(), av_S.end())) << ",\n"
       << "  \"max_T\": " << (av_T.empty() ? 0 : *std::max_element(av_T.begin(), av_T.end())) << "\n"
       << "}\n";
    fj.close();

    std::cout << "N=" << N << " CE=" << CE << " g=" << p.g << " eta=" << p.eta
              << " J=" << J_eff << " D=" << p.D << " dt=" << p.dt
              << " rate=" << std::fixed << std::setprecision(3) << rate_all << "Hz"
              << " cv=" << cv_rec << " chi=" << chi << " fano1=" << fano1_all
              << " sil1=" << silent1_all << " dt_bin=" << dt_bin << "ms"
              << " n_av=" << n_av
              << " maxS=" << (av_S.empty() ? 0 : *std::max_element(av_S.begin(), av_S.end()))
              << " maxT=" << (av_T.empty() ? 0 : *std::max_element(av_T.begin(), av_T.end()))
              << std::endl;
    return 0;
}
