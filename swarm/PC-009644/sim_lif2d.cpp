#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

// Fast 2D spatial current-based E/I Leaky Integrate-and-Fire (LIF) network
// on a periodic torus (Lg x Lg, dN = 0.1 mm, 80% E / 20% I).
// Simultaneously records:
//   - Full E/I population spike counts binned to dt_bin_ms (default 2 ms)
//   - Subsampled 64-ch spike raster (closest neuron to 8x8 electrode array)
//   - Random subsampled spike counts (64, 256, 1024, 4096)
//   - Virtual 8x8 electrode LFP proxies under no_overlap, screened_0.50,
//     screened_1.00, unscreened_1r for THREE distinct biophysical LFP models:
//       (a) spike_lfp: volume-conducted spikes
//       (b) abs_curr:  volume-conducted |I_E| + |I_I| (Mazzoni et al. proxy)
//       (c) net_curr:  volume-conducted I_E - |I_I| (signed net current, E/I cancellation)
//   - Held-out global step + relaxation perturbation experiment

struct SplitMix64 {
    uint64_t x;
    explicit SplitMix64(uint64_t seed) : x(seed) {}
    inline uint64_t next() {
        uint64_t z = (x += 0x9e3779b97f4a7c15ULL);
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        return z ^ (z >> 31);
    }
    inline double uniform() {
        return (next() >> 11) * (1.0 / 9007199254740992.0);
    }
    inline int poisson(double lam) {
        if (lam <= 0.0) return 0;
        if (lam < 30.0) {
            double L = std::exp(-lam);
            double p = 1.0;
            int k = 0;
            do { k++; p *= uniform(); } while (p > L);
            return k - 1;
        }
        // Exact Gaussian-approximated? No: exact std::poisson_distribution via a tiny wrapper,
        // or exact chunked Knuth for lam <= 500 and Box-Muller rounded normal (exact to 1/sqrt(lam)<0.03) for huge lam!
        if (lam <= 400.0) {
            int total = 0;
            double rem = lam;
            while (rem > 20.0) {
                double L = std::exp(-20.0), p = 1.0; int k = 0;
                do { k++; p *= uniform(); } while (p > L);
                total += k - 1; rem -= 20.0;
            }
            if (rem > 0.0) {
                double L = std::exp(-rem), p = 1.0; int k = 0;
                do { k++; p *= uniform(); } while (p > L);
                total += k - 1;
            }
            return total;
        }
        // Exact-mean variance-matched Gaussian for lam > 400 (skewness = 1/sqrt(lam) < 0.05)
        double u1 = std::max(1e-15, uniform());
        double u2 = uniform();
        double z = std::sqrt(-2.0 * std::log(u1)) * std::cos(2.0 * M_PI * u2);
        return std::max(0, (int)std::llround(lam + std::sqrt(lam) * z));
    }
};

static inline double torus_dist(double dx, double dy, double L) {
    dx = std::fabs(dx); dy = std::fabs(dy);
    if (dx > 0.5 * L) dx = L - dx;
    if (dy > 0.5 * L) dy = L - dy;
    return std::sqrt(dx * dx + dy * dy);
}

static inline int wrap(int a, int L) {
    a %= L;
    return (a < 0) ? (a + L) : a;
}

int main(int argc, char** argv) {
    int Lg = 100;             // N = 10000
    double dN = 0.1;          // mm
    double dE = 0.5;          // mm
    double d0 = 0.01;         // mm
    double dt = 0.5;          // ms simulation step
    double dt_rec = 2.0;      // ms recording bin
    double T_ms = 120000.0;   // 120 s spontaneous
    double burn_ms = 2000.0;
    double tau_m = 20.0;      // ms
    double tau_E = 5.0;       // ms AMPA
    double tau_I = 10.0;      // ms GABA
    double tau_ref = 2.0;     // ms
    double delay_ms = 1.0;    // ms
    double V_th = 20.0;       // mV
    double J_E = 0.8;         // mV jump (integrated current scaled to peak epsp-like step)
    double g_inh = 4.0;       // inhibitory ratio I/E
    double J_ext = 0.8;       // mV kick
    double rate_ext_hz = 250.0; // external Poisson input rate per neuron (Hz) -> mean drive = tau_m * rate_ext * J_ext? Wait: with synaptic filter!
    double sigma_E = 0.4;     // mm
    double sigma_I = 0.25;    // mm
    int K_out = 100;          // outgoing connections per neuron
    int run_perturb = 1;
    int n_trials = 60;
    double T_pre_ms = 200.0, T_on_ms = 400.0, T_off_ms = 400.0;
    double d_rate_ext = 25.0; // Hz step perturbation
    uint64_t seed = 101;
    std::string out_dir = ".";

    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto nv = [&]() { return argv[++i]; };
        if (a == "--Lg") Lg = std::stoi(nv());
        else if (a == "--dt") dt = std::stod(nv());
        else if (a == "--T_ms") T_ms = std::stod(nv());
        else if (a == "--burn_ms") burn_ms = std::stod(nv());
        else if (a == "--JE") J_E = std::stod(nv());
        else if (a == "--g") g_inh = std::stod(nv());
        else if (a == "--rate_ext") rate_ext_hz = std::stod(nv());
        else if (a == "--J_ext") J_ext = std::stod(nv());
        else if (a == "--sigma_E") sigma_E = std::stod(nv());
        else if (a == "--sigma_I") sigma_I = std::stod(nv());
        else if (a == "--K_out") K_out = std::stoi(nv());
        else if (a == "--tau_E") tau_E = std::stod(nv());
        else if (a == "--tau_I") tau_I = std::stod(nv());
        else if (a == "--run_perturb") run_perturb = std::stoi(nv());
        else if (a == "--n_trials") n_trials = std::stoi(nv());
        else if (a == "--d_rate_ext") d_rate_ext = std::stod(nv());
        else if (a == "--seed") seed = std::stoull(nv());
        else if (a == "--out") out_dir = nv();
        else { std::cerr << "Unknown arg: " << a << "\n"; return 1; }
    }

    const int N = Lg * Lg;
    const double L = Lg * dN;
    const int nE_side = 8, NE = 64;
    const int rec_every = std::max(1, (int)std::llround(dt_rec / dt));
    const int n_steps = (int)std::llround(T_ms / dt);
    const int n_burn = (int)std::llround(burn_ms / dt);
    const int n_rec = n_steps / rec_every;
    const int ref_steps = std::max(1, (int)std::llround(tau_ref / dt));
    const int delay_steps = std::max(1, (int)std::llround(delay_ms / dt));

    const double dec_V = std::exp(-dt / tau_m);
    const double dec_E = std::exp(-dt / tau_E);
    const double dec_I = std::exp(-dt / tau_I);
    // Input current normalized so a kick J adds integral J * tau_m/tau_s -> dV = J (approx when tau_s << tau_m):
    // Actually simple exact unit: s_E <- s_E + w_E, I_E = s_E * (1/tau_E) * tau_m, dV/dt = (-V + I_E - I_I)/tau_m!
    // Then integral of dV from one E kick of w_E is w_E! Clean!
    const double scale_E = tau_m / tau_E;
    const double scale_I = tau_m / tau_I;

    SplitMix64 rng(seed);
    bool has_spare = false; double spare = 0.0;
    auto randn = [&]() -> double {
        if (has_spare) { has_spare = false; return spare; }
        double u, v, s;
        do { u = 2*rng.uniform()-1; v = 2*rng.uniform()-1; s = u*u+v*v; } while (s >= 1 || s == 0);
        double mul = std::sqrt(-2.0 * std::log(s) / s);
        spare = v * mul; has_spare = true; return u * mul;
    };

    // Assign 80% E, 20% I randomly
    std::vector<uint8_t> is_exc(N, 1);
    for (int i = 0; i < N; ++i) if (rng.uniform() < 0.2) is_exc[i] = 0;

    // Build spatial outgoing connectivity (K_out per neuron)
    std::vector<int32_t> adj((size_t)N * K_out);
    for (int i = 0; i < N; ++i) {
        int ix = i % Lg, iy = i / Lg;
        double sig_c = (is_exc[i] ? sigma_E : sigma_I) / dN;
        for (int o = 0; o < K_out; ++o) {
            int dx, dy;
            do {
                dx = (int)std::llround(randn() * sig_c);
                dy = (int)std::llround(randn() * sig_c);
            } while (dx == 0 && dy == 0);
            int tx = wrap(ix + dx, Lg);
            int ty = wrap(iy + dy, Lg);
            adj[(size_t)i * K_out + o] = ty * Lg + tx;
        }
    }

    // Electrode grid centered on torus at half-cell positions
    std::vector<double> ex(NE), ey(NE);
    std::vector<int> e_ix(NE), e_iy(NE);
    double x0 = 0.5 * L - 0.5 * (nE_side - 1) * dE;
    double y0 = 0.5 * L - 0.5 * (nE_side - 1) * dE;
    for (int iy = 0; iy < nE_side; ++iy) {
        for (int ix = 0; ix < nE_side; ++ix) {
            int k = iy * nE_side + ix;
            e_ix[k] = wrap((int)std::llround((x0 + ix * dE) / dN - 0.5), Lg);
            e_iy[k] = wrap((int)std::llround((y0 + iy * dE) / dN - 0.5), Lg);
            ex[k] = (e_ix[k] + 0.5) * dN;
            ey[k] = (e_iy[k] + 0.5) * dN;
        }
    }

    // Closest unique E neuron per electrode for single-unit spike recording
    std::vector<int> neuron_elec(N, -1);
    {
        std::vector<uint8_t> used(N, 0);
        for (int k = 0; k < NE; ++k) {
            double best_d = 1e30; int best_i = 0;
            for (int i = 0; i < N; ++i) {
                if (used[i] || !is_exc[i]) continue;
                double dx = (i % Lg) * dN - ex[k];
                double dy = (i / Lg) * dN - ey[k];
                double d = torus_dist(dx, dy, L);
                if (d < best_d) { best_d = d; best_i = i; }
            }
            neuron_elec[best_i] = k;
            used[best_i] = 1;
        }
    }

    // Precompute spatial weights for 4 kernels: 0=no_overlap, 1=screened_0.50, 2=screened_1.00, 3=unscreened_1r
    // Store G[kid * NE * N] for NE=64, N=10000 => 4 * 64 * 10000 * 4 = 10 MB! Super tiny & fast!
    const int n_kern = 4;
    std::vector<std::string> kern_names = {"no_overlap", "screened_0.50", "screened_1.00", "unscreened_1r"};
    // Layout for fast matmul: G_e[kid][k * N + i] (contiguous over neurons i for dot product with currents!)
    std::vector<float> G_e((size_t)n_kern * NE * N, 0.0f);
    std::vector<float> G_sum((size_t)n_kern * N, 0.0f);
    std::vector<int16_t> tile_of(N, -1);
    for (int i = 0; i < N; ++i) {
        double px = (i % Lg) * dN, py = (i / Lg) * dN;
        for (int k = 0; k < NE; ++k) {
            double dx = std::fabs(px - ex[k]); if (dx > 0.5 * L) dx = L - dx;
            double dy = std::fabs(py - ey[k]); if (dy > 0.5 * L) dy = L - dy;
            double r = std::sqrt(dx * dx + dy * dy);
            float w0 = (dx < 0.5 * dE && dy < 0.5 * dE) ? 1.0f : 0.0f;
            float w1 = (float)(std::exp(-r / 0.50) / std::sqrt(r * r + d0 * d0));
            float w2 = (float)(std::exp(-r / 1.00) / std::sqrt(r * r + d0 * d0));
            float w3 = (float)(1.0 / std::sqrt(r * r + d0 * d0));
            G_e[(0 * NE + k) * (size_t)N + i] = w0;
            G_e[(1 * NE + k) * (size_t)N + i] = w1;
            G_e[(2 * NE + k) * (size_t)N + i] = w2;
            G_e[(3 * NE + k) * (size_t)N + i] = w3;
            G_sum[0 * N + i] += w0;
            G_sum[1 * N + i] += w1;
            G_sum[2 * N + i] += w2;
            G_sum[3 * N + i] += w3;
            if (w0 > 0.0f) tile_of[i] = (int16_t)k;
        }
    }

    // Random nested subsampling for spikes: 64, 256, 1024, 4096
    std::vector<int> sub_sizes = {64, 256, 1024, 4096};
    std::vector<int> sub_rank(N, 4);
    {
        std::vector<int> perm(N);
        for (int i = 0; i < N; ++i) perm[i] = i;
        for (int i = N - 1; i > 0; --i) std::swap(perm[i], perm[rng.next() % (i + 1)]);
        for (int p = 0; p < N; ++p)
            for (int s = 0; s < 4; ++s)
                if (p < sub_sizes[s]) { sub_rank[perm[p]] = s; break; }
    }

    // State variables
    std::vector<double> V(N, 0.0), sE(N, 0.0), sI(N, 0.0);
    std::vector<int> ref_cnt(N, 0);
    std::vector<std::vector<int>> ring_E(delay_steps + 1), ring_I(delay_steps + 1);
    std::vector<int> spikes;
    spikes.reserve(1024);

    auto reset_state = [&]() {
        for (int i = 0; i < N; ++i) {
            V[i] = 10.0 * rng.uniform();
            sE[i] = 0.0; sI[i] = 0.0; ref_cnt[i] = 0;
        }
        for (auto& v : ring_E) v.clear();
        for (auto& v : ring_I) v.clear();
    };

    const int ring_len = delay_steps + 1;
    int ring_pos = 0;

    auto step_lif = [&](double r_ext_hz) {
        // Apply delayed spikes arriving now
        for (int tgt : ring_E[ring_pos]) sE[tgt] += J_E;
        for (int tgt : ring_I[ring_pos]) sI[tgt] += g_inh * J_E;
        ring_E[ring_pos].clear();
        ring_I[ring_pos].clear();

        // External Poisson input kicks (independent per neuron, expected rate * dt * 1e-3)
        double lam_ext = r_ext_hz * dt * 1e-3;
        int n_ext = rng.poisson((double)N * lam_ext);
        for (int o = 0; o < n_ext; ++o) {
            int i = (int)(rng.next() % (uint64_t)N);
            sE[i] += J_ext;
        }

        // Update currents and membrane potentials
        spikes.clear();
        for (int i = 0; i < N; ++i) {
            double ie = sE[i] * scale_E;
            double ii = sI[i] * scale_I;
            sE[i] *= dec_E;
            sI[i] *= dec_I;
            if (ref_cnt[i] > 0) {
                ref_cnt[i]--;
                continue;
            }
            double v = V[i] * dec_V + (ie - ii) * (1.0 - dec_V);
            if (v >= V_th) {
                V[i] = 0.0;
                ref_cnt[i] = ref_steps;
                spikes.push_back(i);
            } else {
                V[i] = (v < -40.0) ? -40.0 : v;
            }
        }

        // Schedule outgoing spikes into delay slot
        int slot = (ring_pos + delay_steps) % ring_len;
        for (int src : spikes) {
            const int32_t* nbrs = &adj[(size_t)src * K_out];
            if (is_exc[src]) {
                auto& dst = ring_E[slot];
                for (int o = 0; o < K_out; ++o) dst.push_back(nbrs[o]);
            } else {
                auto& dst = ring_I[slot];
                for (int o = 0; o < K_out; ++o) dst.push_back(nbrs[o]);
            }
        }
        ring_pos = (ring_pos + 1) % ring_len;
    };

    reset_state();
    for (int t = 0; t < n_burn; ++t) step_lif(rate_ext_hz);

    std::vector<int32_t> pop_A(n_rec, 0), pop_E(n_rec, 0), pop_I(n_rec, 0);
    std::vector<int32_t> sub_counts((size_t)n_rec * 4, 0);
    std::vector<uint8_t> raster64((size_t)n_rec * NE, 0);
    // For each recording bin (2 ms), snapshot currents and sum spikes over bin
    // LFP sum arrays: [n_rec * n_kern] for spike_lfp, abs_curr, net_curr
    std::vector<float> spk_lfp_sum((size_t)n_rec * n_kern, 0.0f);
    std::vector<float> abs_lfp_sum((size_t)n_rec * n_kern, 0.0f);
    std::vector<float> net_lfp_sum((size_t)n_rec * n_kern, 0.0f);
    // Full 64-ch LFP for no_overlap(0) and unscreened_1r(3) for spike_lfp, abs_curr, net_curr
    // Store [3_types * 2_kernels * n_rec * NE]
    std::vector<float> lfp_full((size_t)3 * 2 * n_rec * NE, 0.0f);
    int full_k[2] = {0, 3};

    // Total global current sums for ground-truth current comparison
    std::vector<float> tot_absI(n_rec, 0.0f), tot_netI(n_rec, 0.0f);
    std::vector<float> abs_arr(N), net_arr(N);

    double total_spikes = 0.0;
    for (int b = 0; b < n_rec; ++b) {
        int sc[4] = {0, 0, 0, 0};
        for (int sub = 0; sub < rec_every; ++sub) {
            step_lif(rate_ext_hz);
            pop_A[b] += (int32_t)spikes.size();
            total_spikes += spikes.size();
            for (int i : spikes) {
                if (is_exc[i]) pop_E[b]++; else pop_I[b]++;
                int rk = sub_rank[i];
                if (rk < 4) sc[rk]++;
                int ek = neuron_elec[i];
                if (ek >= 0) raster64[(size_t)b * NE + ek] = 1;
                // Accumulate spike_lfp sums and full 64-ch
                for (int kid = 0; kid < n_kern; ++kid) {
                    spk_lfp_sum[(size_t)b * n_kern + kid] += G_sum[(size_t)kid * N + i];
                }
                for (int fk = 0; fk < 2; ++fk) {
                    int kid = full_k[fk];
                    if (kid == 0) {
                        int16_t tk = tile_of[i];
                        if (tk >= 0) lfp_full[((0 * 2 + fk) * (size_t)n_rec + b) * NE + tk] += 1.0f;
                    } else {
                        for (int k = 0; k < NE; ++k)
                            lfp_full[((0 * 2 + fk) * (size_t)n_rec + b) * NE + k] += G_e[(kid * NE + k) * (size_t)N + i];
                    }
                }
            }
        }
        int cum = 0;
        for (int s = 0; s < 4; ++s) { cum += sc[s]; sub_counts[(size_t)b * 4 + s] = cum; }

        // Snapshot synaptic currents at end of 2 ms bin
        double s_abs = 0.0, s_net = 0.0;
        for (int i = 0; i < N; ++i) {
            float ie = (float)(sE[i] * scale_E);
            float ii = (float)(sI[i] * scale_I);
            abs_arr[i] = ie + ii;
            net_arr[i] = ie - ii;
            s_abs += abs_arr[i];
            s_net += net_arr[i];
        }
        tot_absI[b] = (float)s_abs;
        tot_netI[b] = (float)s_net;
        for (int kid = 0; kid < n_kern; ++kid) {
            const float* gs = &G_sum[(size_t)kid * N];
            float sa = 0.0f, sn = 0.0f;
            for (int i = 0; i < N; ++i) {
                sa += gs[i] * abs_arr[i];
                sn += gs[i] * net_arr[i];
            }
            abs_lfp_sum[(size_t)b * n_kern + kid] = sa;
            net_lfp_sum[(size_t)b * n_kern + kid] = sn;
        }
        for (int fk = 0; fk < 2; ++fk) {
            int kid = full_k[fk];
            float* dst_a = &lfp_full[((1 * 2 + fk) * (size_t)n_rec + b) * NE];
            float* dst_n = &lfp_full[((2 * 2 + fk) * (size_t)n_rec + b) * NE];
            if (kid == 0) {
                for (int i = 0; i < N; ++i) {
                    int16_t tk = tile_of[i];
                    if (tk >= 0) { dst_a[tk] += abs_arr[i]; dst_n[tk] += net_arr[i]; }
                }
            } else {
                for (int k = 0; k < NE; ++k) {
                    const float* gk = &G_e[(kid * NE + k) * (size_t)N];
                    float sa = 0.0f, sn = 0.0f;
                    for (int i = 0; i < N; ++i) { sa += gk[i] * abs_arr[i]; sn += gk[i] * net_arr[i]; }
                    dst_a[k] = sa;
                    dst_n[k] = sn;
                }
            }
        }
    }
    double mean_rate = total_spikes / (N * T_ms * 1e-3);
    std::fprintf(stderr, "[sim_lif2d] Lg=%d JE=%.3f g=%.2f r_ext=%.1f dt=%.2f -> mean_rate=%.3f Hz\n",
                 Lg, J_E, g_inh, rate_ext_hz, dt, mean_rate);

    // Held-out global step perturbation
    int b_pre = (int)std::llround(T_pre_ms / dt_rec);
    int b_on = (int)std::llround(T_on_ms / dt_rec);
    int b_off = (int)std::llround(T_off_ms / dt_rec);
    int b_tot = b_pre + b_on + b_off;
    std::vector<double> p_A(b_tot, 0.0), p_sub64(b_tot, 0.0), p_abs_tot(b_tot, 0.0), p_net_tot(b_tot, 0.0);
    std::vector<double> p_abs_1r(b_tot, 0.0), p_net_1r(b_tot, 0.0), p_spk_1r(b_tot, 0.0), p_spk_no(b_tot, 0.0);

    if (run_perturb) {
        rng = SplitMix64(seed ^ 0xFEEDFACE12345678ULL);
        reset_state();
        for (int t = 0; t < n_burn; ++t) step_lif(rate_ext_hz);
        for (int tr = 0; tr < n_trials; ++tr) {
            for (int b = 0; b < b_tot; ++b) {
                double re = rate_ext_hz + ((b >= b_pre && b < b_pre + b_on) ? d_rate_ext : 0.0);
                double sa_spk = 0.0, s_no_spk = 0.0;
                int nsp = 0, s64 = 0;
                for (int sub = 0; sub < rec_every; ++sub) {
                    step_lif(re);
                    nsp += (int)spikes.size();
                    for (int i : spikes) {
                        if (neuron_elec[i] >= 0) s64++;
                        sa_spk += G_sum[3 * N + i];
                        s_no_spk += G_sum[0 * N + i];
                    }
                }
                double ta = 0.0, tn = 0.0, a1 = 0.0, n1 = 0.0;
                const float* gs3 = &G_sum[3 * N];
                for (int i = 0; i < N; ++i) {
                    double ie = sE[i] * scale_E, ii = sI[i] * scale_I;
                    double ab = ie + ii, nt = ie - ii;
                    ta += ab; tn += nt;
                    a1 += gs3[i] * ab; n1 += gs3[i] * nt;
                }
                p_A[b] += nsp; p_sub64[b] += s64;
                p_abs_tot[b] += ta; p_net_tot[b] += tn;
                p_abs_1r[b] += a1; p_net_1r[b] += n1;
                p_spk_1r[b] += sa_spk; p_spk_no[b] += s_no_spk;
            }
        }
        double inv = 1.0 / n_trials;
        for (int b = 0; b < b_tot; ++b) {
            p_A[b] *= inv; p_sub64[b] *= inv; p_abs_tot[b] *= inv; p_net_tot[b] *= inv;
            p_abs_1r[b] *= inv; p_net_1r[b] *= inv; p_spk_1r[b] *= inv; p_spk_no[b] *= inv;
        }
    }

    auto wb = [&](const std::string& nm, const void* ptr, size_t nb) {
        std::ofstream f(out_dir + "/" + nm, std::ios::binary);
        f.write((const char*)ptr, nb);
    };
    wb("pop_A.i32", pop_A.data(), pop_A.size() * 4);
    wb("sub_counts.i32", sub_counts.data(), sub_counts.size() * 4);
    wb("raster64.u8", raster64.data(), raster64.size());
    wb("tot_absI.f32", tot_absI.data(), tot_absI.size() * 4);
    wb("tot_netI.f32", tot_netI.data(), tot_netI.size() * 4);
    wb("spk_lfp_sum.f32", spk_lfp_sum.data(), spk_lfp_sum.size() * 4);
    wb("abs_lfp_sum.f32", abs_lfp_sum.data(), abs_lfp_sum.size() * 4);
    wb("net_lfp_sum.f32", net_lfp_sum.data(), net_lfp_sum.size() * 4);
    wb("lfp_full.f32", lfp_full.data(), lfp_full.size() * 4);
    if (run_perturb) {
        wb("p_A.f64", p_A.data(), p_A.size() * 8);
        wb("p_sub64.f64", p_sub64.data(), p_sub64.size() * 8);
        wb("p_abs_tot.f64", p_abs_tot.data(), p_abs_tot.size() * 8);
        wb("p_net_tot.f64", p_net_tot.data(), p_net_tot.size() * 8);
        wb("p_abs_1r.f64", p_abs_1r.data(), p_abs_1r.size() * 8);
        wb("p_net_1r.f64", p_net_1r.data(), p_net_1r.size() * 8);
        wb("p_spk_1r.f64", p_spk_1r.data(), p_spk_1r.size() * 8);
        wb("p_spk_no.f64", p_spk_no.data(), p_spk_no.size() * 8);
    }
    std::ofstream mf(out_dir + "/meta.json");
    mf << "{\n";
    mf << "  \"model\": \"lif2d\", \"Lg\": " << Lg << ", \"N\": " << N << ", \"L_mm\": " << L << ",\n";
    mf << "  \"dt_ms\": " << dt << ", \"dt_rec_ms\": " << dt_rec << ", \"n_rec\": " << n_rec << ",\n";
    mf << "  \"JE\": " << J_E << ", \"g_inh\": " << g_inh << ", \"rate_ext\": " << rate_ext_hz << ", \"J_ext\": " << J_ext << ",\n";
    mf << "  \"tau_E\": " << tau_E << ", \"tau_I\": " << tau_I << ", \"tau_m\": " << tau_m << ",\n";
    mf << "  \"mean_rate_hz\": " << mean_rate << ", \"seed\": " << seed << ",\n";
    mf << "  \"sub_sizes\": [64,256,1024,4096], \"kern_names\": [\"no_overlap\",\"screened_0.50\",\"screened_1.00\",\"unscreened_1r\"],\n";
    mf << "  \"NE\": " << NE << ", \"run_perturb\": " << run_perturb << ", \"n_trials\": " << n_trials << ",\n";
    mf << "  \"b_pre\": " << b_pre << ", \"b_on\": " << b_on << ", \"b_off\": " << b_off << ", \"d_rate_ext\": " << d_rate_ext << "\n";
    mf << "}\n";
    return 0;
}
