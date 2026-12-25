#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <sstream>
#include <string>
#include <vector>

static constexpr double PI = 3.14159265358979323846;

// Fast PCG32 RNG (deterministic, zero allocation)
struct RNG {
    uint64_t state;
    uint64_t inc;
    explicit RNG(uint64_t seed = 42, uint64_t seq = 54) {
        state = 0U;
        inc = (seq << 1u) | 1u;
        next_u32();
        state += seed;
        next_u32();
    }
    inline uint32_t next_u32() {
        uint64_t oldstate = state;
        state = oldstate * 6364136223846793005ULL + inc;
        uint32_t xorshifted = static_cast<uint32_t>(((oldstate >> 18u) ^ oldstate) >> 27u);
        uint32_t rot = static_cast<uint32_t>(oldstate >> 59u);
        return (xorshifted >> rot) | (xorshifted << ((-rot) & 31));
    }
    inline double uniform() {
        // [0, 1) with 53-bit-like precision using two u32
        return (next_u32() * 2.3283064365386963e-10);
    }
    inline uint32_t uniform_int(uint32_t bound) {
        return static_cast<uint32_t>((uint64_t(next_u32()) * bound) >> 32);
    }
};

struct Config {
    int N = 512;
    double phi = 0.58;
    double f_R = 0.0;
    double f_P = 0.0;
    double p_swap = 0.20;
    double dmax_swap = 0.0;   // 0 = unrestricted global swap
    std::string dist = "power3"; // power3 or uniform
    double delta_target = 0.23;
    int stratified = 1;
    double dl_init = 0.0;     // 0 = auto tune to target_acc
    double target_acc = 0.75;
    int planar_match_msd = 0; // 1 => dl_p = sqrt(3/2)*dl
    int tune_separate_dl = 0; // 1 => tune dl_free and dl_planar separately to target_acc
    int64_t eq_sweeps = 100000;
    int64_t prod_sweeps = 200000;
    int64_t tune_sweeps = 20000;
    uint64_t seed = 1;
    double k1_target = 2.0 * PI;
    double k2_target = 7.3;
    double q_cut = 0.3;
    double r_skin = 0.35;
    int n_kvecs = 12;
    int struct_stride = 0; // 0 = auto ~prod_sweeps/400
    std::string out_prefix = "run";
};

struct Vec3 { double x, y, z; };

struct MultiTau {
    // Octave b stores snapshots taken every 2^b sweeps, up to B_LEN points
    static constexpr int B_LEN = 16;
    static constexpr int MAX_OCT = 32;
    int N;
    std::vector<Vec3> k1, k2;
    double k1_mag = 0.0, k2_mag = 0.0;
    double q_cut2;
    int n_free, n_planar;
    std::vector<uint8_t> is_planar;

    struct Snap {
        int64_t t = -1;
        std::vector<double> ux, uy, uz;
    };
    std::vector<std::vector<Snap>> buf;
    std::vector<int> head, count;

    // Lag list: lag = m * 2^b for b=0 (m=1..B_LEN-1), b>0 (m=B_LEN/2..B_LEN-1)
    std::vector<int64_t> lags;
    std::vector<int> lag_b, lag_m;
    // Fast map from (b, m) -> index
    int idx_map[MAX_OCT][B_LEN];

    struct Accum {
        int64_t cnt = 0;
        double fs1_all = 0, fs1_free = 0, fs1_pl = 0;
        double fs2_all = 0, fs2_free = 0, fs2_pl = 0;
        double msd_all = 0, msd_free = 0, msd_pl = 0, dr4_all = 0;
        double q_sum = 0, q2_sum = 0;
    };
    std::vector<Accum> acc_all, acc_h1, acc_h2;
    int64_t half_t = 0;

    MultiTau(int N_, const std::vector<Vec3>& k1_, const std::vector<Vec3>& k2_,
             double q_cut_, const std::vector<uint8_t>& is_planar_, int64_t t_prod)
        : N(N_), k1(k1_), k2(k2_), q_cut2(q_cut_*q_cut_), is_planar(is_planar_), half_t(t_prod/2) {
        n_free = 0; n_planar = 0;
        for (int i = 0; i < N; ++i) {
            if (is_planar[i]) n_planar++; else n_free++;
        }
        buf.assign(MAX_OCT, std::vector<Snap>(B_LEN));
        head.assign(MAX_OCT, 0);
        count.assign(MAX_OCT, 0);
        std::memset(idx_map, -1, sizeof(idx_map));
        for (int b = 0; b < MAX_OCT; ++b) {
            int64_t stride = 1LL << b;
            int m_start = (b == 0) ? 1 : (B_LEN / 2);
            for (int m = m_start; m < B_LEN; ++m) {
                int64_t lag = m * stride;
                if (lag > t_prod) break;
                idx_map[b][m] = static_cast<int>(lags.size());
                lags.push_back(lag);
                lag_b.push_back(b);
                lag_m.push_back(m);
            }
        }
        acc_all.resize(lags.size());
        acc_h1.resize(lags.size());
        acc_h2.resize(lags.size());
    }

    void reset_accum(int64_t t_prod_) {
        half_t = t_prod_ / 2;
        for (auto& s_vec : buf) for (auto& s : s_vec) s.t = -1;
        std::fill(head.begin(), head.end(), 0);
        std::fill(count.begin(), count.end(), 0);
        std::fill(acc_all.begin(), acc_all.end(), Accum{});
        std::fill(acc_h1.begin(), acc_h1.end(), Accum{});
        std::fill(acc_h2.begin(), acc_h2.end(), Accum{});
    }

    // Cap evaluations per lag for speed at tiny lags while remaining unbiased & tight
    static int64_t max_samples_for_lag(int64_t lag) {
        if (lag <= 64) return 100;
        if (lag <= 4096) return 150;
        return 250;
    }

    void sample(int64_t t, const std::vector<double>& ux,
                const std::vector<double>& uy, const std::vector<double>& uz) {
        for (int b = 0; b < MAX_OCT; ++b) {
            int64_t stride = 1LL << b;
            if ((t & (stride - 1)) != 0) break;
            int h = head[b];
            auto& cur = buf[b][h];
            cur.t = t;
            cur.ux = ux;
            cur.uy = uy;
            cur.uz = uz;

            int m_start = (b == 0) ? 1 : (B_LEN / 2);
            int max_m = std::min(B_LEN - 1, count[b]);
            for (int m = m_start; m <= max_m; ++m) {
                int idx = idx_map[b][m];
                if (idx < 0) break;
                int prev_slot = (h - m + B_LEN) % B_LEN;
                const auto& old = buf[b][prev_slot];
                if (old.t < 0 || cur.t - old.t != m * stride) continue;
                int64_t cap = max_samples_for_lag(lags[idx]);
                if (acc_all[idx].cnt >= cap && cur.t < half_t) continue;
                // ensure second half also gets sampled evenly
                int which = (old.t >= half_t) ? 2 : ((cur.t <= half_t) ? 1 : 0);
                if (which == 2 && acc_h2[idx].cnt >= cap / 2 + 1) continue;
                if (which == 1 && acc_h1[idx].cnt >= cap / 2 + 1) continue;
                if (which == 0 && acc_all[idx].cnt >= cap) continue;

                double c1_a = 0, c1_f = 0, c1_p = 0;
                double c2_a = 0, c2_f = 0, c2_p = 0;
                double m_a = 0, m_f = 0, m_p = 0, r4_a = 0;
                double q_cnt = 0;
                const int nk1 = static_cast<int>(k1.size());
                const int nk2 = static_cast<int>(k2.size());
                for (int i = 0; i < N; ++i) {
                    double dx = cur.ux[i] - old.ux[i];
                    double dy = cur.uy[i] - old.uy[i];
                    double dz = cur.uz[i] - old.uz[i];
                    double r2 = dx*dx + dy*dy + dz*dz;
                    m_a += r2;
                    r4_a += r2 * r2;
                    if (r2 < q_cut2) q_cnt += 1.0;

                    double s1 = 0.0;
                    for (int q = 0; q < nk1; ++q)
                        s1 += std::cos(k1[q].x*dx + k1[q].y*dy + k1[q].z*dz);
                    double s2 = 0.0;
                    for (int q = 0; q < nk2; ++q)
                        s2 += std::cos(k2[q].x*dx + k2[q].y*dy + k2[q].z*dz);
                    c1_a += s1;
                    c2_a += s2;
                    if (is_planar[i]) { m_p += r2; c1_p += s1; c2_p += s2; }
                    else { m_f += r2; c1_f += s1; c2_f += s2; }
                }
                double invN = 1.0 / N;
                double invNk1 = invN / nk1;
                double invNk2 = invN / nk2;
                double fs1a = c1_a * invNk1;
                double fs2a = c2_a * invNk2;
                double fs1f = (n_free > 0) ? c1_f / (n_free * nk1) : 0.0;
                double fs2f = (n_free > 0) ? c2_f / (n_free * nk2) : 0.0;
                double fs1p = (n_planar > 0) ? c1_p / (n_planar * nk1) : 0.0;
                double fs2p = (n_planar > 0) ? c2_p / (n_planar * nk2) : 0.0;
                double ma = m_a * invN;
                double mf = (n_free > 0) ? m_f / n_free : 0.0;
                double mp = (n_planar > 0) ? m_p / n_planar : 0.0;
                double r4 = r4_a * invN;
                double qv = q_cnt * invN;

                auto add_to = [&](Accum& A) {
                    A.cnt++;
                    A.fs1_all += fs1a; A.fs1_free += fs1f; A.fs1_pl += fs1p;
                    A.fs2_all += fs2a; A.fs2_free += fs2f; A.fs2_pl += fs2p;
                    A.msd_all += ma; A.msd_free += mf; A.msd_pl += mp;
                    A.dr4_all += r4; A.q_sum += qv; A.q2_sum += qv*qv;
                };
                add_to(acc_all[idx]);
                if (which == 1) add_to(acc_h1[idx]);
                else if (which == 2) add_to(acc_h2[idx]);
            }
            head[b] = (h + 1) % B_LEN;
            if (count[b] < B_LEN) count[b]++;
        }
    }
};

struct HSSim {
    Config cfg;
    RNG rng;
    int N;
    double L, invL, halfL, V;
    double smax, smin, m1, m2, m3;
    std::vector<double> sigma, rad;
    std::vector<double> x, y, z;       // wrapped in [0, L)
    std::vector<double> ux, uy, uz;    // unwrapped
    std::vector<double> lx, ly, lz;    // positions when Verlet list built
    std::vector<uint8_t> no_swap, is_planar;
    std::vector<Vec3> u_vec, v_vec, n_vec; // orthonormal basis for planar particles

    // Verlet list (uniform cutoff smax + r_skin => swap-invariant!)
    double r_cut_nb, r_cut_nb2, max_disp2_rebuild;
    int max_nb = 128;
    std::vector<int> nb_cnt;
    std::vector<int> nb; // flat N * max_nb
    int64_t nb_rebuilds = 0;

    // Cell list scratch
    int nc = 3;
    std::vector<int> cell_head, cell_next;

    // Step sizes
    double dl_free = 0.08, dl_planar = 0.08;

    // Counters
    int64_t att_tf = 0, acc_tf = 0, att_tp = 0, acc_tp = 0;
    int64_t att_sw_tot = 0, att_sw_all = 0, acc_sw = 0;

    // Contact gap histogram (x = r_ij / sigma_ij - 1 in [0, 0.25])
    static constexpr int NBINS_GAP = 125;
    static constexpr double GAP_MAX = 0.25;
    static constexpr double GAP_DX = GAP_MAX / NBINS_GAP;
    std::vector<double> gap_hist;
    int64_t n_struct = 0;

    // g(r) histogram
    static constexpr int NBINS_GR = 200;
    static constexpr double GR_MAX = 4.0;
    static constexpr double GR_DX = GR_MAX / NBINS_GR;
    std::vector<double> gr_hist;

    // S(k) bins (0.5 to 16.0, width 0.25)
    static constexpr int NBINS_SK = 62;
    std::vector<Vec3> sk_vecs;
    std::vector<int> sk_bin;
    std::vector<int> sk_bin_cnt;
    std::vector<double> sk_sum;

    explicit HSSim(const Config& c) : cfg(c), rng(c.seed, 17 + c.seed), N(c.N) {
        init_diameters();
        V = (PI / 6.0) * (m3 * N) / cfg.phi;
        L = std::cbrt(V);
        invL = 1.0 / L;
        halfL = 0.5 * L;
        r_cut_nb = smax + cfg.r_skin;
        r_cut_nb2 = r_cut_nb * r_cut_nb;
        max_disp2_rebuild = 0.25 * cfg.r_skin * cfg.r_skin;
        if (r_cut_nb >= halfL) {
            std::cerr << "ERROR: Box too small L=" << L << " vs r_cut_nb=" << r_cut_nb << "\n";
            std::exit(2);
        }
        x.resize(N); y.resize(N); z.resize(N);
        ux.resize(N); uy.resize(N); uz.resize(N);
        lx.resize(N); ly.resize(N); lz.resize(N);
        no_swap.assign(N, 0);
        is_planar.assign(N, 0);
        u_vec.resize(N); v_vec.resize(N); n_vec.resize(N);
        nb_cnt.assign(N, 0);
        nb.assign(N * max_nb, 0);
        gap_hist.assign(NBINS_GAP, 0.0);
        gr_hist.assign(NBINS_GR, 0.0);
        init_sk_vectors();
    }

    inline double wrap_pos(double v) const {
        if (v >= L) v -= L;
        else if (v < 0.0) v += L;
        if (v >= L || v < 0.0) v -= L * std::floor(v * invL);
        return v;
    }

    inline void min_img(double& dx, double& dy, double& dz) const {
        if (dx > halfL) dx -= L; else if (dx < -halfL) dx += L;
        if (dy > halfL) dy -= L; else if (dy < -halfL) dy += L;
        if (dz > halfL) dz -= L; else if (dz < -halfL) dz += L;
    }

    void init_diameters() {
        sigma.resize(N);
        rad.resize(N);
        if (cfg.dist == "power3") {
            // exact ratio for delta = 0.23 => 0.44889
            double ratio = 0.44889;
            double smax0 = (1.0 + ratio) / (2.0 * ratio);
            double smin0 = ratio * smax0;
            double inv_smin2 = 1.0 / (smin0 * smin0);
            double inv_smax2 = 1.0 / (smax0 * smax0);
            for (int i = 0; i < N; ++i) {
                double u = cfg.stratified ? (i + 0.5) / N : rng.uniform();
                double inv_s2 = inv_smin2 - u * (inv_smin2 - inv_smax2);
                sigma[i] = 1.0 / std::sqrt(inv_s2);
            }
        } else if (cfg.dist == "uniform") {
            double w = std::sqrt(12.0) * cfg.delta_target;
            double a = 1.0 - 0.5 * w;
            for (int i = 0; i < N; ++i) {
                double u = cfg.stratified ? (i + 0.5) / N : rng.uniform();
                sigma[i] = a + u * w;
            }
        } else {
            std::cerr << "Unknown dist: " << cfg.dist << "\n";
            std::exit(2);
        }
        // Shuffle
        for (int i = N - 1; i > 0; --i) {
            int j = rng.uniform_int(i + 1);
            std::swap(sigma[i], sigma[j]);
        }
        // Normalize exact mean = 1.0
        double sum = 0.0;
        for (double s : sigma) sum += s;
        double mean = sum / N;
        smax = 0.0; smin = 1e9; m1 = 0; m2 = 0; m3 = 0;
        for (int i = 0; i < N; ++i) {
            sigma[i] /= mean;
            rad[i] = 0.5 * sigma[i];
            smax = std::max(smax, sigma[i]);
            smin = std::min(smin, sigma[i]);
            m1 += sigma[i];
            m2 += sigma[i] * sigma[i];
            m3 += sigma[i] * sigma[i] * sigma[i];
        }
        m1 /= N; m2 /= N; m3 /= N;
    }

    void init_sk_vectors() {
        sk_bin_cnt.assign(NBINS_SK, 0);
        sk_sum.assign(NBINS_SK, 0.0);
        int nmax = static_cast<int>(std::ceil(16.0 * L / (2.0 * PI)));
        std::vector<std::vector<Vec3>> per_bin(NBINS_SK);
        for (int nx = 0; nx <= nmax; ++nx) {
            for (int ny = (nx == 0 ? 0 : -nmax); ny <= nmax; ++ny) {
                for (int nz = (nx == 0 && ny == 0 ? 1 : -nmax); nz <= nmax; ++nz) {
                    double k = (2.0 * PI / L) * std::sqrt(double(nx*nx + ny*ny + nz*nz));
                    int b = static_cast<int>((k - 0.5) / 0.25);
                    if (b >= 0 && b < NBINS_SK) {
                        per_bin[b].push_back({2.0*PI*nx/L, 2.0*PI*ny/L, 2.0*PI*nz/L});
                    }
                }
            }
        }
        for (int b = 0; b < NBINS_SK; ++b) {
            auto& v = per_bin[b];
            if (v.size() > 24) {
                // deterministic subsample
                for (size_t i = v.size() - 1; i > 0; --i) {
                    size_t j = rng.uniform_int(static_cast<uint32_t>(i + 1));
                    std::swap(v[i], v[j]);
                }
                v.resize(24);
            }
            for (const auto& kv : v) {
                sk_vecs.push_back(kv);
                sk_bin.push_back(b);
                sk_bin_cnt[b]++;
            }
        }
    }

    std::vector<Vec3> pick_kvecs(double k_target, int max_k) {
        struct Cand { double diff; Vec3 v; };
        std::vector<Cand> cands;
        int nmax = static_cast<int>(std::ceil((k_target + 0.8) * L / (2.0 * PI)));
        for (int nx = 0; nx <= nmax; ++nx) {
            for (int ny = (nx == 0 ? 0 : -nmax); ny <= nmax; ++ny) {
                for (int nz = (nx == 0 && ny == 0 ? 1 : -nmax); nz <= nmax; ++nz) {
                    double k = (2.0 * PI / L) * std::sqrt(double(nx*nx + ny*ny + nz*nz));
                    double diff = std::fabs(k - k_target);
                    if (diff < 0.6) {
                        cands.push_back({diff, {2.0*PI*nx/L, 2.0*PI*ny/L, 2.0*PI*nz/L}});
                    }
                }
            }
        }
        std::sort(cands.begin(), cands.end(), [](const Cand& a, const Cand& b){ return a.diff < b.diff; });
        std::vector<Vec3> out;
        for (size_t i = 0; i < cands.size() && static_cast<int>(out.size()) < max_k; ++i)
            out.push_back(cands[i].v);
        return out;
    }

    void build_verlet() {
        std::fill(nb_cnt.begin(), nb_cnt.end(), 0);
        for (int i = 0; i < N; ++i) { lx[i] = x[i]; ly[i] = y[i]; lz[i] = z[i]; }
        nc = std::max(3, static_cast<int>(std::floor(L / r_cut_nb)));
        if (nc <= 3 || N <= 1024) {
            // Flat contiguous upper-triangular loop: zero pointer chasing, auto-vectorizable!
            for (int i = 0; i < N; ++i) {
                const double xi = x[i], yi = y[i], zi = z[i];
                for (int j = i + 1; j < N; ++j) {
                    double dx = xi - x[j];
                    double dy = yi - y[j];
                    double dz = zi - z[j];
                    if (dx > halfL) dx -= L; else if (dx < -halfL) dx += L;
                    if (dy > halfL) dy -= L; else if (dy < -halfL) dy += L;
                    if (dz > halfL) dz -= L; else if (dz < -halfL) dz += L;
                    if (dx*dx + dy*dy + dz*dz < r_cut_nb2) {
                        if (nb_cnt[i] >= max_nb || nb_cnt[j] >= max_nb) {
                            grow_nb();
                            build_verlet();
                            return;
                        }
                        nb[i * max_nb + nb_cnt[i]++] = j;
                        nb[j * max_nb + nb_cnt[j]++] = i;
                    }
                }
            }
            nb_rebuilds++;
            return;
        }
        int ncell = nc * nc * nc;
        cell_head.assign(ncell, -1);
        cell_next.assign(N, -1);
        double inv_cw = nc * invL;
        for (int i = 0; i < N; ++i) {
            int cx = std::min(nc - 1, std::max(0, static_cast<int>(x[i] * inv_cw)));
            int cy = std::min(nc - 1, std::max(0, static_cast<int>(y[i] * inv_cw)));
            int cz = std::min(nc - 1, std::max(0, static_cast<int>(z[i] * inv_cw)));
            int cid = (cx * nc + cy) * nc + cz;
            cell_next[i] = cell_head[cid];
            cell_head[cid] = i;
        }
        for (int i = 0; i < N; ++i) {
            int cx = std::min(nc - 1, std::max(0, static_cast<int>(x[i] * inv_cw)));
            int cy = std::min(nc - 1, std::max(0, static_cast<int>(y[i] * inv_cw)));
            int cz = std::min(nc - 1, std::max(0, static_cast<int>(z[i] * inv_cw)));
            const double xi = x[i], yi = y[i], zi = z[i];
            for (int dx_c = -1; dx_c <= 1; ++dx_c) {
                int nx_c = cx + dx_c; if (nx_c < 0) nx_c += nc; else if (nx_c >= nc) nx_c -= nc;
                for (int dy_c = -1; dy_c <= 1; ++dy_c) {
                    int ny_c = cy + dy_c; if (ny_c < 0) ny_c += nc; else if (ny_c >= nc) ny_c -= nc;
                    for (int dz_c = -1; dz_c <= 1; ++dz_c) {
                        int nz_c = cz + dz_c; if (nz_c < 0) nz_c += nc; else if (nz_c >= nc) nz_c -= nc;
                        int cid = (nx_c * nc + ny_c) * nc + nz_c;
                        for (int j = cell_head[cid]; j != -1; j = cell_next[j]) {
                            if (j <= i) continue;
                            double dx = xi - x[j];
                            double dy = yi - y[j];
                            double dz = zi - z[j];
                            if (dx > halfL) dx -= L; else if (dx < -halfL) dx += L;
                            if (dy > halfL) dy -= L; else if (dy < -halfL) dy += L;
                            if (dz > halfL) dz -= L; else if (dz < -halfL) dz += L;
                            if (dx*dx + dy*dy + dz*dz < r_cut_nb2) {
                                if (nb_cnt[i] >= max_nb || nb_cnt[j] >= max_nb) {
                                    grow_nb();
                                    build_verlet();
                                    return;
                                }
                                nb[i * max_nb + nb_cnt[i]++] = j;
                                nb[j * max_nb + nb_cnt[j]++] = i;
                            }
                        }
                    }
                }
            }
        }
        nb_rebuilds++;
    }

    void grow_nb() {
        int new_max = max_nb * 2;
        max_nb = new_max;
        nb.assign(N * max_nb, 0);
    }

    inline bool overlap_single(int i, double xi, double yi, double zi, double ri) const {
        const int cnt = nb_cnt[i];
        const int* row = &nb[i * max_nb];
        for (int k = 0; k < cnt; ++k) {
            int j = row[k];
            double dx = xi - x[j];
            double dy = yi - y[j];
            double dz = zi - z[j];
            if (dx > halfL) dx -= L; else if (dx < -halfL) dx += L;
            if (dy > halfL) dy -= L; else if (dy < -halfL) dy += L;
            if (dz > halfL) dz -= L; else if (dz < -halfL) dz += L;
            double s = ri + rad[j];
            if (dx*dx + dy*dy + dz*dz < s*s) return true;
        }
        return false;
    }

    inline bool overlap_swap_check(int i, double ri_new, int skip_j) const {
        const double xi = x[i], yi = y[i], zi = z[i];
        const int cnt = nb_cnt[i];
        const int* row = &nb[i * max_nb];
        for (int k = 0; k < cnt; ++k) {
            int m = row[k];
            if (m == skip_j) continue;
            double dx = xi - x[m];
            double dy = yi - y[m];
            double dz = zi - z[m];
            if (dx > halfL) dx -= L; else if (dx < -halfL) dx += L;
            if (dy > halfL) dy -= L; else if (dy < -halfL) dy += L;
            if (dz > halfL) dz -= L; else if (dz < -halfL) dz += L;
            double s = ri_new + rad[m];
            if (dx*dx + dy*dy + dz*dz < s*s) return true;
        }
        return false;
    }

    double min_gap_ratio() const {
        double mr = 1e9;
        for (int i = 0; i < N; ++i) {
            const int cnt = nb_cnt[i];
            const int* row = &nb[i * max_nb];
            for (int k = 0; k < cnt; ++k) {
                int j = row[k];
                if (j <= i) continue;
                double dx = x[i] - x[j];
                double dy = y[i] - y[j];
                double dz = z[i] - z[j];
                min_img(dx, dy, dz);
                double r = std::sqrt(dx*dx + dy*dy + dz*dz);
                double ratio = r / (rad[i] + rad[j]);
                if (ratio < mr) mr = ratio;
            }
        }
        return mr;
    }

    void check_no_overlap(const char* label) const {
        double min_gap = 1e9;
        for (int i = 0; i < N; ++i) {
            for (int j = i + 1; j < N; ++j) {
                double dx = x[i] - x[j];
                double dy = y[i] - y[j];
                double dz = z[i] - z[j];
                min_img(dx, dy, dz);
                double gap = std::sqrt(dx*dx + dy*dy + dz*dz) - (rad[i] + rad[j]);
                if (gap < min_gap) min_gap = gap;
            }
        }
        if (min_gap < -1e-11) {
            std::cerr << "OVERLAP DETECTED at " << label << ": min_gap=" << min_gap << "\n";
            std::exit(3);
        }
    }

    void set_r_skin(double new_skin) {
        double max_skin = std::max(0.10, std::min(0.45, halfL - smax - 0.15));
        cfg.r_skin = std::clamp(new_skin, 0.08, max_skin);
        r_cut_nb = smax + cfg.r_skin;
        r_cut_nb2 = r_cut_nb * r_cut_nb;
        max_disp2_rebuild = 0.25 * cfg.r_skin * cfg.r_skin;
        build_verlet();
    }

    // Exact overlap-free packing preparation: soft-harmonic + swap MC anneal -> strict zero-overlap verification
    void prepare_clean() {
        for (int i = 0; i < N; ++i) {
            x[i] = L * rng.uniform();
            y[i] = L * rng.uniform();
            z[i] = L * rng.uniform();
        }
        set_r_skin(0.50);

        auto pair_energy = [&](int i, double xi, double yi, double zi, double ri, int skip_j) -> double {
            double e = 0.0;
            const int cnt = nb_cnt[i];
            const int* row = &nb[i * max_nb];
            for (int k = 0; k < cnt; ++k) {
                int j = row[k];
                if (j == skip_j) continue;
                double dx = xi - x[j], dy = yi - y[j], dz = zi - z[j];
                if (dx > halfL) dx -= L; else if (dx < -halfL) dx += L;
                if (dy > halfL) dy -= L; else if (dy < -halfL) dy += L;
                if (dz > halfL) dz -= L; else if (dz < -halfL) dz += L;
                double s = ri + rad[j];
                double r2 = dx*dx + dy*dy + dz*dz;
                if (r2 < s*s) {
                    double d = s - std::sqrt(r2);
                    e += d * d;
                }
            }
            return e;
        };

        auto count_overlaps = [&]() -> int {
            int ov = 0;
            for (int i = 0; i < N; ++i) {
                const int cnt = nb_cnt[i];
                const int* row = &nb[i * max_nb];
                for (int k = 0; k < cnt; ++k) {
                    int j = row[k];
                    if (j <= i) continue;
                    double dx = x[i] - x[j], dy = y[i] - y[j], dz = z[i] - z[j];
                    min_img(dx, dy, dz);
                    double s = rad[i] + rad[j];
                    if (dx*dx + dy*dy + dz*dz < s*s) ov++;
                }
            }
            return ov;
        };

        // Soft-to-hard annealing schedule with swap moves
        double betas[] = {20.0, 100.0, 400.0, 1500.0, 6000.0, 25000.0, 100000.0};
        double dl = 0.25;
        for (int st = 0; st < 7; ++st) {
            double beta = betas[st];
            int ns = (st < 3) ? 150 : 400;
            for (int sw = 0; sw < ns; ++sw) {
                for (int a = 0; a < N; ++a) {
                    if (rng.uniform() < 0.25) {
                        int i = rng.uniform_int(N);
                        int j = rng.uniform_int(N - 1);
                        if (j >= i) j++;
                        double e0 = pair_energy(i, x[i], y[i], z[i], rad[i], j)
                                  + pair_energy(j, x[j], y[j], z[j], rad[j], i);
                        double e1 = pair_energy(i, x[i], y[i], z[i], rad[j], j)
                                  + pair_energy(j, x[j], y[j], z[j], rad[i], i);
                        double dE = e1 - e0;
                        if (dE <= 0.0 || rng.uniform() < std::exp(-beta * dE)) {
                            std::swap(rad[i], rad[j]);
                            std::swap(sigma[i], sigma[j]);
                        }
                    } else {
                        int i = rng.uniform_int(N);
                        double e0 = pair_energy(i, x[i], y[i], z[i], rad[i], -1);
                        double nx = wrap_pos(x[i] + dl * (rng.uniform() - 0.5));
                        double ny = wrap_pos(y[i] + dl * (rng.uniform() - 0.5));
                        double nz = wrap_pos(z[i] + dl * (rng.uniform() - 0.5));
                        double e1 = pair_energy(i, nx, ny, nz, rad[i], -1);
                        double dE = e1 - e0;
                        if (dE <= 0.0 || rng.uniform() < std::exp(-beta * dE)) {
                            x[i] = nx; y[i] = ny; z[i] = nz;
                            double ddx = x[i] - lx[i], ddy = y[i] - ly[i], ddz = z[i] - lz[i];
                            min_img(ddx, ddy, ddz);
                            if (ddx*ddx + ddy*ddy + ddz*ddz > max_disp2_rebuild) build_verlet();
                        }
                    }
                }
                if (sw % 50 == 49 && count_overlaps() == 0) break;
            }
            if (count_overlaps() == 0) break;
            dl = std::max(0.02, dl * 0.7);
        }

        // If any tiny overlaps remain at extreme phi, push with decreasing dl + swaps, then gradient descent
        double gdls[] = {0.03, 0.01, 0.003, 0.001};
        for (double gdl : gdls) {
            for (int round = 0; round < 300 && count_overlaps() > 0; ++round) {
                for (int a = 0; a < N; ++a) {
                    if (rng.uniform() < 0.25) {
                        int i = rng.uniform_int(N);
                        int j = rng.uniform_int(N - 1);
                        if (j >= i) j++;
                        double e0 = pair_energy(i, x[i], y[i], z[i], rad[i], j)
                                  + pair_energy(j, x[j], y[j], z[j], rad[j], i);
                        double e1 = pair_energy(i, x[i], y[i], z[i], rad[j], j)
                                  + pair_energy(j, x[j], y[j], z[j], rad[i], i);
                        if (e1 < e0) { std::swap(rad[i], rad[j]); std::swap(sigma[i], sigma[j]); }
                    } else {
                        int i = rng.uniform_int(N);
                        double e0 = pair_energy(i, x[i], y[i], z[i], rad[i], -1);
                        if (e0 == 0.0) continue;
                        double nx = wrap_pos(x[i] + gdl * (rng.uniform() - 0.5));
                        double ny = wrap_pos(y[i] + gdl * (rng.uniform() - 0.5));
                        double nz = wrap_pos(z[i] + gdl * (rng.uniform() - 0.5));
                        double e1 = pair_energy(i, nx, ny, nz, rad[i], -1);
                        if (e1 <= e0) {
                            x[i] = nx; y[i] = ny; z[i] = nz;
                            double ddx = x[i] - lx[i], ddy = y[i] - ly[i], ddz = z[i] - lz[i];
                            min_img(ddx, ddy, ddz);
                            if (ddx*ddx + ddy*ddy + ddz*ddz > max_disp2_rebuild) build_verlet();
                        }
                    }
                }
            }
        }
        // Final deterministic overlap push (steepest descent) if needed
        std::vector<double> fx(N), fy(N), fz(N);
        for (int it = 0; it < 2000 && count_overlaps() > 0; ++it) {
            std::fill(fx.begin(), fx.end(), 0.0);
            std::fill(fy.begin(), fy.end(), 0.0);
            std::fill(fz.begin(), fz.end(), 0.0);
            for (int i = 0; i < N; ++i) {
                const int cnt = nb_cnt[i];
                const int* row = &nb[i * max_nb];
                for (int k = 0; k < cnt; ++k) {
                    int j = row[k];
                    if (j <= i) continue;
                    double dx = x[i] - x[j], dy = y[i] - y[j], dz = z[i] - z[j];
                    min_img(dx, dy, dz);
                    double s = rad[i] + rad[j];
                    double r2 = dx*dx + dy*dy + dz*dz;
                    if (r2 < s*s) {
                        double r = std::sqrt(std::max(1e-24, r2));
                        double f = (s - r) / r;
                        fx[i] += f * dx; fy[i] += f * dy; fz[i] += f * dz;
                        fx[j] -= f * dx; fy[j] -= f * dy; fz[j] -= f * dz;
                    }
                }
            }
            for (int i = 0; i < N; ++i) {
                double fn = std::sqrt(fx[i]*fx[i] + fy[i]*fy[i] + fz[i]*fz[i]);
                double sc = (fn > 0.05) ? (0.01 / fn) : 0.2;
                x[i] = wrap_pos(x[i] + sc * fx[i]);
                y[i] = wrap_pos(y[i] + sc * fy[i]);
                z[i] = wrap_pos(z[i] + sc * fz[i]);
            }
            if (it % 20 == 19) build_verlet();
        }
        build_verlet();
        check_no_overlap("post-soft-init");
    }

    void assign_constraints() {
        std::vector<int> perm(N);
        std::iota(perm.begin(), perm.end(), 0);
        for (int i = N - 1; i > 0; --i) std::swap(perm[i], perm[rng.uniform_int(i + 1)]);
        int n_noswap = static_cast<int>(std::llround(cfg.f_R * N));
        no_swap.assign(N, 0);
        for (int k = 0; k < n_noswap; ++k) no_swap[perm[k]] = 1;

        std::iota(perm.begin(), perm.end(), 0);
        for (int i = N - 1; i > 0; --i) std::swap(perm[i], perm[rng.uniform_int(i + 1)]);
        int n_pl = static_cast<int>(std::llround(cfg.f_P * N));
        is_planar.assign(N, 0);
        for (int k = 0; k < n_pl; ++k) is_planar[perm[k]] = 1;

        // Isotropic random unit normal on S^2 + orthonormal tangent basis
        for (int i = 0; i < N; ++i) {
            double zc = 2.0 * rng.uniform() - 1.0;
            double th = 2.0 * PI * rng.uniform();
            double sr = std::sqrt(std::max(0.0, 1.0 - zc * zc));
            Vec3 n = {sr * std::cos(th), sr * std::sin(th), zc};
            Vec3 ref = (std::fabs(n.z) < 0.9) ? Vec3{0, 0, 1} : Vec3{1, 0, 0};
            // u = normalize(ref x n)
            Vec3 u = {ref.y*n.z - ref.z*n.y, ref.z*n.x - ref.x*n.z, ref.x*n.y - ref.y*n.x};
            double ul = std::sqrt(u.x*u.x + u.y*u.y + u.z*u.z);
            u = {u.x/ul, u.y/ul, u.z/ul};
            Vec3 v = {n.y*u.z - n.z*u.y, n.z*u.x - n.x*u.z, n.x*u.y - n.y*u.x};
            n_vec[i] = n; u_vec[i] = u; v_vec[i] = v;
        }
    }

    inline void do_sweep(bool use_constraints) {
        const double p_sw = use_constraints ? cfg.p_swap : 0.20;
        const double dm = cfg.dmax_swap;
        for (int a = 0; a < N; ++a) {
            if (rng.uniform() < p_sw) {
                int i = rng.uniform_int(N);
                int j = rng.uniform_int(N - 1);
                if (j >= i) j++;
                if (use_constraints) {
                    att_sw_tot++;
                    if (no_swap[i] || no_swap[j]) continue;
                    if (dm > 0.0 && std::fabs(sigma[i] - sigma[j]) > dm) continue;
                    att_sw_all++;
                }
                if (!overlap_swap_check(i, rad[j], j) && !overlap_swap_check(j, rad[i], i)) {
                    std::swap(rad[i], rad[j]);
                    std::swap(sigma[i], sigma[j]);
                    if (use_constraints) acc_sw++;
                }
            } else {
                int i = rng.uniform_int(N);
                double dx, dy, dz;
                bool pl = use_constraints && is_planar[i];
                if (pl) {
                    double s1 = dl_planar * (rng.uniform() - 0.5);
                    double s2 = dl_planar * (rng.uniform() - 0.5);
                    dx = s1 * u_vec[i].x + s2 * v_vec[i].x;
                    dy = s1 * u_vec[i].y + s2 * v_vec[i].y;
                    dz = s1 * u_vec[i].z + s2 * v_vec[i].z;
                    att_tp++;
                } else {
                    dx = dl_free * (rng.uniform() - 0.5);
                    dy = dl_free * (rng.uniform() - 0.5);
                    dz = dl_free * (rng.uniform() - 0.5);
                    if (use_constraints) att_tf++;
                }
                double nx = wrap_pos(x[i] + dx);
                double ny = wrap_pos(y[i] + dy);
                double nz = wrap_pos(z[i] + dz);
                if (!overlap_single(i, nx, ny, nz, rad[i])) {
                    x[i] = nx; y[i] = ny; z[i] = nz;
                    ux[i] += dx; uy[i] += dy; uz[i] += dz;
                    if (use_constraints) { if (pl) acc_tp++; else acc_tf++; }
                    double ddx = x[i] - lx[i], ddy = y[i] - ly[i], ddz = z[i] - lz[i];
                    min_img(ddx, ddy, ddz);
                    if (ddx*ddx + ddy*ddy + ddz*ddz > max_disp2_rebuild) build_verlet();
                }
            }
        }
    }

    void reset_counters() {
        att_tf = acc_tf = att_tp = acc_tp = att_sw_tot = att_sw_all = acc_sw = 0;
    }

    void sample_structure() {
        n_struct++;
        // Pair gap histogram + g(r)
        for (int i = 0; i < N; ++i) {
            for (int j = i + 1; j < N; ++j) {
                double dx = x[i] - x[j];
                double dy = y[i] - y[j];
                double dz = z[i] - z[j];
                min_img(dx, dy, dz);
                double r2 = dx*dx + dy*dy + dz*dz;
                if (r2 < GR_MAX * GR_MAX) {
                    double r = std::sqrt(r2);
                    int bg = static_cast<int>(r / GR_DX);
                    if (bg >= 0 && bg < NBINS_GR) gr_hist[bg] += 1.0;
                    double sij = rad[i] + rad[j];
                    double gx = r / sij - 1.0;
                    if (gx >= 0.0 && gx < GAP_MAX) {
                        int bx = static_cast<int>(gx / GAP_DX);
                        if (bx >= 0 && bx < NBINS_GAP) gap_hist[bx] += 1.0;
                    }
                }
            }
        }
        // Static structure factor S(k)
        for (size_t q = 0; q < sk_vecs.size(); ++q) {
            double c = 0.0, s = 0.0;
            const auto& kv = sk_vecs[q];
            for (int i = 0; i < N; ++i) {
                double ph = kv.x*x[i] + kv.y*y[i] + kv.z*z[i];
                c += std::cos(ph);
                s += std::sin(ph);
            }
            sk_sum[sk_bin[q]] += (c*c + s*s) / N;
        }
    }

    void run() {
        prepare_clean();

        // Phase 1: fast unconstrained swap equilibration at (f_R=0, f_P=0)
        dl_free = (cfg.phi > 0.61) ? 0.025 : 0.06;
        set_r_skin(0.35);
        for (int round = 0; round < 5; ++round) {
            int64_t t_att = 0, t_acc = 0;
            for (int64_t sw = 0; sw < 200; ++sw) {
                for (int a = 0; a < N; ++a) {
                    if (rng.uniform() < 0.20) {
                        int i = rng.uniform_int(N);
                        int j = rng.uniform_int(N - 1); if (j >= i) j++;
                        if (!overlap_swap_check(i, rad[j], j) && !overlap_swap_check(j, rad[i], i)) {
                            std::swap(rad[i], rad[j]); std::swap(sigma[i], sigma[j]);
                        }
                    } else {
                        int i = rng.uniform_int(N);
                        double nx = wrap_pos(x[i] + dl_free * (rng.uniform() - 0.5));
                        double ny = wrap_pos(y[i] + dl_free * (rng.uniform() - 0.5));
                        double nz = wrap_pos(z[i] + dl_free * (rng.uniform() - 0.5));
                        t_att++;
                        if (!overlap_single(i, nx, ny, nz, rad[i])) {
                            t_acc++;
                            x[i] = nx; y[i] = ny; z[i] = nz;
                            double ddx = x[i] - lx[i], ddy = y[i] - ly[i], ddz = z[i] - lz[i];
                            min_img(ddx, ddy, ddz);
                            if (ddx*ddx + ddy*ddy + ddz*ddz > max_disp2_rebuild) build_verlet();
                        }
                    }
                }
            }
            if (t_att > 0) {
                double a = double(t_acc) / t_att;
                dl_free = std::clamp(dl_free * std::pow(std::clamp(0.50 / std::max(0.02, 1.0 - a), 0.4, 2.2), 0.75), 0.004, 0.16);
            }
        }
        set_r_skin(0.38);
        int64_t fast_eq = std::max<int64_t>(5000, cfg.eq_sweeps);
        for (int64_t sw = 0; sw < fast_eq; ++sw) {
            do_sweep(false);
        }

        // Phase 2: assign quenched constraints and tune dl
        assign_constraints();
        reset_counters();
        if (cfg.dl_init > 0.0) {
            dl_free = cfg.dl_init;
            dl_planar = cfg.planar_match_msd ? std::sqrt(1.5) * cfg.dl_init : cfg.dl_init;
        } else {
            dl_free = (cfg.phi > 0.61) ? 0.015 : 0.05;
            dl_planar = cfg.planar_match_msd ? std::sqrt(1.5) * dl_free : dl_free;
            int64_t chunk = std::max<int64_t>(500, cfg.tune_sweeps / 10);
            for (int round = 0; round < 10; ++round) {
                reset_counters();
                for (int64_t sw = 0; sw < chunk; ++sw) do_sweep(true);
                if (cfg.tune_separate_dl) {
                    if (att_tf > 0) {
                        double a = double(acc_tf) / att_tf;
                        dl_free = std::clamp(dl_free * std::pow((1.0 - cfg.target_acc) / std::max(0.02, 1.0 - a), 0.7), 0.002, 0.24);
                    }
                    if (att_tp > 0) {
                        double a = double(acc_tp) / att_tp;
                        dl_planar = std::clamp(dl_planar * std::pow((1.0 - cfg.target_acc) / std::max(0.02, 1.0 - a), 0.7), 0.002, 0.24);
                    }
                } else {
                    int64_t tot_att = att_tf + att_tp;
                    int64_t tot_acc = acc_tf + acc_tp;
                    if (tot_att > 0) {
                        double a = double(tot_acc) / tot_att;
                        // For hard spheres, rejection rate ~ dl roughly linearly
                        double fac = std::clamp((1.0 - cfg.target_acc) / std::max(0.02, 1.0 - a), 0.4, 2.2);
                        dl_free = std::clamp(dl_free * std::pow(fac, 0.75), 0.002, 0.16);
                        dl_planar = cfg.planar_match_msd ? std::min(0.16, std::sqrt(1.5) * dl_free) : dl_free;
                    }
                }
                set_r_skin(std::max(0.32, 6.0 * std::max(dl_free, dl_planar)));
            }
        }
        set_r_skin(std::max(0.32, 6.0 * std::max(dl_free, dl_planar)));

        // Phase 3: Reset unwrapped positions and verify plane invariance
        for (int i = 0; i < N; ++i) { ux[i] = x[i]; uy[i] = y[i]; uz[i] = z[i]; }
        std::vector<double> ux0 = ux, uy0 = uy, uz0 = uz;

        // Pick wavevectors
        auto kv1 = pick_kvecs(cfg.k1_target, cfg.n_kvecs);
        auto kv2 = pick_kvecs(cfg.k2_target, cfg.n_kvecs);
        double k1_eff = 0, k2_eff = 0;
        for (auto& v : kv1) k1_eff += std::sqrt(v.x*v.x + v.y*v.y + v.z*v.z);
        for (auto& v : kv2) k2_eff += std::sqrt(v.x*v.x + v.y*v.y + v.z*v.z);
        k1_eff /= kv1.size(); k2_eff /= kv2.size();

        MultiTau mt(N, kv1, kv2, cfg.q_cut, is_planar, cfg.prod_sweeps);
        reset_counters();
        int64_t st_stride = cfg.struct_stride > 0 ? cfg.struct_stride : std::max<int64_t>(200, cfg.prod_sweeps / 30);

        mt.sample(0, ux, uy, uz);
        for (int64_t sw = 1; sw <= cfg.prod_sweeps; ++sw) {
            do_sweep(true);
            mt.sample(sw, ux, uy, uz);
            if (sw % st_stride == 0) sample_structure();
        }
        check_no_overlap("post-prod");

        // Verify planar constraint invariance
        double max_plane_err = 0.0;
        for (int i = 0; i < N; ++i) {
            if (!is_planar[i]) continue;
            double dx = ux[i] - ux0[i], dy = uy[i] - uy0[i], dz = uz[i] - uz0[i];
            double err = std::fabs(dx*n_vec[i].x + dy*n_vec[i].y + dz*n_vec[i].z);
            if (err > max_plane_err) max_plane_err = err;
        }
        if (max_plane_err > 1e-9) {
            std::cerr << "PLANE CONSTRAINT VIOLATED: max_err=" << max_plane_err << "\n";
            std::exit(5);
        }

        // Write outputs
        write_outputs(mt, k1_eff, k2_eff, max_plane_err);
    }

    void write_outputs(const MultiTau& mt, double k1_eff, double k2_eff, double max_plane_err) {
        // Compute Z(phi) by linear & quadratic fit to low-gap bins x in [0, 0.05]
        // g_eff(x) = N_pairs(x) / (3 * N * n_struct * dx * (1+x)^2) => Z = 1 + g_eff(0+)
        auto calc_z = [&](int nbins_fit, bool quad) {
            // weighted least squares of y(x) = c0 + c1*x (+ c2*x^2)
            double S[5] = {0}, Sy[3] = {0};
            for (int b = 0; b < nbins_fit; ++b) {
                double xc = (b + 0.5) * GAP_DX;
                double yv = gap_hist[b] / (3.0 * N * n_struct * GAP_DX * (1.0 + xc) * (1.0 + xc));
                double w = 1.0;
                double xp = 1.0;
                for (int p = 0; p < 5; ++p) { S[p] += w * xp; xp *= xc; }
                Sy[0] += w * yv; Sy[1] += w * xc * yv; Sy[2] += w * xc * xc * yv;
            }
            if (!quad) {
                double det = S[0]*S[2] - S[1]*S[1];
                return 1.0 + (S[2]*Sy[0] - S[1]*Sy[1]) / det;
            } else {
                // 3x3 Cramer
                double a[3][3] = {{S[0],S[1],S[2]},{S[1],S[2],S[3]},{S[2],S[3],S[4]}};
                auto det3 = [](double m[3][3]) {
                    return m[0][0]*(m[1][1]*m[2][2]-m[1][2]*m[2][1])
                         - m[0][1]*(m[1][0]*m[2][2]-m[1][2]*m[2][0])
                         + m[0][2]*(m[1][0]*m[2][1]-m[1][1]*m[2][0]);
                };
                double d = det3(a);
                double a0[3][3] = {{Sy[0],S[1],S[2]},{Sy[1],S[2],S[3]},{Sy[2],S[3],S[4]}};
                return 1.0 + det3(a0) / d;
            }
        };
        double Z_lin = calc_z(15, false); // x in [0, 0.03]
        double Z_quad = calc_z(25, true); // x in [0, 0.05]

        // BMCSL polydisperse HS EOS prediction
        double eta1 = (PI/6.0)*(N/V)*m1;
        double eta2 = (PI/6.0)*(N/V)*m2;
        double eta3 = (PI/6.0)*(N/V)*m3; // == phi
        double eta0 = (PI/6.0)*(N/V);
        double om = 1.0 - eta3;
        double Z_BMCSL = (1.0/om + 3.0*eta1*eta2/(eta0*om*om) + eta2*eta2*eta2*(3.0-eta3)/(eta0*om*om*om));

        // S(k) peak
        double sk_peak_k = 0.0, sk_peak_v = 0.0;
        for (int b = 0; b < NBINS_SK; ++b) {
            if (sk_bin_cnt[b] == 0) continue;
            double v = sk_sum[b] / (n_struct * sk_bin_cnt[b]);
            double k = 0.5 + (b + 0.5) * 0.25;
            if (k >= 4.0 && k <= 10.0 && v > sk_peak_v) { sk_peak_v = v; sk_peak_k = k; }
        }

        // Write dynamic correlation CSV
        std::ofstream fd(cfg.out_prefix + "_dyn.csv");
        fd << std::setprecision(10);
        fd << "lag,cnt,fs1_all,fs1_free,fs1_pl,fs2_all,fs2_free,fs2_pl,msd_all,msd_free,msd_pl,alpha2,chi4,fs1_h1,fs1_h2\n";
        for (size_t i = 0; i < mt.lags.size(); ++i) {
            const auto& A = mt.acc_all[i];
            if (A.cnt == 0) continue;
            double ic = 1.0 / A.cnt;
            double msd = A.msd_all * ic;
            double dr4 = A.dr4_all * ic;
            double a2 = (msd > 1e-18) ? (3.0 * dr4 / (5.0 * msd * msd) - 1.0) : 0.0;
            double qm = A.q_sum * ic;
            double chi4 = N * (A.q2_sum * ic - qm * qm);
            double h1 = (mt.acc_h1[i].cnt > 0) ? mt.acc_h1[i].fs1_all / mt.acc_h1[i].cnt : NAN;
            double h2 = (mt.acc_h2[i].cnt > 0) ? mt.acc_h2[i].fs1_all / mt.acc_h2[i].cnt : NAN;
            fd << mt.lags[i] << "," << A.cnt << ","
               << A.fs1_all*ic << "," << A.fs1_free*ic << "," << A.fs1_pl*ic << ","
               << A.fs2_all*ic << "," << A.fs2_free*ic << "," << A.fs2_pl*ic << ","
               << msd << "," << A.msd_free*ic << "," << A.msd_pl*ic << ","
               << a2 << "," << chi4 << "," << h1 << "," << h2 << "\n";
        }

        // Write structure CSV (gap histogram + S(k))
        std::ofstream fs(cfg.out_prefix + "_struct.csv");
        fs << std::setprecision(10);
        fs << "type,x,val\n";
        for (int b = 0; b < NBINS_GAP; ++b) {
            double xc = (b + 0.5) * GAP_DX;
            double yv = gap_hist[b] / (3.0 * N * n_struct * GAP_DX * (1.0 + xc) * (1.0 + xc));
            fs << "gap," << xc << "," << yv << "\n";
        }
        for (int b = 0; b < NBINS_SK; ++b) {
            if (sk_bin_cnt[b] == 0) continue;
            double k = 0.5 + (b + 0.5) * 0.25;
            fs << "sk," << k << "," << (sk_sum[b] / (n_struct * sk_bin_cnt[b])) << "\n";
        }
        for (int b = 0; b < NBINS_GR; ++b) {
            double rc = (b + 0.5) * GR_DX;
            double shell = 4.0 * PI * rc * rc * GR_DX;
            double pair_den = 0.5 * N * (N - 1.0) / V;
            fs << "gr," << rc << "," << (gr_hist[b] / (n_struct * pair_den * shell)) << "\n";
        }

        // Write meta JSON
        std::ofstream fm(cfg.out_prefix + "_meta.json");
        fm << std::setprecision(10);
        double acc_f = att_tf ? double(acc_tf)/att_tf : 0.0;
        double acc_p = att_tp ? double(acc_tp)/att_tp : 0.0;
        double acc_t = (att_tf+att_tp) ? double(acc_tf+acc_tp)/(att_tf+att_tp) : 0.0;
        double acc_s_tot = att_sw_tot ? double(acc_sw)/att_sw_tot : 0.0;
        double acc_s_all = att_sw_all ? double(acc_sw)/att_sw_all : 0.0;
        fm << "{\n"
           << "  \"N\": " << N << ", \"phi\": " << cfg.phi << ", \"L\": " << L << ",\n"
           << "  \"f_R\": " << cfg.f_R << ", \"f_P\": " << cfg.f_P << ", \"p_swap\": " << cfg.p_swap << ",\n"
           << "  \"dmax_swap\": " << cfg.dmax_swap << ", \"dist\": \"" << cfg.dist << "\", \"stratified\": " << cfg.stratified << ",\n"
           << "  \"m1\": " << m1 << ", \"m2\": " << m2 << ", \"m3\": " << m3 << ", \"delta\": " << std::sqrt(m2-m1*m1)/m1 << ",\n"
           << "  \"dl_free\": " << dl_free << ", \"dl_planar\": " << dl_planar << ",\n"
           << "  \"acc_trans_total\": " << acc_t << ", \"acc_trans_free\": " << acc_f << ", \"acc_trans_planar\": " << acc_p << ",\n"
           << "  \"acc_swap_total\": " << acc_s_tot << ", \"acc_swap_allowed\": " << acc_s_all << ",\n"
           << "  \"eq_sweeps\": " << cfg.eq_sweeps << ", \"prod_sweeps\": " << cfg.prod_sweeps << ", \"seed\": " << cfg.seed << ",\n"
           << "  \"k1_eff\": " << k1_eff << ", \"k2_eff\": " << k2_eff << ", \"sk_peak_k\": " << sk_peak_k << ", \"sk_peak_v\": " << sk_peak_v << ",\n"
           << "  \"Z_lin\": " << Z_lin << ", \"Z_quad\": " << Z_quad << ", \"Z_BMCSL\": " << Z_BMCSL << ",\n"
           << "  \"n_struct\": " << n_struct << ", \"nb_rebuilds\": " << nb_rebuilds << ", \"max_plane_err\": " << max_plane_err << ",\n"
           << "  \"n_free\": " << mt.n_free << ", \"n_planar\": " << mt.n_planar << "\n"
           << "}\n";
        std::cout << "DONE phi=" << cfg.phi << " fR=" << cfg.f_R << " fP=" << cfg.f_P
                  << " dl_f=" << dl_free << " acc_t=" << acc_t << " acc_sw=" << acc_s_tot
                  << " Z_lin=" << Z_lin << " Z_quad=" << Z_quad << " Z_BMCSL=" << Z_BMCSL
                  << " sk_peak=" << sk_peak_k << "(" << sk_peak_v << ")"
                  << " max_pl_err=" << max_plane_err << "\n";
    }
};

static Config parse_args(int argc, char** argv) {
    Config c;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto need = [&]() {
            if (i + 1 >= argc) { std::cerr << "Missing arg for " << a << "\n"; std::exit(1); }
            return std::string(argv[++i]);
        };
        if (a == "--N") c.N = std::stoi(need());
        else if (a == "--phi") c.phi = std::stod(need());
        else if (a == "--fR") c.f_R = std::stod(need());
        else if (a == "--fP") c.f_P = std::stod(need());
        else if (a == "--pswap") c.p_swap = std::stod(need());
        else if (a == "--dmax_swap") c.dmax_swap = std::stod(need());
        else if (a == "--dist") c.dist = need();
        else if (a == "--stratified") c.stratified = std::stoi(need());
        else if (a == "--dl") c.dl_init = std::stod(need());
        else if (a == "--acc") c.target_acc = std::stod(need());
        else if (a == "--planar_match_msd") c.planar_match_msd = std::stoi(need());
        else if (a == "--sep_dl") c.tune_separate_dl = std::stoi(need());
        else if (a == "--eq") c.eq_sweeps = std::stoll(need());
        else if (a == "--prod") c.prod_sweeps = std::stoll(need());
        else if (a == "--tune") c.tune_sweeps = std::stoll(need());
        else if (a == "--seed") c.seed = std::stoull(need());
        else if (a == "--k1") c.k1_target = std::stod(need());
        else if (a == "--k2") c.k2_target = std::stod(need());
        else if (a == "--out") c.out_prefix = need();
        else { std::cerr << "Unknown flag: " << a << "\n"; std::exit(1); }
    }
    return c;
}

int main(int argc, char** argv) {
    Config c = parse_args(argc, argv);
    HSSim sim(c);
    sim.run();
    return 0;
}
