// Nucleus-Arrest, Band-Relocation, and Embryo-Seeding Perturbation Suite for the Finite-Rate 2D Eshelby EPM
// Built directly on the exact physics, Eshelby kernel, FFT2D, and init_state of epm_sim.cpp.
//
// Modes:
//   --test=arrest : Run 2D EPM until first cluster reaches extent >= 10 (at t_nuc10), then branch into:
//                   (1) ctrl        : unperturbed 2D continuation + spatial corridor attribution + peak-referenced drop
//                   (2) arrest_nuc  : freeze ONLY sites within Chebyshev radius R_pad of the nucleus
//                                     (sigma_c -> 1e9, preserving exact elastic Green's function),
//                                     recording onset delay, peak-referenced drop (own peak + 0.008, +0.020),
//                                     steepest post-peak slope, and delayed-band location
//                   (3) arrest_rand : matched-area control shifted by (L/2, L/2) mod L
//   --test=seed        : At early elastic-branch strain gam_seed < gam_nuc, trigger k_seed sites either
//                        (1) unperturbed : no seed
//                        (2) local_line  : k_seed contiguous sites along x (localized band embryo)
//                        (3) scattered   : k_seed randomly scattered sites (matched total plastic strain)
//   --test=multiarrest : Sequentially arrest the first K = 1, 2, 4, 8 independent l>=10 nuclei (vs matched-area
//                        random patches) and measure peak delay, peak stress, own-peak drop@+0.02, and max_nsl.
//   --test=window      : Compare cumulative (yielded_ever) vs active-window (dt_win = 1 tau_0) cluster extent
//                        and cumulative yielded fraction at gam_n10 and gam_peak.
//
// Compile: g++ -O3 -march=native -std=c++17 epm_causal_test.cpp -o epm_causal_test -lm

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <random>
#include <string>
#include <vector>

static constexpr double PI = 3.14159265358979323846;

struct FFT2D {
    int L, logL;
    std::vector<int> bitrev;
    std::vector<std::complex<double>> tw_fwd, tw_inv, buf, row;

    explicit FFT2D(int L_) : L(L_), logL(0), bitrev(L_), tw_fwd(L_), tw_inv(L_), buf(L_ * L_), row(L_) {
        while ((1 << logL) < L) logL++;
        for (int i = 0; i < L; ++i) {
            int r = 0;
            for (int b = 0; b < logL; ++b) if (i & (1 << b)) r |= (1 << (logL - 1 - b));
            bitrev[i] = r;
        }
        for (int half = 1; half < L; half <<= 1) {
            double ang = -PI / half;
            for (int j = 0; j < half; ++j) {
                double c = std::cos(ang * j), s = std::sin(ang * j);
                tw_fwd[half + j] = std::complex<double>(c, s);
                tw_inv[half + j] = std::complex<double>(c, -s);
            }
        }
    }

    inline void fft1d_fast(std::complex<double>* a, bool invert) const {
        for (int i = 0; i < L; ++i) {
            int j = bitrev[i];
            if (i < j) std::swap(a[i], a[j]);
        }
        const auto& tw = invert ? tw_inv : tw_fwd;
        for (int half = 1; half < L; half <<= 1) {
            int len = half << 1;
            const std::complex<double>* wptr = &tw[half];
            for (int i = 0; i < L; i += len) {
                std::complex<double>* p1 = a + i;
                std::complex<double>* p2 = p1 + half;
                for (int j = 0; j < half; ++j) {
                    std::complex<double> u = p1[j];
                    std::complex<double> v = p2[j] * wptr[j];
                    p1[j] = u + v;
                    p2[j] = u - v;
                }
            }
        }
        if (invert) {
            double invL = 1.0 / L;
            for (int i = 0; i < L; ++i) a[i] *= invL;
        }
    }

    void forward(const std::vector<double>& in, std::vector<std::complex<double>>& out) {
        out.resize(L * L);
        for (int y = 0; y < L; ++y) {
            const double* ip = &in[y * L];
            std::complex<double>* op = &out[y * L];
            for (int x = 0; x < L; ++x) op[x] = std::complex<double>(ip[x], 0.0);
            fft1d_fast(op, false);
        }
        for (int x = 0; x < L; ++x) {
            for (int y = 0; y < L; ++y) row[y] = out[y * L + x];
            fft1d_fast(row.data(), false);
            for (int y = 0; y < L; ++y) out[y * L + x] = row[y];
        }
    }

    void inverse(std::vector<std::complex<double>>& freq, std::vector<double>& out) {
        out.resize(L * L);
        for (int y = 0; y < L; ++y) {
            std::complex<double>* fp = &freq[y * L];
            std::complex<double>* bp = &buf[y * L];
            for (int x = 0; x < L; ++x) bp[x] = fp[x];
            fft1d_fast(bp, true);
        }
        for (int x = 0; x < L; ++x) {
            for (int y = 0; y < L; ++y) row[y] = buf[y * L + x];
            fft1d_fast(row.data(), true);
            for (int y = 0; y < L; ++y) out[y * L + x] = row[y].real();
        }
    }
};

struct EshelbyKernel {
    int L;
    std::vector<double> G_hat, G_real;
    double G00;

    explicit EshelbyKernel(int L_) : L(L_), G_hat(L_ * L_, 0.0), G_real(L_ * L_, 0.0) {
        std::vector<std::complex<double>> freq(L * L);
        for (int ky = 0; ky < L; ++ky) {
            double qy = 2.0 * std::sin(PI * ky / L);
            double qy2 = qy * qy;
            for (int kx = 0; kx < L; ++kx) {
                double qx = 2.0 * std::sin(PI * kx / L);
                double qx2 = qx * qx;
                double val = (kx == 0 && ky == 0) ? -1.0 : (-4.0 * qx2 * qy2 / ((qx2 + qy2) * (qx2 + qy2)));
                G_hat[ky * L + kx] = val;
                freq[ky * L + kx] = std::complex<double>(val, 0.0);
            }
        }
        FFT2D fft(L);
        fft.inverse(freq, G_real);
        G00 = G_real[0];
    }
};

struct ClusterDetail {
    int max_size = 0;
    int max_extent = 0;
    double max_aniso = 1.0;
    bool spans = false;
    int n_active_sites = 0;
    int orient = 0;      // 0 = horizontal (ex >= ey), 1 = vertical (ey > ex)
    int cx_mean = 0, cy_mean = 0;
    std::vector<int> best_sites;
};

static int circ_mean_int(const std::vector<int>& coords, int L) {
    double sx = 0.0, cy = 0.0, fac = 2.0 * PI / L;
    for (int v : coords) { sx += std::sin(fac * v); cy += std::cos(fac * v); }
    double ang = std::atan2(sx, cy);
    if (ang < 0.0) ang += 2.0 * PI;
    return ((int)std::round(ang / fac)) % L;
}

static ClusterDetail measure_clusters_detail(const std::vector<uint8_t>& mask, int L) {
    ClusterDetail cs;
    int N = L * L;
    for (int i = 0; i < N; ++i) cs.n_active_sites += (mask[i] != 0);
    if (cs.n_active_sites == 0) return cs;

    std::vector<uint8_t> vis(N, 0);
    std::vector<int> qx, qy;
    qx.reserve(std::min(N, cs.n_active_sites + 16));
    qy.reserve(std::min(N, cs.n_active_sites + 16));
    std::vector<uint8_t> col_hit(L), row_hit(L);
    const int dx[4] = {1, -1, 0, 0}, dy[4] = {0, 0, 1, -1};
    const int Lm1 = L - 1;

    for (int y0 = 0; y0 < L; ++y0) {
        for (int x0 = 0; x0 < L; ++x0) {
            int idx0 = y0 * L + x0;
            if (!mask[idx0] || vis[idx0]) continue;
            qx.clear(); qy.clear();
            std::fill(col_hit.begin(), col_hit.end(), 0);
            std::fill(row_hit.begin(), row_hit.end(), 0);
            vis[idx0] = 1;
            qx.push_back(x0); qy.push_back(y0);
            for (int h = 0; h < (int)qx.size(); ++h) {
                int cx = qx[h], cy = qy[h];
                col_hit[cx] = 1; row_hit[cy] = 1;
                for (int d = 0; d < 4; ++d) {
                    int nx = (cx + dx[d]) & Lm1, ny = (cy + dy[d]) & Lm1;
                    int nidx = ny * L + nx;
                    if (mask[nidx] && !vis[nidx]) {
                        vis[nidx] = 1; qx.push_back(nx); qy.push_back(ny);
                    }
                }
            }
            auto pspan = [&](const std::vector<uint8_t>& hit) {
                int c = 0; for (auto v : hit) c += v;
                if (c == 0) return 0;
                if (c == L) return L;
                int mg = 0, cur = 0;
                for (int i = 0; i < 2 * L; ++i) {
                    if (!hit[i & Lm1]) { cur++; if (cur > mg) mg = cur; } else cur = 0;
                }
                return L - std::min(mg, L);
            };
            int ex = pspan(col_hit), ey = pspan(row_hit);
            int ext = std::max(ex, ey), wid = std::max(1, std::min(ex, ey));
            if ((int)qx.size() > cs.max_size) cs.max_size = (int)qx.size();
            if (ext > cs.max_extent) {
                cs.max_extent = ext;
                cs.max_aniso = (double)ext / wid;
                cs.orient = (ex >= ey) ? 0 : 1;
                cs.cx_mean = circ_mean_int(qx, L);
                cs.cy_mean = circ_mean_int(qy, L);
                cs.best_sites.resize(qx.size());
                for (size_t k = 0; k < qx.size(); ++k) cs.best_sites[k] = qy[k] * L + qx[k];
            }
            if (ext >= (int)std::ceil(0.85 * L)) cs.spans = true;
        }
    }
    return cs;
}

static double measure_C1D(const std::vector<double>& field, int L, FFT2D& fft) {
    std::vector<std::complex<double>> F;
    fft.forward(field, F);
    double p1d = 0.0, ploc = 0.0;
    for (int ky = 0; ky < L; ++ky) {
        for (int kx = 0; kx < L; ++kx) {
            if (kx == 0 && ky == 0) continue;
            double pw = std::norm(F[ky * L + kx]);
            if (kx == 0 || ky == 0) p1d += pw;
            else ploc += pw;
        }
    }
    return (p1d + ploc > 1e-30) ? (p1d / (p1d + ploc)) : 0.0;
}

static void init_state(std::vector<double>& sig, std::vector<double>& sig_c, int L, double w0,
                       const EshelbyKernel& kern, FFT2D& fft, std::mt19937_64& rng,
                       bool use_fb_projection, bool threshold_disorder) {
    int N = L * L;
    sig.assign(N, 0.0);
    sig_c.assign(N, 1.0);
    if (w0 <= 0.0) return;
    std::normal_distribution<double> nd(0.0, 1.0);
    if (threshold_disorder) {
        for (int i = 0; i < N; ++i) {
            double v;
            do { v = 1.0 + w0 * nd(rng); } while (v < 0.1 || v > 2.5);
            sig_c[i] = v;
        }
        return;
    }
    std::vector<double> raw(N);
    for (int i = 0; i < N; ++i) raw[i] = nd(rng);
    if (use_fb_projection) {
        std::vector<std::complex<double>> F;
        fft.forward(raw, F);
        F[0] = 0.0;
        for (int i = 1; i < N; ++i) F[i] *= kern.G_hat[i];
        fft.inverse(F, sig);
    } else {
        sig = raw;
        double m = 0.0; for (double v : sig) m += v; m /= N;
        for (double& v : sig) v -= m;
    }
    double var = 0.0; for (double v : sig) var += v * v;
    double sd = std::sqrt(var / N);
    if (sd > 1e-15) {
        double sc = w0 / sd;
        for (double& v : sig) v *= sc;
    }
    bool clipped = false;
    for (double& v : sig) {
        if (v > 0.99) { v = 0.99; clipped = true; }
        if (v < -0.99) { v = -0.99; clipped = true; }
    }
    if (clipped && use_fb_projection) {
        std::vector<std::complex<double>> F;
        fft.forward(sig, F);
        for (int k = 0; k < L; ++k) { F[k] = 0.0; F[k * L] = 0.0; }
        fft.inverse(F, sig);
    }
}

static inline int per_dist(int a, int b, int L) {
    int d = std::abs(a - b);
    return std::min(d, L - d);
}

struct EPMState {
    std::vector<double> sig, sig_c, eps_p_cum;
    std::vector<uint8_t> yielded_ever;
    std::mt19937_64 rng;
    std::vector<double> hist_gam, hist_sig;
    double peak_sig = -1e9, gam_peak = 0.0, gam_drop = 0.0, max_neg_slope = 0.0;
    double gam_nuc10 = -1.0, gam_span = -1.0, dsig_at_nuc10 = 0.0;
    int n_over_at_nuc10 = 0, n_over_at_peak = 0;
    double sig_act_at_peak = 0.0;
    int step = 0;
    bool has_yielded = false;
};

struct ContResult {
    double peak_sig = 0.0, gam_peak = 0.0, gam_span = -1.0, max_neg_slope = 0.0;
    double sig_at_span = 0.0, sig_at_ref_span = 0.0, sig_at_ref_pk_plus = 0.0;
    double C1D_at_span = 0.0;
    int n_over_at_peak = 0;
    double sig_act_at_peak = 0.0;
    int dom_orient = -1, dom_line = -1;
    // Spatial attribution of plastic stress release during [gam_peak, gam_span]
    double frac_pl_dom9_pk_sp = -1.0;   // 9-row/col corridor of actual dominant band
    double frac_pl_nuc9_pk_sp = -1.0;   // 9-row/col corridor of nucleus's primary axis
    double frac_pl_cross9_pk_sp = -1.0; // union of 9-row & 9-col corridors through nucleus (cx, cy)
    double frac_over_cross9_at_pk = -1.0;
    int band_hit_same_axis = 0; // dominant band within +-4 of nucleus along primary axis
    int band_hit_either_axis = 0; // dominant band passes within +-4 of nucleus (cx, cy) along x OR y
    std::vector<double> hist_gam, hist_sig;
};

static double interp_sig(const std::vector<double>& g, const std::vector<double>& s, double g_target) {
    if (g.empty()) return 0.0;
    for (size_t i = 0; i < g.size(); ++i) {
        if (g[i] >= g_target - 1e-12) return s[i];
    }
    return s.back();
}

static ContResult continue_2d(EPMState st, int L, double gdot, double dt, double gmax,
                              const EshelbyKernel& kern, FFT2D& fft,
                              bool threshold_disorder,
                              double ref_gam_span, double ref_gam_pk_plus,
                              int nuc_orient, int nuc_cx, int nuc_cy, bool do_attrib) {
    const int N = L * L;
    const double p_yield = 1.0 - std::exp(-dt);
    const double inv_G00_abs = 1.0 / std::abs(kern.G00);
    const double dgam_step = gdot * dt;
    const int n_steps = (int)std::ceil(gmax / dgam_step);
    const int diag_every_active = std::max(1, (int)std::round(std::min(0.5, 0.002 / gdot) / dt));

    std::uniform_real_distribution<double> u01(0.0, 1.0);
    std::vector<double> deps(N, 0.0), dsig_prop(N, 0.0);
    std::vector<std::complex<double>> F_eps;
    std::vector<int> fired_idx; fired_idx.reserve(1024);
    std::vector<double> fired_deps; fired_deps.reserve(1024);

    // Per-step plastic release logged by row & col so we can compute exact [gam_peak, gam_span] attribution in ONE pass!
    struct StepEvt { double gam; int idx; double rel; };
    std::vector<StepEvt> evts;
    if (do_attrib) evts.reserve(50000);

    ContResult out;
    int peak_n_over_cross9 = 0;

    for (int step = st.step + 1; step <= n_steps; ++step) {
        double gam = step * dgam_step;
        for (int i = 0; i < N; ++i) st.sig[i] += dgam_step;

        fired_idx.clear(); fired_deps.clear();
        for (int i = 0; i < N; ++i) {
            if (std::abs(st.sig[i]) > st.sig_c[i]) {
                if (u01(st.rng) < p_yield) {
                    double de = st.sig[i] * inv_G00_abs;
                    fired_idx.push_back(i);
                    fired_deps.push_back(de);
                    st.eps_p_cum[i] += std::abs(de);
                    st.yielded_ever[i] = 1;
                    if (threshold_disorder) st.sig_c[i] = 1.0;
                    if (do_attrib) evts.push_back({gam, i, std::abs(de)});
                }
            }
        }
        int n_fired = (int)fired_idx.size();
        if (n_fired > 0) {
            st.has_yielded = true;
            std::fill(deps.begin(), deps.end(), 0.0);
            for (int k = 0; k < n_fired; ++k) deps[fired_idx[k]] = fired_deps[k];
            fft.forward(deps, F_eps);
            for (int i = 0; i < N; ++i) F_eps[i] *= kern.G_hat[i];
            fft.inverse(F_eps, dsig_prop);
            for (int i = 0; i < N; ++i) st.sig[i] += dsig_prop[i];
        }

        if (step % diag_every_active == 0 || step == n_steps) {
            double sig_mean = 0.0;
            int n_over = 0, n_over_c9 = 0;
            double sum_over_sig = 0.0;
            for (int i = 0; i < N; ++i) {
                sig_mean += st.sig[i];
                if (std::abs(st.sig[i]) > st.sig_c[i]) {
                    n_over++;
                    sum_over_sig += std::abs(st.sig[i]);
                    if (nuc_orient >= 0) {
                        int y = i / L, x = i % L;
                        if (per_dist(y, nuc_cy, L) <= 4 || per_dist(x, nuc_cx, L) <= 4) n_over_c9++;
                    }
                }
            }
            sig_mean /= N;

            st.hist_gam.push_back(gam);
            st.hist_sig.push_back(sig_mean);
            double dsig_dgam = 1.0;
            int nh = (int)st.hist_sig.size();
            if (nh >= 4) {
                int jb = std::max(0, nh - 4);
                dsig_dgam = (st.hist_sig.back() - st.hist_sig[jb]) / std::max(1e-12, st.hist_gam.back() - st.hist_gam[jb]);
            } else if (nh >= 2) {
                dsig_dgam = (st.hist_sig.back() - st.hist_sig[nh - 2]) / std::max(1e-12, st.hist_gam.back() - st.hist_gam[nh - 2]);
            }

            if (sig_mean > st.peak_sig) {
                st.peak_sig = sig_mean;
                st.gam_peak = gam;
                st.n_over_at_peak = n_over;
                st.sig_act_at_peak = (n_over > 0) ? (sum_over_sig / n_over) : 0.0;
                peak_n_over_cross9 = n_over_c9;
            }
            if (gam > 0.05 && -dsig_dgam > st.max_neg_slope) {
                st.max_neg_slope = -dsig_dgam;
                st.gam_drop = gam;
            }

            if (st.gam_span < 0.0 && n_fired > 0) {
                ClusterDetail cd = measure_clusters_detail(st.yielded_ever, L);
                if (cd.spans) {
                    st.gam_span = gam;
                    out.sig_at_span = sig_mean;
                    out.C1D_at_span = measure_C1D(st.eps_p_cum, L, fft);
                }
            }

            bool past_refs = (ref_gam_span <= 0.0 || gam >= ref_gam_span) &&
                             (ref_gam_pk_plus <= 0.0 || gam >= ref_gam_pk_plus);
            if (past_refs && st.gam_span > 0.0 && gam > std::max(st.gam_span, st.gam_peak) + 0.03 && sig_mean < st.peak_sig - 0.015) {
                break;
            }
        }
    }

    out.peak_sig = st.peak_sig;
    out.gam_peak = st.gam_peak;
    out.gam_span = st.gam_span;
    out.max_neg_slope = st.max_neg_slope;
    out.n_over_at_peak = st.n_over_at_peak;
    out.sig_act_at_peak = st.sig_act_at_peak;
    out.hist_gam = st.hist_gam;
    out.hist_sig = st.hist_sig;
    if (ref_gam_span > 0.0) out.sig_at_ref_span = interp_sig(st.hist_gam, st.hist_sig, ref_gam_span);
    if (ref_gam_pk_plus > 0.0) out.sig_at_ref_pk_plus = interp_sig(st.hist_gam, st.hist_sig, ref_gam_pk_plus);
    if (st.n_over_at_peak > 0 && nuc_orient >= 0) {
        out.frac_over_cross9_at_pk = (double)peak_n_over_cross9 / st.n_over_at_peak;
    }

    if (do_attrib && nuc_orient >= 0) {
        double g_start = st.gam_peak;
        double g_end = (st.gam_span > g_start) ? st.gam_span : (g_start + 0.01);
        std::vector<double> rsum(L, 0.0), csum(L, 0.0);
        double tot = 0.0, nuc9 = 0.0, cross9 = 0.0;
        for (const auto& e : evts) {
            if (e.gam >= g_start && e.gam <= g_end) {
                int y = e.idx / L, x = e.idx % L;
                tot += e.rel;
                rsum[y] += e.rel;
                csum[x] += e.rel;
                int dp = (nuc_orient == 0) ? per_dist(y, nuc_cy, L) : per_dist(x, nuc_cx, L);
                if (dp <= 4) nuc9 += e.rel;
                if (per_dist(y, nuc_cy, L) <= 4 || per_dist(x, nuc_cx, L) <= 4) cross9 += e.rel;
            }
        }
        int best_r = (int)(std::max_element(rsum.begin(), rsum.end()) - rsum.begin());
        int best_c = (int)(std::max_element(csum.begin(), csum.end()) - csum.begin());
        out.dom_orient = (rsum[best_r] >= csum[best_c]) ? 0 : 1;
        out.dom_line = (out.dom_orient == 0) ? best_r : best_c;
        if (tot > 1e-12) {
            double dom9 = 0.0;
            for (const auto& e : evts) {
                if (e.gam >= g_start && e.gam <= g_end) {
                    int coord = (out.dom_orient == 0) ? (e.idx / L) : (e.idx % L);
                    if (per_dist(coord, out.dom_line, L) <= 4) dom9 += e.rel;
                }
            }
            out.frac_pl_dom9_pk_sp = dom9 / tot;
            out.frac_pl_nuc9_pk_sp = nuc9 / tot;
            out.frac_pl_cross9_pk_sp = cross9 / tot;
        }
        int nuc_line_same = (nuc_orient == 0) ? nuc_cy : nuc_cx;
        if (out.dom_orient == nuc_orient && per_dist(out.dom_line, nuc_line_same, L) <= 4)
            out.band_hit_same_axis = 1;
        int nuc_line_match = (out.dom_orient == 0) ? nuc_cy : nuc_cx;
        if (per_dist(out.dom_line, nuc_line_match, L) <= 4)
            out.band_hit_either_axis = 1;
    }
    return out;
}

static void run_arrest_test(int L, double w0, double gdot, double dt, double gmax,
                            int nseeds, int seed0, int R_pad, bool thresh_dis,
                            const std::string& out_csv) {
    EshelbyKernel kern(L);
    FFT2D fft(L);
    const int N = L * L;
    const double p_yield = 1.0 - std::exp(-dt);
    const double inv_G00_abs = 1.0 / std::abs(kern.G00);
    const double dgam_step = gdot * dt;
    const int n_steps = (int)std::ceil(gmax / dgam_step);
    const int diag_every_active = std::max(1, (int)std::round(std::min(0.5, 0.002 / gdot) / dt));
    const int diag_every_elastic = std::max(1, (int)std::round(0.01 / dgam_step));
    const int nuc_check_every = std::max(1, (int)std::round(0.1 / dt)); // check every 0.1 tau_0 to catch exact l=10 crossing!

    std::ofstream fout;
    if (!out_csv.empty()) {
        fout.open(out_csv);
        fout << "L,w0,gdot,dt,seed,R_pad,nuc_ext,patch_sites,patch_frac,"
             << "gam_nuc10,dsig_nuc10,n_over_nuc10,nuc_before_pk,"
             << "ctrl_pk_sig,ctrl_g_pk,ctrl_g_sp,ctrl_max_nsl,ctrl_C1D_sp,ctrl_n_over_pk,ctrl_sig_act_pk,"
             << "ctrl_f_dom9,ctrl_f_nuc9,ctrl_f_cross9,ctrl_f_over_c9_pk,hit_same,hit_either,"
             << "nuc_pk_sig,nuc_g_pk,nuc_g_sp,nuc_sig_at_ctrl_sp,nuc_sig_at_ctrl_pkp,"
             << "rnd_pk_sig,rnd_g_pk,rnd_g_sp,rnd_sig_at_ctrl_sp,rnd_sig_at_ctrl_pkp,"
             << "ctrl_sig_at_ctrl_sp,ctrl_sig_at_ctrl_pkp,"
             << "ctrl_drop_own008,ctrl_drop_own020,"
             << "nuc_max_nsl,nuc_C1D_sp,nuc_drop_own008,nuc_drop_own020,nuc_f_dom9,nuc_f_cross9,nuc_hit_either,"
             << "rnd_max_nsl,rnd_C1D_sp,rnd_drop_own008,rnd_drop_own020\n";
    }

    for (int s = 0; s < nseeds; ++s) {
        int seed = seed0 + s;
        EPMState st;
        st.rng.seed((uint64_t)seed * 6364136223846793005ULL + 1442695040888963407ULL);
        init_state(st.sig, st.sig_c, L, w0, kern, fft, st.rng, true, thresh_dis);
        st.eps_p_cum.assign(N, 0.0);
        st.yielded_ever.assign(N, 0);

        double min_gap = 1e9;
        for (int i = 0; i < N; ++i) min_gap = std::min(min_gap, st.sig_c[i] - st.sig[i]);
        int skip = std::max(0, (int)std::floor(min_gap / dgam_step) - 2);
        if (skip > 0) {
            double dg = skip * dgam_step;
            for (int i = 0; i < N; ++i) st.sig[i] += dg;
            st.step = skip;
            double sm = 0.0; for (double v : st.sig) sm += v; sm /= N;
            st.hist_gam.push_back(0.0); st.hist_sig.push_back(0.0);
            st.hist_gam.push_back(dg); st.hist_sig.push_back(sm);
            st.peak_sig = sm; st.gam_peak = dg;
        }

        std::uniform_real_distribution<double> u01(0.0, 1.0);
        std::vector<double> deps(N, 0.0), dsig_prop(N, 0.0);
        std::vector<std::complex<double>> F_eps;
        std::vector<int> fired_idx; fired_idx.reserve(1024);
        std::vector<double> fired_deps; fired_deps.reserve(1024);

        ClusterDetail nuc_cd;
        bool found_nuc = false;

        for (int step = st.step + 1; step <= n_steps; ++step) {
            st.step = step;
            double gam = step * dgam_step;
            for (int i = 0; i < N; ++i) st.sig[i] += dgam_step;

            fired_idx.clear(); fired_deps.clear();
            for (int i = 0; i < N; ++i) {
                if (std::abs(st.sig[i]) > st.sig_c[i]) {
                    if (u01(st.rng) < p_yield) {
                        double de = st.sig[i] * inv_G00_abs;
                        fired_idx.push_back(i);
                        fired_deps.push_back(de);
                        st.eps_p_cum[i] += std::abs(de);
                        st.yielded_ever[i] = 1;
                        if (thresh_dis) st.sig_c[i] = 1.0;
                    }
                }
            }
            int n_fired = (int)fired_idx.size();
            if (n_fired > 0) {
                st.has_yielded = true;
                std::fill(deps.begin(), deps.end(), 0.0);
                for (int k = 0; k < n_fired; ++k) deps[fired_idx[k]] = fired_deps[k];
                fft.forward(deps, F_eps);
                for (int i = 0; i < N; ++i) F_eps[i] *= kern.G_hat[i];
                fft.inverse(F_eps, dsig_prop);
                for (int i = 0; i < N; ++i) st.sig[i] += dsig_prop[i];
            }

            int de_now = st.has_yielded ? diag_every_active : diag_every_elastic;
            bool do_diag = (step % de_now == 0 || step == n_steps);
            bool do_nuc_chk = st.has_yielded && n_fired > 0 && (step % nuc_check_every == 0 || do_diag);

            if (do_diag) {
                double sig_mean = 0.0;
                int n_over = 0; double sum_over_sig = 0.0;
                for (int i = 0; i < N; ++i) {
                    sig_mean += st.sig[i];
                    if (std::abs(st.sig[i]) > st.sig_c[i]) { n_over++; sum_over_sig += std::abs(st.sig[i]); }
                }
                sig_mean /= N;
                st.hist_gam.push_back(gam); st.hist_sig.push_back(sig_mean);
                double dsig_dgam = 1.0;
                int nh = (int)st.hist_sig.size();
                if (nh >= 4) {
                    int jb = std::max(0, nh - 4);
                    dsig_dgam = (st.hist_sig.back() - st.hist_sig[jb]) / std::max(1e-12, st.hist_gam.back() - st.hist_gam[jb]);
                } else if (nh >= 2) {
                    dsig_dgam = (st.hist_sig.back() - st.hist_sig[nh - 2]) / std::max(1e-12, st.hist_gam.back() - st.hist_gam[nh - 2]);
                }
                if (sig_mean > st.peak_sig) {
                    st.peak_sig = sig_mean; st.gam_peak = gam;
                    st.n_over_at_peak = n_over;
                    st.sig_act_at_peak = (n_over > 0) ? (sum_over_sig / n_over) : 0.0;
                }
                if (gam > 0.05 && -dsig_dgam > st.max_neg_slope) {
                    st.max_neg_slope = -dsig_dgam; st.gam_drop = gam;
                }
            }

            if (do_nuc_chk) {
                ClusterDetail cd = measure_clusters_detail(st.yielded_ever, L);
                if (cd.max_extent >= 10) {
                    double sig_mean = 0.0; int n_over = 0;
                    for (int i = 0; i < N; ++i) {
                        sig_mean += st.sig[i];
                        if (std::abs(st.sig[i]) > st.sig_c[i]) n_over++;
                    }
                    sig_mean /= N;
                    double dsig_dgam = 1.0;
                    if (st.hist_sig.size() >= 2) {
                        int jb = std::max(0, (int)st.hist_sig.size() - 3);
                        dsig_dgam = (sig_mean - st.hist_sig[jb]) / std::max(1e-12, gam - st.hist_gam[jb]);
                    }
                    st.gam_nuc10 = gam;
                    st.dsig_at_nuc10 = dsig_dgam;
                    st.n_over_at_nuc10 = n_over;
                    nuc_cd = cd;
                    found_nuc = true;
                    break;
                }
            }
        }
        if (!found_nuc) continue;

        std::vector<uint8_t> patch(N, 0);
        const int Lm1 = L - 1;
        for (int idx : nuc_cd.best_sites) {
            int cx = idx % L, cy = idx / L;
            for (int dy = -R_pad; dy <= R_pad; ++dy) {
                int ny = (cy + dy + L) & Lm1;
                for (int dx = -R_pad; dx <= R_pad; ++dx) {
                    int nx = (cx + dx + L) & Lm1;
                    patch[ny * L + nx] = 1;
                }
            }
        }
        int patch_sites = 0; for (auto v : patch) patch_sites += v;

        // 1. Single pass for ctrl (gets gam_span, gam_peak, AND spatial attribution!)
        ContResult r_ctrl = continue_2d(st, L, gdot, dt, gmax, kern, fft, thresh_dis,
                                        -1.0, -1.0, nuc_cd.orient, nuc_cd.cx_mean, nuc_cd.cy_mean, true);
        double ref_sp = r_ctrl.gam_span;
        double ref_pkp = r_ctrl.gam_peak + 0.008;
        double ctrl_sig_sp = interp_sig(r_ctrl.hist_gam, r_ctrl.hist_sig, ref_sp);
        double ctrl_sig_pkp = interp_sig(r_ctrl.hist_gam, r_ctrl.hist_sig, ref_pkp);

        // 2. Nucleus-arrested counterfactual (also record delayed-band attribution)
        EPMState st_nuc = st;
        for (int i = 0; i < N; ++i) if (patch[i]) st_nuc.sig_c[i] = 1e9;
        ContResult r_nuc = continue_2d(st_nuc, L, gdot, dt, gmax, kern, fft, thresh_dis,
                                       ref_sp, ref_pkp, nuc_cd.orient, nuc_cd.cx_mean, nuc_cd.cy_mean, true);

        // 3. Matched-area random-patch control shifted by (L/2, L/2)
        EPMState st_rnd = st;
        int half = L / 2;
        for (int y = 0; y < L; ++y)
            for (int x = 0; x < L; ++x)
                if (patch[y * L + x]) st_rnd.sig_c[((y + half) & Lm1) * L + ((x + half) & Lm1)] = 1e9;
        ContResult r_rnd = continue_2d(st_rnd, L, gdot, dt, gmax, kern, fft, thresh_dis,
                                       ref_sp, ref_pkp, nuc_cd.orient, nuc_cd.cx_mean, nuc_cd.cy_mean, false);

        double ctrl_drop_own008 = r_ctrl.peak_sig - interp_sig(r_ctrl.hist_gam, r_ctrl.hist_sig, r_ctrl.gam_peak + 0.008);
        double ctrl_drop_own020 = r_ctrl.peak_sig - interp_sig(r_ctrl.hist_gam, r_ctrl.hist_sig, r_ctrl.gam_peak + 0.020);
        double nuc_drop_own008  = r_nuc.peak_sig  - interp_sig(r_nuc.hist_gam,  r_nuc.hist_sig,  r_nuc.gam_peak  + 0.008);
        double nuc_drop_own020  = r_nuc.peak_sig  - interp_sig(r_nuc.hist_gam,  r_nuc.hist_sig,  r_nuc.gam_peak  + 0.020);
        double rnd_drop_own008  = r_rnd.peak_sig  - interp_sig(r_rnd.hist_gam,  r_rnd.hist_sig,  r_rnd.gam_peak  + 0.008);
        double rnd_drop_own020  = r_rnd.peak_sig  - interp_sig(r_rnd.hist_gam,  r_rnd.hist_sig,  r_rnd.gam_peak  + 0.020);

        int nuc_before_pk = (st.gam_nuc10 < r_ctrl.gam_peak) ? 1 : 0;
        if (fout.is_open()) {
            fout << L << "," << w0 << "," << gdot << "," << dt << "," << seed << ","
                 << R_pad << "," << nuc_cd.max_extent << "," << patch_sites << ","
                 << std::setprecision(6) << (double)patch_sites / N << ","
                 << std::setprecision(7)
                 << st.gam_nuc10 << "," << st.dsig_at_nuc10 << "," << st.n_over_at_nuc10 << "," << nuc_before_pk << ","
                 << r_ctrl.peak_sig << "," << r_ctrl.gam_peak << "," << r_ctrl.gam_span << ","
                 << r_ctrl.max_neg_slope << "," << r_ctrl.C1D_at_span << "," << r_ctrl.n_over_at_peak << "," << r_ctrl.sig_act_at_peak << ","
                 << r_ctrl.frac_pl_dom9_pk_sp << "," << r_ctrl.frac_pl_nuc9_pk_sp << "," << r_ctrl.frac_pl_cross9_pk_sp << ","
                 << r_ctrl.frac_over_cross9_at_pk << "," << r_ctrl.band_hit_same_axis << "," << r_ctrl.band_hit_either_axis << ","
                 << r_nuc.peak_sig << "," << r_nuc.gam_peak << "," << r_nuc.gam_span << ","
                 << r_nuc.sig_at_ref_span << "," << r_nuc.sig_at_ref_pk_plus << ","
                 << r_rnd.peak_sig << "," << r_rnd.gam_peak << "," << r_rnd.gam_span << ","
                 << r_rnd.sig_at_ref_span << "," << r_rnd.sig_at_ref_pk_plus << ","
                 << ctrl_sig_sp << "," << ctrl_sig_pkp << ","
                 << ctrl_drop_own008 << "," << ctrl_drop_own020 << ","
                 << r_nuc.max_neg_slope << "," << r_nuc.C1D_at_span << ","
                 << nuc_drop_own008 << "," << nuc_drop_own020 << ","
                 << r_nuc.frac_pl_dom9_pk_sp << "," << r_nuc.frac_pl_cross9_pk_sp << "," << r_nuc.band_hit_either_axis << ","
                 << r_rnd.max_neg_slope << "," << r_rnd.C1D_at_span << ","
                 << rnd_drop_own008 << "," << rnd_drop_own020 << "\n";
        }
    }
}

static void run_seed_test(int L, double w0, double gdot, double dt, double gmax,
                          int nseeds, int seed0, double gam_seed, int k_seed,
                          const std::string& out_csv) {
    EshelbyKernel kern(L);
    FFT2D fft(L);
    const int N = L * L;
    const double inv_G00_abs = 1.0 / std::abs(kern.G00);
    const double dgam_step = gdot * dt;

    std::ofstream fout;
    if (!out_csv.empty()) {
        fout.open(out_csv);
        fout << "L,w0,gdot,seed,gam_seed,k_seed,"
             << "unp_pk_sig,unp_g_pk,unp_g_sp,"
             << "loc_pk_sig,loc_g_pk,loc_g_sp,loc_sig_after01,"
             << "sca_pk_sig,sca_g_pk,sca_g_sp,sca_sig_after01\n";
    }

    for (int s = 0; s < nseeds; ++s) {
        int seed = seed0 + s;
        EPMState st;
        st.rng.seed((uint64_t)seed * 6364136223846793005ULL + 1442695040888963407ULL);
        init_state(st.sig, st.sig_c, L, w0, kern, fft, st.rng, true, false);
        st.eps_p_cum.assign(N, 0.0);
        st.yielded_ever.assign(N, 0);

        int target_step = (int)std::round(gam_seed / dgam_step);
        double min_gap = 1e9;
        for (int i = 0; i < N; ++i) min_gap = std::min(min_gap, st.sig_c[i] - st.sig[i]);
        int skip = std::min(target_step, std::max(0, (int)std::floor(min_gap / dgam_step) - 2));
        if (skip > 0) {
            double dg = skip * dgam_step;
            for (int i = 0; i < N; ++i) st.sig[i] += dg;
            st.step = skip;
        }
        const double p_yield = 1.0 - std::exp(-dt);
        std::uniform_real_distribution<double> u01(0.0, 1.0);
        std::vector<double> deps(N, 0.0), dsig_prop(N, 0.0);
        std::vector<std::complex<double>> F_eps;
        std::vector<int> fired_idx; std::vector<double> fired_deps;
        for (int step = st.step + 1; step <= target_step; ++step) {
            st.step = step;
            for (int i = 0; i < N; ++i) st.sig[i] += dgam_step;
            fired_idx.clear(); fired_deps.clear();
            for (int i = 0; i < N; ++i) {
                if (std::abs(st.sig[i]) > st.sig_c[i] && u01(st.rng) < p_yield) {
                    double de = st.sig[i] * inv_G00_abs;
                    fired_idx.push_back(i); fired_deps.push_back(de);
                    st.eps_p_cum[i] += std::abs(de); st.yielded_ever[i] = 1;
                }
            }
            if (!fired_idx.empty()) {
                st.has_yielded = true;
                std::fill(deps.begin(), deps.end(), 0.0);
                for (size_t k = 0; k < fired_idx.size(); ++k) deps[fired_idx[k]] = fired_deps[k];
                fft.forward(deps, F_eps);
                for (int i = 0; i < N; ++i) F_eps[i] *= kern.G_hat[i];
                fft.inverse(F_eps, dsig_prop);
                for (int i = 0; i < N; ++i) st.sig[i] += dsig_prop[i];
            }
        }
        double sm = 0.0; for (double v : st.sig) sm += v; sm /= N;
        st.hist_gam = {0.0, target_step * dgam_step};
        st.hist_sig = {0.0, sm};
        st.peak_sig = sm; st.gam_peak = target_step * dgam_step;

        auto apply_seed = [&](EPMState s_in, const std::vector<int>& sites) {
            std::fill(deps.begin(), deps.end(), 0.0);
            for (int idx : sites) {
                double de = s_in.sig[idx] * inv_G00_abs;
                deps[idx] = de;
                s_in.eps_p_cum[idx] += std::abs(de);
                s_in.yielded_ever[idx] = 1;
            }
            s_in.has_yielded = true;
            fft.forward(deps, F_eps);
            for (int i = 0; i < N; ++i) F_eps[i] *= kern.G_hat[i];
            fft.inverse(F_eps, dsig_prop);
            for (int i = 0; i < N; ++i) s_in.sig[i] += dsig_prop[i];
            return s_in;
        };

        ContResult r_unp = continue_2d(st, L, gdot, dt, gmax, kern, fft, false, -1.0, -1.0, -1, -1, -1, false);

        std::vector<int> loc_sites(k_seed);
        int cy = L / 2, cx0 = L / 2 - k_seed / 2;
        for (int k = 0; k < k_seed; ++k) loc_sites[k] = cy * L + ((cx0 + k + L) % L);
        EPMState st_loc = apply_seed(st, loc_sites);
        ContResult r_loc = continue_2d(st_loc, L, gdot, dt, gmax, kern, fft, false,
                                       gam_seed + 0.01, -1.0, 0, L / 2, cy, false);

        std::mt19937_64 rpick(99991ULL + seed);
        std::uniform_int_distribution<int> pick_i(0, N - 1);
        std::vector<int> sca_sites;
        std::vector<uint8_t> used(N, 0);
        while ((int)sca_sites.size() < k_seed) {
            int idx = pick_i(rpick);
            if (!used[idx]) { used[idx] = 1; sca_sites.push_back(idx); }
        }
        EPMState st_sca = apply_seed(st, sca_sites);
        ContResult r_sca = continue_2d(st_sca, L, gdot, dt, gmax, kern, fft, false,
                                       gam_seed + 0.01, -1.0, -1, -1, -1, false);

        if (fout.is_open()) {
            fout << L << "," << w0 << "," << gdot << "," << seed << "," << gam_seed << "," << k_seed << ","
                 << std::setprecision(7)
                 << r_unp.peak_sig << "," << r_unp.gam_peak << "," << r_unp.gam_span << ","
                 << r_loc.peak_sig << "," << r_loc.gam_peak << "," << r_loc.gam_span << "," << r_loc.sig_at_ref_span << ","
                 << r_sca.peak_sig << "," << r_sca.gam_peak << "," << r_sca.gam_span << "," << r_sca.sig_at_ref_span << "\n";
        }
    }
}

static void run_multiarrest_test(int L, double w0, double gdot, double dt, double gmax,
                                 int nseeds, int seed0, int R_pad, int K_max,
                                 const std::string& out_csv) {
    EshelbyKernel kern(L);
    FFT2D fft(L);
    const int N = L * L;
    const int Lm1 = L - 1;
    const double p_yield = 1.0 - std::exp(-dt);
    const double inv_G00_abs = 1.0 / std::abs(kern.G00);
    const double dgam_step = gdot * dt;
    const int n_steps = (int)std::ceil(gmax / dgam_step);
    const int diag_every_active = std::max(1, (int)std::round(std::min(0.5, 0.002 / gdot) / dt));
    const int diag_every_elastic = std::max(1, (int)std::round(0.01 / dgam_step));
    const int nuc_check_every = std::max(1, (int)std::round(0.1 / dt));

    std::ofstream fout;
    if (!out_csv.empty()) {
        fout.open(out_csv);
        fout << "L,w0,gdot,seed,R_pad,K_arrest,gam_last_arr,patch_frac,rnd_patch_frac,"
             << "nuc_pk_sig,nuc_g_pk,nuc_g_sp,nuc_max_nsl,nuc_C1D_sp,nuc_drop_own008,nuc_drop_own020,"
             << "rnd_pk_sig,rnd_g_pk,rnd_g_sp,rnd_max_nsl,rnd_C1D_sp,rnd_drop_own008,rnd_drop_own020\n";
    }

    for (int s = 0; s < nseeds; ++s) {
        int seed = seed0 + s;
        EPMState st;
        st.rng.seed((uint64_t)seed * 6364136223846793005ULL + 1442695040888963407ULL);
        init_state(st.sig, st.sig_c, L, w0, kern, fft, st.rng, true, false);
        st.eps_p_cum.assign(N, 0.0);
        st.yielded_ever.assign(N, 0);

        double min_gap = 1e9;
        for (int i = 0; i < N; ++i) min_gap = std::min(min_gap, st.sig_c[i] - st.sig[i]);
        int skip = std::max(0, (int)std::floor(min_gap / dgam_step) - 2);
        if (skip > 0) {
            double dg = skip * dgam_step;
            for (int i = 0; i < N; ++i) st.sig[i] += dg;
            st.step = skip;
            double sm = 0.0; for (double v : st.sig) sm += v; sm /= N;
            st.hist_gam.push_back(0.0); st.hist_sig.push_back(0.0);
            st.hist_gam.push_back(dg); st.hist_sig.push_back(sm);
            st.peak_sig = sm; st.gam_peak = dg;
        }

        std::uniform_real_distribution<double> u01(0.0, 1.0);
        std::vector<double> deps(N, 0.0), dsig_prop(N, 0.0);
        std::vector<std::complex<double>> F_eps;
        std::vector<int> fired_idx; fired_idx.reserve(1024);
        std::vector<double> fired_deps; fired_deps.reserve(1024);

        std::vector<uint8_t> arrested(N, 0), rnd_mask(N, 0), unarr_y(N, 0);
        EPMState st_k0;
        bool saved_k0 = false;
        int k_done = 0;

        auto emit_branch = [&](int K_val, double gam_arr, const EPMState& st_now) {
            int p_cnt = 0, r_cnt = 0;
            for (int i = 0; i < N; ++i) { p_cnt += arrested[i]; r_cnt += rnd_mask[i]; }
            ContResult rn = continue_2d(st_now, L, gdot, dt, gmax, kern, fft, false, -1.0, -1.0, -1, -1, -1, false);
            double nd008 = rn.peak_sig - interp_sig(rn.hist_gam, rn.hist_sig, rn.gam_peak + 0.008);
            double nd020 = rn.peak_sig - interp_sig(rn.hist_gam, rn.hist_sig, rn.gam_peak + 0.020);
            ContResult rr = rn;
            double rd008 = nd008, rd020 = nd020;
            if (K_val > 0) {
                EPMState st_r = st_k0;
                for (int i = 0; i < N; ++i) if (rnd_mask[i]) st_r.sig_c[i] = 1e9;
                rr = continue_2d(st_r, L, gdot, dt, gmax, kern, fft, false, -1.0, -1.0, -1, -1, -1, false);
                rd008 = rr.peak_sig - interp_sig(rr.hist_gam, rr.hist_sig, rr.gam_peak + 0.008);
                rd020 = rr.peak_sig - interp_sig(rr.hist_gam, rr.hist_sig, rr.gam_peak + 0.020);
            }
            if (fout.is_open()) {
                fout << L << "," << w0 << "," << gdot << "," << seed << "," << R_pad << ","
                     << K_val << "," << std::setprecision(7) << gam_arr << ","
                     << std::setprecision(6) << (double)p_cnt / N << "," << (double)r_cnt / N << ","
                     << std::setprecision(7)
                     << rn.peak_sig << "," << rn.gam_peak << "," << rn.gam_span << ","
                     << rn.max_neg_slope << "," << rn.C1D_at_span << "," << nd008 << "," << nd020 << ","
                     << rr.peak_sig << "," << rr.gam_peak << "," << rr.gam_span << ","
                     << rr.max_neg_slope << "," << rr.C1D_at_span << "," << rd008 << "," << rd020 << "\n";
            }
        };

        for (int step = st.step + 1; step <= n_steps && k_done < K_max; ++step) {
            st.step = step;
            double gam = step * dgam_step;
            for (int i = 0; i < N; ++i) st.sig[i] += dgam_step;

            fired_idx.clear(); fired_deps.clear();
            for (int i = 0; i < N; ++i) {
                if (std::abs(st.sig[i]) > st.sig_c[i] && u01(st.rng) < p_yield) {
                    double de = st.sig[i] * inv_G00_abs;
                    fired_idx.push_back(i); fired_deps.push_back(de);
                    st.eps_p_cum[i] += std::abs(de);
                    st.yielded_ever[i] = 1;
                }
            }
            int n_fired = (int)fired_idx.size();
            if (n_fired > 0) {
                st.has_yielded = true;
                std::fill(deps.begin(), deps.end(), 0.0);
                for (int k = 0; k < n_fired; ++k) deps[fired_idx[k]] = fired_deps[k];
                fft.forward(deps, F_eps);
                for (int i = 0; i < N; ++i) F_eps[i] *= kern.G_hat[i];
                fft.inverse(F_eps, dsig_prop);
                for (int i = 0; i < N; ++i) st.sig[i] += dsig_prop[i];
            }

            int de_now = st.has_yielded ? diag_every_active : diag_every_elastic;
            bool do_diag = (step % de_now == 0 || step == n_steps);
            bool do_nuc_chk = st.has_yielded && n_fired > 0 && (step % nuc_check_every == 0 || do_diag);

            if (do_diag) {
                double sig_mean = 0.0;
                for (int i = 0; i < N; ++i) sig_mean += st.sig[i];
                sig_mean /= N;
                st.hist_gam.push_back(gam); st.hist_sig.push_back(sig_mean);
                double dsig_dgam = 1.0;
                int nh = (int)st.hist_sig.size();
                if (nh >= 4) {
                    int jb = std::max(0, nh - 4);
                    dsig_dgam = (st.hist_sig.back() - st.hist_sig[jb]) / std::max(1e-12, st.hist_gam.back() - st.hist_gam[jb]);
                }
                if (sig_mean > st.peak_sig) { st.peak_sig = sig_mean; st.gam_peak = gam; }
                if (gam > 0.05 && -dsig_dgam > st.max_neg_slope) { st.max_neg_slope = -dsig_dgam; st.gam_drop = gam; }
            }

            if (do_nuc_chk) {
                // Keep arresting any un-arrested clusters with extent >= 10 formed at this step
                while (k_done < K_max) {
                    for (int i = 0; i < N; ++i) unarr_y[i] = (st.yielded_ever[i] && !arrested[i]) ? 1 : 0;
                    ClusterDetail cd = measure_clusters_detail(unarr_y, L);
                    if (cd.max_extent < 10) break;
                    if (!saved_k0) {
                        st_k0 = st;
                        saved_k0 = true;
                        emit_branch(0, gam, st_k0);
                    }
                    k_done++;
                    int sh_x = (L / 2 + 37 * (k_done - 1)) & Lm1;
                    int sh_y = (L / 2 + 73 * (k_done - 1)) & Lm1;
                    for (int idx : cd.best_sites) {
                        int cx = idx % L, cy = idx / L;
                        for (int dy = -R_pad; dy <= R_pad; ++dy) {
                            int ny = (cy + dy + L) & Lm1;
                            int ry = (ny + sh_y) & Lm1;
                            for (int dx = -R_pad; dx <= R_pad; ++dx) {
                                int nx = (cx + dx + L) & Lm1;
                                int rx = (nx + sh_x) & Lm1;
                                arrested[ny * L + nx] = 1;
                                st.sig_c[ny * L + nx] = 1e9;
                                rnd_mask[ry * L + rx] = 1;
                            }
                        }
                    }
                    if (k_done == 1 || k_done == 2 || k_done == 4 || k_done == 8 || k_done == K_max) {
                        emit_branch(k_done, gam, st);
                    }
                }
            }
        }
    }
}

static void run_window_test(int L, double w0, double gdot, double dt, double gmax,
                            int nseeds, int seed0, const std::string& out_csv) {
    EshelbyKernel kern(L);
    FFT2D fft(L);
    const int N = L * L;
    const double p_yield = 1.0 - std::exp(-dt);
    const double inv_G00_abs = 1.0 / std::abs(kern.G00);
    const double dgam_step = gdot * dt;
    const int n_steps = (int)std::ceil(gmax / dgam_step);
    const int diag_every_active = std::max(1, (int)std::round(std::min(0.5, 0.002 / gdot) / dt));
    const int diag_every_elastic = std::max(1, (int)std::round(0.01 / dgam_step));
    const int win1_steps = std::max(1, (int)std::round(1.0 / dt));

    std::ofstream fout;
    if (!out_csv.empty()) {
        fout.open(out_csv);
        fout << "L,w0,gdot,seed,peak_sig,gam_pk,gam_n10,gam_act1_10,gam_sp,"
             << "nuc_cum_before_pk,nuc_act1_before_pk,"
             << "f_cum_at_n10,l_act1_at_n10,n_win1_at_n10,n_over_at_n10,"
             << "f_cum_at_pk,l_cum_at_pk,l_act1_at_pk,n_win1_at_pk,n_over_at_pk\n";
    }

    for (int s = 0; s < nseeds; ++s) {
        int seed = seed0 + s;
        std::mt19937_64 rng((uint64_t)seed * 6364136223846793005ULL + 1442695040888963407ULL);
        std::vector<double> sig, sig_c;
        init_state(sig, sig_c, L, w0, kern, fft, rng, true, false);
        std::vector<uint8_t> yielded_ever(N, 0), win1_mask(N, 0);
        std::vector<int> last_y(N, -10000000);

        double min_gap = 1e9;
        for (int i = 0; i < N; ++i) min_gap = std::min(min_gap, sig_c[i] - sig[i]);
        int step0 = std::max(0, (int)std::floor(min_gap / dgam_step) - 2);
        double peak_sig = -1e9, gam_pk = 0.0;
        if (step0 > 0) {
            double dg = step0 * dgam_step;
            for (int i = 0; i < N; ++i) sig[i] += dg;
            double sm = 0.0; for (double v : sig) sm += v; sm /= N;
            peak_sig = sm; gam_pk = dg;
        }

        double gam_n10 = -1.0, gam_act1_10 = -1.0, gam_sp = -1.0;
        double f_cum_n10 = 0.0, f_cum_pk = 0.0;
        int l_act1_n10 = 0, n_win1_n10 = 0, n_over_n10 = 0;
        int l_cum_pk = 0, l_act1_pk = 0, n_win1_pk = 0, n_over_pk = 0;
        bool has_y = false;

        std::uniform_real_distribution<double> u01(0.0, 1.0);
        std::vector<double> deps(N, 0.0), dsig_prop(N, 0.0);
        std::vector<std::complex<double>> F_eps;
        std::vector<int> fired_idx; fired_idx.reserve(1024);
        std::vector<double> fired_deps; fired_deps.reserve(1024);

        for (int step = step0 + 1; step <= n_steps; ++step) {
            double gam = step * dgam_step;
            for (int i = 0; i < N; ++i) sig[i] += dgam_step;
            fired_idx.clear(); fired_deps.clear();
            for (int i = 0; i < N; ++i) {
                if (std::abs(sig[i]) > sig_c[i] && u01(rng) < p_yield) {
                    double de = sig[i] * inv_G00_abs;
                    fired_idx.push_back(i); fired_deps.push_back(de);
                    yielded_ever[i] = 1;
                    last_y[i] = step;
                }
            }
            int n_fired = (int)fired_idx.size();
            if (n_fired > 0) {
                has_y = true;
                std::fill(deps.begin(), deps.end(), 0.0);
                for (int k = 0; k < n_fired; ++k) deps[fired_idx[k]] = fired_deps[k];
                fft.forward(deps, F_eps);
                for (int i = 0; i < N; ++i) F_eps[i] *= kern.G_hat[i];
                fft.inverse(F_eps, dsig_prop);
                for (int i = 0; i < N; ++i) sig[i] += dsig_prop[i];
            }

            int de_now = has_y ? diag_every_active : diag_every_elastic;
            if (step % de_now == 0 || step == n_steps) {
                double sig_mean = 0.0;
                int n_over = 0, n_win1 = 0;
                for (int i = 0; i < N; ++i) {
                    sig_mean += sig[i];
                    if (std::abs(sig[i]) > sig_c[i]) n_over++;
                    uint8_t w1 = (step - last_y[i] <= win1_steps) ? 1 : 0;
                    win1_mask[i] = w1;
                    n_win1 += w1;
                }
                sig_mean /= N;
                ClusterDetail cd_cum = measure_clusters_detail(yielded_ever, L);
                ClusterDetail cd_w1  = measure_clusters_detail(win1_mask, L);

                if (gam_n10 < 0.0 && cd_cum.max_extent >= 10) {
                    gam_n10 = gam;
                    f_cum_n10 = (double)cd_cum.n_active_sites / N;
                    l_act1_n10 = cd_w1.max_extent;
                    n_win1_n10 = n_win1;
                    n_over_n10 = n_over;
                }
                if (gam_act1_10 < 0.0 && cd_w1.max_extent >= 10) {
                    gam_act1_10 = gam;
                }
                if (gam_sp < 0.0 && cd_cum.spans) {
                    gam_sp = gam;
                }
                if (sig_mean > peak_sig) {
                    peak_sig = sig_mean;
                    gam_pk = gam;
                    f_cum_pk = (double)cd_cum.n_active_sites / N;
                    l_cum_pk = cd_cum.max_extent;
                    l_act1_pk = cd_w1.max_extent;
                    n_win1_pk = n_win1;
                    n_over_pk = n_over;
                }
                if (gam_sp > 0.0 && gam > std::max(gam_sp, gam_pk) + 0.02 && sig_mean < peak_sig - 0.015) {
                    break;
                }
            }
        }
        int c_bef = (gam_n10 > 0.0 && gam_n10 < gam_pk) ? 1 : 0;
        int a_bef = (gam_act1_10 > 0.0 && gam_act1_10 < gam_pk) ? 1 : 0;
        if (fout.is_open()) {
            fout << L << "," << w0 << "," << gdot << "," << seed << "," << std::setprecision(7)
                 << peak_sig << "," << gam_pk << "," << gam_n10 << "," << gam_act1_10 << "," << gam_sp << ","
                 << c_bef << "," << a_bef << ","
                 << std::setprecision(6) << f_cum_n10 << "," << l_act1_n10 << "," << n_win1_n10 << "," << n_over_n10 << ","
                 << f_cum_pk << "," << l_cum_pk << "," << l_act1_pk << "," << n_win1_pk << "," << n_over_pk << "\n";
        }
    }
}

int main(int argc, char** argv) {
    std::string test = "arrest", out_csv = "";
    int L = 256, nseeds = 8, seed0 = 1, R_pad = 6, k_seed = 10, K_max = 8;
    double w0 = 0.05, gdot = 1e-3, dt = 0.05, gmax = 1.25, gam_seed = 0.75;
    bool thresh_dis = false;

    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        auto get_val = [&](const std::string& key) -> std::string {
            if (arg.rfind(key + "=", 0) == 0) return arg.substr(key.size() + 1);
            return "";
        };
        std::string v;
        if (!(v = get_val("--test")).empty()) test = v;
        else if (!(v = get_val("--L")).empty()) L = std::stoi(v);
        else if (!(v = get_val("--w0")).empty()) w0 = std::stod(v);
        else if (!(v = get_val("--gdot")).empty()) gdot = std::stod(v);
        else if (!(v = get_val("--dt")).empty()) dt = std::stod(v);
        else if (!(v = get_val("--gmax")).empty()) gmax = std::stod(v);
        else if (!(v = get_val("--nseeds")).empty()) nseeds = std::stoi(v);
        else if (!(v = get_val("--seed0")).empty()) seed0 = std::stoi(v);
        else if (!(v = get_val("--Rpad")).empty()) R_pad = std::stoi(v);
        else if (!(v = get_val("--gam_seed")).empty()) gam_seed = std::stod(v);
        else if (!(v = get_val("--k_seed")).empty()) k_seed = std::stoi(v);
        else if (!(v = get_val("--K_max")).empty()) K_max = std::stoi(v);
        else if (!(v = get_val("--thresh")).empty()) thresh_dis = (std::stoi(v) != 0);
        else if (!(v = get_val("--out")).empty()) out_csv = v;
    }

    if (test == "arrest") {
        run_arrest_test(L, w0, gdot, dt, gmax, nseeds, seed0, R_pad, thresh_dis, out_csv);
    } else if (test == "seed") {
        run_seed_test(L, w0, gdot, dt, gmax, nseeds, seed0, gam_seed, k_seed, out_csv);
    } else if (test == "multiarrest") {
        run_multiarrest_test(L, w0, gdot, dt, gmax, nseeds, seed0, R_pad, K_max, out_csv);
    } else if (test == "window") {
        run_window_test(L, w0, gdot, dt, gmax, nseeds, seed0, out_csv);
    } else {
        std::cerr << "Unknown --test=" << test << "\n";
        return 1;
    }
    return 0;
}
