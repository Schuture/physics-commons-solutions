// Finite-rate 2D Eshelby Elastoplastic Model (EPM) v2 — Fast Twiddle FFT + Exact Causal Ablation
// Modes:
//   2D  : Full 2D periodic Eshelby force-balanced EPM
//   1D  : 1D-streamline force-balanced EPM (q_x=0 projection; Barlow-Cochran-Fielding limit)
//   MF  : Spatially-shuffled Eshelby Mean-Field EPM (Pollard-Fielding MF: exact kicks, zero spatial corr.)
//   MF0 : Uniform Mean-Field EPM (D=0, zero Eshelby noise; exact finite-N counterpart of BCF homogeneous PDE)
//   PDE : High-order deterministic homogeneous PDE (MUSCL/RK2) + exact linearized 1D-banding growth rate
//
// Units: mu = 1, sigma_c = 1, tau_0 = 1.
// Compile: g++ -O3 -march=native -std=c++17 epm_sim.cpp -o epm_sim -lm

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

// Fast precomputed-twiddle radix-2 2D FFT
struct FFT2D {
    int L, logL;
    std::vector<int> bitrev;
    std::vector<std::complex<double>> tw_fwd, tw_inv; // indexed by [len/2 + j]
    std::vector<std::complex<double>> buf;
    std::vector<std::complex<double>> row;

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
    std::vector<double> G_hat;
    std::vector<double> G_real;
    double G00;
    double sum_G_off_sq;
    double alpha_HL;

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
        double sum_sq = 0.0;
        for (int i = 1; i < L * L; ++i) sum_sq += G_real[i] * G_real[i];
        sum_G_off_sq = sum_sq;
        alpha_HL = sum_G_off_sq / (2.0 * G00 * G00);
    }
};

struct ClusterStats {
    int max_size = 0;
    int max_extent = 0;
    double max_aniso = 1.0;
    bool spans = false;
    int n_active_sites = 0;
};

static ClusterStats measure_clusters(const std::vector<uint8_t>& mask, int L) {
    ClusterStats cs;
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
                    int nx = (cx + dx[d]) & Lm1;
                    int ny = (cy + dy[d]) & Lm1;
                    int nidx = ny * L + nx;
                    if (mask[nidx] && !vis[nidx]) {
                        vis[nidx] = 1;
                        qx.push_back(nx); qy.push_back(ny);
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
            if (ext > cs.max_extent) { cs.max_extent = ext; cs.max_aniso = (double)ext / wid; }
            if (ext >= (int)std::ceil(0.85 * L)) cs.spans = true;
        }
    }
    return cs;
}

struct SpectralStats {
    double P_1D = 0.0, P_loc = 0.0, C_1D = 0.0, B_1D = 0.0, IPR = 0.0;
};

static SpectralStats measure_spectral(const std::vector<double>& field, int L, FFT2D& fft) {
    SpectralStats ss;
    int N = L * L;
    double sum_abs = 0.0, sum_sq = 0.0;
    std::vector<double> rmean(L, 0.0), cmean(L, 0.0);
    double gmean = 0.0;
    for (int y = 0; y < L; ++y) {
        const double* rp = &field[y * L];
        double rs = 0.0;
        for (int x = 0; x < L; ++x) {
            double v = rp[x];
            double av = std::abs(v);
            sum_abs += av; sum_sq += av * av;
            rs += v; cmean[x] += v;
        }
        rmean[y] = rs; gmean += rs;
    }
    if (sum_abs > 1e-15) ss.IPR = (double)N * sum_sq / (sum_abs * sum_abs);
    gmean /= N;
    double rvar = 0.0, cvar = 0.0;
    for (int i = 0; i < L; ++i) {
        double dr = rmean[i] / L - gmean, dc = cmean[i] / L - gmean;
        rvar += dr * dr; cvar += dc * dc;
    }
    ss.B_1D = std::sqrt(std::max(rvar, cvar) / L);

    std::vector<std::complex<double>> F;
    fft.forward(field, F);
    double norm = 1.0 / ((double)N * (double)N);
    double p1d = 0.0, ploc = 0.0;
    for (int ky = 0; ky < L; ++ky) {
        for (int kx = 0; kx < L; ++kx) {
            if (kx == 0 && ky == 0) continue;
            double pw = std::norm(F[ky * L + kx]) * norm;
            if (kx == 0 || ky == 0) p1d += pw;
            else ploc += pw;
        }
    }
    ss.P_1D = p1d; ss.P_loc = ploc;
    ss.C_1D = (p1d + ploc > 1e-30) ? (p1d / (p1d + ploc)) : 0.0;
    return ss;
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
        // Quenched initial threshold disorder: sig(0)=0 (trivially force balanced!), sig_c ~ N(1, w0^2) >= 0.1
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

    double var = 0.0;
    for (double v : sig) var += v * v;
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

// High-order MUSCL (Van Leer limiter) advection flux for zero artificial broadening of narrow Gaussians!
static inline double minmod_vanleer(double a, double b) {
    if (a * b <= 0.0) return 0.0;
    return 2.0 * a * b / (a + b);
}

static void run_pde_mode(double w0, double gdot, double dt_pde, double gmax,
                         double G00_abs, double alpha_D, const std::string& out_traj,
                         const std::string& dump_snapshots_prefix) {
    const double smin = -1.6, smax = 2.0;
    const int Ns = 1440; // ds = 0.0025
    const double ds = (smax - smin) / Ns;
    const int i0 = (int)std::round((0.0 - smin) / ds);

    std::vector<double> s(Ns + 1), r(Ns + 1);
    for (int i = 0; i <= Ns; ++i) {
        s[i] = smin + i * ds;
        double a = std::abs(s[i]);
        if (a > 1.0 + 0.5 * ds) r[i] = 1.0;
        else if (a < 1.0 - 0.5 * ds) r[i] = 0.0;
        else r[i] = (a - (1.0 - 0.5 * ds)) / ds;
    }

    std::vector<double> P(Ns + 1, 0.0);
    double normP = 0.0;
    for (int i = 0; i <= Ns; ++i) {
        if (std::abs(s[i]) < 0.99) {
            P[i] = std::exp(-0.5 * (s[i] / w0) * (s[i] / w0));
            normP += P[i] * ds;
        }
    }
    for (double& v : P) v /= normP;

    const double c_drift = (1.0 - G00_abs) / G00_abs;
    const double inv_G00 = 1.0 / G00_abs;

    auto compute_moments = [&](const std::vector<double>& u, double& sig, double& Y, double& J, double& K) {
        sig = Y = J = K = 0.0;
        for (int i = 0; i <= Ns; ++i) {
            double uds = u[i] * ds;
            sig += s[i] * uds;
            double ru = r[i] * uds;
            Y += ru; J += s[i] * ru; K += s[i] * s[i] * ru;
        }
    };

    auto rhs_P = [&](const std::vector<double>& u, std::vector<double>& du) {
        double sig, Y, J, K;
        compute_moments(u, sig, Y, J, K);
        double v0 = gdot - c_drift * J;
        double D0 = alpha_D * K;
        du.assign(Ns + 1, 0.0);
        // MUSCL 2nd-order finite-volume flux F_{i+1/2} = v0 * u_{i+1/2} - D0 * (u_{i+1} - u_i)/ds
        std::vector<double> F(Ns, 0.0);
        for (int i = 1; i < Ns - 1; ++i) {
            double uface;
            if (v0 >= 0.0) {
                double sl = minmod_vanleer(u[i] - u[i - 1], u[i + 1] - u[i]);
                uface = u[i] + 0.5 * sl;
            } else {
                double sl = minmod_vanleer(u[i + 1] - u[i], u[i + 2] - u[i + 1]);
                uface = u[i + 1] - 0.5 * sl;
            }
            F[i] = v0 * uface - D0 * (u[i + 1] - u[i]) / ds;
        }
        for (int i = 2; i < Ns - 1; ++i) {
            du[i] = -(F[i] - F[i - 1]) / ds - r[i] * u[i];
        }
        du[i0] += Y / ds;
    };

    // Exact linearized 1D-banding operator L0(t) applied to perturbation w (zero mass, zero first moment)
    // Uses 2nd-order central/upwind for w and exact frozen base state P0
    auto apply_L0 = [&](const std::vector<double>& P0, double v0, double D0,
                        const std::vector<double>& w, std::vector<double>& Lw) {
        Lw.assign(Ns + 1, 0.0);
        double dY = 0.0, dJ = 0.0, dK = 0.0;
        for (int i = 0; i <= Ns; ++i) {
            double rw = r[i] * w[i] * ds;
            dY += rw; dJ += s[i] * rw; dK += s[i] * s[i] * rw;
        }
        double dv = dJ;
        double dD = alpha_D * dK;
        for (int i = 2; i < Ns - 1; ++i) {
            // 2nd-order upwind for advection of w
            double dwds = (v0 >= 0.0)
                ? (3.0 * w[i] - 4.0 * w[i - 1] + w[i - 2]) / (2.0 * ds)
                : (-3.0 * w[i] + 4.0 * w[i + 1] - w[i + 2]) / (2.0 * ds);
            double dP0ds = (P0[i + 1] - P0[i - 1]) / (2.0 * ds);
            double d2w = (w[i + 1] - 2.0 * w[i] + w[i - 1]) / (ds * ds);
            double d2P0 = (P0[i + 1] - 2.0 * P0[i] + P0[i - 1]) / (ds * ds);
            Lw[i] = -v0 * dwds + D0 * d2w - r[i] * w[i] - dv * dP0ds + dD * d2P0;
        }
        Lw[i0] += dY / ds;
    };

    // True dominant real growth rate of L0(t) via exponential propagator e^{T L0} power iteration!
    // Iterates w <- (I + h L0) w with small h and measures exact log(||w||) growth rate per unit time!
    std::vector<double> eigvec(Ns + 1, 0.0);
    {
        // Seed near s=1 (localized positive/negative dipole with zero mean & zero first moment)
        for (int i = 0; i <= Ns; ++i) {
            double x1 = (s[i] - 1.0) / 0.1;
            eigvec[i] = (x1 * x1 - 1.0) * std::exp(-0.5 * x1 * x1);
        }
        // Project zero mass & zero first moment via Gaussian basis
        double nrm = 0.0; for (double v : eigvec) nrm += v * v * ds; nrm = std::sqrt(nrm);
        for (double& v : eigvec) v /= nrm;
    }

    auto compute_exact_omega = [&](const std::vector<double>& P0, double v0, double D0) {
        std::vector<double> k1, k2, tmp(Ns + 1);
        double rate_cfl = 1.5 * std::abs(v0) / ds + 2.0 * D0 / (ds * ds) + 1.5;
        double h = std::min(0.02, 0.25 / std::max(1.0, rate_cfl));
        // Warmup + measure over total pseudo-time T_eval = 2.0 (tau_0 units)
        int n_warm = std::min(400, std::max(40, (int)(2.0 / h)));
        int n_meas = std::min(200, std::max(20, (int)(1.0 / h)));
        auto step_rk2 = [&](std::vector<double>& w) {
            apply_L0(P0, v0, D0, w, k1);
            for (int i = 0; i <= Ns; ++i) tmp[i] = w[i] + 0.5 * h * k1[i];
            apply_L0(P0, v0, D0, tmp, k2);
            double n2 = 0.0;
            for (int i = 0; i <= Ns; ++i) { w[i] += h * k2[i]; n2 += w[i] * w[i] * ds; }
            double nrm = std::sqrt(std::max(1e-300, n2));
            for (int i = 0; i <= Ns; ++i) w[i] /= nrm;
            return std::log(nrm);
        };
        for (int it = 0; it < n_warm; ++it) step_rk2(eigvec);
        double log_sum = 0.0;
        for (int it = 0; it < n_meas; ++it) log_sum += step_rk2(eigvec);
        return log_sum / (n_meas * h);
    };

    // Also track non-modal integrated linear perturbation dP(s,t)
    std::vector<double> dP(Ns + 1, 0.0);
    {
        double m0 = 0.0, m2 = 0.0;
        for (int i = 0; i <= Ns; ++i) { m0 += P[i] * ds; m2 += s[i] * s[i] * P[i] * ds; }
        for (int i = 0; i <= Ns; ++i) dP[i] = (s[i] * s[i] - m2 / m0) * P[i];
        double l2 = 0.0; for (double v : dP) l2 += v * v * ds; l2 = std::sqrt(l2);
        for (double& v : dP) v /= l2;
    }

    std::ofstream fout;
    if (!out_traj.empty()) {
        fout.open(out_traj);
        fout << "gamma,t,sigma,dsigma_dgamma,Y0,J0,v0,D0,P_at_1,omega_max,ln_A_lin\n";
    }

    double t = 0.0, ln_A = 0.0;
    double peak_sig = -1e9, peak_gam = 0.0, gam_lin_omega = -1.0, gam_lin_slope = -1.0;
    double max_neg_slope = 0.0, gam_drop = 0.0;
    double next_out = 0.0;
    const double out_dgam = 0.002;
    int i1 = (int)std::round((1.0 - smin) / ds);
    std::vector<double> k1, k2, tmp(Ns + 1), dk1, dk2, dtmp(Ns + 1);

    while (t * gdot <= gmax + 1e-12) {
        double gam = t * gdot;
        double sig, Y0, J0, K0;
        compute_moments(P, sig, Y0, J0, K0);
        double v0 = gdot - c_drift * J0;
        double D0 = alpha_D * K0;
        double dsig_dgam = (gdot - inv_G00 * J0) / gdot;

        if (sig > peak_sig) { peak_sig = sig; peak_gam = gam; }
        if (gam > 0.05 && dsig_dgam <= 0.0 && gam_lin_slope < 0.0) gam_lin_slope = gam;
        if (-dsig_dgam > max_neg_slope) { max_neg_slope = -dsig_dgam; gam_drop = gam; }

        if (gam >= next_out - 1e-12) {
            double omega = (Y0 > 1e-12) ? compute_exact_omega(P, v0, D0) : -1.0;
            if (gam > 0.05 && omega > 0.0 && gam_lin_omega < 0.0) gam_lin_omega = gam;
            if (fout.is_open()) {
                fout << std::setprecision(8) << gam << "," << t << "," << sig << "," << dsig_dgam << ","
                     << Y0 << "," << J0 << "," << v0 << "," << D0 << "," << P[i1] << ","
                     << omega << "," << ln_A << "\n";
            }
            next_out += out_dgam;
        }

        // Exact CFL-safe RK2 step
        double max_rate = 1.5 * std::abs(v0) / ds + 2.0 * D0 / (ds * ds) + 1.5;
        double h = std::min(dt_pde, 0.25 / std::max(1.0, max_rate));
        if (h < 1e-6) h = 1e-6;

        // RK2 for P
        rhs_P(P, k1);
        for (int i = 0; i <= Ns; ++i) tmp[i] = std::max(0.0, P[i] + 0.5 * h * k1[i]);
        rhs_P(tmp, k2);
        double m = 0.0;
        for (int i = 0; i <= Ns; ++i) {
            P[i] = std::max(0.0, P[i] + h * k2[i]);
            m += P[i] * ds;
        }
        for (int i = 0; i <= Ns; ++i) P[i] /= m;

        // RK2 for linearized dP
        apply_L0(P, v0, D0, dP, dk1);
        for (int i = 0; i <= Ns; ++i) dtmp[i] = dP[i] + 0.5 * h * dk1[i];
        apply_L0(P, v0, D0, dtmp, dk2);
        double l2 = 0.0;
        for (int i = 0; i <= Ns; ++i) { dP[i] += h * dk2[i]; l2 += dP[i] * dP[i] * ds; }
        l2 = std::sqrt(std::max(1e-300, l2));
        ln_A += std::log(l2);
        for (int i = 0; i <= Ns; ++i) dP[i] /= l2;

        t += h;
    }

    if (!dump_snapshots_prefix.empty()) {
        // Optional final P dump
        std::ofstream fp(dump_snapshots_prefix + "_Pfinal.csv");
        for (int i = 0; i <= Ns; ++i) fp << s[i] << "," << P[i] << "\n";
    }

    std::cout << "PDE_SUMMARY w0=" << w0 << " gdot=" << gdot << " alphaD=" << alpha_D
              << " peak_sig=" << peak_sig << " peak_gam=" << peak_gam
              << " gam_lin_omega=" << gam_lin_omega << " gam_lin_slope=" << gam_lin_slope
              << " gam_drop=" << gam_drop << " max_neg_slope=" << max_neg_slope
              << " ln_A_final=" << ln_A << "\n";
}

struct RunSummary {
    int seed = 0;
    double peak_sig = 0.0, gam_peak = 0.0, gam_drop = 0.0, max_neg_slope = 0.0, sig_ss = 0.0;
    double gam_first_yield = -1.0;
    double gam_nuc_l6 = -1.0, gam_nuc_l10 = -1.0, gam_nuc_l16 = -1.0, gam_nuc_l8frac = -1.0;
    double gam_nuc_aniso = -1.0, gam_nuc_B01 = -1.0, gam_span = -1.0;
    double dsig_dgam_at_nuc10 = 0.0, C1D_at_nuc10 = 0.0, C1D_at_peak = 0.0, C1D_at_span = 0.0;
    double IPR_at_nuc10 = 0.0, IPR_at_peak = 0.0, prop_time = -1.0;
};

static RunSummary run_lattice_epm(const std::string& mode, int L, double w0, double gdot,
                                  double dt, double gmax, int seed,
                                  const EshelbyKernel& kern, FFT2D& fft,
                                  const std::string& traj_file, bool use_fb_init,
                                  bool mode1d_add_noise, bool threshold_disorder) {
    const int N = L * L;
    std::mt19937_64 rng((uint64_t)seed * 6364136223846793005ULL + 1442695040888963407ULL);
    std::uniform_real_distribution<double> u01(0.0, 1.0);
    std::normal_distribution<double> nd01(0.0, 1.0);

    std::vector<double> sig, sig_c;
    init_state(sig, sig_c, L, w0, kern, fft, rng, use_fb_init, threshold_disorder);

    std::vector<double> eps_p_cum(N, 0.0), eps_p_win(N, 0.0), deps(N, 0.0), dsig_prop(N, 0.0);
    std::vector<uint8_t> yielded_ever(N, 0), yielded_win(N, 0);
    std::vector<std::complex<double>> F_eps;
    std::vector<double> row_yield_sum(L, 0.0);

    const double p_yield = 1.0 - std::exp(-dt);
    const double inv_G00_abs = 1.0 / std::abs(kern.G00);
    const double dgam_step = gdot * dt;
    const int n_steps = (int)std::ceil(gmax / dgam_step);

    // Sample fine in physical time (every 0.5 tau_0 once yielding starts, capped at dgam=0.002)
    // so band nucleation -> peak -> spanning is resolved cleanly even at gdot = 1e-4!
    const bool is_mf = (mode == "MF" || mode == "MF0");
    const int diag_every_active = is_mf
        ? std::max(1, (int)std::round(0.002 / dgam_step))
        : std::max(1, (int)std::round(std::min(0.5, 0.002 / gdot) / dt));
    const int diag_every_elastic = std::max(1, (int)std::round(0.01 / dgam_step));
    const bool stop_early = (gmax <= 2.0) && traj_file.empty();

    std::ofstream fout;
    if (!traj_file.empty()) {
        fout.open(traj_file);
        fout << "gamma,t,sigma,dsigma_dgamma,n_yield_win,cum_yield_frac,max_ext_cum,max_aniso_cum,spans_cum,"
             << "max_ext_win,B1D_cum,C1D_cum,P1D_cum,Ploc_cum,IPR_cum,C1D_win,IPR_win\n";
    }

    RunSummary res;
    res.seed = seed;
    double ss_sum = 0.0; int ss_cnt = 0;
    int n_yield_win_cnt = 0;
    bool has_yielded = false;
    std::vector<double> hist_gam, hist_sig;
    std::vector<int> fired_idx; fired_idx.reserve(1024);
    std::vector<double> fired_deps; fired_deps.reserve(1024);

    // Fast exact elastic jump: find min margin to threshold before first plastic event
    int step = 0;
    {
        double min_gap = 1e9;
        for (int i = 0; i < N; ++i) {
            double g = sig_c[i] - sig[i];
            if (g < min_gap) min_gap = g;
        }
        int skip = std::max(0, (int)std::floor(min_gap / dgam_step) - 2);
        if (skip > 0 && traj_file.empty()) {
            double dg = skip * dgam_step;
            for (int i = 0; i < N; ++i) sig[i] += dg;
            step = skip;
            double sm = 0.0; for (double v : sig) sm += v; sm /= N;
            hist_gam.push_back(0.0); hist_sig.push_back(0.0);
            hist_gam.push_back(dg); hist_sig.push_back(sm);
            res.peak_sig = sm; res.gam_peak = dg;
        }
    }

    for (; step <= n_steps; ++step) {
        double t = step * dt;
        double gam = step * dgam_step;

        if (step > 0) {
            for (int i = 0; i < N; ++i) sig[i] += dgam_step;

            fired_idx.clear();
            fired_deps.clear();
            for (int i = 0; i < N; ++i) {
                if (std::abs(sig[i]) > sig_c[i]) {
                    if (u01(rng) < p_yield) {
                        double de = sig[i] * inv_G00_abs;
                        fired_idx.push_back(i);
                        fired_deps.push_back(de);
                        eps_p_cum[i] += std::abs(de);
                        eps_p_win[i] += std::abs(de);
                        yielded_ever[i] = 1;
                        yielded_win[i] = 1;
                        if (threshold_disorder) sig_c[i] = 1.0; // reset to steady-state threshold after first yield
                    }
                }
            }
            int n_fired = (int)fired_idx.size();
            n_yield_win_cnt += n_fired;

            if (n_fired > 0) {
                has_yielded = true;
                if (res.gam_first_yield < 0.0) res.gam_first_yield = gam;

                if (mode == "2D") {
                    std::fill(deps.begin(), deps.end(), 0.0);
                    for (int k = 0; k < n_fired; ++k) deps[fired_idx[k]] = fired_deps[k];
                    fft.forward(deps, F_eps);
                    for (int i = 0; i < N; ++i) F_eps[i] *= kern.G_hat[i];
                    fft.inverse(F_eps, dsig_prop);
                    for (int i = 0; i < N; ++i) sig[i] += dsig_prop[i];
                } else if (mode == "1D") {
                    std::fill(row_yield_sum.begin(), row_yield_sum.end(), 0.0);
                    double tot_de = 0.0, tot_sig2 = 0.0;
                    for (int k = 0; k < n_fired; ++k) {
                        int idx = fired_idx[k];
                        int y = idx / L;
                        double de = fired_deps[k];
                        double s_drop = de * std::abs(kern.G00);
                        sig[idx] -= s_drop;
                        row_yield_sum[y] += s_drop / (double)L;
                        tot_de += de;
                        tot_sig2 += s_drop * s_drop;
                    }
                    double gdrop = tot_de / (double)N;
                    double noise_sd = mode1d_add_noise ? std::sqrt(2.0 * kern.alpha_HL * tot_sig2 / (double)N) : 0.0;
                    for (int y = 0; y < L; ++y) {
                        double add = row_yield_sum[y] - gdrop;
                        double* rowp = &sig[y * L];
                        if (noise_sd > 0.0) {
                            double rsum = 0.0;
                            for (int x = 0; x < L; ++x) { double xi = noise_sd * nd01(rng); rowp[x] += add + xi; rsum += xi; }
                            double corr = rsum / (double)L;
                            for (int x = 0; x < L; ++x) rowp[x] -= corr;
                        } else {
                            for (int x = 0; x < L; ++x) rowp[x] += add;
                        }
                    }
                } else if (mode == "MF0") {
                    // Exact D=0 uniform mean-field: reset fired sites, uniform shift -(1-|G00|)/|G00| * sum(sig)/N
                    double tot_s = 0.0;
                    for (int k = 0; k < n_fired; ++k) {
                        int idx = fired_idx[k];
                        double s_drop = fired_deps[k] * std::abs(kern.G00);
                        sig[idx] -= s_drop;
                        tot_s += s_drop;
                    }
                    double shift = -((1.0 - std::abs(kern.G00)) / std::abs(kern.G00)) * tot_s / (double)N;
                    for (int i = 0; i < N; ++i) sig[i] += shift;
                } else if (mode == "MF") {
                    // Pollard-Fielding shuffled-Eshelby MF: exact Eshelby kicks applied to random sites
                    std::fill(deps.begin(), deps.end(), 0.0);
                    for (int k = 0; k < n_fired; ++k) deps[fired_idx[k]] = fired_deps[k];
                    fft.forward(deps, F_eps);
                    for (int i = 0; i < N; ++i) F_eps[i] *= kern.G_hat[i];
                    fft.inverse(F_eps, dsig_prop);
                    for (int k = 0; k < n_fired; ++k) {
                        int idx = fired_idx[k];
                        double self_k = kern.G00 * fired_deps[k];
                        dsig_prop[idx] -= self_k;
                        sig[idx] += self_k;
                    }
                    std::shuffle(dsig_prop.begin(), dsig_prop.end(), rng);
                    for (int i = 0; i < N; ++i) sig[i] += dsig_prop[i];
                }
            }
        }

        int de_now = has_yielded ? diag_every_active : diag_every_elastic;
        if (step % de_now == 0 || step == n_steps) {
            double sig_mean = 0.0;
            for (int i = 0; i < N; ++i) sig_mean += sig[i];
            sig_mean /= N;

            hist_gam.push_back(gam);
            hist_sig.push_back(sig_mean);
            double dsig_dgam = 1.0;
            int nh = (int)hist_sig.size();
            if (nh >= 4) {
                int jb = std::max(0, nh - 4);
                dsig_dgam = (hist_sig.back() - hist_sig[jb]) / std::max(1e-12, hist_gam.back() - hist_gam[jb]);
            } else if (nh >= 2) {
                dsig_dgam = (hist_sig.back() - hist_sig[nh - 2]) / std::max(1e-12, hist_gam.back() - hist_gam[nh - 2]);
            }

            bool new_peak = (sig_mean > res.peak_sig);
            if (new_peak) { res.peak_sig = sig_mean; res.gam_peak = gam; }
            if (gam > 0.05 && -dsig_dgam > res.max_neg_slope) { res.max_neg_slope = -dsig_dgam; res.gam_drop = gam; }
            if (gam >= 0.80 * gmax) { ss_sum += sig_mean; ss_cnt++; }

            // Only run cluster/FFT spatial diagnostics when plasticity occurred in this window (or traj output)
            if (has_yielded && (n_yield_win_cnt > 0 || new_peak || fout.is_open())) {
                ClusterStats cs_cum = (!is_mf || fout.is_open()) ? measure_clusters(yielded_ever, L) : ClusterStats{};
                ClusterStats cs_win = fout.is_open() ? measure_clusters(yielded_win, L) : ClusterStats{};
                bool need_spec = fout.is_open() || new_peak ||
                                 (!is_mf && ((res.gam_nuc_l10 < 0.0 && cs_cum.max_extent >= 10) ||
                                             (res.gam_nuc_B01 < 0.0) ||
                                             (res.gam_span < 0.0 && cs_cum.spans)));
                SpectralStats sp_cum = need_spec ? measure_spectral(eps_p_cum, L, fft) : SpectralStats{};
                SpectralStats sp_win = fout.is_open() ? measure_spectral(eps_p_win, L, fft) : SpectralStats{};

                if (res.gam_nuc_l6 < 0.0 && cs_cum.max_extent >= 6) res.gam_nuc_l6 = gam;
                if (res.gam_nuc_l10 < 0.0 && cs_cum.max_extent >= 10) {
                    res.gam_nuc_l10 = gam;
                    res.dsig_dgam_at_nuc10 = dsig_dgam;
                    res.C1D_at_nuc10 = sp_cum.C_1D;
                    res.IPR_at_nuc10 = sp_cum.IPR;
                }
                if (res.gam_nuc_l16 < 0.0 && cs_cum.max_extent >= 16) res.gam_nuc_l16 = gam;
                if (res.gam_nuc_l8frac < 0.0 && cs_cum.max_extent >= std::max(4, L / 8)) res.gam_nuc_l8frac = gam;
                if (res.gam_nuc_aniso < 0.0 && cs_cum.max_extent >= 10 && cs_cum.max_aniso >= 2.5) res.gam_nuc_aniso = gam;
                if (res.gam_nuc_B01 < 0.0 && sp_cum.B_1D >= 0.05) res.gam_nuc_B01 = gam;
                if (res.gam_span < 0.0 && cs_cum.spans) {
                    res.gam_span = gam;
                    res.C1D_at_span = sp_cum.C_1D;
                    if (res.gam_nuc_l10 >= 0.0) res.prop_time = (res.gam_span - res.gam_nuc_l10) / gdot;
                }
                if (new_peak) {
                    res.C1D_at_peak = sp_cum.C_1D;
                    res.IPR_at_peak = sp_cum.IPR;
                }

                if (fout.is_open()) {
                    fout << std::setprecision(7)
                         << gam << "," << t << "," << sig_mean << "," << dsig_dgam << ","
                         << n_yield_win_cnt << "," << (double)cs_cum.n_active_sites / N << ","
                         << cs_cum.max_extent << "," << cs_cum.max_aniso << "," << (cs_cum.spans ? 1 : 0) << ","
                         << cs_win.max_extent << "," << sp_cum.B_1D << "," << sp_cum.C_1D << ","
                         << sp_cum.P_1D << "," << sp_cum.P_loc << "," << sp_cum.IPR << ","
                         << sp_win.C_1D << "," << sp_win.IPR << "\n";
                }
            } else if (fout.is_open()) {
                fout << std::setprecision(7) << gam << "," << t << "," << sig_mean << "," << dsig_dgam
                     << ",0,0,0,1,0,0,0,0,0,0,0,0,0\n";
            }

            if (stop_early) {
                bool done_2d1d = (!is_mf) && (res.gam_span > 0.0) &&
                                 (gam > std::max(res.gam_span, res.gam_peak) + 0.03) &&
                                 (sig_mean < res.peak_sig - 0.015);
                bool done_mf = is_mf && (res.gam_peak > 0.05) &&
                               (gam > res.gam_peak + 0.06) && (sig_mean < res.peak_sig - 0.01);
                if (done_2d1d || done_mf) {
                    res.sig_ss = sig_mean;
                    return res;
                }
            }

            std::fill(eps_p_win.begin(), eps_p_win.end(), 0.0);
            std::fill(yielded_win.begin(), yielded_win.end(), 0);
            n_yield_win_cnt = 0;
        }
    }

    res.sig_ss = (ss_cnt > 0) ? (ss_sum / ss_cnt) : 0.0;
    return res;
}

int main(int argc, char** argv) {
    std::string mode = "2D";
    int L = 128;
    double w0 = 0.05, gdot = 1e-3, dt = 0.02, gmax = 1.3;
    int n_seeds = 5, seed0 = 1;
    std::string out_csv = "", traj_file = "", dump_prefix = "";
    bool use_fb_init = true, mode1d_noise = false, thresh_dis = false;
    double alphaD_override = -1.0;

    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        auto get_val = [&](const std::string& key) -> std::string {
            if (arg.rfind(key + "=", 0) == 0) return arg.substr(key.size() + 1);
            return "";
        };
        std::string v;
        if (!(v = get_val("--mode")).empty()) mode = v;
        else if (!(v = get_val("--L")).empty()) L = std::stoi(v);
        else if (!(v = get_val("--w0")).empty()) w0 = std::stod(v);
        else if (!(v = get_val("--gdot")).empty()) gdot = std::stod(v);
        else if (!(v = get_val("--dt")).empty()) dt = std::stod(v);
        else if (!(v = get_val("--gmax")).empty()) gmax = std::stod(v);
        else if (!(v = get_val("--nseeds")).empty()) n_seeds = std::stoi(v);
        else if (!(v = get_val("--seed0")).empty()) seed0 = std::stoi(v);
        else if (!(v = get_val("--out")).empty()) out_csv = v;
        else if (!(v = get_val("--traj")).empty()) traj_file = v;
        else if (!(v = get_val("--dump")).empty()) dump_prefix = v;
        else if (!(v = get_val("--fb")).empty()) use_fb_init = (std::stoi(v) != 0);
        else if (!(v = get_val("--noise1d")).empty()) mode1d_noise = (std::stoi(v) != 0);
        else if (!(v = get_val("--thresh")).empty()) thresh_dis = (std::stoi(v) != 0);
        else if (!(v = get_val("--alphaD")).empty()) alphaD_override = std::stod(v);
    }

    EshelbyKernel kern(L);
    if (mode == "PDE") {
        double aD = (alphaD_override >= 0.0) ? alphaD_override : kern.alpha_HL;
        run_pde_mode(w0, gdot, dt, gmax, std::abs(kern.G00), aD, traj_file, dump_prefix);
        return 0;
    }

    FFT2D fft(L);
    std::ofstream fsum;
    if (!out_csv.empty()) {
        fsum.open(out_csv);
        fsum << "mode,L,w0,gdot,dt,seed,peak_sig,gam_peak,gam_drop,max_neg_slope,sig_ss,"
             << "gam_first,gam_nuc_l6,gam_nuc_l10,gam_nuc_l16,gam_nuc_l8frac,gam_nuc_aniso,gam_nuc_B01,gam_span,"
             << "dsig_dgam_at_nuc10,C1D_at_nuc10,C1D_at_peak,C1D_at_span,IPR_at_nuc10,IPR_at_peak,prop_time\n";
    }

    for (int s = 0; s < n_seeds; ++s) {
        std::string tf = (s == 0) ? traj_file : "";
        RunSummary r = run_lattice_epm(mode, L, w0, gdot, dt, gmax, seed0 + s, kern, fft,
                                       tf, use_fb_init, mode1d_noise, thresh_dis);
        if (fsum.is_open()) {
            fsum << mode << "," << L << "," << w0 << "," << gdot << "," << dt << "," << r.seed << ","
                 << std::setprecision(7)
                 << r.peak_sig << "," << r.gam_peak << "," << r.gam_drop << "," << r.max_neg_slope << ","
                 << r.sig_ss << "," << r.gam_first_yield << "," << r.gam_nuc_l6 << "," << r.gam_nuc_l10 << ","
                 << r.gam_nuc_l16 << "," << r.gam_nuc_l8frac << "," << r.gam_nuc_aniso << ","
                 << r.gam_nuc_B01 << "," << r.gam_span << "," << r.dsig_dgam_at_nuc10 << ","
                 << r.C1D_at_nuc10 << "," << r.C1D_at_peak << "," << r.C1D_at_span << ","
                 << r.IPR_at_nuc10 << "," << r.IPR_at_peak << "," << r.prop_time << "\n";
        }
        if (out_csv.empty()) {
            std::cout << mode << " L=" << L << " w0=" << w0 << " gdot=" << gdot << " s=" << r.seed
                      << " pk_sig=" << r.peak_sig << " g_pk=" << r.gam_peak
                      << " g_nuc6/10/16=" << r.gam_nuc_l6 << "/" << r.gam_nuc_l10 << "/" << r.gam_nuc_l16
                      << " g_aniso=" << r.gam_nuc_aniso << " g_span=" << r.gam_span
                      << " sl_nuc10=" << r.dsig_dgam_at_nuc10
                      << " C1D(nuc/pk/sp)=" << r.C1D_at_nuc10 << "/" << r.C1D_at_peak << "/" << r.C1D_at_span
                      << " prop_t=" << r.prop_time << "\n";
        }
    }
    return 0;
}
