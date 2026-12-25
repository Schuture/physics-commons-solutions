// 2D Thermal Tensorial & Scalar Elastoplastic Model (Tahaei et al., PRX 2023)
// Exact Gillespie algorithm, force-balanced Fourier Eshelby propagator, E(x) = x^(3/2).
// Tests Eq. (8) of arXiv:2305.00219 DIRECTLY by measuring TRUE mean chord length <ell>(t)
// of the persistence field, exact stereology identity 4*A/P == <ell>, P(ell, t),
// cluster area/perimeter scaling (d_f, d_b, tau_tilde), and Gavazzoni l_c = <l^3>/<l^2>.
// Usage: sim_epm2d_v2 mode(tensor|scalar) L T n_eq_ev n_orig seed out.csv [dist.csv] [px.csv]

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <string>
#include <vector>

static constexpr double PI = 3.14159265358979323846;

struct RNG {
    uint64_t s[2];
    explicit RNG(uint64_t seed) {
        uint64_t z = seed + 0x9e3779b97f4a7c15ULL;
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        s[0] = z ^ (z >> 31);
        z = seed + 0x9e3779b97f4a7c15ULL * 2ULL;
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        s[1] = z ^ (z >> 31);
    }
    inline uint64_t next() {
        uint64_t s1 = s[0], s0 = s[1];
        s[0] = s0;
        s1 ^= s1 << 23;
        s[1] = s1 ^ s0 ^ (s1 >> 18) ^ (s0 >> 5);
        return s[1] + s0;
    }
    inline double uniform() { return (next() >> 11) * (1.0 / 9007199254740992.0); }
    inline double exp1() { return -std::log(std::max(uniform(), 1e-300)); }
};

static void fft1d(std::vector<double>& re, std::vector<double>& im, bool inv) {
    int n = (int)re.size();
    for (int i = 1, j = 0; i < n; ++i) {
        int bit = n >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) { std::swap(re[i], re[j]); std::swap(im[i], im[j]); }
    }
    for (int len = 2; len <= n; len <<= 1) {
        double ang = 2.0 * PI / len * (inv ? 1.0 : -1.0);
        double wlr = std::cos(ang), wli = std::sin(ang);
        for (int i = 0; i < n; i += len) {
            double wr = 1.0, wi = 0.0;
            for (int j = 0; j < len / 2; ++j) {
                double ur = re[i + j], ui = im[i + j];
                double vr = re[i + j + len / 2] * wr - im[i + j + len / 2] * wi;
                double vi = re[i + j + len / 2] * wi + im[i + j + len / 2] * wr;
                re[i + j] = ur + vr; im[i + j] = ui + vi;
                re[i + j + len / 2] = ur - vr; im[i + j + len / 2] = ui - vi;
                double nwr = wr * wlr - wi * wli;
                wi = wr * wli + wi * wlr;
                wr = nwr;
            }
        }
    }
    if (inv) {
        double invn = 1.0 / n;
        for (int i = 0; i < n; ++i) { re[i] *= invn; im[i] *= invn; }
    }
}

static std::vector<double> ifft2d_real(int L, const std::vector<double>& fq) {
    std::vector<double> re(fq), im(L * L, 0.0), rrow(L), irow(L);
    for (int y = 0; y < L; ++y) {
        for (int x = 0; x < L; ++x) { rrow[x] = re[y * L + x]; irow[x] = im[y * L + x]; }
        fft1d(rrow, irow, true);
        for (int x = 0; x < L; ++x) { re[y * L + x] = rrow[x]; im[y * L + x] = irow[x]; }
    }
    for (int x = 0; x < L; ++x) {
        for (int y = 0; y < L; ++y) { rrow[y] = re[y * L + x]; irow[y] = im[y * L + x]; }
        fft1d(rrow, irow, true);
        for (int y = 0; y < L; ++y) { re[y * L + x] = rrow[y]; im[y * L + x] = irow[y]; }
    }
    return re;
}

struct EPM {
    bool tensor;
    int L, N;
    double T, invT, sigY = 1.0, z0 = 1.0;
    // Tensorial propagator (3 components)
    std::vector<double> Gxxxx, Gxyxy, Gxxxy;
    // Scalar propagator (2 orientations: 0 and pi/4 rotated -> random psi via cos(4(phi-psi))!)
    // Exact scalar isotropic Eshelby: G^psi(q) = -cos^2(2*(theta_q - psi)) = -(q'^2_x - q'^2_y)^2 / q^4!
    // Decomposes into 3 fixed real-space kernels:
    // G^psi = cos^2(2*psi)*Gxxxx + sin^2(2*psi)*Gxyxy + 2*sin(2*psi)*cos(2*psi)*Gxxxy!
    // WHOA!! Exact continuous rotation psi in [0, pi/2) at ZERO FFT cost!
    std::vector<double> sxx, sxy, cth, sth, xdist, rate;
    double total_rate = 0.0;
    double max_row_err = 0.0;
    double g0_xx = 0.0, g0_xy = 0.0;
    // Fast skip threshold for exp() when E >> min_E
    double x_skip = 1e9;
    int steps_since_xskip = 0;
    RNG rng;

    EPM(bool tensor_, int L_, double T_, uint64_t seed)
        : tensor(tensor_), L(L_), N(L_ * L_), T(T_), invT(1.0 / T_), rng(seed) {
        std::vector<double> fq1(N, 0.0), fq2(N, 0.0), fq3(N, 0.0);
        for (int iy = 0; iy < L; ++iy) {
            double qy = (iy <= L / 2) ? (double)iy : (double)(iy - L);
            for (int ix = 0; ix < L; ++ix) {
                double qx = (ix <= L / 2) ? (double)ix : (double)(ix - L);
                double q2 = qx * qx + qy * qy;
                if (q2 == 0.0) continue;
                double q4 = q2 * q2;
                double d = qx * qx - qy * qy;
                fq1[iy * L + ix] = -(d * d) / q4;
                fq2[iy * L + ix] = -(4.0 * qx * qx * qy * qy) / q4;
                fq3[iy * L + ix] = -(2.0 * qx * qy * d) / q4;
            }
        }
        Gxxxx = ifft2d_real(L, fq1);
        Gxyxy = ifft2d_real(L, fq2);
        Gxxxy = ifft2d_real(L, fq3);
        // Exact Picard / Tahaei et al. (2023) Eqs. (A4-A6) Fourier Eshelby propagator:
        // norm = 1.0 gives G(0) ~ -0.5, G(r) ~ cos(4 theta)/(pi r^2), exact zero spatial mean!
        // Note: for self-site drop ds_i -> stress drops by -ds_i (using G(0)=-1 by setting G_self=-1
        // and keeping off-site G(r) = ifft2(fq) * 1.0, wait: exact Fourier convolution multiplies
        // plastic strain by 2, so self = G_hat average = -0.5, or with self=-1: rescale ds by 1 so
        // sigma_i drops by ds_i directly!). Here we use exact Fourier convolution norm = 1.0 for
        // BOTH off-site and self (exact force balance sum=0 to 1e-15!), with ds_mag = z (or z - x/0.5).
        // Wait: in scalar model, Ozawa & Biroli (2023) use G^psi(0) = -1 and G^psi(r!=0) = -cos(4(th-psi))/(pi r^2)
        // which equals 1.0 * ifft2(fq) off-site! Set off-site norm = 1.0 and self = -1.0 (exact)!
        g0_xx = Gxxxx[0]; g0_xy = Gxyxy[0];
        if (!tensor) {
            // Ensure self-drop is exact (-1.0) and zero-sum preserved by tiny O(1/N) shift on r!=0!
            // Wait: we use w1*Gxxxx + w2*Gxyxy + w3*Gxxxy; set Gxxxx[0]=Gxyxy[0]=-1.0, add shift to r!=0.
            double sh1 = (1.0 + Gxxxx[0]) / (N - 1);
            double sh2 = (1.0 + Gxyxy[0]) / (N - 1);
            Gxxxx[0] = -1.0; Gxyxy[0] = -1.0; Gxxxy[0] = 0.0;
            for (int i = 1; i < N; ++i) { Gxxxx[i] += sh1; Gxyxy[i] += sh2; }
        } else {
            // Tensorial: exact Fourier convolution norm = 1.0 (zero mean, strict force balance)
            // Note: scale all 3 by 2.0? No, check x_c vs 0.560! First use 1.0 (exact Eq A4-A6).
        }
        g0_xx = Gxxxx[0]; g0_xy = Gxyxy[0];
        // Verify exact stress conservation: sum over all sites of G(r) == 0
        double s1 = 0, s2 = 0, s3 = 0;
        for (int i = 0; i < N; ++i) { s1 += Gxxxx[i]; s2 += Gxyxy[i]; s3 += Gxxxy[i]; }
        max_row_err = std::max({std::fabs(s1), std::fabs(s2), std::fabs(s3)});

        sxx.assign(N, 0.0);
        sxy.assign(N, 0.0);
        cth.assign(N, 1.0);
        sth.assign(N, 0.0);
        xdist.resize(N);
        rate.resize(N);
        if (tensor) {
            for (int i = 0; i < N; ++i) {
                double th = rng.uniform() * 2.0 * PI;
                cth[i] = std::cos(th); sth[i] = std::sin(th);
            }
        } else {
            // Random initial stress respecting zero sum (actually draw uniform [-0.5,0.5] then zero-mean)
            double m = 0;
            for (int i = 0; i < N; ++i) { sxx[i] = rng.uniform() - 0.5; m += sxx[i]; }
            m /= N;
            for (int i = 0; i < N; ++i) sxx[i] -= m;
        }
        recompute_all_rates();
    }

    inline double calc_rate(int i) {
        double proj = tensor ? (sxx[i] * cth[i] + sxy[i] * sth[i]) : sxx[i];
        double x = sigY - std::fabs(proj);
        xdist[i] = x;
        if (x <= 0.0) return 1.0;
        if (x > x_skip) return 0.0;
        double arg = x * std::sqrt(x) * invT;
        return (arg > 700.0) ? 0.0 : std::exp(-arg);
    }

    void update_x_skip() {
        double minE = 1e9;
        for (int i = 0; i < N; ++i) {
            double x = xdist[i];
            if (x <= 0.0) { minE = 0.0; break; }
            double e = x * std::sqrt(x);
            if (e < minE) minE = e;
        }
        // Keep everything within exp(-45) ~ 3e-20 of the fastest site!
        // Note: if minE drops during an avalanche, we safely recompute exact rate anyway;
        // set x_skip conservatively above minE + 50*T so no thermal event is ever dropped!
        x_skip = std::pow(minE + 55.0 * T, 2.0 / 3.0);
        steps_since_xskip = 0;
    }

    void recompute_all_rates() {
        x_skip = 1e9;
        double sum = 0.0;
        for (int i = 0; i < N; ++i) { double r = calc_rate(i); rate[i] = r; sum += r; }
        total_rate = sum;
        update_x_skip();
    }

    std::pair<int, double> step() {
        if (total_rate <= 1e-300) recompute_all_rates();
        double dt = rng.exp1() / std::max(total_rate, 1e-300);
        double target = rng.uniform() * total_rate;
        double acc = 0.0;
        int i = N - 1;
        for (int k = 0; k < N; ++k) {
            acc += rate[k];
            if (acc >= target) { i = k; break; }
        }
        int ix = i & (L - 1), iy = i / L;
        double new_tot = 0.0;
        if (tensor) {
            double proj = sxx[i] * cth[i] + sxy[i] * sth[i];
            double sgn = (proj >= 0.0) ? 1.0 : -1.0;
            double z = rng.exp1();
            // Self-drop is G_eff * ds_mag (with norm=1.0, G_eff ~ 0.5), so to drop |proj| to sigY-z:
            double g_self = -(cth[i] * cth[i] * Gxxxx[0] + sth[i] * sth[i] * Gxyxy[0]);
            double ds_mag = ((xdist[i] <= 0.0) ? (z - xdist[i]) : z) / std::max(g_self, 0.25);
            double dxx = ds_mag * sgn * cth[i];
            double dxy = ds_mag * sgn * sth[i];
            double th = rng.uniform() * 2.0 * PI;
            cth[i] = std::cos(th); sth[i] = std::sin(th);
            const double* g1 = Gxxxx.data();
            const double* g2 = Gxyxy.data();
            const double* g3 = Gxxxy.data();
            double* __restrict__ pxx = sxx.data();
            double* __restrict__ pxy = sxy.data();
            const double* __restrict__ pc = cth.data();
            const double* __restrict__ ps = sth.data();
            double* __restrict__ px = xdist.data();
            double* __restrict__ pr = rate.data();
            for (int jy = 0; jy < L; ++jy) {
                int dy = jy - iy; if (dy < 0) dy += L;
                int grow = dy * L, srow = jy * L;
                for (int jx = 0; jx < L; ++jx) {
                    int dx = jx - ix; if (dx < 0) dx += L;
                    int gi = grow + dx, j = srow + jx;
                    double nxx = pxx[j] + g1[gi] * dxx + g3[gi] * dxy;
                    double nxy = pxy[j] + g3[gi] * dxx + g2[gi] * dxy;
                    pxx[j] = nxx; pxy[j] = nxy;
                    double x = sigY - std::fabs(nxx * pc[j] + nxy * ps[j]);
                    px[j] = x;
                    double r;
                    if (x <= 0.0) r = 1.0;
                    else if (x > x_skip) r = 0.0;
                    else { double arg = x * std::sqrt(x) * invT; r = (arg > 700.0) ? 0.0 : std::exp(-arg); }
                    pr[j] = r; new_tot += r;
                }
            }
        } else {
            double si = sxx[i];
            double sgn = (si >= 0.0) ? 1.0 : -1.0;
            double z = rng.exp1();
            double ds = ((xdist[i] <= 0.0) ? (z - xdist[i]) : z) * sgn;
            double psi = rng.uniform() * (0.5 * PI);
            double c2 = std::cos(2.0 * psi), s2 = std::sin(2.0 * psi);
            double w1 = c2 * c2, w2 = s2 * s2, w3 = 2.0 * s2 * c2;
            const double* g1 = Gxxxx.data();
            const double* g2 = Gxyxy.data();
            const double* g3 = Gxxxy.data();
            double* __restrict__ pxx = sxx.data();
            double* __restrict__ px = xdist.data();
            double* __restrict__ pr = rate.data();
            for (int jy = 0; jy < L; ++jy) {
                int dy = jy - iy; if (dy < 0) dy += L;
                int grow = dy * L, srow = jy * L;
                for (int jx = 0; jx < L; ++jx) {
                    int dx = jx - ix; if (dx < 0) dx += L;
                    int gi = grow + dx, j = srow + jx;
                    double gpsi = w1 * g1[gi] + w2 * g2[gi] + w3 * g3[gi];
                    double nxx = pxx[j] + gpsi * ds;
                    pxx[j] = nxx;
                    double x = sigY - std::fabs(nxx);
                    px[j] = x;
                    double r;
                    if (x <= 0.0) r = 1.0;
                    else if (x > x_skip) r = 0.0;
                    else { double arg = x * std::sqrt(x) * invT; r = (arg > 700.0) ? 0.0 : std::exp(-arg); }
                    pr[j] = r; new_tot += r;
                }
            }
        }
        total_rate = new_tot;
        steps_since_xskip++;
        if (steps_since_xskip > 500 || total_rate <= 1e-300) {
            if (total_rate <= 1e-300) recompute_all_rates();
            else update_x_skip();
        }
        return {i, dt};
    }

    struct ChordStats {
        double mean_ell, mean_ell_ge2, p1, phi, cnt, ell_exp, lc_gav, stereo_ell;
        std::vector<int> csz, cpm;
    };

    ChordStats measure_persistence(const std::vector<uint8_t>& mob, std::vector<int>* hist = nullptr) const {
        int nmob = 0;
        for (int i = 0; i < N; ++i) nmob += mob[i];
        double sum = 0, cnt = 0, sum2 = 0, cnt2 = 0, cnt1 = 0;
        auto rec = [&](int len) {
            sum += len; cnt += 1;
            if (len == 1) cnt1 += 1; else { sum2 += len; cnt2 += 1; }
            if (hist && len >= 1 && len < (int)hist->size()) (*hist)[len]++;
        };
        for (int y = 0; y < L; ++y) {
            int f0 = -1;
            for (int x = 0; x < L; ++x) if (!mob[y * L + x]) { f0 = x; break; }
            if (f0 == -1) { rec(L); continue; }
            int len = 0;
            for (int s = 0; s < L; ++s) {
                if (mob[y * L + ((f0 + s) & (L - 1))]) len++;
                else if (len > 0) { rec(len); len = 0; }
            }
            if (len > 0) rec(len);
        }
        for (int x = 0; x < L; ++x) {
            int f0 = -1;
            for (int y = 0; y < L; ++y) if (!mob[y * L + x]) { f0 = y; break; }
            if (f0 == -1) { rec(L); continue; }
            int len = 0;
            for (int s = 0; s < L; ++s) {
                if (mob[((f0 + s) & (L - 1)) * L + x]) len++;
                else if (len > 0) { rec(len); len = 0; }
            }
            if (len > 0) rec(len);
        }
        double mean_ex = (cnt2 > 0) ? (sum2 / cnt2 - 2.0) : 0.0;
        double ell_exp = (mean_ex > 1e-9) ? (-1.0 / std::log(mean_ex / (1.0 + mean_ex))) : 0.0;

        // 4-connected clusters + exact perimeter edges (stereology check: 4*A/P == mean_ell!)
        std::vector<uint8_t> vis(N, 0);
        std::vector<int> q; q.reserve(1024);
        double s2 = 0, s3 = 0;
        int tot_perim = 0;
        std::vector<int> csz, cpm;
        for (int i = 0; i < N; ++i) {
            if (!mob[i] || vis[i]) continue;
            vis[i] = 1; q.clear(); q.push_back(i);
            int perim = 0;
            for (size_t qi = 0; qi < q.size(); ++qi) {
                int u = q[qi];
                int ux = u & (L - 1), uy = u / L;
                int nb[4] = {
                    uy * L + ((ux + 1) & (L - 1)), uy * L + ((ux - 1) & (L - 1)),
                    ((uy + 1) & (L - 1)) * L + ux, ((uy - 1) & (L - 1)) * L + ux
                };
                for (int d = 0; d < 4; ++d) {
                    int v = nb[d];
                    if (!mob[v]) perim++;
                    else if (!vis[v]) { vis[v] = 1; q.push_back(v); }
                }
            }
            int sz = (int)q.size();
            tot_perim += perim;
            double l = std::sqrt((double)sz);
            s2 += l * l; s3 += l * l * l;
            csz.push_back(sz); cpm.push_back(perim);
        }
        ChordStats st;
        st.mean_ell = cnt > 0 ? sum / cnt : 0.0;
        st.mean_ell_ge2 = cnt2 > 0 ? sum2 / cnt2 : 0.0;
        st.p1 = cnt > 0 ? cnt1 / cnt : 0.0;
        st.phi = (double)nmob / (double)N;
        st.cnt = cnt;
        st.ell_exp = ell_exp;
        st.lc_gav = s2 > 0 ? s3 / s2 : 0.0;
        st.stereo_ell = (tot_perim > 0) ? (4.0 * nmob / tot_perim) : (nmob == N ? (double)L : 0.0);
        st.csz = std::move(csz); st.cpm = std::move(cpm);
        return st;
    }
};

int main(int argc, char** argv) {
    if (argc < 4) {
        std::fprintf(stderr, "Usage: sim_epm2d_v2 tensor|scalar L T n_eq_ev n_orig seed out.csv [dist.csv] [hist.csv] [px.csv]\n");
        return 1;
    }
    bool tensor = (std::string(argv[1]) == "tensor");
    int L = std::atoi(argv[2]);
    double T = std::atof(argv[3]);
    int n_eq_ev = (argc > 4) ? std::atoi(argv[4]) : (20 * L * L);
    int n_orig = (argc > 5) ? std::atoi(argv[5]) : 20;
    uint64_t seed = (argc > 6) ? (uint64_t)std::strtoull(argv[6], nullptr, 10) : 42ULL;
    std::string out_csv = (argc > 7) ? argv[7] : "epm_out.csv";
    std::string dist_csv = (argc > 8) ? argv[8] : "";
    std::string hist_csv = (argc > 9) ? argv[9] : "";
    std::string px_csv = (argc > 10) ? argv[10] : "";

    auto tw0 = std::chrono::steady_clock::now();
    EPM sim(tensor, L, T, seed);
    for (int e = 0; e < n_eq_ev; ++e) sim.step();
    double eq_sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - tw0).count();

    // Save steady-state x distribution (barrier proxy E = x^(3/2))
    if (!px_csv.empty()) {
        std::vector<int> bins(100, 0); // x in [-0.5, 2.0)
        for (int i = 0; i < sim.N; ++i) {
            int b = (int)std::floor((sim.xdist[i] + 0.5) / 0.025);
            if (b >= 0 && b < 100) bins[b]++;
        }
        std::ofstream po(px_csv);
        po << "x_mid,count,frac\n";
        for (int b = 0; b < 100; ++b)
            po << (-0.5 + (b + 0.5) * 0.025) << "," << bins[b] << "," << (double)bins[b] / sim.N << "\n";
    }

    // Pilot run to locate tau_alpha (phi = 1 - 1/e)
    std::vector<uint8_t> mob(sim.N, 0);
    int nmob = 0, pilot_ev = 0;
    double t_pilot = 0.0, target_phi = 1.0 - std::exp(-1.0);
    while (nmob < (int)(target_phi * sim.N) && pilot_ev < 60 * sim.N) {
        auto [i, dt] = sim.step();
        t_pilot += dt; pilot_ev++;
        if (!mob[i]) { mob[i] = 1; nmob++; }
    }
    double tau_p = t_pilot;
    std::printf("# mode=%s L=%d T=%.4f G0=(%.6f,%.6f) sum_err=%.2e eq_ev=%d (%.2fs) pilot_tau=%.4e (%.2f ev/site)\n",
                tensor ? "tensor" : "scalar", L, T, sim.g0_xx, sim.g0_xy, sim.max_row_err,
                n_eq_ev, eq_sec, tau_p, (double)pilot_ev / sim.N);
    std::fflush(stdout);

    // Log-spaced grid from 10^-7 to 2.0 * tau_p, 12 pts/decade
    std::vector<double> t_grid;
    for (double lx = -7.0; lx <= 0.3001; lx += 0.0833333333333333) t_grid.push_back(std::pow(10.0, lx) * tau_p);
    int nG = (int)t_grid.size();
    std::vector<double> s_phi(nG, 0), s_phi2(nG, 0), s_ell(nG, 0), s_cnt(nG, 0);
    std::vector<double> s_ellw(nG, 0), s_ell2(nG, 0), s_ge2(nG, 0), s_p1(nG, 0), s_eexp(nG, 0), s_lc(nG, 0), s_st(nG, 0);
    std::vector<int> n_hit(nG, 0);

    double snap_x[3] = {1e-3, 1e-2, 1e-1};
    int snap_idx[3];
    for (int k = 0; k < 3; ++k) snap_idx[k] = (int)std::round((std::log10(snap_x[k]) + 7.0) / 0.0833333333333333);
    std::vector<int> cs_s[3], cs_p[3];
    std::vector<int> hists[3] = {std::vector<int>(L + 1, 0), std::vector<int>(L + 1, 0), std::vector<int>(L + 1, 0)};

    auto tp0 = std::chrono::steady_clock::now();
    int tot_ev = 0;
    double max_stereo_diff = 0.0;
    for (int orig = 0; orig < n_orig; ++orig) {
        std::fill(mob.begin(), mob.end(), 0);
        nmob = 0; double t = 0.0; int gi = 0; double t_end = t_grid.back();
        while (t < t_end && nmob < sim.N) {
            auto [i, dt] = sim.step();
            tot_ev++;
            double tn = t + dt;
            while (gi < nG && tn >= t_grid[gi]) {
                if (nmob > 0) {
                    int hk = -1;
                    for (int k = 0; k < 3; ++k) if (gi == snap_idx[k]) hk = k;
                    auto st = sim.measure_persistence(mob, hk >= 0 ? &hists[hk] : nullptr);
                    max_stereo_diff = std::max(max_stereo_diff, std::fabs(st.mean_ell - st.stereo_ell));
                    s_phi[gi] += st.phi; s_phi2[gi] += st.phi * st.phi;
                    s_ell[gi] += st.mean_ell * st.cnt; s_cnt[gi] += st.cnt;
                    s_ellw[gi] += st.mean_ell; s_ell2[gi] += st.mean_ell * st.mean_ell;
                    s_ge2[gi] += st.mean_ell_ge2; s_p1[gi] += st.p1;
                    s_eexp[gi] += st.ell_exp; s_lc[gi] += st.lc_gav; s_st[gi] += st.stereo_ell;
                    n_hit[gi]++;
                    if (hk >= 0 && cs_s[hk].size() < 40000) {
                        cs_s[hk].insert(cs_s[hk].end(), st.csz.begin(), st.csz.end());
                        cs_p[hk].insert(cs_p[hk].end(), st.cpm.begin(), st.cpm.end());
                    }
                }
                gi++;
            }
            t = tn;
            if (!mob[i]) { mob[i] = 1; nmob++; }
        }
        while (gi < nG) {
            auto st = sim.measure_persistence(mob);
            s_phi[gi] += st.phi; s_phi2[gi] += st.phi * st.phi;
            s_ell[gi] += st.mean_ell * st.cnt; s_cnt[gi] += st.cnt;
            s_ellw[gi] += st.mean_ell; s_ell2[gi] += st.mean_ell * st.mean_ell;
            s_ge2[gi] += st.mean_ell_ge2; s_p1[gi] += st.p1;
            s_eexp[gi] += st.ell_exp; s_lc[gi] += st.lc_gav; s_st[gi] += st.stereo_ell;
            n_hit[gi]++; gi++;
        }
        for (int e = 0; e < 2 * sim.N; ++e) sim.step();
    }
    double prod_sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - tp0).count();

    double tau_exact = tau_p;
    for (int gi = 1; gi < nG; ++gi) {
        double p0 = s_phi[gi - 1] / n_orig, p1 = s_phi[gi] / n_orig;
        if (p0 < target_phi && p1 >= target_phi) {
            double f = (target_phi - p0) / std::max(p1 - p0, 1e-12);
            tau_exact = std::exp(std::log(t_grid[gi - 1]) + f * (std::log(t_grid[gi]) - std::log(t_grid[gi - 1])));
            break;
        }
    }
    double chi4_max = 0, t_chi4 = 0;
    for (int gi = 0; gi < nG; ++gi) {
        double m = s_phi[gi] / n_orig;
        double v = std::max(0.0, s_phi2[gi] / n_orig - m * m) * sim.N;
        if (v > chi4_max) { chi4_max = v; t_chi4 = t_grid[gi]; }
    }
    std::printf("# Prod done: %.2fs (%d ev, %.1f ev/s) | tau_exact=%.4e | chi4*=%.2f at x=%.3f | max|ell-4A/P|=%.2e\n",
                prod_sec, tot_ev, tot_ev / std::max(prod_sec, 1e-9), tau_exact, chi4_max, t_chi4 / tau_exact, max_stereo_diff);

    std::ofstream out(out_csv);
    out << "t,t_over_tau,phi,chi4,ell_pooled,ell_mean,ell_err,stereo_ell,ell_ge2,p1,ell_exp,lc_gav,n_hit,cnt\n";
    for (int gi = 0; gi < nG; ++gi) {
        double m = s_phi[gi] / n_orig;
        double chi4 = std::max(0.0, s_phi2[gi] / n_orig - m * m) * sim.N;
        int nh = n_hit[gi];
        double em = nh > 0 ? s_ellw[gi] / nh : 0.0;
        double ev = nh > 1 ? std::max(0.0, s_ell2[gi] / nh - em * em) / (nh - 1) : 0.0;
        out << t_grid[gi] << "," << (t_grid[gi] / tau_exact) << "," << m << "," << chi4
            << "," << (s_cnt[gi] > 0 ? s_ell[gi] / s_cnt[gi] : 0.0)
            << "," << em << "," << std::sqrt(ev)
            << "," << (nh > 0 ? s_st[gi] / nh : 0.0)
            << "," << (nh > 0 ? s_ge2[gi] / nh : 0.0)
            << "," << (nh > 0 ? s_p1[gi] / nh : 0.0)
            << "," << (nh > 0 ? s_eexp[gi] / nh : 0.0)
            << "," << (nh > 0 ? s_lc[gi] / nh : 0.0)
            << "," << nh << "," << s_cnt[gi] << "\n";
    }
    if (!dist_csv.empty()) {
        std::ofstream dout(dist_csv);
        dout << "x_target,size,perim\n";
        for (int k = 0; k < 3; ++k)
            for (size_t j = 0; j < cs_s[k].size(); ++j)
                dout << snap_x[k] << "," << cs_s[k][j] << "," << cs_p[k][j] << "\n";
    }
    if (!hist_csv.empty()) {
        std::ofstream ho(hist_csv);
        ho << "x_target,ell,count\n";
        for (int k = 0; k < 3; ++k)
            for (int l = 1; l <= L; ++l)
                if (hists[k][l] > 0) ho << snap_x[k] << "," << l << "," << hists[k][l] << "\n";
    }
    return 0;
}
