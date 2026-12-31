// tep_sim.cpp — 2D quiescent thermal elasto-plastic (TEP) model simulator
// Exact continuous-time Gillespie/KMC with zero-cancellation active-site weighting.
// Supports:
//   - model:   scalar (Ozawa-Biroli PRL 2023 rotated fine-grid Eshelby kernel)
//              tensor (Tahaei et al. PRX 2023 full 2D shear-stress tensor model)
//   - coupling: eshelby | mf_shuffled | none
//   - disorder: uniform | gauss_sigmay | weibull_sigmay | gauss_K | lognorm_K
//               | exp_E0 | gauss_E0 | exp_E0_hard | gauss_E0_hard | bimod_E0
//               | gauss_sigmay_q | lognorm_K_q | gauss_E0_q | lognorm_E0
//   - Observables:
//       * Exact censoring-free continuous-time persistence P(t) + equilibration checks
//       * KWW fit exp[-(t/tau_alpha)^beta] in multiple windows with RMSE/max residuals
//       * chi_4(t) peak (from uniformly spaced origins in physical time)
//       * Tracer MSD & D for Rule 1a (mobile hopping tracer), Rule 1b (on-site rate),
//         and Rule 2 (mobile tracer + 2D incompressible Eshelby elastic displacement)
//       * Non-Gaussian parameter alpha_2(t) of mobile hopping tracers
//       * Barrier distribution P_eq(E) and local stress distribution P_eq(sigma)
//
// Compile: g++ -O3 -std=c++17 -march=native tep_sim.cpp -o tep_sim

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
#include <sstream>
#include <string>
#include <vector>

static constexpr double PI = 3.14159265358979323846;

// Fast deterministic PRNG (xoshiro256**)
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
    static inline uint64_t rotl(const uint64_t x, int k) {
        return (x << k) | (x >> (64 - k));
    }
    inline uint64_t next() {
        const uint64_t result = rotl(s[1] * 5, 7) * 9;
        const uint64_t t = s[1] << 17;
        s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3];
        s[2] ^= t; s[3] = rotl(s[3], 45);
        return result;
    }
    inline double uniform() {
        return (next() >> 11) * (1.0 / 9007199254740992.0);
    }
    inline double uniform_pos() {
        double u = uniform();
        return u > 1e-300 ? u : 1e-300;
    }
    inline double exp1() { return -std::log(uniform_pos()); }
    bool has_spare = false;
    double spare = 0.0;
    inline double normal() {
        if (has_spare) { has_spare = false; return spare; }
        double u, v, r2;
        do {
            u = 2.0 * uniform() - 1.0;
            v = 2.0 * uniform() - 1.0;
            r2 = u * u + v * v;
        } while (r2 >= 1.0 || r2 == 0.0);
        double f = std::sqrt(-2.0 * std::log(r2) / r2);
        spare = v * f; has_spare = true;
        return u * f;
    }
};

// Iterative radix-2 Cooley-Tukey 1D FFT (n must be power of 2)
static void fft1d(std::vector<std::complex<double>> &a, bool invert) {
    int n = (int)a.size();
    for (int i = 1, j = 0; i < n; ++i) {
        int bit = n >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) std::swap(a[i], a[j]);
    }
    for (int len = 2; len <= n; len <<= 1) {
        double ang = 2.0 * PI / len * (invert ? 1.0 : -1.0);
        std::complex<double> wlen(std::cos(ang), std::sin(ang));
        for (int i = 0; i < n; i += len) {
            std::complex<double> w(1.0, 0.0);
            for (int j = 0; j < len / 2; ++j) {
                std::complex<double> u = a[i + j];
                std::complex<double> v = a[i + j + len / 2] * w;
                a[i + j] = u + v;
                a[i + j + len / 2] = u - v;
                w *= wlen;
            }
        }
    }
    if (invert) {
        for (auto &x : a) x /= (double)n;
    }
}

static void ifft2d(std::vector<std::complex<double>> &a, int nx, int ny) {
    std::vector<std::complex<double>> row(nx), col(ny);
    for (int y = 0; y < ny; ++y) {
        for (int x = 0; x < nx; ++x) row[x] = a[y * nx + x];
        fft1d(row, true);
        for (int x = 0; x < nx; ++x) a[y * nx + x] = row[x];
    }
    for (int x = 0; x < nx; ++x) {
        for (int y = 0; y < ny; ++y) col[y] = a[y * nx + x];
        fft1d(col, true);
        for (int y = 0; y < ny; ++y) a[y * nx + x] = col[y];
    }
}

// Precompute scalar rotated Eshelby kernels following Ozawa & Biroli (PRL 2023) App. B
// Fine-grid (2L x 2L) Fourier inversion averaged over 2x2 subcells, normalized so G(0)=-1, sum=0.
// Stored shifted to 2L x 2L? No: store flat L x L periodic table indexed by ((dy+L)&mask)*L + ((dx+L)&mask)
// To avoid modulo inside inner loop, store (2L) x (2L) doubled table! Wait: for L=256, 2L x 2L = 262144 doubles = 2MB per orientation (too big for 36).
// Instead, index with (ry = (y - iy) & mask, rx = (x - ix) & mask) — bitwise AND is 1 cycle!
static std::vector<std::vector<double>> build_scalar_kernels(int L, int n_ori, const std::string &kmode) {
    std::vector<std::vector<double>> kernels(n_ori, std::vector<double>(L * L, 0.0));
    int Lf = 2 * L;
    std::vector<std::complex<double>> fq(Lf * Lf);
    for (int o = 0; o < n_ori; ++o) {
        double psi = (PI * 0.5) * o / n_ori;
        double cp = std::cos(psi), sp = std::sin(psi);
        if (kmode == "ob_avg") {
            // Ozawa & Biroli (PRL 2023) App. B: 2L x 2L fine-grid Fourier inversion
            // averaged over the 4 fine-grid sites (2y+a, 2x+b) per coarse site, normalized so G(0)=-1, sum=0.
            for (int ny = 0; ny < Lf; ++ny) {
                int ky = (ny <= Lf / 2) ? ny : ny - Lf;
                double qy = 2.0 * PI * ky / Lf;
                for (int nx = 0; nx < Lf; ++nx) {
                    int kx = (nx <= Lf / 2) ? nx : nx - Lf;
                    double qx = 2.0 * PI * kx / Lf;
                    if (kx == 0 && ky == 0) fq[ny * Lf + nx] = 0.0;
                    else {
                        double qxp = cp * qx + sp * qy;
                        double qyp = -sp * qx + cp * qy;
                        double c1 = 1.0 - std::cos(qxp), c2 = 1.0 - std::cos(qyp), denom = c1 + c2;
                        fq[ny * Lf + nx] = (denom > 1e-30) ? -4.0 * c1 * c2 / (denom * denom) : 0.0;
                    }
                }
            }
            ifft2d(fq, Lf, Lf);
            auto &G = kernels[o];
            for (int y = 0; y < L; ++y)
                for (int x = 0; x < L; ++x)
                    G[y * L + x] = 0.25 * (
                        fq[(2 * y) * Lf + (2 * x)].real() +
                        fq[(2 * y) * Lf + (2 * x + 1)].real() +
                        fq[(2 * y + 1) * Lf + (2 * x)].real() +
                        fq[(2 * y + 1) * Lf + (2 * x + 1)].real()
                    );
        } else if (kmode == "ob_sample") {
            // Point-sampled fine-grid kernel at (2y, 2x) normalized so G(0)=-1, sum=0 (NOT Ozawa-Biroli App. B)
            for (int ny = 0; ny < Lf; ++ny) {
                int ky = (ny <= Lf / 2) ? ny : ny - Lf;
                double qy = 2.0 * PI * ky / Lf;
                for (int nx = 0; nx < Lf; ++nx) {
                    int kx = (nx <= Lf / 2) ? nx : nx - Lf;
                    double qx = 2.0 * PI * kx / Lf;
                    if (kx == 0 && ky == 0) fq[ny * Lf + nx] = 0.0;
                    else {
                        double qxp = cp * qx + sp * qy;
                        double qyp = -sp * qx + cp * qy;
                        double c1 = 1.0 - std::cos(qxp), c2 = 1.0 - std::cos(qyp), denom = c1 + c2;
                        fq[ny * Lf + nx] = (denom > 1e-30) ? -4.0 * c1 * c2 / (denom * denom) : 0.0;
                    }
                }
            }
            ifft2d(fq, Lf, Lf);
            auto &G = kernels[o];
            for (int y = 0; y < L; ++y)
                for (int x = 0; x < L; ++x)
                    G[y * L + x] = fq[(2 * y) * Lf + (2 * x)].real();
        } else if (kmode == "unrot_lxL") {
            // Exact discrete Laplacian unrotated LxL kernel (psi=0)
            std::vector<std::complex<double>> fl(L * L);
            for (int ny = 0; ny < L; ++ny) {
                int ky = (ny <= L / 2) ? ny : ny - L;
                double qy = 2.0 * PI * ky / L;
                double c2 = 1.0 - std::cos(qy);
                for (int nx = 0; nx < L; ++nx) {
                    int kx = (nx <= L / 2) ? nx : nx - L;
                    double qx = 2.0 * PI * kx / L;
                    double c1 = 1.0 - std::cos(qx), denom = c1 + c2;
                    fl[ny * L + nx] = (kx == 0 && ky == 0) ? 0.0 : -4.0 * c1 * c2 / (denom * denom);
                }
            }
            ifft2d(fl, L, L);
            auto &G = kernels[o];
            for (int i = 0; i < L * L; ++i) G[i] = fl[i].real();
        } else {
            // Proper shift-free symmetric fine-grid 2x2 average: phase cos(qx/2)*cos(qy/2)
            for (int ny = 0; ny < Lf; ++ny) {
                int ky = (ny <= Lf / 2) ? ny : ny - Lf;
                double qy = 2.0 * PI * ky / Lf;
                for (int nx = 0; nx < Lf; ++nx) {
                    int kx = (nx <= Lf / 2) ? nx : nx - Lf;
                    double qx = 2.0 * PI * kx / Lf;
                    if (kx == 0 && ky == 0) fq[ny * Lf + nx] = 0.0;
                    else {
                        double qxp = cp * qx + sp * qy;
                        double qyp = -sp * qx + cp * qy;
                        double c1 = 1.0 - std::cos(qxp), c2 = 1.0 - std::cos(qyp), denom = c1 + c2;
                        double ph = std::cos(0.5 * qx) * std::cos(0.5 * qy);
                        fq[ny * Lf + nx] = (denom > 1e-30) ? -4.0 * c1 * c2 * ph / (denom * denom) : 0.0;
                    }
                }
            }
            ifft2d(fq, Lf, Lf);
            auto &G = kernels[o];
            for (int y = 0; y < L; ++y)
                for (int x = 0; x < L; ++x)
                    G[y * L + x] = fq[(2 * y) * Lf + (2 * x)].real();
        }
        auto &G = kernels[o];
        double norm = -G[0];
        if (kmode == "ob_unnorm") norm = 1.0;
        double sum = 0.0;
        for (int i = 0; i < L * L; ++i) { G[i] /= norm; sum += G[i]; }
        if (kmode != "ob_unnorm") {
            double corr = sum / (double)(L * L - 1);
            for (int i = 1; i < L * L; ++i) G[i] -= corr;
            G[0] = -1.0;
        }
    }
    return kernels;
}

// Build discrete tensorial Eshelby kernels (Tahaei et al. PRX 2023 Eqs. A4-A6)
// Uses exact continuum wavevectors q = 2*pi*n/L so G_hat(q) is a strict rank-1 projector
// with eigenvalues strictly in {-1, 0} (guarantees mechanical stability!).
struct TensorKernels {
    std::vector<double> Gxxxx, Gxyxy, Gxxxy;
};
static TensorKernels build_tensor_kernels(int L, bool norm_self_minus1) {
    TensorKernels tk;
    int N = L * L;
    std::vector<std::complex<double>> f1(N), f2(N), f3(N);
    for (int ny = 0; ny < L; ++ny) {
        int ky = (ny <= L / 2) ? ny : ny - L;
        double qy = 2.0 * PI * ky / L;
        for (int nx = 0; nx < L; ++nx) {
            int kx = (nx <= L / 2) ? nx : nx - L;
            double qx = 2.0 * PI * kx / L;
            int idx = ny * L + nx;
            if (kx == 0 && ky == 0) {
                f1[idx] = 0.0; f2[idx] = 0.0; f3[idx] = 0.0;
            } else {
                double qx2 = qx * qx, qy2 = qy * qy;
                double q2 = qx2 + qy2;
                double q4 = q2 * q2;
                double diff = qx2 - qy2;
                f1[idx] = -(diff * diff) / q4;
                f2[idx] = -4.0 * qx2 * qy2 / q4;
                f3[idx] = -2.0 * qx * qy * diff / q4;
            }
        }
    }
    ifft2d(f1, L, L);
    ifft2d(f2, L, L);
    ifft2d(f3, L, L);
    tk.Gxxxx.resize(N); tk.Gxyxy.resize(N); tk.Gxxxy.resize(N);
    // Notice: if norm_self_minus1 is false (standard Tahaei/Lin/Nicolas Fourier projector),
    // Gxxxx(0) ~ -0.43, Gxyxy(0) ~ -0.57, and eigenvalues are strictly {-1, 0}.
    // Wait: to have exact self-drop -ds_i while keeping off-site kernel strictly from G_hat,
    // we pass unnormalized off-site G and set G(0) = -1 (shifts eigenvalues to [-1.5, -0.5], strictly stable!).
    for (int i = 0; i < N; ++i) {
        tk.Gxxxx[i] = f1[i].real();
        tk.Gxyxy[i] = f2[i].real();
        tk.Gxxxy[i] = f3[i].real();
    }
    if (norm_self_minus1) {
        double s1 = 0, s2 = 0, s3 = 0;
        for (int i = 1; i < N; ++i) { s1 += tk.Gxxxx[i]; s2 += tk.Gxyxy[i]; s3 += tk.Gxxxy[i]; }
        double c1 = (s1 - 1.0) / (N - 1);
        double c2 = (s2 - 1.0) / (N - 1);
        double c3 = s3 / (N - 1);
        for (int i = 1; i < N; ++i) { tk.Gxxxx[i] -= c1; tk.Gxyxy[i] -= c2; tk.Gxxxy[i] -= c3; }
        tk.Gxxxx[0] = -1.0; tk.Gxyxy[0] = -1.0; tk.Gxxxy[0] = 0.0;
    }
    return tk;
}

struct Params {
    int L = 64;
    std::string model = "scalar";       // scalar | tensor
    std::string coupling = "eshelby";   // eshelby | mf_shuffled | none
    std::string disorder = "uniform";
    double T = 0.05;
    double alpha = 1.5;                 // E(x) = K * x^alpha
    double z0 = 1.0;                    // exponential stress drop mean
    double p1 = 1.0;                    // disorder param 1 (e.g. mean sigma_Y or mu or E0_bar)
    double p2 = 0.0;                    // disorder param 2 (e.g. std / shape / sigma_ln)
    double p3 = 0.0;                    // optional param 3 (e.g. min clamp or bimodal frac)
    double cu = 1.0 / PI;               // elastic displacement prefactor
    double p_renew = 1.0;               // prob to redraw barrier after yielding (1=annealed, 0=quenched)
    int n_ori = 36;
    uint64_t seed = 1;
    uint64_t eq_events = 0;             // if 0, auto from eq_tau * N
    uint64_t prod_events = 0;           // if 0, auto from prod_tau * N
    double eq_tau = 15.0;               // equilibration time in estimated tau_alpha (via pilot)
    double prod_tau = 60.0;             // production time in tau_alpha
    uint64_t max_events = 3000000;      // safety cap on production events
    uint64_t max_eq_events = 1000000;   // safety cap on eq events
    int n_el_tracers = 256;             // explicit elastic-displacement tracers
    std::string out_prefix = "";        // if non-empty, save P(t), chi4(t), MSD(t), dists
    bool dump_curves = false;
    bool eq_check = false;              // compute first-half vs second-half P(t) and P_fwd(t)
    bool double_check = false;          // if true (and eq_events>=prod_events>0), also emit 2*eq_events window
    double t_max_mult = 8.0;            // max lag = t_max_mult * tau_alpha_est
    int n_lags_per_dec = 12;
    double d_factor = 1.0;              // optional multiplier on elastic kernel strength (1.0=standard)
    std::string kmode = "ob_avg";       // ob_avg (Ozawa-Biroli App. B) | ob_sample | ob_sym | ob_unnorm | unrot_lxL
    double p_fac = 0.0;                 // prob each NN has barrier parameter redrawn upon yielding (local facilitation)
    double rho_corr = 0.0;              // spatial correlation weight [0,1) mixing NN mean E0/sigY on redraw
    double msd_mult = 25.0;             // max MSD lag in multiples of tau_alpha
    bool norm_tensor = true;            // normalize tensor G(0)=-1 (false => unnorm Fourier projector, G_self~-0.5)
};

static Params parse_args(int argc, char **argv) {
    Params p;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto next = [&]() -> std::string {
            if (i + 1 >= argc) { std::cerr << "Missing value for " << a << "\n"; std::exit(2); }
            return argv[++i];
        };
        if (a == "--L") p.L = std::stoi(next());
        else if (a == "--model") p.model = next();
        else if (a == "--coupling") p.coupling = next();
        else if (a == "--disorder") p.disorder = next();
        else if (a == "--T") p.T = std::stod(next());
        else if (a == "--alpha") p.alpha = std::stod(next());
        else if (a == "--z0") p.z0 = std::stod(next());
        else if (a == "--p1") p.p1 = std::stod(next());
        else if (a == "--p2") p.p2 = std::stod(next());
        else if (a == "--p3") p.p3 = std::stod(next());
        else if (a == "--cu") p.cu = std::stod(next());
        else if (a == "--p_renew") p.p_renew = std::stod(next());
        else if (a == "--n_ori") p.n_ori = std::stoi(next());
        else if (a == "--seed") p.seed = std::stoull(next());
        else if (a == "--eq_events") p.eq_events = std::stoull(next());
        else if (a == "--prod_events") p.prod_events = std::stoull(next());
        else if (a == "--eq_tau") p.eq_tau = std::stod(next());
        else if (a == "--prod_tau") p.prod_tau = std::stod(next());
        else if (a == "--max_events") p.max_events = std::stoull(next());
        else if (a == "--max_eq_events") p.max_eq_events = std::stoull(next());
        else if (a == "--n_el_tracers") p.n_el_tracers = std::stoi(next());
        else if (a == "--out") p.out_prefix = next();
        else if (a == "--dump_curves") p.dump_curves = true;
        else if (a == "--eq_check") p.eq_check = true;
        else if (a == "--double_check") p.double_check = true;
        else if (a == "--t_max_mult") p.t_max_mult = std::stod(next());
        else if (a == "--d_factor") p.d_factor = std::stod(next());
        else if (a == "--kmode") p.kmode = next();
        else if (a == "--p_fac") p.p_fac = std::stod(next());
        else if (a == "--rho_corr") p.rho_corr = std::stod(next());
        else if (a == "--msd_mult") p.msd_mult = std::stod(next());
        else if (a == "--unnorm_tensor") p.norm_tensor = false;
        else { std::cerr << "Unknown arg: " << a << "\n"; std::exit(2); }
    }
    return p;
}

static inline double sample_trunc_gauss(RNG &rng, double mu, double sig, double lo) {
    if (sig <= 0.0) return std::max(mu, lo);
    for (int k = 0; k < 200; ++k) {
        double v = mu + sig * rng.normal();
        if (v >= lo) return v;
    }
    return lo;
}

static inline double sample_weibull(RNG &rng, double scale, double shape, double lo) {
    double u = rng.uniform_pos();
    double v = scale * std::pow(-std::log(u), 1.0 / shape);
    return v >= lo ? v : lo;
}

struct SiteParams {
    double sigY = 1.0;
    double K = 1.0;
    double E0 = 0.0;
    bool hard_E0 = false; // if true, E0 applies even when x <= 0
    double sig_mec = 1e300; // finite mechanical yield ceiling: if |sig| >= sig_mec, E = 0
};

static SiteParams draw_site_params(const Params &p, RNG &rng) {
    SiteParams sp;
    sp.sigY = 1.0; sp.K = 1.0; sp.E0 = 0.0; sp.hard_E0 = false;
    const auto &d = p.disorder;
    if (d == "uniform") {
        sp.sigY = p.p1;
    } else if (d == "gauss_sigmay" || d == "gauss_sigmay_q") {
        double lo = (p.p3 > 0.0) ? p.p3 : 0.05;
        sp.sigY = sample_trunc_gauss(rng, p.p1, p.p2, lo);
    } else if (d == "weibull_sigmay") {
        double lo = (p.p3 > 0.0) ? p.p3 : 0.05;
        sp.sigY = sample_weibull(rng, p.p1, p.p2, lo);
    } else if (d == "gauss_K") {
        double lo = (p.p3 > 0.0) ? p.p3 : 0.05;
        sp.K = sample_trunc_gauss(rng, p.p1, p.p2, lo);
    } else if (d == "lognorm_K" || d == "lognorm_K_q") {
        sp.K = p.p1 * std::exp(p.p2 * rng.normal());
    } else if (d == "weibull_K") {
        double lo = (p.p3 > 0.0) ? p.p3 : 0.01;
        sp.K = sample_weibull(rng, p.p1, p.p2, lo);
    } else if (d == "exp_E0" || d == "exp_E0_hard") {
        sp.E0 = p.p1 * rng.exp1();
        sp.hard_E0 = (d == "exp_E0_hard");
    } else if (d == "gauss_E0" || d == "gauss_E0_hard" || d == "gauss_E0_q") {
        double lo = (p.p3 > 0.0) ? p.p3 : 0.0;
        sp.E0 = sample_trunc_gauss(rng, p.p1, p.p2, lo);
        sp.hard_E0 = (d == "gauss_E0_hard");
    } else if (d == "gauss_E0_cap") {
        // Core barrier E0 survives mild overload sigY <= |sig| < sig_mec (p3, default 2.0),
        // then fails mechanically (E = 0) at |sig| >= sig_mec (prevents unbounded stress diffusion!).
        sp.E0 = sample_trunc_gauss(rng, p.p1, p.p2, 0.0);
        sp.hard_E0 = true;
        sp.sig_mec = (p.p3 > 0.0) ? p.p3 : 2.0;
    } else if (d == "exp_E0_cap") {
        sp.E0 = p.p1 * rng.exp1();
        sp.hard_E0 = true;
        sp.sig_mec = (p.p3 > 0.0) ? p.p3 : 2.0;
    } else if (d == "lognorm_E0" || d == "lognorm_E0_hard") {
        sp.E0 = p.p1 * std::exp(p.p2 * rng.normal());
        sp.hard_E0 = (d == "lognorm_E0_hard");
    } else if (d == "bimod_E0") {
        // p1 = high barrier, p2 = fraction of high-barrier sites (LFS)
        sp.E0 = (rng.uniform() < p.p2) ? p.p1 : 0.0;
        sp.hard_E0 = (p.p3 > 0.5);
    } else if (d == "bimod_sigmay") {
        // p1 = hard sigY, p2 = fraction hard, p3 = soft sigY (default 0.6)
        double soft = (p.p3 > 0.0) ? p.p3 : 0.6;
        sp.sigY = (rng.uniform() < p.p2) ? p.p1 : soft;
    } else if (d == "bimod_K") {
        // p1 = hard K, p2 = fraction hard, p3 = soft K (default 0.5)
        double soft = (p.p3 > 0.0) ? p.p3 : 0.5;
        sp.K = (rng.uniform() < p.p2) ? p.p1 : soft;
    } else if (d == "exp_sigmay") {
        double lo = (p.p3 > 0.0) ? p.p3 : 0.05;
        sp.sigY = std::max(lo, p.p1 * rng.exp1());
    } else if (d == "gauss_trap_pure") {
        // Pure barrier E = E0 (completely ignores stress — for exact control check)
        double lo = (p.p3 > 0.0) ? p.p3 : 0.0;
        sp.E0 = sample_trunc_gauss(rng, p.p1, p.p2, lo);
        sp.K = 0.0; sp.hard_E0 = true;
    } else {
        std::cerr << "Unknown disorder: " << d << "\n";
        std::exit(2);
    }
    return sp;
}

static inline double calc_barrier(double x, double abs_sig, const SiteParams &sp, double alpha) {
    if (abs_sig >= sp.sig_mec) return 0.0;
    if (x <= 0.0) {
        return sp.hard_E0 ? sp.E0 : 0.0;
    }
    return sp.E0 + sp.K * std::pow(x, alpha);
}

struct KWWFit {
    double beta = 1.0;
    double tau_kww = 1.0;
    double rmse_P = 0.0;
    double max_err_P = 0.0;
    double rmse_ll = 0.0;
    int n_pts = 0;
};

// Fixed tau_alpha 1-param fit: P(t) = exp(-(t/tau_alpha)^beta)
static KWWFit fit_kww_fixed_tau(const std::vector<double> &ts, const std::vector<double> &Ps,
                                double tau_alpha, double p_lo, double p_hi) {
    KWWFit res;
    res.tau_kww = tau_alpha;
    std::vector<double> xs, ys, ps;
    for (size_t i = 0; i < ts.size(); ++i) {
        if (Ps[i] >= p_lo && Ps[i] <= p_hi && Ps[i] > 1e-12 && Ps[i] < 1.0 - 1e-12 && ts[i] > 0) {
            double x = std::log(ts[i] / tau_alpha);
            double y = std::log(-std::log(Ps[i]));
            if (std::isfinite(x) && std::isfinite(y)) {
                xs.push_back(x); ys.push_back(y); ps.push_back(Ps[i]);
            }
        }
    }
    res.n_pts = (int)xs.size();
    if (res.n_pts < 3) return res;
    // Initial beta via OLS on y = beta * x
    double sxx = 0, sxy = 0;
    for (int i = 0; i < res.n_pts; ++i) { sxx += xs[i] * xs[i]; sxy += xs[i] * ys[i]; }
    double beta = (sxx > 1e-15) ? std::max(0.05, std::min(3.0, sxy / sxx)) : 1.0;
    // Refine by minimizing sum (P_i - exp(-(t_i/tau_alpha)^beta))^2 using golden-section / Gauss-Newton
    double lo = std::max(0.02, beta * 0.3), hi = std::min(3.0, beta * 2.5);
    auto loss = [&](double b) {
        double s = 0;
        for (int i = 0; i < res.n_pts; ++i) {
            double pf = std::exp(-std::exp(b * xs[i]));
            double d = ps[i] - pf;
            s += d * d;
        }
        return s;
    };
    const double phi = 0.6180339887498949;
    double c = hi - phi * (hi - lo), d = lo + phi * (hi - lo);
    double fc = loss(c), fd = loss(d);
    for (int it = 0; it < 60; ++it) {
        if (fc < fd) { hi = d; d = c; fd = fc; c = hi - phi * (hi - lo); fc = loss(c); }
        else { lo = c; c = d; fc = fd; d = lo + phi * (hi - lo); fd = loss(d); }
    }
    res.beta = 0.5 * (lo + hi);
    double se_p = 0, mx_p = 0, se_l = 0;
    for (int i = 0; i < res.n_pts; ++i) {
        double pf = std::exp(-std::exp(res.beta * xs[i]));
        double ep = std::fabs(ps[i] - pf);
        se_p += ep * ep;
        if (ep > mx_p) mx_p = ep;
        double el = ys[i] - res.beta * xs[i];
        se_l += el * el;
    }
    res.rmse_P = std::sqrt(se_p / res.n_pts);
    res.max_err_P = mx_p;
    res.rmse_ll = std::sqrt(se_l / res.n_pts);
    return res;
}

// Free 2-param fit: P(t) = exp(-(t/tau_kww)^beta)
static KWWFit fit_kww_free(const std::vector<double> &ts, const std::vector<double> &Ps,
                           double p_lo, double p_hi) {
    KWWFit res;
    std::vector<double> lts, ys, ps;
    for (size_t i = 0; i < ts.size(); ++i) {
        if (Ps[i] >= p_lo && Ps[i] <= p_hi && Ps[i] > 1e-12 && Ps[i] < 1.0 - 1e-12 && ts[i] > 0) {
            lts.push_back(std::log(ts[i]));
            ys.push_back(std::log(-std::log(Ps[i])));
            ps.push_back(Ps[i]);
        }
    }
    res.n_pts = (int)lts.size();
    if (res.n_pts < 4) return res;
    double mx = 0, my = 0;
    for (int i = 0; i < res.n_pts; ++i) { mx += lts[i]; my += ys[i]; }
    mx /= res.n_pts; my /= res.n_pts;
    double sxx = 0, sxy = 0;
    for (int i = 0; i < res.n_pts; ++i) {
        double dx = lts[i] - mx;
        sxx += dx * dx;
        sxy += dx * (ys[i] - my);
    }
    double beta = (sxx > 1e-15) ? std::max(0.05, std::min(3.0, sxy / sxx)) : 1.0;
    double ltau = mx - my / beta;
    // Gauss-Newton refinement in P space over (beta, ltau)
    for (int it = 0; it < 30; ++it) {
        double h00 = 0, h01 = 0, h11 = 0, g0 = 0, g1 = 0;
        for (int i = 0; i < res.n_pts; ++i) {
            double u = beta * (lts[i] - ltau);
            double eu = std::exp(std::max(-50.0, std::min(50.0, u)));
            double pf = std::exp(-eu);
            double r = pf - ps[i];
            double j0 = -pf * eu * (lts[i] - ltau);
            double j1 = pf * eu * beta;
            h00 += j0 * j0; h01 += j0 * j1; h11 += j1 * j1;
            g0 += j0 * r; g1 += j1 * r;
        }
        h00 += 1e-9; h11 += 1e-9;
        double det = h00 * h11 - h01 * h01;
        if (std::fabs(det) < 1e-24) break;
        double db = -(h11 * g0 - h01 * g1) / det;
        double dl = -(-h01 * g0 + h00 * g1) / det;
        double step = 1.0;
        auto loss = [&](double b, double lt) {
            double s = 0;
            for (int i = 0; i < res.n_pts; ++i) {
                double u = std::max(-50.0, std::min(50.0, b * (lts[i] - lt)));
                double d = std::exp(-std::exp(u)) - ps[i];
                s += d * d;
            }
            return s;
        };
        double cur = loss(beta, ltau);
        while (step > 1e-4) {
            double nb = std::max(0.02, std::min(3.0, beta + step * db));
            double nl = ltau + step * dl;
            if (loss(nb, nl) < cur) { beta = nb; ltau = nl; break; }
            step *= 0.5;
        }
        if (std::fabs(step * db) < 1e-7 && std::fabs(step * dl) < 1e-7) break;
    }
    res.beta = beta;
    res.tau_kww = std::exp(ltau);
    double se_p = 0, mx_p = 0, se_l = 0;
    for (int i = 0; i < res.n_pts; ++i) {
        double u = std::max(-50.0, std::min(50.0, beta * (lts[i] - ltau)));
        double pf = std::exp(-std::exp(u));
        double ep = std::fabs(ps[i] - pf);
        se_p += ep * ep;
        if (ep > mx_p) mx_p = ep;
        double el = ys[i] - beta * (lts[i] - ltau);
        se_l += el * el;
    }
    res.rmse_P = std::sqrt(se_p / res.n_pts);
    res.max_err_P = mx_p;
    res.rmse_ll = std::sqrt(se_l / res.n_pts);
    return res;
}

static double interp_tau(const std::vector<double> &ts, const std::vector<double> &Ps, double target) {
    for (size_t i = 1; i < ts.size(); ++i) {
        if (Ps[i - 1] >= target && Ps[i] <= target && Ps[i - 1] > Ps[i]) {
            // linear in log(t) vs P (or log(-log P))
            double f = (Ps[i - 1] - target) / (Ps[i - 1] - Ps[i]);
            return std::exp(std::log(ts[i - 1]) * (1.0 - f) + std::log(ts[i]) * f);
        }
    }
    return std::numeric_limits<double>::quiet_NaN();
}

// Compute effective exponent & linear fit of MSD(t) = 4 D t over [t_lo, t_hi]
static double fit_D_from_msd(const std::vector<double> &ts, const std::vector<double> &msd,
                             double t_lo, double t_hi, double &slope_loglog) {
    std::vector<double> xs, ys, lxs, lys;
    for (size_t i = 0; i < ts.size(); ++i) {
        if (ts[i] >= t_lo && ts[i] <= t_hi && msd[i] > 0) {
            xs.push_back(ts[i]); ys.push_back(msd[i]);
            lxs.push_back(std::log(ts[i])); lys.push_back(std::log(msd[i]));
        }
    }
    if (xs.size() < 3) { slope_loglog = std::numeric_limits<double>::quiet_NaN(); return std::numeric_limits<double>::quiet_NaN(); }
    // Ratio estimator sum(t*msd)/sum(t^2) / 4 AND log-log slope check
    double mx = 0, my = 0;
    for (size_t i = 0; i < lxs.size(); ++i) { mx += lxs[i]; my += lys[i]; }
    mx /= lxs.size(); my /= lys.size();
    double sxx = 0, sxy = 0;
    for (size_t i = 0; i < lxs.size(); ++i) {
        sxx += (lxs[i] - mx) * (lxs[i] - mx);
        sxy += (lxs[i] - mx) * (lys[i] - my);
    }
    slope_loglog = (sxx > 0) ? sxy / sxx : 0.0;
    // Weighted least squares of msd / (4*t) (constant in diffusive regime)
    double sum = 0;
    for (size_t i = 0; i < xs.size(); ++i) sum += ys[i] / (4.0 * xs[i]);
    return sum / (double)xs.size();
}

int main(int argc, char **argv) {
    Params p = parse_args(argc, argv);
    int L = p.L;
    int N = L * L;
    if ((L & (L - 1)) != 0) {
        std::cerr << "L must be a power of 2 for built-in FFT\n";
        return 2;
    }
    int mask = L - 1;
    bool is_tensor = (p.model == "tensor");
    bool is_quenched_mode = (p.disorder == "gauss_sigmay_q" || p.disorder == "lognorm_K_q" || p.disorder == "gauss_E0_q");
    double p_renew = is_quenched_mode ? 0.0 : p.p_renew;

    RNG rng(p.seed);

    // Build elastic kernels
    std::vector<std::vector<double>> scalar_kernels;
    TensorKernels tk;
    if (p.coupling == "eshelby" || p.coupling == "mf_shuffled") {
        if (!is_tensor) {
            scalar_kernels = build_scalar_kernels(L, p.n_ori, p.kmode);
            if (p.d_factor != 1.0) {
                for (auto &K : scalar_kernels)
                    for (int i = 1; i < N; ++i) K[i] *= p.d_factor;
            }
        } else {
            tk = build_tensor_kernels(L, p.norm_tensor);
            if (p.d_factor != 1.0) {
                for (int i = 1; i < N; ++i) {
                    tk.Gxxxx[i] *= p.d_factor;
                    tk.Gxyxy[i] *= p.d_factor;
                    tk.Gxxxy[i] *= p.d_factor;
                }
            }
        }
    }
    // Index permutation buffer for exact stress-conserving mf_shuffled control (permutes off-site G[1..N-1])
    std::vector<int> mf_perm;
    if (p.coupling == "mf_shuffled" && N > 1) {
        mf_perm.resize(N - 1);
        for (int k = 0; k < N - 1; ++k) mf_perm[k] = k + 1;
    }

    // Precompute exact elastic displacement lookup table (2D incompressible pure-shear dipole)
    // u_r = (cu * ds / r) * sin(2*(theta - psi)), u_theta = 0
    // In Cartesian: rx = r cos th, ry = r sin th, cos(2psi) & sin(2psi) factor out!
    // sin(2(th-psi)) = (2*rx*ry/r^2)*cos(2psi) - ((rx^2-ry^2)/r^2)*sin(2psi)
    // ux = (cu * ds / r^4) * rx * [2*rx*ry*cos2p - (rx^2-ry^2)*sin2p]
    // uy = (cu * ds / r^4) * ry * [2*rx*ry*cos2p - (rx^2-ry^2)*sin2p]
    std::vector<double> ax_el(N, 0.0), ay_el(N, 0.0), bx_el(N, 0.0), by_el(N, 0.0);
    double el_var_per_ds2 = 0.0;
    for (int ry = 0; ry < L; ++ry) {
        int dy = (ry <= L / 2) ? ry : ry - L;
        for (int rx = 0; rx < L; ++rx) {
            int dx = (rx <= L / 2) ? rx : rx - L;
            if (dx == 0 && dy == 0) continue;
            double r2 = (double)(dx * dx + dy * dy);
            double r4 = r2 * r2;
            double fA = 2.0 * dx * dy / r4;
            double fB = -(double)(dx * dx - dy * dy) / r4;
            int idx = ry * L + rx;
            ax_el[idx] = p.cu * dx * fA;
            ay_el[idx] = p.cu * dy * fA;
            bx_el[idx] = p.cu * dx * fB;
            by_el[idx] = p.cu * dy * fB;
            // Average over random psi: <cos^2(2psi)> = <sin^2(2psi)> = 0.5, <cos sin> = 0
            el_var_per_ds2 += 0.5 * (ax_el[idx]*ax_el[idx] + ay_el[idx]*ay_el[idx] +
                                     bx_el[idx]*bx_el[idx] + by_el[idx]*by_el[idx]);
        }
    }
    el_var_per_ds2 /= (double)N;

    // Site state arrays
    std::vector<double> sig(N, 0.0), sigxx(N, 0.0), sigxy(N, 0.0), thetaY(N, 0.0), sin_th(N, 0.0), cos_th(N, 0.0);
    std::vector<SiteParams> sp(N);
    std::vector<double> Earr(N, 0.0);
    std::vector<int> ori(N, 0);

    // Initialize stresses with force balance (zero row & column sums for scalar; zero mean for tensor)
    if (!is_tensor) {
        for (int i = 0; i < N; ++i) sig[i] = 0.5 * rng.normal();
        for (int y = 0; y < L; ++y) {
            double s = 0; for (int x = 0; x < L; ++x) s += sig[y * L + x];
            s /= L; for (int x = 0; x < L; ++x) sig[y * L + x] -= s;
        }
        for (int x = 0; x < L; ++x) {
            double s = 0; for (int y = 0; y < L; ++y) s += sig[y * L + x];
            s /= L; for (int y = 0; y < L; ++y) sig[y * L + x] -= s;
        }
    } else {
        double mxx = 0, mxy = 0;
        for (int i = 0; i < N; ++i) {
            sigxx[i] = 0.35 * rng.normal();
            sigxy[i] = 0.35 * rng.normal();
            thetaY[i] = 2.0 * PI * rng.uniform();
            sin_th[i] = std::sin(thetaY[i]);
            cos_th[i] = std::cos(thetaY[i]);
            mxx += sigxx[i]; mxy += sigxy[i];
        }
        mxx /= N; mxy /= N;
        for (int i = 0; i < N; ++i) { sigxx[i] -= mxx; sigxy[i] -= mxy; }
    }

    auto site_x = [&](int i) -> double {
        if (!is_tensor) {
            return sp[i].sigY - std::fabs(sig[i]);
        } else {
            double proj = sigxx[i] * std::sin(thetaY[i]) + sigxy[i] * std::cos(thetaY[i]);
            return sp[i].sigY - std::fabs(proj);
        }
    };

    for (int i = 0; i < N; ++i) {
        sp[i] = draw_site_params(p, rng);
        ori[i] = (int)(rng.next() % (uint64_t)p.n_ori);
        double as = is_tensor ? std::fabs(sigxx[i] * sin_th[i] + sigxy[i] * cos_th[i]) : std::fabs(sig[i]);
        Earr[i] = calc_barrier(site_x(i), as, sp[i], p.alpha);
    }

    // Active-site buffer for exact zero-cancellation Gillespie sampling
    std::vector<int> active_idx; active_idx.reserve(N);
    std::vector<double> active_w; active_w.reserve(N);
    double cur_Emin = 1e300;
    double est_Emin = 0.0;
    const double CUT = 60.0; // exp(-60) = 8.7e-27 << float64 precision

    auto rebuild_active = [&]() -> double {
        active_idx.clear(); active_w.clear();
        double emin = 1e300;
        for (int i = 0; i < N; ++i) if (Earr[i] < emin) emin = Earr[i];
        cur_Emin = emin;
        double ecut = emin + CUT * p.T;
        double wsum = 0.0;
        for (int i = 0; i < N; ++i) {
            if (Earr[i] <= ecut) {
                double w = std::exp(-(Earr[i] - emin) / p.T);
                active_idx.push_back(i);
                active_w.push_back(w);
                wsum += w;
            }
        }
        est_Emin = emin;
        return wsum;
    };

    double invT = 1.0 / p.T;
    double last_ds = 0.0;
    double last_psi = 0.0;

    // Helper to redraw site parameters with optional spatial correlation (rho_corr)
    auto redraw_site = [&](int s) {
        SiteParams nsp = draw_site_params(p, rng);
        if (p.rho_corr > 0.0) {
            int sx = s & mask, sy = s / L;
            int n1 = sy * L + ((sx + 1) & mask);
            int n2 = sy * L + ((sx - 1) & mask);
            int n3 = ((sy + 1) & mask) * L + sx;
            int n4 = ((sy - 1) & mask) * L + sx;
            if (p.disorder == "gauss_E0_hard" || p.disorder == "exp_E0_hard" || p.disorder == "gauss_E0" || p.disorder == "exp_E0" || p.disorder == "lognorm_E0_hard") {
                double m_nn = 0.25 * (sp[n1].E0 + sp[n2].E0 + sp[n3].E0 + sp[n4].E0);
                nsp.E0 = std::max(0.0, p.rho_corr * m_nn + (1.0 - p.rho_corr) * nsp.E0);
            } else if (p.disorder == "bimod_E0") {
                // Copy a random neighbor's LFS state with prob rho_corr (Ising-like domain clustering!)
                if (rng.uniform() < p.rho_corr) {
                    int nbs[4] = {n1, n2, n3, n4};
                    nsp.E0 = sp[nbs[rng.next() & 3ULL]].E0;
                }
            } else if (p.disorder == "bimod_sigmay") {
                if (rng.uniform() < p.rho_corr) {
                    int nbs[4] = {n1, n2, n3, n4};
                    nsp.sigY = sp[nbs[rng.next() & 3ULL]].sigY;
                }
            } else if (p.disorder == "gauss_sigmay" || p.disorder == "weibull_sigmay") {
                double m_nn = 0.25 * (sp[n1].sigY + sp[n2].sigY + sp[n3].sigY + sp[n4].sigY);
                double lo = (p.p3 > 0.0) ? p.p3 : 0.05;
                nsp.sigY = std::max(lo, p.rho_corr * m_nn + (1.0 - p.rho_corr) * nsp.sigY);
            }
        }
        sp[s] = nsp;
    };
    auto apply_facilitation = [&](int s) {
        if (p.p_fac <= 0.0) return;
        int sx = s & mask, sy = s / L;
        int nbs[4] = {
            sy * L + ((sx + 1) & mask),
            sy * L + ((sx - 1) & mask),
            ((sy + 1) & mask) * L + sx,
            ((sy - 1) & mask) * L + sx
        };
        for (int k = 0; k < 4; ++k) {
            if (rng.uniform() < p.p_fac) {
                if (p.disorder == "bimod_E0" || p.disorder == "exp_E0_hard" || p.disorder == "gauss_E0_hard" || p.disorder == "lognorm_E0_hard") {
                    // Disruption of adjacent cage/LFS lowers neighbor's E0 by redrawing from fresh distribution
                    sp[nbs[k]] = draw_site_params(p, rng);
                } else {
                    sp[nbs[k]] = draw_site_params(p, rng);
                }
            }
        }
    };

    // One Gillespie step: select site i, advance t by dt, execute plastic event, update Earr and active set
    auto gillespie_step = [&](double &t, int &fired_site, double &wsum_cache) {
        double wsum = wsum_cache;
        double u1 = rng.uniform_pos();
        double u2 = rng.uniform() * wsum;
        int chosen = active_idx.back();
        double acc = 0.0;
        for (size_t k = 0; k < active_idx.size(); ++k) {
            acc += active_w[k];
            if (acc >= u2) { chosen = active_idx[k]; break; }
        }
        // dt = exp(cur_Emin/T) * (-ln u1) / wsum
        double dt = (-std::log(u1) / wsum) * std::exp(cur_Emin * invT);
        if (!std::isfinite(dt)) dt = 1e300;
        t += dt;
        fired_site = chosen;

        int ix = chosen & mask;
        int iy = chosen / L;
        double e_cut_try = est_Emin + CUT * p.T;
        double new_emin = 1e300;
        active_idx.clear();
        active_w.clear();

        if (!is_tensor) {
            double s0 = sig[chosen];
            double sgn = (s0 >= 0.0) ? 1.0 : -1.0;
            double z = p.z0 * rng.exp1();
            double ds = (z + std::fabs(s0) - sp[chosen].sigY) * sgn;
            last_ds = ds;
            int o = ori[chosen];
            last_psi = (PI * 0.5) * o / p.n_ori;

            // Redraw orientation and (with prob p_renew) site parameters after yielding
            ori[chosen] = (int)(rng.next() % (uint64_t)p.n_ori);
            if (p_renew >= 1.0 || (p_renew > 0.0 && rng.uniform() < p_renew)) {
                redraw_site(chosen);
            }
            apply_facilitation(chosen);

            if (p.coupling == "eshelby") {
                const double *G = scalar_kernels[o].data();
                for (int y = 0; y < L; ++y) {
                    int ry = (y - iy) & mask;
                    const double *Grow = G + ry * L;
                    double *srow = sig.data() + y * L;
                    int split = L - ix;
                    // rx = (x - ix) & mask: for x in [0, ix), rx = x + (L - ix); for x in [ix, L), rx = x - ix
                    for (int x = 0; x < ix; ++x) srow[x] += ds * Grow[x + split];
                    for (int x = ix; x < L; ++x) srow[x] += ds * Grow[x - ix];
                }
            } else if (p.coupling == "mf_shuffled") {
                // Exact stress-conserving random spatial permutation of off-site propagator G[1..N-1]
                const double *G = scalar_kernels[o].data();
                sig[chosen] += ds * G[0];
                for (int k = N - 2; k > 0; --k) {
                    int r = (int)(rng.next() % (uint64_t)(k + 1));
                    std::swap(mf_perm[k], mf_perm[r]);
                }
                int pidx = 0;
                for (int j = 0; j < chosen; ++j) sig[j] += ds * G[mf_perm[pidx++]];
                for (int j = chosen + 1; j < N; ++j) sig[j] += ds * G[mf_perm[pidx++]];
            } else { // none: exact non-interacting control (local stress resets directly)
                sig[chosen] -= ds;
            }

            // Recompute barriers & track active candidates
            if (p.coupling == "none") {
                double as = std::fabs(sig[chosen]);
                double e = calc_barrier(sp[chosen].sigY - as, as, sp[chosen], p.alpha);
                Earr[chosen] = e;
                if (p.p_fac > 0.0) {
                    int nbs[4] = {
                        iy * L + ((ix + 1) & mask), iy * L + ((ix - 1) & mask),
                        ((iy + 1) & mask) * L + ix, ((iy - 1) & mask) * L + ix
                    };
                    for (int nb : nbs) {
                        double asb = std::fabs(sig[nb]);
                        Earr[nb] = calc_barrier(sp[nb].sigY - asb, asb, sp[nb], p.alpha);
                    }
                }
                wsum_cache = rebuild_active();
                return;
            }
            if (p.alpha == 1.5) {
                for (int j = 0; j < N; ++j) {
                    double as = std::fabs(sig[j]);
                    double e;
                    if (as >= sp[j].sig_mec) e = 0.0;
                    else {
                        double x = sp[j].sigY - as;
                        e = (x <= 0.0) ? (sp[j].hard_E0 ? sp[j].E0 : 0.0) : (sp[j].E0 + sp[j].K * x * std::sqrt(x));
                    }
                    Earr[j] = e;
                    if (e < new_emin) new_emin = e;
                    if (e <= e_cut_try) active_idx.push_back(j);
                }
            } else if (p.alpha == 1.0) {
                for (int j = 0; j < N; ++j) {
                    double as = std::fabs(sig[j]);
                    double e;
                    if (as >= sp[j].sig_mec) e = 0.0;
                    else {
                        double x = sp[j].sigY - as;
                        e = (x <= 0.0) ? (sp[j].hard_E0 ? sp[j].E0 : 0.0) : (sp[j].E0 + sp[j].K * x);
                    }
                    Earr[j] = e;
                    if (e < new_emin) new_emin = e;
                    if (e <= e_cut_try) active_idx.push_back(j);
                }
            } else {
                for (int j = 0; j < N; ++j) {
                    double as = std::fabs(sig[j]);
                    double e;
                    if (as >= sp[j].sig_mec) e = 0.0;
                    else {
                        double x = sp[j].sigY - as;
                        e = (x <= 0.0) ? (sp[j].hard_E0 ? sp[j].E0 : 0.0) : (sp[j].E0 + sp[j].K * std::pow(x, p.alpha));
                    }
                    Earr[j] = e;
                    if (e < new_emin) new_emin = e;
                    if (e <= e_cut_try) active_idx.push_back(j);
                }
            }
        } else {
            // Tensorial model (Tahaei et al. PRX 2023 Eqs. A2-A6)
            double th = thetaY[chosen];
            double st = std::sin(th), ct = std::cos(th);
            double proj = sigxx[chosen] * st + sigxy[chosen] * ct;
            double sgn = (proj >= 0.0) ? 1.0 : -1.0;
            double x0 = sp[chosen].sigY - std::fabs(proj);
            double z = p.z0 * rng.exp1();
            double mag = (z - x0) * sgn;
            double dsxx = mag * st;
            double dsxy = mag * ct;
            last_ds = mag;
            last_psi = 0.25 * PI - 0.5 * th; // angle of dipole (pure shear eigenstrain direction)

            thetaY[chosen] = 2.0 * PI * rng.uniform();
            sin_th[chosen] = std::sin(thetaY[chosen]);
            cos_th[chosen] = std::cos(thetaY[chosen]);
            if (p_renew >= 1.0 || (p_renew > 0.0 && rng.uniform() < p_renew)) {
                redraw_site(chosen);
            }
            apply_facilitation(chosen);

            if (p.coupling == "eshelby") {
                const double *G1 = tk.Gxxxx.data();
                const double *G2 = tk.Gxyxy.data();
                const double *G3 = tk.Gxxxy.data();
                for (int y = 0; y < L; ++y) {
                    int ry = (y - iy) & mask;
                    int roff = ry * L;
                    int yoff = y * L;
                    for (int x = 0; x < L; ++x) {
                        int rx = (x - ix) & mask;
                        int gidx = roff + rx;
                        int j = yoff + x;
                        sigxx[j] += G1[gidx] * dsxx + G3[gidx] * dsxy;
                        sigxy[j] += G3[gidx] * dsxx + G2[gidx] * dsxy;
                    }
                }
            } else if (p.coupling == "mf_shuffled") {
                // Exact stress-conserving random spatial permutation of off-site tensor propagator (G1,G2,G3)[1..N-1]
                const double *G1 = tk.Gxxxx.data();
                const double *G2 = tk.Gxyxy.data();
                const double *G3 = tk.Gxxxy.data();
                sigxx[chosen] += G1[0] * dsxx + G3[0] * dsxy;
                sigxy[chosen] += G3[0] * dsxx + G2[0] * dsxy;
                for (int k = N - 2; k > 0; --k) {
                    int r = (int)(rng.next() % (uint64_t)(k + 1));
                    std::swap(mf_perm[k], mf_perm[r]);
                }
                int pidx = 0;
                for (int j = 0; j < chosen; ++j) {
                    int gidx = mf_perm[pidx++];
                    sigxx[j] += G1[gidx] * dsxx + G3[gidx] * dsxy;
                    sigxy[j] += G3[gidx] * dsxx + G2[gidx] * dsxy;
                }
                for (int j = chosen + 1; j < N; ++j) {
                    int gidx = mf_perm[pidx++];
                    sigxx[j] += G1[gidx] * dsxx + G3[gidx] * dsxy;
                    sigxy[j] += G3[gidx] * dsxx + G2[gidx] * dsxy;
                }
            } else {
                sigxx[chosen] -= dsxx;
                sigxy[chosen] -= dsxy;
                double pj = sigxx[chosen] * sin_th[chosen] + sigxy[chosen] * cos_th[chosen];
                double as = std::fabs(pj);
                Earr[chosen] = calc_barrier(sp[chosen].sigY - as, as, sp[chosen], p.alpha);
                wsum_cache = rebuild_active();
                return;
            }

            if (p.alpha == 1.5) {
                for (int j = 0; j < N; ++j) {
                    double pj = sigxx[j] * sin_th[j] + sigxy[j] * cos_th[j];
                    double as = std::fabs(pj);
                    double e;
                    if (as >= sp[j].sig_mec) e = 0.0;
                    else {
                        double x = sp[j].sigY - as;
                        e = (x <= 0.0) ? (sp[j].hard_E0 ? sp[j].E0 : 0.0) : (sp[j].E0 + sp[j].K * x * std::sqrt(x));
                    }
                    Earr[j] = e;
                    if (e < new_emin) new_emin = e;
                    if (e <= e_cut_try) active_idx.push_back(j);
                }
            } else {
                for (int j = 0; j < N; ++j) {
                    double pj = sigxx[j] * sin_th[j] + sigxy[j] * cos_th[j];
                    double as = std::fabs(pj);
                    double e;
                    if (as >= sp[j].sig_mec) e = 0.0;
                    else {
                        double x = sp[j].sigY - as;
                        e = (x <= 0.0) ? (sp[j].hard_E0 ? sp[j].E0 : 0.0) : (sp[j].E0 + sp[j].K * std::pow(x, p.alpha));
                    }
                    Earr[j] = e;
                    if (e < new_emin) new_emin = e;
                    if (e <= e_cut_try) active_idx.push_back(j);
                }
            }
        }

        // Exactness check: if new_emin <= est_Emin, then e_cut_try >= new_emin + CUT*T so active_idx is a complete superset!
        if (new_emin <= est_Emin && !active_idx.empty()) {
            cur_Emin = new_emin;
            double ecut = new_emin + CUT * p.T;
            double ws = 0.0;
            size_t out_n = 0;
            active_w.resize(active_idx.size());
            for (size_t k = 0; k < active_idx.size(); ++k) {
                int j = active_idx[k];
                double e = Earr[j];
                if (e <= ecut) {
                    double w = std::exp(-(e - new_emin) * invT);
                    active_idx[out_n] = j;
                    active_w[out_n] = w;
                    ws += w;
                    ++out_n;
                }
            }
            active_idx.resize(out_n);
            active_w.resize(out_n);
            est_Emin = new_emin;
            wsum_cache = ws;
        } else {
            wsum_cache = rebuild_active();
        }
    };

    // --- Wait: pilot equilibration & auto-sizing if eq_events/prod_events == 0 ---
    double wsum = rebuild_active();
    double t = 0.0;
    int fired = 0;
    uint64_t eq_ev = p.eq_events;
    uint64_t prod_ev = p.prod_events;

    if (eq_ev == 0) {
        // Burn-in at least 5*N events (capped at max_eq_events), estimate events per tau_alpha via median gap or 1/e of forward persistence
        uint64_t burn = std::min<uint64_t>((uint64_t)(8 * N), p.max_eq_events / 2);
        for (uint64_t e = 0; e < burn; ++e) gillespie_step(t, fired, wsum);
        // Pilot run of 4*N events (up to max_eq_events/2) to estimate current tau_alpha
        double t_p0 = t;
        std::vector<char> seen(N, 0);
        int n_seen = 0;
        double t_half = -1.0, t_e = -1.0;
        uint64_t ev_e = 0;
        uint64_t pilot_cap = std::min<uint64_t>(p.max_eq_events / 2, (uint64_t)(20 * N));
        if (pilot_cap < (uint64_t)(4 * N)) pilot_cap = 4 * N;
        uint64_t e_pil = 0;
        for (; e_pil < pilot_cap; ++e_pil) {
            gillespie_step(t, fired, wsum);
            if (!seen[fired]) {
                seen[fired] = 1; ++n_seen;
                double frac = 1.0 - (double)n_seen / N;
                if (t_half < 0 && frac <= 0.5) t_half = t - t_p0;
                if (t_e < 0 && frac <= 1.0 / std::exp(1.0)) { t_e = t - t_p0; ev_e = e_pil + 1; break; }
            }
        }
        if (ev_e == 0) {
            // Very heterogeneous: extrapolate roughly
            double frac_rel = std::max(0.05, (double)n_seen / N);
            ev_e = (uint64_t)std::min<double>(1e7, (double)e_pil / frac_rel * 1.2);
        }
        eq_ev = (uint64_t)std::min<double>((double)p.max_eq_events, std::max<double>(5.0 * N, p.eq_tau * ev_e));
        if (prod_ev == 0) {
            prod_ev = (uint64_t)std::min<double>((double)p.max_events, std::max<double>(10.0 * N, p.prod_tau * ev_e));
        }
        // Finish remaining eq_ev beyond burn + e_pil
        uint64_t done_eq = burn + e_pil;
        for (uint64_t e = done_eq; e < eq_ev; ++e) gillespie_step(t, fired, wsum);
    } else {
        for (uint64_t e = 0; e < eq_ev; ++e) gillespie_step(t, fired, wsum);
        if (prod_ev == 0) prod_ev = std::min<uint64_t>(p.max_events, (uint64_t)(40 * N));
    }

    int n_passes = (p.double_check && p.eq_events > 0 && p.prod_events > 0 && p.eq_events >= p.prod_events) ? 2 : 1;
    std::string orig_out_prefix = p.out_prefix;
    for (int pass = 0; pass < n_passes; ++pass) {
        if (pass == 1) {
            uint64_t gap = p.eq_events - p.prod_events;
            for (uint64_t e = 0; e < gap; ++e) gillespie_step(t, fired, wsum);
            eq_ev = 2 * p.eq_events;
            if (!orig_out_prefix.empty()) p.out_prefix = orig_out_prefix + "_2x";
        }
    // --- Production measurement pass ---
    // Two-pass design? No, single streaming pass! Record lightweight event stream (site, t, ds, psi)?
    // At 3e6 events, (uint16_t site, float dt)? Better: store (int site, double t) = 12 bytes/event -> 36 MB max!
    // Storing the exact production stream makes exact censoring-free P(t), exact P_fwd(t),
    // exact first-half/second-half stationarity, exact uniform-origin chi_4(t), and exact MSD(t)
    // completely clean and trivial to verify!
    std::vector<int> ev_site; ev_site.reserve(std::min<uint64_t>(prod_ev, 5000000ULL));
    std::vector<double> ev_t; ev_t.reserve(std::min<uint64_t>(prod_ev, 5000000ULL));

    // Also measure barrier distribution P_eq(E) and stress stats at snapshots during production
    std::vector<double> E_samples;
    std::vector<double> sig_samples;
    uint64_t snap_every = std::max<uint64_t>(1, prod_ev / 40);
    double sum_E_eq = 0.0, sum_Emin = 0.0, sum_sig = 0.0, sum_sig2 = 0.0;
    int n_snaps = 0;
    double mean_abs_sig_drift = 0.0;

    // Track explicit elastic tracers in real time (Rule 2)
    int n_el = std::min(p.n_el_tracers, N);
    std::vector<int> tr_site(N);
    std::vector<double> tr_x(N, 0.0), tr_y(N, 0.0); // Rule 1a mobile hopping tracer (ALL N sites!)
    for (int k = 0; k < N; ++k) tr_site[k] = k;
    // Occupancy list: which tracers are currently on site i
    std::vector<std::vector<int>> site_tr(N);
    for (int k = 0; k < N; ++k) site_tr[k].push_back(k);

    // Explicit elastic displacement accumulators for subset [0, n_el)
    std::vector<double> el_x(n_el, 0.0), el_y(n_el, 0.0);
    std::vector<int> el_host(n_el);
    for (int k = 0; k < n_el; ++k) el_host[k] = (int)((uint64_t)k * N / n_el);
    std::vector<double> hop_el_x(n_el, 0.0), hop_el_y(n_el, 0.0); // Rule 1a hop for el tracers
    // For MSD recording of tracers at snapshots in physical time, we track event counts and store snapshots!
    double t_start = t;
    const int dxs[4] = {1, -1, 0, 0};
    const int dys[4] = {0, 0, 1, -1};

    // We'll take ~4000 evenly-spaced? Wait: first run prod_ev events, record ev_site, ev_t, and
    // for MSD of Rule 1a we can replay ev_site in 0.02s at any exact uniform lag grid!
    // For Rule 2 (elastic tracers), store (el_x, el_y) snapshots at 256 uniformly spaced event indices? No,
    // physical time spacing matters! Better: do a short online estimate of t_prod or store per-tracer
    // cumulative displacement increments in 500 event bins? Even cleaner: store elastic displacement
    // directly for `n_el` tracers at M_el = 512 snapshots (we know elapsed dt after burnin -> not exact uniform).
    // Even better: store elastic `el_x, el_y` whenever `t - t_start >= next_el_snap`, using a rough `T_est`
    // and storing `(t_rel, el_x, el_y, hop_el_x, hop_el_y)` — actually storing `el_ds` and `el_psi` in
    // `ev_ds, ev_psi` (2 floats = 8 bytes/event -> 24MB) allows exact replay for uniform time origins!
    std::vector<float> ev_ds; ev_ds.reserve(std::min<uint64_t>(prod_ev, 5000000ULL));
    std::vector<float> ev_psi; ev_psi.reserve(std::min<uint64_t>(prod_ev, 5000000ULL));
    double sum_ds2 = 0.0;

    // Also run exact stress-mean drift check
    for (uint64_t e = 0; e < prod_ev; ++e) {
        gillespie_step(t, fired, wsum);
        ev_site.push_back(fired);
        ev_t.push_back(t - t_start);
        ev_ds.push_back((float)last_ds);
        ev_psi.push_back((float)last_psi);
        sum_ds2 += last_ds * last_ds;

        if (e % snap_every == 0) {
            double se = 0, ss = 0, ss2 = 0;
            double em = 1e300;
            for (int j = 0; j < N; ++j) {
                se += Earr[j];
                if (Earr[j] < em) em = Earr[j];
                double sv = is_tensor ? sigxx[j] : sig[j];
                ss += sv; ss2 += sv * sv;
            }
            sum_E_eq += se / N;
            sum_Emin += em;
            sum_sig += ss / N;
            sum_sig2 += ss2 / N;
            double drift = std::fabs(ss / N);
            if (drift > mean_abs_sig_drift) mean_abs_sig_drift = drift;
            if (p.dump_curves) {
                // Subsample 512 sites for distribution output
                for (int k = 0; k < std::min(N, 512); ++k) {
                    int j = (k * 997) % N;
                    E_samples.push_back(Earr[j]);
                    sig_samples.push_back(is_tensor ? sigxx[j] : sig[j]);
                }
            }
            ++n_snaps;
        }
    }

    double T_win = t - t_start;
    double mean_E_eq = sum_E_eq / n_snaps;
    double mean_Emin = sum_Emin / n_snaps;
    double mean_sig = sum_sig / n_snaps;
    double std_sig = std::sqrt(std::max(0.0, sum_sig2 / n_snaps - mean_sig * mean_sig));
    double D_onsite = 0.25 * (double)prod_ev / ((double)N * T_win);
    double D_el_theory = 0.25 * el_var_per_ds2 * (sum_ds2 / T_win);

    // --- Helper: compute exact censoring-free P(t) on a time subwindow [ta, tb] with max lag tmax ---
    // Uses exact origin window [ta, ta + T0] where T0 = tb - ta - tmax > 0.
    auto compute_exact_P = [&](double ta, double tb, const std::vector<double> &lags) -> std::vector<double> {
        double tmax = lags.back();
        double T0 = (tb - ta) - tmax;
        std::vector<double> Psum(lags.size(), 0.0);
        if (T0 <= 0.0) return Psum;
        // Collect per-site gaps inside [ta, tb]
        std::vector<double> last_s(N, ta);
        // Binary search start index
        auto it_start = std::lower_bound(ev_t.begin(), ev_t.end(), ta);
        auto it_end = std::upper_bound(ev_t.begin(), ev_t.end(), tb);
        size_t i0 = (size_t)(it_start - ev_t.begin());
        size_t i1 = (size_t)(it_end - ev_t.begin());
        // Interior gap optimization: use fine log-histogram for gaps with b <= ta + T0
        double t_cut = ta + T0;
        const int NB = 2000;
        double lmin = std::log(std::max(1e-300, lags.front() * 0.5));
        double lmax = std::log(std::max(lags.front() * 1.1, tmax));
        double dl = (lmax - lmin) / NB;
        std::vector<double> h_cnt(NB + 1, 0.0), h_sum(NB + 1, 0.0);
        auto add_interior = [&](double w) {
            if (w <= lags.front() * 0.5) return;
            double lw = std::log(w);
            int b = (int)((lw - lmin) / dl);
            if (b < 0) return;
            if (b >= NB) b = NB;
            h_cnt[b] += 1.0; h_sum[b] += w;
        };
        auto add_crossing = [&](double a, double b) {
            // Exact overlap of (t0, t0+lag] subset [a, b) for t0 in [ta, t_cut]
            if (a >= t_cut) return;
            double hi0 = b - a;
            for (size_t g = 0; g < lags.size(); ++g) {
                double lg = lags[g];
                if (lg >= hi0) break;
                double hi = std::min(b - lg, t_cut);
                if (hi > a) Psum[g] += (hi - a);
            }
        };
        for (size_t k = i0; k < i1; ++k) {
            int s = ev_site[k];
            double b = ev_t[k];
            double a = last_s[s];
            last_s[s] = b;
            if (b <= t_cut) add_interior(b - a);
            else add_crossing(a, b);
        }
        for (int s = 0; s < N; ++s) {
            add_crossing(last_s[s], tb);
        }
        // Suffix sums of interior histogram
        std::vector<double> sc(NB + 2, 0.0), sw(NB + 2, 0.0);
        for (int b = NB; b >= 0; --b) { sc[b] = sc[b + 1] + h_cnt[b]; sw[b] = sw[b + 1] + h_sum[b]; }
        for (size_t g = 0; g < lags.size(); ++g) {
            double lg = lags[g];
            double ll = std::log(lg);
            int b = (int)std::floor((ll - lmin) / dl);
            if (b < 0) b = 0;
            if (b > NB) { Psum[g] /= (N * T0); continue; }
            // Full bins above b
            double add = sw[b + 1] - lg * sc[b + 1];
            // Partial bin b: approximate bin center? Better: if NB=2000 over ~10 decades, bin width is 1%,
            // take midpoint fraction of bin b where w > lg
            double wlo = std::exp(lmin + b * dl);
            double whi = std::exp(lmin + (b + 1) * dl);
            if (b < NB && whi > lg) {
                double wc = (h_cnt[b] > 0) ? (h_sum[b] / h_cnt[b]) : 0.5 * (wlo + whi);
                if (wc > lg) add += h_cnt[b] * (wc - lg);
            }
            Psum[g] = (Psum[g] + add) / ((double)N * T0);
        }
        return Psum;
    };

    // Quick forward persistence from t_start=0 to get exact rough tau_alpha for lag grid!
    double tau_rough = T_win / 20.0;
    {
        std::vector<char> seen(N, 0);
        int ns = 0;
        for (size_t k = 0; k < ev_site.size(); ++k) {
            if (!seen[ev_site[k]]) {
                seen[ev_site[k]] = 1; ++ns;
                if (1.0 - (double)ns / N <= 1.0 / std::exp(1.0)) {
                    tau_rough = ev_t[k];
                    break;
                }
            }
        }
    }
    if (tau_rough <= 0.0) tau_rough = T_win / 20.0;
    double tmax = std::min(T_win * 0.45, p.t_max_mult * tau_rough);
    double tmin = std::max(1e-300, tau_rough * 1e-4);
    if (tmax <= tmin * 10.0) tmax = T_win * 0.45;
    if (tmin >= tmax * 0.1) tmin = tmax * 1e-4;

    // Build log-spaced lag grid
    std::vector<double> lags;
    int n_lags = std::max(40, (int)std::ceil(std::log10(tmax / tmin) * p.n_lags_per_dec));
    if (n_lags > 220) n_lags = 220;
    lags.resize(n_lags);
    for (int g = 0; g < n_lags; ++g) {
        lags[g] = tmin * std::pow(tmax / tmin, (double)g / (n_lags - 1));
    }

    std::vector<double> P = compute_exact_P(0.0, T_win, lags);
    double tau_alpha = interp_tau(lags, P, 1.0 / std::exp(1.0));
    double tau_half = interp_tau(lags, P, 0.5);
    // If tau_alpha wasn't reached inside tmax, extend tmax up to 0.75*T_win and recompute once!
    if (!std::isfinite(tau_alpha) && T_win * 0.75 > tmax * 1.1) {
        tmax = T_win * 0.75;
        n_lags = std::min(220, std::max(40, (int)std::ceil(std::log10(tmax / tmin) * p.n_lags_per_dec)));
        lags.resize(n_lags);
        for (int g = 0; g < n_lags; ++g) {
            lags[g] = tmin * std::pow(tmax / tmin, (double)g / (n_lags - 1));
        }
        P = compute_exact_P(0.0, T_win, lags);
        tau_alpha = interp_tau(lags, P, 1.0 / std::exp(1.0));
        tau_half = interp_tau(lags, P, 0.5);
    }

    // Equilibration/stationarity check: P on first half vs second half + forward persistence from t=0
    double tau_h1 = std::numeric_limits<double>::quiet_NaN();
    double tau_h2 = std::numeric_limits<double>::quiet_NaN();
    double beta_h1 = std::numeric_limits<double>::quiet_NaN();
    double beta_h2 = std::numeric_limits<double>::quiet_NaN();
    double max_dP_halves = std::numeric_limits<double>::quiet_NaN();
    if (p.eq_check && T_win * 0.5 > tmax * 1.15) {
        auto P1 = compute_exact_P(0.0, 0.5 * T_win, lags);
        auto P2 = compute_exact_P(0.5 * T_win, T_win, lags);
        tau_h1 = interp_tau(lags, P1, 1.0 / std::exp(1.0));
        tau_h2 = interp_tau(lags, P2, 1.0 / std::exp(1.0));
        if (std::isfinite(tau_h1)) beta_h1 = fit_kww_fixed_tau(lags, P1, tau_h1, 0.1, 0.9).beta;
        if (std::isfinite(tau_h2)) beta_h2 = fit_kww_fixed_tau(lags, P2, tau_h2, 0.1, 0.9).beta;
        max_dP_halves = 0.0;
        for (size_t g = 0; g < lags.size(); ++g)
            max_dP_halves = std::max(max_dP_halves, std::fabs(P1[g] - P2[g]));
    }

    // KWW fits in multiple windows (check robustness!)
    KWWFit kf_10_90, kf_05_95, kf_10_80, kf_free;
    if (std::isfinite(tau_alpha)) {
        kf_10_90 = fit_kww_fixed_tau(lags, P, tau_alpha, 0.10, 0.90);
        kf_05_95 = fit_kww_fixed_tau(lags, P, tau_alpha, 0.05, 0.95);
        kf_10_80 = fit_kww_fixed_tau(lags, P, tau_alpha, 0.10, 0.80);
        kf_free  = fit_kww_free(lags, P, 0.10, 0.90);
    }

    // --- chi_4(t) from uniformly spaced time origins t_0 in [0, T_win - tmax] ---
    // Use M_orig = min(40, max(10, floor(T_win / (0.5 * tau_alpha))))
    std::vector<double> chi4(lags.size(), 0.0);
    double chi4_peak = 0.0, t_star = 0.0;
    int M_orig = 0;
    if (std::isfinite(tau_alpha) && T_win > tmax) {
        double T0 = T_win - tmax;
        M_orig = std::max(10, std::min(60, (int)std::floor(T0 / (0.5 * tau_alpha)) + 1));
        std::vector<double> sumP(lags.size(), 0.0), sumP2(lags.size(), 0.0);
        std::vector<double> first_ev(N, 0.0);
        for (int m = 0; m < M_orig; ++m) {
            double t0 = (M_orig == 1) ? 0.0 : T0 * m / (M_orig - 1);
            std::fill(first_ev.begin(), first_ev.end(), tmax + 1.0);
            auto it0 = std::lower_bound(ev_t.begin(), ev_t.end(), t0);
            auto it1 = std::upper_bound(ev_t.begin(), ev_t.end(), t0 + tmax);
            for (auto it = it0; it != it1; ++it) {
                size_t k = (size_t)(it - ev_t.begin());
                int s = ev_site[k];
                double dt = *it - t0;
                if (dt < first_ev[s]) first_ev[s] = dt;
            }
            // Count fraction of sites with first_ev[s] > lag
            std::sort(first_ev.begin(), first_ev.end());
            size_t ptr = 0;
            for (size_t g = 0; g < lags.size(); ++g) {
                while (ptr < (size_t)N && first_ev[ptr] <= lags[g]) ++ptr;
                double pm = 1.0 - (double)ptr / N;
                sumP[g] += pm;
                sumP2[g] += pm * pm;
            }
        }
        for (size_t g = 0; g < lags.size(); ++g) {
            double mp = sumP[g] / M_orig;
            double mp2 = sumP2[g] / M_orig;
            chi4[g] = N * std::max(0.0, mp2 - mp * mp);
            if (chi4[g] > chi4_peak) { chi4_peak = chi4[g]; t_star = lags[g]; }
        }
    }

    // --- Tracer MSD(t) for Rule 1a (mobile hopping tracer) + non-Gaussian alpha_2(t) ---
    // Choose a lag grid covering up to min(0.5*T_win, max(20*tau_alpha, 5*tmax))
    double msd_tmax = std::isfinite(tau_alpha) ? std::min(0.5 * T_win, std::max(p.msd_mult * tau_alpha, 2.0 * tmax)) : 0.5 * T_win;
    double msd_tmin = std::isfinite(tau_alpha) ? std::max(1e-300, tau_alpha * 1e-2) : tmin;
    if (msd_tmax <= msd_tmin * 5.0) msd_tmax = 0.5 * T_win;
    int n_mlags = 50;
    std::vector<double> mlags(n_mlags);
    for (int g = 0; g < n_mlags; ++g) mlags[g] = msd_tmin * std::pow(msd_tmax / msd_tmin, (double)g / (n_mlags - 1));
    std::vector<double> msd_hop(n_mlags, 0.0), r4_hop(n_mlags, 0.0);
    std::vector<double> msd_el(n_mlags, 0.0), msd_tot(n_mlags, 0.0);
    std::vector<double> hop_cnt(n_mlags, 0.0);

    // Replay ev_site for Rule 1a (ALL N mobile hopping tracers) over M_tr origins in [0, T_win - msd_tmax]
    int M_tr = 0;
    {
        double T0_tr = T_win - msd_tmax;
        if (T0_tr > 0) {
            M_tr = std::max(5, std::min(30, (int)std::floor(T0_tr / std::max(tau_rough, 1e-300) / 2.0) + 1));
            std::vector<int> cur_site(N), tr_x0(N), tr_y0(N);
            std::vector<std::vector<int>> occ(N);
            std::vector<double> origin_t(M_tr);
            for (int m = 0; m < M_tr; ++m) origin_t[m] = (M_tr == 1) ? 0.0 : T0_tr * m / (M_tr - 1);

            // Reset tracer RNG deterministically
            RNG trng(p.seed ^ 0xA5A55A5A12345678ULL);
            // Active origin snapshots stored at start of each origin
            struct OriginState {
                int m;
                double t0;
                int next_g = 0;
                std::vector<double> x0, y0;
                std::vector<double> ex0, ey0;
            };
            std::vector<int> x_all(N, 0), y_all(N, 0);
            for (int k = 0; k < N; ++k) { cur_site[k] = k; occ[k].push_back(k); }

            // Also track Rule 2 (n_el explicit elastic tracers moving with host)
            std::vector<double> elx(n_el, 0.0), ely(n_el, 0.0);
            std::vector<int> el_tr_id(n_el);
            std::vector<std::vector<int>> el_occ(N);
            for (int k = 0; k < n_el; ++k) {
                int tid = (int)((uint64_t)k * N / n_el);
                el_tr_id[k] = tid;
            }
            // Inverse map from tracer id -> el index (-1 if not tracked for elastic)
            std::vector<int> tid_to_el(N, -1);
            for (int k = 0; k < n_el; ++k) tid_to_el[el_tr_id[k]] = k;

            std::vector<OriginState> active_orig;
            int next_m = 0;
            // For exactness of sampling at t0 + mlags[g], evaluate just before event at t_ev > t0 + mlags[g]
            for (size_t k = 0; k <= ev_site.size(); ++k) {
                double tev = (k < ev_site.size()) ? ev_t[k] : (T_win + 1.0);
                // Start any origins with origin_t[next_m] <= tev
                while (next_m < M_tr && origin_t[next_m] <= tev) {
                    OriginState os;
                    os.m = next_m;
                    os.t0 = origin_t[next_m];
                    os.x0.resize(N); os.y0.resize(N);
                    for (int i = 0; i < N; ++i) { os.x0[i] = x_all[i]; os.y0[i] = y_all[i]; }
                    os.ex0 = elx; os.ey0 = ely;
                    active_orig.push_back(std::move(os));
                    ++next_m;
                }
                // Flush any origin lag targets <= tev (before applying event k)
                size_t keep = 0;
                for (size_t oi = 0; oi < active_orig.size(); ++oi) {
                    auto &os = active_orig[oi];
                    while (os.next_g < n_mlags && os.t0 + mlags[os.next_g] <= tev) {
                        int g = os.next_g;
                        double s2 = 0, s4 = 0;
                        for (int i = 0; i < N; ++i) {
                            double dx = x_all[i] - os.x0[i];
                            double dy = y_all[i] - os.y0[i];
                            double r2 = dx * dx + dy * dy;
                            s2 += r2; s4 += r2 * r2;
                        }
                        msd_hop[g] += s2 / N;
                        r4_hop[g] += s4 / N;
                        double se2 = 0, st2 = 0;
                        for (int ei = 0; ei < n_el; ++ei) {
                            int tid = el_tr_id[ei];
                            double dhx = x_all[tid] - os.x0[tid];
                            double dhy = y_all[tid] - os.y0[tid];
                            double dex = elx[ei] - os.ex0[ei];
                            double dey = ely[ei] - os.ey0[ei];
                            se2 += dex * dex + dey * dey;
                            st2 += (dhx + dex) * (dhx + dex) + (dhy + dey) * (dhy + dey);
                        }
                        msd_el[g] += se2 / n_el;
                        msd_tot[g] += st2 / n_el;
                        hop_cnt[g] += 1.0;
                        ++os.next_g;
                    }
                    if (os.next_g < n_mlags) {
                        if (keep != oi) active_orig[keep] = std::move(os);
                        ++keep;
                    }
                }
                active_orig.resize(keep);

                if (k == ev_site.size()) break;
                int s = ev_site[k];
                int sx = s & mask, sy = s / L;
                // Apply elastic Eshelby displacement to the n_el tracked tracers (at their CURRENT site!)
                double ds = ev_ds[k];
                double psi = ev_psi[k];
                double c2p = std::cos(2.0 * psi), s2p = std::sin(2.0 * psi);
                for (int ei = 0; ei < n_el; ++ei) {
                    int hs = cur_site[el_tr_id[ei]];
                    if (hs == s) continue;
                    int hx = hs & mask, hy = hs / L;
                    int rx = (hx - sx) & mask, ry = (hy - sy) & mask;
                    int gidx = ry * L + rx;
                    elx[ei] += ds * (ax_el[gidx] * c2p + bx_el[gidx] * s2p);
                    ely[ei] += ds * (ay_el[gidx] * c2p + by_el[gidx] * s2p);
                }
                // Apply Rule 1a local hop to ALL tracers currently sitting on site s
                if (!occ[s].empty()) {
                    // Copy list because tracers move to neighbors
                    static std::vector<int> movers;
                    movers.swap(occ[s]);
                    occ[s].clear();
                    for (int tid : movers) {
                        int dir = (int)(trng.next() & 3ULL);
                        int nx = (sx + dxs[dir]) & mask;
                        int ny = (sy + dys[dir]) & mask;
                        int ns = ny * L + nx;
                        x_all[tid] += dxs[dir];
                        y_all[tid] += dys[dir];
                        cur_site[tid] = ns;
                        occ[ns].push_back(tid);
                    }
                }
            }
            for (int g = 0; g < n_mlags; ++g) {
                if (hop_cnt[g] > 0) {
                    msd_hop[g] /= hop_cnt[g];
                    r4_hop[g] /= hop_cnt[g];
                    msd_el[g] /= hop_cnt[g];
                    msd_tot[g] /= hop_cnt[g];
                }
            }
        }
    }

    // Non-Gaussian parameter alpha_2(t) = <r^4> / (2 <r^2>^2) - 1 (in 2D)
    double alpha2_peak = 0.0, t_alpha2 = 0.0;
    for (int g = 0; g < n_mlags; ++g) {
        if (msd_hop[g] > 1e-12) {
            double a2 = r4_hop[g] / (2.0 * msd_hop[g] * msd_hop[g]) - 1.0;
            if (a2 > alpha2_peak) { alpha2_peak = a2; t_alpha2 = mlags[g]; }
        }
    }

    // Fit D_hop, D_el, D_tot in diffusive regime (last decade of mlags, and >= 2*tau_alpha if possible)
    double d_lo = std::isfinite(tau_alpha) ? std::max(msd_tmin, std::min(msd_tmax * 0.2, 2.0 * tau_alpha)) : msd_tmax * 0.2;
    double d_hi = msd_tmax;
    double slope_hop = 0, slope_el = 0, slope_tot = 0;
    double D_hop = fit_D_from_msd(mlags, msd_hop, d_lo, d_hi, slope_hop);
    double D_el = fit_D_from_msd(mlags, msd_el, d_lo, d_hi, slope_el);
    double D_tot = fit_D_from_msd(mlags, msd_tot, d_lo, d_hi, slope_tot);

    // Distinct sites relaxed per tau_alpha and mean events per relaxed site
    double ev_per_site_per_tau = std::isfinite(tau_alpha) ? ((double)prod_ev / N) * (tau_alpha / T_win) : 0.0;

    // Emit machine-readable JSON summary line to stdout
    std::cout << std::setprecision(10) << "{";
    std::cout << "\"model\":\"" << p.model << "\",";
    std::cout << "\"kmode\":\"" << p.kmode << "\",";
    std::cout << "\"coupling\":\"" << p.coupling << "\",";
    std::cout << "\"disorder\":\"" << p.disorder << "\",";
    std::cout << "\"L\":" << L << ",";
    std::cout << "\"T\":" << p.T << ",";
    std::cout << "\"alpha\":" << p.alpha << ",";
    std::cout << "\"z0\":" << p.z0 << ",";
    std::cout << "\"p1\":" << p.p1 << ",";
    std::cout << "\"p2\":" << p.p2 << ",";
    std::cout << "\"p3\":" << p.p3 << ",";
    std::cout << "\"cu\":" << p.cu << ",";
    std::cout << "\"p_renew\":" << p_renew << ",";
    std::cout << "\"p_fac\":" << p.p_fac << ",";
    std::cout << "\"rho_corr\":" << p.rho_corr << ",";
    std::cout << "\"d_factor\":" << p.d_factor << ",";
    std::cout << "\"seed\":" << p.seed << ",";
    std::cout << "\"eq_events\":" << eq_ev << ",";
    std::cout << "\"prod_events\":" << prod_ev << ",";
    std::cout << "\"T_win\":" << T_win << ",";
    std::cout << "\"tau_alpha\":" << (std::isfinite(tau_alpha) ? tau_alpha : -1.0) << ",";
    std::cout << "\"tau_half\":" << (std::isfinite(tau_half) ? tau_half : -1.0) << ",";
    std::cout << "\"ev_per_site_tau\":" << ev_per_site_per_tau << ",";
    std::cout << "\"beta_10_90\":" << kf_10_90.beta << ",";
    std::cout << "\"rmse_10_90\":" << kf_10_90.rmse_P << ",";
    std::cout << "\"maxerr_10_90\":" << kf_10_90.max_err_P << ",";
    std::cout << "\"rmsll_10_90\":" << kf_10_90.rmse_ll << ",";
    std::cout << "\"npts_10_90\":" << kf_10_90.n_pts << ",";
    std::cout << "\"beta_05_95\":" << kf_05_95.beta << ",";
    std::cout << "\"rmse_05_95\":" << kf_05_95.rmse_P << ",";
    std::cout << "\"beta_10_80\":" << kf_10_80.beta << ",";
    std::cout << "\"beta_free\":" << kf_free.beta << ",";
    std::cout << "\"tau_free\":" << kf_free.tau_kww << ",";
    std::cout << "\"rmse_free\":" << kf_free.rmse_P << ",";
    std::cout << "\"chi4_peak\":" << chi4_peak << ",";
    std::cout << "\"t_star\":" << t_star << ",";
    std::cout << "\"M_orig\":" << M_orig << ",";
    std::cout << "\"alpha2_peak\":" << alpha2_peak << ",";
    std::cout << "\"t_alpha2\":" << t_alpha2 << ",";
    std::cout << "\"D_onsite\":" << D_onsite << ",";
    std::cout << "\"D_hop\":" << (std::isfinite(D_hop) ? D_hop : -1.0) << ",";
    std::cout << "\"slope_hop\":" << (std::isfinite(slope_hop) ? slope_hop : -1.0) << ",";
    std::cout << "\"D_el\":" << (std::isfinite(D_el) ? D_el : -1.0) << ",";
    std::cout << "\"slope_el\":" << (std::isfinite(slope_el) ? slope_el : -1.0) << ",";
    std::cout << "\"D_el_theory\":" << D_el_theory << ",";
    std::cout << "\"D_tot\":" << (std::isfinite(D_tot) ? D_tot : -1.0) << ",";
    std::cout << "\"slope_tot\":" << (std::isfinite(slope_tot) ? slope_tot : -1.0) << ",";
    std::cout << "\"D_onsite_tau\":" << (std::isfinite(tau_alpha) ? D_onsite * tau_alpha : -1.0) << ",";
    std::cout << "\"D_hop_tau\":" << (std::isfinite(tau_alpha) && std::isfinite(D_hop) ? D_hop * tau_alpha : -1.0) << ",";
    std::cout << "\"D_el_tau\":" << (std::isfinite(tau_alpha) && std::isfinite(D_el) ? D_el * tau_alpha : -1.0) << ",";
    std::cout << "\"D_tot_tau\":" << (std::isfinite(tau_alpha) && std::isfinite(D_tot) ? D_tot * tau_alpha : -1.0) << ",";
    std::cout << "\"mean_E_eq\":" << mean_E_eq << ",";
    std::cout << "\"mean_Emin\":" << mean_Emin << ",";
    std::cout << "\"mean_sig\":" << mean_sig << ",";
    std::cout << "\"max_sig_drift\":" << mean_abs_sig_drift << ",";
    std::cout << "\"std_sig\":" << std_sig << ",";
    std::cout << "\"el_var_per_ds2\":" << el_var_per_ds2 << ",";
    std::cout << "\"mean_ds2\":" << (sum_ds2 / prod_ev) << ",";
    std::cout << "\"tau_h1\":" << (std::isfinite(tau_h1) ? tau_h1 : -1.0) << ",";
    std::cout << "\"tau_h2\":" << (std::isfinite(tau_h2) ? tau_h2 : -1.0) << ",";
    std::cout << "\"beta_h1\":" << (std::isfinite(beta_h1) ? beta_h1 : -1.0) << ",";
    std::cout << "\"beta_h2\":" << (std::isfinite(beta_h2) ? beta_h2 : -1.0) << ",";
    std::cout << "\"max_dP_halves\":" << (std::isfinite(max_dP_halves) ? max_dP_halves : -1.0);
    std::cout << "}\n";

    if (p.dump_curves && !p.out_prefix.empty()) {
        std::ofstream fP(p.out_prefix + "_P.csv");
        fP << "t,P,chi4\n" << std::setprecision(10);
        for (size_t g = 0; g < lags.size(); ++g) fP << lags[g] << "," << P[g] << "," << chi4[g] << "\n";
        std::ofstream fM(p.out_prefix + "_MSD.csv");
        fM << "t,msd_hop,msd_el,msd_tot,alpha2\n" << std::setprecision(10);
        for (int g = 0; g < n_mlags; ++g) {
            double a2 = (msd_hop[g] > 1e-12) ? (r4_hop[g] / (2.0 * msd_hop[g] * msd_hop[g]) - 1.0) : 0.0;
            fM << mlags[g] << "," << msd_hop[g] << "," << msd_el[g] << "," << msd_tot[g] << "," << a2 << "\n";
        }
        std::ofstream fD(p.out_prefix + "_dist.csv");
        fD << "E,sig\n" << std::setprecision(8);
        for (size_t i = 0; i < E_samples.size(); ++i) fD << E_samples[i] << "," << sig_samples[i] << "\n";
    }
    } // end pass loop
    return 0;
}
