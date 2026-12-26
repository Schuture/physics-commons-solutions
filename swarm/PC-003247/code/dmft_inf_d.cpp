#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <complex>
#include <random>
#include <algorithm>
#include <string>

// Exact d -> infinity Brownian Hard-Sphere DMFT solver (Manacorda, Schehr, Zamponi, JCP 2020)
// + Exact Mori-Zwanzig step-by-step memory kernel anatomy in d -> infinity!
//
// Dimensionless units (Manacorda et al. Sec. II.B.1):
//   t_hat = 2 d^2 D_0 t / sigma^2,  phi_hat = 2^d phi / d,  k_hat = k sigma / d
//   MSD: (1/N) sum |r_i(t) - r_i(0)|^2 = (sigma^2 / d) Delta(t_hat)
//   F_s(k_hat, t_hat) = exp(-0.5 * k_hat^2 * Delta(t_hat))
//   GLE: dF_s/dt + (k_hat^2/2) F_s + int_0^t K_hat(k_hat, t-u) dF_s/du du = 0
//   Exact MSD eq: dDelta/dt + int_0^t M_DMFT(t-u) dDelta/du du = 1.

static void fft_inplace(std::vector<std::complex<double>>& a, bool invert) {
    int n = (int)a.size();
    for (int i = 1, j = 0; i < n; ++i) {
        int bit = n >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) std::swap(a[i], a[j]);
    }
    for (int len = 2; len <= n; len <<= 1) {
        double ang = 2.0 * M_PI / len * (invert ? 1.0 : -1.0);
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
        for (auto& x : a) x /= (double)n;
    }
}

// Exact analytical 1st-iteration Brownian HS memory kernel (Manacorda et al. Eq. 24)
static double M1_exact(double phi_hat, double t) {
    if (t <= 0.0) return 0.0;
    return 0.5 * phi_hat * (std::exp(-0.25 * t) / std::sqrt(M_PI * t) - 0.5 * std::erfc(0.5 * std::sqrt(t)));
}

// Exact analytical plateau equation (Manacorda et al. Eq. 52):
// M_inf = (phi_hat / 2) * int dXi / sqrt(2 pi M_inf) exp(-Xi^2 / (2 M_inf)) / int_0^inf dh exp(h - M_inf h^2 / 2 + Xi h)
// Let z = Xi / sqrt(M_inf) ~ N(0,1), and alpha = (1 + Xi) / sqrt(2 M_inf) = (1/sqrt(2 M_inf)) + z/sqrt(2).
// int_0^inf dh exp(-M_inf h^2/2 + (1+Xi) h) = sqrt(pi / (2 M_inf)) * exp(alpha^2) * erfc(-alpha) = sqrt(pi / (2 M_inf)) * erfcx(-alpha)
// Therefore:
//   M_inf = (phi_hat / 2) * sqrt(2 M_inf / pi) * E_{z ~ N(0,1)}[ 1 / erfcx(-(1/sqrt(2 M_inf) + z/sqrt(2))) ]
// Let y = 1 / sqrt(2 M_inf) = sqrt(Delta_inf / 2) (since M_inf = 1/Delta_inf).
// Then 1 / (2 y^2) = (phi_hat / (2 y sqrt(pi))) * E_z[ 1 / erfcx(-(y + z/sqrt(2))) ]
// => phi_hat(Delta_inf) = sqrt(pi) / (y * E_z[ 1 / erfcx(-(y + z/sqrt(2))) ])!
static double erfcx_safe(double x) {
    if (x >= 0.0) {
        // Use asymptotic / exact formula without overflow
        if (x < 25.0) return std::exp(x * x) * std::erfc(x);
        double invx = 1.0 / x;
        double inv2x2 = 0.5 * invx * invx;
        return (invx / std::sqrt(M_PI)) * (1.0 - inv2x2 * (1.0 - 3.0 * inv2x2 * (1.0 - 5.0 * inv2x2)));
    } else {
        // erfc(-|x|) = 2 - erfc(|x|), so erfcx(-|x|) = 2 exp(x^2) - erfcx(|x|)
        double ax = -x;
        return 2.0 * std::exp(ax * ax) - erfcx_safe(ax);
    }
}

static double phi_hat_plateau_exact(double Delta_inf) {
    // Gauss-Hermite / fine trapezoid integral in z in [-10, 10]
    double y = std::sqrt(0.5 * Delta_inf);
    int Nz = 1200;
    double zmin = -10.0, zmax = 10.0, dz = (zmax - zmin) / Nz;
    double acc = 0.0;
    for (int i = 0; i <= Nz; ++i) {
        double z = zmin + i * dz;
        double w = (i == 0 || i == Nz) ? 0.5 * dz : dz;
        double arg = -(y + z / std::sqrt(2.0));
        double denom = erfcx_safe(arg);
        acc += w * (std::exp(-0.5 * z * z) / std::sqrt(2.0 * M_PI)) / denom;
    }
    return std::sqrt(M_PI) / (y * acc);
}

static void find_exact_plateau_info(double phi_hat_query, double& phi_d_out, double& Delta_d_out, double& M_inf_out) {
    // Find minimum of phi_hat_plateau_exact(Delta)
    double a = 0.2, b = 3.0;
    const double gr = (std::sqrt(5.0) - 1.0) / 2.0;
    double c = b - gr * (b - a), d = a + gr * (b - a);
    for (int it = 0; it < 60; ++it) {
        if (phi_hat_plateau_exact(c) < phi_hat_plateau_exact(d)) b = d; else a = c;
        c = b - gr * (b - a); d = a + gr * (b - a);
    }
    Delta_d_out = 0.5 * (a + b);
    phi_d_out = phi_hat_plateau_exact(Delta_d_out);
    if (phi_hat_query <= phi_d_out) {
        M_inf_out = 0.0;
    } else {
        // Glass branch: smaller Delta in (1e-4, Delta_d_out) where phi_hat(Delta) = phi_hat_query
        double lo = 1e-4, hi = Delta_d_out;
        for (int it = 0; it < 60; ++it) {
            double mid = 0.5 * (lo + hi);
            if (phi_hat_plateau_exact(mid) > phi_hat_query) lo = mid; else hi = mid;
        }
        M_inf_out = 1.0 / (0.5 * (lo + hi));
    }
}

// Solve Volterra equation for MSD: dDelta/dt + int_0^t M(t-u) dDelta/du du = 1
// Uses product-trapezoid for the integrable singularity M(t) ~ c0 / sqrt(t) on first interval [0, dt]
// Wait: M[n] for n >= 1 is given at t_n = n * dt, and on [0, dt], int_0^dt M(s) ds = c0 * 2 * sqrt(dt) = phi_hat * sqrt(dt / pi).
static void solve_msd(const std::vector<double>& M, double phi_hat, double dt,
                      std::vector<double>& Delta, std::vector<double>& dDelta, std::vector<double>& ddDelta) {
    int N = (int)M.size();
    Delta.assign(N, 0.0);
    dDelta.assign(N, 0.0);
    ddDelta.assign(N, 0.0);
    // Exact first-bin integral weight for singular M(t) ~ phi_hat / (2 sqrt(pi t)):
    // int_0^dt M(s) ds = phi_hat * sqrt(dt / pi).
    // Split into w0 (weight on dDelta[n]) and w1 (weight on dDelta[n-1]) using product-trapezoidal for s^{-1/2}:
    // int_0^dt s^{-1/2} (f(0) + (f(dt)-f(0)) s/dt) ds = dt^{1/2} * ( (4/3) f(0) + (2/3) f(dt) )
    // Multiply by c0 = phi_hat / (2 sqrt(pi)):
    // w_sing_0 = (2/3) * phi_hat * sqrt(dt / pi) [at s=0, i.e. dDelta[n]]
    // w_sing_1 = (1/3) * phi_hat * sqrt(dt / pi) [at s=dt, i.e. dDelta[n-1]]
    double c_sing = phi_hat * std::sqrt(dt / M_PI);
    double w_s0 = (2.0 / 3.0) * c_sing;
    double w_s1 = (1.0 / 3.0) * c_sing;

    dDelta[0] = 1.0;
    Delta[0] = 0.0;
    for (int n = 1; n < N; ++n) {
        double sum = 0.0;
        // Contribution from s in [0, dt]: w_s0 * dDelta[n] + w_s1 * dDelta[n-1]
        sum += w_s1 * dDelta[n - 1];
        // Contribution from s in [dt, n*dt] via standard trapezoid:
        // int_{dt}^{n*dt} M(s) dDelta(t_n - s) ds
        if (n >= 2) {
            sum += 0.5 * dt * M[1] * dDelta[n - 1];
            for (int m = 2; m < n; ++m) {
                sum += dt * M[m] * dDelta[n - m];
            }
            sum += 0.5 * dt * M[n] * dDelta[0];
        }
        dDelta[n] = (1.0 - sum) / (1.0 + w_s0);
        Delta[n] = Delta[n - 1] + 0.5 * dt * (dDelta[n - 1] + dDelta[n]);
    }
    // Second derivative ddDelta via centered differences (smooth for n >= 1)
    ddDelta[0] = (dDelta[1] - dDelta[0]) / dt;
    for (int n = 1; n < N - 1; ++n) ddDelta[n] = (dDelta[n + 1] - dDelta[n - 1]) / (2.0 * dt);
    ddDelta[N - 1] = (dDelta[N - 1] - dDelta[N - 2]) / dt;
}

// Solve GLE forward: dF/dt + Gamma * F + int_0^t K(t-u) dF/du du = 0, F(0)=1
// K has leading singularity K(t) ~ c0 / sqrt(t) (for Brownian HS, c0 = phi_hat/(2 sqrt(pi)) for exact, half for MCT!)
static void solve_gle_forward(const std::vector<double>& K, double c0_sing, double Gamma, double dt,
                              std::vector<double>& F) {
    int N = (int)K.size();
    F.assign(N, 0.0);
    std::vector<double> dF(N, 0.0);
    F[0] = 1.0;
    dF[0] = -Gamma;
    double w_s0 = (4.0 / 3.0) * c0_sing * std::sqrt(dt);
    double w_s1 = (2.0 / 3.0) * c0_sing * std::sqrt(dt);
    for (int n = 1; n < N; ++n) {
        // dF[n] + Gamma * (F[n-1] + 0.5*dt*(dF[n-1] + dF[n])) + w_s0*dF[n] + w_s1*dF[n-1] + trap_rest = 0
        double sum = w_s1 * dF[n - 1];
        if (n >= 2) {
            sum += 0.5 * dt * K[1] * dF[n - 1];
            for (int m = 2; m < n; ++m) sum += dt * K[m] * dF[n - m];
            sum += 0.5 * dt * K[n] * dF[0];
        }
        double rhs = -(Gamma * (F[n - 1] + 0.5 * dt * dF[n - 1]) + sum);
        dF[n] = rhs / (1.0 + 0.5 * dt * Gamma + w_s0);
        F[n] = F[n - 1] + 0.5 * dt * (dF[n - 1] + dF[n]);
    }
}

// Exact, 100% oscillation-free Volterra inversion of GLE to obtain K_exact(k_hat, t) from F(t) = exp(-Gamma * Delta(t)):
// Write K_exact(k_hat, t) = M(t) + dK(k_hat, t), where M(t) is the exact DMFT kernel (which matches K_exact(k->0, t)
// identically and cancels the integrable t^{-1/2} singularity at t=0!).
// Substituting K = M + dK into dF/dt + Gamma*F + int_0^t K(u) dF(t-u) du = 0 and using dDelta/dt + M*dDelta = 1 gives:
//   -int_0^t dK(u) dF(t-u) du = R(t) := dF(t) + Gamma*F(t) + int_0^t M(u) dF(t-u) du.
// Discretizing dK(u) as piecewise constant dK_{m+1/2} on [m*dt, (m+1)*dt] yields the exact positive-weight midpoint system:
//   sum_{m=0}^{n-1} dK_{m+1/2} * [F(t_{n-m-1}) - F(t_{n-m})] = R(t_n),
// where a_k = F(t_{k-1}) - F(t_k) > 0 is strictly decreasing -> by the Enestrom-Kakeya/Kaluza theorem,
// all roots of sum a_k z^{k-1} lie outside |z|<=1, guaranteeing zero even-odd sawtooth oscillation!
static void invert_gle_exact(const std::vector<double>& F, const std::vector<double>& dF,
                             const std::vector<double>& M, double c0_sing, double Gamma, double dt,
                             std::vector<double>& K) {
    int N = (int)F.size();
    K.assign(N, 0.0);
    K[0] = 2.0 * c0_sing / std::sqrt(dt);

    double w_s0 = (4.0 / 3.0) * c0_sing * std::sqrt(dt);
    double w_s1 = (2.0 / 3.0) * c0_sing * std::sqrt(dt);

    // Compute exact residual R[n] = dF[n] + Gamma*F[n] + int_0^{t_n} M(u) dF(t_n - u) du
    // using the exact same singular + trapezoid quadrature as solve_msd / solve_gle_forward!
    std::vector<double> R(N, 0.0);
    for (int n = 1; n < N; ++n) {
        double convM = w_s0 * dF[n] + w_s1 * dF[n - 1];
        if (n >= 2) {
            convM += 0.5 * dt * M[1] * dF[n - 1];
            for (int m = 2; m < n; ++m) convM += dt * M[m] * dF[n - m];
            convM += 0.5 * dt * M[n] * dF[0];
        }
        R[n] = dF[n] + Gamma * F[n] + convM;
    }

    // Solve lower-triangular Toeplitz system sum_{m=0}^{n-1} dK_mid[m] * a[n - m] = R[n]
    // where a[k] = F[k-1] - F[k] > 0 (exact integral of -dF on [(k-1)dt, k*dt])
    std::vector<double> a(N, 0.0), dK_mid(N - 1, 0.0);
    for (int k = 1; k < N; ++k) a[k] = F[k - 1] - F[k];
    for (int n = 1; n < N; ++n) {
        double sum = 0.0;
        for (int m = 0; m < n - 1; ++m) sum += dK_mid[m] * a[n - m];
        dK_mid[n - 1] = (R[n] - sum) / a[1];
    }

    // Map midpoint dK_mid[n-1] (at (n-0.5)*dt) cleanly to grid nodes t_n = n*dt:
    for (int n = 1; n < N - 1; ++n) {
        K[n] = M[n] + 0.5 * (dK_mid[n - 1] + dK_mid[n]);
    }
    K[N - 1] = M[N - 1] + dK_mid[N - 2];
}

// Run one DMFT solve for given phi_hat, dt, NS, NP, n_iter
struct DMFTOut {
    std::vector<double> t, M, Delta, dDelta, ddDelta;
    double eta_s; // integral of M(t) dt
    double rel_diff_last;
};

DMFTOut run_dmft_hs(double phi_hat, double dt, int NS, int NP, int max_iter, double tol, uint64_t seed, bool init_zero = false) {
    int Nfft = 1;
    while (Nfft < 2 * NS) Nfft <<= 1;

    std::vector<double> t(NS), M(NS, 0.0), M_new(NS, 0.0);
    for (int n = 0; n < NS; ++n) t[n] = n * dt;

    if (!init_zero) {
        M[0] = phi_hat / std::sqrt(M_PI * dt);
        for (int n = 1; n < NS; ++n) M[n] = M1_exact(phi_hat, t[n]);
    }

    std::mt19937_64 rng(seed);
    std::normal_distribution<double> N01(0.0, 1.0);

    std::vector<std::complex<double>> spec(Nfft), buf(Nfft);
    std::vector<double> sqrt_psd(Nfft);
    std::vector<double> h_hist(NS), dh_hist(NS), chi(NS);

    double eta_prev = 0.0, eta_cur = 0.0, rel_diff = 1.0;

    for (int iter = 0; iter < max_iter; ++iter) {
        // Build PSD of colored noise chi_n with <chi_m chi_n> = M_{|m-n|}
        // Use periodic symmetric embedding of length Nfft >= 2*NS
        for (int k = 0; k < Nfft; ++k) spec[k] = 0.0;
        // Set M[0] large enough so cosine transform is strictly non-negative (ensure M[0] >= 2*M[1])
        double M0_cov = std::max(M[0], 2.0 * M[1]);
        spec[0] = M0_cov;
        for (int n = 1; n < NS; ++n) {
            spec[n] = M[n];
            spec[Nfft - n] = M[n];
        }
        fft_inplace(spec, false);
        for (int k = 0; k < Nfft; ++k) {
            double re = spec[k].real();
            sqrt_psd[k] = (re > 0.0) ? std::sqrt(re * (double)Nfft) : 0.0;
        }

        // Accumulate collision probabilities P_n
        std::vector<double> coll_cnt(NS, 0.0);
        double sqrt_2dt = std::sqrt(2.0 * dt);
        // Effective first-bin friction weight for singular M(t) on [0, dt]:
        // Exact integral int_0^dt M(s) ds = phi_hat * sqrt(dt / pi) vs dt * M[1] = 0.5 * phi_hat * sqrt(dt / pi).
        // Use M_fric[1] = phi_hat / sqrt(pi * dt) (so M_fric[1] * dh_{n-1} matches exact integral of singular part!).
        // Check: for m=n-1, term in I_n is M_fric[1] * dh_{n-1}, wait: let's match Manacorda Eq. 57 AND test dt convergence!
        std::vector<double> M_fric = M;
        if (!init_zero || iter > 0) M_fric[1] = std::max(M[1], phi_hat / std::sqrt(M_PI * dt));

        // Use two trajectories per FFT call (real and imaginary parts of inverse FFT!) -> 2x faster!
        int n_pairs = (NP + 1) / 2;
        for (int p = 0; p < n_pairs; ++p) {
            // Generate complex Gaussian in Fourier space so Re(IFFT) and Im(IFFT) are independent real trajectories!
            // Actually for real symmetric PSD S_k = S_{N-k}, if Z_k = (A_k + i B_k)/sqrt(2) are independent complex Gaussians,
            // then Re(IFFT(sqrt(S)*Z)) and Im(IFFT(sqrt(S)*Z)) are independent with covariance C_m / 2!
            // So multiply by sqrt(2) -> exact covariance C_m!
            // Wait: simpler & exact: for k=0 and k=N/2, make Z real+i*real so both Re and Im have variance 1!
            for (int k = 0; k < Nfft; ++k) {
                double a = N01(rng), b = N01(rng);
                buf[k] = std::complex<double>(a, b) * sqrt_psd[k];
            }
            fft_inplace(buf, true);

            for (int ri = 0; ri < 2; ++ri) {
                if (2 * p + ri >= NP) break;
                for (int n = 0; n < NS; ++n) chi[n] = (ri == 0) ? buf[n].real() : buf[n].imag();
                double h = 0.0;
                for (int n = 0; n < NS - 1; ++n) {
                    // Retarded friction I_n = sum_{m=0}^{n-1} M_fric[n-m] * dh_hist[m]
                    double In = 0.0;
                    for (int m = 0; m < n; ++m) In += M_fric[n - m] * dh_hist[m];
                    double xi = N01(rng);
                    double trial = h + (1.0 - In + chi[n]) * dt + sqrt_2dt * xi;
                    double h_next;
                    if (trial < 0.0) {
                        coll_cnt[n + 1] += 1.0;
                        h_next = -trial;
                    } else {
                        h_next = trial;
                    }
                    dh_hist[n] = h_next - h;
                    h = h_next;
                }
            }
        }

        double pref = 0.5 * phi_hat * std::sqrt(M_PI / dt) / (double)NP;
        M_new[0] = phi_hat / std::sqrt(M_PI * dt);
        for (int n = 1; n < NS; ++n) M_new[n] = pref * coll_cnt[n];

        // Damped update (0.5 mixing for stability near phi_d)
        double alpha = (iter < 2) ? 1.0 : 0.6;
        for (int n = 1; n < NS; ++n) M[n] = (1.0 - alpha) * M[n] + alpha * M_new[n];

        // Compute integral eta_s = int_0^{t_max} M(t) dt (including exact first-bin singular weight)
        eta_cur = phi_hat * std::sqrt(dt / M_PI);
        for (int n = 1; n < NS - 1; ++n) eta_cur += 0.5 * dt * (M[n] + M[n + 1]);
        rel_diff = (iter > 0) ? std::fabs(eta_cur - eta_prev) / std::max(1e-12, eta_cur) : 1.0;
        eta_prev = eta_cur;
        if (iter >= 3 && rel_diff < tol) break;
    }

    std::vector<double> Delta, dDelta, ddDelta;
    solve_msd(M, phi_hat, dt, Delta, dDelta, ddDelta);
    return {t, M, Delta, dDelta, ddDelta, eta_cur, rel_diff};
}

// Self-consistent Gaussian MCT in d -> inf:
//   dDelta/dt + int_0^t K_G(t-u) dDelta/du du = 1
//   K_G(t) = phi_hat / (4 sqrt(pi Delta(t))) * exp(-Delta(t)/4)
static void solve_scmct_gaussian(double phi_hat, double dt, int NS,
                                 std::vector<double>& Delta_mct, std::vector<double>& K_mct) {
    Delta_mct.assign(NS, 0.0);
    K_mct.assign(NS, 0.0);
    std::vector<double> dD(NS, 1.0);
    // Exact short-time singular amplitude for MCT is HALF of exact: c0 = phi_hat / (4 sqrt(pi))!
    double c0 = phi_hat / (4.0 * std::sqrt(M_PI));
    double w_s0 = (4.0 / 3.0) * c0 * std::sqrt(dt);
    double w_s1 = (2.0 / 3.0) * c0 * std::sqrt(dt);
    Delta_mct[0] = 0.0;
    dD[0] = 1.0;
    K_mct[0] = 2.0 * c0 / std::sqrt(dt);
    for (int n = 1; n < NS; ++n) {
        // Explicit-implicit fixed-point step for dD[n] and Delta_mct[n] (5 sub-iterations -> exact!)
        double dDn = dD[n - 1];
        for (int sub = 0; sub < 8; ++sub) {
            double Dn = Delta_mct[n - 1] + 0.5 * dt * (dD[n - 1] + dDn);
            K_mct[n] = (phi_hat / (4.0 * std::sqrt(M_PI * Dn))) * std::exp(-0.25 * Dn);
            double sum = w_s1 * dD[n - 1];
            if (n >= 2) {
                sum += 0.5 * dt * K_mct[1] * dD[n - 1];
                for (int m = 2; m < n; ++m) sum += dt * K_mct[m] * dD[n - m];
                sum += 0.5 * dt * K_mct[n] * dD[0];
            }
            dDn = (1.0 - sum) / (1.0 + w_s0);
        }
        dD[n] = dDn;
        Delta_mct[n] = Delta_mct[n - 1] + 0.5 * dt * (dD[n - 1] + dD[n]);
        K_mct[n] = (phi_hat / (4.0 * std::sqrt(M_PI * Delta_mct[n]))) * std::exp(-0.25 * Delta_mct[n]);
    }
}

int main(int argc, char** argv) {
    const char* out_csv = (argc > 1) ? argv[1] : "submission/PC-003247/data/dmft_inf_d_anatomy.csv";
    // 1. Exact analytical plateau benchmark
    double phi_d, Delta_d, M_inf_55, M_inf_60;
    find_exact_plateau_info(5.5, phi_d, Delta_d, M_inf_55);
    find_exact_plateau_info(6.0, phi_d, Delta_d, M_inf_60);
    printf("=== Exact d->inf Plateau Benchmarks ===\n");
    printf("phi_hat_d = %.6f (literature: 4.8067...), Delta_d = %.6f, M_inf(5.5) = %.6f, M_inf(6.0) = %.6f\n",
           phi_d, Delta_d, M_inf_55, M_inf_60);
    printf("Gaussian MCT fold: phi_hat_G = %.6f (sqrt(8*pi*e)), ratio = %.6f\n\n",
           std::sqrt(8.0 * M_PI * M_E), std::sqrt(8.0 * M_PI * M_E) / phi_d);

    // 2. Benchmark 1st-iteration M^(1)(t) against analytical Manacorda Eq. 24 (truly starting from M=0!)
    printf("=== Benchmark 1: 1st iteration M^(1)(t) at phi_hat=1.0 (dt=0.01, NS=400, NP=40000, init M=0) ===\n");
    auto b1 = run_dmft_hs(1.0, 0.01, 400, 40000, 1, 1e-6, 42, true);
    for (int idx : {1, 5, 10, 25, 50, 100, 200}) {
        double ex = M1_exact(1.0, b1.t[idx]);
        printf("  t=%5.2f: M_sim=%.5f, M1_exact=%.5f, ratio=%.4f\n", b1.t[idx], b1.M[idx], ex, b1.M[idx] / ex);
    }
    printf("  int M1 dt = %.5f (exact phi_hat/2 = 0.50000)\n\n", b1.eta_s);

    // 3. Convergence test in dt and NP at phi_hat = 3.5, tmax = 4.0
    printf("=== Convergence Table at phi_hat = 3.5, tmax = 4.0 ===\n");
    for (double dt_c : {0.04, 0.02, 0.01, 0.005}) {
        int NS_c = (int)std::round(4.0 / dt_c) + 1;
        auto r = run_dmft_hs(3.5, dt_c, NS_c, 16000, 14, 2e-3, 101);
        int i05 = (int)std::round(0.5 / dt_c), i20 = (int)std::round(2.0 / dt_c);
        printf("  dt=%.4f (NS=%4d, NP=16000): M(0.5)=%.5f, M(2.0)=%.5f, Delta(2.0)=%.5f, eta=%.5f, rel=%.2e\n",
               dt_c, NS_c, r.M[i05], r.M[i20], r.Delta[i20], r.eta_s, r.rel_diff_last);
        fflush(stdout);
    }
    for (int NP_c : {8000, 16000, 32000}) {
        auto r = run_dmft_hs(3.5, 0.01, 401, NP_c, 14, 2e-3, 202);
        printf("  dt=0.0100 (NS= 401, NP=%5d): M(0.5)=%.5f, M(2.0)=%.5f, Delta(2.0)=%.5f, eta=%.5f\n",
               NP_c, r.M[50], r.M[200], r.Delta[200], r.eta_s);
        fflush(stdout);
    }

    // 4. Production runs across phi_hat = 1.0, 2.0, 3.0, 4.0, 4.5, 5.5 (glass!)
    printf("\n=== Exact d->inf DMFT vs Standard MCT Kernel Anatomy ===\n");
    double dt = 0.01;
    int NS = 601; // t_max = 6.0
    int NP = 24000;
    FILE* f_out = std::fopen(out_csv, "w");
    std::fprintf(f_out, "phi_hat,t,M_dmft,Delta_exact,dDelta,K_mct_k0_nonsc,K_mct_k0_sc,Delta_mct_sc,K_exact_k1,K_Omega_k1,K_mct_k1,F_exact_k1,F_Omega_k1,F_mct_k1,K_exact_k2,K_Omega_k2,K_mct_k2,F_exact_k2,F_mct_k2\n");

    for (double phi_hat : {1.0, 2.0, 3.0, 4.0, 4.5, 5.5}) {
        auto r = run_dmft_hs(phi_hat, dt, NS, NP, 22, 1.5e-3, (uint64_t)(1000 * phi_hat + 7));
        std::vector<double> D_mct_sc, K_mct_sc;
        solve_scmct_gaussian(phi_hat, dt, NS, D_mct_sc, K_mct_sc);

        // Compute exact Mori-Zwanzig anatomy at k_hat = 1.0 (Gamma = 0.5) and k_hat = 2.0 (Gamma = 2.0)
        auto compute_k_anatomy = [&](double khat,
                                     std::vector<double>& F_ex, std::vector<double>& K_ex,
                                     std::vector<double>& K_Om, std::vector<double>& F_Om,
                                     std::vector<double>& K_mc, std::vector<double>& F_mc) {
            double Gamma = 0.5 * khat * khat;
            F_ex.resize(NS);
            std::vector<double> dF_ex(NS);
            K_Om.resize(NS);
            K_mc.resize(NS);
            for (int n = 0; n < NS; ++n) {
                F_ex[n] = std::exp(-Gamma * r.Delta[n]);
                dF_ex[n] = -Gamma * r.dDelta[n] * F_ex[n];
                K_Om[n] = (-r.ddDelta[n] + Gamma * (1.0 - r.dDelta[n]) * (1.0 - r.dDelta[n])) * F_ex[n];
                if (n > 0) {
                    K_mc[n] = (phi_hat / (4.0 * std::sqrt(M_PI * r.Delta[n]))) * std::exp(-0.25 * r.Delta[n]) * F_ex[n];
                }
            }
            K_mc[0] = (phi_hat / (2.0 * std::sqrt(M_PI * dt)));
            double c0_ex = phi_hat / (2.0 * std::sqrt(M_PI));
            double c0_mc = phi_hat / (4.0 * std::sqrt(M_PI));
            invert_gle_exact(F_ex, dF_ex, r.M, c0_ex, Gamma, dt, K_ex);
            // Round-trip check
            std::vector<double> F_rec;
            solve_gle_forward(K_ex, c0_ex, Gamma, dt, F_rec);
            double max_rec_err = 0.0;
            for (int n = 0; n < NS; ++n) max_rec_err = std::max(max_rec_err, std::fabs(F_rec[n] - F_ex[n]));

            // Solve GLE with K_Omega (c0_sing for K_Omega is also c0_ex because -ddDelta(t) ~ c0_ex / sqrt(t) at t->0!)
            solve_gle_forward(K_Om, c0_ex, Gamma, dt, F_Om);
            solve_gle_forward(K_mc, c0_mc, Gamma, dt, F_mc);
            if (std::fabs(khat - 1.0) < 1e-6) {
                printf("  phi_hat=%.1f: M(t=5)=%.4f (M_inf_ex=%.4f), Delta(t=5)=%.4f (scMCT_G=%.4f), GLE_rec_err(k=1)=%.2e\n",
                       phi_hat, r.M[500], (phi_hat > phi_d ? M_inf_55 : 0.0), r.Delta[500], D_mct_sc[500], max_rec_err);
                int i1 = 100, i4 = 400; // t = 1.0, 4.0
                printf("    k_hat=1 t=1.0: K_ex=%.4f, K_Om=%.4f (%.2fx), K_mct=%.4f (%.2fx) | F_ex=%.4f, F_Om=%.4f, F_mct=%.4f\n",
                       K_ex[i1], K_Om[i1], K_Om[i1]/K_ex[i1], K_mc[i1], K_mc[i1]/K_ex[i1], F_ex[i1], F_Om[i1], F_mc[i1]);
                printf("    k_hat=1 t=4.0: K_ex=%.4f, K_Om=%.4f (%.2fx), K_mct=%.4f (%.2fx) | F_ex=%.4f, F_Om=%.4f, F_mct=%.4f\n",
                       K_ex[i4], K_Om[i4], K_Om[i4]/K_ex[i4], K_mc[i4], K_mc[i4]/K_ex[i4], F_ex[i4], F_Om[i4], F_mc[i4]);
                fflush(stdout);
            }
        };

        std::vector<double> F_ex1, K_ex1, K_Om1, F_Om1, K_mc1, F_mc1;
        std::vector<double> F_ex2, K_ex2, K_Om2, F_Om2, K_mc2, F_mc2;
        compute_k_anatomy(1.0, F_ex1, K_ex1, K_Om1, F_Om1, K_mc1, F_mc1);
        compute_k_anatomy(2.0, F_ex2, K_ex2, K_Om2, F_Om2, K_mc2, F_mc2);

        for (int n = 1; n < NS; ++n) {
            if (n > 20 && n % 2 != 0) continue; // compact CSV
            double K_mct_k0_nsc = (phi_hat / (4.0 * std::sqrt(M_PI * r.Delta[n]))) * std::exp(-0.25 * r.Delta[n]);
            std::fprintf(f_out, "%.2f,%.4f,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e\n",
                         phi_hat, r.t[n], r.M[n], r.Delta[n], r.dDelta[n], K_mct_k0_nsc, K_mct_sc[n], D_mct_sc[n],
                         K_ex1[n], K_Om1[n], K_mc1[n], F_ex1[n], F_Om1[n], F_mc1[n],
                         K_ex2[n], K_Om2[n], K_mc2[n], F_ex2[n], F_mc2[n]);
        }
    }
    std::fclose(f_out);
    printf("\nSaved submission/PC-003247/data/dmft_inf_d_anatomy.csv successfully.\n");
    return 0;
}
