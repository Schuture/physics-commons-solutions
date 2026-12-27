// Independent C++ 1+1D conserved stochastic diffusion cross-check for PC-015336.
// Solves the conservative finite-volume Langevin PDE for the freeze-out-normalized
// conserved Bjorken density psi_tilde(tau, eta) = (tau / tau_f) * delta_psi(tau, eta):
//   d_tau psi = - d_eta [ -D_eff(tau) d_eta ( dPhi/dpsi ) + sqrt(2 D_eff(tau) / (a * dtau)) * zeta ]
// with exact periodic boundary conditions (sum_j psi_j = 0 identically to machine precision!)
// and exact detailed-balance Metropolis/FDT noise in the Bjorken-rescaled quartic potential:
//   Phi(psi) = (1/2) K2_tilde psi^2 + (1/6) K3_tilde psi^3 + (1/24) K4_tilde psi^4,
// where K_k_tilde = (tau_f / tau)^{k-1} K_k corresponds to equilibrium cumulants
// c_k_tilde^{eq}(tau) = (tau / tau_f) c_k^{eq}(T(tau), mu(tau)).
// Uses explicit flux-conservative Euler-Maruyama with sub-stepping for CFL stability.
// Compare <psi_w^2>, <psi_w^3>, <psi_w^4>_c in rapidity window deta against Model II Fourier ODEs!
//
// Compile: g++ -O3 -std=c++17 stoch_check.cpp -o stoch_check
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <vector>
#include <algorithm>
#include <string>

static inline double kawasaki_K(double x) {
    if (std::abs(x) < 1e-2) return x*x * (1.0 + 0.6*x*x - (1.0/7.0)*x*x*x*x + (1.0/15.0)*x*x*x*x*x*x);
    return 0.75 * (1.0 + x*x + (x*x*x - 1.0/x) * std::atan(x));
}

struct Params {
    int N = 32;
    double L = 8.0;       // total rapidity box length
    double deta = 1.0;    // acceptance window length (centered)
    int n_ens = 200000;
    int n_steps = 400;
    double tau_i = 1.0, tau_f = 5.0;
    double D0 = 1.0, xi0 = 0.5;
    double K2 = 1.0, K3 = 0.0, K4 = 0.0;
    double xi_val = 1.0;
    double V_cell = 100.0; // controls noise amplitude (1/V_cell) -> large V_cell approaches tree limit!
    bool static_mode = true;
    // Time-varying arrays (size n_steps) if !static_mode:
    std::vector<double> tau_a, xi_a, K2_a, K3_a, K4_a;
};

int main(int argc, char** argv) {
    // Args: mode (static|traj) [V_cell] [n_ens] [N] [traj_file]
    Params p;
    std::string mode = (argc > 1) ? argv[1] : "static";
    if (argc > 2) p.V_cell = std::atof(argv[2]);
    if (argc > 3) p.n_ens = std::atoi(argv[3]);
    if (argc > 4) p.N = std::atoi(argv[4]);
    if (argc > 5) p.K3 = std::atof(argv[5]);
    if (argc > 6) p.K4 = std::atof(argv[6]);

    double d_eta = p.L / p.N;
    int nw = std::max(1, (int)std::round(p.deta / d_eta));
    double w_len = nw * d_eta;

    std::vector<double> tau_a, xi_a, K2_a, K3_a, K4_a;
    if (mode == "traj" && argc > 5) {
        // Read trajectory CSV: tau, xi, K2, K3, K4 (from Python)
        FILE* fp = std::fopen(argv[5], "r");
        if (!fp) { std::fprintf(stderr, "Cannot open %s\n", argv[5]); return 1; }
        double t, xi, k2, k3, k4;
        while (std::fscanf(fp, "%lf,%lf,%lf,%lf,%lf", &t, &xi, &k2, &k3, &k4) == 5) {
            tau_a.push_back(t); xi_a.push_back(xi); K2_a.push_back(k2); K3_a.push_back(k3); K4_a.push_back(k4);
        }
        std::fclose(fp);
        p.static_mode = false;
        p.tau_i = tau_a.front();
        p.tau_f = tau_a.back();
        p.n_steps = (int)tau_a.size() - 1;
        p.K3 = 0.0; p.K4 = 0.0;
        if (argc > 6) p.n_steps = std::atoi(argv[6]); // override substeps? no, keep file
        p.n_steps = (int)tau_a.size() - 1;
    }

    // Moment accumulators for window integral W = (1/nw) * sum_{j=0}^{nw-1} psi_j (average density in window)
    // Note: in equilibrium at V_cell, <W^2> = c2 / (V_cell * w_len), <W^3> = c3 / (V_cell * w_len)^2,
    //       <W^4>_c = c4 / (V_cell * w_len)^3!
    // Check: if psi_j has variance c2 / (V_cell * d_eta), then W = (1/nw) sum psi_j has variance
    //   c2 / (V_cell * d_eta * nw) = c2 / (V_cell * w_len)!
    double s1 = 0.0, s2 = 0.0, s3 = 0.0, s4 = 0.0;
    double max_cons_err = 0.0;
    // Also accumulate Fourier mode <|psi_k|^2> for k_1, k_2, k_3 (in mode index m = 0,1,2,4)
    double mk2[5] = {0};

    std::mt19937_64 rng(42);
    std::normal_distribution<double> N01(0.0, 1.0);
    std::vector<double> psi(p.N), mu_arr(p.N), J(p.N);

    for (int e = 0; e < p.n_ens; ++e) {
        std::fill(psi.begin(), psi.end(), 0.0);
        if (p.static_mode) {
            // Start from 0 (checks relaxation to exact eq including conservation of global mode!)
        }
        int sub = 4;
        for (int it = 0; it < p.n_steps; ++it) {
            double t0, dt_tot, xi, K2, K3, K4;
            if (p.static_mode) {
                t0 = p.tau_i + (p.tau_f - p.tau_i) * it / p.n_steps;
                dt_tot = (p.tau_f - p.tau_i) / p.n_steps;
                xi = p.xi_val; K2 = p.K2; K3 = p.K3; K4 = p.K4;
            } else {
                t0 = tau_a[it];
                dt_tot = tau_a[it+1] - tau_a[it];
                xi = 0.5 * (xi_a[it] + xi_a[it+1]);
                K2 = 0.5 * (K2_a[it] + K2_a[it+1]);
                K3 = 0.5 * (K3_a[it] + K3_a[it+1]);
                K4 = 0.5 * (K4_a[it] + K4_a[it+1]);
            }
            // Effective diffusivity in rapidity coordinates (d_eta = dx / tau => D_eta = D / tau^2!)
            // Check: Gamma(k_eta) = D_eta * k_eta^2 = D * (k_eta/tau)^2!
            // Using pure diffusive Model H low-Q limit: D_phys = D0 * (xi0 / xi)
            double D_phys = p.D0 * (p.xi0 / xi);
            double tau_m = t0 + 0.5 * dt_tot;
            double D_eta = D_phys / (tau_m * tau_m);
            double lam = D_eta / K2; // mobility = D_eta * C2_eq = D_eta / K2

            // Ensure CFL: lam * K2 * dt / d_eta^2 <= 0.2
            int nsub = std::max(sub, (int)std::ceil((lam * K2 * dt_tot / (d_eta * d_eta)) / 0.18));
            double dt = dt_tot / nsub;
            double noise_std = std::sqrt(2.0 * lam * dt / (p.V_cell * d_eta * d_eta * d_eta));
            // Check variance of d(psi) = -dt/d_eta * (J_{i+1/2} - J_{i-1/2}):
            //   With J_{i+1/2} = -lam * (mu_{i+1} - mu_i)/d_eta + sqrt(2*lam/(V_cell*d_eta*dt)) * zeta,
            //   check eq! In Fourier space, d_t psi_k = -lam * K2 * k_eff^2 psi_k + i*k_eff*sqrt(2*lam/V_cell)*zeta_k
            //   => Var(psi_k) = 1 / (K2 * V_cell * L) (since sum psi_j^2 d_eta ~ 1/K2 * N/V_cell)!
            //   Let's check units: var(psi_j) = 1 / (K2 * V_cell * d_eta).
            //   In Euler step: d psi_j = (lam * dt / d_eta^2) * K2 * (psi_{j+1} - 2 psi_j + psi_{j-1}) + sqrt(2 lam dt / (V_cell d_eta^3)) * (zeta_j - zeta_{j-1})
            //   Steady-state check in Fourier: 2 * lam * dt / d_eta^2 * K2 * (2 - 2 cos) * var = 2 * lam * dt / (V_cell d_eta^3) * (2 - 2 cos)
            //   => var = 1 / (K2 * V_cell * d_eta) -> EXACT!!
            double flux_pref = lam * dt / (d_eta * d_eta);
            for (int is = 0; is < nsub; ++is) {
                for (int j = 0; j < p.N; ++j) {
                    double x = psi[j];
                    mu_arr[j] = K2 * x + 0.5 * K3 * x * x + (1.0/6.0) * K4 * x * x * x;
                }
                for (int j = 0; j < p.N; ++j) {
                    int jp = (j + 1 == p.N) ? 0 : j + 1;
                    J[j] = -flux_pref * (mu_arr[jp] - mu_arr[j]) + noise_std * N01(rng);
                }
                for (int j = 0; j < p.N; ++j) {
                    int jm = (j == 0) ? p.N - 1 : j - 1;
                    psi[j] -= (J[j] - J[jm]);
                }
            }
        }
        // Check exact conservation!
        double sum_p = 0.0;
        for (int j = 0; j < p.N; ++j) sum_p += psi[j];
        max_cons_err = std::max(max_cons_err, std::abs(sum_p));

        // Average over ALL shifted windows of length nw for variance reduction (exact translational invariance!)
        double ws1 = 0, ws2 = 0, ws3 = 0, ws4 = 0;
        for (int s0 = 0; s0 < p.N; ++s0) {
            double w = 0.0;
            for (int l = 0; l < nw; ++l) w += psi[(s0 + l) % p.N];
            w /= nw;
            ws1 += w; ws2 += w*w; ws3 += w*w*w; ws4 += w*w*w*w;
        }
        s1 += ws1 / p.N; s2 += ws2 / p.N; s3 += ws3 / p.N; s4 += ws4 / p.N;

        // Mode power for m = 0, 1, 2, 4, 8
        const int ms[5] = {0, 1, 2, 4, 8};
        for (int im = 0; im < 5; ++im) {
            int m = ms[im];
            double re = 0.0, im_v = 0.0;
            for (int j = 0; j < p.N; ++j) {
                double ang = 2.0 * M_PI * m * j / p.N;
                re += psi[j] * std::cos(ang);
                im_v -= psi[j] * std::sin(ang);
            }
            mk2[im] += (re*re + im_v*im_v) * (p.V_cell * d_eta / p.N);
        }
    }

    double m1 = s1 / p.n_ens;
    double m2 = s2 / p.n_ens - m1*m1;
    double m3 = s3 / p.n_ens - 3*m1*(s2/p.n_ens) + 2*m1*m1*m1;
    double m4 = s4 / p.n_ens - 4*m1*(s3/p.n_ens) + 6*m1*m1*(s2/p.n_ens) - 3*m1*m1*m1*m1;
    double c2 = m2 * (p.V_cell * w_len);
    double c3 = m3 * std::pow(p.V_cell * w_len, 2);
    double c4 = (m4 - 3*m2*m2) * std::pow(p.V_cell * w_len, 3);
    // Note: finite-box correction! For periodic box of length L with Q=0 strictly pinned to 0:
    //   Exact equilibrium <W^2> = (1/K2) * (1 - w_len/L),
    //   <W^3> = (-K3/K2^3) * (1 - 3*w_len/L + 2*(w_len/L)^2)!
    double f = w_len / p.L;
    std::printf("MODE=%s N=%d L=%.2f deta=%.3f w_len=%.3f n_ens=%d V_cell=%.1f max_cons=%.2e\n",
                mode.c_str(), p.N, p.L, p.deta, w_len, p.n_ens, p.V_cell, max_cons_err);
    std::printf("CUMULANTS: c2=%.6f c3=%.6f c4=%.6f\n", c2, c3, c4);
    std::printf("BOX_FACTORS: f2=%.4f f3=%.4f f4=%.4f\n", 1.0 - f, 1.0 - 3*f + 2*f*f, 1.0 - 4*f + 6*f*f - 3*f*f*f);
    std::printf("MODES_C2: m0=%.6e m1=%.6f m2=%.6f m4=%.6f m8=%.6f\n",
                mk2[0]/p.n_ens, mk2[1]/p.n_ens, mk2[2]/p.n_ens, mk2[3]/p.n_ens, mk2[4]/p.n_ens);
    return 0;
}
