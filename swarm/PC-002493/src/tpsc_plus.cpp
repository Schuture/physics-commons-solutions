#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <vector>
#include <algorithm>
#include <string>

using namespace std;
using cd = complex<double>;
constexpr double PI = 3.14159265358979323846;

static void fft1d(vector<cd>& a, bool invert) {
    int n = (int)a.size();
    for (int i = 1, j = 0; i < n; i++) {
        int bit = n >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) swap(a[i], a[j]);
    }
    for (int len = 2; len <= n; len <<= 1) {
        double ang = 2.0 * PI / len * (invert ? 1.0 : -1.0);
        cd wlen(cos(ang), sin(ang));
        for (int i = 0; i < n; i += len) {
            cd w(1.0, 0.0);
            int half = len >> 1;
            for (int j = 0; j < half; j++) {
                cd u = a[i + j];
                cd v = a[i + j + half] * w;
                a[i + j] = u + v;
                a[i + j + half] = u - v;
                w *= wlen;
            }
        }
    }
    if (invert) {
        double inv_n = 1.0 / n;
        for (auto& x : a) x *= inv_n;
    }
}

static void fft2d(vector<cd>& a, int L, bool invert) {
    vector<cd> buf(L);
    for (int x = 0; x < L; x++) {
        for (int y = 0; y < L; y++) buf[y] = a[x * L + y];
        fft1d(buf, invert);
        for (int y = 0; y < L; y++) a[x * L + y] = buf[y];
    }
    for (int y = 0; y < L; y++) {
        for (int x = 0; x < L; x++) buf[x] = a[x * L + y];
        fft1d(buf, invert);
        for (int x = 0; x < L; x++) a[x * L + y] = buf[x];
    }
}

static inline double fermi(double x) {
    if (x > 40.0) return 0.0;
    if (x < -40.0) return 1.0;
    return 1.0 / (1.0 + exp(x));
}

static inline double g0_tau(double xi, double tau, double beta) {
    if (xi >= 0.0) return -exp(-xi * tau) / (1.0 + exp(-xi * beta));
    return -exp(xi * (beta - tau)) / (1.0 + exp(xi * beta));
}

static inline double dispersion(double kx, double ky, double tp, double tpp) {
    return -2.0 * (cos(kx) + cos(ky)) - 4.0 * tp * cos(kx) * cos(ky)
           - 2.0 * tpp * (cos(2.0 * kx) + cos(2.0 * ky));
}

static double find_mu0(const vector<double>& eps, double beta, double n_target) {
    double lo = -12.0, hi = 12.0;
    int N = (int)eps.size();
    for (int it = 0; it < 100; it++) {
        double mid = 0.5 * (lo + hi);
        double s = 0.0;
        for (int i = 0; i < N; i++) s += fermi(beta * (eps[i] - mid));
        if (2.0 * s / N < n_target) lo = mid; else hi = mid;
    }
    return 0.5 * (lo + hi);
}

static double compute_density_from_sigma(const vector<double>& eps, const vector<cd>& sigma_half,
                                         double mu, double beta, int N_ferm, double sig_inf = 0.0) {
    int N = (int)eps.size();
    double T = 1.0 / beta;
    double mu_eff = mu - sig_inf;
    double n_ref = 0.0;
    for (int k = 0; k < N; k++) n_ref += fermi(beta * (eps[k] - mu_eff));
    double corr = 0.0;
    for (int n = 0; n < N_ferm; n++) {
        double wn = (2 * n + 1) * PI * T;
        cd iwn(0.0, wn);
        const cd* sig = &sigma_half[(size_t)n * N];
        for (int k = 0; k < N; k++) {
            cd g = 1.0 / (iwn + mu - eps[k] - sig[k]);
            cd g0 = 1.0 / (iwn + mu_eff - eps[k]);
            corr += 2.0 * (g.real() - g0.real());
        }
    }
    return 2.0 * (n_ref + T * corr) / N;
}

static double find_mu_sigma(const vector<double>& eps, const vector<cd>& sigma_half,
                            double beta, int N_ferm, double n_target, double mu_guess, double sig_inf = 0.0) {
    double lo = mu_guess - 4.0, hi = mu_guess + 4.0;
    while (compute_density_from_sigma(eps, sigma_half, lo, beta, N_ferm, sig_inf) > n_target) lo -= 4.0;
    while (compute_density_from_sigma(eps, sigma_half, hi, beta, N_ferm, sig_inf) < n_target) hi += 4.0;
    for (int it = 0; it < 60; it++) {
        double mid = 0.5 * (lo + hi);
        if (compute_density_from_sigma(eps, sigma_half, mid, beta, N_ferm, sig_inf) < n_target) lo = mid; else hi = mid;
        if (hi - lo < 1e-11) break;
    }
    return 0.5 * (lo + hi);
}

static void compute_chi2(int L, int N_ferm, int M_bose, int N_tau, double beta,
                         const vector<double>& eps, double mu1, double mu2,
                         const vector<cd>& sigma_cl_half,
                         vector<double>& chi2_out,
                         double& chi2_local_tau0) {
    int N = L * L;
    double T = 1.0 / beta;
    double dtau = beta / N_tau;

    vector<double> dG_tau((size_t)(N_tau + 1) * N, 0.0);
    if (!sigma_cl_half.empty()) {
        vector<cd> buf(N_tau), phase(N_tau);
        for (int j = 0; j < N_tau; j++) {
            double ang = -PI * j / N_tau;
            phase[j] = cd(cos(ang), sin(ang));
        }
        int n_use = min(N_ferm, N_tau);
        for (int k = 0; k < N; k++) {
            fill(buf.begin(), buf.end(), cd(0.0, 0.0));
            for (int n = 0; n < n_use; n++) {
                double wn = (2 * n + 1) * PI * T;
                cd iwn(0.0, wn);
                cd sig = sigma_cl_half[(size_t)n * N + k];
                buf[n] = 1.0 / (iwn + mu2 - eps[k] - sig) - 1.0 / (iwn + mu2 - eps[k]);
            }
            fft1d(buf, false);
            for (int j = 0; j < N_tau; j++) dG_tau[(size_t)j * N + k] = 2.0 * T * (buf[j] * phase[j]).real();
            dG_tau[(size_t)N_tau * N + k] = -dG_tau[k];
        }
    }

    vector<double> G1_r((size_t)(N_tau + 1) * N);
    vector<double> G2_r((size_t)(N_tau + 1) * N);
    vector<cd> work(N);
    for (int j = 0; j <= N_tau; j++) {
        double tau = j * dtau;
        for (int k = 0; k < N; k++) work[k] = cd(g0_tau(eps[k] - mu1, tau, beta), 0.0);
        fft2d(work, L, true);
        for (int r = 0; r < N; r++) G1_r[(size_t)j * N + r] = work[r].real();

        if (sigma_cl_half.empty()) {
            memcpy(&G2_r[(size_t)j * N], &G1_r[(size_t)j * N], N * sizeof(double));
        } else {
            for (int k = 0; k < N; k++) work[k] = cd(g0_tau(eps[k] - mu2, tau, beta) + dG_tau[(size_t)j * N + k], 0.0);
            fft2d(work, L, true);
            for (int r = 0; r < N; r++) G2_r[(size_t)j * N + r] = work[r].real();
        }
    }

    chi2_local_tau0 = G2_r[0] * G1_r[(size_t)N_tau * N] + G1_r[0] * G2_r[(size_t)N_tau * N];

    vector<double> chi2_r_m((size_t)M_bose * N, 0.0);
    vector<cd> tbuf(N_tau);
    for (int r = 0; r < N; r++) {
        double f0 = G2_r[r] * G1_r[(size_t)N_tau * N + r] + G1_r[r] * G2_r[(size_t)N_tau * N + r];
        double f1 = G2_r[(size_t)1 * N + r] * G1_r[(size_t)(N_tau - 1) * N + r] + G1_r[(size_t)1 * N + r] * G2_r[(size_t)(N_tau - 1) * N + r];
        double f2 = G2_r[(size_t)2 * N + r] * G1_r[(size_t)(N_tau - 2) * N + r] + G1_r[(size_t)2 * N + r] * G2_r[(size_t)(N_tau - 2) * N + r];
        double f3 = G2_r[(size_t)3 * N + r] * G1_r[(size_t)(N_tau - 3) * N + r] + G1_r[(size_t)3 * N + r] * G2_r[(size_t)(N_tau - 3) * N + r];
        double fp0 = (-11.0 * f0 + 18.0 * f1 - 9.0 * f2 + 2.0 * f3) / (6.0 * dtau);
        double c_quad = fp0 / beta;

        for (int j = 0; j < N_tau; j++) {
            double fj = G2_r[(size_t)j * N + r] * G1_r[(size_t)(N_tau - j) * N + r]
                      + G1_r[(size_t)j * N + r] * G2_r[(size_t)(N_tau - j) * N + r];
            double tau = j * dtau;
            tbuf[j] = cd(fj + c_quad * (tau - 0.5 * beta) * (tau - 0.5 * beta), 0.0);
        }
        fft1d(tbuf, true);
        for (int m = 0; m < M_bose; m++) {
            double val = beta * tbuf[m].real();
            if (m == 0) val -= c_quad * (beta * beta * beta / 12.0);
            else { double qm = 2.0 * PI * m * T; val -= c_quad * (2.0 * beta / (qm * qm)); }
            chi2_r_m[(size_t)m * N + r] = val;
        }
    }

    chi2_out.resize((size_t)M_bose * N);
    for (int m = 0; m < M_bose; m++) {
        for (int r = 0; r < N; r++) work[r] = cd(chi2_r_m[(size_t)m * N + r], 0.0);
        fft2d(work, L, false);
        for (int q = 0; q < N; q++) chi2_out[(size_t)m * N + q] = work[q].real();
    }
}

static double solve_Usp(const vector<double>& chi2, double chi2_loc0, int N, int M_bose,
                        double beta, double U, double n) {
    if (U <= 1e-12) return 0.0;
    double T = 1.0 / beta;
    double chi_max = 0.0;
    for (int q = 0; q < N; q++) chi_max = max(chi_max, chi2[q]);
    double U_crit = 2.0 / chi_max;

    auto eval_diff = [&](double Usp) {
        double sum_diff = 0.0;
        for (int m = 0; m < M_bose; m++) {
            double wt = (m == 0) ? 1.0 : 2.0;
            const double* c2 = &chi2[(size_t)m * N];
            double s = 0.0;
            for (int q = 0; q < N; q++) {
                double x = c2[q];
                double denom = 1.0 - 0.5 * Usp * x;
                if (denom <= 0.0) return 1e30;
                s += (x / denom - x);
            }
            sum_diff += wt * s;
        }
        double lhs = chi2_loc0 + (T / N) * sum_diff;
        double D = 0.25 * n * n * (Usp / U);
        return lhs - (n - 2.0 * D);
    };

    double lo = 0.0, hi = U_crit * (1.0 - 1e-14);
    if (eval_diff(lo) >= 0.0) return 0.0;
    for (int it = 0; it < 100; it++) {
        double mid = 0.5 * (lo + hi);
        if (eval_diff(mid) < 0.0) lo = mid; else hi = mid;
        if (hi - lo < 1e-15 * U_crit) break;
    }
    return 0.5 * (lo + hi);
}

static double solve_Uch(const vector<double>& chi2, double chi2_loc0, int N, int M_bose,
                        double beta, double n, double D) {
    double T = 1.0 / beta;
    double rhs = n + 2.0 * D - n * n;
    auto eval_diff = [&](double Uch) {
        double sum_diff = 0.0;
        for (int m = 0; m < M_bose; m++) {
            double wt = (m == 0) ? 1.0 : 2.0;
            const double* c2 = &chi2[(size_t)m * N];
            double s = 0.0;
            for (int q = 0; q < N; q++) {
                double x = c2[q];
                s += (x / (1.0 + 0.5 * Uch * x) - x);
            }
            sum_diff += wt * s;
        }
        return (chi2_loc0 + (T / N) * sum_diff) - rhs;
    };
    if (eval_diff(0.0) <= 0.0) return 0.0;
    double lo = 0.0, hi = 10.0;
    while (eval_diff(hi) > 0.0 && hi < 1e6) hi *= 2.0;
    for (int it = 0; it < 90; it++) {
        double mid = 0.5 * (lo + hi);
        if (eval_diff(mid) > 0.0) lo = mid; else hi = mid;
    }
    return 0.5 * (lo + hi);
}

static void extract_spin_props(int L, const vector<double>& chi2_0, const vector<double>& chi_sp0, double Usp,
                               double& chi_max, double& qx_max, double& qy_max, double& xi_curv, double& xi_oz) {
    int best_ix = 0, best_iy = 0;
    chi_max = -1.0;
    for (int ix = 0; ix <= L / 2; ix++) {
        for (int iy = 0; iy <= ix; iy++) {
            double v = chi_sp0[ix * L + iy];
            if (v > chi_max) { chi_max = v; best_ix = ix; best_iy = iy; }
        }
    }
    qx_max = 2.0 * PI * best_ix / L;
    qy_max = 2.0 * PI * best_iy / L;
    double dq = 2.0 * PI / L;
    auto get_val = [&](const vector<double>& arr, int ix, int iy) {
        ix = (ix % L + L) % L;
        iy = (iy % L + L) % L;
        return arr[ix * L + iy];
    };
    // Direct curvature of 1/chi_sp
    double c0 = 1.0 / get_val(chi_sp0, best_ix, best_iy);
    double d2x = (1.0 / get_val(chi_sp0, best_ix + 1, best_iy) + 1.0 / get_val(chi_sp0, best_ix - 1, best_iy) - 2.0 * c0) / (dq * dq);
    double d2y = (1.0 / get_val(chi_sp0, best_ix, best_iy + 1) + 1.0 / get_val(chi_sp0, best_ix, best_iy - 1) - 2.0 * c0) / (dq * dq);
    double curv = 0.5 * (d2x + d2y);
    xi_curv = (curv > 0.0) ? sqrt(0.5 * curv * chi_max) : 0.0;

    // Vilk 2610.12339 Eq. (16), (19): xi0^2 = -(1/(2 chi2(Q))) d^2 chi2 / dqx^2, xi_oz = xi0 * sqrt(Usp / (Uc - Usp))
    double b0 = get_val(chi2_0, best_ix, best_iy);
    double b2x = (get_val(chi2_0, best_ix + 1, best_iy) + get_val(chi2_0, best_ix - 1, best_iy) - 2.0 * b0) / (dq * dq);
    double b2y = (get_val(chi2_0, best_ix, best_iy + 1) + get_val(chi2_0, best_ix, best_iy - 1) - 2.0 * b0) / (dq * dq);
    double xi0_sq = -0.25 * (b2x + b2y) / b0;
    double Uc = 2.0 / b0;
    xi_oz = (xi0_sq > 0.0 && Uc > Usp) ? sqrt(xi0_sq * Usp / (Uc - Usp)) : 0.0;
}

// Compute full second-level self-energy Sigma^{(2)}(k, iwn) via (r, tau) convolution!
// Eq. (15): Sigma^{(2)}(k, iwn) = U*n/2 + (T/N) sum_{q, iqm} V_eff(q, iqm) G1(k+q, iwn+iqm)
// where V_eff(q, iqm) = U * [ g_full * Usp * chi_sp(q, iqm) + (0.5 - g_full) * Uch * chi_ch(q, iqm) ]
// In (r, tau): Sigma^{(2)}_dyn(r, tau) = V_eff(r, tau) * G1(r, tau)  (note: V_eff(-r,-tau) = V_eff(r,tau)!)
// Check sign in frequency: int_0^beta dtau e^{iwn tau} V(tau) G1(tau)
//   = int_0^beta dtau e^{iwn tau} [T sum_m e^{-iqm tau} V(iqm)] [T sum_l e^{-iwl tau} G1(iwl)]
//   = T sum_m V(iqm) G1(iwn - iqm) = T sum_m V(iqm) G1(iwn + iqm) (since V(-iqm)=V(iqm))!
// EXACT!!
static void compute_sigma2_full(int L, int N_ferm, int M_bose, int N_tau, double beta,
                                const vector<double>& eps, double mu1, double U, double n,
                                double Usp, double Uch, double g_full,
                                const vector<double>& chi2,
                                vector<cd>& sigma2_half) {
    int N = L * L;
    double T = 1.0 / beta;
    double dtau = beta / N_tau;

    // Step 1: V_eff(r, iqm) for m = 0..M_bose-1
    vector<double> Veff_r_m((size_t)M_bose * N, 0.0);
    vector<cd> work(N);
    for (int m = 0; m < M_bose; m++) {
        const double* c2 = &chi2[(size_t)m * N];
        for (int q = 0; q < N; q++) {
            double csp = c2[q] / (1.0 - 0.5 * Usp * c2[q]);
            double cch = c2[q] / (1.0 + 0.5 * Uch * c2[q]);
            double vq = U * (g_full * Usp * csp + (0.5 - g_full) * Uch * cch);
            work[q] = cd(vq, 0.0);
        }
        fft2d(work, L, true); // V_eff(r, iqm)
        for (int r = 0; r < N; r++) Veff_r_m[(size_t)m * N + r] = work[r].real();
    }

    // Step 2: Transform V_eff(r, iqm) -> V_eff(r, tau_j) for j = 0..N_tau-1 (bosonic even: T*(V(0) + 2*sum_{m>=1} V(m) cos(qm tau)))
    // Plus G1(r, tau_j) for j = 0..N_tau-1
    vector<double> G1_r((size_t)N_tau * N);
    for (int j = 0; j < N_tau; j++) {
        double tau = j * dtau;
        for (int k = 0; k < N; k++) work[k] = cd(g0_tau(eps[k] - mu1, tau, beta), 0.0);
        fft2d(work, L, true);
        for (int r = 0; r < N; r++) G1_r[(size_t)j * N + r] = work[r].real();
    }
    // Also need tau = beta- endpoint for Filon/jump correction of fermionic Sigma(tau)!
    vector<double> G1_r_beta(N);
    for (int k = 0; k < N; k++) work[k] = cd(g0_tau(eps[k] - mu1, beta, beta), 0.0);
    fft2d(work, L, true);
    for (int r = 0; r < N; r++) G1_r_beta[r] = work[r].real();

    vector<cd> sig_r_n((size_t)N_ferm * N, cd(0.0, 0.0));
    vector<cd> tbuf(N_tau), phase(N_tau);
    for (int j = 0; j < N_tau; j++) {
        double ang = PI * j / N_tau;
        phase[j] = cd(cos(ang), sin(ang)); // exp(+i * pi * tau_j / beta)
    }

    // For each r, get V_eff(r, tau_j), multiply by G1(r, tau_j), and transform tau -> iwn (fermionic!)
    // Exact fermionic jump correction:
    // Sigma_dyn(r, tau) has antiperiodic discontinuity at tau=0: S(0+) + S(beta-) = V(r, 0) * [G1(r, 0+) + G1(r, beta-)] = -V(r, 0)*delta_{r,0}!
    // Subtract reference fermionic exponential -C1 * (-1 / (1 + 1)) -> simply subtract linear jump:
    // Let S_jump = S(0+) + S(beta-). Define h(tau) = S(tau) - S_jump * (0.5 - tau/beta)... wait:
    // A constant function c has int_0^beta c e^{iwn tau} dtau = c * (-2)/(iwn) = 2*i*c/wn!
    // Even cleaner: define f_ref(tau) = -S_jump * g0_tau(0.0, tau, beta) = +0.5 * S_jump (constant on (0, beta))!
    // Check: at tau = 0+, f_ref(0+) = 0.5*S_jump; at tau = beta-, f_ref(beta-) = 0.5*S_jump!
    // Wait: antiperiodic function has f(0+) + f(beta-) = S_jump, so f_ref(tau) = 0.5*S_jump satisfies f_ref(0+)+f_ref(beta-) = S_jump!
    // And for g(tau) = S(tau) - 0.5*S_jump, g(0+) + g(beta-) = 0 -> continuous when antiperiodically extended!
    // Wait: also remove 1st derivative jump with g_lin(tau) = c1 * (tau - beta/2)!
    // Check: int_0^beta 1 * e^{iwn tau} dtau = -2 / (iwn) = +2i / wn (check: (e^{iwn beta} - 1)/(iwn) = -2/(iwn)!).
    // Check: int_0^beta (tau - beta/2) e^{iwn tau} dtau = [ (tau-b/2) e^{iwn tau}/(iwn) - e^{iwn tau}/(iwn)^2 ]_0^b
    //   = (b/2)(-1)/(iwn) - (-b/2)(1)/(iwn) - (-2)/(iwn)^2 = 0 + 2/(iwn)^2 = -2 / wn^2!
    // WAIT: check at tau=0+, beta-: (tau - beta/2) at 0 is -b/2, at beta is +b/2, so sum = 0 (preserves continuity!)
    // and its derivative is +1 everywhere, so d/dtau at 0+ PLUS d/dtau at beta- = +2!
    // Therefore subtracting c0 = 0.5*(S0 + Sbeta) and c1 = 0.5*(S'(0+) + S'(beta-)) makes BOTH g(0+)+g(beta-)=0 AND g'(0+)+g'(beta-)=0!!
    // Then trapezoidal FFT on g(tau) * exp(+i pi tau/beta) is O(h^4) accurate for ALL iwn!!
    for (int r = 0; r < N; r++) {
        // Reconstruct V_eff(r, tau_j) via 1D FFT of length N_tau
        fill(tbuf.begin(), tbuf.end(), cd(0.0, 0.0));
        tbuf[0] = cd(Veff_r_m[r], 0.0);
        int m_use = min(M_bose, N_tau / 2);
        for (int m = 1; m < m_use; m++) {
            double vm = Veff_r_m[(size_t)m * N + r];
            tbuf[m] = cd(vm, 0.0);
            tbuf[N_tau - m] = cd(vm, 0.0);
        }
        fft1d(tbuf, false); // sum_m V(m) exp(-i 2pi m j / N_tau) -> multiply by T = 1/beta
        vector<double> s_tau(N_tau + 1);
        for (int j = 0; j < N_tau; j++) {
            double vrj = T * tbuf[j].real();
            s_tau[j] = vrj * G1_r[(size_t)j * N + r];
        }
        s_tau[N_tau] = (T * tbuf[0].real()) * G1_r_beta[r];

        double c0 = 0.5 * (s_tau[0] + s_tau[N_tau]);
        double sp0 = (-3.0 * s_tau[0] + 4.0 * s_tau[1] - s_tau[2]) / (2.0 * dtau);
        double spb = (3.0 * s_tau[N_tau] - 4.0 * s_tau[N_tau - 1] + s_tau[N_tau - 2]) / (2.0 * dtau);
        double c1 = 0.5 * (sp0 + spb);

        for (int j = 0; j < N_tau; j++) {
            double tau = j * dtau;
            double gj = s_tau[j] - c0 - c1 * (tau - 0.5 * beta);
            tbuf[j] = gj * phase[j];
        }
        // invert=true gives (1/N_tau) sum_j gj exp(+i (2n+1) pi tau_j / beta); multiply by beta!
        fft1d(tbuf, true);
        int n_use = min(N_ferm, N_tau);
        for (int nn = 0; nn < n_use; nn++) {
            double wn = (2 * nn + 1) * PI * T;
            cd val = beta * tbuf[nn];
            // Add back analytic integrals of c0 and c1*(tau - beta/2):
            // int c0 e^{iwn tau} dtau = -2*c0 / (iwn) = +2*i*c0 / wn
            // int c1*(tau - beta/2) e^{iwn tau} dtau = -2*c1 / wn^2
            val += cd(-2.0 * c1 / (wn * wn), 2.0 * c0 / wn);
            sig_r_n[(size_t)nn * N + r] = val;
        }
    }

    // 2D FFT r -> k for each nn = 0..N_ferm-1, and add Hartree U*n/2
    sigma2_half.assign((size_t)N_ferm * N, cd(0.0, 0.0));
    double hartree = 0.5 * U * n;
    for (int nn = 0; nn < N_ferm; nn++) {
        for (int r = 0; r < N; r++) work[r] = sig_r_n[(size_t)nn * N + r];
        fft2d(work, L, false); // sum_r e^{-ik.r} Sigma(r)
        cd* dst = &sigma2_half[(size_t)nn * N];
        for (int k = 0; k < N; k++) dst[k] = hartree + work[k];
    }
}

int main(int argc, char** argv) {
    // CLI: ./tpsc_plus U tp tpp p T L N_ferm M_bose N_tau [fix_mu2_fb=1] [dump_prefix=""]
    double U = (argc > 1) ? atof(argv[1]) : 7.0;
    double tp = (argc > 2) ? atof(argv[2]) : 0.0;
    double tpp = (argc > 3) ? atof(argv[3]) : 0.0;
    double p = (argc > 4) ? atof(argv[4]) : 0.04;
    double T = (argc > 5) ? atof(argv[5]) : 0.15;
    int L = (argc > 6) ? atoi(argv[6]) : 64;
    int N_ferm = (argc > 7) ? atoi(argv[7]) : 128;
    int M_bose = (argc > 8) ? atoi(argv[8]) : 128;
    int N_tau = (argc > 9) ? atoi(argv[9]) : 256;
    int fix_mu2_fb = (argc > 10) ? atoi(argv[10]) : 1;
    string dump_prefix = (argc > 11) ? string(argv[11]) : "";
    double g_fb = (U >= 3.0) ? 0.25 : 0.375;
    double g_full = (U >= 3.0) ? 0.375 : 0.25;

    double beta = 1.0 / T;
    double n = 1.0 - p;
    int N = L * L;

    vector<double> eps(N);
    for (int ix = 0; ix < L; ix++) {
        double kx = 2.0 * PI * ix / L;
        for (int iy = 0; iy < L; iy++) {
            double ky = 2.0 * PI * iy / L;
            eps[ix * L + iy] = dispersion(kx, ky, tp, tpp);
        }
    }
    double mu1 = find_mu0(eps, beta, n);

    // Step 0: bare bubble & TPSC
    vector<cd> sigma_cl_half;
    vector<double> chi2;
    double chi2_loc0 = 0.0;
    compute_chi2(L, N_ferm, M_bose, N_tau, beta, eps, mu1, mu1, sigma_cl_half, chi2, chi2_loc0);
    double Usp = solve_Usp(chi2, chi2_loc0, N, M_bose, beta, U, n);

    vector<double> chi_sp0(N);
    for (int q = 0; q < N; q++) chi_sp0[q] = chi2[q] / (1.0 - 0.5 * Usp * chi2[q]);

    // Adaptive damped self-consistent loop on Sigma_cl and chi_sp0!
    // Key trick: damp Sigma_cl directly with adaptive alpha in [0.05, 0.35], starting softly!
    sigma_cl_half.assign((size_t)N_ferm * N, cd(0.0, 0.0));
    double mu2_cl = mu1;
    double alpha = 0.15;
    double prev_err = 1e30;
    vector<cd> work1(N), work2(N);
    int final_iter = 0;
    double final_err = 1e30;

    for (int iter = 1; iter <= 150; iter++) {
        for (int q = 0; q < N; q++) work1[q] = cd(chi_sp0[q], 0.0);
        fft2d(work1, L, true);
        vector<double> chi_sp0_r(N);
        for (int r = 0; r < N; r++) chi_sp0_r[r] = work1[r].real();

        double pre = g_fb * U * Usp * T;
        double max_sig_diff = 0.0;
        double a_use = (iter == 1) ? 0.10 : alpha;
        for (int m = 0; m < N_ferm; m++) {
            double wn = (2 * m + 1) * PI * T;
            cd iwn(0.0, wn);
            for (int k = 0; k < N; k++) work2[k] = 1.0 / (iwn + mu1 - eps[k]);
            fft2d(work2, L, true);
            for (int r = 0; r < N; r++) work2[r] *= (pre * chi_sp0_r[r]);
            fft2d(work2, L, false);
            cd* dst = &sigma_cl_half[(size_t)m * N];
            for (int k = 0; k < N; k++) {
                double d = abs(work2[k] - dst[k]);
                if (m == 0 && d > max_sig_diff) max_sig_diff = d;
                dst[k] = (1.0 - a_use) * dst[k] + a_use * work2[k];
            }
        }

        if (fix_mu2_fb) mu2_cl = find_mu_sigma(eps, sigma_cl_half, beta, N_ferm, n, mu2_cl, 0.0);
        else mu2_cl = mu1;

        compute_chi2(L, N_ferm, M_bose, N_tau, beta, eps, mu1, mu2_cl, sigma_cl_half, chi2, chi2_loc0);
        double Usp_new = solve_Usp(chi2, chi2_loc0, N, M_bose, beta, U, n);
        double u_diff = fabs(Usp_new - Usp);
        double err = max(u_diff, max_sig_diff);

        // Adaptive damping: reduce alpha if error increased
        if (iter > 3 && err > prev_err * 1.05) {
            alpha = max(0.04, alpha * 0.6);
        } else if (iter > 3 && err < prev_err * 0.85) {
            alpha = min(0.35, alpha * 1.05);
        }
        prev_err = err;
        Usp = Usp_new;
        for (int q = 0; q < N; q++) chi_sp0[q] = chi2[q] / (1.0 - 0.5 * Usp * chi2[q]);

        final_iter = iter;
        final_err = err;
        if (err < 1e-6 && iter >= 5) break;
    }

    double D = (U > 1e-12) ? (0.25 * n * n * Usp / U) : (0.25 * n * n);
    double Uch = solve_Uch(chi2, chi2_loc0, N, M_bose, beta, n, D);
    double chi_max, qx_max, qy_max, xi_curv, xi_oz;
    extract_spin_props(L, chi2, chi_sp0, Usp, chi_max, qx_max, qy_max, xi_curv, xi_oz);

    // Compute full second-level self-energy Sigma^{(2)}(k, iwn)
    vector<cd> sigma2_half;
    compute_sigma2_full(L, N_ferm, M_bose, N_tau, beta, eps, mu1, U, n, Usp, Uch, g_full, chi2, sigma2_half);
    double mu2 = find_mu_sigma(eps, sigma2_half, beta, N_ferm, n, mu1 + 0.5 * U * n, 0.5 * U * n);

    // Check Tr(Sigma^{(2)} G^{(1)}) consistency!
    // Tr(Sigma G1) = U*n^2/4 + 2*(T/N) sum_{k, n>=0} Re[ (Sigma(k,iwn) - U*n/2) * G1(k, iwn) ]
    double tr_sg = 0.25 * U * n * n;
    for (int m = 0; m < N_ferm; m++) {
        double wn = (2 * m + 1) * PI * T;
        cd iwn(0.0, wn);
        const cd* s2 = &sigma2_half[(size_t)m * N];
        double s = 0.0;
        for (int k = 0; k < N; k++) {
            cd g1 = 1.0 / (iwn + mu1 - eps[k]);
            s += ((s2[k] - 0.5 * U * n) * g1).real();
        }
        tr_sg += 2.0 * (T / N) * s;
    }

    // Antinodal (pi, 0) and Nodal (pi/2, pi/2) diagnostics
    int idx_AN = (L / 2) * L + 0;
    int idx_N  = (L / 4) * L + (L / 4);
    cd sig_AN0 = sigma2_half[idx_AN];
    cd sig_AN1 = sigma2_half[N + idx_AN];
    cd sig_N0  = sigma2_half[idx_N];
    cd sig_N1  = sigma2_half[N + idx_N];
    double dImSig_AN = sig_AN0.imag() - sig_AN1.imag();
    double dImSig_N  = sig_N0.imag()  - sig_N1.imag();
    double eps_VHS = dispersion(PI, 0.0, tp, tpp);
    double eps_star_VHS = eps_VHS - mu2 + 0.5 * U * n;
    double eps_tilde_AN = eps_VHS - mu2 + sig_AN0.real(); // lowest-freq proxy for Re Sigma(0)

    printf("RESULT U=%.4f tp=%.4f tpp=%.4f p=%.4f T=%.4f L=%d it=%d err=%.2e "
           "Usp=%.6f Uch=%.6f D=%.6f TrSG/UD=%.5f "
           "chi_max=%.4f Q=(%.4f,%.4f) xi_curv=%.4f xi_oz=%.4f "
           "mu1=%.5f mu2=%.5f epsVHS_H=%.5f epsVHS_int=%.5f "
           "ImSigAN0=%.5f dImSigAN=%.5f ImSigN0=%.5f dImSigN=%.5f\n",
           U, tp, tpp, p, T, L, final_iter, final_err,
           Usp, Uch, D, (U*D > 1e-12 ? tr_sg/(U*D) : 1.0),
           chi_max, qx_max, qy_max, xi_curv, xi_oz,
           mu1, mu2, eps_star_VHS, eps_tilde_AN,
           sig_AN0.imag(), dImSig_AN, sig_N0.imag(), dImSig_N);

    if (!dump_prefix.empty()) {
        // Dump Matsubara self-energy along antinodal cut (0..L/2, 0), (L/2, 0..L/2), and nodal cut (j, j)
        // plus 8-site DCA patch-averaged G_C(beta/2) and G_B(beta/2)!
        string fn = dump_prefix + "_sig.txt";
        FILE* fp = fopen(fn.c_str(), "w");
        fprintf(fp, "# U=%.6f tp=%.6f tpp=%.6f p=%.6f T=%.6f L=%d mu2=%.8f Usp=%.8f D=%.8f xi_oz=%.6f\n",
                U, tp, tpp, p, T, L, mu2, Usp, D, xi_oz);
        // Save k-points: AN=(L/2,0), all (ix, 0) for ix=0..L/2, all (L/2, iy) for iy=0..L/2, all (j, j) for j=0..L/2
        auto dump_k = [&](const char* label, int ix, int iy) {
            int idx = ix * L + iy;
            double kx = 2.0 * PI * ix / L, ky = 2.0 * PI * iy / L;
            fprintf(fp, "K %s %d %d %.8f %.8f %.8f", label, ix, iy, kx, ky, eps[idx]);
            int n_out = min(N_ferm, 64);
            for (int m = 0; m < n_out; m++) {
                cd s = sigma2_half[(size_t)m * N + idx];
                fprintf(fp, " %.8e %.8e", s.real(), s.imag());
            }
            fprintf(fp, "\n");
        };
        for (int ix = 0; ix <= L / 2; ix++) dump_k("GX", ix, 0);
        for (int iy = 1; iy <= L / 2; iy++) dump_k("XM", L / 2, iy);
        for (int j = 0; j <= L / 2; j++) dump_k("GM", j, j);
        fclose(fp);
    }
    return 0;
}
