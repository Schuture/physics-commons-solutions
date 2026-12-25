// Exact uniform-grid RK4 solver for spherical mixed (p+s)-spin quench DMFE
// Initial condition: equilibrium at T = 1/beta, quenched to T_f = 0 at t = 0.
// Used for short-time (t <= 60) ground-truth verification of the RG solver.
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <algorithm>

struct Model {
    int p, s;
    double lam, beta;
    inline double f(double q) const { return lam * std::pow(q, p) + (1.0 - lam) * std::pow(q, s); }
    inline double fp(double q) const { return lam * p * std::pow(q, p - 1) + (1.0 - lam) * s * std::pow(q, s - 1); }
    inline double fpp(double q) const {
        double a = (p >= 2) ? lam * p * (p - 1) * std::pow(q, p - 2) : 0.0;
        double b = (s >= 2) ? (1.0 - lam) * s * (s - 1) * std::pow(q, s - 2) : 0.0;
        return a + b;
    }
};

// Trapezoidal / Simpson-like weights for uniform grid 0..n
inline double quad_dot(int n, double dt, const double* a, const double* b) {
    if (n == 0) return 0.0;
    double sum = 0.5 * (a[0] * b[0] + a[n] * b[n]);
    for (int k = 1; k < n; ++k) sum += a[k] * b[k];
    return sum * dt;
}

int main(int argc, char** argv) {
    if (argc < 7) {
        fprintf(stderr, "Usage: %s p s lam T dt tmax\n", argv[0]);
        return 1;
    }
    Model m;
    m.p = atoi(argv[1]);
    m.s = atoi(argv[2]);
    m.lam = atof(argv[3]);
    double T = atof(argv[4]);
    m.beta = (T > 1e100 || T < 0) ? 0.0 : 1.0 / T;
    double dt = atof(argv[5]);
    double tmax = atof(argv[6]);
    int N = (int)std::llround(tmax / dt);
    int stride = N + 1;

    // Flat lower-triangular storage: row i stores j = 0..i
    auto idx = [](int i, int j) { return (size_t)i * (i + 1) / 2 + j; };
    size_t sz = (size_t)(N + 1) * (N + 2) / 2;
    std::vector<double> C(sz, 0.0), R(sz, 0.0);
    std::vector<double> mu(N + 1, 0.0), E(N + 1, 0.0);

    C[idx(0, 0)] = 1.0;
    R[idx(0, 0)] = 1.0;
    mu[0] = m.beta * m.fp(1.0);
    E[0] = -m.beta * m.f(1.0);

    // Scratch arrays
    std::vector<double> fppC(N + 1), fpC(N + 1), fppRC(N + 1);
    std::vector<double> c_pred(N + 1), r_pred(N + 1), c_new(N + 1), r_new(N + 1);
    std::vector<double> dC0(N + 1), dR0(N + 1), dC1(N + 1), dR1(N + 1);

    auto compute_rhs = [&](int n, const double* cn, const double* rn, double& mu_n, double& E_n, double* dC, double* dR) {
        for (int k = 0; k <= n; ++k) {
            double ck = cn[k];
            fpC[k] = m.fp(ck);
            fppC[k] = m.fpp(ck);
            fppRC[k] = fppC[k] * rn[k];
        }
        // mu(t_n) and E(t_n)
        double msum = 0.0, esum = 0.0;
        if (n > 0) {
            for (int k = 0; k <= n; ++k) {
                double w = (k == 0 || k == n) ? 0.5 * dt : dt;
                msum += w * (fppC[k] * cn[k] + fpC[k]) * rn[k];
                esum += w * fpC[k] * rn[k];
            }
        }
        mu_n = msum + m.beta * fpC[0] * cn[0];
        E_n = -esum - m.beta * m.f(cn[0]);

        for (int j = 0; j <= n; ++j) {
            // I1 = int_0^{t_n} fpp(C(n,k)) R(n,k) C(k,j) dk
            double I1 = 0.0;
            if (n > 0) {
                for (int k = 0; k <= n; ++k) {
                    double w = (k == 0 || k == n) ? 0.5 * dt : dt;
                    double Ckj = (k >= j) ? ((k == n) ? cn[j] : C[idx(k, j)]) : C[idx(j, k)];
                    I1 += w * fppRC[k] * Ckj;
                }
            }
            // I2 = int_0^{t_j} fp(C(n,k)) R(j,k) dk
            double I2 = 0.0;
            if (j > 0) {
                const double* Rj = &R[idx(j, 0)];
                if (j == n) {
                    for (int k = 0; k <= j; ++k) {
                        double w = (k == 0 || k == j) ? 0.5 * dt : dt;
                        I2 += w * fpC[k] * rn[k];
                    }
                } else {
                    for (int k = 0; k <= j; ++k) {
                        double w = (k == 0 || k == j) ? 0.5 * dt : dt;
                        I2 += w * fpC[k] * Rj[k];
                    }
                }
            }
            // I3 = int_{t_j}^{t_n} fpp(C(n,k)) R(n,k) R(k,j) dk
            double I3 = 0.0;
            if (j < n) {
                for (int k = j; k <= n; ++k) {
                    double w = (k == j || k == n) ? 0.5 * dt : dt;
                    double Rkj = (k == n) ? rn[j] : R[idx(k, j)];
                    I3 += w * fppRC[k] * Rkj;
                }
            }
            double bc = (j == n) ? 1.0 : C[idx(j, 0)];
            dC[j] = -mu_n * cn[j] + I1 + I2 + m.beta * fpC[0] * bc;
            dR[j] = -mu_n * rn[j] + I3;
        }
    };

    // Heun (predictor-corrector trapezoidal, 2nd order, rock-solid for Volterra!)
    // Use 4 fixed-point iterations for full implicit trapezoidal accuracy!
    double next_print = 0.0;
    printf("# t C(t,0) R(t,0) mu(t) E(t)\n");
    printf("%.8f %.12f %.12f %.12f %.12f\n", 0.0, 1.0, 1.0, mu[0], E[0]);
    for (int i = 0; i < N; ++i) {
        // Compute RHS at row i using current stored C[i], R[i]
        double mu_i, E_i;
        compute_rhs(i, &C[idx(i, 0)], &R[idx(i, 0)], mu_i, E_i, dC0.data(), dR0.data());
        mu[i] = mu_i; E[i] = E_i;

        // Predict row i+1
        for (int j = 0; j <= i; ++j) {
            c_new[j] = C[idx(i, j)] + dt * dC0[j];
            r_new[j] = R[idx(i, j)] + dt * dR0[j];
        }
        c_new[i + 1] = 1.0;
        r_new[i + 1] = 1.0;

        // Corrector iterations (implicit trapezoidal rule!)
        for (int it = 0; it < 6; ++it) {
            double mu_ip, E_ip;
            compute_rhs(i + 1, c_new.data(), r_new.data(), mu_ip, E_ip, dC1.data(), dR1.data());
            double maxd = 0.0;
            for (int j = 0; j <= i; ++j) {
                double cn = C[idx(i, j)] + 0.5 * dt * (dC0[j] + dC1[j]);
                double rn = R[idx(i, j)] + 0.5 * dt * (dR0[j] + dR1[j]);
                maxd = std::max(maxd, std::max(std::fabs(cn - c_new[j]), std::fabs(rn - r_new[j])));
                c_new[j] = cn;
                r_new[j] = rn;
            }
            c_new[i + 1] = 1.0;
            r_new[i + 1] = 1.0;
            mu[i + 1] = mu_ip;
            E[i + 1] = E_ip;
            if (maxd < 1e-13) break;
        }
        double* Ci1 = &C[idx(i + 1, 0)];
        double* Ri1 = &R[idx(i + 1, 0)];
        for (int j = 0; j <= i + 1; ++j) { Ci1[j] = c_new[j]; Ri1[j] = r_new[j]; }

        double t = (i + 1) * dt;
        if (t >= next_print - 1e-12 || i + 1 == N) {
            if (t > 0.0) {
                printf("%.8f %.12f %.12f %.12f %.12f\n", t, Ci1[0], Ri1[0], mu[i + 1], E[i + 1]);
            }
            next_print = (t < 2.0) ? t + 0.2 : ((t < 10.0) ? t + 1.0 : t + 5.0);
        }
    }
    return 0;
}
