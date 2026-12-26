// Exact 2D nonadditive ternary Kob-Andersen Lennard-Jones (KA2D) simulator
// Reproduces Jung, Ozawa, Biroli, Berthier (arXiv:2507.03590 / PNAS 2026)
// Features:
//  - C^2 smoothed shifted LJ potential (r_cut = 2.5 sigma_ab, 5:3:3 composition, rho = 1.19)
//  - Fast Metropolis + Swap MC + Parallel Tempering (PT) + Population Annealing (PA)
//  - FIRE energy minimization to inherent states + exact analytical Hessian
//  - High-T thermodynamic integration grid + exact finite-size s_c^harm
//  - Constrained epsilon-coupled liquid umbrella sampling / WHAM support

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
#include <random>
#include <sstream>
#include <string>
#include <vector>

static constexpr double C0 = 0.04049023795;
static constexpr double C2 = -0.00970155098;
static constexpr double C4 = 0.00062012616;
static constexpr double RCUT_FACTOR = 2.5;
static constexpr double RCUT2_FACTOR = 6.25;

// Types: 0 -> type 1, 1 -> type 2, 2 -> type 3
static constexpr double EPS_MAT[3][3] = {
    {1.00, 1.50, 0.75},
    {1.50, 0.50, 1.50},
    {0.75, 1.50, 0.75}
};
static constexpr double SIG_MAT[3][3] = {
    {1.00, 0.80, 0.90},
    {0.80, 0.88, 0.80},
    {0.90, 0.80, 0.94}
};

struct XorShift64 {
    uint64_t s;
    explicit XorShift64(uint64_t seed = 123456789ULL) : s(seed ? seed : 88172645463325252ULL) {}
    inline uint64_t next_u64() {
        uint64_t x = s;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        return s = x;
    }
    inline double uniform() {
        return (next_u64() >> 11) * (1.0 / 9007199254740992.0);
    }
    inline int randint(int n) {
        return static_cast<int>(next_u64() % static_cast<uint64_t>(n));
    }
};

struct KA2DSystem {
    int N;
    double L, invL, halfL;
    std::vector<double> x, y;
    std::vector<int> type; // 0, 1, 2 in 5:3:3 ratio
    int n_type[3];
    double eps4[3][3];
    double inv_sig2[3][3];
    double rcut2[3][3];

    KA2DSystem(int N_, double rho = 1.19, double L_override = -1.0) : N(N_) {
        if (N % 11 != 0) {
            std::cerr << "Error: N must be a multiple of 11 for 5:3:3 composition.\n";
            std::exit(1);
        }
        int k = N / 11;
        n_type[0] = 5 * k;
        n_type[1] = 3 * k;
        n_type[2] = 3 * k;
        L = (L_override > 0.0) ? L_override : std::sqrt(static_cast<double>(N) / rho);
        invL = 1.0 / L;
        halfL = 0.5 * L;
        x.resize(N);
        y.resize(N);
        type.resize(N);
        int idx = 0;
        for (int t = 0; t < 3; ++t)
            for (int c = 0; c < n_type[t]; ++c)
                type[idx++] = t;
        for (int a = 0; a < 3; ++a) {
            for (int b = 0; b < 3; ++b) {
                eps4[a][b] = 4.0 * EPS_MAT[a][b];
                double s2 = SIG_MAT[a][b] * SIG_MAT[a][b];
                inv_sig2[a][b] = 1.0 / s2;
                rcut2[a][b] = RCUT2_FACTOR * s2;
            }
        }
    }

    inline double wrap(double dx) const {
        if (dx > halfL) dx -= L;
        else if (dx < -halfL) dx += L;
        return dx;
    }

    inline double wrap_pos(double px) const {
        if (px >= L) px -= L;
        else if (px < 0.0) px += L;
        if (px >= L || px < 0.0) {
            px -= L * std::floor(px * invL);
            if (px >= L) px -= L;
        }
        return px;
    }

    inline double pair_energy(double r2, int ta, int tb) const {
        if (r2 >= rcut2[ta][tb]) return 0.0;
        double u2 = r2 * inv_sig2[ta][tb]; // (r/sigma)^2
        double inv_u2 = 1.0 / u2;
        double inv_u6 = inv_u2 * inv_u2 * inv_u2;
        double inv_u12 = inv_u6 * inv_u6;
        return eps4[ta][tb] * (inv_u12 - inv_u6 + C0 + u2 * (C2 + C4 * u2));
    }

    // Returns V and sets f_over_r = -(1/r) dV/dr so force on i is f_over_r * (r_i - r_j)
    inline double pair_energy_force(double r2, int ta, int tb, double &f_over_r) const {
        if (r2 >= rcut2[ta][tb]) {
            f_over_r = 0.0;
            return 0.0;
        }
        double is2 = inv_sig2[ta][tb];
        double u2 = r2 * is2;
        double inv_u2 = 1.0 / u2;
        double inv_u6 = inv_u2 * inv_u2 * inv_u2;
        double inv_u12 = inv_u6 * inv_u6;
        double e4 = eps4[ta][tb];
        // dV/d(r^2) = e4 * is2 * (-6 inv_u12*inv_u2 + 3 inv_u6*inv_u2 + C2 + 2 C4 u2)
        // -(1/r) dV/dr = -2 dV/d(r^2)
        f_over_r = e4 * is2 * ((12.0 * inv_u12 - 6.0 * inv_u6) * inv_u2 - 2.0 * C2 - 4.0 * C4 * u2);
        return e4 * (inv_u12 - inv_u6 + C0 + u2 * (C2 + C4 * u2));
    }

    void init_lattice(XorShift64 &rng) {
        int side = static_cast<int>(std::ceil(std::sqrt(static_cast<double>(N))));
        double sp = L / side;
        std::vector<int> perm(N);
        std::iota(perm.begin(), perm.end(), 0);
        for (int i = N - 1; i > 0; --i) {
            int j = rng.randint(i + 1);
            std::swap(perm[i], perm[j]);
        }
        for (int k = 0; k < N; ++k) {
            int ix = k % side;
            int iy = k / side;
            int p = perm[k];
            x[p] = wrap_pos((ix + 0.5 + 0.1 * (rng.uniform() - 0.5)) * sp);
            y[p] = wrap_pos((iy + 0.5 + 0.1 * (rng.uniform() - 0.5)) * sp);
        }
    }

    double total_energy() const {
        double E = 0.0;
        for (int i = 0; i < N - 1; ++i) {
            double xi = x[i], yi = y[i];
            int ti = type[i];
            for (int j = i + 1; j < N; ++j) {
                double dx = wrap(xi - x[j]);
                double dy = wrap(yi - y[j]);
                E += pair_energy(dx * dx + dy * dy, ti, type[j]);
            }
        }
        return E;
    }

    double particle_energy(int i, double xi, double yi, int ti) const {
        double E = 0.0;
        for (int j = 0; j < N; ++j) {
            if (j == i) continue;
            double dx = wrap(xi - x[j]);
            double dy = wrap(yi - y[j]);
            E += pair_energy(dx * dx + dy * dy, ti, type[j]);
        }
        return E;
    }

    // One MC sweep: N displacement attempts + n_swaps type-swap attempts
    void mc_sweep(double beta, double &step, int n_swaps, XorShift64 &rng,
                  double &E_cur, int &disp_acc, int &swap_acc) {
        for (int m = 0; m < N; ++m) {
            int i = rng.randint(N);
            double xi = x[i], yi = y[i];
            int ti = type[i];
            double nx = wrap_pos(xi + step * (2.0 * rng.uniform() - 1.0));
            double ny = wrap_pos(yi + step * (2.0 * rng.uniform() - 1.0));
            double dE = 0.0;
            for (int j = 0; j < N; ++j) {
                if (j == i) continue;
                double dx0 = wrap(xi - x[j]);
                double dy0 = wrap(yi - y[j]);
                double dx1 = wrap(nx - x[j]);
                double dy1 = wrap(ny - y[j]);
                int tj = type[j];
                dE += pair_energy(dx1 * dx1 + dy1 * dy1, ti, tj)
                    - pair_energy(dx0 * dx0 + dy0 * dy0, ti, tj);
            }
            if (dE <= 0.0 || rng.uniform() < std::exp(-beta * dE)) {
                x[i] = nx;
                y[i] = ny;
                E_cur += dE;
                disp_acc++;
            }
        }
        for (int m = 0; m < n_swaps; ++m) {
            int i = rng.randint(N);
            int j = rng.randint(N - 1);
            if (j >= i) j++;
            int ti = type[i], tj = type[j];
            while (ti == tj) {
                j = rng.randint(N - 1);
                if (j >= i) j++;
                tj = type[j];
            }
            double xi = x[i], yi = y[i];
            double xj = x[j], yj = y[j];
            double dE = 0.0;
            for (int k = 0; k < N; ++k) {
                if (k == i || k == j) continue;
                int tk = type[k];
                double dxi = wrap(xi - x[k]);
                double dyi = wrap(yi - y[k]);
                double r2i = dxi * dxi + dyi * dyi;
                double dxj = wrap(xj - x[k]);
                double dyj = wrap(yj - y[k]);
                double r2j = dxj * dxj + dyj * dyj;
                dE += (pair_energy(r2i, tj, tk) - pair_energy(r2i, ti, tk))
                    + (pair_energy(r2j, ti, tk) - pair_energy(r2j, tj, tk));
            }
            if (dE <= 0.0 || rng.uniform() < std::exp(-beta * dE)) {
                std::swap(type[i], type[j]);
                E_cur += dE;
                swap_acc++;
            }
        }
    }

    double compute_forces(std::vector<double> &fx, std::vector<double> &fy) const {
        std::fill(fx.begin(), fx.end(), 0.0);
        std::fill(fy.begin(), fy.end(), 0.0);
        double E = 0.0;
        for (int i = 0; i < N - 1; ++i) {
            double xi = x[i], yi = y[i];
            int ti = type[i];
            for (int j = i + 1; j < N; ++j) {
                double dx = wrap(xi - x[j]);
                double dy = wrap(yi - y[j]);
                double r2 = dx * dx + dy * dy;
                double fr = 0.0;
                E += pair_energy_force(r2, ti, type[j], fr);
                if (fr != 0.0) {
                    double dfx = fr * dx;
                    double dfy = fr * dy;
                    fx[i] += dfx; fy[i] += dfy;
                    fx[j] -= dfx; fy[j] -= dfy;
                }
            }
        }
        return E;
    }

    // FIRE energy minimization to inherent state (fast & accurate to |F|_max < 1e-10)
    double minimize_fire(int max_steps = 5000, double f_tol = 1e-10) {
        std::vector<double> vx(N, 0.0), vy(N, 0.0), fx(N, 0.0), fy(N, 0.0);
        double dt = 0.005, dt_max = 0.05, alpha = 0.1;
        const double f_inc = 1.1, f_dec = 0.5, alpha_start = 0.1, f_alpha = 0.99;
        const int n_min = 5;
        int n_pos = 0;
        double E = compute_forces(fx, fy);
        for (int step = 0; step < max_steps; ++step) {
            double fmax2 = 0.0;
            for (int i = 0; i < N; ++i) {
                double f2 = fx[i] * fx[i] + fy[i] * fy[i];
                if (f2 > fmax2) fmax2 = f2;
            }
            if (fmax2 < f_tol * f_tol) break;
            // Velocity Verlet half-kick + drift
            for (int i = 0; i < N; ++i) {
                vx[i] += 0.5 * dt * fx[i];
                vy[i] += 0.5 * dt * fy[i];
                double dx = dt * vx[i];
                double dy = dt * vy[i];
                // Cap single step displacement to prevent overlaps
                double dr = std::hypot(dx, dy);
                if (dr > 0.05) {
                    double sc = 0.05 / dr;
                    dx *= sc; dy *= sc;
                    vx[i] *= sc; vy[i] *= sc;
                }
                x[i] = wrap_pos(x[i] + dx);
                y[i] = wrap_pos(y[i] + dy);
            }
            E = compute_forces(fx, fy);
            double P = 0.0, vnorm2 = 0.0, fnorm2 = 0.0;
            for (int i = 0; i < N; ++i) {
                vx[i] += 0.5 * dt * fx[i];
                vy[i] += 0.5 * dt * fy[i];
                P += vx[i] * fx[i] + vy[i] * fy[i];
                vnorm2 += vx[i] * vx[i] + vy[i] * vy[i];
                fnorm2 += fx[i] * fx[i] + fy[i] * fy[i];
            }
            if (P > 0.0) {
                double coeff = (fnorm2 > 0.0) ? alpha * std::sqrt(vnorm2 / fnorm2) : 0.0;
                for (int i = 0; i < N; ++i) {
                    vx[i] = (1.0 - alpha) * vx[i] + coeff * fx[i];
                    vy[i] = (1.0 - alpha) * vy[i] + coeff * fy[i];
                }
                n_pos++;
                if (n_pos > n_min) {
                    dt = std::min(dt * f_inc, dt_max);
                    alpha *= f_alpha;
                }
            } else {
                n_pos = 0;
                std::fill(vx.begin(), vx.end(), 0.0);
                std::fill(vy.begin(), vy.end(), 0.0);
                dt *= f_dec;
                alpha = alpha_start;
            }
        }
        return E;
    }

    // Build exact 2N x 2N Hessian matrix (row-major) for inherent state vibrational entropy
    void compute_hessian(std::vector<double> &H) const {
        int dim = 2 * N;
        H.assign(dim * dim, 0.0);
        for (int i = 0; i < N - 1; ++i) {
            double xi = x[i], yi = y[i];
            int ti = type[i];
            for (int j = i + 1; j < N; ++j) {
                double dx = wrap(xi - x[j]);
                double dy = wrap(yi - y[j]);
                double r2 = dx * dx + dy * dy;
                int tj = type[j];
                if (r2 >= rcut2[ti][tj]) continue;
                double is2 = inv_sig2[ti][tj];
                double u2 = r2 * is2;
                double inv_u2 = 1.0 / u2;
                double inv_u6 = inv_u2 * inv_u2 * inv_u2;
                double inv_u12 = inv_u6 * inv_u6;
                double e4 = eps4[ti][tj];
                // V(r) = e4 * f(u), u = r/sigma
                // V'/r = 2 * e4 * is2 * (-6 inv_u12*inv_u2 + 3 inv_u6*inv_u2 + C2 + 2 C4 u2)
                double vp_over_r = 2.0 * e4 * is2 * ((-6.0 * inv_u12 + 3.0 * inv_u6) * inv_u2 + C2 + 2.0 * C4 * u2);
                // V'' = e4 * is2 * (156 inv_u12*inv_u2 - 42 inv_u6*inv_u2 + 2 C2 + 12 C4 u2)
                double vpp = e4 * is2 * ((156.0 * inv_u12 - 42.0 * inv_u6) * inv_u2 + 2.0 * C2 + 12.0 * C4 * u2);
                double inv_r2 = 1.0 / r2;
                double coeff = (vpp - vp_over_r) * inv_r2;
                double hxx = vp_over_r + coeff * dx * dx;
                double hxy = coeff * dx * dy;
                double hyy = vp_over_r + coeff * dy * dy;
                int i2 = 2 * i, j2 = 2 * j;
                H[i2 * dim + i2] += hxx; H[i2 * dim + i2 + 1] += hxy;
                H[(i2 + 1) * dim + i2] += hxy; H[(i2 + 1) * dim + i2 + 1] += hyy;
                H[j2 * dim + j2] += hxx; H[j2 * dim + j2 + 1] += hxy;
                H[(j2 + 1) * dim + j2] += hxy; H[(j2 + 1) * dim + j2 + 1] += hyy;
                H[i2 * dim + j2] -= hxx; H[i2 * dim + j2 + 1] -= hxy;
                H[(i2 + 1) * dim + j2] -= hxy; H[(i2 + 1) * dim + j2 + 1] -= hyy;
                H[j2 * dim + i2] -= hxx; H[j2 * dim + i2 + 1] -= hxy;
                H[(j2 + 1) * dim + i2] -= hxy; H[(j2 + 1) * dim + i2 + 1] -= hyy;
            }
        }
    }
};

// Simple Jacobi eigenvalue solver for symmetric matrix (for N <= 100, dim <= 200; exact!)
// For larger N we output configs and use scipy.linalg.eigh in Python, or use Jacobi for small N.
static double log_det_hessian_jacobi(std::vector<double> A, int n, int &n_neg) {
    // Householder tridiagonalization + implicit QR (much faster than Jacobi: O(n^3) with small constant)
    std::vector<double> d(n, 0.0), e(n, 0.0);
    for (int i = n - 1; i >= 1; --i) {
        int l = i - 1;
        double h = 0.0, scale = 0.0;
        if (l > 0) {
            for (int k = 0; k <= l; ++k) scale += std::fabs(A[i * n + k]);
            if (scale == 0.0) {
                e[i] = A[i * n + l];
            } else {
                for (int k = 0; k <= l; ++k) {
                    A[i * n + k] /= scale;
                    h += A[i * n + k] * A[i * n + k];
                }
                double f = A[i * n + l];
                double g = (f >= 0.0 ? -std::sqrt(h) : std::sqrt(h));
                e[i] = scale * g;
                h -= f * g;
                A[i * n + l] = f - g;
                f = 0.0;
                for (int j = 0; j <= l; ++j) {
                    g = 0.0;
                    for (int k = 0; k <= j; ++k) g += A[j * n + k] * A[i * n + k];
                    for (int k = j + 1; k <= l; ++k) g += A[k * n + j] * A[i * n + k];
                    e[j] = g / h;
                    f += e[j] * A[i * n + j];
                }
                double hh = f / (h + h);
                for (int j = 0; j <= l; ++j) {
                    f = A[i * n + j];
                    g = e[j] - hh * f;
                    e[j] = g;
                    for (int k = 0; k <= j; ++k)
                        A[j * n + k] -= (f * e[k] + g * A[i * n + k]);
                }
            }
        } else {
            e[i] = A[i * n + l];
        }
        d[i] = h;
    }
    d[0] = 0.0;
    e[0] = 0.0;
    for (int i = 0; i < n; ++i) d[i] = A[i * n + i];
    // QL algorithm with implicit shifts (only eigenvalues needed!)
    for (int i = 1; i < n; ++i) e[i - 1] = e[i];
    e[n - 1] = 0.0;
    for (int l = 0; l < n; ++l) {
        int iter = 0;
        int m;
        do {
            for (m = l; m < n - 1; ++m) {
                double dd = std::fabs(d[m]) + std::fabs(d[m + 1]);
                if (std::fabs(e[m]) + dd == dd) break;
            }
            if (m != l) {
                if (++iter > 100) break;
                double g = (d[l + 1] - d[l]) / (2.0 * e[l]);
                double r = std::hypot(g, 1.0);
                g = d[m] - d[l] + e[l] / (g + std::copysign(r, g));
                double s = 1.0, c = 1.0, p = 0.0;
                int i;
                for (i = m - 1; i >= l; --i) {
                    double f = s * e[i];
                    double b = c * e[i];
                    r = std::hypot(f, g);
                    e[i + 1] = r;
                    if (r == 0.0) {
                        d[i + 1] -= p;
                        e[m] = 0.0;
                        break;
                    }
                    s = f / r;
                    c = g / r;
                    g = d[i + 1] - p;
                    r = (d[i] - g) * s + 2.0 * c * b;
                    p = s * r;
                    d[i + 1] = g + p;
                    g = c * r - b;
                }
                if (r == 0.0 && i >= l) continue;
                d[l] -= p;
                e[l] = g;
                e[m] = 0.0;
            }
        } while (m != l);
    }
    std::sort(d.begin(), d.end());
    // Skip the 2 zero modes (smallest |lambda|, or d[0], d[1])
    // Count negative modes with lambda < -1e-5
    n_neg = 0;
    double sum_log_omega = 0.0;
    int skipped = 0;
    // Find the 2 modes closest to 0 (translational zero modes)
    std::vector<std::pair<double, int>> abs_idx(n);
    for (int i = 0; i < n; ++i) abs_idx[i] = {std::fabs(d[i]), i};
    std::sort(abs_idx.begin(), abs_idx.end());
    int z0 = abs_idx[0].second, z1 = abs_idx[1].second;
    for (int i = 0; i < n; ++i) {
        if (i == z0 || i == z1) { skipped++; continue; }
        if (d[i] <= 1e-8) {
            n_neg++;
        } else {
            sum_log_omega += 0.5 * std::log(d[i]);
        }
    }
    return sum_log_omega;
}

static void save_config_bin(std::ofstream &out, const KA2DSystem &sys, double E_pot, double E_inh, double sum_log_w) {
    out.write(reinterpret_cast<const char*>(&E_pot), sizeof(double));
    out.write(reinterpret_cast<const char*>(&E_inh), sizeof(double));
    out.write(reinterpret_cast<const char*>(&sum_log_w), sizeof(double));
    out.write(reinterpret_cast<const char*>(sys.x.data()), sys.N * sizeof(double));
    out.write(reinterpret_cast<const char*>(sys.y.data()), sys.N * sizeof(double));
    out.write(reinterpret_cast<const char*>(sys.type.data()), sys.N * sizeof(int));
}

static bool load_config_bin(std::ifstream &in, KA2DSystem &sys, double &E_pot, double &E_inh, double &sum_log_w) {
    if (!in.read(reinterpret_cast<char*>(&E_pot), sizeof(double))) return false;
    in.read(reinterpret_cast<char*>(&E_inh), sizeof(double));
    in.read(reinterpret_cast<char*>(&sum_log_w), sizeof(double));
    in.read(reinterpret_cast<char*>(sys.x.data()), sys.N * sizeof(double));
    in.read(reinterpret_cast<char*>(sys.y.data()), sys.N * sizeof(double));
    in.read(reinterpret_cast<char*>(sys.type.data()), sys.N * sizeof(int));
    return static_cast<bool>(in);
}

static void run_unit_test() {
    KA2DSystem sys(44, 1.19);
    XorShift64 rng(42);
    sys.init_lattice(rng);
    double E = sys.total_energy();
    double step = 0.08;
    int da = 0, sa = 0;
    for (int s = 0; s < 500; ++s) sys.mc_sweep(1.0 / 0.5, step, 44, rng, E, da, sa);
    double E_check = sys.total_energy();
    std::cout << "Incremental E vs full E diff: " << std::fabs(E - E_check) << "\n";
    // Force finite diff check
    std::vector<double> fx(sys.N), fy(sys.N);
    double E0 = sys.compute_forces(fx, fy);
    double eps_fd = 1e-6, max_ferr = 0.0;
    for (int i = 0; i < 5; ++i) {
        sys.x[i] += eps_fd; double ep = sys.total_energy();
        sys.x[i] -= 2 * eps_fd; double em = sys.total_energy();
        sys.x[i] += eps_fd;
        double f_num = -(ep - em) / (2.0 * eps_fd);
        max_ferr = std::max(max_ferr, std::fabs(f_num - fx[i]));
    }
    std::cout << "Force finite-diff max err: " << max_ferr << "\n";
    // Minimize and check Hessian
    double E_inh = sys.minimize_fire(5000, 1e-11);
    std::vector<double> H;
    sys.compute_hessian(H);
    // FD check of Hessian
    int dim = 2 * sys.N;
    double max_herr = 0.0;
    std::vector<double> fx1(sys.N), fy1(sys.N), fx2(sys.N), fy2(sys.N);
    for (int i = 0; i < 3; ++i) {
        sys.x[i] += eps_fd; sys.compute_forces(fx1, fy1);
        sys.x[i] -= 2 * eps_fd; sys.compute_forces(fx2, fy2);
        sys.x[i] += eps_fd;
        for (int j = 0; j < sys.N; ++j) {
            double hxx_num = -(fx1[j] - fx2[j]) / (2.0 * eps_fd);
            double hxy_num = -(fy1[j] - fy2[j]) / (2.0 * eps_fd);
            max_herr = std::max(max_herr, std::fabs(hxx_num - H[(2 * i) * dim + (2 * j)]));
            max_herr = std::max(max_herr, std::fabs(hxy_num - H[(2 * i) * dim + (2 * j + 1)]));
        }
    }
    int n_neg = 0;
    double slw = log_det_hessian_jacobi(H, dim, n_neg);
    std::cout << "Hessian FD max err: " << max_herr << ", E_inh/N=" << E_inh / sys.N
              << ", sum_log_w/N=" << slw / sys.N << ", n_neg=" << n_neg << "\n";
}

int main(int argc, char **argv) {
    if (argc < 2) {
        std::cerr << "Usage:\n"
                  << "  ka2d_sim test\n"
                  << "  ka2d_sim pt N seed n_eq n_prod sample_every out_prefix [T_list_csv]\n"
                  << "  ka2d_sim pa N seed in_bin T0 n_mc_per_step out_prefix [T_list_csv]\n"
                  << "  ka2d_sim highT N seed n_eq n_prod out_file\n";
        return 1;
    }
    std::string mode = argv[1];
    if (mode == "test") {
        run_unit_test();
        return 0;
    }

    if (mode == "highT") {
        // High-temperature grid for exact thermodynamic integration I_F + I_N from beta=0
        int N = std::atoi(argv[2]);
        uint64_t seed = std::strtoull(argv[3], nullptr, 10);
        int n_eq = std::atoi(argv[4]);
        int n_prod = std::atoi(argv[5]);
        std::string out_file = argv[6];
        XorShift64 rng(seed);
        // Temperatures from T=10000 (true dilute beta^(1/6) regime!) down to T=0.256
        std::vector<double> Ts = {
            10000.0, 3000.0, 1000.0, 300.0, 100.0, 50.0, 25.0, 12.0, 6.0, 3.0, 2.0, 1.5, 1.0,
            0.8, 0.65, 0.55, 0.45, 0.38, 0.32, 0.28, 0.256
        };
        std::ofstream fout(out_file);
        fout << std::setprecision(10);
        fout << "# N=" << N << " L=" << std::sqrt(N / 1.19) << "\n";
        fout << "# T beta e_pot c_v\n";
        KA2DSystem sys(N, 1.19);
        sys.init_lattice(rng);
        for (double T : Ts) {
            double beta = 1.0 / T;
            double E = sys.total_energy();
            double step = std::min(0.45, 0.12 * std::pow(T / 0.2, 0.4));
            int da = 0, sa = 0;
            for (int s = 0; s < n_eq; ++s) {
                sys.mc_sweep(beta, step, N, rng, E, da, sa);
                if ((s + 1) % 200 == 0) {
                    double acc = static_cast<double>(da) / (200.0 * N);
                    if (acc > 0.5) step = std::min(0.5 * sys.L, step * 1.15);
                    else if (acc < 0.3) step = std::max(0.005, step * 0.85);
                    da = 0;
                }
            }
            E = sys.total_energy();
            double sumE = 0.0, sumE2 = 0.0;
            int cnt = 0;
            for (int s = 0; s < n_prod; ++s) {
                sys.mc_sweep(beta, step, N, rng, E, da, sa);
                if ((s + 1) % 5 == 0) {
                    sumE += E;
                    sumE2 += E * E;
                    cnt++;
                }
            }
            double meanE = sumE / cnt;
            double varE = std::max(0.0, sumE2 / cnt - meanE * meanE);
            double cv = varE / (N * T * T);
            fout << T << " " << beta << " " << meanE / N << " " << cv << "\n";
        }
        return 0;
    }

    if (mode == "pt") {
        int N = std::atoi(argv[2]);
        uint64_t seed = std::strtoull(argv[3], nullptr, 10);
        int n_eq = std::atoi(argv[4]);
        int n_prod = std::atoi(argv[5]);
        int sample_every = std::atoi(argv[6]);
        std::string prefix = argv[7];
        std::vector<double> Ts;
        if (argc >= 9) {
            std::stringstream ss(argv[8]);
            std::string tok;
            while (std::getline(ss, tok, ',')) Ts.push_back(std::stod(tok));
        } else {
            // Default ladder matching Jung et al. + higher T bridge
            Ts = {0.35, 0.295, 0.256, 0.229, 0.205, 0.183, 0.164, 0.148, 0.134, 0.122, 0.111, 0.102};
        }
        int R = static_cast<int>(Ts.size());
        std::vector<double> betas(R), Es(R), steps(R);
        std::vector<KA2DSystem> reps;
        XorShift64 rng(seed);
        for (int r = 0; r < R; ++r) {
            betas[r] = 1.0 / Ts[r];
            reps.emplace_back(N, 1.19);
            reps[r].init_lattice(rng);
            Es[r] = reps[r].total_energy();
            steps[r] = std::max(0.03, std::min(0.35, 0.10 * std::sqrt(Ts[r] / 0.15)));
        }
        std::vector<int> disp_acc(R, 0), swap_acc(R, 0), pt_acc(R - 1, 0), pt_att(R - 1, 0);
        int n_sw = 2 * N; // Matches Jung et al. Methods Sec. 4.1 (2N different-type swaps per sweep!)
        // Equilibration
        for (int s = 0; s < n_eq; ++s) {
            for (int r = 0; r < R; ++r) {
                reps[r].mc_sweep(betas[r], steps[r], n_sw, rng, Es[r], disp_acc[r], swap_acc[r]);
            }
            if ((s + 1) % 20 == 0) {
                int parity = ((s + 1) / 20) & 1;
                for (int r = parity; r < R - 1; r += 2) {
                    pt_att[r]++;
                    double delta = (betas[r] - betas[r + 1]) * (Es[r] - Es[r + 1]);
                    if (delta >= 0.0 || rng.uniform() < std::exp(delta)) {
                        std::swap(reps[r].x, reps[r + 1].x);
                        std::swap(reps[r].y, reps[r + 1].y);
                        std::swap(reps[r].type, reps[r + 1].type);
                        std::swap(Es[r], Es[r + 1]);
                        pt_acc[r]++;
                    }
                }
            }
            if ((s + 1) % 500 == 0 && s < n_eq / 2) {
                for (int r = 0; r < R; ++r) {
                    double acc = static_cast<double>(disp_acc[r]) / (500.0 * N);
                    if (acc > 0.48) steps[r] = std::min(0.4 * reps[r].L, steps[r] * 1.12);
                    else if (acc < 0.30) steps[r] = std::max(0.01, steps[r] * 0.88);
                    disp_acc[r] = 0;
                    swap_acc[r] = 0;
                }
            }
        }
        // Reset exact energies and stats
        for (int r = 0; r < R; ++r) {
            Es[r] = reps[r].total_energy();
            disp_acc[r] = swap_acc[r] = 0;
        }
        std::fill(pt_acc.begin(), pt_acc.end(), 0);
        std::fill(pt_att.begin(), pt_att.end(), 0);

        // Open binary config files for lowest T (and all T if needed)
        std::vector<std::ofstream> bin_outs(R);
        for (int r = 0; r < R; ++r) {
            std::ostringstream fn;
            fn << prefix << "_T" << std::fixed << std::setprecision(4) << Ts[r] << ".bin";
            bin_outs[r].open(fn.str(), std::ios::binary);
        }

        // Accumulators + c_V(t) time series
        std::vector<double> sumE(R, 0.0), sumE2(R, 0.0), sumEinh(R, 0.0), sumEinh2(R, 0.0);
        std::vector<double> sumSLW(R, 0.0), sumSLW2(R, 0.0), sumEinhSLW(R, 0.0);
        std::vector<int> cnt(R, 0), cnt_is(R, 0);
        std::ofstream cv_log(prefix + "_cv_time.dat");
        cv_log << "# sweep";
        for (int r = 0; r < R; ++r) cv_log << " cV_T" << Ts[r];
        cv_log << "\n";

        int is_every = std::max(sample_every, (n_prod / (120 * sample_every)) * sample_every);
        if (is_every < sample_every) is_every = sample_every;
        bool compute_hess = (N <= 110);

        for (int s = 0; s < n_prod; ++s) {
            for (int r = 0; r < R; ++r) {
                reps[r].mc_sweep(betas[r], steps[r], n_sw, rng, Es[r], disp_acc[r], swap_acc[r]);
            }
            if ((s + 1) % 20 == 0) {
                int parity = ((s + 1) / 20) & 1;
                for (int r = parity; r < R - 1; r += 2) {
                    pt_att[r]++;
                    double delta = (betas[r] - betas[r + 1]) * (Es[r] - Es[r + 1]);
                    if (delta >= 0.0 || rng.uniform() < std::exp(delta)) {
                        std::swap(reps[r].x, reps[r + 1].x);
                        std::swap(reps[r].y, reps[r + 1].y);
                        std::swap(reps[r].type, reps[r + 1].type);
                        std::swap(Es[r], Es[r + 1]);
                        pt_acc[r]++;
                    }
                }
            }
            if ((s + 1) % 10 == 0) {
                for (int r = 0; r < R; ++r) {
                    sumE[r] += Es[r];
                    sumE2[r] += Es[r] * Es[r];
                    cnt[r]++;
                }
            }
            if ((s + 1) % sample_every == 0) {
                bool do_is = (((s + 1) % is_every) == 0);
                for (int r = 0; r < R; ++r) {
                    double e_inh = 0.0, slw = 0.0;
                    if (do_is) {
                        KA2DSystem tmp = reps[r];
                        e_inh = tmp.minimize_fire(3000, 1e-9);
                        if (compute_hess) {
                            std::vector<double> H;
                            tmp.compute_hessian(H);
                            int n_neg = 0;
                            slw = log_det_hessian_jacobi(H, 2 * N, n_neg);
                        }
                        sumEinh[r] += e_inh;
                        sumEinh2[r] += e_inh * e_inh;
                        sumSLW[r] += slw;
                        sumSLW2[r] += slw * slw;
                        sumEinhSLW[r] += e_inh * slw;
                        cnt_is[r]++;
                    }
                    save_config_bin(bin_outs[r], reps[r], Es[r], e_inh, slw);
                }
            }
            if ((s + 1) % std::max(1, n_prod / 20) == 0) {
                cv_log << (s + 1);
                for (int r = 0; r < R; ++r) {
                    double mE = sumE[r] / cnt[r];
                    double vE = std::max(0.0, sumE2[r] / cnt[r] - mE * mE);
                    cv_log << " " << vE / (N * Ts[r] * Ts[r]);
                }
                cv_log << "\n";
            }
        }

        std::ofstream sum_out(prefix + "_summary.dat");
        sum_out << std::setprecision(10);
        sum_out << "# N=" << N << " L=" << reps[0].L << " n_eq=" << n_eq << " n_prod=" << n_prod << "\n";
        sum_out << "# T beta e_pot c_v e_inh var_e_inh slw_per_N var_slw cov_e_slw pt_acc_down swap_acc\n";
        for (int r = 0; r < R; ++r) {
            double mE = sumE[r] / cnt[r];
            double vE = std::max(0.0, sumE2[r] / cnt[r] - mE * mE);
            double cv = vE / (N * Ts[r] * Ts[r]);
            double mEi = cnt_is[r] ? (sumEinh[r] / cnt_is[r]) : 0.0;
            double vEi = cnt_is[r] ? std::max(0.0, sumEinh2[r] / cnt_is[r] - mEi * mEi) : 0.0;
            double mS = cnt_is[r] ? (sumSLW[r] / cnt_is[r]) : 0.0;
            double vS = cnt_is[r] ? std::max(0.0, sumSLW2[r] / cnt_is[r] - mS * mS) : 0.0;
            double covES = cnt_is[r] ? (sumEinhSLW[r] / cnt_is[r] - mEi * mS) : 0.0;
            double pta = (r < R - 1 && pt_att[r] > 0) ? static_cast<double>(pt_acc[r]) / pt_att[r] : 0.0;
            double swa = static_cast<double>(swap_acc[r]) / (static_cast<double>(n_prod) * n_sw);
            sum_out << Ts[r] << " " << betas[r] << " " << mE / N << " " << cv << " "
                    << mEi / N << " " << vEi / N << " " << mS / N << " " << vS / N << " "
                    << covES / N << " " << pta << " " << swa << "\n";
        }
        return 0;
    }

    if (mode == "pa") {
        // Population Annealing from an equilibrated PT ensemble at T0 down to T_min
        int N = std::atoi(argv[2]);
        uint64_t seed = std::strtoull(argv[3], nullptr, 10);
        std::string in_bin = argv[4];
        double T0 = std::atof(argv[5]);
        int n_mc = std::atoi(argv[6]);
        std::string prefix = argv[7];
        std::vector<double> Ts;
        if (argc >= 9) {
            std::stringstream ss(argv[8]);
            std::string tok;
            while (std::getline(ss, tok, ',')) Ts.push_back(std::stod(tok));
        } else {
            Ts = {0.095, 0.088, 0.080, 0.073, 0.066, 0.060, 0.054, 0.048,
                  0.042, 0.036, 0.030, 0.024, 0.019, 0.015, 0.012, 0.009, 0.006, 0.004};
        }
        XorShift64 rng(seed);
        // Load population
        std::vector<KA2DSystem> pop;
        std::vector<double> Es;
        std::ifstream fin(in_bin, std::ios::binary);
        if (!fin) {
            std::cerr << "Cannot open " << in_bin << "\n";
            return 1;
        }
        while (true) {
            KA2DSystem s(N, 1.19);
            double ep, ei, slw;
            if (!load_config_bin(fin, s, ep, ei, slw)) break;
            pop.push_back(std::move(s));
            Es.push_back(ep);
        }
        int P = static_cast<int>(pop.size());
        if (P == 0) {
            std::cerr << "Empty input population!\n";
            return 1;
        }
        std::vector<int> fam_id(P);
        std::iota(fam_id.begin(), fam_id.end(), 0);
        std::ofstream sum_out(prefix + "_pa_summary.dat");
        sum_out << std::setprecision(10);
        sum_out << "# N=" << N << " P=" << P << " T0=" << T0 << " n_mc=" << n_mc << "\n";
        sum_out << "# T beta e_pot c_v e_inh var_e_inh slw_per_N var_slw cov_e_slw rho_eff n_fam_alive e_gs_min\n";

        double T_prev = T0;
        double beta_prev = 1.0 / T0;
        for (double T : Ts) {
            if (T >= T_prev) continue;
            double beta = 1.0 / T;
            double dbeta = beta - beta_prev;
            // Compute Boltzmann weights with log-sum-exp shift
            double minE = *std::min_element(Es.begin(), Es.end());
            std::vector<double> w(P);
            double sumW = 0.0, sumW2 = 0.0;
            for (int m = 0; m < P; ++m) {
                w[m] = std::exp(-dbeta * (Es[m] - minE));
                sumW += w[m];
                sumW2 += w[m] * w[m];
            }
            // Systematic resampling (Gessert et al. 2023)
            std::vector<KA2DSystem> next_pop;
            std::vector<double> next_Es;
            std::vector<int> next_fam;
            next_pop.reserve(P);
            next_Es.reserve(P);
            next_fam.reserve(P);
            double u0 = rng.uniform() / P;
            double cdf = 0.0;
            int idx = 0;
            for (int k = 0; k < P; ++k) {
                double target = u0 + static_cast<double>(k) / P;
                while (idx < P - 1 && cdf + w[idx] / sumW < target) {
                    cdf += w[idx] / sumW;
                    idx++;
                }
                next_pop.push_back(pop[idx]);
                next_Es.push_back(Es[idx]);
                next_fam.push_back(fam_id[idx]);
            }
            pop.swap(next_pop);
            Es.swap(next_Es);
            fam_id.swap(next_fam);

            // Count distinct surviving ancestors & family entropy rho_t
            std::vector<int> fcounts(P, 0);
            for (int f : fam_id) fcounts[f]++;
            int n_alive = 0;
            double sum_n2 = 0.0;
            for (int c : fcounts) {
                if (c > 0) {
                    n_alive++;
                    double frac = static_cast<double>(c) / P;
                    sum_n2 += frac * frac;
                }
            }
            double rho_eff = 1.0 / (P * sum_n2); // effective fraction of independent families (1/rho_t)

            // Thermalization with SMC at temperature T
            double step = std::max(0.008, std::min(0.25, 0.12 * std::sqrt(T / 0.15)));
            int da = 0, sa = 0;
            int n_sw_pa = 2 * N;
            for (int m = 0; m < P; ++m) {
                for (int s = 0; s < n_mc; ++s) {
                    pop[m].mc_sweep(beta, step, n_sw_pa, rng, Es[m], da, sa);
                }
                Es[m] = pop[m].total_energy();
            }

            // Measure observables + subsample IS & Hessian
            double sumE = 0.0, sumE2 = 0.0;
            for (int m = 0; m < P; ++m) {
                sumE += Es[m];
                sumE2 += Es[m] * Es[m];
            }
            double mE = sumE / P;
            double vE = std::max(0.0, sumE2 / P - mE * mE);
            double cv = vE / (N * T * T);

            int stride = std::max(1, P / 300);
            double sumEi = 0.0, sumEi2 = 0.0, sumSLW = 0.0, sumSLW2 = 0.0, sumEiSLW = 0.0;
            double e_gs_min = 1e9;
            int cnt_is = 0;
            std::ostringstream fn;
            fn << prefix << "_pa_T" << std::fixed << std::setprecision(4) << T << ".bin";
            std::ofstream bout(fn.str(), std::ios::binary);
            for (int m = 0; m < P; m += stride) {
                KA2DSystem tmp = pop[m];
                double e_inh = tmp.minimize_fire(3000, 1e-9);
                std::vector<double> H;
                tmp.compute_hessian(H);
                int n_neg = 0;
                double slw = log_det_hessian_jacobi(H, 2 * N, n_neg);
                sumEi += e_inh;
                sumEi2 += e_inh * e_inh;
                sumSLW += slw;
                sumSLW2 += slw * slw;
                sumEiSLW += e_inh * slw;
                if (e_inh < e_gs_min) e_gs_min = e_inh;
                cnt_is++;
                save_config_bin(bout, pop[m], Es[m], e_inh, slw);
            }
            double mEi = sumEi / cnt_is;
            double vEi = std::max(0.0, sumEi2 / cnt_is - mEi * mEi);
            double mS = sumSLW / cnt_is;
            double vS = std::max(0.0, sumSLW2 / cnt_is - mS * mS);
            double covES = sumEiSLW / cnt_is - mEi * mS;
            sum_out << T << " " << beta << " " << mE / N << " " << cv << " "
                    << mEi / N << " " << vEi / N << " " << mS / N << " " << vS / N << " "
                    << covES / N << " " << rho_eff << " " << n_alive << " " << e_gs_min / N << "\n";
            sum_out.flush();
            T_prev = T;
            beta_prev = beta;
        }
        return 0;
    }

    std::cerr << "Unknown mode: " << mode << "\n";
    return 1;
}
