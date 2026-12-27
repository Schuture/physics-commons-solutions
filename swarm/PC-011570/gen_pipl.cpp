// Fast swap-MC + FIRE quench generator for 2D and 3D polydisperse IPL glasses
// Model: Lerner (2019) / Ninarello-Berthier-Coslovich (2017) swap-optimizable PIPL
//   P(sigma) ~ sigma^-3 on [1.0, 2.22]
//   sigma_ij = 0.5*(sigma_i + sigma_j)*(1 - eps*|sigma_i - sigma_j|), eps = 0.2
//   u(x) = x^-10 + c0 + c2*x^2 + c4*x^4 for x = r/sigma_ij < x_c = 1.25 (C^2 smooth!)
//   number density rho = 0.65 (2D), 0.58 (3D).
// Writes compact binary configurations with positions, diameters, box,
// energy, pressure and pair data for the Python Hessian construction.
//
// Compile: g++ -O3 -std=c++17 gen_pipl.cpp -o gen_pipl
// Run: ./gen_pipl <dim> <N> <Tp> <n_cfg> <sweeps_eq> <sweeps_sep> <out_dir> [seed] [gtol] [max_fire]
// Create the output directory first. Independent chains ignore sweeps_sep.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <sstream>
#include <string>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

static constexpr double SIG_MIN = 1.0;
static constexpr double SIG_MAX = 2.22;
static constexpr double EPS_NA = 0.2;
static constexpr double X_CUT = 1.25;
static constexpr double X_CUT2 = X_CUT * X_CUT;

// Smooth C^2 coefficients for x^-10 + c0 + c2*x^2 + c4*x^4 vanishing with u'=u''=0 at x_c
struct PotCoeffs {
    double c0, c2, c4;
    PotCoeffs() {
        double xc = X_CUT;
        double xm10 = std::pow(xc, -10.0);
        double xm12 = std::pow(xc, -12.0);
        double xm14 = std::pow(xc, -14.0);
        // u'(xc) = -10 xc^-11 + 2 c2 xc + 4 c4 xc^3 = 0
        // u''(xc) = 110 xc^-12 + 2 c2 + 12 c4 xc^2 = 0
        // => 2 c2 + 4 c4 xc^2 = 10 xc^-12
        //    2 c2 + 12 c4 xc^2 = -110 xc^-12
        // => 8 c4 xc^2 = -120 xc^-12 => c4 = -15 xc^-14
        // => 2 c2 = 10 xc^-12 - 4*(-15) xc^-12 = 70 xc^-12 => c2 = 35 xc^-12
        // => c0 = -xc^-10 - c2 xc^2 - c4 xc^4 = -21 xc^-10
        (void)xm10; (void)xm12; (void)xm14;
        c4 = -15.0 * xm14;
        c2 = 35.0 * xm12;
        c0 = -21.0 * xm10;
    }
    inline double u(double x2) const {
        double inv2 = 1.0 / x2;
        double inv10 = inv2 * inv2 * inv2 * inv2 * inv2;
        return inv10 + c0 + x2 * (c2 + c4 * x2);
    }
    // Returns du/dx / x  (so f_vec = -(du/dr)/r * r_vec = -(du/dx / x) / sigma^2 * r_vec)
    inline void u_d1_d2(double x2, double &val, double &d1_over_x, double &d2) const {
        double inv2 = 1.0 / x2;
        double inv10 = inv2 * inv2 * inv2 * inv2 * inv2;
        double inv12 = inv10 * inv2;
        val = inv10 + c0 + x2 * (c2 + c4 * x2);
        d1_over_x = -10.0 * inv12 + 2.0 * c2 + 4.0 * c4 * x2;
        d2 = 110.0 * inv12 + 2.0 * c2 + 12.0 * c4 * x2;
    }
};

static const PotCoeffs POT;

inline double sigma_ij(double si, double sj) {
    return 0.5 * (si + sj) * (1.0 - EPS_NA * std::abs(si - sj));
}

template <int D>
struct CellList {
    int nc[D];
    int ncells;
    double L, inv_cw;
    std::vector<int> head, next;

    void init(double L_in, double r_cut_max) {
        L = L_in;
        int n = std::max(3, (int)std::floor(L / r_cut_max));
        ncells = 1;
        for (int d = 0; d < D; ++d) {
            nc[d] = n;
            ncells *= n;
        }
        inv_cw = n / L;
        head.assign(ncells, -1);
    }

    inline int cell_of(const std::array<double, D> &r) const {
        int idx = 0;
        for (int d = 0; d < D; ++d) {
            int c = (int)std::floor(r[d] * inv_cw);
            c %= nc[d];
            if (c < 0) c += nc[d];
            idx = idx * nc[d] + c;
        }
        return idx;
    }

    void build(const std::vector<std::array<double, D>> &pos) {
        int N = (int)pos.size();
        head.assign(ncells, -1);
        next.resize(N);
        for (int i = 0; i < N; ++i) {
            int c = cell_of(pos[i]);
            next[i] = head[c];
            head[c] = i;
        }
    }

    template <typename Fn>
    inline void for_neighbors(int i, const std::vector<std::array<double, D>> &pos, Fn &&fn) const {
        int ci[D];
        for (int d = 0; d < D; ++d) {
            int c = (int)std::floor(pos[i][d] * inv_cw);
            c %= nc[d];
            if (c < 0) c += nc[d];
            ci[d] = c;
        }
        if constexpr (D == 2) {
            for (int dx = -1; dx <= 1; ++dx) {
                int cx = (ci[0] + dx + nc[0]) % nc[0];
                for (int dy = -1; dy <= 1; ++dy) {
                    int cy = (ci[1] + dy + nc[1]) % nc[1];
                    int c = cx * nc[1] + cy;
                    for (int j = head[c]; j != -1; j = next[j]) {
                        if (j != i) fn(j);
                    }
                }
            }
        } else {
            for (int dx = -1; dx <= 1; ++dx) {
                int cx = (ci[0] + dx + nc[0]) % nc[0];
                for (int dy = -1; dy <= 1; ++dy) {
                    int cy = (ci[1] + dy + nc[1]) % nc[1];
                    for (int dz = -1; dz <= 1; ++dz) {
                        int cz = (ci[2] + dz + nc[2]) % nc[2];
                        int c = (cx * nc[1] + cy) * nc[2] + cz;
                        for (int j = head[c]; j != -1; j = next[j]) {
                            if (j != i) fn(j);
                        }
                    }
                }
            }
        }
    }

    void move_particle(int i, int old_c, int new_c) {
        if (old_c == new_c) return;
        // remove from old_c
        int cur = head[old_c], prev = -1;
        while (cur != i && cur != -1) { prev = cur; cur = next[cur]; }
        if (cur == i) {
            if (prev == -1) head[old_c] = next[i];
            else next[prev] = next[i];
        }
        next[i] = head[new_c];
        head[new_c] = i;
    }
};

template <int D>
struct System {
    int N;
    double L, halfL, rho;
    std::vector<std::array<double, D>> pos;
    std::vector<double> sig;
    CellList<D> cl;
    double r_cut_max;

    inline double wrap(double x) const {
        x -= L * std::floor(x / L);
        if (x >= L) x -= L;
        if (x < 0.0) x += L;
        return x;
    }
    inline double mic(double d) const {
        if (d > halfL) d -= L;
        else if (d < -halfL) d += L;
        return d;
    }

    void init_random(int N_in, double rho_in, std::mt19937_64 &rng) {
        N = N_in;
        rho = rho_in;
        L = std::pow((double)N / rho, 1.0 / D);
        halfL = 0.5 * L;
        r_cut_max = X_CUT * SIG_MAX * 1.001;
        pos.resize(N);
        sig.resize(N);
        std::uniform_real_distribution<double> U(0.0, 1.0);
        // Sample P(sigma) ~ sigma^-3 on [SIG_MIN, SIG_MAX]
        // CDF(s) = (s_m^-2 - s^-2) / (s_m^-2 - s_M^-2)
        double a = 1.0 / (SIG_MIN * SIG_MIN);
        double b = 1.0 / (SIG_MAX * SIG_MAX);
        for (int i = 0; i < N; ++i) {
            double u = U(rng);
            sig[i] = 1.0 / std::sqrt(a - u * (a - b));
            for (int d = 0; d < D; ++d) pos[i][d] = L * U(rng);
        }
        cl.init(L, r_cut_max);
        cl.build(pos);
    }

    double particle_energy(int i, const std::array<double, D> &ri, double si) const {
        double e = 0.0;
        // Look up neighbors using cell of ri
        int ci[D];
        for (int d = 0; d < D; ++d) {
            int c = (int)std::floor(ri[d] * cl.inv_cw) % cl.nc[d];
            if (c < 0) c += cl.nc[d];
            ci[d] = c;
        }
        auto accum = [&](int j) {
            if (j == i) return;
            double sij = sigma_ij(si, sig[j]);
            double r2 = 0.0;
            for (int d = 0; d < D; ++d) {
                double dx = mic(ri[d] - pos[j][d]);
                r2 += dx * dx;
            }
            double x2 = r2 / (sij * sij);
            if (x2 < X_CUT2) {
                if (x2 < 1e-6) { e += 1e30; return; }
                e += POT.u(x2);
            }
        };
        if constexpr (D == 2) {
            for (int dx = -1; dx <= 1; ++dx) {
                int cx = (ci[0] + dx + cl.nc[0]) % cl.nc[0];
                for (int dy = -1; dy <= 1; ++dy) {
                    int cy = (ci[1] + dy + cl.nc[1]) % cl.nc[1];
                    for (int j = cl.head[cx * cl.nc[1] + cy]; j != -1; j = cl.next[j]) accum(j);
                }
            }
        } else {
            for (int dx = -1; dx <= 1; ++dx) {
                int cx = (ci[0] + dx + cl.nc[0]) % cl.nc[0];
                for (int dy = -1; dy <= 1; ++dy) {
                    int cy = (ci[1] + dy + cl.nc[1]) % cl.nc[1];
                    for (int dz = -1; dz <= 1; ++dz) {
                        int cz = (ci[2] + dz + cl.nc[2]) % cl.nc[2];
                        for (int j = cl.head[(cx * cl.nc[1] + cy) * cl.nc[2] + cz]; j != -1; j = cl.next[j]) accum(j);
                    }
                }
            }
        }
        return e;
    }

    // Total energy, forces (negative gradient), and virial pressure
    double compute_ef(std::vector<std::array<double, D>> &force, double &pressure) {
        for (int i = 0; i < N; ++i) force[i].fill(0.0);
        double U = 0.0;
        double vir = 0.0;
        for (int i = 0; i < N; ++i) {
            double si = sig[i];
            cl.for_neighbors(i, pos, [&](int j) {
                if (j <= i) return;
                double sij = sigma_ij(si, sig[j]);
                double inv_s2 = 1.0 / (sij * sij);
                double dr[D];
                double r2 = 0.0;
                for (int d = 0; d < D; ++d) {
                    dr[d] = mic(pos[i][d] - pos[j][d]);
                    r2 += dr[d] * dr[d];
                }
                double x2 = r2 * inv_s2;
                if (x2 < X_CUT2) {
                    double val, d1ox, d2;
                    POT.u_d1_d2(x2, val, d1ox, d2);
                    U += val;
                    double f_coeff = -d1ox * inv_s2; // f_i = f_coeff * (r_i - r_j)
                    for (int d = 0; d < D; ++d) {
                        double fd = f_coeff * dr[d];
                        force[i][d] += fd;
                        force[j][d] -= fd;
                    }
                    vir += f_coeff * r2;
                }
            });
        }
        double vol = std::pow(L, (double)D);
        pressure = vir / ((double)D * vol);
        return U;
    }

    double total_energy() {
        double U = 0.0;
        for (int i = 0; i < N; ++i) {
            double si = sig[i];
            cl.for_neighbors(i, pos, [&](int j) {
                if (j <= i) return;
                double sij = sigma_ij(si, sig[j]);
                double r2 = 0.0;
                for (int d = 0; d < D; ++d) {
                    double dx = mic(pos[i][d] - pos[j][d]);
                    r2 += dx * dx;
                }
                double x2 = r2 / (sij * sij);
                if (x2 < X_CUT2) U += POT.u(x2);
            });
        }
        return U;
    }

    void soft_relax_initial(std::mt19937_64 &rng) {
        // Brief high-T Monte Carlo relaxation to remove overlaps before swap MC
        std::uniform_real_distribution<double> U01(0.0, 1.0);
        std::uniform_real_distribution<double> Udisp(-0.08, 0.08);
        std::uniform_int_distribution<int> Uidx(0, N - 1);
        for (int step = 0; step < 300 * N; ++step) {
            int i = Uidx(rng);
            std::array<double, D> rold = pos[i], rnew;
            double eold = particle_energy(i, rold, sig[i]);
            for (int d = 0; d < D; ++d) rnew[d] = wrap(rold[d] + Udisp(rng));
            double enew = particle_energy(i, rnew, sig[i]);
            double de = enew - eold;
            if (de <= 0.0 || U01(rng) < std::exp(-de / 5.0)) {
                int oc = cl.cell_of(rold), nc = cl.cell_of(rnew);
                pos[i] = rnew;
                cl.move_particle(i, oc, nc);
            }
        }
    }

    // Swap MC sweep: N trial moves, 80% translation + 20% diameter swap
    void swap_mc_sweeps(int n_sweeps, double beta, double &step_disp, std::mt19937_64 &rng,
                        double &acc_tr_out, double &acc_sw_out) {
        std::uniform_real_distribution<double> U01(0.0, 1.0);
        std::uniform_int_distribution<int> Uidx(0, N - 1);
        long long n_tr = 0, a_tr = 0, n_sw = 0, a_sw = 0;
        for (int sw = 0; sw < n_sweeps; ++sw) {
            for (int k = 0; k < N; ++k) {
                if (U01(rng) < 0.20) {
                    // Swap diameters of i and j
                    int i = Uidx(rng), j = Uidx(rng);
                    if (i == j) continue;
                    if (std::abs(sig[i] - sig[j]) > 0.35) { n_sw++; continue; }
                    // Exact energy diff: temporarily swap sig[i], sig[j] so the i-j cross term uses sigma(sig[j], sig[i])!
                    double eold = particle_energy(i, pos[i], sig[i]) + particle_energy(j, pos[j], sig[j]);
                    std::swap(sig[i], sig[j]);
                    double enew = particle_energy(i, pos[i], sig[i]) + particle_energy(j, pos[j], sig[j]);
                    double de = enew - eold;
                    n_sw++;
                    if (de <= 0.0 || (de * beta < 60.0 && U01(rng) < std::exp(-beta * de))) {
                        a_sw++;
                    } else {
                        std::swap(sig[i], sig[j]); // revert
                    }
                } else {
                    int i = Uidx(rng);
                    std::array<double, D> rold = pos[i], rnew;
                    for (int d = 0; d < D; ++d) rnew[d] = wrap(rold[d] + step_disp * (2.0 * U01(rng) - 1.0));
                    double eold = particle_energy(i, rold, sig[i]);
                    double enew = particle_energy(i, rnew, sig[i]);
                    double de = enew - eold;
                    n_tr++;
                    if (de <= 0.0 || (de * beta < 60.0 && U01(rng) < std::exp(-beta * de))) {
                        int oc = cl.cell_of(rold), nc = cl.cell_of(rnew);
                        pos[i] = rnew;
                        cl.move_particle(i, oc, nc);
                        a_tr++;
                    }
                }
            }
            if (sw < n_sweeps / 2 && (sw + 1) % 20 == 0 && n_tr > 0) {
                double rate = (double)a_tr / (double)n_tr;
                if (rate > 0.50) step_disp = std::min(0.45, step_disp * 1.12);
                else if (rate < 0.35) step_disp = std::max(0.01, step_disp * 0.89);
                n_tr = a_tr = 0;
            }
        }
        acc_tr_out = (n_tr > 0) ? (double)a_tr / n_tr : 0.0;
        acc_sw_out = (n_sw > 0) ? (double)a_sw / n_sw : 0.0;
    }

    // Fast FIRE + adaptive cell-list quench to |grad U| / sqrt(D*N) < gtol
    double quench_fire(double gtol, int max_steps, double &grms_out, double &pressure_out, int &iters_out) {
        std::vector<std::array<double, D>> vel(N), force(N);
        for (int i = 0; i < N; ++i) vel[i].fill(0.0);
        cl.build(pos);
        double U = compute_ef(force, pressure_out);

        double dt = 0.008;
        const double dt_max = 0.08, dt_min = 1e-5;
        const double f_inc = 1.1, f_dec = 0.5, f_alpha = 0.99;
        double alpha = 0.1;
        int n_pos = 0;
        const double inv_sqrt_dN = 1.0 / std::sqrt((double)(D * N));
        const double max_step = 0.08;

        for (int it = 1; it <= max_steps; ++it) {
            double f2 = 0.0, v2 = 0.0, P = 0.0;
            for (int i = 0; i < N; ++i) {
                for (int d = 0; d < D; ++d) {
                    f2 += force[i][d] * force[i][d];
                    v2 += vel[i][d] * vel[i][d];
                    P += force[i][d] * vel[i][d];
                }
            }
            double grms = std::sqrt(f2) * inv_sqrt_dN;
            grms_out = grms;
            iters_out = it;
            if (grms < gtol) return U;

            double scale = (f2 > 1e-300) ? alpha * std::sqrt(v2 / f2) : 0.0;
            for (int i = 0; i < N; ++i)
                for (int d = 0; d < D; ++d)
                    vel[i][d] = (1.0 - alpha) * vel[i][d] + scale * force[i][d];

            if (P > 0.0) {
                n_pos++;
                if (n_pos > 5) {
                    dt = std::min(dt * f_inc, dt_max);
                    alpha *= f_alpha;
                }
            } else {
                n_pos = 0;
                dt = std::max(dt * f_dec, dt_min);
                alpha = 0.1;
                for (int i = 0; i < N; ++i) vel[i].fill(0.0);
            }

            // Semi-implicit Euler step with step cap
            double max_dr = 0.0;
            for (int i = 0; i < N; ++i) {
                for (int d = 0; d < D; ++d) {
                    vel[i][d] += dt * force[i][d];
                    double dr = dt * vel[i][d];
                    if (std::abs(dr) > max_dr) max_dr = std::abs(dr);
                }
            }
            double clamp = (max_dr > max_step) ? (max_step / max_dr) : 1.0;
            for (int i = 0; i < N; ++i) {
                for (int d = 0; d < D; ++d) {
                    pos[i][d] = wrap(pos[i][d] + clamp * dt * vel[i][d]);
                }
            }
            if (it % 5 == 0 || max_dr > 0.02) cl.build(pos);
            U = compute_ef(force, pressure_out);
        }
        return U;
    }

    // Write compact binary file:
    // header: int32 D, int32 N, int32 Nb, double L, double U, double pressure, double grms,
    //         double mu_aff, double lam_aff
    // arrays: pos[N*D], sig[N], pair_i[Nb], pair_j[Nb], kappa[Nb], t_stress[Nb]
    //         (where kappa = phi''(r), t_stress = -phi'(r)/r so Hessian & S are exact in Python!)
    void save_binary(const std::string &path, double U, double pressure, double grms) {
        cl.build(pos);
        std::vector<int32_t> pi, pj;
        std::vector<double> kap, tstr;
        double mu_aff = 0.0, K_aff = 0.0;
        double vol = std::pow(L, (double)D);
        for (int i = 0; i < N; ++i) {
            double si = sig[i];
            cl.for_neighbors(i, pos, [&](int j) {
                if (j <= i) return;
                double sij = sigma_ij(si, sig[j]);
                double inv_s2 = 1.0 / (sij * sij);
                double dr[D];
                double r2 = 0.0;
                for (int d = 0; d < D; ++d) {
                    dr[d] = mic(pos[j][d] - pos[i][d]);
                    r2 += dr[d] * dr[d];
                }
                double x2 = r2 * inv_s2;
                if (x2 < X_CUT2) {
                    double val, d1ox, d2;
                    POT.u_d1_d2(x2, val, d1ox, d2);
                    double k_ij = d2 * inv_s2;          // u''(r)
                    double t_ij = -d1ox * inv_s2;       // -u'(r)/r (>0 for repulsive!)
                    pi.push_back(i);
                    pj.push_back(j);
                    kap.push_back(k_ij);
                    tstr.push_back(t_ij);
                    // Born affine shear modulus (2D: xyxy; 3D: xyxy)
                    double r_inv2 = 1.0 / r2;
                    double ex = dr[0] * std::sqrt(r_inv2);
                    double ey = dr[1] * std::sqrt(r_inv2);
                    mu_aff += r2 * (k_ij + t_ij) * ex * ex * ey * ey;
                    K_aff += r2 * (k_ij + (D - 1) * t_ij) / ((double)D * D);
                }
            });
        }
        mu_aff /= vol;
        K_aff /= vol;
        int32_t Di = D, Ni = N, Nbi = (int32_t)pi.size();
        std::ofstream out(path, std::ios::binary);
        out.write((char *)&Di, sizeof(int32_t));
        out.write((char *)&Ni, sizeof(int32_t));
        out.write((char *)&Nbi, sizeof(int32_t));
        out.write((char *)&L, sizeof(double));
        out.write((char *)&U, sizeof(double));
        out.write((char *)&pressure, sizeof(double));
        out.write((char *)&grms, sizeof(double));
        out.write((char *)&mu_aff, sizeof(double));
        out.write((char *)&K_aff, sizeof(double));
        out.write((char *)pos.data(), sizeof(double) * N * D);
        out.write((char *)sig.data(), sizeof(double) * N);
        out.write((char *)pi.data(), sizeof(int32_t) * Nbi);
        out.write((char *)pj.data(), sizeof(int32_t) * Nbi);
        out.write((char *)kap.data(), sizeof(double) * Nbi);
        out.write((char *)tstr.data(), sizeof(double) * Nbi);
        out.close();
    }
};

template <int D>
void run_ensemble(int N, double rho, double Tp, int n_cfg, int sweeps_eq, int sweeps_sep,
                  const std::string &out_dir, uint64_t seed_base, double gtol, int max_fire) {
    double beta = 1.0 / Tp;
    std::vector<double> u_list(n_cfg), p_list(n_cfg), g_list(n_cfg);
    std::vector<int> it_list(n_cfg);
    std::vector<double> ueq_list(n_cfg), acctr(n_cfg), accsw(n_cfg);

    // Run independent chains in parallel (each config gets its own independent equilibration!)
    #pragma omp parallel for schedule(dynamic)
    for (int c = 0; c < n_cfg; ++c) {
        std::mt19937_64 rng(seed_base + 1000003ULL * (uint64_t)(c + 1));
        System<D> sys;
        sys.init_random(N, rho, rng);
        sys.soft_relax_initial(rng);
        double step_disp = (D == 2) ? 0.16 : 0.14;
        double atr = 0.0, asw = 0.0;
        sys.swap_mc_sweeps(sweeps_eq, beta, step_disp, rng, atr, asw);
        ueq_list[c] = sys.total_energy() / N;
        acctr[c] = atr;
        accsw[c] = asw;
        double grms = 1.0, press = 0.0;
        int iters = 0;
        double U = sys.quench_fire(gtol, max_fire, grms, press, iters);
        u_list[c] = U / N;
        p_list[c] = press;
        g_list[c] = grms;
        it_list[c] = iters;
        std::ostringstream oss;
        oss << out_dir << "/cfg_" << std::setw(3) << std::setfill('0') << c << ".bin";
        sys.save_binary(oss.str(), U, press, grms);
    }

    double ueq_m = 0, u_m = 0, p_m = 0, g_max = 0, atr_m = 0, asw_m = 0;
    int it_max = 0;
    for (int c = 0; c < n_cfg; ++c) {
        ueq_m += ueq_list[c] / n_cfg;
        u_m += u_list[c] / n_cfg;
        p_m += p_list[c] / n_cfg;
        atr_m += acctr[c] / n_cfg;
        asw_m += accsw[c] / n_cfg;
        if (g_list[c] > g_max) g_max = g_list[c];
        if (it_list[c] > it_max) it_max = it_list[c];
    }
    std::cout << "DONE d=" << D << " N=" << N << " rho=" << rho << " Tp=" << Tp
              << " n_cfg=" << n_cfg << " sweeps=" << sweeps_eq
              << " | e_eq=" << std::fixed << std::setprecision(4) << ueq_m
              << " e_IS=" << u_m << " P_IS=" << p_m
              << " acc_tr=" << atr_m << " acc_sw=" << asw_m
              << " gmax=" << std::scientific << std::setprecision(2) << g_max
              << " itmax=" << it_max << std::endl;
    (void)sweeps_sep;
}

int main(int argc, char **argv) {
    if (argc < 8) {
        std::cerr << "Usage: gen_pipl <dim> <N> <Tp> <n_cfg> <sweeps_eq> <sweeps_sep> <out_dir> [seed] [gtol] [max_fire]\n";
        return 1;
    }
    int dim = std::stoi(argv[1]);
    int N = std::stoi(argv[2]);
    double Tp = std::stod(argv[3]);
    int n_cfg = std::stoi(argv[4]);
    int sweeps_eq = std::stoi(argv[5]);
    int sweeps_sep = std::stoi(argv[6]);
    std::string out_dir = argv[7];
    uint64_t seed = (argc > 8) ? std::stoull(argv[8]) : 42ULL;
    double gtol = (argc > 9) ? std::stod(argv[9]) : 1e-12;
    int max_fire = (argc > 10) ? std::stoi(argv[10]) : 60000;

    if (dim == 2) run_ensemble<2>(N, 0.65, Tp, n_cfg, sweeps_eq, sweeps_sep, out_dir, seed, gtol, max_fire);
    else if (dim == 3) run_ensemble<3>(N, 0.58, Tp, n_cfg, sweeps_eq, sweeps_sep, out_dir, seed, gtol, max_fire);
    else { std::cerr << "dim must be 2 or 3\n"; return 1; }
    return 0;
}
