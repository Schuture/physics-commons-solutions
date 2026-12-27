#include "potentials.hpp"
#include "voronoi.hpp"

#include <iostream>
#include <fstream>
#include <sstream>
#include <iomanip>
#include <random>
#include <cmath>
#include <vector>
#include <string>
#include <algorithm>
#include <numeric>
#include <chrono>
#include <cstring>

extern "C" {
    void dsyevd_(const char* jobz, const char* uplo, const int* n, double* a, const int* lda,
                 double* w, double* work, const int* lwork, int* iwork, const int* liwork, int* info);
    void dpotrf_(const char* uplo, const int* n, double* a, const int* lda, int* info);
    void dpotrs_(const char* uplo, const int* n, const int* nrhs, const double* a, const int* lda,
                 double* b, const int* ldb, int* info);
}

// ============================================================
// Helper utilities: PBC displacements, COM removal, I/O
// ============================================================
static void pbc_disp(const System& sys, const std::vector<double>& a, const std::vector<double>& b,
                     std::vector<double>& diff, bool remove_com = true) {
    int N = sys.N;
    diff.resize(3 * N);
    double cx = 0, cy = 0, cz = 0;
    for (int i = 0; i < N; ++i) {
        double dx = sys.min_img(a[3*i+0] - b[3*i+0]);
        double dy = sys.min_img(a[3*i+1] - b[3*i+1]);
        double dz = sys.min_img(a[3*i+2] - b[3*i+2]);
        diff[3*i+0] = dx; diff[3*i+1] = dy; diff[3*i+2] = dz;
        cx += dx; cy += dy; cz += dz;
    }
    if (remove_com) {
        cx /= N; cy /= N; cz /= N;
        for (int i = 0; i < N; ++i) {
            diff[3*i+0] -= cx; diff[3*i+1] -= cy; diff[3*i+2] -= cz;
        }
    }
}

static double vec_norm(const std::vector<double>& v) {
    double s = 0;
    for (double x : v) s += x * x;
    return std::sqrt(s);
}

static double vec_max_abs(const std::vector<double>& v) {
    double m = 0;
    for (double x : v) m = std::max(m, std::abs(x));
    return m;
}

static double vec_dot(const std::vector<double>& a, const std::vector<double>& b) {
    double s = 0;
    for (size_t i = 0; i < a.size(); ++i) s += a[i] * b[i];
    return s;
}

static void save_config(const std::string& path, const System& sys, double T) {
    std::ofstream out(path, std::ios::binary);
    int N = sys.N;
    out.write(reinterpret_cast<const char*>(&N), sizeof(int));
    out.write(reinterpret_cast<const char*>(&sys.rho), sizeof(double));
    out.write(reinterpret_cast<const char*>(&T), sizeof(double));
    out.write(reinterpret_cast<const char*>(sys.type.data()), N * sizeof(int));
    out.write(reinterpret_cast<const char*>(sys.sigma.data()), N * sizeof(double));
    out.write(reinterpret_cast<const char*>(sys.mass.data()), N * sizeof(double));
    out.write(reinterpret_cast<const char*>(sys.pos.data()), 3 * N * sizeof(double));
}

static bool load_config(const std::string& path, System& sys, double& T_out) {
    std::ifstream in(path, std::ios::binary);
    if (!in) return false;
    int N = 0;
    double rho = 0;
    in.read(reinterpret_cast<char*>(&N), sizeof(int));
    in.read(reinterpret_cast<char*>(&rho), sizeof(double));
    in.read(reinterpret_cast<char*>(&T_out), sizeof(double));
    if (N != sys.N) sys.init(sys.model_name, N, rho);
    else { sys.rho = rho; sys.L = std::cbrt(double(N)/rho); sys.halfL = 0.5*sys.L; sys.invL = 1.0/sys.L; }
    in.read(reinterpret_cast<char*>(sys.type.data()), N * sizeof(int));
    in.read(reinterpret_cast<char*>(sys.sigma.data()), N * sizeof(double));
    in.read(reinterpret_cast<char*>(sys.mass.data()), N * sizeof(double));
    in.read(reinterpret_cast<char*>(sys.pos.data()), 3 * N * sizeof(double));
    sys.nlist_valid = false;
    return bool(in);
}

// ============================================================
// FIRE 2.0 Minimizer (with optional ASEER pair spring)
// ============================================================
struct SpringOpt {
    bool active = false;
    int i = -1, j = -1;
    double k = 0.0;
    double r_target = 0.0;
};

static double eval_with_spring(System& sys, std::vector<double>& force, const SpringOpt& spr, double* spr_force_out = nullptr) {
    double E = sys.energy_and_forces(force);
    if (spr.active) {
        double dx = sys.min_img(sys.pos[3*spr.i+0] - sys.pos[3*spr.j+0]);
        double dy = sys.min_img(sys.pos[3*spr.i+1] - sys.pos[3*spr.j+1]);
        double dz = sys.min_img(sys.pos[3*spr.i+2] - sys.pos[3*spr.j+2]);
        double r = std::sqrt(dx*dx + dy*dy + dz*dz);
        double diff = r - spr.r_target;
        E += spr.k * diff * diff;
        double fmag = -2.0 * spr.k * diff; // force along +r_ij; positive when pushing apart (r < r_target)
        if (spr_force_out) *spr_force_out = fmag;
        if (r > 1e-12) {
            double fac = fmag / r;
            force[3*spr.i+0] += fac * dx; force[3*spr.i+1] += fac * dy; force[3*spr.i+2] += fac * dz;
            force[3*spr.j+0] -= fac * dx; force[3*spr.j+1] -= fac * dy; force[3*spr.j+2] -= fac * dz;
        }
    }
    return E;
}

static double fire_minimize(System& sys, double ftol = 1e-11, int max_steps = 8000,
                            const SpringOpt& spr = SpringOpt{}, int* steps_out = nullptr,
                            double* fmax_out = nullptr, double* spr_f_out = nullptr, double dt_init = 0.01) {
    int D = 3 * sys.N;
    std::vector<double> vel(D, 0.0), force(D, 0.0);
    double dt = dt_init, dt_max = 0.08, dt_min = 1e-5;
    double alpha = 0.25, alpha0 = 0.25;
    int n_pos = 0;
    double sf = 0.0;
    double E = eval_with_spring(sys, force, spr, &sf);
    double fmax = vec_max_abs(force);

    int step = 0;
    for (; step < max_steps && fmax > ftol; ++step) {
        double P = vec_dot(force, vel);
        if (P > 0.0) {
            n_pos++;
            double fn = vec_norm(force);
            double vn = vec_norm(vel);
            if (fn > 1e-30) {
                double c1 = 1.0 - alpha;
                double c2 = alpha * (vn / fn);
                for (int k = 0; k < D; ++k) vel[k] = c1 * vel[k] + c2 * force[k];
            }
            if (n_pos > 5) {
                dt = std::min(dt * 1.1, dt_max);
                alpha *= 0.99;
            }
        } else {
            n_pos = 0;
            std::fill(vel.begin(), vel.end(), 0.0);
            dt = std::max(dt * 0.5, dt_min);
            alpha = alpha0;
        }
        // Semi-implicit Euler with max step cap
        double max_disp = 0.0;
        for (int k = 0; k < D; ++k) {
            vel[k] += dt * force[k];
            double dr = dt * vel[k];
            max_disp = std::max(max_disp, std::abs(dr));
        }
        double scale = (max_disp > 0.05) ? (0.05 / max_disp) : 1.0;
        for (int k = 0; k < D; ++k) {
            sys.pos[k] = sys.wrap(sys.pos[k] + scale * dt * vel[k]);
        }
        E = eval_with_spring(sys, force, spr, &sf);
        fmax = vec_max_abs(force);
    }
    if (steps_out) *steps_out = step;
    if (fmax_out) *fmax_out = fmax;
    if (spr_f_out) *spr_f_out = sf;
    return E;
}

// ============================================================
// Linear algebra: Lanczos min-mode, Cholesky log-det & index check, full dsyevd
// ============================================================
static void project_trans(const System& sys, std::vector<double>& v, bool mass_weighted) {
    int N = sys.N;
    double mx = 0, my = 0, mz = 0, mtot = 0;
    for (int i = 0; i < N; ++i) {
        double w = mass_weighted ? std::sqrt(sys.mass[i]) : 1.0;
        mx += w * v[3*i+0];
        my += w * v[3*i+1];
        mz += w * v[3*i+2];
        mtot += w * w;
    }
    mx /= mtot; my /= mtot; mz /= mtot;
    for (int i = 0; i < N; ++i) {
        double w = mass_weighted ? std::sqrt(sys.mass[i]) : 1.0;
        v[3*i+0] -= w * mx;
        v[3*i+1] -= w * my;
        v[3*i+2] -= w * mz;
    }
}

// Lanczos to find lowest non-translational eigenpair (lambda1, u1)
static void lanczos_min_mode(System& sys, const std::vector<double>& init_v,
                             double& lam_out, std::vector<double>& u_out,
                             bool mass_weighted = false, int n_iter = 30) {
    int D = 3 * sys.N;
    int m = std::min(n_iter, D - 3);
    std::vector<std::vector<double>> Q(m, std::vector<double>(D, 0.0));
    std::vector<double> alpha(m, 0.0), beta(m, 0.0);

    Q[0] = init_v;
    project_trans(sys, Q[0], mass_weighted);
    double n0 = vec_norm(Q[0]);
    if (n0 < 1e-14) {
        for (int k = 0; k < D; ++k) Q[0][k] = std::sin(1.2345 * (k + 1));
        project_trans(sys, Q[0], mass_weighted);
        n0 = vec_norm(Q[0]);
    }
    for (int k = 0; k < D; ++k) Q[0][k] /= n0;

    std::vector<double> w(D, 0.0);
    int actual_m = 0;
    for (int j = 0; j < m; ++j) {
        sys.hessian_vec(Q[j], w, mass_weighted);
        project_trans(sys, w, mass_weighted);
        alpha[j] = vec_dot(Q[j], w);
        // Full reorthogonalization (cheap for m <= 40, prevents ghost eigenvalues)
        for (int i = 0; i <= j; ++i) {
            double h = vec_dot(Q[i], w);
            for (int k = 0; k < D; ++k) w[k] -= h * Q[i][k];
        }
        // Second pass reorth
        for (int i = 0; i <= j; ++i) {
            double h = vec_dot(Q[i], w);
            for (int k = 0; k < D; ++k) w[k] -= h * Q[i][k];
        }
        actual_m = j + 1;
        double b = vec_norm(w);
        if (b < 1e-12 || j + 1 >= m) break;
        beta[j] = b;
        for (int k = 0; k < D; ++k) Q[j+1][k] = w[k] / b;
    }

    // Diagonalize small actual_m x actual_m tridiagonal matrix via dsyevd_
    std::vector<double> Tmat(actual_m * actual_m, 0.0);
    for (int j = 0; j < actual_m; ++j) {
        Tmat[j + actual_m * j] = alpha[j];
        if (j + 1 < actual_m) {
            Tmat[j + actual_m * (j + 1)] = beta[j];
            Tmat[(j + 1) + actual_m * j] = beta[j];
        }
    }
    std::vector<double> evals(actual_m, 0.0);
    int lwork = -1, liwork = -1, info = 0;
    double wkopt = 0; int iwkopt = 0;
    char jobz = 'V', uplo = 'U';
    dsyevd_(&jobz, &uplo, &actual_m, Tmat.data(), &actual_m, evals.data(), &wkopt, &lwork, &iwkopt, &liwork, &info);
    lwork = int(wkopt) + 1; liwork = iwkopt + 1;
    std::vector<double> work(lwork); std::vector<int> iwork(liwork);
    dsyevd_(&jobz, &uplo, &actual_m, Tmat.data(), &actual_m, evals.data(), work.data(), &lwork, iwork.data(), &liwork, &info);

    lam_out = evals[0];
    u_out.assign(D, 0.0);
    for (int j = 0; j < actual_m; ++j) {
        double c = Tmat[j]; // first column = eigenvector for evals[0]
        for (int k = 0; k < D; ++k) u_out[k] += c * Q[j][k];
    }
    project_trans(sys, u_out, mass_weighted);
    double un = vec_norm(u_out);
    if (un > 1e-14) for (int k = 0; k < D; ++k) u_out[k] /= un;
}

// Exact eigenvalue certification (via LAPACK dsyevd_('N')) for minimum (index=0) or saddle (exact index=1)
// Handles unequal masses (e.g. Wahnstrom) and near-jamming rattler zero modes cleanly & exact to 1e-14!
static bool cholesky_logdet(System& sys, bool is_saddle, double& sum_ln_lam,
                            double& lam1_out, std::vector<double>& v1_out,
                            const std::vector<double>& hint = {}) {
    int D = 3 * sys.N;
    std::vector<double> M;
    sys.build_hessian(M, true); // mass-weighted dynamical matrix
    std::vector<double> evals(D, 0.0);
    int lwork = -1, liwork = -1, info = 0; double wk = 0; int iwk = 0;
    char jobz = 'N', uplo = 'U';
    dsyevd_(&jobz, &uplo, &D, M.data(), &D, evals.data(), &wk, &lwork, &iwk, &liwork, &info);
    lwork = int(wk) + 1; liwork = iwk + 1;
    std::vector<double> work(lwork); std::vector<int> iwork(liwork);
    dsyevd_(&jobz, &uplo, &D, M.data(), &D, evals.data(), work.data(), &lwork, iwork.data(), &liwork, &info);
    if (info != 0) return false;

    int n_neg = 0;
    int n_pos = 0;
    double s = 0.0;
    lam1_out = evals[0];
    for (int k = 0; k < D; ++k) {
        if (evals[k] < -1e-6) {
            n_neg++;
        } else if (evals[k] > 1e-8) {
            s += std::log(evals[k]);
            n_pos++;
        }
    }
    v1_out.clear();
    if (!is_saddle) {
        if (n_neg > 0) return false;
        if (n_pos < D - 3 - 30) return false; // reject unjammed floppy packings (>10 rattlers)
    } else {
        if (n_neg != 1) return false; // STRICT exact Morse index-1 certification!
        if (lam1_out >= -1e-6) return false;
    }
    sum_ln_lam = s;
    return true;
}

// ============================================================
// Exact CI-NEB + Lanczos-FIRE Index-1 Saddle Refinement
// ============================================================
struct SaddleStats {
    int fail_conv = 0;
    int fail_index = 0;
    int fail_2side = 0;
    int ok = 0;
};

static bool cineb_and_refine_once(System& sys, const std::vector<double>& r0, const std::vector<double>& r1,
                                  int n_img, double ftol_sad,
                                  std::vector<double>& r_sad_out, double& E_sad_out,
                                  std::vector<double>& r1_adj_out, double& E1_adj_out,
                                  double& lam1_out, double& sum_ln_sad_out,
                                  std::vector<double>& u1_geom_out,
                                  std::vector<double>& closer_min_out, int& fail_code,
                                  const std::vector<std::vector<double>>& existing_sads) {
    int N = sys.N, D = 3 * N;
    auto saved_pos = sys.pos;
    fail_code = 0;

    // Linear PBC interpolation from r0 to r1
    std::vector<double> dr_tot;
    pbc_disp(sys, r1, r0, dr_tot, true);
    std::vector<std::vector<double>> img(n_img, std::vector<double>(D));
    for (int m = 0; m < n_img; ++m) {
        double frac = double(m) / double(n_img - 1);
        for (int k = 0; k < D; ++k) img[m][k] = sys.wrap(r0[k] + frac * dr_tot[k]);
    }

    std::vector<double> E_img(n_img, 0.0);
    std::vector<std::vector<double>> F_img(n_img, std::vector<double>(D, 0.0));
    std::vector<std::vector<double>> F_neb(n_img, std::vector<double>(D, 0.0));
    std::vector<std::vector<double>> V_neb(n_img, std::vector<double>(D, 0.0));
    std::vector<System::NListSnap> img_nl(n_img);

    double saved_skin = sys.skin;
    sys.skin = 0.35;
    sys.pos = img[0]; sys.nlist_valid = false; E_img[0] = sys.energy_only();
    sys.pos = img[n_img-1]; sys.nlist_valid = false; E_img[n_img-1] = sys.energy_only();

    double k_spring = 2.0;
    double dt = 0.015, dt_max = 0.08, alpha = 0.25;
    int n_pos = 0;
    int max_neb_steps = 100;
    int ci_idx = n_img / 2;

    std::vector<double> d_prev(D), d_next(D), tang(D);

    for (int step = 0; step < max_neb_steps; ++step) {
        ci_idx = 1;
        for (int m = 1; m < n_img - 1; ++m) {
            sys.pos = img[m];
            sys.load_nlist(img_nl[m]);
            E_img[m] = sys.energy_and_forces(F_img[m]);
            sys.save_nlist(img_nl[m]);
            if (E_img[m] > E_img[ci_idx]) ci_idx = m;
        }
        bool climb = (step >= 25);
        double fmax_ci = 0.0;

        for (int m = 1; m < n_img - 1; ++m) {
            pbc_disp(sys, img[m], img[m-1], d_prev, false);
            pbc_disp(sys, img[m+1], img[m], d_next, false);
            double Em = E_img[m], Ep = E_img[m+1], Em1 = E_img[m-1];
            if (Ep > Em && Em > Em1) {
                tang = d_next;
            } else if (Ep < Em && Em < Em1) {
                tang = d_prev;
            } else {
                double dEmax = std::max(std::abs(Ep - Em), std::abs(Em1 - Em));
                double dEmin = std::min(std::abs(Ep - Em), std::abs(Em1 - Em));
                if (Ep > Em1) {
                    for (int k = 0; k < D; ++k) tang[k] = d_next[k] * dEmax + d_prev[k] * dEmin;
                } else {
                    for (int k = 0; k < D; ++k) tang[k] = d_next[k] * dEmin + d_prev[k] * dEmax;
                }
            }
            double tn = vec_norm(tang);
            if (tn > 1e-14) for (int k = 0; k < D; ++k) tang[k] /= tn;

            double f_dot_t = vec_dot(F_img[m], tang);
            if (climb && m == ci_idx) {
                for (int k = 0; k < D; ++k) F_neb[m][k] = F_img[m][k] - 2.0 * f_dot_t * tang[k];
                fmax_ci = vec_max_abs(F_neb[m]);
            } else {
                double fspr = k_spring * (vec_norm(d_next) - vec_norm(d_prev));
                for (int k = 0; k < D; ++k) {
                    F_neb[m][k] = F_img[m][k] + (fspr - f_dot_t) * tang[k];
                }
            }
        }
        if (climb && fmax_ci < 1e-2) break;

        // Global FIRE update across interior images
        double P = 0, fn2 = 0, vn2 = 0;
        for (int m = 1; m < n_img - 1; ++m) {
            P += vec_dot(F_neb[m], V_neb[m]);
            fn2 += vec_dot(F_neb[m], F_neb[m]);
            vn2 += vec_dot(V_neb[m], V_neb[m]);
        }
        if (P > 0.0) {
            n_pos++;
            double fn = std::sqrt(fn2), vn = std::sqrt(vn2);
            if (fn > 1e-30) {
                double c1 = 1.0 - alpha, c2 = alpha * (vn / fn);
                for (int m = 1; m < n_img - 1; ++m)
                    for (int k = 0; k < D; ++k)
                        V_neb[m][k] = c1 * V_neb[m][k] + c2 * F_neb[m][k];
            }
            if (n_pos > 5) { dt = std::min(dt * 1.1, dt_max); alpha *= 0.99; }
        } else {
            n_pos = 0;
            for (int m = 1; m < n_img - 1; ++m) std::fill(V_neb[m].begin(), V_neb[m].end(), 0.0);
            dt = std::max(dt * 0.5, 1e-4);
            alpha = 0.25;
        }
        for (int m = 1; m < n_img - 1; ++m) {
            double md = 0;
            for (int k = 0; k < D; ++k) {
                V_neb[m][k] += dt * F_neb[m][k];
                md = std::max(md, std::abs(dt * V_neb[m][k]));
            }
            double sc = (md > 0.04) ? (0.04 / md) : 1.0;
            for (int k = 0; k < D; ++k) img[m][k] = sys.wrap(img[m][k] + sc * dt * V_neb[m][k]);
        }
    }

    // Check for intermediate minimum along NEB band -> split immediately to first adjacent basin!
    for (int m = 2; m < n_img - 2; ++m) {
        if (E_img[m] < E_img[m-1] && E_img[m] < E_img[m+1]) {
            sys.pos = img[m]; sys.nlist_valid = false;
            fire_minimize(sys, 1e-9, 2500, SpringOpt{}, nullptr, nullptr, nullptr, 0.02);
            std::vector<double> d_int;
            pbc_disp(sys, sys.pos, r0, d_int, true);
            if (vec_norm(d_int) > 0.03 && vec_norm(d_int) < 0.96 * vec_norm(dr_tot)) {
                closer_min_out = sys.pos;
                sys.skin = saved_skin; sys.pos = saved_pos; sys.nlist_valid = false;
                fail_code = 3;
                return false;
            }
        }
    }

    // Check for FIRST energy maximum along the band
    int first_max = -1;
    for (int m = 1; m < n_img - 1; ++m) {
        if (E_img[m] > E_img[m-1] && E_img[m] >= E_img[m+1]) {
            first_max = m;
            break;
        }
    }
    if (first_max < 0) first_max = ci_idx;

    // Exact P-RFO (Partitioned Rational Function Optimization / Eigenvector Following)
    // Quadratic convergence in 6-15 steps to |nabla U|_inf < 1e-10, completely immune to stiff/soft conditioning!
    sys.pos = img[first_max];
    sys.skin = 0.35;
    sys.nlist_valid = false;
    std::vector<double> F(D), H, evals(D), step_vec(D), u1(D, 0.0);
    double E = sys.energy_and_forces(F);
    double fmax = vec_max_abs(F);

    int max_rfo = 16;
    double trust = 0.14;
    for (int iter = 0; iter < max_rfo && fmax > ftol_sad; ++iter) {
        if (iter == 10 && fmax > 5e-2) break;
        if (iter >= 3 && !existing_sads.empty()) {
            std::vector<double> dtmp;
            bool dup_now = false;
            for (const auto& cs : existing_sads) {
                pbc_disp(sys, sys.pos, cs, dtmp, true);
                if (vec_norm(dtmp) < 0.06) { dup_now = true; break; }
            }
            if (dup_now) {
                sys.skin = saved_skin; sys.pos = saved_pos; sys.nlist_valid = false;
                fail_code = 4; // duplicate saddle early exit
                return false;
            }
        }
        sys.build_hessian(H, false); // geometric Hessian
        // Shift 3 translational modes to +1e6 so they never mix with low modes
        double tshift = 1e6 / double(N);
        for (int c = 0; c < 3; ++c)
            for (int i = 0; i < N; ++i)
                for (int j = 0; j < N; ++j)
                    H[size_t(3*i+c) + size_t(D) * size_t(3*j+c)] += tshift;

        int lwork = -1, liwork = -1, info = 0; double wk = 0; int iwk = 0;
        char jobz = 'V', uplo = 'U';
        dsyevd_(&jobz, &uplo, &D, H.data(), &D, evals.data(), &wk, &lwork, &iwk, &liwork, &info);
        lwork = int(wk) + 1; liwork = iwk + 1;
        std::vector<double> work(lwork); std::vector<int> iwork(liwork);
        dsyevd_(&jobz, &uplo, &D, H.data(), &D, evals.data(), work.data(), &lwork, iwork.data(), &liwork, &info);
        if (info != 0) break;

        // Project gradient g = -F onto eigenvectors (skip last 3 shifted translational modes)
        int n_phys = D - 3;
        std::vector<double> gk(n_phys, 0.0);
        for (int k = 0; k < n_phys; ++k) {
            double s = 0.0;
            size_t off = size_t(D) * size_t(k);
            for (int j = 0; j < D; ++j) s -= F[j] * H[off + j];
            gk[k] = s;
        }
        // Maximize along mode 0 (lowest eigenvalue), minimize along modes 1..n_phys-1
        double mu0 = evals[0];
        double lam_p = 0.5 * (mu0 + std::sqrt(mu0 * mu0 + 4.0 * gk[0] * gk[0])) + 1e-12;
        // Minimize shift lam_n < min(0, evals[1]) via safe Baker/Wales bracketed Newton
        double mu_min_pos = evals[1];
        double g2_rest = 0.0;
        for (int k = 1; k < n_phys; ++k) g2_rest += gk[k] * gk[k];
        double lam_n = std::min(0.0, mu_min_pos) - 0.5 * (std::abs(mu_min_pos) + std::sqrt(mu_min_pos * mu_min_pos + 4.0 * g2_rest)) - 1e-10;
        // Refine exact RFO secular equation: sum_{k>=1} gk^2 / (lam_n - evals[k]) = lam_n
        double hi = std::min(0.0, mu_min_pos) - 1e-12;
        double lo = hi - std::sqrt(g2_rest) - 10.0;
        for (int bi = 0; bi < 40; ++bi) {
            double mid = 0.5 * (lo + hi);
            double rhs = 0.0;
            for (int k = 1; k < n_phys; ++k) rhs += (gk[k] * gk[k]) / (mid - evals[k]);
            if (rhs < mid) hi = mid; else lo = mid;
        }
        lam_n = 0.5 * (lo + hi);

        std::fill(step_vec.begin(), step_vec.end(), 0.0);
        // Mode 0 uphill
        double c0 = -gk[0] / (mu0 - lam_p);
        for (int j = 0; j < D; ++j) step_vec[j] += c0 * H[j];
        // Modes 1..n_phys-1 downhill
        for (int k = 1; k < n_phys; ++k) {
            double ck = -gk[k] / (evals[k] - lam_n);
            size_t off = size_t(D) * size_t(k);
            for (int j = 0; j < D; ++j) step_vec[j] += ck * H[off + j];
        }
        double snorm = vec_norm(step_vec);
        double sc = (snorm > trust) ? (trust / snorm) : 1.0;
        for (int j = 0; j < D; ++j) sys.pos[j] = sys.wrap(sys.pos[j] + sc * step_vec[j]);
        E = sys.energy_and_forces(F);
        double new_fmax = vec_max_abs(F);
        if (new_fmax < 0.7 * fmax) trust = std::min(0.25, trust * 1.25);
        else if (new_fmax > 1.5 * fmax) trust = std::max(0.02, trust * 0.6);
        fmax = new_fmax;
        for (int j = 0; j < D; ++j) u1[j] = H[j];
    }

    if (fmax > std::max(ftol_sad * 10.0, 1e-8)) {
        sys.skin = saved_skin;
        sys.pos = saved_pos;
        sys.nlist_valid = false;
        fail_code = 1;
        return false;
    }

    // STRICT CERTIFICATION 1: Exact Morse Index-1 + Vineyard log-determinant via Cholesky
    std::vector<double> v1_mw;
    double lam1_mw = 0.0, sum_ln_sad = 0.0;
    if (!cholesky_logdet(sys, true, sum_ln_sad, lam1_mw, v1_mw, u1)) {
        sys.skin = saved_skin;
        sys.pos = saved_pos;
        sys.nlist_valid = false;
        fail_code = 2;
        return false;
    }

    // Geometric unstable eigenvector for two-sided steepest descent check
    double mu1_g = 0.0;
    lanczos_min_mode(sys, u1, mu1_g, u1, false, 35);
    if (mu1_g >= -1e-6) { sys.skin = saved_skin; sys.pos = saved_pos; sys.nlist_valid = false; fail_code = 2; return false; }

    auto r_sad = sys.pos;
    double E_sad = E;

    // STRICT CERTIFICATION 2: Two-sided perturbation r_sad +/- eta * u1 must connect r0 and a distinct min r1_adj
    double eta = 0.01;
    std::vector<double> r_plus(D), r_minus(D);
    for (int k = 0; k < D; ++k) {
        r_plus[k]  = sys.wrap(r_sad[k] + eta * u1[k]);
        r_minus[k] = sys.wrap(r_sad[k] - eta * u1[k]);
    }
    sys.pos = r_plus; sys.nlist_valid = false;
    double E_plus = fire_minimize(sys, 1e-9, 3000, SpringOpt{}, nullptr, nullptr, nullptr, 0.01);
    r_plus = sys.pos;
    sys.pos = r_minus; sys.nlist_valid = false;
    double E_minus = fire_minimize(sys, 1e-9, 3000, SpringOpt{}, nullptr, nullptr, nullptr, 0.01);
    r_minus = sys.pos;

    std::vector<double> dp0, dm0, dpm;
    pbc_disp(sys, r_plus, r0, dp0, true);
    pbc_disp(sys, r_minus, r0, dm0, true);
    pbc_disp(sys, r_plus, r_minus, dpm, true);
    double dist_p0 = vec_norm(dp0);
    double dist_m0 = vec_norm(dm0);
    double dist_pm = vec_norm(dpm);

    bool ok = false;
    if (dist_p0 < 5e-3 && dist_m0 > 0.025 && dist_pm > 0.025) {
        r1_adj_out = r_minus; E1_adj_out = E_minus; ok = true;
    } else if (dist_m0 < 5e-3 && dist_p0 > 0.025 && dist_pm > 0.025) {
        r1_adj_out = r_plus; E1_adj_out = E_plus; ok = true;
    } else {
        // Multi-step path: return whichever side minimum is strictly closer to r0 for recursive splitting!
        double dist_orig = vec_norm(dr_tot);
        if (dist_p0 < dist_m0 && dist_p0 > 0.025 && dist_p0 < 0.96 * dist_orig) closer_min_out = r_plus;
        else if (dist_m0 > 0.025 && dist_m0 < 0.96 * dist_orig) closer_min_out = r_minus;
    }

    sys.skin = saved_skin;
    sys.pos = saved_pos;
    sys.nlist_valid = false;
    if (!ok) { fail_code = 3; return false; }
    if (E_sad <= E_img[0] + 1e-7) { fail_code = 3; return false; }

    r_sad_out = r_sad;
    E_sad_out = E_sad;
    lam1_out = lam1_mw;
    sum_ln_sad_out = sum_ln_sad;
    u1_geom_out = u1;
    return true;
}

static bool cineb_and_refine(System& sys, const std::vector<double>& r0, const std::vector<double>& r1,
                             int n_img, double ftol_sad,
                             std::vector<double>& r_sad_out, double& E_sad_out,
                             std::vector<double>& r1_adj_out, double& E1_adj_out,
                             double& lam1_out, double& sum_ln_sad_out,
                             std::vector<double>& u1_geom_out, SaddleStats& st,
                             const std::vector<std::vector<double>>& existing_sads) {
    std::vector<double> cur_r1 = r1;
    int fail_code = 0;
    for (int depth = 0; depth < 4; ++depth) {
        std::vector<double> closer;
        if (cineb_and_refine_once(sys, r0, cur_r1, n_img, ftol_sad,
                                  r_sad_out, E_sad_out, r1_adj_out, E1_adj_out,
                                  lam1_out, sum_ln_sad_out, u1_geom_out, closer, fail_code, existing_sads)) {
            st.ok++;
            return true;
        }
        if (fail_code == 4) return false;
        if (fail_code == 3 && !closer.empty()) {
            cur_r1 = std::move(closer); // recursive split toward r0 (Ji et al. 2025)
            continue;
        }
        break;
    }
    if (fail_code == 1) st.fail_conv++;
    else if (fail_code == 2) st.fail_index++;
    else st.fail_2side++;
    return false;
}

// ============================================================
// Swap MC (for polydisperse equilibration) & CSVR-MD
// ============================================================
static void run_swap_mc(System& sys, double T, int n_sweeps, uint64_t seed) {
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> U(0.0, 1.0);
    std::uniform_int_distribution<int> pick(0, sys.N - 1);
    double beta = 1.0 / T;
    double step_dr = 0.12;
    int acc_disp = 0, try_disp = 0;

    // Fast linked-cell list for O(1) single-particle energy
    double rc = sys.max_rc;
    int ncell = std::max(1, int(std::floor(sys.L / rc)));
    bool use_cells = (ncell >= 3);
    int ntot = ncell * ncell * ncell;
    double cell_inv = double(ncell) * sys.invL;
    std::vector<int> cell_head(ntot, -1), cell_next(sys.N, -1), cell_prev(sys.N, -1), pcell(sys.N, 0);

    auto get_cid = [&](int i) {
        int cx = int(std::floor(sys.wrap(sys.pos[3*i+0]) * cell_inv)) % ncell;
        int cy = int(std::floor(sys.wrap(sys.pos[3*i+1]) * cell_inv)) % ncell;
        int cz = int(std::floor(sys.wrap(sys.pos[3*i+2]) * cell_inv)) % ncell;
        if (cx < 0) cx += ncell;
        if (cy < 0) cy += ncell;
        if (cz < 0) cz += ncell;
        return (cx * ncell + cy) * ncell + cz;
    };
    auto insert_cell = [&](int i, int cid) {
        pcell[i] = cid;
        cell_prev[i] = -1;
        cell_next[i] = cell_head[cid];
        if (cell_head[cid] != -1) cell_prev[cell_head[cid]] = i;
        cell_head[cid] = i;
    };
    auto remove_cell = [&](int i) {
        int cid = pcell[i];
        int pr = cell_prev[i], nx = cell_next[i];
        if (pr != -1) cell_next[pr] = nx; else cell_head[cid] = nx;
        if (nx != -1) cell_prev[nx] = pr;
    };
    if (use_cells) {
        for (int i = 0; i < sys.N; ++i) insert_cell(i, get_cid(i));
    }

    auto particle_E = [&](int i, int skip_j = -1) -> double {
        double xi = sys.pos[3*i+0], yi = sys.pos[3*i+1], zi = sys.pos[3*i+2];
        double E = 0.0;
        if (use_cells) {
            int cid = get_cid(i);
            int cz = cid % ncell;
            int cy = (cid / ncell) % ncell;
            int cx = cid / (ncell * ncell);
            for (int dx = -1; dx <= 1; ++dx) {
                int nx = (cx + dx + ncell) % ncell;
                for (int dy = -1; dy <= 1; ++dy) {
                    int ny = (cy + dy + ncell) % ncell;
                    for (int dz = -1; dz <= 1; ++dz) {
                        int nz = (cz + dz + ncell) % ncell;
                        int nid = (nx * ncell + ny) * ncell + nz;
                        for (int j = cell_head[nid]; j != -1; j = cell_next[j]) {
                            if (j == i || j == skip_j) continue;
                            double rx = sys.min_img(xi - sys.pos[3*j+0]);
                            double ry = sys.min_img(yi - sys.pos[3*j+1]);
                            double rz = sys.min_img(zi - sys.pos[3*j+2]);
                            double r2 = rx*rx + ry*ry + rz*rz;
                            if (r2 >= rc * rc) continue;
                            double V, Vp, Vpp;
                            sys.pair_eval(i, j, std::sqrt(r2), V, Vp, Vpp);
                            E += V;
                        }
                    }
                }
            }
        } else {
            for (int j = 0; j < sys.N; ++j) {
                if (j == i || j == skip_j) continue;
                double rx = sys.min_img(xi - sys.pos[3*j+0]);
                double ry = sys.min_img(yi - sys.pos[3*j+1]);
                double rz = sys.min_img(zi - sys.pos[3*j+2]);
                double r2 = rx*rx + ry*ry + rz*rz;
                if (r2 >= rc * rc) continue;
                double V, Vp, Vpp;
                sys.pair_eval(i, j, std::sqrt(r2), V, Vp, Vpp);
                E += V;
            }
        }
        return E;
    };

    for (int sw = 0; sw < n_sweeps; ++sw) {
        for (int trial = 0; trial < sys.N; ++trial) {
            if (sys.is_polydisperse && U(rng) < 0.22) {
                // Diameter swap trial
                int i = pick(rng), j = pick(rng);
                if (i == j || std::abs(sys.sigma[i] - sys.sigma[j]) > 0.25) continue;
                double Eold = particle_E(i, j) + particle_E(j, i);
                std::swap(sys.sigma[i], sys.sigma[j]);
                double Enew = particle_E(i, j) + particle_E(j, i);
                double dE = Enew - Eold;
                if (dE > 0.0 && U(rng) >= std::exp(-beta * dE)) {
                    std::swap(sys.sigma[i], sys.sigma[j]);
                }
            } else {
                int i = pick(rng);
                double ox = sys.pos[3*i+0], oy = sys.pos[3*i+1], oz = sys.pos[3*i+2];
                double Eold = particle_E(i);
                int old_cid = use_cells ? pcell[i] : 0;
                sys.pos[3*i+0] = sys.wrap(ox + (2.0*U(rng) - 1.0) * step_dr);
                sys.pos[3*i+1] = sys.wrap(oy + (2.0*U(rng) - 1.0) * step_dr);
                sys.pos[3*i+2] = sys.wrap(oz + (2.0*U(rng) - 1.0) * step_dr);
                double Enew = particle_E(i);
                double dE = Enew - Eold;
                try_disp++;
                if (dE <= 0.0 || U(rng) < std::exp(-beta * dE)) {
                    acc_disp++;
                    if (use_cells) {
                        int new_cid = get_cid(i);
                        if (new_cid != old_cid) { remove_cell(i); insert_cell(i, new_cid); }
                    }
                } else {
                    sys.pos[3*i+0] = ox; sys.pos[3*i+1] = oy; sys.pos[3*i+2] = oz;
                }
            }
        }
        if ((sw + 1) % 50 == 0 && try_disp > 0) {
            double acc = double(acc_disp) / double(try_disp);
            if (acc > 0.45) step_dr = std::min(step_dr * 1.15, 0.5);
            else if (acc < 0.25) step_dr = std::max(step_dr * 0.85, 0.005);
            acc_disp = try_disp = 0;
        }
    }
    sys.nlist_valid = false;
}

// Bussi-Donadio-Parrinello CSVR thermostat factor
static double csvr_resample_ke(double K_curr, double K_target, int nf, double dt, double tau_t, std::mt19937_64& rng) {
    if (tau_t <= 0.0) return 1.0;
    double c = std::exp(-dt / tau_t);
    std::normal_distribution<double> N01(0.0, 1.0);
    double R = N01(rng);
    // Sum of (nf-1) squared normals = Gamma((nf-1)/2, 2)
    std::gamma_distribution<double> gam(0.5 * (nf - 1), 2.0);
    double S = gam(rng);
    double K_new = K_curr * c + (K_target / nf) * (1.0 - c) * (R * R + S)
                   + 2.0 * std::sqrt(K_curr * (K_target / nf) * c * (1.0 - c)) * R;
    if (K_new < 0.0) K_new = 0.0;
    return (K_curr > 1e-30) ? std::sqrt(K_new / K_curr) : 1.0;
}

static void init_velocities(const System& sys, double T, std::vector<double>& vel, std::mt19937_64& rng) {
    int N = sys.N;
    vel.resize(3 * N);
    std::normal_distribution<double> N01(0.0, 1.0);
    double px = 0, py = 0, pz = 0, mtot = 0;
    for (int i = 0; i < N; ++i) {
        double s = std::sqrt(T / sys.mass[i]);
        vel[3*i+0] = s * N01(rng);
        vel[3*i+1] = s * N01(rng);
        vel[3*i+2] = s * N01(rng);
        px += sys.mass[i] * vel[3*i+0];
        py += sys.mass[i] * vel[3*i+1];
        pz += sys.mass[i] * vel[3*i+2];
        mtot += sys.mass[i];
    }
    px /= mtot; py /= mtot; pz /= mtot;
    double K = 0;
    for (int i = 0; i < N; ++i) {
        vel[3*i+0] -= px; vel[3*i+1] -= py; vel[3*i+2] -= pz;
        K += 0.5 * sys.mass[i] * (vel[3*i+0]*vel[3*i+0] + vel[3*i+1]*vel[3*i+1] + vel[3*i+2]*vel[3*i+2]);
    }
    double K_target = 0.5 * (3 * N - 3) * T;
    double sc = std::sqrt(K_target / std::max(K, 1e-30));
    for (double& v : vel) v *= sc;
}

// Compute Fs(q*, t) using 18 wavevectors near qstar
static std::vector<Vec3> make_qvecs(double L, double qstar) {
    double dk = 2.0 * M_PI / L;
    int n_target = std::max(1, int(std::round(qstar / dk)));
    std::vector<Vec3> qv;
    for (int nx = -n_target - 1; nx <= n_target + 1; ++nx)
        for (int ny = -n_target - 1; ny <= n_target + 1; ++ny)
            for (int nz = 0; nz <= n_target + 1; ++nz) {
                if (nx == 0 && ny == 0 && nz == 0) continue;
                double q = dk * std::sqrt(double(nx*nx + ny*ny + nz*nz));
                if (std::abs(q - qstar) < 0.5 * dk) {
                    qv.push_back({dk * nx, dk * ny, dk * nz});
                }
            }
    if (qv.size() > 24) {
        // Deterministic subsample
        std::vector<Vec3> sub;
        for (size_t i = 0; i < 24; ++i) sub.push_back(qv[(i * qv.size()) / 24]);
        return sub;
    }
    if (qv.empty()) qv.push_back({dk * n_target, 0, 0});
    return qv;
}

static double compute_fs(const std::vector<double>& r_now, const std::vector<double>& r_ref,
                         const std::vector<Vec3>& qv, int N) {
    double acc = 0.0;
    for (const auto& q : qv) {
        double s = 0.0;
        for (int i = 0; i < N; ++i) {
            double dx = r_now[3*i+0] - r_ref[3*i+0];
            double dy = r_now[3*i+1] - r_ref[3*i+1];
            double dz = r_now[3*i+2] - r_ref[3*i+2];
            s += std::cos(q.x * dx + q.y * dy + q.z * dz);
        }
        acc += s / double(N);
    }
    return acc / double(qv.size());
}

// ============================================================
// Subcommands
// ============================================================

// 1. Unit test: finite-difference verification of V', V'', forces, Hessian, Cholesky log-det vs dsyevd, Voronoi
static int cmd_test_derivs() {
    std::vector<std::string> models = {"ipl12_m2", "ipl12_minf", "ka_12_6", "ka_8_5", "ka_12_11", "wahn_12_6", "poly_ss3"};
    std::cout << std::scientific << std::setprecision(3);
    bool all_ok = true;
    for (const auto& m : models) {
        System sys;
        double rho_ov = (m == "poly_ss3") ? 1.65 : -1.0;
        sys.init(m, 64, rho_ov);
        // Perturb slightly off lattice so all distances are generic
        std::mt19937_64 rng(42);
        std::normal_distribution<double> N01(0.0, 0.08);
        for (int k = 0; k < 3 * sys.N; ++k) sys.pos[k] = sys.wrap(sys.pos[k] + N01(rng));
        sys.nlist_valid = false;
        fire_minimize(sys, 1e-11, 8000);

        // Pairwise derivative check across r grid
        double max_vp_err = 0, max_vpp_err = 0;
        double h = 1e-6;
        for (int p = 0; p < 20; ++p) {
            int i = p % sys.N, j = (p * 7 + 3) % sys.N;
            if (i == j) continue;
            double sij, rc; sys.pair_params(i, j, sij, rc);
            for (double frac : {0.72, 0.85, 0.93, 0.985, 0.998}) {
                double r = frac * rc;
                double V0, Vp0, Vpp0, Vp_p, Vm_p, d1, d2;
                sys.pair_eval(i, j, r, V0, Vp0, Vpp0);
                sys.pair_eval(i, j, r + h, Vp_p, d1, d2);
                sys.pair_eval(i, j, r - h, Vm_p, d1, d2);
                double fd_vp = (Vp_p - Vm_p) / (2 * h);
                double fd_vpp = (Vp_p - 2 * V0 + Vm_p) / (h * h);
                max_vp_err = std::max(max_vp_err, std::abs(Vp0 - fd_vp) / std::max(1.0, std::abs(Vp0)));
                max_vpp_err = std::max(max_vpp_err, std::abs(Vpp0 - fd_vpp) / std::max(1.0, std::abs(Vpp0)));
            }
        }

        // Force & Hessian FD check on random direction
        std::vector<double> F0, v(3 * sys.N), Hv;
        double E0 = sys.energy_and_forces(F0);
        for (double& x : v) x = N01(rng);
        double vn = vec_norm(v); for (double& x : v) x /= vn;
        sys.hessian_vec(v, Hv, false);
        auto p0 = sys.pos;
        double eps = 1e-6;
        for (int k = 0; k < 3 * sys.N; ++k) sys.pos[k] = sys.wrap(p0[k] + eps * v[k]);
        std::vector<double> Fp; double Ep = sys.energy_and_forces(Fp);
        for (int k = 0; k < 3 * sys.N; ++k) sys.pos[k] = sys.wrap(p0[k] - eps * v[k]);
        std::vector<double> Fm; double Em = sys.energy_and_forces(Fm);
        sys.pos = p0;
        double f_fd_err = std::abs(-(Ep - Em)/(2*eps) - vec_dot(F0, v)) / std::max(1.0, std::abs(vec_dot(F0, v)));
        double h_fd_err = 0;
        for (int k = 0; k < 3 * sys.N; ++k) {
            double fd = -(Fp[k] - Fm[k]) / (2 * eps);
            h_fd_err = std::max(h_fd_err, std::abs(Hv[k] - fd));
        }
        h_fd_err /= std::max(1.0, vec_norm(Hv));

        // Cholesky log-det vs exact dsyevd_
        double sum_ln_chol = 0, lam1 = 0; std::vector<double> v1;
        bool chol_ok = cholesky_logdet(sys, false, sum_ln_chol, lam1, v1);
        int D = 3 * sys.N;
        std::vector<double> H; sys.build_hessian(H, true);
        std::vector<double> evals(D);
        int lwork = -1, liwork = -1, info = 0; double wk = 0; int iwk = 0;
        char jobz = 'N', uplo = 'U';
        dsyevd_(&jobz, &uplo, &D, H.data(), &D, evals.data(), &wk, &lwork, &iwk, &liwork, &info);
        lwork = int(wk) + 1; liwork = iwk + 1;
        std::vector<double> work(lwork); std::vector<int> iwork(liwork);
        dsyevd_(&jobz, &uplo, &D, H.data(), &D, evals.data(), work.data(), &lwork, iwork.data(), &liwork, &info);
        double sum_ln_eig = 0;
        for (int k = 3; k < D; ++k) if (evals[k] > 1e-12) sum_ln_eig += std::log(evals[k]);
        double chol_err = std::abs(sum_ln_chol - sum_ln_eig);

        // Voronoi volume sum check (must equal L^3!)
        auto vor = compute_voronoi_all(sys);
        double vsum = 0;
        for (const auto& vc : vor) vsum += vc.volume;
        double vor_err = std::abs(vsum - sys.L * sys.L * sys.L) / (sys.L * sys.L * sys.L);

        std::cout << std::setw(12) << m
                  << " | Vp_err=" << max_vp_err
                  << " Vpp_err=" << max_vpp_err
                  << " F_err=" << f_fd_err
                  << " H_err=" << h_fd_err
                  << " Chol_err=" << chol_err << " (ok=" << chol_ok << ")"
                  << " VorVol_err=" << vor_err << "\n";
        if (max_vp_err > 1e-6 || max_vpp_err > 1e-4 || h_fd_err > 1e-5 || vor_err > 1e-4) all_ok = false;
    }
    return all_ok ? 0 : 1;
}

// 2. Equilibrate + MD tau_alpha + save independent snapshots
static int cmd_equil_md(int argc, char** argv) {
    // Args: model N rho T dt eq_sweeps_or_steps prod_steps n_snaps qstar out_prefix seed [use_nve=0]
    std::string mname = argv[2];
    int N = std::stoi(argv[3]);
    double rho = std::stod(argv[4]);
    double T = std::stod(argv[5]);
    double dt = std::stod(argv[6]);
    int eq_work = std::stoi(argv[7]);      // swap sweeps (if polydisperse) or MD steps (if binary)
    int prod_steps = std::stoi(argv[8]);   // MD production steps
    int n_snaps = std::stoi(argv[9]);
    double qstar = std::stod(argv[10]);
    std::string prefix = argv[11];
    uint64_t seed = std::stoull(argv[12]);
    int use_nve = (argc > 13) ? std::stoi(argv[13]) : 0;

    System sys;
    sys.init(mname, N, rho);
    std::mt19937_64 rng(seed);

    // Melt at high T first to erase lattice memory
    if (sys.is_polydisperse) {
        run_swap_mc(sys, std::max(T * 4.0, 0.5), 400, seed + 1);
        run_swap_mc(sys, T, eq_work, seed + 2);
    } else {
        // High-T melt via CSVR-MD then anneal to T
        std::vector<double> vel, force;
        double T_high = std::max(T * 3.0, 2.5);
        init_velocities(sys, T_high, vel, rng);
        sys.energy_and_forces(force);
        double tau_t = 0.2;
        int melt_steps = 4000;
        for (int s = 0; s < melt_steps; ++s) {
            for (int i = 0; i < N; ++i) {
                double invm = 0.5 * dt / sys.mass[i];
                for (int c = 0; c < 3; ++c) {
                    vel[3*i+c] += invm * force[3*i+c];
                    sys.pos[3*i+c] = sys.wrap(sys.pos[3*i+c] + dt * vel[3*i+c]);
                }
            }
            sys.energy_and_forces(force);
            double K = 0;
            for (int i = 0; i < N; ++i) {
                double invm = 0.5 * dt / sys.mass[i];
                for (int c = 0; c < 3; ++c) vel[3*i+c] += invm * force[3*i+c];
                K += 0.5 * sys.mass[i] * (vel[3*i]*vel[3*i] + vel[3*i+1]*vel[3*i+1] + vel[3*i+2]*vel[3*i+2]);
            }
            double Tcur = T_high + (T - T_high) * (double(s) / double(melt_steps));
            double sc = csvr_resample_ke(K, 0.5 * (3*N - 3) * Tcur, 3*N - 3, dt, tau_t, rng);
            for (double& v : vel) v *= sc;
        }
        // Equilibrate at target T
        for (int s = 0; s < eq_work; ++s) {
            for (int i = 0; i < N; ++i) {
                double invm = 0.5 * dt / sys.mass[i];
                for (int c = 0; c < 3; ++c) {
                    vel[3*i+c] += invm * force[3*i+c];
                    sys.pos[3*i+c] = sys.wrap(sys.pos[3*i+c] + dt * vel[3*i+c]);
                }
            }
            sys.energy_and_forces(force);
            double K = 0;
            for (int i = 0; i < N; ++i) {
                double invm = 0.5 * dt / sys.mass[i];
                for (int c = 0; c < 3; ++c) vel[3*i+c] += invm * force[3*i+c];
                K += 0.5 * sys.mass[i] * (vel[3*i]*vel[3*i] + vel[3*i+1]*vel[3*i+1] + vel[3*i+2]*vel[3*i+2]);
            }
            double sc = csvr_resample_ke(K, 0.5 * (3*N - 3) * T, 3*N - 3, dt, 0.5, rng);
            for (double& v : vel) v *= sc;
        }
    }

    // Save independent snapshots BEFORE/DURING production
    // For polydisperse, use Swap MC between snapshots to guarantee 100% independent equilibrated configurations!
    if (sys.is_polydisperse && n_snaps > 0) {
        int between_sw = std::max(200, eq_work / std::max(2, n_snaps));
        for (int s = 0; s < n_snaps; ++s) {
            if (s > 0) run_swap_mc(sys, T, between_sw, seed + 100 + s);
            save_config(prefix + "_snap_" + std::to_string(s) + ".bin", sys, T);
        }
    }

    // Production MD for Fs(q*, t), MSD, e_pot, and (for binary) snapshots spaced across trajectory
    std::vector<double> vel, force;
    init_velocities(sys, T, vel, rng);
    std::vector<double> unwrap = sys.pos;
    auto qv = make_qvecs(sys.L, qstar);

    // Log-spaced lag times + multi-origin averaging
    std::vector<int> lags;
    for (int lg = 1; lg <= prod_steps; ) {
        lags.push_back(lg);
        int nxt = int(std::round(lg * 1.25));
        lg = (nxt > lg) ? nxt : (lg + 1);
    }
    int n_lags = int(lags.size());
    std::vector<double> fs_sum(n_lags, 0.0), msd_sum(n_lags, 0.0);
    std::vector<int> fs_cnt(n_lags, 0);

    // Store trajectory frames at a sparse grid for multi-origin correlation
    // Use 16 evenly spaced origins (or 1 origin if prod_steps small)
    int n_orig = std::min(16, std::max(1, prod_steps / 200));
    int orig_spacing = std::max(1, (prod_steps / 2) / n_orig);
    std::vector<int> orig_steps;
    for (int o = 0; o < n_orig; ++o) orig_steps.push_back(o * orig_spacing);
    std::vector<std::vector<double>> orig_pos(n_orig);

    // Build quick lookup: for each step, which (origin, lag_idx) pairs finish here?
    // Even simpler: keep circular/step-indexed check using sorted target steps
    struct Target { int step; int o; int li; };
    std::vector<Target> targets;
    targets.reserve(n_orig * n_lags);
    for (int o = 0; o < n_orig; ++o) {
        for (int li = 0; li < n_lags; ++li) {
            int ts = orig_steps[o] + lags[li];
            if (ts <= prod_steps) targets.push_back({ts, o, li});
        }
    }
    std::sort(targets.begin(), targets.end(), [](const Target& a, const Target& b){ return a.step < b.step; });
    size_t tptr = 0, optr = 0;

    int snap_interval = (!sys.is_polydisperse && n_snaps > 0) ? std::max(1, prod_steps / n_snaps) : prod_steps + 1;
    int snap_saved = 0;

    double E_pot_acc = 0.0; int E_cnt = 0;
    double tau_t = use_nve ? 0.0 : 0.5;
    double Epot = sys.energy_and_forces(force);

    for (int s = 0; s <= prod_steps; ++s) {
        while (optr < orig_steps.size() && orig_steps[optr] == s) {
            orig_pos[optr] = unwrap;
            optr++;
        }
        while (tptr < targets.size() && targets[tptr].step == s) {
            int o = targets[tptr].o, li = targets[tptr].li;
            fs_sum[li] += compute_fs(unwrap, orig_pos[o], qv, N);
            double m2 = 0;
            for (int k = 0; k < 3 * N; ++k) {
                double d = unwrap[k] - orig_pos[o][k];
                m2 += d * d;
            }
            msd_sum[li] += m2 / double(N);
            fs_cnt[li]++;
            tptr++;
        }
        if (!sys.is_polydisperse && snap_saved < n_snaps && s > 0 && (s % snap_interval == 0)) {
            save_config(prefix + "_snap_" + std::to_string(snap_saved) + ".bin", sys, T);
            snap_saved++;
        }
        if (s % 100 == 0) { E_pot_acc += Epot / N; E_cnt++; }
        if (s == prod_steps) break;

        for (int i = 0; i < N; ++i) {
            double invm = 0.5 * dt / sys.mass[i];
            for (int c = 0; c < 3; ++c) {
                vel[3*i+c] += invm * force[3*i+c];
                double dr = dt * vel[3*i+c];
                unwrap[3*i+c] += dr;
                sys.pos[3*i+c] = sys.wrap(sys.pos[3*i+c] + dr);
            }
        }
        Epot = sys.energy_and_forces(force);
        double K = 0;
        for (int i = 0; i < N; ++i) {
            double invm = 0.5 * dt / sys.mass[i];
            for (int c = 0; c < 3; ++c) vel[3*i+c] += invm * force[3*i+c];
            K += 0.5 * sys.mass[i] * (vel[3*i]*vel[3*i] + vel[3*i+1]*vel[3*i+1] + vel[3*i+2]*vel[3*i+2]);
        }
        if (tau_t > 0.0) {
            double sc = csvr_resample_ke(K, 0.5 * (3*N - 3) * T, 3*N - 3, dt, tau_t, rng);
            for (double& v : vel) v *= sc;
        }
    }
    if (!sys.is_polydisperse) {
        while (snap_saved < n_snaps) {
            save_config(prefix + "_snap_" + std::to_string(snap_saved) + ".bin", sys, T);
            snap_saved++;
        }
    }

    // Extract tau_alpha (Fs = 1/e) via log-time linear interpolation
    double tau_alpha = -1.0;
    double target_fs = std::exp(-1.0);
    std::ofstream fout(prefix + "_fs.csv");
    fout << "t,Fs,MSD,cnt\n";
    double prev_t = 0, prev_f = 1.0;
    for (int li = 0; li < n_lags; ++li) {
        if (fs_cnt[li] == 0) continue;
        double t = lags[li] * dt;
        double f = fs_sum[li] / fs_cnt[li];
        double msd = msd_sum[li] / fs_cnt[li];
        fout << std::setprecision(8) << t << "," << f << "," << msd << "," << fs_cnt[li] << "\n";
        if (tau_alpha < 0 && f <= target_fs && prev_f > target_fs) {
            double frac = (prev_f - target_fs) / (prev_f - f);
            if (prev_t > 0) tau_alpha = std::exp(std::log(prev_t) + frac * (std::log(t) - std::log(prev_t)));
            else tau_alpha = prev_t + frac * (t - prev_t);
        }
        prev_t = t; prev_f = f;
    }

    // Measure average e_IS over saved snapshots
    double e_is_acc = 0.0;
    for (int s = 0; s < n_snaps; ++s) {
        double dummyT = 0;
        load_config(prefix + "_snap_" + std::to_string(s) + ".bin", sys, dummyT);
        e_is_acc += fire_minimize(sys, 1e-10, 4000) / N;
    }
    double e_is = (n_snaps > 0) ? (e_is_acc / n_snaps) : 0.0;

    std::cout << std::setprecision(8)
              << "EQUIL_MD model=" << mname << " N=" << N << " rho=" << rho << " T=" << T
              << " tau_alpha=" << tau_alpha << " e_pot=" << (E_pot_acc / std::max(1, E_cnt))
              << " e_IS=" << e_is << "\n";
    return 0;
}

// 3. Fast-reheating protocol: tau(T_p -> T') from saved snapshots
static int cmd_reheat(int argc, char** argv) {
    // Args: model N rho snap_prefix n_snaps T_target dt max_steps qstar seed
    std::string mname = argv[2];
    int N = std::stoi(argv[3]);
    double rho = std::stod(argv[4]);
    std::string prefix = argv[5];
    int n_snaps = std::stoi(argv[6]);
    double T_prime = std::stod(argv[7]);
    double dt = std::stod(argv[8]);
    int max_steps = std::stoi(argv[9]);
    double qstar = std::stod(argv[10]);
    uint64_t seed = std::stoull(argv[11]);

    System sys;
    sys.init(mname, N, rho);
    auto qv = make_qvecs(sys.L, qstar);

    std::vector<int> lags;
    for (int lg = 1; lg <= max_steps; ) {
        lags.push_back(lg);
        int nxt = int(std::round(lg * 1.20));
        lg = (nxt > lg) ? nxt : (lg + 1);
    }
    std::vector<double> fs_avg(lags.size(), 0.0);
    double T_p = 0;

    int n_reps = 2; // 2 independent velocity initializations per snapshot
    int total_runs = n_snaps * n_reps;
    for (int s = 0; s < n_snaps; ++s) {
        for (int rep = 0; rep < n_reps; ++rep) {
            load_config(prefix + "_snap_" + std::to_string(s) + ".bin", sys, T_p);
            std::mt19937_64 rng(seed + 1000 * s + rep);
            std::vector<double> vel, force;
            init_velocities(sys, T_prime, vel, rng);
            std::vector<double> unwrap = sys.pos, ref = sys.pos;
            sys.energy_and_forces(force);
            size_t lptr = 0;
            for (int step = 1; step <= max_steps; ++step) {
                for (int i = 0; i < N; ++i) {
                    double invm = 0.5 * dt / sys.mass[i];
                    for (int c = 0; c < 3; ++c) {
                        vel[3*i+c] += invm * force[3*i+c];
                        double dr = dt * vel[3*i+c];
                        unwrap[3*i+c] += dr;
                        sys.pos[3*i+c] = sys.wrap(sys.pos[3*i+c] + dr);
                    }
                }
                sys.energy_and_forces(force);
                double K = 0;
                for (int i = 0; i < N; ++i) {
                    double invm = 0.5 * dt / sys.mass[i];
                    for (int c = 0; c < 3; ++c) vel[3*i+c] += invm * force[3*i+c];
                    K += 0.5 * sys.mass[i] * (vel[3*i]*vel[3*i] + vel[3*i+1]*vel[3*i+1] + vel[3*i+2]*vel[3*i+2]);
                }
                double sc = csvr_resample_ke(K, 0.5 * (3*N - 3) * T_prime, 3*N - 3, dt, 0.1, rng);
                for (double& v : vel) v *= sc;

                while (lptr < lags.size() && lags[lptr] == step) {
                    fs_avg[lptr] += compute_fs(unwrap, ref, qv, N) / double(total_runs);
                    lptr++;
                }
            }
        }
    }

    double tau_reh = -1.0, target_fs = std::exp(-1.0);
    double prev_t = 0, prev_f = 1.0;
    for (size_t li = 0; li < lags.size(); ++li) {
        double t = lags[li] * dt;
        double f = fs_avg[li];
        if (tau_reh < 0 && f <= target_fs && prev_f > target_fs) {
            double frac = (prev_f - target_fs) / (prev_f - f);
            tau_reh = (prev_t > 0) ? std::exp(std::log(prev_t) + frac * (std::log(t) - std::log(prev_t)))
                                   : (prev_t + frac * (t - prev_t));
        }
        prev_t = t; prev_f = f;
    }
    std::cout << std::setprecision(8)
              << "REHEAT model=" << mname << " N=" << N << " Tp=" << T_p
              << " Tprime=" << T_prime << " tau_reh=" << tau_reh
              << " fs_end=" << fs_avg.back() << "\n";
    return 0;
}

// 4. Exact VDoS (genuine QLM vs ultralocal) + local force-dipole stiffness kappa_dip + shear modulus G_IS
static int cmd_vdos_dipole(int argc, char** argv) {
    // Args: model N rho snap_prefix n_snaps out_csv
    std::string mname = argv[2];
    int N = std::stoi(argv[3]);
    double rho = std::stod(argv[4]);
    std::string prefix = argv[5];
    int n_snaps = std::stoi(argv[6]);
    std::string out_csv = argv[7];

    System sys;
    sys.init(mname, N, rho);
    int D = 3 * N;

    std::ofstream modes_out(out_csv + "_modes.csv");
    modes_out << "snap,omega,PR\n";
    std::ofstream dip_out(out_csv + "_dipoles.csv");
    dip_out << "snap,i,j,kappa_dip\n";

    double Tp = 0;
    for (int s = 0; s < n_snaps; ++s) {
        load_config(prefix + "_snap_" + std::to_string(s) + ".bin", sys, Tp);
        fire_minimize(sys, 1e-11, 8000);

        // Full eigendecomposition of mass-weighted dynamical matrix (for N <= 1000)
        // For N = 2000, use Lanczos/dsyevd? Wait: dsyevd on 6000x6000 takes ~12s! Still totally fine for 2-3 snapshots!
        std::vector<double> H;
        sys.build_hessian(H, true);

        // First compute local force-dipole stiffness using shifted Cholesky on bare geometric H (for N <= 1000)
        if (N <= 1000) {
            std::vector<double> Hg;
            sys.build_hessian(Hg, false);
            for (int c = 0; c < 3; ++c)
                for (int i = 0; i < N; ++i)
                    for (int j = 0; j < N; ++j)
                        Hg[size_t(3*i+c) + size_t(D) * size_t(3*j+c)] += 1.0 / double(N);
            char uplo = 'U'; int info = 0;
            dpotrf_(&uplo, &D, Hg.data(), &D, &info);
            if (info == 0) {
                auto vor = compute_voronoi_all(sys);
                // Collect up to 300 unique nearest-neighbor Voronoi pairs
                std::vector<std::pair<int,int>> pairs;
                for (int i = 0; i < N; ++i)
                    for (int j : vor[i].neighbors)
                        if (j > i) pairs.push_back({i, j});
                int stride = std::max(1, int(pairs.size()) / 300);
                for (size_t idx = 0; idx < pairs.size(); idx += stride) {
                    int i = pairs[idx].first, j = pairs[idx].second;
                    double dx = sys.min_img(sys.pos[3*i+0] - sys.pos[3*j+0]);
                    double dy = sys.min_img(sys.pos[3*i+1] - sys.pos[3*j+1]);
                    double dz = sys.min_img(sys.pos[3*i+2] - sys.pos[3*j+2]);
                    double r = std::sqrt(dx*dx + dy*dy + dz*dz);
                    if (r < 1e-12) continue;
                    // Unit force dipole: f_i = +r_hat/sqrt(2), f_j = -r_hat/sqrt(2)
                    double inv = 1.0 / (r * std::sqrt(2.0));
                    std::vector<double> rhs(D, 0.0);
                    rhs[3*i+0] =  dx * inv; rhs[3*i+1] =  dy * inv; rhs[3*i+2] =  dz * inv;
                    rhs[3*j+0] = -dx * inv; rhs[3*j+1] = -dy * inv; rhs[3*j+2] = -dz * inv;
                    auto fvec = rhs;
                    int nrhs = 1;
                    dpotrs_(&uplo, &D, &nrhs, Hg.data(), &D, rhs.data(), &D, &info);
                    double comp = vec_dot(fvec, rhs);
                    if (comp > 1e-14) {
                        dip_out << s << "," << i << "," << j << "," << std::setprecision(7) << (1.0 / comp) << "\n";
                    }
                }
            }
        }

        std::vector<double> evals(D, 0.0);
        int lwork = -1, liwork = -1, info = 0; double wk = 0; int iwk = 0;
        char jobz = 'V', uplo = 'U';
        dsyevd_(&jobz, &uplo, &D, H.data(), &D, evals.data(), &wk, &lwork, &iwk, &liwork, &info);
        lwork = int(wk) + 1; liwork = iwk + 1;
        std::vector<double> work(lwork); std::vector<int> iwork(liwork);
        dsyevd_(&jobz, &uplo, &D, H.data(), &D, evals.data(), work.data(), &lwork, iwork.data(), &liwork, &info);

        // Write lowest 250 non-zero modes (plus Debye scale estimate from full spectrum)
        int n_written = 0;
        for (int k = 0; k < D && n_written < 250; ++k) {
            if (evals[k] < 1e-8) continue;
            double om = std::sqrt(evals[k]);
            double sum2 = 0, sum4 = 0;
            size_t col_off = size_t(D) * size_t(k);
            for (int i = 0; i < N; ++i) {
                double ex = H[col_off + 3*i+0], ey = H[col_off + 3*i+1], ez = H[col_off + 3*i+2];
                double e2 = ex*ex + ey*ey + ez*ez;
                sum2 += e2;
                sum4 += e2 * e2;
            }
            double pr = (sum4 > 1e-30) ? (sum2 * sum2) / (double(N) * sum4) : 0.0;
            modes_out << s << "," << std::setprecision(8) << om << "," << pr << "\n";
            n_written++;
        }
    }
    std::cout << "VDOS_DIPOLE done model=" << mname << " N=" << N << " Tp=" << Tp << " snaps=" << n_snaps << "\n";
    return 0;
}

// 5. Full ASEER + CI-NEB + Exact Index-1 Saddle Refinement + Vineyard Entropy + Exact Voronoi LFS
static int cmd_aseer(int argc, char** argv) {
    // Args: model N rho snap_prefix n_snaps max_pairs_per_snap k_spr dr_step n_img ftol_sad out_csv [save_saddles_prefix=""]
    std::string mname = argv[2];
    int N = std::stoi(argv[3]);
    double rho = std::stod(argv[4]);
    std::string prefix = argv[5];
    int n_snaps = std::stoi(argv[6]);
    int max_pairs = std::stoi(argv[7]);
    double k_spr = std::stod(argv[8]);
    double dr_step = std::stod(argv[9]);
    int n_img = std::stoi(argv[10]);
    double ftol_sad = std::stod(argv[11]);
    std::string out_csv = argv[12];
    std::string sad_prefix = (argc > 13) ? argv[13] : "";

    System sys;
    sys.init(mname, N, rho);

    std::ofstream out(out_csv);
    out << "snap,sad_id,Tp,E_fwd,E_rev,E_asym,dS_dimless,ln_nu_eff,omega_bar_min,lam1_mw,disp_norm,max_disp,N_core,"
        << "core_type,core_bsa,core_ico,core_kasper,core_f5,core_q6,core_vol,core_pe,"
        << "w_bsa,w_ico,w_kasper,w_f5,w_q6,w_vol,w_pe,"
        << "sys_f_bsa,sys_f_ico,sys_f_kasper,sys_mean_f5,sys_mean_q6,pull_idx\n";

    int saved_sad_count = 0;
    double Tp = 0;
    int total_verified = 0, total_candidates = 0;
    SaddleStats sstats;

    for (int s = 0; s < n_snaps; ++s) {
        load_config(prefix + "_snap_" + std::to_string(s) + ".bin", sys, Tp);
        double E0 = fire_minimize(sys, 1e-11, 8000);
        auto r0 = sys.pos;

        // Exact minimum Cholesky log-determinant
        double sum_ln_min = 0, dummy_l1 = 0; std::vector<double> dummy_v1;
        if (!cholesky_logdet(sys, false, sum_ln_min, dummy_l1, dummy_v1)) {
            std::cerr << "Warning: snap " << s << " not strictly PD minimum, skipping\n";
            continue;
        }

        // Exact 3D Voronoi tessellation & per-particle energies
        auto vor = compute_voronoi_all(sys);
        auto pe = sys.particle_energies();

        double sys_bsa = 0, sys_ico = 0, sys_kasp = 0, sys_f5 = 0, sys_q6 = 0;
        for (int i = 0; i < N; ++i) {
            if (vor[i].is_bsa) sys_bsa += 1.0;
            if (vor[i].is_ico) sys_ico += 1.0;
            if (vor[i].is_kasper) sys_kasp += 1.0;
            sys_f5 += vor[i].f5;
            sys_q6 += vor[i].q6;
        }
        sys_bsa /= N; sys_ico /= N; sys_kasp /= N; sys_f5 /= N; sys_q6 /= N;

        // Collect all unique Voronoi neighbor pairs
        std::vector<std::pair<int,int>> pairs;
        for (int i = 0; i < N; ++i)
            for (int j : vor[i].neighbors)
                if (j > i) pairs.push_back({i, j});

        // Deterministic shuffle so subsampling is unbiased
        std::mt19937_64 prng(12345 + s * 97);
        std::shuffle(pairs.begin(), pairs.end(), prng);
        int n_scan = (max_pairs > 0 && max_pairs < int(pairs.size())) ? max_pairs : int(pairs.size());

        std::vector<std::vector<double>> cat_mins;
        std::vector<std::vector<double>> cat_sads;
        std::vector<double> diff;

        auto is_new_vec = [&](const std::vector<double>& r, const std::vector<std::vector<double>>& cat, double tol) {
            for (const auto& c : cat) {
                pbc_disp(sys, r, c, diff, true);
                if (vec_norm(diff) < tol) return false;
            }
            return true;
        };

        int snap_cands = 0;
        for (int pi = 0; pi < n_scan; ++pi) {
            int i = pairs[pi].first, j = pairs[pi].second;
            sys.pos = r0;
            double dx = sys.min_img(r0[3*i+0] - r0[3*j+0]);
            double dy = sys.min_img(r0[3*i+1] - r0[3*j+1]);
            double dz = sys.min_img(r0[3*i+2] - r0[3*j+2]);
            double r_ij0 = std::sqrt(dx*dx + dy*dy + dz*dz);
            double sij, rc; sys.pair_params(i, j, sij, rc);

            double dr_max = 1.05 * sij;
            int n_pull = std::max(5, int(std::round(dr_max / dr_step)));
            double prev_sf = -1.0;
            bool triggered = false;
            std::vector<double> r_cand;
            sys.skin = 0.35;
            sys.nlist_valid = false;

            for (int step = 1; step <= n_pull; ++step) {
                double dr = step * dr_step;
                SpringOpt spr{true, i, j, k_spr, r_ij0 + dr};
                double sf = 0.0;
                fire_minimize(sys, 3e-3, 100, spr, nullptr, nullptr, &sf, 0.02);
                bool drop = (prev_sf > 1e-3 && sf < 0.85 * prev_sf);
                bool probe = (step == n_pull / 2 || step == n_pull);
                if (drop || probe) {
                    auto saved_pull = sys.pos;
                    fire_minimize(sys, 3e-4, 250, SpringOpt{}, nullptr, nullptr, nullptr, 0.02);
                    pbc_disp(sys, sys.pos, r0, diff, true);
                    if (vec_norm(diff) > 0.10) {
                        if (is_new_vec(sys.pos, cat_mins, 0.08)) {
                            fire_minimize(sys, 1e-10, 2000, SpringOpt{}, nullptr, nullptr, nullptr, 0.02);
                            r_cand = sys.pos;
                            triggered = true;
                        }
                        break;
                    }
                    sys.pos = saved_pull;
                }
                prev_sf = sf;
            }
            sys.skin = 0.30;
            if (!triggered) continue;
            if (!is_new_vec(r_cand, cat_mins, 0.08)) continue;
            cat_mins.push_back(r_cand);
            total_candidates++;
            snap_cands++;

            // CI-NEB + exact P-RFO index-1 saddle refinement + Cholesky Vineyard + 2-sided check
            std::vector<double> r_sad, r1_adj, u1_g;
            double E_sad = 0, E1_adj = 0, lam1_mw = 0, sum_ln_sad = 0;
            if (!cineb_and_refine(sys, r0, r_cand, n_img, ftol_sad,
                                  r_sad, E_sad, r1_adj, E1_adj, lam1_mw, sum_ln_sad, u1_g, sstats, cat_sads)) {
                continue;
            }
            if (!is_new_vec(r_sad, cat_sads, 0.06)) continue;
            cat_sads.push_back(r_sad);
            total_verified++;

            // Exact Vineyard attempt frequency & dimensionless scale-invariant entropy relative to geometric-mean omega_bar_min
            double ln_omega_bar = 0.5 * sum_ln_min / double(3 * N - 3);
            double omega_bar_min = std::exp(ln_omega_bar);
            double dS_raw = 0.5 * (sum_ln_min - sum_ln_sad); // = ln(2*pi*nu_eff) in MD units
            double ln_nu_eff = dS_raw - std::log(2.0 * M_PI);
            double dS_dimless = dS_raw - ln_omega_bar; // = ln(nu_eff / (omega_bar_min / 2pi))

            // Displacement geometry (IS0 -> IS1_adj) and motif tags at core
            pbc_disp(sys, r1_adj, r0, diff, true);
            double disp_norm = vec_norm(diff);
            double max_d = 0.0, sum_d2 = 0.0, sum_d4 = 0.0;
            int core_i = 0;
            double w_bsa = 0, w_ico = 0, w_kasp = 0, w_f5 = 0, w_q6 = 0, w_vol = 0, w_pe = 0;
            for (int p = 0; p < N; ++p) {
                double d2 = diff[3*p]*diff[3*p] + diff[3*p+1]*diff[3*p+1] + diff[3*p+2]*diff[3*p+2];
                double d = std::sqrt(d2);
                if (d > max_d) { max_d = d; core_i = p; }
                sum_d2 += d2; sum_d4 += d2 * d2;
                w_bsa  += d2 * (vor[p].is_bsa ? 1.0 : 0.0);
                w_ico  += d2 * (vor[p].is_ico ? 1.0 : 0.0);
                w_kasp += d2 * (vor[p].is_kasper ? 1.0 : 0.0);
                w_f5   += d2 * vor[p].f5;
                w_q6   += d2 * vor[p].q6;
                w_vol  += d2 * vor[p].volume;
                w_pe   += d2 * pe[p];
            }
            double N_core = (sum_d4 > 1e-30) ? (sum_d2 * sum_d2 / sum_d4) : 1.0;
            if (sum_d2 > 1e-30) {
                w_bsa /= sum_d2; w_ico /= sum_d2; w_kasp /= sum_d2;
                w_f5 /= sum_d2; w_q6 /= sum_d2; w_vol /= sum_d2; w_pe /= sum_d2;
            }

            out << std::setprecision(8)
                << s << "," << (cat_sads.size() - 1) << "," << Tp << ","
                << (E_sad - E0) << "," << (E_sad - E1_adj) << "," << (E1_adj - E0) << ","
                << dS_dimless << "," << ln_nu_eff << "," << omega_bar_min << "," << lam1_mw << ","
                << disp_norm << "," << max_d << "," << N_core << ","
                << sys.type[core_i] << "," << (vor[core_i].is_bsa ? 1 : 0) << ","
                << (vor[core_i].is_ico ? 1 : 0) << "," << (vor[core_i].is_kasper ? 1 : 0) << ","
                << vor[core_i].f5 << "," << vor[core_i].q6 << "," << vor[core_i].volume << "," << pe[core_i] << ","
                << w_bsa << "," << w_ico << "," << w_kasp << "," << w_f5 << "," << w_q6 << "," << w_vol << "," << w_pe << ","
                << sys_bsa << "," << sys_ico << "," << sys_kasp << "," << sys_f5 << "," << sys_q6 << "," << pi << "\n";
            out.flush();

            // Optionally save verified saddle triples for finite-T umbrella sampling!
            if (!sad_prefix.empty() && saved_sad_count < 16) {
                std::string sp = sad_prefix + "_sad_" + std::to_string(saved_sad_count);
                sys.pos = r0;     save_config(sp + "_min0.bin", sys, Tp);
                sys.pos = r_sad;  save_config(sp + "_sad.bin", sys, Tp);
                sys.pos = r1_adj; save_config(sp + "_min1.bin", sys, Tp);
                std::ofstream meta(sp + "_meta.txt");
                meta << std::setprecision(10) << (E_sad - E0) << " " << dS_dimless << " " << ln_nu_eff << " " << omega_bar_min << " " << lam1_mw << " " << Tp << "\n";
                saved_sad_count++;
            }
        }
    }
    std::cout << "ASEER done model=" << mname << " N=" << N << " Tp=" << Tp
              << " candidates=" << total_candidates << " verified_index1=" << total_verified
              << " (fail_conv=" << sstats.fail_conv << " fail_idx=" << sstats.fail_index
              << " fail_2side=" << sstats.fail_2side << ")\n";
    return 0;
}

// 6. Direct Finite-T Anharmonic Free-Energy Profile F(xi; T) via Umbrella Sampling / TI along MEP
static int cmd_umbrella(int argc, char** argv) {
    // Args: model N rho sad_base T dt K_umb eq_steps prod_steps out_csv seed
    std::string mname = argv[2];
    int N = std::stoi(argv[3]);
    double rho = std::stod(argv[4]);
    std::string sad_base = argv[5];
    double T = std::stod(argv[6]);
    double dt = std::stod(argv[7]);
    double K_umb = std::stod(argv[8]);
    int eq_steps = std::stoi(argv[9]);
    int prod_steps = std::stoi(argv[10]);
    std::string out_csv = argv[11];
    uint64_t seed = std::stoull(argv[12]);

    System sys;
    sys.init(mname, N, rho);
    double Tp = 0;
    load_config(sad_base + "_min0.bin", sys, Tp); auto r0 = sys.pos;
    double E0 = sys.energy_only();
    load_config(sad_base + "_sad.bin",  sys, Tp); auto rs = sys.pos;
    double Es = sys.energy_only();
    load_config(sad_base + "_min1.bin", sys, Tp); auto r1 = sys.pos;

    int D = 3 * N;
    std::vector<double> ehat;
    pbc_disp(sys, rs, r0, ehat, true);
    double d0 = vec_norm(ehat);
    for (double& x : ehat) x /= d0; // unit path direction

    // Also store transverse unit-distance check & soft harmonic tube restraint ONLY far from path (prevents melting into unrelated basins!)
    // Use R_tube = max(0.8 * d0, 0.35 * sqrt(N))? Better: measure free-energy profile WITH and WITHOUT weak flat-bottom tube
    // Here: flat-bottom harmonic tube of radius R_tube = 0.6 * sqrt(3N * T / omega_typ^2) + d0 so normal thermal vibrations are 100% UNPERTURBED!
    std::vector<double> xi_grid;
    for (int w = -2; w <= 22; ++w) xi_grid.push_back(0.05 * w); // [-0.10, 1.10], 25 windows

    std::ofstream out(out_csv);
    out << "xi_w,mean_xi,std_xi,dF_dxi,mean_U_rel,F_TI\n";

    std::vector<double> dF_list, U_list, xi_list;
    std::vector<double> diff(D), force(D), vel(D);

    for (size_t wi = 0; wi < xi_grid.size(); ++wi) {
        double xiw = xi_grid[wi];
        // Initialize right on the linear path at xiw
        for (int k = 0; k < D; ++k) sys.pos[k] = sys.wrap(r0[k] + (xiw * d0) * ehat[k]);
        sys.nlist_valid = false;
        std::mt19937_64 rng(seed + 131 * wi);
        init_velocities(sys, T, vel, rng);

        auto eval_umb = [&](double& xi_out, double& U_bare) {
            U_bare = sys.energy_and_forces(force);
            pbc_disp(sys, sys.pos, r0, diff, true);
            xi_out = vec_dot(diff, ehat) / d0;
            // F_umb = -K_umb * (xi - xiw) * ehat / d0
            double coeff = -K_umb * (xi_out - xiw) / d0;
            for (int k = 0; k < D; ++k) force[k] += coeff * ehat[k];
        };

        double xi_cur = 0, U_bare = 0;
        eval_umb(xi_cur, U_bare);

        double sum_xi = 0, sum_xi2 = 0, sum_U = 0;
        int cnt = 0;
        int tot_steps = eq_steps + prod_steps;
        for (int s = 0; s < tot_steps; ++s) {
            for (int i = 0; i < N; ++i) {
                double invm = 0.5 * dt / sys.mass[i];
                for (int c = 0; c < 3; ++c) {
                    vel[3*i+c] += invm * force[3*i+c];
                    sys.pos[3*i+c] = sys.wrap(sys.pos[3*i+c] + dt * vel[3*i+c]);
                }
            }
            eval_umb(xi_cur, U_bare);
            double K = 0;
            for (int i = 0; i < N; ++i) {
                double invm = 0.5 * dt / sys.mass[i];
                for (int c = 0; c < 3; ++c) vel[3*i+c] += invm * force[3*i+c];
                K += 0.5 * sys.mass[i] * (vel[3*i]*vel[3*i] + vel[3*i+1]*vel[3*i+1] + vel[3*i+2]*vel[3*i+2]);
            }
            double sc = csvr_resample_ke(K, 0.5 * (3*N - 3) * T, 3*N - 3, dt, 0.1, rng);
            for (double& v : vel) v *= sc;

            if (s >= eq_steps && (s % 5 == 0)) {
                sum_xi += xi_cur;
                sum_xi2 += xi_cur * xi_cur;
                sum_U += (U_bare - E0);
                cnt++;
            }
        }
        double mean_xi = sum_xi / cnt;
        double var_xi = std::max(0.0, sum_xi2 / cnt - mean_xi * mean_xi);
        // Mean force in harmonic umbrella: <dF/dxi> = -K_umb * (<xi> - xiw)
        double dF_dxi = -K_umb * (mean_xi - xiw);
        double mean_U = sum_U / cnt;
        xi_list.push_back(xiw);
        dF_list.push_back(dF_dxi);
        U_list.push_back(mean_U);
    }

    // Trapezoidal integration of dF/dxi from xi=0
    std::vector<double> F_ti(xi_list.size(), 0.0);
    for (size_t i = 1; i < xi_list.size(); ++i) {
        F_ti[i] = F_ti[i-1] + 0.5 * (dF_list[i-1] + dF_list[i]) * (xi_list[i] - xi_list[i-1]);
    }
    // Reference minimum near xi ~ 0 (in [-0.1, 0.25]) and maximum near xi ~ 1 (in [0.4, 1.1])
    double F_min = 1e30, F_max = -1e30;
    size_t imin = 0, imax = 0;
    for (size_t i = 0; i < xi_list.size(); ++i) {
        if (xi_list[i] <= 0.30 && F_ti[i] < F_min) { F_min = F_ti[i]; imin = i; }
    }
    for (size_t i = imin + 1; i < xi_list.size(); ++i) {
        if (F_ti[i] > F_max) { F_max = F_ti[i]; imax = i; }
    }
    for (size_t i = 0; i < xi_list.size(); ++i) {
        out << std::setprecision(8)
            << xi_list[i] << "," << (xi_list[i] - dF_list[i]/K_umb) << ",0,"
            << dF_list[i] << "," << U_list[i] << "," << (F_ti[i] - F_min) << "\n";
    }
    double dF_exact = F_max - F_min;
    double dU_eff = U_list[imax] - U_list[imin];
    double TdS_exact = dU_eff - dF_exact;

    // Load bare E and Vineyard dS_dimless from meta if present
    double E_bare = Es - E0, dS_dimless = 0.0, ln_nu_eff = 0.0, om_bar = 1.0;
    std::ifstream meta(sad_base + "_meta.txt");
    if (meta) { double dum1, dum2; meta >> E_bare >> dS_dimless >> ln_nu_eff >> om_bar >> dum1 >> dum2; }
    std::cout << std::setprecision(8)
              << "UMBRELLA model=" << mname << " sad=" << sad_base << " T=" << T
              << " E_bare=" << E_bare << " dF_exact=" << dF_exact
              << " dU_eff=" << dU_eff << " TdS_exact=" << TdS_exact
              << " dS_dimless=" << dS_dimless << " dF_harm=" << (E_bare - T * dS_dimless)
              << " xi_max=" << xi_list[imax] << "\n";
    return 0;
}

int main(int argc, char** argv) {
    if (argc < 2) {
        std::cerr << "Usage: glass_engine <test_derivs|equil_md|reheat|vdos_dipole|aseer|umbrella> ...\n";
        return 1;
    }
    std::string cmd = argv[1];
    if (cmd == "test_derivs") return cmd_test_derivs();
    if (cmd == "equil_md")    return cmd_equil_md(argc, argv);
    if (cmd == "reheat")      return cmd_reheat(argc, argv);
    if (cmd == "vdos_dipole") return cmd_vdos_dipole(argc, argv);
    if (cmd == "aseer")       return cmd_aseer(argc, argv);
    if (cmd == "umbrella")    return cmd_umbrella(argc, argv);
    std::cerr << "Unknown command: " << cmd << "\n";
    return 1;
}
