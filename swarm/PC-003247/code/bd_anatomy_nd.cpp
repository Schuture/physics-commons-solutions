#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <array>
#include <random>
#include <algorithm>
#include <string>

// General-d (d = 3, 4, 5, 6) Overdamped Brownian Dynamics + Complete Mori-Zwanzig Memory-Kernel Anatomy
// Supports:
//   - Generalized steep WCA-n potential: u_n(r) = 4[(1/r)^{2n} - (1/r)^n + 1/4] for r < 2^{1/n}
//     (n=6 is exact Pihlajamaa et al. SciPost 2023 WCA; n=18, 36 approach hard spheres!)
//   - Exact Hard-Sphere Brownian Dynamics (small-step Brownian Metropolis, strict zero overlap)
//
// Outputs:
//   1. <prefix>_static.csv: r, g(r), c(r), c'(r) and k, S_sim(k), S_oz(k), c_oz(k)
//   2. <prefix>_kernels.csv: t, MSD, Fs(k1), F(k1), K_Omega(k1), W(k1), K_offdiag_rr(k1), K_offdiag_orth(k1),
//                            Fs(k2), F(k2), K_Omega(k2), W(k2), K_offdiag_rr(k2), K_offdiag_orth(k2),
//                            R_par(t), R_perp(t), R_avg(t), diag4_ratio(t)
//   3. <prefix>_Fqt.csv: full F(q, t) and Fs(q, t) across q-shells for exact non-SC and SC MCT kernels!
//   4. <prefix>_summary.txt: thermodynamics, Z, g_max, d_eff, phi_eff, c^(3) sample, etc.

static double unit_sphere_vol(int d) {
    return std::pow(M_PI, 0.5 * d) / std::tgamma(0.5 * d + 1.0);
}

static double unit_sphere_area(int d) {
    return d * unit_sphere_vol(d);
}

// Barker-Henderson effective diameter for WCA-n at temperature T
static double compute_deff_wca(int n_exp, double T) {
    double rcut = std::pow(2.0, 1.0 / n_exp);
    int M = 2000;
    double dr = rcut / M;
    double sum = 0.0;
    for (int i = 0; i < M; ++i) {
        double r = (i + 0.5) * dr;
        if (r < 0.5) { sum += dr; continue; }
        double ir = 1.0 / r;
        double irn = std::pow(ir, n_exp);
        double u = 4.0 * (irn * irn - irn + 0.25);
        double bu = u / T;
        sum += dr * (bu > 50.0 ? 1.0 : (1.0 - std::exp(-bu)));
    }
    return sum;
}

// Exact d-dimensional radial Fourier / Hankel transform:
//   f_tilde(k) = (2pi)^{d/2} k^{1-d/2} int_0^rmax dr r^{d/2} J_{d/2-1}(k r) f(r)
// Inverse:
//   f(r) = (2pi)^{-d/2} r^{1-d/2} int_0^kmax dk k^{d/2} J_{d/2-1}(k r) f_tilde(k)
static void hankel_forward(int d, const std::vector<double>& r, const std::vector<double>& fr,
                           const std::vector<double>& k, std::vector<double>& fk) {
    double nu = 0.5 * d - 1.0;
    double pref = std::pow(2.0 * M_PI, 0.5 * d);
    double dr = r[1] - r[0];
    int Nr = (int)r.size(), Nk = (int)k.size();
    fk.assign(Nk, 0.0);
    double Sdm1 = unit_sphere_area(d);
    for (int ik = 0; ik < Nk; ++ik) {
        double kk = k[ik];
        double acc = 0.0;
        if (kk < 1e-8) {
            for (int ir = 0; ir < Nr; ++ir) acc += Sdm1 * std::pow(r[ir], d - 1) * fr[ir] * dr;
        } else {
            double kfac = pref * std::pow(kk, -nu);
            for (int ir = 0; ir < Nr; ++ir) {
                double rr = r[ir];
                acc += std::pow(rr, 0.5 * d) * std::cyl_bessel_j(nu, kk * rr) * fr[ir] * dr;
            }
            acc *= kfac;
        }
        fk[ik] = acc;
    }
}

static void hankel_inverse_and_deriv(int d, const std::vector<double>& k, const std::vector<double>& fk,
                                     const std::vector<double>& r, std::vector<double>& fr, std::vector<double>& dfr) {
    // Exact derivative using d/dr [r^{-nu} J_nu(k r)] = -k r^{-nu} J_{nu+1}(k r)!
    // So f'(r) = -(2pi)^{-d/2} r^{1-d/2} int dk k^{d/2 + 1} J_{d/2}(k r) f_tilde(k)!
    double nu = 0.5 * d - 1.0;
    double pref = std::pow(2.0 * M_PI, -0.5 * d);
    double dk = k[1] - k[0];
    int Nk = (int)k.size(), Nr = (int)r.size();
    fr.assign(Nr, 0.0);
    dfr.assign(Nr, 0.0);
    // Smooth cosine window on top 10% of k to suppress finite-kmax ringing
    double kmax = k.back();
    for (int ir = 0; ir < Nr; ++ir) {
        double rr = r[ir];
        double acc0 = 0.0, acc1 = 0.0;
        if (rr < 1e-8) continue;
        double rfac = pref * std::pow(rr, -nu);
        for (int ik = 0; ik < Nk; ++ik) {
            double kk = k[ik];
            double win = 1.0;
            if (kk > 0.85 * kmax) {
                double x = (kk - 0.85 * kmax) / (0.15 * kmax);
                win = 0.5 * (1.0 + std::cos(M_PI * x));
            }
            double kd2 = std::pow(kk, 0.5 * d) * fk[ik] * win * dk;
            acc0 += kd2 * std::cyl_bessel_j(nu, kk * rr);
            acc1 -= kd2 * kk * std::cyl_bessel_j(nu + 1.0, kk * rr);
        }
        fr[ir] = rfac * acc0;
        dfr[ir] = rfac * acc1;
    }
}

template<int D>
struct SimND {
    using Vec = std::array<double, D>;
    int N;
    double rho, phi, T, L, halfL, invL, dt;
    std::string mode; // "wca" or "hs"
    int n_exp;
    double rcut, rcut2, rskin, rlist, rlist2;
    std::vector<Vec> pos, pos_ref, force;
    std::vector<std::vector<int>> nlist, nlist_half;
    std::mt19937_64 rng;
    std::normal_distribution<double> N01;
    std::uniform_real_distribution<double> U01;

    // Effective c'(r) tabulated for exact real-space K_offdiag
    double c_dr = 0.005, c_rmax = 0.0;
    std::vector<double> cprime_tab;
    double r_ceff_cut = 1.5;
    std::vector<Vec> pos_ref_feff;
    std::vector<std::vector<int>> nlist_feff;
    double rskin_feff = 0.16;
    bool feff_nl_ready = false;

    SimND(int N_, double phi_, double T_, double dt_, std::string mode_, int n_exp_, uint64_t seed)
        : N(N_), phi(phi_), T(T_), dt(dt_), mode(mode_), n_exp(n_exp_), rng(seed), N01(0.0, 1.0), U01(0.0, 1.0) {
        double v_sphere = unit_sphere_vol(D) * std::pow(0.5, D);
        rho = phi / v_sphere;
        L = std::pow((double)N / rho, 1.0 / D);
        halfL = 0.5 * L;
        invL = 1.0 / L;
        rcut = (mode == "wca") ? std::pow(2.0, 1.0 / n_exp) : 1.0;
        rcut2 = rcut * rcut;
        double rskin_cap = (D >= 5) ? 0.14 : 0.25;
        rskin = std::min(rskin_cap, std::max(0.10, 0.48 * L - rcut));
        rlist = rcut + rskin;
        rlist2 = rlist * rlist;
        pos.resize(N);
        pos_ref.resize(N);
        force.resize(N);
        nlist.resize(N);
        nlist_half.resize(N);
    }

    inline double min_img(double dx) const {
        if (dx > halfL) dx -= L;
        else if (dx < -halfL) dx += L;
        return dx;
    }

    inline void wrap_pos(Vec& p) const {
        for (int a = 0; a < D; ++a) {
            while (p[a] >= L) p[a] -= L;
            while (p[a] < 0.0) p[a] += L;
        }
    }

    void build_nlist() {
        for (int i = 0; i < N; ++i) {
            nlist[i].clear();
            nlist_half[i].clear();
            pos_ref[i] = pos[i];
        }
        for (int i = 0; i < N; ++i) {
            for (int j = i + 1; j < N; ++j) {
                double r2 = 0.0;
                for (int a = 0; a < D; ++a) {
                    double dx = min_img(pos[j][a] - pos[i][a]);
                    r2 += dx * dx;
                }
                if (r2 < rlist2) {
                    nlist[i].push_back(j);
                    nlist[j].push_back(i);
                    nlist_half[i].push_back(j);
                }
            }
        }
    }

    void check_nlist() {
        double maxd2 = 0.0;
        double safe_skin = std::max(0.04, rskin - 0.02);
        double thresh = 0.25 * safe_skin * safe_skin;
        for (int i = 0; i < N; ++i) {
            double d2 = 0.0;
            for (int a = 0; a < D; ++a) {
                double dx = min_img(pos[i][a] - pos_ref[i][a]);
                d2 += dx * dx;
            }
            if (d2 > maxd2) maxd2 = d2;
        }
        if (maxd2 > thresh) build_nlist();
    }

    inline double pair_energy_wca(double r2) const {
        if (r2 >= rcut2) return 0.0;
        double ir2 = 1.0 / r2;
        double irn;
        if (n_exp == 6) { irn = ir2 * ir2 * ir2; }
        else if (n_exp == 12) { double t = ir2 * ir2 * ir2; irn = t * t; }
        else if (n_exp == 18) { double t = ir2 * ir2 * ir2; irn = t * t * t; }
        else if (n_exp == 36) { double t = ir2 * ir2 * ir2; t = t * t * t; irn = t * t; }
        else { irn = std::pow(ir2, 0.5 * n_exp); }
        double ir2n = irn * irn;
        return 4.0 * (ir2n - irn + 0.25);
    }

    // Fast exact canonical pre-equilibration:
    //   - WCA-n: BAOAB Langevin Molecular Dynamics (exact Boltzmann distribution to O(dt_md^2))
    //   - Exact HS: Exact Event-Driven Molecular Dynamics with periodic Andersen thermostat
    // n_pre_eq: MD steps for WCA-n, or collisions-per-particle for exact HS.
    void run_md_equilibration(int n_pre_eq, double& msd_pre_out, double& aux_out) {
        msd_pre_out = 0.0;
        aux_out = 0.0;
        if (n_pre_eq <= 0) return;

        std::vector<Vec> vel(N), disp_pre(N);
        double inv_sqrt_T = std::sqrt(T);
        auto draw_velocities = [&]() {
            Vec vcm; vcm.fill(0.0);
            for (int i = 0; i < N; ++i) {
                for (int a = 0; a < D; ++a) {
                    vel[i][a] = inv_sqrt_T * N01(rng);
                    vcm[a] += vel[i][a];
                }
            }
            for (int a = 0; a < D; ++a) vcm[a] /= N;
            for (int i = 0; i < N; ++i)
                for (int a = 0; a < D; ++a) vel[i][a] -= vcm[a];
        };
        for (int i = 0; i < N; ++i) disp_pre[i].fill(0.0);
        draw_velocities();

        if (mode == "wca") {
            double dt_md = std::min(0.005, 0.032 / std::max(6, n_exp));
            double gamma = 2.0;
            double c1 = std::exp(-gamma * dt_md);
            double c2 = std::sqrt(T * (1.0 - c1 * c1));
            double half_dt = 0.5 * dt_md;
            double U = 0.0, vir = 0.0;
            build_nlist();
            compute_forces_wca(U, vir);

            double Tkin_sum = 0.0;
            int Tkin_cnt = 0;
            for (int st = 0; st < n_pre_eq; ++st) {
                // B
                for (int i = 0; i < N; ++i)
                    for (int a = 0; a < D; ++a) vel[i][a] += half_dt * force[i][a];
                // A
                for (int i = 0; i < N; ++i)
                    for (int a = 0; a < D; ++a) {
                        double dx = half_dt * vel[i][a];
                        pos[i][a] += dx;
                        disp_pre[i][a] += dx;
                    }
                // O
                for (int i = 0; i < N; ++i)
                    for (int a = 0; a < D; ++a) vel[i][a] = c1 * vel[i][a] + c2 * N01(rng);
                // A
                for (int i = 0; i < N; ++i) {
                    for (int a = 0; a < D; ++a) {
                        double dx = half_dt * vel[i][a];
                        pos[i][a] += dx;
                        disp_pre[i][a] += dx;
                    }
                    wrap_pos(pos[i]);
                }
                check_nlist();
                compute_forces_wca(U, vir);
                // B
                for (int i = 0; i < N; ++i)
                    for (int a = 0; a < D; ++a) vel[i][a] += half_dt * force[i][a];

                if (st >= n_pre_eq / 2 && ((st + 1) % 50 == 0)) {
                    double ke = 0.0;
                    for (int i = 0; i < N; ++i)
                        for (int a = 0; a < D; ++a) ke += vel[i][a] * vel[i][a];
                    Tkin_sum += ke / (N * D);
                    Tkin_cnt++;
                }
            }
            double msd = 0.0;
            for (int i = 0; i < N; ++i)
                for (int a = 0; a < D; ++a) msd += disp_pre[i][a] * disp_pre[i][a];
            msd_pre_out = msd / N;
            aux_out = (Tkin_cnt > 0) ? (Tkin_sum / Tkin_cnt) : T;
            build_nlist();
        } else {
            // Fast Asynchronous Neighbor-List Exact Hard-Sphere EDMD with horizon safety & Andersen refresh
            uint64_t target_colls = (uint64_t)n_pre_eq * (uint64_t)N / 2;
            const double INF_T = 1e30;
            std::vector<double> ev_t(N, INF_T), t_part(N, 0.0);
            std::vector<int> partner(N, -1);
            std::vector<std::vector<int>> ed_nl(N);

            double rskin_ed = std::min((D >= 5 ? 0.16 : 0.25), std::max(0.10, 0.48 * L - 1.0));
            double rlist_ed = 1.0 + rskin_ed;
            double rlist_ed2 = rlist_ed * rlist_ed;
            double safe_half_margin = 0.45 * rskin_ed;

            auto advance_part = [&](int i, double t_tgt) {
                double dtp = t_tgt - t_part[i];
                if (dtp != 0.0) {
                    for (int a = 0; a < D; ++a) {
                        double dx = vel[i][a] * dtp;
                        pos[i][a] += dx;
                        disp_pre[i][a] += dx;
                    }
                    wrap_pos(pos[i]);
                    t_part[i] = t_tgt;
                }
            };

            auto coll_dt_async = [&](int i, int j, double t_ref) -> double {
                double dti = t_ref - t_part[i];
                double dtj = t_ref - t_part[j];
                double r2 = 0.0, v2 = 0.0, b = 0.0;
                for (int a = 0; a < D; ++a) {
                    double dr = (pos[j][a] + vel[j][a] * dtj) - (pos[i][a] + vel[i][a] * dti);
                    while (dr > halfL) dr -= L;
                    while (dr < -halfL) dr += L;
                    double dv = vel[j][a] - vel[i][a];
                    r2 += dr * dr;
                    v2 += dv * dv;
                    b += dr * dv;
                }
                if (b >= 0.0 || v2 <= 1e-30) return INF_T;
                double c = r2 - 1.0;
                if (c < 0.0) c = 0.0;
                double disc = b * b - v2 * c;
                if (disc <= 0.0) return INF_T;
                double t_hit = (-b - std::sqrt(disc)) / v2;
                return (t_hit < 0.0) ? 0.0 : t_hit;
            };

            double t_cur = 0.0;
            double v_max = 1.0;
            auto update_vmax = [&]() {
                v_max = 1e-6;
                for (int i = 0; i < N; ++i) {
                    double v2 = 0.0;
                    for (int a = 0; a < D; ++a) v2 += vel[i][a] * vel[i][a];
                    double vn = std::sqrt(v2);
                    if (vn > v_max) v_max = vn;
                }
            };
            auto rebuild_all = [&]() {
                for (int i = 0; i < N; ++i) {
                    advance_part(i, t_cur);
                    ed_nl[i].clear();
                    ev_t[i] = INF_T;
                    partner[i] = -1;
                }
                for (int i = 0; i < N; ++i) {
                    const auto& pi = pos[i];
                    for (int j = i + 1; j < N; ++j) {
                        const auto& pj = pos[j];
                        double r2 = 0.0;
                        for (int a = 0; a < D; ++a) {
                            double dr = min_img(pj[a] - pi[a]);
                            r2 += dr * dr;
                        }
                        if (r2 < rlist_ed2) {
                            ed_nl[i].push_back(j);
                            ed_nl[j].push_back(i);
                            double dtc = coll_dt_async(i, j, t_cur);
                            if (dtc < INF_T) {
                                double te = t_cur + dtc;
                                if (te < ev_t[i]) { ev_t[i] = te; partner[i] = j; }
                                if (te < ev_t[j]) { ev_t[j] = te; partner[j] = i; }
                            }
                        }
                    }
                }
            };
            auto recompute_one = [&](int i) {
                ev_t[i] = INF_T; partner[i] = -1;
                for (int j : ed_nl[i]) {
                    double dtc = coll_dt_async(i, j, t_cur);
                    if (dtc < INF_T) {
                        double te = t_cur + dtc;
                        if (te < ev_t[i]) { ev_t[i] = te; partner[i] = j; }
                        if (te < ev_t[j]) { ev_t[j] = te; partner[j] = i; }
                    }
                }
            };

            update_vmax();
            rebuild_all();
            double max_disp = 0.0;
            uint64_t n_coll = 0;
            int n_hor = 0;
            double vir_coll = 0.0, t_vir_start = 0.0;
            bool vir_started = false;

            while (n_coll < target_colls) {
                int im = 0;
                double tmin = ev_t[0];
                for (int k = 1; k < N; ++k) {
                    if (ev_t[k] < tmin) { tmin = ev_t[k]; im = k; }
                }
                int jm = partner[im];
                double dt_ev = tmin - t_cur;
                double dt_lim = std::max(0.0, (safe_half_margin - max_disp) / v_max);

                if (jm < 0 || dt_ev >= dt_lim) {
                    t_cur += dt_lim;
                    for (int k = 0; k < N; ++k) advance_part(k, t_cur);
                    n_hor++;
                    if (n_hor % 5 == 0) { draw_velocities(); update_vmax(); }
                    max_disp = 0.0;
                    rebuild_all();
                    continue;
                }

                // Advance ONLY colliding pair (im, jm) to tmin
                if (dt_ev > 0.0) {
                    max_disp += v_max * dt_ev;
                    t_cur = tmin;
                }
                advance_part(im, t_cur);
                advance_part(jm, t_cur);

                // Exact elastic collision of (im, jm)
                Vec dr;
                double r2 = 0.0, b = 0.0;
                for (int a = 0; a < D; ++a) {
                    dr[a] = min_img(pos[jm][a] - pos[im][a]);
                    r2 += dr[a] * dr[a];
                    b += dr[a] * (vel[jm][a] - vel[im][a]);
                }
                if (b < 0.0 && r2 > 1e-12) {
                    double fac = b / r2;
                    for (int a = 0; a < D; ++a) {
                        vel[im][a] += fac * dr[a];
                        vel[jm][a] -= fac * dr[a];
                    }
                    if (!vir_started && n_coll >= target_colls / 2) {
                        vir_started = true;
                        t_vir_start = t_cur;
                        vir_coll = 0.0;
                    }
                    if (vir_started) vir_coll += -b;
                }
                // Guard tiny numerical roundoff overlap (< 1.0)
                if (r2 < 1.0) {
                    double r = std::sqrt(std::max(1e-12, r2));
                    double push = 0.5 * (1.0 + 1e-12 - r) / r;
                    for (int a = 0; a < D; ++a) {
                        pos[im][a] -= push * dr[a];
                        pos[jm][a] += push * dr[a];
                    }
                    wrap_pos(pos[im]);
                    wrap_pos(pos[jm]);
                }
                for (int idx : {im, jm}) {
                    double v2 = 0.0;
                    for (int a = 0; a < D; ++a) v2 += vel[idx][a] * vel[idx][a];
                    double vn = std::sqrt(v2);
                    if (vn > v_max) v_max = vn;
                }
                n_coll++;

                // Recompute collision events for im, jm, and any neighbor whose partner was im or jm
                std::vector<int> affected = {im, jm};
                for (int k : ed_nl[im]) {
                    if (k != jm && (partner[k] == im || partner[k] == jm)) affected.push_back(k);
                }
                for (int k : ed_nl[jm]) {
                    if (k != im && (partner[k] == im || partner[k] == jm)) {
                        if (std::find(affected.begin(), affected.end(), k) == affected.end()) affected.push_back(k);
                    }
                }
                for (int k : affected) recompute_one(k);
            }

            // Synchronize all particles to t_cur
            for (int k = 0; k < N; ++k) advance_part(k, t_cur);

            // Final strict zero-overlap verification
            for (int it = 0; it < 20; ++it) {
                int ov = 0;
                for (int i = 0; i < N; ++i) {
                    for (int j = i + 1; j < N; ++j) {
                        Vec dr; double r2 = 0.0;
                        for (int a = 0; a < D; ++a) { dr[a] = min_img(pos[j][a] - pos[i][a]); r2 += dr[a] * dr[a]; }
                        if (r2 < 1.0) {
                            ov++;
                            double r = std::sqrt(std::max(1e-12, r2));
                            double push = 0.5 * (1.0 + 1e-11 - r) / r;
                            for (int a = 0; a < D; ++a) { pos[i][a] -= push * dr[a]; pos[j][a] += push * dr[a]; }
                            wrap_pos(pos[i]); wrap_pos(pos[j]);
                        }
                    }
                }
                if (ov == 0) break;
            }
            double msd = 0.0;
            for (int i = 0; i < N; ++i)
                for (int a = 0; a < D; ++a) msd += disp_pre[i][a] * disp_pre[i][a];
            msd_pre_out = msd / N;
            double dt_vir = std::max(1e-12, t_cur - t_vir_start);
            aux_out = 1.0 + vir_coll / (N * D * T * dt_vir); // exact EDMD Z!
            build_nlist();
        }
    }

    // Overlap-free random initialization by gradual diameter inflation with soft-sphere relaxation
    void init_config() {
        for (int i = 0; i < N; ++i)
            for (int a = 0; a < D; ++a) pos[i][a] = L * U01(rng);

        // Inflate effective diameter from 0.2 to target (1.02 for HS, rcut for WCA) via harmonic repulsion
        double d_target = (mode == "hs") ? 1.005 : std::max(1.0, 0.98 * rcut);
        int n_stages = 25;
        for (int st = 1; st <= n_stages; ++st) {
            double diam = 0.2 + (d_target - 0.2) * (double)st / n_stages;
            double diam2 = diam * diam;
            int n_relax = (st == n_stages) ? 120 : 25;
            for (int it = 0; it < n_relax; ++it) {
                for (int i = 0; i < N; ++i) force[i].fill(0.0);
                int overlaps = 0;
                for (int i = 0; i < N; ++i) {
                    for (int j = i + 1; j < N; ++j) {
                        Vec dr;
                        double r2 = 0.0;
                        for (int a = 0; a < D; ++a) {
                            dr[a] = min_img(pos[i][a] - pos[j][a]);
                            r2 += dr[a] * dr[a];
                        }
                        if (r2 < diam2) {
                            overlaps++;
                            double r = std::sqrt(std::max(1e-12, r2));
                            double fmag = 2.0 * (diam - r) / r;
                            for (int a = 0; a < D; ++a) {
                                force[i][a] += fmag * dr[a];
                                force[j][a] -= fmag * dr[a];
                            }
                        }
                    }
                }
                if (overlaps == 0) break;
                double step = 0.15;
                for (int i = 0; i < N; ++i) {
                    double fn2 = 0.0;
                    for (int a = 0; a < D; ++a) fn2 += force[i][a] * force[i][a];
                    double scale = (fn2 > 0.0) ? std::min(step, 0.15 / std::sqrt(fn2)) : 0.0;
                    for (int a = 0; a < D; ++a) pos[i][a] += scale * force[i][a] + 0.005 * N01(rng);
                    wrap_pos(pos[i]);
                }
            }
        }
        // Final strict HS overlap check if mode == "hs"
        if (mode == "hs") {
            for (int it = 0; it < 500; ++it) {
                int ov = 0;
                for (int i = 0; i < N; ++i) {
                    for (int j = i + 1; j < N; ++j) {
                        Vec dr; double r2 = 0.0;
                        for (int a = 0; a < D; ++a) { dr[a] = min_img(pos[i][a] - pos[j][a]); r2 += dr[a] * dr[a]; }
                        if (r2 < 1.0) {
                            ov++;
                            double r = std::sqrt(std::max(1e-12, r2));
                            double push = 0.51 * (1.0 - r) / r;
                            for (int a = 0; a < D; ++a) { pos[i][a] += push * dr[a]; pos[j][a] -= push * dr[a]; }
                            wrap_pos(pos[i]); wrap_pos(pos[j]);
                        }
                    }
                }
                if (ov == 0) break;
            }
        }
        build_nlist();
    }

    // Compute WCA-n forces, potential energy U, and virial sum r.F
    void compute_forces_wca(double& U_out, double& vir_out) {
        for (int i = 0; i < N; ++i) force[i].fill(0.0);
        U_out = 0.0;
        vir_out = 0.0;
        for (int i = 0; i < N; ++i) {
            const auto& pi = pos[i];
            for (int j : nlist_half[i]) {
                const auto& pj = pos[j];
                Vec dr; double r2 = 0.0;
                for (int a = 0; a < D; ++a) {
                    dr[a] = min_img(pi[a] - pj[a]);
                    r2 += dr[a] * dr[a];
                }
                if (r2 < rcut2) {
                    double ir2 = 1.0 / r2;
                    // Fast integer-power for n_exp = 6, 12, 18, 36
                    double irn;
                    if (n_exp == 6) { irn = ir2 * ir2 * ir2; }
                    else if (n_exp == 12) { double t = ir2 * ir2 * ir2; irn = t * t; }
                    else if (n_exp == 18) { double t = ir2 * ir2 * ir2; irn = t * t * t; }
                    else if (n_exp == 36) { double t = ir2 * ir2 * ir2; t = t * t * t; irn = t * t; }
                    else { irn = std::pow(ir2, 0.5 * n_exp); }
                    double ir2n = irn * irn;
                    U_out += 4.0 * (ir2n - irn + 0.25);
                    double f_over_r = 4.0 * n_exp * (2.0 * ir2n - irn) * ir2;
                    vir_out += f_over_r * r2;
                    for (int a = 0; a < D; ++a) {
                        double fa = f_over_r * dr[a];
                        force[i][a] += fa;
                        force[j][a] -= fa;
                    }
                }
            }
        }
    }

    // One overdamped BD step (WCA: Euler-Maruyama; HS: small-step Brownian MC with exact no-overlap)
    // Track unwrapped displacements in disp[]
    double step_bd(std::vector<Vec>& disp, double& U_out, double& vir_out) {
        if (mode == "wca") {
            check_nlist();
            compute_forces_wca(U_out, vir_out);
            double s_noise = std::sqrt(2.0 * dt); // D0 = 1, zeta = T => rdot = (D0/T)*F + xi, <xi^2>=2 D0 dt
            double invT = 1.0 / T;
            for (int i = 0; i < N; ++i) {
                for (int a = 0; a < D; ++a) {
                    double dx = (invT * force[i][a]) * dt + s_noise * N01(rng);
                    pos[i][a] += dx;
                    disp[i][a] += dx;
                }
                wrap_pos(pos[i]);
            }
            return 1.0;
        } else {
            // Hard-sphere Brownian MC: Gaussian proposal with sigma = sqrt(2 D0 dt)
            check_nlist();
            double s_noise = std::sqrt(2.0 * dt);
            int acc = 0;
            for (int i = 0; i < N; ++i) {
                Vec trial, dx;
                for (int a = 0; a < D; ++a) {
                    dx[a] = s_noise * N01(rng);
                    trial[a] = pos[i][a] + dx[a];
                }
                wrap_pos(trial);
                bool ok = true;
                for (int j : nlist[i]) {
                    const auto& pj = pos[j];
                    double r2 = 0.0;
                    for (int a = 0; a < D; ++a) {
                        double dxa = min_img(trial[a] - pj[a]);
                        r2 += dxa * dxa;
                    }
                    if (r2 < 1.0) { ok = false; break; }
                }
                if (ok) {
                    pos[i] = trial;
                    for (int a = 0; a < D; ++a) disp[i][a] += dx[a];
                    acc++;
                }
            }
            U_out = 0.0; vir_out = 0.0;
            return (double)acc / N;
        }
    }

    // Generate wavevector shells (integer vectors n in Z^D, k = (2pi/L)*n)
    // For high D, sample cleanly up to M_per_shell distinct vectors per shell to keep O(1) cost!
    struct KShell {
        double k_mean;
        std::vector<Vec> kvecs;
        std::vector<std::array<int, D>> ivecs;
    };

    std::vector<KShell> build_kshells(const std::vector<double>& k_targets, double dk_half, int max_per_shell) {
        std::vector<KShell> shells(k_targets.size());
        double dk_box = 2.0 * M_PI / L;
        for (size_t s = 0; s < k_targets.size(); ++s) {
            double kt = k_targets[s];
            int nmax = (int)std::ceil((kt + dk_half) / dk_box) + 1;
            // For D=3, enumerate directly if nmax <= 10; for higher D or larger nmax, random integer vectors in shell
            std::vector<std::array<int, D>> found;
            if (D == 3 && nmax <= 8) {
                for (int ix = -nmax; ix <= nmax; ++ix)
                for (int iy = -nmax; iy <= nmax; ++iy)
                for (int iz = 0; iz <= nmax; ++iz) {
                    if (ix == 0 && iy == 0 && iz == 0) continue;
                    double kk = dk_box * std::sqrt((double)(ix*ix + iy*iy + iz*iz));
                    if (std::fabs(kk - kt) <= dk_half) {
                        std::array<int, D> v; v[0]=ix; v[1]=iy; v[2]=iz;
                        found.push_back(v);
                    }
                }
            } else {
                // Sample isotropic directions and snap to nearest integer lattice vector on shell
                std::mt19937_64 krng(12345 + s * 997 + D * 31);
                std::normal_distribution<double> gn(0.0, 1.0);
                double rad = kt / dk_box;
                int tries = 0;
                while ((int)found.size() < max_per_shell * 3 && tries < 200000) {
                    tries++;
                    Vec g; double norm = 0.0;
                    for (int a = 0; a < D; ++a) { g[a] = gn(krng); norm += g[a] * g[a]; }
                    norm = std::sqrt(norm);
                    std::array<int, D> iv;
                    int n2 = 0;
                    for (int a = 0; a < D; ++a) {
                        iv[a] = (int)std::llround(rad * g[a] / norm);
                        n2 += iv[a] * iv[a];
                    }
                    if (n2 == 0) continue;
                    // Canonical sign (first nonzero > 0)
                    for (int a = 0; a < D; ++a) {
                        if (iv[a] != 0) { if (iv[a] < 0) for (int b = 0; b < D; ++b) iv[b] = -iv[b]; break; }
                    }
                    double kk = dk_box * std::sqrt((double)n2);
                    if (std::fabs(kk - kt) <= dk_half) {
                        if (std::find(found.begin(), found.end(), iv) == found.end()) found.push_back(iv);
                    }
                }
            }
            // Shuffle and take up to max_per_shell
            std::mt19937_64 srng(777 + s);
            std::shuffle(found.begin(), found.end(), srng);
            if ((int)found.size() > max_per_shell) found.resize(max_per_shell);
            double km = 0.0;
            for (auto& iv : found) {
                Vec kv; double k2 = 0.0;
                for (int a = 0; a < D; ++a) { kv[a] = dk_box * iv[a]; k2 += kv[a] * kv[a]; }
                km += std::sqrt(k2);
                shells[s].kvecs.push_back(kv);
                shells[s].ivecs.push_back(iv);
            }
            shells[s].k_mean = found.empty() ? kt : (km / found.size());
        }
        return shells;
    }

    void build_feff_nlist() {
        double rf = r_ceff_cut + rskin_feff;
        double rf2 = rf * rf;
        pos_ref_feff = pos;
        nlist_feff.assign(N, {});
        for (int i = 0; i < N; ++i) {
            const auto& pi = pos[i];
            for (int j = i + 1; j < N; ++j) {
                const auto& pj = pos[j];
                double r2 = 0.0;
                for (int a = 0; a < D; ++a) {
                    double dx = min_img(pj[a] - pi[a]);
                    r2 += dx * dx;
                }
                if (r2 < rf2) nlist_feff[i].push_back(j);
            }
        }
        feff_nl_ready = true;
    }

    void check_feff_nlist() {
        if (!feff_nl_ready) { build_feff_nlist(); return; }
        double thresh = 0.25 * (rskin_feff - 0.02) * (rskin_feff - 0.02);
        double maxd2 = 0.0;
        for (int i = 0; i < N; ++i) {
            double d2 = 0.0;
            for (int a = 0; a < D; ++a) {
                double dx = min_img(pos[i][a] - pos_ref_feff[i][a]);
                d2 += dx * dx;
            }
            if (d2 > maxd2) maxd2 = d2;
        }
        if (maxd2 > thresh) build_feff_nlist();
    }

    // Compute exact real-space effective force F_l^eff = sum_{j!=l} r_hat_{jl} c'(r_{jl})
    void compute_feff(std::vector<Vec>& feff) {
        for (int i = 0; i < N; ++i) feff[i].fill(0.0);
        double rmax2 = r_ceff_cut * r_ceff_cut;
        int ntab = (int)cprime_tab.size();
        const auto& nl_use = (r_ceff_cut <= rlist + 1e-9) ? nlist_half : (check_feff_nlist(), nlist_feff);
        for (int i = 0; i < N; ++i) {
            const auto& pi = pos[i];
            for (int j : nl_use[i]) {
                const auto& pj = pos[j];
                Vec dr; double r2 = 0.0;
                for (int a = 0; a < D; ++a) {
                    dr[a] = min_img(pj[a] - pi[a]);
                    r2 += dr[a] * dr[a];
                }
                if (r2 < rmax2 && r2 > 1e-12) {
                    double r = std::sqrt(r2);
                    double u = r / c_dr - 0.5;
                    double cp = 0.0;
                    if (u >= 0.0 && u < ntab - 1) {
                        int idx = (int)u;
                        cp = cprime_tab[idx] + (u - idx) * (cprime_tab[idx + 1] - cprime_tab[idx]);
                    }
                    double fac = cp / r;
                    for (int a = 0; a < D; ++a) {
                        feff[i][a] += fac * dr[a];
                        feff[j][a] -= fac * dr[a];
                    }
                }
            }
        }
    }
};

template<int D>
void run_dimension(int N, double phi, double T, double dt, const std::string& mode, int n_exp,
                   int n_eq_steps, int n_stat_samples, int stat_stride,
                   int n_traj, int max_lag_steps, uint64_t seed, const std::string& prefix,
                   int origin_stride = 0, int n_target_kvecs = 32, int n_pre_eq = 0) {
    printf("=== Running d=%d | mode=%s (n=%d) | N=%d | phi=%.4f | T=%.2f | dt=%.2e ===\n",
           D, mode.c_str(), n_exp, N, phi, T, dt);
    SimND<D> sim(N, phi, T, dt, mode, n_exp, seed);
    double d_eff = (mode == "wca") ? compute_deff_wca(n_exp, T) : 1.0;
    double phi_eff = phi * std::pow(d_eff, D);
    printf("  rho=%.5f, L=%.4f, d_eff=%.5f, phi_eff=%.5f, rcut=%.4f, rlist=%.4f\n",
           sim.rho, sim.L, d_eff, phi_eff, sim.rcut, sim.rlist);
    fflush(stdout);

    sim.init_config();
    double msd_pre = 0.0, aux_pre = 0.0;
    if (n_pre_eq > 0) {
        sim.run_md_equilibration(n_pre_eq, msd_pre, aux_pre);
        if (mode == "wca") {
            double U_md = 0.0, vir_md = 0.0;
            sim.compute_forces_wca(U_md, vir_md);
            printf("  MD pre-equilibration (%d BAOAB steps): MSD_pre=%.4f, T_kin=%.4f, U/N=%.4f, Z=%.4f\n",
                   n_pre_eq, msd_pre, aux_pre, U_md / N, 1.0 + vir_md / (D * N * T));
        } else {
            printf("  EDMD pre-equilibration (%d coll/part): MSD_pre=%.4f, Z_edmd=%.4f\n",
                   n_pre_eq, msd_pre, aux_pre);
        }
        fflush(stdout);
    }

    std::vector<typename SimND<D>::Vec> disp(N);
    for (int i = 0; i < N; ++i) disp[i].fill(0.0);

    // 1. Brownian dynamics equilibration
    double U = 0, vir = 0, acc_sum = 0;
    for (int st = 0; st < n_eq_steps; ++st) {
        acc_sum += sim.step_bd(disp, U, vir);
    }
    double msd_eq = 0.0;
    for (int i = 0; i < N; ++i) for (int a = 0; a < D; ++a) msd_eq += disp[i][a] * disp[i][a];
    msd_eq /= N;
    printf("  Equilibration (%d steps, t=%.3f): MSD_eq=%.4f, U/N=%.4f, Z=%.4f, acc=%.4f\n",
           n_eq_steps, n_eq_steps * dt, msd_eq, U / N, 1.0 + vir / (D * N * T),
           n_eq_steps > 0 ? acc_sum / n_eq_steps : 1.0);
    fflush(stdout);

    // 2. Pass 1: High-statistics static structure g(r), S(k)
    double dr_g = 0.005;
    double rmax_g = 0.5 * sim.L;
    int Nr_g = (int)(rmax_g / dr_g);
    std::vector<double> g_hist(Nr_g, 0.0);

    // k-shells for S(k) and F(k, t): cover k from ~2pi/L to 24.0
    int Nk_shells = 48;
    double k_lo = std::max(1.5, 2.0 * M_PI / sim.L);
    double k_hi = (D == 3) ? 22.0 : (D == 4 ? 22.0 : (D == 5 ? 24.0 : 26.0));
    std::vector<double> k_targets(Nk_shells);
    for (int s = 0; s < Nk_shells; ++s) k_targets[s] = k_lo + (k_hi - k_lo) * s / (Nk_shells - 1);
    double dk_half = 0.5 * (k_hi - k_lo) / (Nk_shells - 1);
    auto shells = sim.build_kshells(k_targets, dk_half, 10);
    std::vector<double> Sk_sim(Nk_shells, 0.0);
    double Z_acc = 0.0, U_acc = 0.0;

    for (int is = 0; is < n_stat_samples; ++is) {
        for (int st = 0; st < stat_stride; ++st) sim.step_bd(disp, U, vir);
        Z_acc += 1.0 + vir / (D * N * T);
        U_acc += U / N;
        // g(r)
        for (int i = 0; i < N; ++i) {
            for (int j = i + 1; j < N; ++j) {
                double r2 = 0.0;
                for (int a = 0; a < D; ++a) { double dx = sim.min_img(sim.pos[j][a] - sim.pos[i][a]); r2 += dx * dx; }
                if (r2 < rmax_g * rmax_g) {
                    int b = (int)(std::sqrt(r2) / dr_g);
                    if (b < Nr_g) g_hist[b] += 2.0;
                }
            }
        }
        // S(k)
        for (int s = 0; s < Nk_shells; ++s) {
            if (shells[s].kvecs.empty()) continue;
            double acc = 0.0;
            for (const auto& kv : shells[s].kvecs) {
                double cr = 0.0, ci = 0.0;
                for (int i = 0; i < N; ++i) {
                    double kr = 0.0;
                    for (int a = 0; a < D; ++a) kr += kv[a] * sim.pos[i][a];
                    cr += std::cos(kr); ci += std::sin(kr);
                }
                acc += (cr * cr + ci * ci) / N;
            }
            Sk_sim[s] += acc / shells[s].kvecs.size();
        }
    }
    double Z_mean = Z_acc / n_stat_samples;
    double U_mean = U_acc / n_stat_samples;
    std::vector<double> r_g(Nr_g), g_r(Nr_g), h_r(Nr_g);
    double V_unit = unit_sphere_vol(D);
    double g_max = 0.0, r_gmax = 1.0;
    for (int b = 0; b < Nr_g; ++b) {
        double r0 = b * dr_g, r1 = (b + 1) * dr_g;
        r_g[b] = 0.5 * (r0 + r1);
        double shell_vol = V_unit * (std::pow(r1, D) - std::pow(r0, D));
        g_r[b] = g_hist[b] / (n_stat_samples * (double)N * sim.rho * shell_vol);
        h_r[b] = g_r[b] - 1.0;
        if (r_g[b] < 1.3 && g_r[b] > g_max) { g_max = g_r[b]; r_gmax = r_g[b]; }
    }
    for (int s = 0; s < Nk_shells; ++s) Sk_sim[s] /= n_stat_samples;

    // Exact OZ inversion using smooth g(r) Hankel transform S_hank(k) for k >= 6 (avoiding noisy Pass-1 S_sim spikes
    // that would otherwise ring in c'(r) via q^{d/2} in d=5,6), blended with S_sim(k) only at low k <= 4 where finite-L
    // h(r) truncation can undershoot!
    int Nk_oz = 1000;
    double kmax_oz = 80.0;
    std::vector<double> k_oz(Nk_oz);
    for (int i = 0; i < Nk_oz; ++i) k_oz[i] = (i + 0.5) * (kmax_oz / Nk_oz);
    std::vector<double> hk_oz, ck_oz(Nk_oz), Sk_oz(Nk_oz);
    std::vector<double> h_win = h_r;
    for (int b = 0; b < Nr_g; ++b) {
        if (r_g[b] > 0.85 * rmax_g) {
            double x = (r_g[b] - 0.85 * rmax_g) / (0.15 * rmax_g);
            h_win[b] *= 0.5 * (1.0 + std::cos(M_PI * x));
        }
    }
    hankel_forward(D, r_g, h_win, k_oz, hk_oz);
    // Collect valid (k_mean, S_sim) pairs
    std::vector<double> ks_valid, Ss_valid;
    for (int s = 0; s < Nk_shells; ++s) {
        if (!shells[s].kvecs.empty()) { ks_valid.push_back(shells[s].k_mean); Ss_valid.push_back(Sk_sim[s]); }
    }
    auto interp_Ssim = [&](double kk) -> double {
        if (ks_valid.empty()) return 1.0;
        if (kk <= ks_valid.front()) return Ss_valid.front();
        if (kk >= ks_valid.back()) return 1.0;
        auto it = std::upper_bound(ks_valid.begin(), ks_valid.end(), kk);
        int idx = (int)(it - ks_valid.begin()) - 1;
        double f = (kk - ks_valid[idx]) / (ks_valid[idx + 1] - ks_valid[idx]);
        return Ss_valid[idx] + f * (Ss_valid[idx + 1] - Ss_valid[idx]);
    };
    // Find main peak of S(k) from smooth g(r)-Hankel transform S_hank(k) in [5.5, 11.5]
    double S_peak = 0.0, k_peak = 7.0;
    for (int i = 0; i < Nk_oz; ++i) {
        double s_h = 1.0 + sim.rho * hk_oz[i];
        if (k_oz[i] > 5.5 && k_oz[i] < 11.5 && s_h > S_peak) {
            S_peak = s_h; k_peak = k_oz[i];
        }
    }
    // Blend S_sim(k) at low k <= 0.78*k_peak (preventing finite-L h(r) Gibbs undershoot below the main peak!)
    // with smooth S_hank(k) for all k >= 0.92*k_peak (eliminating high-k sampling noise in c'(r)!)
    double k_b1 = 0.78 * k_peak;
    double k_b2 = 0.92 * k_peak;
    double s_min_sim = 1.0;
    for (size_t j = 0; j < ks_valid.size(); ++j) {
        if (ks_valid[j] < k_peak && Ss_valid[j] > 0.0) s_min_sim = std::min(s_min_sim, Ss_valid[j]);
    }
    double s_floor = std::max(0.03, 0.7 * s_min_sim);
    for (int i = 0; i < Nk_oz; ++i) {
        double kk = k_oz[i];
        double s_h = 1.0 + sim.rho * hk_oz[i];
        double s_m = interp_Ssim(kk);
        double s_bl;
        if (kk <= k_b1) s_bl = s_m;
        else if (kk <= k_b2) {
            double w = 0.5 * (1.0 + std::cos(M_PI * (kk - k_b1) / (k_b2 - k_b1)));
            s_bl = w * s_m + (1.0 - w) * s_h;
        } else s_bl = s_h;
        Sk_oz[i] = std::max(s_floor, s_bl);
        ck_oz[i] = (1.0 - 1.0 / Sk_oz[i]) / sim.rho;
    }
    printf("  Statics: Z=%.4f, U/N=%.4f, g_max=%.4f (at r=%.3f), S_max=%.4f (at k=%.3f)\n",
           Z_mean, U_mean, g_max, r_gmax, S_peak, k_peak);
    std::vector<double> cr_oz, cprime_oz;
    hankel_inverse_and_deriv(D, k_oz, ck_oz, r_g, cr_oz, cprime_oz);

    // Truncate cprime_tab cleanly beyond r_ceff_cut = min(0.48*L, 1.5) where c(r) vanishes
    sim.c_dr = dr_g;
    sim.c_rmax = rmax_g;
    sim.r_ceff_cut = std::min(0.48 * sim.L, 1.5);
    sim.cprime_tab = cprime_oz;

    // Save statics
    {
        FILE* fp = std::fopen((prefix + "_gr_cr.csv").c_str(), "w");
        std::fprintf(fp, "r,g_r,c_r,cprime_r\n");
        for (int b = 0; b < Nr_g; ++b) std::fprintf(fp, "%.5f,%.6e,%.6e,%.6e\n", r_g[b], g_r[b], cr_oz[b], cprime_oz[b]);
        std::fclose(fp);
        FILE* fs = std::fopen((prefix + "_Sk.csv").c_str(), "w");
        std::fprintf(fs, "k,S_sim,S_oz,c_oz\n");
        for (int s = 0; s < Nk_shells; ++s) {
            if (shells[s].kvecs.empty()) continue;
            double kk = shells[s].k_mean;
            int idx = std::min(Nk_oz - 1, std::max(0, (int)(kk / (kmax_oz / Nk_oz))));
            std::fprintf(fs, "%.5f,%.6e,%.6e,%.6e\n", kk, Sk_sim[s], Sk_oz[idx], ck_oz[idx]);
        }
        std::fclose(fs);
    }

    // Build two dedicated high-statistics target shells: k1 = k_peak, k2 = 1.45 * k_peak (or ~10)
    double k1_t = k_peak, k2_t = 1.45 * k_peak;
    auto target_shells = sim.build_kshells({k1_t, k2_t}, 0.25, n_target_kvecs);
    double k_tgt[2] = {target_shells[0].k_mean, target_shells[1].k_mean};
    double S_tgt[2], rhoc_tgt[2];
    for (int t = 0; t < 2; ++t) {
        // Measure high-precision S(k_tgt) directly during production, initialize with OZ estimate
        int idx = std::min(Nk_oz - 1, std::max(0, (int)(k_tgt[t] / (kmax_oz / Nk_oz))));
        S_tgt[t] = Sk_oz[idx];
        rhoc_tgt[t] = 1.0 - 1.0 / S_tgt[t];
    }
    // Better: compute exact S_tgt[t] directly from Pass 1? We'll measure exact S_tgt[t] and <rho_k^* A_k^eff> during production trajectories!

    // Build quasi-logarithmic lag schedule (steps from 0 to max_lag_steps)
    std::vector<int> lag_steps;
    lag_steps.push_back(0);
    if (origin_stride > 0) {
        // Fine short-time resolution plus clean multiples of 10 at longer lags so overlapping origins share step evaluations!
        for (int s : {1, 2, 4, 6, 8, 10, 14, 20}) if (s <= max_lag_steps) lag_steps.push_back(s);
        double cur = 20.0;
        while ((int)std::round(cur) < max_lag_steps) {
            cur *= 1.15;
            int si = 10 * (int)std::round(cur / 10.0);
            if (si > lag_steps.back() && si <= max_lag_steps) lag_steps.push_back(si);
        }
    } else {
        for (int s = 1; s <= std::min(20, max_lag_steps); ++s) lag_steps.push_back(s);
        double cur = 20.0;
        while ((int)std::round(cur) < max_lag_steps) {
            cur *= 1.12;
            int si = (int)std::round(cur);
            if (si > lag_steps.back() && si <= max_lag_steps) lag_steps.push_back(si);
        }
    }
    if (lag_steps.back() != max_lag_steps) lag_steps.push_back(max_lag_steps);
    int Nlag = (int)lag_steps.size();
    printf("  Production: %d trajectories, max_lag=%d steps (tmax=%.4f), %d log-spaced lags, k1=%.3f (%zu vecs), k2=%.3f (%zu vecs)\n",
           n_traj, max_lag_steps, max_lag_steps * dt, Nlag,
           k_tgt[0], target_shells[0].kvecs.size(), k_tgt[1], target_shells[1].kvecs.size());
    fflush(stdout);

    // Accumulators over trajectories
    std::vector<double> msd_acc(Nlag, 0.0);
    std::vector<std::vector<double>> F_q_acc(Nk_shells, std::vector<double>(Nlag, 0.0));
    std::vector<std::vector<double>> Fs_q_acc(Nk_shells, std::vector<double>(Nlag, 0.0));
    int n_fs_q_origins = 0;

    // Target shell (t=0,1) accumulators:
    // Store raw correlators: <rho* rho>, <rho* h>, <h* rho>, <h* h>, <A* A>, <rho* A>, <A* rho>, Fs
    // From these, we can compute EXACT K_Omega, W, K_offdiag_rr, K_offdiag_orth with EXACT measured S(k_tgt)!
    struct TargetAcc {
        std::vector<double> rr, rh, hr, hh, AA, rA, Ar, Fs;
        void init(int n) {
            rr.assign(n, 0.0); rh.assign(n, 0.0); hr.assign(n, 0.0); hh.assign(n, 0.0);
            AA.assign(n, 0.0); rA.assign(n, 0.0); Ar.assign(n, 0.0); Fs.assign(n, 0.0);
        }
    } tacc[2];
    tacc[0].init(Nlag); tacc[1].init(Nlag);

    // Bond-aligned pair correlation R_par(t), R_perp(t), R_avg(t) at k1 = k_peak (Cang 2026)
    std::vector<double> bond_par_acc(Nlag, 0.0), bond_perp_acc(Nlag, 0.0), bond_cnt_acc(Nlag, 0.0);
    // Diagonal 4-point factorization test: < |rho_{q}(0)|^2 |rho_{k-q}(0)|^2 ... > -> Re <rho_q*(0) rho_{k-q}*(0) rho_q(t) rho_{k-q}(t)> / (F(q,t) F(|k-q|,t))
    // Pick 30 random pairs (q, k1 - q) with |q| ~ k_peak!
    struct QPair { typename SimND<D>::Vec q1, q2; };
    std::vector<QPair> qpairs;
    {
        int nk1 = (int)target_shells[0].kvecs.size();
        for (int a = 0; a < std::min(nk1, 12); ++a) {
            for (int b = a + 1; b < std::min(nk1, 12); ++b) {
                if ((int)qpairs.size() >= 30) break;
                typename SimND<D>::Vec q2;
                for (int d = 0; d < D; ++d) q2[d] = target_shells[0].kvecs[a][d] - target_shells[0].kvecs[b][d];
                qpairs.push_back({target_shells[0].kvecs[b], q2});
            }
        }
    }
    std::vector<std::vector<double>> diag4_num_q(qpairs.size(), std::vector<double>(Nlag, 0.0));
    std::vector<std::vector<double>> diag4_c1_q(qpairs.size(), std::vector<double>(Nlag, 0.0));
    std::vector<std::vector<double>> diag4_c2_q(qpairs.size(), std::vector<double>(Nlag, 0.0));
    double S3_ratio_sum = 0.0; int S3_cnt = 0; // static convolution test S^(3) / (S1 S2 S3)

    std::vector<typename SimND<D>::Vec> feff(N), pos0(N), disp0(N);

    // Helper structs & lambdas shared by single-origin and overlapping multi-origin production
    struct Modes { std::vector<double> rr, ri, hr, hi, Ar, Ai; };
    struct Bond { int i, j; typename SimND<D>::Vec rhat; };
    double invT = 1.0 / T;

    // Precomputed per-axis phase table e^{i m (2pi/L) r_{i,a}} for fast exact mode evaluation (no inner cos/sin!)
    int max_im = 1;
    for (int s = 0; s < Nk_shells; ++s)
        for (const auto& iv : shells[s].ivecs)
            for (int a = 0; a < D; ++a) max_im = std::max(max_im, std::abs(iv[a]));
    for (int t = 0; t < 2; ++t)
        for (const auto& iv : target_shells[t].ivecs)
            for (int a = 0; a < D; ++a) max_im = std::max(max_im, std::abs(iv[a]));
    int n_m = 2 * max_im + 1;
    double dk_box_mode = 2.0 * M_PI / sim.L;
    std::vector<double> trig_c((size_t)D * n_m * N), trig_s((size_t)D * n_m * N);
    auto update_trig_table = [&]() {
        for (int a = 0; a < D; ++a) {
            size_t base0 = ((size_t)a * n_m + max_im) * N;
            for (int i = 0; i < N; ++i) {
                double th = dk_box_mode * sim.pos[i][a];
                double c1 = std::cos(th), s1 = std::sin(th);
                trig_c[base0 + i] = 1.0;
                trig_s[base0 + i] = 0.0;
                double cp = 1.0, sp = 0.0;
                for (int m = 1; m <= max_im; ++m) {
                    double cn = cp * c1 - sp * s1;
                    double sn = sp * c1 + cp * s1;
                    cp = cn; sp = sn;
                    trig_c[((size_t)a * n_m + (max_im + m)) * N + i] = cp;
                    trig_s[((size_t)a * n_m + (max_im + m)) * N + i] = sp;
                    trig_c[((size_t)a * n_m + (max_im - m)) * N + i] = cp;
                    trig_s[((size_t)a * n_m + (max_im - m)) * N + i] = -sp;
                }
            }
        }
    };

    auto eval_target_modes = [&](int t, Modes& md) {
        size_t nv = target_shells[t].kvecs.size();
        md.rr.resize(nv); md.ri.resize(nv);
        md.hr.resize(nv); md.hi.resize(nv);
        md.Ar.resize(nv); md.Ai.resize(nv);
        for (size_t iv = 0; iv < nv; ++iv) {
            const auto& kv = target_shells[t].kvecs[iv];
            const auto& idxv = target_shells[t].ivecs[iv];
            double k2 = 0.0; for (int a = 0; a < D; ++a) k2 += kv[a] * kv[a];
            double inv_knorm = 1.0 / std::sqrt(k2);
            const double* pc[D]; const double* ps[D];
            for (int a = 0; a < D; ++a) {
                size_t off = ((size_t)a * n_m + (max_im + idxv[a])) * N;
                pc[a] = &trig_c[off];
                ps[a] = &trig_s[off];
            }
            double rr = 0, ri = 0, hr = 0, hi = 0, Ar = 0, Ai = 0;
            for (int i = 0; i < N; ++i) {
                double c = pc[0][i], s = ps[0][i];
                for (int a = 1; a < D; ++a) {
                    double ca = pc[a][i], sa = ps[a][i];
                    double cn = c * ca - s * sa;
                    double sn = s * ca + c * sa;
                    c = cn; s = sn;
                }
                double kF = 0.0, kFeff = 0.0;
                for (int a = 0; a < D; ++a) {
                    kF += kv[a] * sim.force[i][a];
                    kFeff += kv[a] * feff[i][a];
                }
                rr += c; ri += s;
                double bkF = invT * kF;
                hr -= bkF * s; hi += bkF * c;
                double khFe = kFeff * inv_knorm;
                Ar -= khFe * s; Ai += khFe * c;
            }
            md.rr[iv] = rr; md.ri[iv] = ri;
            md.hr[iv] = hr; md.hi[iv] = hi;
            md.Ar[iv] = Ar; md.Ai[iv] = Ai;
        }
    };

    auto eval_rho_all = [&](std::vector<std::vector<std::pair<double, double>>>& rho_out) {
        rho_out.resize(Nk_shells);
        for (int s = 0; s < Nk_shells; ++s) {
            size_t nv = shells[s].kvecs.size();
            rho_out[s].resize(nv);
            for (size_t iv = 0; iv < nv; ++iv) {
                const auto& idxv = shells[s].ivecs[iv];
                const double* pc[D]; const double* ps[D];
                for (int a = 0; a < D; ++a) {
                    size_t off = ((size_t)a * n_m + (max_im + idxv[a])) * N;
                    pc[a] = &trig_c[off];
                    ps[a] = &trig_s[off];
                }
                double cr = 0.0, ci = 0.0;
                for (int i = 0; i < N; ++i) {
                    double c = pc[0][i], sn = ps[0][i];
                    for (int a = 1; a < D; ++a) {
                        double ca = pc[a][i], sa = ps[a][i];
                        double cn = c * ca - sn * sa;
                        double s2 = sn * ca + c * sa;
                        c = cn; sn = s2;
                    }
                    cr += c; ci += sn;
                }
                rho_out[s][iv] = {cr, ci};
            }
        }
    };

    auto eval_qpairs = [&](std::vector<double>& r1v, std::vector<double>& i1v,
                           std::vector<double>& r2v, std::vector<double>& i2v, bool acc_S3) {
        r1v.resize(qpairs.size()); i1v.resize(qpairs.size());
        r2v.resize(qpairs.size()); i2v.resize(qpairs.size());
        for (size_t iq = 0; iq < qpairs.size(); ++iq) {
            double r1 = 0, i1 = 0, r2 = 0, i2 = 0, r3 = 0, i3 = 0;
            for (int i = 0; i < N; ++i) {
                double a1 = 0, a2 = 0;
                for (int d = 0; d < D; ++d) {
                    a1 += qpairs[iq].q1[d] * sim.pos[i][d];
                    a2 += qpairs[iq].q2[d] * sim.pos[i][d];
                }
                r1 += std::cos(a1); i1 += std::sin(a1);
                r2 += std::cos(a2); i2 += std::sin(a2);
                if (acc_S3) { r3 += std::cos(a1 + a2); i3 += std::sin(a1 + a2); }
            }
            r1v[iq] = r1; i1v[iq] = i1;
            r2v[iq] = r2; i2v[iq] = i2;
            if (acc_S3) {
                double p12r = r1 * r2 - i1 * i2, p12i = r1 * i2 + i1 * r2;
                S3_ratio_sum += (r3 * p12r + i3 * p12i) / N;
                S3_cnt++;
            }
        }
    };

    if (origin_stride > 0) {
        // Overlapping multi-origin production along one continuous equilibrated trajectory!
        // Uses cumulative unwrapped displacement disp[i], evaluating forces/feff/modes at most ONCE per step!
        struct ActiveOrigin {
            int t0;
            int next_lag;
            bool track_fs_q;
            std::vector<typename SimND<D>::Vec> disp0;
            std::vector<Bond> bonds;
            std::vector<std::vector<std::pair<double, double>>> rho0_all;
            Modes m0[2];
            std::vector<double> qp1r0, qp1i0, qp2r0, qp2i0;
        };
        for (int i = 0; i < N; ++i) disp[i].fill(0.0);
        int total_steps = (n_traj - 1) * origin_stride + max_lag_steps;
        printf("  Overlapping multi-origin mode: %d origins, origin_stride=%d, total_prod_steps=%d (T_prod=%.4f)\n",
               n_traj, origin_stride, total_steps, total_steps * dt);
        fflush(stdout);

        std::vector<ActiveOrigin> active;
        int launched = 0;
        Modes mt_cur[2];
        std::vector<std::vector<std::pair<double, double>>> rho_cur_all;
        std::vector<double> qp1r_cur, qp1i_cur, qp2r_cur, qp2i_cur;

        for (int st = 0; st <= total_steps; ++st) {
            if (st > 0) sim.step_bd(disp, U, vir);

            bool launch_now = (launched < n_traj && st == launched * origin_stride);
            bool any_hit = launch_now;
            if (!any_hit) {
                for (const auto& o : active) {
                    if (o.next_lag < Nlag && st - o.t0 == lag_steps[o.next_lag]) { any_hit = true; break; }
                }
            }
            if (!any_hit) continue;

            // Evaluate current state ONCE
            if (mode == "wca") { sim.check_nlist(); sim.compute_forces_wca(U, vir); }
            sim.compute_feff(feff);
            update_trig_table();
            eval_target_modes(0, mt_cur[0]);
            eval_target_modes(1, mt_cur[1]);
            eval_rho_all(rho_cur_all);
            eval_qpairs(qp1r_cur, qp1i_cur, qp2r_cur, qp2i_cur, launch_now);

            if (launch_now) {
                ActiveOrigin ao;
                ao.t0 = st;
                ao.next_lag = 0;
                ao.track_fs_q = (launched % 8 == 0);
                if (ao.track_fs_q) n_fs_q_origins++;
                ao.disp0 = disp;
                double r_cont = d_eff * 1.08;
                for (int i = 0; i < N; ++i) {
                    for (int j = i + 1; j < N; ++j) {
                        typename SimND<D>::Vec dr; double r2 = 0.0;
                        for (int a = 0; a < D; ++a) { dr[a] = sim.min_img(sim.pos[j][a] - sim.pos[i][a]); r2 += dr[a] * dr[a]; }
                        if (r2 < r_cont * r_cont && r2 > 1e-12) {
                            double r = std::sqrt(r2);
                            for (int a = 0; a < D; ++a) dr[a] /= r;
                            ao.bonds.push_back({i, j, dr});
                        }
                    }
                }
                ao.rho0_all = rho_cur_all;
                ao.m0[0] = mt_cur[0];
                ao.m0[1] = mt_cur[1];
                ao.qp1r0 = qp1r_cur; ao.qp1i0 = qp1i_cur;
                ao.qp2r0 = qp2r_cur; ao.qp2i0 = qp2i_cur;
                active.push_back(std::move(ao));
                launched++;
            }

            // Accumulate all origins hitting their next lag at step st
            for (auto& o : active) {
                if (o.next_lag >= Nlag || st - o.t0 != lag_steps[o.next_lag]) continue;
                int il = o.next_lag;
                o.next_lag++;

                // Relative displacement dd[i] = disp[i] - o.disp0[i]
                double msd = 0.0;
                for (int i = 0; i < N; ++i) {
                    for (int a = 0; a < D; ++a) {
                        double da = disp[i][a] - o.disp0[i][a];
                        msd += da * da;
                    }
                }
                msd_acc[il] += msd / N;

                for (int s = 0; s < Nk_shells; ++s) {
                    size_t nv = shells[s].kvecs.size();
                    if (nv == 0) continue;
                    double accF = 0.0, accFs = 0.0;
                    for (size_t iv = 0; iv < nv; ++iv) {
                        accF += (o.rho0_all[s][iv].first * rho_cur_all[s][iv].first +
                                 o.rho0_all[s][iv].second * rho_cur_all[s][iv].second) / N;
                        if (o.track_fs_q) {
                            const auto& kv = shells[s].kvecs[iv];
                            double fs = 0.0;
                            for (int i = 0; i < N; ++i) {
                                double kd = 0.0;
                                for (int a = 0; a < D; ++a) kd += kv[a] * (disp[i][a] - o.disp0[i][a]);
                                fs += std::cos(kd);
                            }
                            accFs += fs / N;
                        }
                    }
                    F_q_acc[s][il] += accF / nv;
                    if (o.track_fs_q) Fs_q_acc[s][il] += accFs / nv;
                }

                for (int t = 0; t < 2; ++t) {
                    size_t nv = target_shells[t].kvecs.size();
                    double rr = 0, rh = 0, hr = 0, hh = 0, AA = 0, rA = 0, Ar = 0, Fs = 0;
                    for (size_t iv = 0; iv < nv; ++iv) {
                        rr += o.m0[t].rr[iv] * mt_cur[t].rr[iv] + o.m0[t].ri[iv] * mt_cur[t].ri[iv];
                        rh += o.m0[t].rr[iv] * mt_cur[t].hr[iv] + o.m0[t].ri[iv] * mt_cur[t].hi[iv];
                        hr += o.m0[t].hr[iv] * mt_cur[t].rr[iv] + o.m0[t].hi[iv] * mt_cur[t].ri[iv];
                        hh += o.m0[t].hr[iv] * mt_cur[t].hr[iv] + o.m0[t].hi[iv] * mt_cur[t].hi[iv];
                        AA += o.m0[t].Ar[iv] * mt_cur[t].Ar[iv] + o.m0[t].Ai[iv] * mt_cur[t].Ai[iv];
                        rA += o.m0[t].rr[iv] * mt_cur[t].Ar[iv] + o.m0[t].ri[iv] * mt_cur[t].Ai[iv];
                        Ar += o.m0[t].Ar[iv] * mt_cur[t].rr[iv] + o.m0[t].Ai[iv] * mt_cur[t].ri[iv];
                        const auto& kv = target_shells[t].kvecs[iv];
                        double fs = 0.0;
                        for (int i = 0; i < N; ++i) {
                            double kd = 0.0;
                            for (int a = 0; a < D; ++a) kd += kv[a] * (disp[i][a] - o.disp0[i][a]);
                            fs += std::cos(kd);
                        }
                        Fs += fs / N;
                    }
                    double inv = 1.0 / (nv * (double)N);
                    tacc[t].rr[il] += rr * inv;
                    tacc[t].rh[il] += rh * inv;
                    tacc[t].hr[il] += hr * inv;
                    tacc[t].hh[il] += hh * inv;
                    tacc[t].AA[il] += AA * inv;
                    tacc[t].rA[il] += rA * inv;
                    tacc[t].Ar[il] += Ar * inv;
                    tacc[t].Fs[il] += Fs / nv;
                }

                double bpar = 0.0, bperp = 0.0;
                for (const auto& b : o.bonds) {
                    double d_par = 0.0;
                    typename SimND<D>::Vec dd;
                    for (int a = 0; a < D; ++a) {
                        dd[a] = (disp[b.i][a] - o.disp0[b.i][a]) - (disp[b.j][a] - o.disp0[b.j][a]);
                        d_par += dd[a] * b.rhat[a];
                    }
                    bpar += std::cos(k_peak * d_par);
                    typename SimND<D>::Vec ep;
                    int pmin = 0;
                    for (int a = 1; a < D; ++a) if (std::fabs(b.rhat[a]) < std::fabs(b.rhat[pmin])) pmin = a;
                    for (int a = 0; a < D; ++a) ep[a] = ((a == pmin) ? 1.0 : 0.0) - b.rhat[pmin] * b.rhat[a];
                    double en = 0.0; for (int a = 0; a < D; ++a) en += ep[a] * ep[a];
                    en = std::sqrt(en);
                    double d_perp = 0.0; for (int a = 0; a < D; ++a) d_perp += dd[a] * (ep[a] / en);
                    bperp += std::cos(k_peak * d_perp);
                }
                if (!o.bonds.empty()) {
                    bond_par_acc[il] += bpar / o.bonds.size();
                    bond_perp_acc[il] += bperp / o.bonds.size();
                    bond_cnt_acc[il] += 1.0;
                }

                for (size_t iq = 0; iq < qpairs.size(); ++iq) {
                    double c1 = (o.qp1r0[iq] * qp1r_cur[iq] + o.qp1i0[iq] * qp1i_cur[iq]) / N;
                    double c2 = (o.qp2r0[iq] * qp2r_cur[iq] + o.qp2i0[iq] * qp2i_cur[iq]) / N;
                    double c1i = (o.qp1r0[iq] * qp1i_cur[iq] - o.qp1i0[iq] * qp1r_cur[iq]) / N;
                    double c2i = (o.qp2r0[iq] * qp2i_cur[iq] - o.qp2i0[iq] * qp2r_cur[iq]) / N;
                    diag4_num_q[iq][il] += (c1 * c2 - c1i * c2i);
                    diag4_c1_q[iq][il] += c1;
                    diag4_c2_q[iq][il] += c2;
                }
            }
            // Remove finished origins
            active.erase(std::remove_if(active.begin(), active.end(),
                         [&](const ActiveOrigin& o) { return o.next_lag >= Nlag; }), active.end());
        }
    } else
    for (int tr = 0; tr < n_traj; ++tr) {
        // Decorrelate between trajectories
        if (tr > 0) {
            int n_decor = std::max(200, max_lag_steps / 4);
            for (int st = 0; st < n_decor; ++st) sim.step_bd(disp, U, vir);
        }
        // Reset displacement at t = 0
        for (int i = 0; i < N; ++i) { disp[i].fill(0.0); pos0[i] = sim.pos[i]; }

        // Find contacting pairs at t = 0 for R_par, R_perp (r_ij < r_contact = d_eff * 1.08)
        double r_cont = d_eff * 1.08;
        std::vector<Bond> bonds;
        for (int i = 0; i < N; ++i) {
            for (int j = i + 1; j < N; ++j) {
                typename SimND<D>::Vec dr; double r2 = 0.0;
                for (int a = 0; a < D; ++a) { dr[a] = sim.min_img(sim.pos[j][a] - sim.pos[i][a]); r2 += dr[a] * dr[a]; }
                if (r2 < r_cont * r_cont && r2 > 1e-12) {
                    double r = std::sqrt(r2);
                    for (int a = 0; a < D; ++a) dr[a] /= r;
                    bonds.push_back({i, j, dr});
                }
            }
        }

        // Initial values at t = 0 for all shells & target shells
        if (mode == "wca") { sim.check_nlist(); sim.compute_forces_wca(U, vir); }
        sim.compute_feff(feff);
        update_trig_table();

        // Store rho(0) for all Nk_shells
        std::vector<std::vector<std::pair<double, double>>> rho0_all;
        eval_rho_all(rho0_all);

        // Store rho0, h0, A0 for target shells 0 and 1
        Modes m0[2];
        eval_target_modes(0, m0[0]);
        eval_target_modes(1, m0[1]);

        // Initial qpair modes for diagonal 4-point factorization & S^(3)
        std::vector<double> qp1r0, qp1i0, qp2r0, qp2i0;
        eval_qpairs(qp1r0, qp1i0, qp2r0, qp2i0, true);

        // Advance through lags
        int cur_step = 0;
        Modes mt[2];
        for (int il = 0; il < Nlag; ++il) {
            int tgt_step = lag_steps[il];
            while (cur_step < tgt_step) {
                sim.step_bd(disp, U, vir);
                cur_step++;
            }
            if (il > 0) {
                if (mode == "wca") { sim.check_nlist(); sim.compute_forces_wca(U, vir); }
                sim.compute_feff(feff);
                update_trig_table();
                eval_target_modes(0, mt[0]);
                eval_target_modes(1, mt[1]);
            } else {
                mt[0] = m0[0]; mt[1] = m0[1];
            }

            // MSD
            double msd = 0.0;
            for (int i = 0; i < N; ++i) for (int a = 0; a < D; ++a) msd += disp[i][a] * disp[i][a];
            msd_acc[il] += msd / N;

            // F(q, t) and Fs(q, t) across all Nk_shells
            for (int s = 0; s < Nk_shells; ++s) {
                size_t nv = shells[s].kvecs.size();
                if (nv == 0) continue;
                double accF = 0.0, accFs = 0.0;
                for (size_t iv = 0; iv < nv; ++iv) {
                    const auto& kv = shells[s].kvecs[iv];
                    double cr = 0, ci = 0, fs = 0;
                    for (int i = 0; i < N; ++i) {
                        double kr = 0, kd = 0;
                        for (int a = 0; a < D; ++a) { kr += kv[a] * sim.pos[i][a]; kd += kv[a] * disp[i][a]; }
                        cr += std::cos(kr); ci += std::sin(kr);
                        fs += std::cos(kd);
                    }
                    accF += (rho0_all[s][iv].first * cr + rho0_all[s][iv].second * ci) / N;
                    accFs += fs / N;
                }
                F_q_acc[s][il] += accF / nv;
                Fs_q_acc[s][il] += accFs / nv;
            }

            // Target shells correlators
            for (int t = 0; t < 2; ++t) {
                size_t nv = target_shells[t].kvecs.size();
                double rr = 0, rh = 0, hr = 0, hh = 0, AA = 0, rA = 0, Ar = 0, Fs = 0;
                for (size_t iv = 0; iv < nv; ++iv) {
                    rr += m0[t].rr[iv] * mt[t].rr[iv] + m0[t].ri[iv] * mt[t].ri[iv];
                    rh += m0[t].rr[iv] * mt[t].hr[iv] + m0[t].ri[iv] * mt[t].hi[iv];
                    hr += m0[t].hr[iv] * mt[t].rr[iv] + m0[t].hi[iv] * mt[t].ri[iv];
                    hh += m0[t].hr[iv] * mt[t].hr[iv] + m0[t].hi[iv] * mt[t].hi[iv];
                    AA += m0[t].Ar[iv] * mt[t].Ar[iv] + m0[t].Ai[iv] * mt[t].Ai[iv];
                    rA += m0[t].rr[iv] * mt[t].Ar[iv] + m0[t].ri[iv] * mt[t].Ai[iv];
                    Ar += m0[t].Ar[iv] * mt[t].rr[iv] + m0[t].Ai[iv] * mt[t].ri[iv];
                    const auto& kv = target_shells[t].kvecs[iv];
                    double fs = 0.0;
                    for (int i = 0; i < N; ++i) {
                        double kd = 0.0; for (int a = 0; a < D; ++a) kd += kv[a] * disp[i][a];
                        fs += std::cos(kd);
                    }
                    Fs += fs / N;
                }
                double inv = 1.0 / (nv * (double)N);
                tacc[t].rr[il] += rr * inv;
                tacc[t].rh[il] += rh * inv;
                tacc[t].hr[il] += hr * inv;
                tacc[t].hh[il] += hh * inv;
                tacc[t].AA[il] += AA * inv;
                tacc[t].rA[il] += rA * inv;
                tacc[t].Ar[il] += Ar * inv;
                tacc[t].Fs[il] += Fs / nv;
            }

            // Bond-aligned pair correlation at k = k_peak (Cang 2026):
            // phi_2^par = <cos(k * r_hat . (disp_i - disp_j))>, phi_2^perp = <cos(k * e_perp . (disp_i - disp_j))>
            double bpar = 0.0, bperp = 0.0;
            for (const auto& b : bonds) {
                double d_par = 0.0;
                typename SimND<D>::Vec dd;
                for (int a = 0; a < D; ++a) { dd[a] = disp[b.i][a] - disp[b.j][a]; d_par += dd[a] * b.rhat[a]; }
                bpar += std::cos(k_peak * d_par);
                // Pick orthogonal unit vector e_perp perpendicular to rhat
                typename SimND<D>::Vec ep;
                int pmin = 0;
                for (int a = 1; a < D; ++a) if (std::fabs(b.rhat[a]) < std::fabs(b.rhat[pmin])) pmin = a;
                for (int a = 0; a < D; ++a) ep[a] = ((a == pmin) ? 1.0 : 0.0) - b.rhat[pmin] * b.rhat[a];
                double en = 0.0; for (int a = 0; a < D; ++a) en += ep[a] * ep[a];
                en = std::sqrt(en);
                double d_perp = 0.0; for (int a = 0; a < D; ++a) d_perp += dd[a] * (ep[a] / en);
                bperp += std::cos(k_peak * d_perp);
            }
            if (!bonds.empty()) {
                bond_par_acc[il] += bpar / bonds.size();
                bond_perp_acc[il] += bperp / bonds.size();
                bond_cnt_acc[il] += 1.0;
            }

            // Diagonal 4-point factorization ratio:
            // Compare Re <rho_q1*(0) rho_q2*(0) rho_q1(t) rho_q2(t)> vs <rho_q1*(0) rho_q1(t)> * <rho_q2*(0) rho_q2(t)>
            for (size_t iq = 0; iq < qpairs.size(); ++iq) {
                double r1 = 0, i1 = 0, r2 = 0, i2 = 0;
                for (int i = 0; i < N; ++i) {
                    double a1 = 0, a2 = 0;
                    for (int d = 0; d < D; ++d) {
                        a1 += qpairs[iq].q1[d] * sim.pos[i][d];
                        a2 += qpairs[iq].q2[d] * sim.pos[i][d];
                    }
                    r1 += std::cos(a1); i1 += std::sin(a1);
                    r2 += std::cos(a2); i2 += std::sin(a2);
                }
                double c1 = (qp1r0[iq] * r1 + qp1i0[iq] * i1) / N;
                double c2 = (qp2r0[iq] * r2 + qp2i0[iq] * i2) / N;
                double c1i = (qp1r0[iq] * i1 - qp1i0[iq] * r1) / N;
                double c2i = (qp2r0[iq] * i2 - qp2i0[iq] * r2) / N;
                diag4_num_q[iq][il] += (c1 * c2 - c1i * c2i);
                diag4_c1_q[iq][il] += c1;
                diag4_c2_q[iq][il] += c2;
            }
        }
    }

    // Normalize all averages
    double inv_tr = 1.0 / n_traj;
    double inv_fs_q = (origin_stride > 0 && n_fs_q_origins > 0) ? (1.0 / n_fs_q_origins) : inv_tr;
    std::vector<double> diag4_ratio(Nlag, 0.0);
    for (int il = 0; il < Nlag; ++il) {
        msd_acc[il] *= inv_tr;
        double sum_num = 0.0, sum_den = 0.0;
        for (size_t iq = 0; iq < qpairs.size(); ++iq) {
            sum_num += diag4_num_q[iq][il] * inv_tr;
            sum_den += (diag4_c1_q[iq][il] * inv_tr) * (diag4_c2_q[iq][il] * inv_tr);
        }
        diag4_ratio[il] = (std::fabs(sum_den) > 1e-8) ? (sum_num / sum_den) : 0.0;
        for (int s = 0; s < Nk_shells; ++s) { F_q_acc[s][il] *= inv_tr; Fs_q_acc[s][il] *= inv_fs_q; }
        for (int t = 0; t < 2; ++t) {
            tacc[t].rr[il] *= inv_tr; tacc[t].rh[il] *= inv_tr; tacc[t].hr[il] *= inv_tr; tacc[t].hh[il] *= inv_tr;
            tacc[t].AA[il] *= inv_tr; tacc[t].rA[il] *= inv_tr; tacc[t].Ar[il] *= inv_tr; tacc[t].Fs[il] *= inv_tr;
        }
    }

    // Exact S(k_tgt) from t=0 of production!
    double S_ex[2], rc_ex[2], alpha_orth[2];
    for (int t = 0; t < 2; ++t) {
        S_ex[t] = tacc[t].rr[0];
        rc_ex[t] = 1.0 - 1.0 / S_ex[t];
        alpha_orth[t] = tacc[t].rA[0] / S_ex[t]; // <rho* A> / (N S(k))
    }

    // Write kernels CSV!
    FILE* fk = std::fopen((prefix + "_kernels.csv").c_str(), "w");
    std::fprintf(fk, "t,MSD,F_k1,Fs_k1,K_Omega_k1,W_k1,K_offdiag_rr_k1,K_offdiag_orth_k1,"
                     "F_k2,Fs_k2,K_Omega_k2,W_k2,K_offdiag_rr_k2,K_offdiag_orth_k2,"
                     "phi2_par,phi2_perp,R_par,R_perp,diag4_raw\n");
    for (int il = 0; il < Nlag; ++il) {
        double tt = lag_steps[il] * dt;
        double KOm[2], Wk[2], Krr[2], Korth[2];
        for (int t = 0; t < 2; ++t) {
            double k2 = k_tgt[t] * k_tgt[t];
            double rc = rc_ex[t];
            // R_k = h_k - k^2 * rc * rho_k, O_k = h_k - k^2 * rho_k
            // K_Omega = <R*(0) R(t)> / (N k^2) = [hh - k^2 rc (hr + rh) + k^4 rc^2 rr] / k^2
            KOm[t] = (tacc[t].hh[il] - k2 * rc * (tacc[t].hr[il] + tacc[t].rh[il]) + k2 * k2 * rc * rc * tacc[t].rr[il]) / k2;
            // W = <O*(0) R(t)> / (N k^2) = [hh - k^2 rc hr - k^2 rh + k^4 rc rr] / k^2
            Wk[t] = (tacc[t].hh[il] - k2 * rc * tacc[t].hr[il] - k2 * tacc[t].rh[il] + k2 * k2 * rc * tacc[t].rr[il]) / k2;
            // K_offdiag_rr = <A*(0) A(t)> / N = AA
            Krr[t] = tacc[t].AA[il];
            // K_offdiag_orth = <(A - alpha rho)*(0) (A - alpha rho)(t)> / N = AA - alpha*(rA + Ar) + alpha^2 * rr
            double a = alpha_orth[t];
            Korth[t] = tacc[t].AA[il] - a * (tacc[t].rA[il] + tacc[t].Ar[il]) + a * a * tacc[t].rr[il];
        }
        double ppar = (bond_cnt_acc[il] > 0) ? bond_par_acc[il] / bond_cnt_acc[il] : 0.0;
        double pperp = (bond_cnt_acc[il] > 0) ? bond_perp_acc[il] / bond_cnt_acc[il] : 0.0;
        double fs1 = tacc[0].Fs[il];
        double Rpar = (fs1 * fs1 > 1e-6) ? ppar / (fs1 * fs1) : 0.0;
        double Rperp = (fs1 * fs1 > 1e-6) ? pperp / (fs1 * fs1) : 0.0;
        std::fprintf(fk, "%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e\n",
                     tt, msd_acc[il],
                     tacc[0].rr[il], tacc[0].Fs[il], KOm[0], Wk[0], Krr[0], Korth[0],
                     tacc[1].rr[il], tacc[1].Fs[il], KOm[1], Wk[1], Krr[1], Korth[1],
                     ppar, pperp, Rpar, Rperp, diag4_ratio[il]);
    }
    std::fclose(fk);

    // Write full F(q, t) and Fs(q, t) matrix
    FILE* ffq = std::fopen((prefix + "_Fqt.csv").c_str(), "w");
    std::fprintf(ffq, "t");
    for (int s = 0; s < Nk_shells; ++s) if (!shells[s].kvecs.empty()) std::fprintf(ffq, ",F_%.3f", shells[s].k_mean);
    for (int s = 0; s < Nk_shells; ++s) if (!shells[s].kvecs.empty()) std::fprintf(ffq, ",Fs_%.3f", shells[s].k_mean);
    std::fprintf(ffq, "\n");
    for (int il = 0; il < Nlag; ++il) {
        std::fprintf(ffq, "%.6e", lag_steps[il] * dt);
        for (int s = 0; s < Nk_shells; ++s) if (!shells[s].kvecs.empty()) std::fprintf(ffq, ",%.6e", F_q_acc[s][il]);
        for (int s = 0; s < Nk_shells; ++s) if (!shells[s].kvecs.empty()) std::fprintf(ffq, ",%.6e", Fs_q_acc[s][il]);
        std::fprintf(ffq, "\n");
    }
    std::fclose(ffq);

    // Summary metadata
    FILE* fsum = std::fopen((prefix + "_summary.txt").c_str(), "w");
    std::fprintf(fsum, "d=%d mode=%s n_exp=%d N=%d phi=%.6f phi_eff=%.6f d_eff=%.6f rho=%.6f L=%.6f T=%.4f dt=%.6e\n",
                 D, mode.c_str(), n_exp, N, phi, phi_eff, d_eff, sim.rho, sim.L, T, dt);
    std::fprintf(fsum, "Z=%.6f U_per_N=%.6f g_max=%.6f r_gmax=%.4f\n", Z_mean, U_mean, g_max, r_gmax);
    std::fprintf(fsum, "k1=%.6f S_k1=%.6f rhoc_k1=%.6f k2=%.6f S_k2=%.6f rhoc_k2=%.6f\n",
                 k_tgt[0], S_ex[0], rc_ex[0], k_tgt[1], S_ex[1], rc_ex[1]);
    std::fprintf(fsum, "KOm0_k1=%.6e Krr0_k1=%.6e Korth0_k1=%.6e ratio_offdiag_Om0=%.6f\n",
                 (tacc[0].hh[0] - 2*k_tgt[0]*k_tgt[0]*rc_ex[0]*tacc[0].hr[0] + std::pow(k_tgt[0],4)*rc_ex[0]*rc_ex[0]*S_ex[0])/(k_tgt[0]*k_tgt[0]),
                 tacc[0].AA[0],
                 tacc[0].AA[0] - alpha_orth[0]*alpha_orth[0]*S_ex[0],
                 (tacc[0].AA[0] - alpha_orth[0]*alpha_orth[0]*S_ex[0]) /
                 std::max(1e-12, (tacc[0].hh[0] - 2*k_tgt[0]*k_tgt[0]*rc_ex[0]*tacc[0].hr[0] + std::pow(k_tgt[0],4)*rc_ex[0]*rc_ex[0]*S_ex[0])/(k_tgt[0]*k_tgt[0])));
    std::fprintf(fsum, "S3_mean_tri=%.6f n_pre_eq=%d n_eq=%d MSD_pre=%.6f MSD_eq=%.6f aux_pre=%.6f\n",
                 S3_cnt > 0 ? S3_ratio_sum / S3_cnt : 0.0, n_pre_eq, n_eq_steps, msd_pre, msd_eq, aux_pre);
    std::fclose(fsum);
    printf("  Done %s: K_Om(0)=%.2f, K_offdiag_orth(0)=%.2f, S(k1)=%.3f, F(k1,tmax)/S=%.4f\n",
           prefix.c_str(),
           (tacc[0].hh[0] - 2*k_tgt[0]*k_tgt[0]*rc_ex[0]*tacc[0].hr[0] + std::pow(k_tgt[0],4)*rc_ex[0]*rc_ex[0]*S_ex[0])/(k_tgt[0]*k_tgt[0]),
           tacc[0].AA[0] - alpha_orth[0]*alpha_orth[0]*S_ex[0], S_ex[0], tacc[0].rr.back() / S_ex[0]);
    fflush(stdout);
}

int main(int argc, char** argv) {
    if (argc < 14) {
        fprintf(stderr, "Usage: %s d N phi T dt mode n_exp n_eq n_stat stat_stride n_traj max_lag seed prefix [origin_stride] [n_target_kvecs] [n_pre_eq]\n", argv[0]);
        return 1;
    }
    int d = std::atoi(argv[1]);
    int N = std::atoi(argv[2]);
    double phi = std::atof(argv[3]);
    double T = std::atof(argv[4]);
    double dt = std::atof(argv[5]);
    std::string mode = argv[6];
    int n_exp = std::atoi(argv[7]);
    int n_eq = std::atoi(argv[8]);
    int n_stat = std::atoi(argv[9]);
    int stat_stride = std::atoi(argv[10]);
    int n_traj = std::atoi(argv[11]);
    int max_lag = std::atoi(argv[12]);
    uint64_t seed = std::strtoull(argv[13], nullptr, 10);
    std::string prefix = argv[14];
    int origin_stride = (argc >= 16) ? std::atoi(argv[15]) : 0;
    int n_target_kvecs = (argc >= 17) ? std::atoi(argv[16]) : 32;
    int n_pre_eq = (argc >= 18) ? std::atoi(argv[17]) : 0;

    if (d == 3) run_dimension<3>(N, phi, T, dt, mode, n_exp, n_eq, n_stat, stat_stride, n_traj, max_lag, seed, prefix, origin_stride, n_target_kvecs, n_pre_eq);
    else if (d == 4) run_dimension<4>(N, phi, T, dt, mode, n_exp, n_eq, n_stat, stat_stride, n_traj, max_lag, seed, prefix, origin_stride, n_target_kvecs, n_pre_eq);
    else if (d == 5) run_dimension<5>(N, phi, T, dt, mode, n_exp, n_eq, n_stat, stat_stride, n_traj, max_lag, seed, prefix, origin_stride, n_target_kvecs, n_pre_eq);
    else if (d == 6) run_dimension<6>(N, phi, T, dt, mode, n_exp, n_eq, n_stat, stat_stride, n_traj, max_lag, seed, prefix, origin_stride, n_target_kvecs, n_pre_eq);
    else { fprintf(stderr, "Unsupported d=%d\n", d); return 1; }
    return 0;
}
