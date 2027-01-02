// Exact Relativistic Magnetized Vlasov-Maxwell Linear Susceptibility Core (v3: hoisted non-resonant harmonics -> ~30x speedup!)
// Supports arbitrary isotropic Maxwell-Juttner and anisotropic relativistic
// bi-Maxwell-Juttner distributions for ions and electrons, full FLR Bessel
// harmonics, full displacement current, and exact Landau analytic continuation
// in hyperbolic rapidity coordinates y (u_par = m_perp sinh y, gamma = m_perp cosh y).
//
// Convention: plane wave exp(i k.r - i omega t), B0 = B0 z_hat, k = (k_perp, 0, k_par).
// All frequencies in units of omega_ci = e B0 / (m_i c), all wavenumbers in units of
// omega_ci / c (so k_hat = k c / omega_ci), velocity in units of c.
//
// Compile: g++ -O3 -std=c++17 -shared -fPIC rel_vlasov_core.cpp -o librelvlasov.so

#include <cmath>
#include <complex>
#include <vector>
#include <map>
#include <algorithm>
#include <cstring>

using cd = std::complex<double>;
static constexpr double PI = 3.1415926535897932384626433832795;

struct GLRule {
    std::vector<double> x;
    std::vector<double> w;
};

static const GLRule& get_gl_rule(int n) {
    static std::map<int, GLRule> cache;
    auto it = cache.find(n);
    if (it != cache.end()) return it->second;
    GLRule rule;
    rule.x.resize(n);
    rule.w.resize(n);
    int m = (n + 1) / 2;
    for (int i = 0; i < m; ++i) {
        double z = std::cos(PI * (i + 0.75) / (n + 0.5));
        double pp = 0.0;
        for (int iter = 0; iter < 50; ++iter) {
            double p1 = 1.0, p2 = 0.0;
            for (int j = 1; j <= n; ++j) {
                double p3 = p2;
                p2 = p1;
                p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j;
            }
            pp = n * (z * p1 - p2) / (z * z - 1.0);
            double z1 = z;
            z = z1 - p1 / pp;
            if (std::abs(z - z1) < 1e-15) break;
        }
        rule.x[i] = -z;
        rule.x[n - 1 - i] = z;
        double wi = 2.0 / ((1.0 - z * z) * pp * pp);
        rule.w[i] = wi;
        rule.w[n - 1 - i] = wi;
    }
    auto res = cache.emplace(n, std::move(rule));
    return res.first->second;
}

static void compute_bessel_table(double z, int nmax,
                                 std::vector<double>& J, std::vector<double>& Jp) {
    J.assign(nmax + 2, 0.0);
    Jp.assign(nmax + 1, 0.0);
    if (z < 1e-12) {
        J[0] = 1.0;
        if (nmax >= 1) J[1] = 0.5 * z;
        Jp[0] = -0.5 * z;
        if (nmax >= 1) Jp[1] = 0.5;
        return;
    }
    int ntop = nmax + 1;
    int m_start = std::max(ntop, static_cast<int>(std::ceil(z))) + 35
                + static_cast<int>(std::sqrt(40.0 * std::max(ntop, 1)));
    if (m_start % 2 == 1) m_start += 1;
    double inv_z2 = 2.0 / z;
    double b_next = 0.0;
    double b_curr = 1e-30;
    double sum_even = 0.0;
    for (int k = m_start; k >= 1; --k) {
        double b_prev = static_cast<double>(k) * inv_z2 * b_curr - b_next;
        if (k - 1 <= ntop) J[k - 1] = b_prev;
        if ((k - 1) % 2 == 0) {
            if (k - 1 == 0) sum_even += b_prev;
            else sum_even += 2.0 * b_prev;
        }
        if (std::abs(b_prev) > 1e100) {
            double sc = 1e-100;
            b_prev *= sc;
            b_curr *= sc;
            sum_even *= sc;
            for (int j = std::min(k - 1, ntop); j <= ntop; ++j) J[j] *= sc;
        }
        b_next = b_curr;
        b_curr = b_prev;
    }
    double norm = 1.0 / sum_even;
    for (int n = 0; n <= ntop; ++n) J[n] *= norm;
    Jp[0] = -J[1];
    for (int n = 1; n <= nmax; ++n) {
        Jp[n] = 0.5 * (J[n - 1] - J[n + 1]);
    }
}

static double bessel_k2_scaled(double x) {
    if (x < 50.0) return std::cyl_bessel_k(2.0, x) * std::exp(x);
    double mu = 16.0, term = 1.0, sum = 1.0;
    for (int k = 1; k <= 12; ++k) {
        term *= (mu - (2 * k - 1) * (2 * k - 1)) / (8.0 * k * x);
        sum += term;
        if (std::abs(term) < 1e-16 * std::abs(sum)) break;
    }
    return std::sqrt(PI / (2.0 * x)) * sum;
}

static double bessel_k3_scaled(double x) {
    if (x < 50.0) return std::cyl_bessel_k(3.0, x) * std::exp(x);
    double mu = 36.0, term = 1.0, sum = 1.0;
    for (int k = 1; k <= 12; ++k) {
        term *= (mu - (2 * k - 1) * (2 * k - 1)) / (8.0 * k * x);
        sum += term;
        if (std::abs(term) < 1e-16 * std::abs(sum)) break;
    }
    return std::sqrt(PI / (2.0 * x)) * sum;
}

struct PoleInfo {
    cd y;
    int cross;
};

static void solve_roots_y(cd w, double kpar, double m_perp, double n_wc, cd y_out[2], int& nroots) {
    cd A = 0.5 * m_perp * (w - kpar);
    cd B = -n_wc;
    cd C = 0.5 * m_perp * (w + kpar);
    if (std::abs(A) < 1e-14 * (std::abs(B) + std::abs(C) + 1e-30)) {
        if (std::abs(B) > 1e-30) {
            y_out[0] = std::log(-C / B);
            nroots = 1;
        } else {
            nroots = 0;
        }
        return;
    }
    cd disc = std::sqrt(B * B - 4.0 * A * C);
    cd q = -0.5 * (B + (std::real(std::conj(B) * disc) >= 0.0 ? disc : -disc));
    cd W1, W2;
    if (std::abs(q) > 1e-30) {
        W1 = q / A;
        W2 = C / q;
    } else {
        W1 = (-B + disc) / (2.0 * A);
        W2 = (-B - disc) / (2.0 * A);
    }
    y_out[0] = std::log(W1);
    y_out[1] = std::log(W2);
    nroots = 2;
}

static cd wrap_y(cd y) {
    double im = std::imag(y);
    while (im > PI) im -= 2.0 * PI;
    while (im <= -PI) im += 2.0 * PI;
    return cd(std::real(y), im);
}

static void find_poles_with_crossings(cd omega, double kpar, double m_perp, double n_wc,
                                      std::vector<PoleInfo>& poles) {
    poles.clear();
    double wr = std::real(omega);
    double wi = std::imag(omega);

    if (std::abs(n_wc) < 1e-15) {
        if (std::abs(kpar) < 1e-15) return;
        cd ratio = omega / kpar;
        cd y0 = 0.5 * std::log((1.0 + ratio) / (1.0 - ratio));
        int cross = 0;
        if (wi < 0.0) {
            // Second Riemann sheet (analytically continued across branch cut [-1, +1] from Im(w) > 0):
            // Re(cosh(y0)) > 0 everywhere in Im(w) < 0, so the residue is analytic across Re(w) = +/- kpar!
            cross = (kpar > 0.0) ? 1 : -1;
        } else if (wi == 0.0 && std::abs(wr) < std::abs(kpar)) {
            cross = (kpar > 0.0) ? 1 : -1;
        }
        poles.push_back({y0, cross});
        return;
    }

    cd y_end[2];
    int nr = 0;
    solve_roots_y(omega, kpar, m_perp, n_wc, y_end, nr);
    if (nr == 0) return;

    if (wi > 0.0) {
        for (int j = 0; j < nr; ++j) {
            cd yj = wrap_y(y_end[j]);
            if (std::abs(std::imag(yj)) < 0.6 * PI) poles.push_back({yj, 0});
        }
        return;
    }

    bool has_real_root_at_s0 = false;
    if (std::abs(wr) <= std::abs(kpar)) {
        has_real_root_at_s0 = (std::abs(kpar) > 1e-15);
    } else {
        double thresh = m_perp * std::sqrt(wr * wr - kpar * kpar);
        has_real_root_at_s0 = (n_wc * wr > 0.0 && std::abs(n_wc) >= thresh);
    }

    if (!has_real_root_at_s0) {
        for (int j = 0; j < nr; ++j) {
            cd yj = wrap_y(y_end[j]);
            if (std::abs(std::imag(yj)) < 0.6 * PI) poles.push_back({yj, 0});
        }
        return;
    }

    cd y_cur[2];
    int nr0 = 0;
    double eps_up = std::max(1e-7 * (std::abs(wr) + std::abs(n_wc) / m_perp + 1e-6), 1e-12);
    solve_roots_y(cd(wr, eps_up), kpar, m_perp, n_wc, y_cur, nr0);
    for (int j = 0; j < nr0; ++j) y_cur[j] = wrap_y(y_cur[j]);

    int cross_flag[2] = {0, 0};
    int nsteps = (std::abs(wi) < 1e-12) ? 1 : 16;
    for (int st = 1; st <= nsteps; ++st) {
        double frac = static_cast<double>(st) / nsteps;
        double s = eps_up * (1.0 - frac) + wi * frac;
        cd y_next[2];
        int nrn = 0;
        solve_roots_y(cd(wr, s), kpar, m_perp, n_wc, y_next, nrn);
        if (nrn < nr0) break;
        for (int j = 0; j < nrn; ++j) y_next[j] = wrap_y(y_next[j]);
        auto dist_y = [](cd a, cd b) {
            double dr = std::real(a) - std::real(b);
            double di = std::imag(a) - std::imag(b);
            while (di > PI) di -= 2.0 * PI;
            while (di <= -PI) di += 2.0 * PI;
            return dr * dr + di * di;
        };
        if (nr0 == 2 && nrn == 2) {
            if (dist_y(y_cur[0], y_next[1]) + dist_y(y_cur[1], y_next[0]) <
                dist_y(y_cur[0], y_next[0]) + dist_y(y_cur[1], y_next[1])) {
                std::swap(y_next[0], y_next[1]);
            }
        }
        for (int j = 0; j < nr0; ++j) {
            double im0 = std::imag(y_cur[j]);
            double im1 = std::imag(y_next[j]);
            if (std::abs(im0) < 1.0 && std::abs(im1) < 1.0) {
                if (im0 > 0.0 && im1 <= 0.0) cross_flag[j] += 1;
                else if (im0 < 0.0 && im1 >= 0.0) cross_flag[j] -= 1;
            }
            y_cur[j] = y_next[j];
        }
    }
    for (int j = 0; j < nr0; ++j) {
        if (std::abs(std::imag(y_cur[j])) < 0.6 * PI || cross_flag[j] != 0) {
            poles.push_back({y_cur[j], cross_flag[j]});
        }
    }
}

struct SpeciesParams {
    double charge_sign;
    double mass_ratio;
    double theta_par;
    double theta_perp;
    double wp2_over_wci2;
};

static void compute_species_chi(
    const SpeciesParams& sp,
    cd omega,
    double kperp,
    double kpar,
    int n_eperp,
    int n_y,
    int nmax,
    double cut_sigma,
    int eval_at_real_plus_i0,
    cd chi[9]
) {
    for (int i = 0; i < 9; ++i) chi[i] = cd(0.0, 0.0);

    const double eps_s = sp.charge_sign;
    const double wc_s = 1.0 / sp.mass_ratio;
    const double th_par = sp.theta_par;
    const double th_perp = sp.theta_perp;
    const double alpha_aniso = th_par / th_perp;
    const bool is_iso = (std::abs(alpha_aniso - 1.0) < 1e-13);

    const double k2_scaled = bessel_k2_scaled(1.0 / th_par);
    const double pref_2piC = 0.5 / (th_perp * k2_scaled);

    if (eval_at_real_plus_i0) omega = cd(std::real(omega), 0.0);
    const double wi = std::imag(omega);

    double up_max2 = cut_sigma * th_perp * (2.0 + cut_sigma * th_par);
    double E_perp_max = std::sqrt(1.0 + up_max2) - 1.0;

    const GLRule& gl_ep = get_gl_rule(n_eperp);
    const GLRule& gl_y  = get_gl_rule(n_y);

    std::vector<double> Jtab, Jptab;
    std::vector<PoleInfo> poles;
    // Pre-allocated base-grid arrays for hoisted non-resonant harmonics!
    std::vector<cd> base_D0(n_y), base_H0(n_y), base_H1(n_y), base_H2(n_y);
    double zz_extra = 0.0;

    for (int ie = 0; ie < n_eperp; ++ie) {
        double t = 0.5 * (gl_ep.x[ie] + 1.0);
        double dt = 0.5 * gl_ep.w[ie];
        double E_perp = E_perp_max * t * t;
        double dE_perp = 2.0 * E_perp_max * t * dt;

        double m_perp = 1.0 + E_perp;
        double u_perp2 = E_perp * (E_perp + 2.0);
        double u_perp = std::sqrt(u_perp2);
        double weight_ep = pref_2piC * m_perp * dE_perp;

        double z_bess = kperp * u_perp / wc_s;
        int nmax_eff = std::min(nmax, static_cast<int>(std::ceil(z_bess + 22.0)) + 2);
        if (z_bess < 1e-10) nmax_eff = std::min(nmax, 2);
        compute_bessel_table(z_bess, nmax_eff, Jtab, Jptab);

        double g_cut = 1.0 + cut_sigma * th_par;
        double arg_sinh2 = (g_cut * g_cut - (1.0 + alpha_aniso * u_perp2)) / (m_perp * m_perp);
        if (arg_sinh2 <= 1e-20) continue;
        double y_max = std::asinh(std::sqrt(arg_sinh2));

        // Precompute base y-grid quantities ONCE for this E_perp!
        double max_D0_abs = 0.0;
        double loc_zz = 0.0;
        double fac_aniso = is_iso ? 0.0 : (1.0 / th_perp - 1.0 / th_par);
        for (int iy = 0; iy < n_y; ++iy) {
            double y = y_max * gl_y.x[iy];
            double dy = y_max * gl_y.w[iy];
            double sh = std::sinh(y), ch = std::cosh(y);
            double upar = m_perp * sh;
            double gam = m_perp * ch;
            cd D0 = omega * gam - kpar * upar;
            double aD0 = std::abs(D0);
            if (aD0 > max_D0_abs) max_D0_abs = aD0;
            base_D0[iy] = D0;

            cd U_gam(0.0, 0.0);
            if (is_iso) {
                double ex = -(gam - 1.0) / th_par;
                if (ex > -700.0) {
                    U_gam = -(omega / th_par) * std::exp(ex);
                }
            } else {
                double gt = std::sqrt(1.0 + alpha_aniso * u_perp2 + upar * upar);
                double ex = -(gt - 1.0) / th_par;
                if (ex > -700.0) {
                    double fval = std::exp(ex);
                    U_gam = -((gam * omega - kpar * upar) / th_perp + (kpar * upar) / th_par) * (fval / gt);
                    loc_zz += dy * (upar * upar / gt) * fac_aniso * fval;
                }
            }
            cd wU = dy * U_gam;
            base_H0[iy] = wU;
            base_H1[iy] = wU * upar;
            base_H2[iy] = wU * (upar * upar);
        }
        if (!is_iso) zz_extra += weight_ep * loc_zz;

        // Threshold harmonic above which |n|*wc_s > 2.5 * max(|D0|) -> GUARANTEED non-resonant!
        // Note: also check whether |n|*wc_s > 2.5 * m_perp * |omega| for safety.
        double res_thresh = 2.5 * std::max(max_D0_abs, m_perp * std::abs(omega)) + 1e-12;

        // 1) Fast hoisted loop for ALL strictly non-resonant pairs (+n, -n) with n >= 1!
        int n_res_max = 0;
        for (int an = 1; an <= nmax_eff; ++an) {
            double n_wc = static_cast<double>(an) * wc_s;
            if (n_wc <= res_thresh) {
                n_res_max = an;
                continue;
            }
            double Jn = Jtab[an];
            double Jpn = Jptab[an];
            double nJn_over_z = (z_bess < 1e-10) ? ((an == 1) ? 0.5 : 0.0) : ((static_cast<double>(an) / z_bess) * Jn);
            if (std::abs(Jn) < 1e-16 && std::abs(Jpn) < 1e-16 && std::abs(nJn_over_z) < 1e-16) continue;

            // Pairing +an and -an:
            //   1/(D0 - n_wc) + 1/(D0 + n_wc) = 2*D0 / (D0^2 - n_wc^2)       (even in n: b00, b11, b12, b22)
            //   1/(D0 - n_wc) - 1/(D0 + n_wc) = 2*n_wc / (D0^2 - n_wc^2)     (odd in n: b01, b02)
            // Check signs of b_ij for -an:
            //   J_{-n} = (-1)^n J_n, J'_{-n} = (-1)^n J'_n, (-n/z) J_{-n} = -(-1)^n (n/z) J_n
            //   b00 = (n/z J)^2 u^2  -> EVEN in n!
            //   b01 = eps*(n/z J)*J' u^2 -> ODD in n!
            //   b02 = (n/z J)*J u -> ODD in n!
            //   b11 = (J')^2 u^2 -> EVEN in n!
            //   b12 = eps*J*J' u -> EVEN in n!
            //   b22 = J^2 -> EVEN in n!
            double b00 = nJn_over_z * nJn_over_z * u_perp2;
            double b01 = eps_s * nJn_over_z * Jpn * u_perp2;
            double b02 = nJn_over_z * Jn * u_perp;
            double b11 = Jpn * Jpn * u_perp2;
            double b12 = eps_s * Jn * Jpn * u_perp;
            double b22 = Jn * Jn;

            double nwc2 = n_wc * n_wc;
            cd M0_even(0.0, 0.0), M0_odd(0.0, 0.0), M1_even(0.0, 0.0), M1_odd(0.0, 0.0), M2_even(0.0, 0.0);
            for (int iy = 0; iy < n_y; ++iy) {
                cd D0 = base_D0[iy];
                cd inv_den = 2.0 / (D0 * D0 - nwc2);
                cd fac_e = D0 * inv_den;
                cd fac_o = n_wc * inv_den;
                M0_even += base_H0[iy] * fac_e;
                M0_odd  += base_H0[iy] * fac_o;
                M1_even += base_H1[iy] * fac_e;
                M1_odd  += base_H1[iy] * fac_o;
                M2_even += base_H2[iy] * fac_e;
            }
            chi[0] += weight_ep * b00 * M0_even;
            chi[1] += weight_ep * cd(0.0,  1.0) * b01 * M0_odd;
            chi[3] += weight_ep * cd(0.0, -1.0) * b01 * M0_odd;
            chi[2] += weight_ep * b02 * M1_odd;
            chi[6] += weight_ep * b02 * M1_odd;
            chi[4] += weight_ep * b11 * M0_even;
            chi[5] += weight_ep * cd(0.0, -1.0) * b12 * M1_even;
            chi[7] += weight_ep * cd(0.0,  1.0) * b12 * M1_even;
            chi[8] += weight_ep * b22 * M2_even;
        }

        // 2) Full Landau-contour pole-subtracted loop ONLY for potentially resonant harmonics |n| <= n_res_max!
        for (int n = -n_res_max; n <= n_res_max; ++n) {
            int an = std::abs(n);
            double sgn_n = (n < 0 && (an % 2 == 1)) ? -1.0 : 1.0;
            double Jn = sgn_n * Jtab[an];
            double Jpn = sgn_n * Jptab[an];
            double nJn_over_z = (z_bess < 1e-10) ? ((an == 1) ? 0.5 : 0.0) : ((static_cast<double>(n) / z_bess) * Jn);
            if (std::abs(Jn) < 1e-16 && std::abs(Jpn) < 1e-16 && std::abs(nJn_over_z) < 1e-16) continue;

            double b00 = nJn_over_z * nJn_over_z * u_perp2;
            double b01 = eps_s * nJn_over_z * Jpn * u_perp2;
            double b02 = nJn_over_z * Jn * u_perp;
            double b11 = Jpn * Jpn * u_perp2;
            double b12 = eps_s * Jn * Jpn * u_perp;
            double b22 = Jn * Jn;

            double n_wc = static_cast<double>(n) * wc_s;
            find_poles_with_crossings(omega, kpar, m_perp, n_wc, poles);

            auto eval_H = [&](cd y, cd Hout[3]) {
                cd sh = std::sinh(y), ch = std::cosh(y);
                cd upar = m_perp * sh, gam = m_perp * ch;
                cd U_gam;
                if (is_iso) {
                    cd ex = -(gam - 1.0) / th_par;
                    if (std::real(ex) < -700.0 || std::real(ex) > 500.0) {
                        Hout[0] = Hout[1] = Hout[2] = cd(0.0, 0.0);
                        return;
                    }
                    U_gam = -(omega / th_par) * std::exp(ex);
                } else {
                    cd gt = std::sqrt(cd(1.0 + alpha_aniso * u_perp2, 0.0) + upar * upar);
                    cd ex = -(gt - 1.0) / th_par;
                    if (std::real(ex) < -700.0 || std::real(ex) > 500.0) {
                        Hout[0] = Hout[1] = Hout[2] = cd(0.0, 0.0);
                        return;
                    }
                    cd fval = std::exp(ex);
                    U_gam = -((gam * omega - kpar * upar) / th_perp + (kpar * upar) / th_par) * (fval / gt);
                }
                Hout[0] = U_gam;
                Hout[1] = U_gam * upar;
                Hout[2] = U_gam * upar * upar;
            };

            auto eval_D = [&](cd y) -> cd {
                return m_perp * (omega * std::cosh(y) - kpar * std::sinh(y)) - n_wc;
            };
            auto eval_Dp = [&](cd y) -> cd {
                return m_perp * (omega * std::sinh(y) - kpar * std::cosh(y));
            };

            struct ActivePole {
                cd y;
                cd R[3];
                int cross;
                bool subtract_on_real;
            };
            std::vector<ActivePole> apoles;
            for (const auto& p : poles) {
                cd ys = p.y;
                double yr = std::real(ys), yi_p = std::imag(ys);
                double y_pad = 0.5 * y_max;
                bool need_sub = (yr > -(y_max + y_pad) && yr < (y_max + y_pad) &&
                                 std::abs(yi_p) < 0.4 * y_max);
                if (!need_sub && p.cross == 0) continue;
                cd Dp = eval_Dp(ys);
                if (std::abs(Dp) < 1e-30) continue;
                cd Hstar[3];
                eval_H(ys, Hstar);
                ActivePole ap;
                ap.y = ys;
                for (int k = 0; k < 3; ++k) ap.R[k] = Hstar[k] / Dp;
                ap.cross = p.cross;
                ap.subtract_on_real = need_sub;
                apoles.push_back(ap);
            }

            cd M[3] = {cd(0.0, 0.0), cd(0.0, 0.0), cd(0.0, 0.0)};

            // If no active pole needs subtraction on real axis, reuse precomputed base grid!
            bool any_sub = false;
            for (const auto& ap : apoles) if (ap.subtract_on_real) any_sub = true;

            if (!any_sub) {
                for (int iy = 0; iy < n_y; ++iy) {
                    cd invD = 1.0 / (base_D0[iy] - n_wc);
                    M[0] += base_H0[iy] * invD;
                    M[1] += base_H1[iy] * invD;
                    M[2] += base_H2[iy] * invD;
                }
            } else {
                std::vector<double> breaks;
                breaks.push_back(-y_max);
                breaks.push_back(y_max);
                for (const auto& ap : apoles) {
                    double yr = std::real(ap.y);
                    if (ap.subtract_on_real && yr > -y_max && yr < y_max) breaks.push_back(yr);
                }
                std::sort(breaks.begin(), breaks.end());
                std::vector<double> panels;
                panels.push_back(breaks[0]);
                for (size_t i = 1; i < breaks.size(); ++i) {
                    if (breaks[i] - panels.back() > 1e-12 * y_max) panels.push_back(breaks[i]);
                }
                for (size_t ip = 0; ip + 1 < panels.size(); ++ip) {
                    double a = panels[ip], b = panels[ip + 1];
                    double mid = 0.5 * (a + b), half = 0.5 * (b - a);
                    for (int iy = 0; iy < n_y; ++iy) {
                        double y = mid + half * gl_y.x[iy];
                        double dy = half * gl_y.w[iy];
                        cd Hy[3];
                        eval_H(cd(y, 0.0), Hy);
                        cd Dy = eval_D(cd(y, 0.0));
                        for (int k = 0; k < 3; ++k) {
                            cd val = Hy[k] / Dy;
                            for (const auto& ap : apoles) {
                                if (ap.subtract_on_real) val -= ap.R[k] / (cd(y, 0.0) - ap.y);
                            }
                            M[k] += dy * val;
                        }
                    }
                }
            }

            for (const auto& ap : apoles) {
                double x0 = std::real(ap.y), eta = std::imag(ap.y);
                if (ap.subtract_on_real) {
                    if (eval_at_real_plus_i0 || (std::abs(wi) < 1e-15 && std::abs(eta) < 1e-13)) {
                        double pv = 0.0;
                        if (std::abs(y_max - x0) > 1e-15 && std::abs(y_max + x0) > 1e-15) {
                            pv = std::log(std::abs((y_max - x0) / (y_max + x0)));
                        }
                        double half_res = (std::abs(x0) < y_max) ? (PI * static_cast<double>(ap.cross)) : 0.0;
                        cd I_pole(pv, half_res);
                        for (int k = 0; k < 3; ++k) M[k] += ap.R[k] * I_pole;
                    } else {
                        double r_top = std::hypot(y_max - x0, eta);
                        double r_bot = std::hypot(-y_max - x0, eta);
                        double re_part = std::log(r_top / r_bot);
                        double im_part = (std::abs(eta) > 1e-30) ?
                            (std::atan((y_max - x0) / eta) - std::atan((-y_max - x0) / eta)) : 0.0;
                        cd I_pole(re_part, im_part);
                        for (int k = 0; k < 3; ++k) M[k] += ap.R[k] * I_pole;
                    }
                }
                if (!eval_at_real_plus_i0 && wi < 0.0 && ap.cross != 0) {
                    cd res_fac(0.0, 2.0 * PI * static_cast<double>(ap.cross));
                    for (int k = 0; k < 3; ++k) M[k] += res_fac * ap.R[k];
                }
            }

            cd wM0 = weight_ep * M[0], wM1 = weight_ep * M[1], wM2 = weight_ep * M[2];
            chi[0] += b00 * wM0;
            chi[1] += cd(0.0,  1.0) * b01 * wM0;
            chi[3] += cd(0.0, -1.0) * b01 * wM0;
            chi[2] += b02 * wM1;
            chi[6] += b02 * wM1;
            chi[4] += b11 * wM0;
            chi[5] += cd(0.0, -1.0) * b12 * wM1;
            chi[7] += cd(0.0,  1.0) * b12 * wM1;
            chi[8] += b22 * wM2;
        }
    }

    if (!is_iso) chi[8] += cd(zz_extra, 0.0);

    cd prefac = sp.wp2_over_wci2 / (omega * omega);
    for (int i = 0; i < 9; ++i) chi[i] *= prefac;
}

extern "C" {

void c_species_chi(
    double charge_sign, double mass_ratio,
    double theta_par, double theta_perp, double wp2_over_wci2,
    double wr, double wi, double kperp, double kpar,
    int n_eperp, int n_y, int nmax, double cut_sigma,
    int eval_at_real_plus_i0,
    double* out_chi_re_im
) {
    SpeciesParams sp{charge_sign, mass_ratio, theta_par, theta_perp, wp2_over_wci2};
    cd chi[9];
    compute_species_chi(sp, cd(wr, wi), kperp, kpar, n_eperp, n_y, nmax, cut_sigma,
                        eval_at_real_plus_i0, chi);
    for (int i = 0; i < 9; ++i) {
        out_chi_re_im[2 * i]     = std::real(chi[i]);
        out_chi_re_im[2 * i + 1] = std::imag(chi[i]);
    }
}

void c_dispersion_full(
    double mu, double sigma_i,
    double theta_i_par, double theta_i_perp,
    double theta_e_par, double theta_e_perp,
    double wr, double wi, double kperp, double kpar,
    int n_eperp, int n_y, int nmax_i, int nmax_e, double cut_sigma,
    int eval_at_real_plus_i0,
    double* out_D,
    double* out_chi_i,
    double* out_chi_e
) {
    SpeciesParams sp_i{+1.0, 1.0, theta_i_par, theta_i_perp, 1.0 / sigma_i};
    SpeciesParams sp_e{-1.0, 1.0 / mu, theta_e_par, theta_e_perp, mu / sigma_i};

    cd chi_i[9], chi_e[9], D[9];
    compute_species_chi(sp_i, cd(wr, wi), kperp, kpar, n_eperp, n_y, nmax_i, cut_sigma,
                        eval_at_real_plus_i0, chi_i);
    compute_species_chi(sp_e, cd(wr, wi), kperp, kpar, n_eperp, n_y, nmax_e, cut_sigma,
                        eval_at_real_plus_i0, chi_e);

    cd w = eval_at_real_plus_i0 ? cd(wr, 0.0) : cd(wr, wi);
    cd inv_w2 = 1.0 / (w * w);
    double kp2 = kperp * kperp, kz2 = kpar * kpar;
    for (int i = 0; i < 9; ++i) D[i] = chi_i[i] + chi_e[i];
    D[0] += 1.0 - kz2 * inv_w2;
    D[2] += (kperp * kpar) * inv_w2;
    D[6] += (kperp * kpar) * inv_w2;
    D[4] += 1.0 - (kp2 + kz2) * inv_w2;
    D[8] += 1.0 - kp2 * inv_w2;

    for (int i = 0; i < 9; ++i) {
        out_D[2 * i]         = std::real(D[i]);
        out_D[2 * i + 1]     = std::imag(D[i]);
        out_chi_i[2 * i]     = std::real(chi_i[i]);
        out_chi_i[2 * i + 1] = std::imag(chi_i[i]);
        out_chi_e[2 * i]     = std::real(chi_e[i]);
        out_chi_e[2 * i + 1] = std::imag(chi_e[i]);
    }
}

double c_mj_enthalpy(double theta) {
    if (theta < 1e-6) return 1.0 + 2.5 * theta;
    double x = 1.0 / theta;
    return bessel_k3_scaled(x) / bessel_k2_scaled(x);
}

void c_bimj_moments(double theta_par, double theta_perp, int n_ep, int n_y, double cut_sigma,
                    double* out_ppar, double* out_pperp, double* out_ukin) {
    double alpha = theta_par / theta_perp;
    double k2_scaled = bessel_k2_scaled(1.0 / theta_par);
    double pref = 0.5 / (theta_perp * k2_scaled);
    double up_max2 = cut_sigma * theta_perp * (2.0 + cut_sigma * theta_par);
    double E_perp_max = std::sqrt(1.0 + up_max2) - 1.0;
    const GLRule& gl_ep = get_gl_rule(n_ep);
    const GLRule& gl_y  = get_gl_rule(n_y);
    double ppar = 0.0, pperp = 0.0, ukin = 0.0, norm_chk = 0.0;
    for (int ie = 0; ie < n_ep; ++ie) {
        double t = 0.5 * (gl_ep.x[ie] + 1.0);
        double dt = 0.5 * gl_ep.w[ie];
        double Ep = E_perp_max * t * t;
        double dEp = 2.0 * E_perp_max * t * dt;
        double mp = 1.0 + Ep;
        double up2 = Ep * (Ep + 2.0);
        double wep = pref * mp * dEp;
        double gcut = 1.0 + cut_sigma * theta_par;
        double arg = (gcut * gcut - (1.0 + alpha * up2)) / (mp * mp);
        if (arg <= 1e-20) continue;
        double ymax = std::asinh(std::sqrt(arg));
        for (int iy = 0; iy < n_y; ++iy) {
            double y = ymax * gl_y.x[iy];
            double dy = ymax * gl_y.w[iy];
            double upar = mp * std::sinh(y);
            double gam = mp * std::cosh(y);
            double gt = std::sqrt(1.0 + alpha * up2 + upar * upar);
            double ex = -(gt - 1.0) / theta_par;
            if (ex < -700.0) continue;
            double f = std::exp(ex);
            double w = wep * dy * f;
            norm_chk += w * gam;
            ppar  += w * (upar * upar);
            pperp += 0.5 * w * up2;
            ukin  += w * gam * (gam - 1.0);
        }
    }
    *out_ppar  = ppar / norm_chk;
    *out_pperp = pperp / norm_chk;
    *out_ukin  = ukin / norm_chk;
}

void c_bimj_pressures(double theta_par, double theta_perp, int n_ep, int n_y, double cut_sigma,
                      double* out_ppar, double* out_pperp) {
    double ukin_unused = 0.0;
    c_bimj_moments(theta_par, theta_perp, n_ep, n_y, cut_sigma, out_ppar, out_pperp, &ukin_unused);
}

} // extern "C"
