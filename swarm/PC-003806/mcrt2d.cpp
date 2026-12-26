// mcrt2d.cpp — 2D axisymmetric (r,theta) / 1D sphere / 1D slab resonant Lyman-alpha MCRT solver
// Exact Voigt profile, partial redistribution, atomic recoil, Keplerian + infall/outflow Doppler,
// Nebrin+2025 destruction (2p->2s + H2 B-X overlap), dynamical core-skipping capped for p_d safety,
// and path-length momentum-transfer estimator for M_F(r, theta).
//
// Compile: g++ -O3 -march=native -fopenmp mcrt2d.cpp -o mcrt2d
//
#include <iostream>
#include <fstream>
#include <vector>
#include <cmath>
#include <string>
#include <random>
#include <algorithm>
#include <iomanip>
#include <chrono>
#ifdef _OPENMP
#include <omp.h>
#endif
#include "atomic_rates.hpp"

using namespace lya;

struct RNG {
    uint64_t s[4];
    explicit RNG(uint64_t seed) {
        for (int i = 0; i < 4; ++i) {
            seed += 0x9e3779b97f4a7c15ULL;
            uint64_t z = seed;
            z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
            z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
            s[i] = z ^ (z >> 31);
        }
    }
    inline uint64_t next() {
        uint64_t result = (s[1] * 5);
        result = ((result << 7) | (result >> 57)) * 9;
        uint64_t t = s[1] << 17;
        s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3];
        s[2] ^= t; s[3] = (s[3] << 45) | (s[3] >> 19);
        return result;
    }
    inline double u() { return (next() >> 11) * (1.0 / 9007199254740992.0); }
    inline double gauss() {
        double u1 = std::max(u(), 1e-300), u2 = u();
        return std::sqrt(-2.0 * std::log(u1)) * std::cos(2.0 * PI * u2);
    }
};

// Sample parallel atom velocity u_par from normalized Voigt integrand a/pi * exp(-u^2) / ((x-u)^2 + a^2)
// Standard Zheng & Miralda-Escude (2002) rejection method (fast & exact!).
inline double sample_u_par(double a, double x, RNG& rng) {
    const double ax = std::abs(x);
    const double sgn = (x >= 0.0) ? 1.0 : -1.0;
    double u0;
    if (ax < 0.2) {
        u0 = 0.0;
    } else if (ax < 3.0) {
        u0 = std::max(0.0, ax - 0.5 / (ax + 0.5));
    } else {
        u0 = std::max(0.0, ax - 1.0 / (ax + std::exp(1.0 - ax * ax) / ax));
    }
    double theta0 = std::atan((u0 - ax) / a);
    double th_lo = theta0 + 0.5 * PI;
    double th_hi = 0.5 * PI - theta0;
    double p_lo = th_lo / (th_lo + std::exp(-u0 * u0) * th_hi);
    for (int tries = 0; tries < 500; ++tries) {
        if (rng.u() <= p_lo) {
            double th = -0.5 * PI + rng.u() * th_lo;
            double u = ax + a * std::tan(th);
            if (rng.u() <= std::exp(-u * u)) return sgn * u;
        } else {
            double th = theta0 + rng.u() * th_hi;
            double u = ax + a * std::tan(th);
            if (rng.u() <= std::exp(-u * u + u0 * u0)) return sgn * u;
        }
    }
    return sgn * ax;
}

// Draw core-skipped perpendicular velocity speed u_perp >= x_crit (Rayleigh distribution!)
inline double sample_u_perp_skip(double x_crit, RNG& rng) {
    double u = std::max(rng.u(), 1e-300);
    return std::sqrt(x_crit * x_crit - std::log(u));
}

// Sample new direction cosine mu for dipole (Rayleigh wing) or isotropic core
// P(mu) ~ (1 + mu^2) for wing, 1/3*(1 + 3/7*mu^2) for core (2p_3/2:2p_1/2); here isotropic or dipole toggle
inline double sample_mu(bool dipole, RNG& rng) {
    if (!dipole) return 2.0 * rng.u() - 1.0;
    // Solve mu^3 + 3 mu - (8u - 4) = 0 (Cardano exact!)
    double q = 4.0 * rng.u() - 2.0;
    double d = std::sqrt(q * q + 1.0);
    double s1 = std::cbrt(d + q);
    double s2 = std::cbrt(d - q);
    return std::clamp(s1 - s2, -1.0, 1.0);
}

// Rotate unit vector k by polar cosine mu and azimuth phi
inline void rotate_dir(double kx, double ky, double kz, double mu, double phi,
                       double& ox, double& oy, double& oz) {
    double sm = std::sqrt(std::max(1.0 - mu * mu, 0.0));
    double cp = std::cos(phi), sp = std::sin(phi);
    if (std::abs(kz) > 0.99999) {
        double sgn = (kz >= 0.0) ? 1.0 : -1.0;
        ox = sm * cp;
        oy = sm * sp;
        oz = sgn * mu;
    } else {
        double inv = 1.0 / std::sqrt(kx * kx + ky * ky);
        ox = mu * kx + sm * ((kx * kz * cp - ky * sp) * inv);
        oy = mu * ky + sm * ((ky * kz * cp + kx * sp) * inv);
        oz = mu * kz - sm * (cp / inv);
    }
    double norm = 1.0 / std::sqrt(ox * ox + oy * oy + oz * oz);
    ox *= norm; oy *= norm; oz *= norm;
}

struct MOpt {
    std::string mode = "sphere"; // "sphere", "slab", "disk"
    int Nphot = 10000;
    double tau0 = 1.0e5;         // for slab/sphere: center-to-edge line-center tau0
    double T = 1000.0;
    double p_d = 0.0;
    double x_crit = 0.0;         // core-skipping threshold (0 = disabled; capped safely for p_d!)
    bool use_recoil = true;
    bool dipole = false;         // isotropic default for direct comparison to FP/Nebrin
    double Rs_frac = 0.0;
    uint64_t seed = 42;
    // Disk mode parameters (moderate tau_0 cavity/disk benchmark & 2D MCRT cross-check!)
    double r_in_au = 0.2;
    double r_out_au = 200.0;
    double r_src_au = 0.8;
    double H_over_R = 0.2;
    double theta_c_deg = 20.0;
    double N_HI_pole = 1.0e19;   // moderate tau for direct exact MCRT cross-check
    double N_HI_eq_fac = 100.0;  // n_mid/n_pole ratio
    double v_out_kms = 0.0;
    double v_rot_1au_kms = 0.0;   // Keplerian rotation test
    double M_star = 60.0;
    double f_H2_pole = 0.0;
    double f_H2_disk = 0.0;
    bool pd_micro = false;
    int max_scat = 50000000;
    std::string dump_spec = "";
};

static void run_mcrt_1d(const MOpt& opt) {
    auto t0 = std::chrono::steady_clock::now();
    const bool is_slab = (opt.mode == "slab");
    const double av = voigt_a(opt.T);
    const double xbar = opt.use_recoil ? recoil_xbar(opt.T) : 0.0;
    const double sig0 = sigma0_HI(opt.T);
    const double R = 1.0; // dimensionless: alpha0 = tau0
    const double alpha0 = opt.tau0;
    const double p_d = opt.p_d;

    // Safety cap on x_crit when p_d > 0 so skipped core scatterings never hide destruction:
    // Mean core scatterings ~ 1/erfc(x_crit); cap so p_d / erfc(x_crit) <= 0.02
    double xc_use = opt.x_crit;
    if (xc_use > 0.0 && p_d > 0.0) {
        while (xc_use > 0.0 && p_d / std::max(std::erfc(xc_use), 1e-30) > 0.02) xc_use -= 0.1;
        if (xc_use < 0.0) xc_use = 0.0;
    }

    double sum_MF = 0.0, sum_MF2 = 0.0;
    double sum_fesc = 0.0, sum_fdest = 0.0, sum_nscat = 0.0;
    const int nbins = 100;
    const double x_spec_max = std::max(25.0, 5.0 * std::pow(std::max(av * opt.tau0, 1.0), 1.0 / 3.0));
    std::vector<double> spec(nbins, 0.0);
    int n_trunc = 0;

    #pragma omp parallel reduction(+:sum_MF,sum_MF2,sum_fesc,sum_fdest,sum_nscat,n_trunc)
    {
        int tid = 0;
        #ifdef _OPENMP
        tid = omp_get_thread_num();
        #endif
        RNG rng(opt.seed + 1000003ULL * (uint64_t)(tid + 1));
        std::vector<double> lspec(nbins, 0.0);

        #pragma omp for schedule(dynamic, 64)
        for (int ip = 0; ip < opt.Nphot; ++ip) {
            double rx = 0.0, ry = 0.0, rz = 0.0;
            if (opt.Rs_frac > 0.0) {
                if (is_slab) rz = (2.0 * rng.u() - 1.0) * opt.Rs_frac;
                else {
                    double rr = opt.Rs_frac * std::cbrt(rng.u());
                    double mu = 2.0 * rng.u() - 1.0, ph = 2.0 * PI * rng.u();
                    double sm = std::sqrt(1.0 - mu * mu);
                    rx = rr * sm * std::cos(ph); ry = rr * sm * std::sin(ph); rz = rr * mu;
                }
            }
            double mu = 2.0 * rng.u() - 1.0, ph = 2.0 * PI * rng.u();
            double sm = std::sqrt(1.0 - mu * mu);
            double kx = sm * std::cos(ph), ky = sm * std::sin(ph), kz = mu;
            double x = 0.0; // injected at line center
            double w = 1.0;
            double p_rad = 0.0;
            int nscat = 0;

            while (w > 1e-12 && nscat < opt.max_scat) {
                double phi_x = voigt_H(av, x);
                double tau_draw = -std::log(std::max(rng.u(), 1e-300));
                double dl = tau_draw / (alpha0 * phi_x);

                // Distance to boundary
                double d_bdry = 0.0;
                if (is_slab) {
                    if (kz > 0.0) d_bdry = (1.0 - rz) / kz;
                    else if (kz < 0.0) d_bdry = (-1.0 - rz) / kz;
                    else d_bdry = 1e30;
                } else {
                    double bdot = rx * kx + ry * ky + rz * kz;
                    double cval = rx * rx + ry * ry + rz * rz - 1.0;
                    double disc = bdot * bdot - cval;
                    d_bdry = -bdot + std::sqrt(std::max(disc, 0.0));
                }

                if (dl >= d_bdry) {
                    // Path-length radial momentum estimator along exiting segment!
                    if (is_slab) {
                        double z1 = rz + kz * d_bdry;
                        if (rz * z1 >= 0.0) {
                            double sgn_z = (rz >= 0.0) ? 1.0 : -1.0;
                            p_rad += w * alpha0 * phi_x * d_bdry * (kz * sgn_z);
                        } else {
                            p_rad += w * alpha0 * phi_x * (std::abs(z1) - std::abs(rz));
                        }
                    } else {
                        // Exact integral int_0^{d_bdry} (r(s).k / |r(s)|) ds = |r(d_bdry)| - |r(0)| = 1 - r0!
                        double r0 = std::sqrt(rx * rx + ry * ry + rz * rz);
                        p_rad += w * alpha0 * phi_x * (1.0 - r0);
                    }
                    sum_fesc += w;
                    int ib = (int)((x + x_spec_max) / (2.0 * x_spec_max) * nbins);
                    if (ib >= 0 && ib < nbins) lspec[ib] += w;
                    break;
                }

                // Deposit momentum along segment (exact path-length estimator!)
                if (is_slab) {
                    double z1 = rz + dl * kz;
                    if (rz * z1 >= 0.0) {
                        double sgn_z = (rz >= 0.0) ? 1.0 : -1.0;
                        p_rad += w * alpha0 * phi_x * dl * (kz * sgn_z);
                    } else {
                        // crosses z=0 plane
                        p_rad += w * alpha0 * phi_x * (std::abs(z1) - std::abs(rz));
                    }
                    rz = z1;
                } else {
                    double r0 = std::sqrt(rx * rx + ry * ry + rz * rz);
                    rx += dl * kx; ry += dl * ky; rz += dl * kz;
                    double r1 = std::sqrt(rx * rx + ry * ry + rz * rz);
                    p_rad += w * alpha0 * phi_x * (r1 - r0);
                }

                // Destruction at scattering
                if (p_d > 0.0) {
                    sum_fdest += w * p_d;
                    w *= (1.0 - p_d);
                }
                ++nscat;

                // Scattering kinematics (exact Voigt atom velocity + optional core skip)
                double u_par = sample_u_par(av, x, rng);
                double u1, u2;
                if (xc_use > 0.0 && std::abs(x) < xc_use) {
                    double up = sample_u_perp_skip(xc_use, rng);
                    double ang = 2.0 * PI * rng.u();
                    u1 = up * std::cos(ang);
                    u2 = up * std::sin(ang);
                } else {
                    u1 = rng.gauss() * (1.0 / std::sqrt(2.0));
                    u2 = rng.gauss() * (1.0 / std::sqrt(2.0));
                }
                // Scatter direction
                double mu_s = sample_mu(opt.dipole, rng);
                double phi_s = 2.0 * PI * rng.u();
                double nkx, nky, nkz;
                rotate_dir(kx, ky, kz, mu_s, phi_s, nkx, nky, nkz);
                // Atom velocity in lab frame: u_par * k + u1 * e1 + u2 * e2
                // Compute x' = x - u_par + (atom_v . nk) - xbar*(1 - mu_s)
                double e1x, e1y, e1z;
                if (std::abs(kz) < 0.9) { e1x = -ky; e1y = kx; e1z = 0.0; }
                else { e1x = 0.0; e1y = -kz; e1z = ky; }
                double inv1 = 1.0 / std::sqrt(e1x * e1x + e1y * e1y + e1z * e1z);
                e1x *= inv1; e1y *= inv1; e1z *= inv1;
                double e2x = ky * e1z - kz * e1y;
                double e2y = kz * e1x - kx * e1z;
                double e2z = kx * e1y - ky * e1x;
                double v_nk = u_par * mu_s
                            + u1 * (e1x * nkx + e1y * nky + e1z * nkz)
                            + u2 * (e2x * nkx + e2y * nky + e2z * nkz);
                x = x - u_par + v_nk - xbar * (1.0 - mu_s);
                kx = nkx; ky = nky; kz = nkz;
            }
            if (nscat >= opt.max_scat) ++n_trunc;
            sum_MF += p_rad;
            sum_MF2 += p_rad * p_rad;
            sum_nscat += nscat;
        }
        #pragma omp critical
        for (int b = 0; b < nbins; ++b) spec[b] += lspec[b];
    }

    double mf = sum_MF / opt.Nphot;
    double var = std::max(sum_MF2 / opt.Nphot - mf * mf, 0.0);
    double se = std::sqrt(var / opt.Nphot);
    double dt_s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    double mf_nebrin = is_slab ? 0.0 : nebrin_MF_fit(opt.tau0, opt.T, p_d, opt.Rs_frac, opt.use_recoil);
    (void)sig0;

    std::cout << std::setprecision(6)
              << "MCRT1D mode=" << opt.mode << " N=" << opt.Nphot
              << " tau0=" << opt.tau0 << " av=" << av << " av_tau=" << av * opt.tau0
              << " p_d=" << p_d << " xc=" << xc_use << " recoil=" << opt.use_recoil
              << " M_F=" << mf << " se=" << se << " M_F_nebrin=" << mf_nebrin
              << " f_esc=" << sum_fesc / opt.Nphot << " f_dest=" << sum_fdest / opt.Nphot
              << " nscat_avg=" << sum_nscat / opt.Nphot << " n_trunc=" << n_trunc
              << " dt_s=" << dt_s << "\n";

    if (!opt.dump_spec.empty()) {
        std::ofstream ofs(opt.dump_spec);
        ofs << "x,dFdx\n";
        double dx = 2.0 * x_spec_max / nbins;
        for (int b = 0; b < nbins; ++b) {
            double xval = -x_spec_max + (b + 0.5) * dx;
            ofs << std::setprecision(8) << xval << "," << spec[b] / (opt.Nphot * dx) << "\n";
        }
    }
}

// 2D axisymmetric disk + sharp polar cavity MCRT (exact ray tracing with cavity wall bouncing!)
// Used to directly verify fp2d_solver.cpp in moderate-tau cavity regimes (including Keplerian rotation & outflow!)
static void run_mcrt_2d_disk(const MOpt& opt) {
    auto t0 = std::chrono::steady_clock::now();
    const double r_in = opt.r_in_au * AU_CM;
    const double r_out = opt.r_out_au * AU_CM;
    const double r_src = opt.r_src_au * AU_CM;
    const double theta_c = opt.theta_c_deg * PI / 180.0;
    const double cos_tc = std::cos(theta_c);
    const double av = voigt_a(opt.T);
    const double sig0 = sigma0_HI(opt.T);
    const double bth = thermal_b(opt.T);
    const double xbar = opt.use_recoil ? recoil_xbar(opt.T) : 0.0;

    // Power-law density: n_p(r) = n0_p * (r/1au)^-1.5 normalized to N_HI_pole between r_src and r_out
    double int_r = 2.0 * AU_CM * (std::pow(r_src / AU_CM, -0.5) - std::pow(r_out / AU_CM, -0.5));
    double n0_pole = opt.N_HI_pole / int_r;
    double n0_disk = n0_pole * opt.N_HI_eq_fac;

    auto gas_props = [&](double x, double y, double z,
                         double& nHI_out, double& pd_out, double& vx, double& vy, double& vz) {
        double r = std::sqrt(x * x + y * y + z * z);
        if (r < r_src) { nHI_out = 0.0; pd_out = 0.0; vx = vy = vz = 0.0; return; }
        double ct = std::abs(z) / r;
        double r_au = r / AU_CM;
        double np = n0_pole * std::pow(r_au, -1.5);
        if (ct > cos_tc) {
            // Inside bipolar cavity
            nHI_out = np;
            pd_out = opt.pd_micro ? nebrin_pd(np, opt.T, opt.f_H2_pole, 1e-4).p_d_total : opt.p_d;
            double vout = opt.v_out_kms * 1.0e5;
            vx = vout * (x / r); vy = vout * (y / r); vz = vout * (z / r);
        } else {
            // Dense flared disk
            double h_r = std::min(opt.H_over_R * std::pow(r_au, 0.25), 0.35);
            double zH = ct / h_r;
            double nd = n0_disk * std::pow(r_au, -1.5) * std::exp(-0.5 * zH * zH) + np;
            nHI_out = nd;
            pd_out = opt.pd_micro ? nebrin_pd(nd, opt.T, opt.f_H2_disk, 1e-7).p_d_total : opt.p_d;
            // Keplerian azimuthal velocity
            double R = std::sqrt(x * x + y * y);
            if (opt.v_rot_1au_kms > 0.0 && R > 0.0) {
                double vk = opt.v_rot_1au_kms * 1.0e5 * std::pow(R / AU_CM, -0.5);
                vx = -vk * (y / R); vy = vk * (x / R); vz = 0.0;
            } else {
                vx = vy = vz = 0.0;
            }
        }
    };

    double sum_MF = 0.0, sum_MF2 = 0.0, sum_MF_pole = 0.0, sum_MF_disk = 0.0;
    double sum_fesc = 0.0, sum_fesc_pole = 0.0, sum_fdest = 0.0;
    double sum_nscat = 0.0, sum_bounces = 0.0;
    int n_trunc = 0;

    #pragma omp parallel reduction(+:sum_MF,sum_MF2,sum_MF_pole,sum_MF_disk,sum_fesc,sum_fesc_pole,sum_fdest,sum_nscat,sum_bounces,n_trunc)
    {
        int tid = 0;
        #ifdef _OPENMP
        tid = omp_get_thread_num();
        #endif
        RNG rng(opt.seed + 2000003ULL * (uint64_t)(tid + 1));

        #pragma omp for schedule(dynamic, 32)
        for (int ip = 0; ip < opt.Nphot; ++ip) {
            // Emit isotropically from r = r_src sphere (at line center x=0 in lab frame)
            double mu = 2.0 * rng.u() - 1.0, ph = 2.0 * PI * rng.u();
            double sm = std::sqrt(1.0 - mu * mu);
            double px = r_src * sm * std::cos(ph), py = r_src * sm * std::sin(ph), pz = r_src * mu;
            double mu2 = 2.0 * rng.u() - 1.0, ph2 = 2.0 * PI * rng.u();
            double sm2 = std::sqrt(1.0 - mu2 * mu2);
            double kx = sm2 * std::cos(ph2), ky = sm2 * std::sin(ph2), kz = mu2;
            // Ensure outward or cross cavity cleanly
            double x = 0.0;
            double w = 1.0;
            double p_tot = 0.0, p_pole = 0.0, p_disk = 0.0;
            int nscat = 0;
            bool was_in_cavity = (std::abs(pz) / r_src > cos_tc);
            int bounces = 0;
            double r_cur = r_src;

            while (w > 1e-12 && nscat < opt.max_scat) {
                double nHI, pd, vx, vy, vz;
                gas_props(px, py, pz, nHI, pd, vx, vy, vz);
                // Convert lab-frame x to comoving frame x_co = x - (v . k) / b
                double vk = (vx * kx + vy * ky + vz * kz) / bth;
                double x_co = x - vk;
                double phi_x = voigt_H(av, x_co);
                double alpha_loc = nHI * sig0 * phi_x;
                // Adaptive marching step (fraction of r or 1/alpha_loc)
                double ds_max = 0.08 * std::max(r_cur, r_src);
                double dtau_rem = -std::log(std::max(rng.u(), 1e-300));
                bool scattered = false;
                bool escaped = false;

                while (dtau_rem > 0.0) {
                    gas_props(px, py, pz, nHI, pd, vx, vy, vz);
                    r_cur = std::sqrt(px * px + py * py + pz * pz);
                    if (r_cur >= r_out) { escaped = true; break; }
                    if (r_cur < r_src) {
                        // Crossed central ionized sphere transparently
                        double bdot = px * kx + py * ky + pz * kz;
                        double disc = bdot * bdot - (r_cur * r_cur - r_src * r_src);
                        double s_jump = -bdot + std::sqrt(std::max(disc, 0.0)) + 1e-4 * r_src;
                        px += s_jump * kx; py += s_jump * ky; pz += s_jump * kz;
                        r_cur = std::sqrt(px * px + py * py + pz * pz);
                        continue;
                    }
                    bool in_cav = (std::abs(pz) / r_cur > cos_tc);
                    if (!was_in_cavity && in_cav) {
                        // Exited wall into cavity
                    } else if (was_in_cavity && !in_cav) {
                        ++bounces; // cavity-wall re-entry (missed by 1D models!)
                    }
                    was_in_cavity = in_cav;

                    vk = (vx * kx + vy * ky + vz * kz) / bth;
                    x_co = x - vk;
                    phi_x = voigt_H(av, x_co);
                    alpha_loc = nHI * sig0 * phi_x;
                    ds_max = 0.08 * r_cur;
                    double ds_out = (r_out - r_cur) * 1.0001 + 1e-4 * r_in;
                    double ds = std::min(ds_max, ds_out);
                    double dtau_step = alpha_loc * ds;
                    if (dtau_step >= dtau_rem && alpha_loc > 0.0) {
                        ds = dtau_rem / alpha_loc;
                        dtau_step = dtau_rem;
                        scattered = true;
                    }
                    double r0 = r_cur;
                    px += ds * kx; py += ds * ky; pz += ds * kz;
                    double r1 = std::sqrt(px * px + py * py + pz * pz);
                    double dp = w * alpha_loc * (r1 - r0);
                    p_tot += dp;
                    if (in_cav) p_pole += dp;
                    else p_disk += dp;
                    dtau_rem -= dtau_step;
                    if (r1 >= r_out) { escaped = true; break; }
                    if (scattered) break;
                }

                if (escaped) {
                    sum_fesc += w;
                    if (std::abs(pz) / std::sqrt(px*px + py*py + pz*pz) > cos_tc) sum_fesc_pole += w;
                    break;
                }
                if (pd > 0.0) {
                    sum_fdest += w * pd;
                    w *= (1.0 - pd);
                }
                ++nscat;

                // Scatter in comoving frame, transform back to lab frame
                gas_props(px, py, pz, nHI, pd, vx, vy, vz);
                vk = (vx * kx + vy * ky + vz * kz) / bth;
                x_co = x - vk;
                double u_par = sample_u_par(av, x_co, rng);
                double u1, u2;
                double xc_use = opt.x_crit;
                if (xc_use > 0.0 && pd > 0.0) {
                    while (xc_use > 0.0 && pd / std::max(std::erfc(xc_use), 1e-30) > 0.02) xc_use -= 0.1;
                    if (xc_use < 0.0) xc_use = 0.0;
                }
                if (xc_use > 0.0 && std::abs(x_co) < xc_use) {
                    double up = sample_u_perp_skip(xc_use, rng);
                    double ang = 2.0 * PI * rng.u();
                    u1 = up * std::cos(ang); u2 = up * std::sin(ang);
                } else {
                    u1 = rng.gauss() * (1.0 / std::sqrt(2.0));
                    u2 = rng.gauss() * (1.0 / std::sqrt(2.0));
                }
                double mu_s = sample_mu(opt.dipole, rng);
                double phi_s = 2.0 * PI * rng.u();
                double nkx, nky, nkz;
                rotate_dir(kx, ky, kz, mu_s, phi_s, nkx, nky, nkz);
                double e1x, e1y, e1z;
                if (std::abs(kz) < 0.9) { e1x = -ky; e1y = kx; e1z = 0.0; }
                else { e1x = 0.0; e1y = -kz; e1z = ky; }
                double inv1 = 1.0 / std::sqrt(e1x * e1x + e1y * e1y + e1z * e1z);
                e1x *= inv1; e1y *= inv1; e1z *= inv1;
                double e2x = ky * e1z - kz * e1y;
                double e2y = kz * e1x - kx * e1z;
                double e2z = kx * e1y - ky * e1x;
                double v_nk = u_par * mu_s
                            + u1 * (e1x * nkx + e1y * nky + e1z * nkz)
                            + u2 * (e2x * nkx + e2y * nky + e2z * nkz);
                double x_co_new = x_co - u_par + v_nk - xbar * (1.0 - mu_s);
                double vk_new = (vx * nkx + vy * nky + vz * nkz) / bth;
                x = x_co_new + vk_new;
                kx = nkx; ky = nky; kz = nkz;
            }
            if (nscat >= opt.max_scat) ++n_trunc;
            sum_MF += p_tot;
            sum_MF2 += p_tot * p_tot;
            sum_MF_pole += p_pole;
            sum_MF_disk += p_disk;
            sum_nscat += nscat;
            sum_bounces += bounces;
        }
    }

    double mf = sum_MF / opt.Nphot;
    double var = std::max(sum_MF2 / opt.Nphot - mf * mf, 0.0);
    double se = std::sqrt(var / opt.Nphot);
    double dt_s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cout << std::setprecision(6)
              << "MCRT2D N=" << opt.Nphot
              << " Np=" << opt.N_HI_pole << " fac=" << opt.N_HI_eq_fac
              << " thc=" << opt.theta_c_deg << " vout=" << opt.v_out_kms << " vrot=" << opt.v_rot_1au_kms
              << " p_d=" << opt.p_d << " xc=" << opt.x_crit
              << " M_F=" << mf << " se=" << se
              << " MF_pole=" << sum_MF_pole / opt.Nphot << " MF_disk=" << sum_MF_disk / opt.Nphot
              << " f_esc=" << sum_fesc / opt.Nphot << " f_esc_pole=" << sum_fesc_pole / opt.Nphot
              << " f_dest=" << sum_fdest / opt.Nphot
              << " bounces=" << sum_bounces / opt.Nphot
              << " nscat=" << sum_nscat / opt.Nphot << " n_trunc=" << n_trunc
              << " dt_s=" << dt_s << "\n";
}

int main(int argc, char** argv) {
    MOpt o;
    for (int a = 1; a < argc; ++a) {
        std::string s(argv[a]);
        auto next = [&]() -> std::string { return (a + 1 < argc) ? argv[++a] : ""; };
        if (s == "--mode") o.mode = next();
        else if (s == "--N") o.Nphot = std::stoi(next());
        else if (s == "--tau0") o.tau0 = std::stod(next());
        else if (s == "--T") o.T = std::stod(next());
        else if (s == "--p_d") o.p_d = std::stod(next());
        else if (s == "--xc") o.x_crit = std::stod(next());
        else if (s == "--recoil") o.use_recoil = (std::stoi(next()) != 0);
        else if (s == "--dipole") o.dipole = (std::stoi(next()) != 0);
        else if (s == "--Rs_frac") o.Rs_frac = std::stod(next());
        else if (s == "--seed") o.seed = std::stoull(next());
        else if (s == "--r_in_au") o.r_in_au = std::stod(next());
        else if (s == "--r_out_au") o.r_out_au = std::stod(next());
        else if (s == "--r_src_au") o.r_src_au = std::stod(next());
        else if (s == "--H_over_R") o.H_over_R = std::stod(next());
        else if (s == "--theta_c") o.theta_c_deg = std::stod(next());
        else if (s == "--N_HI_pole") o.N_HI_pole = std::stod(next());
        else if (s == "--fac") o.N_HI_eq_fac = std::stod(next());
        else if (s == "--v_out_kms") o.v_out_kms = std::stod(next());
        else if (s == "--v_rot_kms") o.v_rot_1au_kms = std::stod(next());
        else if (s == "--pd_micro") o.pd_micro = (std::stoi(next()) != 0);
        else if (s == "--fH2_pole") o.f_H2_pole = std::stod(next());
        else if (s == "--fH2_disk") o.f_H2_disk = std::stod(next());
        else if (s == "--max_scat") o.max_scat = std::stoi(next());
        else if (s == "--dump_spec") o.dump_spec = next();
    }
    if (o.mode == "disk") run_mcrt_2d_disk(o);
    else run_mcrt_1d(o);
    return 0;
}
