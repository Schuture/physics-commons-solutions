// PC-004848: Noise-free 1D1V Continuum Semi-Lagrangian Vlasov-Poisson Solver
// Strang-split exact FFT spatial advection (with precomputed twiddle & phase tables)
// + 4th-order cubic B-spline velocity advection + exact spectral Poisson solver
// + optional particle-conserving open-layer replenishment
// + optional 2-component (cold + hot) ion species and non-Maxwellian initial electrons.
//
// Units:
//   time:     omega_pe^{-1}   (omega_pi * t = t / sqrt(mu))
//   length:   lambda_De0      (initial electron Debye length)
//   velocity: v_te0           (initial electron thermal speed sqrt(T_e0 / m_e))
//   E-field:  E_th0 = sqrt(4*pi*n_e*T_e0) = T_e0 / (e * lambda_De0)
//   mu      = m_i / (Z * m_e),   theta0 = T_i0 / (Z * T_e0)
//   c_s0    = 1 / sqrt(mu),      v_ti0  = sqrt(theta0 / mu)
//
// Compile: g++ -O3 -march=native -fopenmp -std=c++17 vlasov1d1v.cpp -o vlasov1d1v -lm

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

static constexpr double PI = 3.14159265358979323846;

// Precomputed radix-2 FFT plan (zero trig calls inside transform!)
struct FFTPlan {
    int n;
    std::vector<int> bitrev;
    // Twiddle factors per stage: fwd_tw[stage_offset + j] = exp(-2*pi*i*j/len)
    std::vector<double> fwd_re, fwd_im;
    std::vector<double> inv_re, inv_im;

    explicit FFTPlan(int n_) : n(n_), bitrev(n_, 0) {
        int logn = 0;
        while ((1 << logn) < n) ++logn;
        for (int i = 0; i < n; ++i) {
            int r = 0;
            for (int b = 0; b < logn; ++b) {
                if (i & (1 << b)) r |= 1 << (logn - 1 - b);
            }
            bitrev[i] = r;
        }
        fwd_re.reserve(n); fwd_im.reserve(n);
        inv_re.reserve(n); inv_im.reserve(n);
        for (int len = 2; len <= n; len <<= 1) {
            int half = len >> 1;
            for (int j = 0; j < half; ++j) {
                double ang = 2.0 * PI * j / len;
                double c = std::cos(ang), s = std::sin(ang);
                fwd_re.push_back(c); fwd_im.push_back(-s);
                inv_re.push_back(c); inv_im.push_back(+s);
            }
        }
    }

    inline void transform(double* re, double* im, bool inverse) const {
        for (int i = 0; i < n; ++i) {
            int j = bitrev[i];
            if (i < j) {
                std::swap(re[i], re[j]);
                std::swap(im[i], im[j]);
            }
        }
        const double* tr = inverse ? inv_re.data() : fwd_re.data();
        const double* ti = inverse ? inv_im.data() : fwd_im.data();
        int off = 0;
        for (int len = 2; len <= n; len <<= 1) {
            int half = len >> 1;
            for (int i = 0; i < n; i += len) {
                for (int j = 0; j < half; ++j) {
                    int idx1 = i + j;
                    int idx2 = idx1 + half;
                    double wr = tr[off + j], wi = ti[off + j];
                    double vr = re[idx2] * wr - im[idx2] * wi;
                    double vi = re[idx2] * wi + im[idx2] * wr;
                    double ur = re[idx1], ui = im[idx1];
                    re[idx1] = ur + vr; im[idx1] = ui + vi;
                    re[idx2] = ur - vr; im[idx2] = ui - vi;
                }
            }
            off += half;
        }
        if (inverse) {
            double inv_n = 1.0 / n;
            for (int i = 0; i < n; ++i) {
                re[i] *= inv_n;
                im[i] *= inv_n;
            }
        }
    }
};

struct CubicBSpline1D {
    int n;
    std::vector<double> cprime;
    std::vector<double> inv_denom;

    explicit CubicBSpline1D(int n_) : n(n_), cprime(n_, 0.0), inv_denom(n_, 0.0) {
        double b = 4.0;
        inv_denom[0] = 1.0 / b;
        cprime[0] = inv_denom[0];
        for (int i = 1; i < n; ++i) {
            double m = b - cprime[i - 1];
            inv_denom[i] = 1.0 / m;
            cprime[i] = inv_denom[i];
        }
    }

    inline void advect(const double* y, double* out, double shift_cells,
                       double* c) const {
        c[0] = (6.0 * y[0]) * inv_denom[0];
        for (int i = 1; i < n; ++i) {
            c[i] = (6.0 * y[i] - c[i - 1]) * inv_denom[i];
        }
        for (int i = n - 2; i >= 0; --i) {
            c[i] -= cprime[i] * c[i + 1];
        }
        const double inv6 = 1.0 / 6.0;
        for (int j = 0; j < n; ++j) {
            double s = j - shift_cells;
            if (s < 0.0 || s > n - 1) {
                out[j] = 0.0;
                continue;
            }
            int k = static_cast<int>(std::floor(s));
            if (k >= n - 1) k = n - 2;
            double t = s - k;
            double om = 1.0 - t;
            double t2 = t * t, t3 = t2 * t;
            double w0 = (om * om * om) * inv6;
            double w1 = (3.0 * t3 - 6.0 * t2 + 4.0) * inv6;
            double w2 = (-3.0 * t3 + 3.0 * t2 + 3.0 * t + 1.0) * inv6;
            double w3 = t3 * inv6;
            double cm1 = (k - 1 >= 0) ? c[k - 1] : 0.0;
            double c0  = c[k];
            double c1  = c[k + 1];
            double c2  = (k + 2 < n) ? c[k + 2] : 0.0;
            out[j] = w0 * cm1 + w1 * c0 + w2 * c1 + w3 * c2;
        }
    }
};

struct Species {
    std::string name;
    double q_over_m;
    int Nx, Nv;
    double vmin, vmax, dv;
    std::vector<double> v;
    // Store transposed f_xv[ix * Nv + iv] AND precomputed phase table phase[iv * Nx + ik]
    std::vector<double> f;
    std::vector<double> f0;
    std::vector<double> sh_re, sh_im; // exp(-i kx[ik] * v[iv] * dt/2)
    CubicBSpline1D spline;

    Species(const std::string& nm, double qm, int nx, int nv, double vmn, double vmx)
        : name(nm), q_over_m(qm), Nx(nx), Nv(nv), vmin(vmn), vmax(vmx),
          dv((vmx - vmn) / nv), v(nv), f(nx * nv, 0.0), f0(nv, 0.0),
          sh_re(nv * nx, 0.0), sh_im(nv * nx, 0.0), spline(nv) {
        for (int j = 0; j < nv; ++j) v[j] = vmin + (j + 0.5) * dv;
    }

    void precompute_shift(double dt_half, const std::vector<double>& kx) {
        for (int j = 0; j < Nv; ++j) {
            double vj = v[j];
            for (int ik = 0; ik < Nx; ++ik) {
                double ph = -kx[ik] * vj * dt_half;
                sh_re[j * Nx + ik] = std::cos(ph);
                sh_im[j * Nx + ik] = std::sin(ph);
            }
        }
    }

    void shift_x(const FFTPlan& plan) {
        // Transpose f[ix * Nv + iv] -> ft[iv * Nx + ix] for contiguous FFT & vectorization
        #pragma omp parallel
        {
            std::vector<double> re(Nx), im(Nx);
            #pragma omp for schedule(static)
            for (int j = 0; j < Nv; ++j) {
                for (int i = 0; i < Nx; ++i) {
                    re[i] = f[i * Nv + j];
                    im[i] = 0.0;
                }
                plan.transform(re.data(), im.data(), false);
                const double* sr = &sh_re[j * Nx];
                const double* si = &sh_im[j * Nx];
                for (int ik = 0; ik < Nx; ++ik) {
                    double r = re[ik], m = im[ik];
                    re[ik] = r * sr[ik] - m * si[ik];
                    im[ik] = r * si[ik] + m * sr[ik];
                }
                plan.transform(re.data(), im.data(), true);
                for (int i = 0; i < Nx; ++i) f[i * Nv + j] = re[i];
            }
        }
    }

    void shift_v(double dt, const std::vector<double>& E_tot) {
        #pragma omp parallel
        {
            std::vector<double> tmp(Nv), cwork(Nv);
            #pragma omp for schedule(static)
            for (int i = 0; i < Nx; ++i) {
                double shift_cells = (q_over_m * E_tot[i] * dt) / dv;
                spline.advect(&f[i * Nv], tmp.data(), shift_cells, cwork.data());
                std::memcpy(&f[i * Nv], tmp.data(), Nv * sizeof(double));
            }
        }
    }

    void apply_replenishment(double nu_dt) {
        if (nu_dt <= 0.0) return;
        double decay = std::exp(-nu_dt);
        double one_m = 1.0 - decay;
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < Nx; ++i) {
            double* row = &f[i * Nv];
            for (int j = 0; j < Nv; ++j) {
                row[j] = decay * row[j] + one_m * f0[j];
            }
        }
    }

    void compute_moments(std::vector<double>& n_x, std::vector<double>& gam_x,
                         double& M_avg, double& u_avg, double& K_avg) const {
        n_x.assign(Nx, 0.0);
        gam_x.assign(Nx, 0.0);
        double M = 0.0, G = 0.0, K2 = 0.0;
        for (int i = 0; i < Nx; ++i) {
            const double* row = &f[i * Nv];
            double ni = 0.0, gi = 0.0, ki = 0.0;
            for (int j = 0; j < Nv; ++j) {
                double fv = row[j] * dv;
                double vj = v[j];
                ni += fv;
                gi += fv * vj;
                ki += fv * vj * vj;
            }
            n_x[i] = ni;
            gam_x[i] = gi;
            M += ni;
            G += gi;
            K2 += ki;
        }
        M_avg = M / Nx;
        u_avg = (G / Nx) / M_avg;
        K_avg = 0.5 * (K2 / Nx);
    }
};

static void fill_vdf(std::vector<double>& f0, const std::vector<double>& v, double dv,
                     const std::string& kind, double param, double vt, double u_drift) {
    int Nv = static_cast<int>(v.size());
    double sum = 0.0;
    if (kind == "maxwellian") {
        for (int j = 0; j < Nv; ++j) {
            double x = (v[j] - u_drift) / vt;
            f0[j] = std::exp(-0.5 * x * x);
            sum += f0[j] * dv;
        }
    } else if (kind == "kappa") {
        double kap = param;
        double alpha = std::sqrt((2.0 * kap - 3.0) / kap) * vt;
        for (int j = 0; j < Nv; ++j) {
            double x = (v[j] - u_drift) / alpha;
            f0[j] = std::pow(1.0 + x * x / kap, -kap);
            sum += f0[j] * dv;
        }
    } else if (kind == "supergauss1d") {
        double p = param;
        double v0 = std::sqrt(std::tgamma(1.0 / p) / std::tgamma(3.0 / p)) * vt;
        for (int j = 0; j < Nv; ++j) {
            double x = std::abs(v[j] - u_drift) / v0;
            f0[j] = std::exp(-std::pow(x, p));
            sum += f0[j] * dv;
        }
    } else if (kind == "dum3d") {
        double p = param;
        double vp = std::sqrt(3.0 * std::tgamma(3.0 / p) / std::tgamma(5.0 / p)) * vt;
        for (int j = 0; j < Nv; ++j) {
            double a = std::abs(v[j] - u_drift) / vp;
            int M = 200;
            double b = a + 8.0;
            double h = (b - a) / M;
            double val = 0.0;
            for (int m = 0; m < M; ++m) {
                double s = a + (m + 0.5) * h;
                val += s * std::exp(-std::pow(s, p)) * h;
            }
            f0[j] = val;
            sum += f0[j] * dv;
        }
    }
    for (int j = 0; j < Nv; ++j) f0[j] /= sum;
}

int main(int argc, char** argv) {
    int Nx = 128;
    int Nve = 512;
    int Nvi = 256;
    double Lx = 64.0;
    double mu = 100.0;
    double theta0 = 0.02;
    double E_ext = 1e-3;
    double nu_repl = 0.0;
    double ud0 = 0.0;
    double dt = 0.1;
    double tmax_wpi = 100.0;
    double eps_noise = 1e-5;
    int diag_every = 20;
    double ve_min = -14.0, ve_max = 8.0;
    double vi_min = -12.0, vi_max = 8.0; // in c_s0 units
    std::string e_kind = "maxwellian";
    double e_param = 2.0;
    double fc = 0.0;
    double theta_h = 1.0;
    int single_k_mode = 0;
    int quasineutral_init = 1; // 1 => perturb both e and i identically (avoids spurious Langmuir oscillation!)
    int repl_ions_only = 0;    // 1 => replenish only ions (models cold-ion inflow at Ampère-fixed electron current)
    double k_seed_Lref = 0.0;  // if >0, seed physical wavenumbers k_m = 2*pi*m/k_seed_Lref (exact box-size test!)
    std::string out_csv = "out.csv";
    std::string out_vdf = "";
    int threads = 2;

    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        auto getd = [&]() { return std::stod(argv[++i]); };
        auto geti = [&]() { return std::stoi(argv[++i]); };
        if (arg == "--Nx") Nx = geti();
        else if (arg == "--Nve") Nve = geti();
        else if (arg == "--Nvi") Nvi = geti();
        else if (arg == "--Lx") Lx = getd();
        else if (arg == "--mu") mu = getd();
        else if (arg == "--theta0") theta0 = getd();
        else if (arg == "--E_ext") E_ext = getd();
        else if (arg == "--nu_repl_wpi") nu_repl = getd() / std::sqrt(mu);
        else if (arg == "--ud0") ud0 = getd();
        else if (arg == "--dt") dt = getd();
        else if (arg == "--tmax_wpi") tmax_wpi = getd();
        else if (arg == "--eps") eps_noise = getd();
        else if (arg == "--diag") diag_every = geti();
        else if (arg == "--ve_min") ve_min = getd();
        else if (arg == "--ve_max") ve_max = getd();
        else if (arg == "--vi_min_cs") vi_min = getd();
        else if (arg == "--vi_max_cs") vi_max = getd();
        else if (arg == "--e_kind") e_kind = argv[++i];
        else if (arg == "--e_param") e_param = getd();
        else if (arg == "--fc") fc = getd();
        else if (arg == "--theta_h") theta_h = getd();
        else if (arg == "--single_k") single_k_mode = geti();
        else if (arg == "--qn_init") quasineutral_init = geti();
        else if (arg == "--repl_ions_only") repl_ions_only = geti();
        else if (arg == "--k_seed_Lref") k_seed_Lref = getd();
        else if (arg == "--out") out_csv = argv[++i];
        else if (arg == "--out_vdf") out_vdf = argv[++i];
        else if (arg == "--threads") threads = geti();
    }
#ifdef _OPENMP
    omp_set_num_threads(threads);
#endif

    double sqrt_mu = std::sqrt(mu);
    double cs0 = 1.0 / sqrt_mu;
    double vti0 = std::sqrt(theta0 / mu);
    double tmax_wpe = tmax_wpi * sqrt_mu;
    int nsteps = static_cast<int>(std::round(tmax_wpe / dt));

    double vi_lo = vi_min * cs0;
    double vi_hi = vi_max * cs0;
    if (fc > 0.0) {
        double vth = std::sqrt(theta_h / mu);
        vi_lo = std::min(vi_lo, -7.0 * vth);
        vi_hi = std::max(vi_hi,  7.0 * vth);
    }

    FFTPlan plan(Nx);
    std::vector<double> kx(Nx, 0.0);
    for (int ik = 0; ik < Nx; ++ik) {
        int m = (ik <= Nx / 2) ? ik : (ik - Nx);
        kx[ik] = 2.0 * PI * m / Lx;
    }

    Species elec("e", -1.0, Nx, Nve, ve_min, ve_max);
    Species ions("i", 1.0 / mu, Nx, Nvi, vi_lo, vi_hi);
    elec.precompute_shift(0.5 * dt, kx);
    ions.precompute_shift(0.5 * dt, kx);

    fill_vdf(elec.f0, elec.v, elec.dv, e_kind, e_param, 1.0, -ud0);
    if (fc > 0.0) {
        std::vector<double> f_cold(Nvi, 0.0), f_hot(Nvi, 0.0);
        fill_vdf(f_cold, ions.v, ions.dv, "maxwellian", 2.0, vti0, 0.0);
        fill_vdf(f_hot,  ions.v, ions.dv, "maxwellian", 2.0, std::sqrt(theta_h / mu), 0.0);
        for (int j = 0; j < Nvi; ++j) ions.f0[j] = fc * f_cold[j] + (1.0 - fc) * f_hot[j];
    } else {
        fill_vdf(ions.f0, ions.v, ions.dv, "maxwellian", 2.0, vti0, 0.0);
    }

    double dx = Lx / Nx;
    std::vector<double> pert(Nx, 0.0);
    if (single_k_mode > 0) {
        double k = 2.0 * PI * single_k_mode / Lx;
        for (int i = 0; i < Nx; ++i) pert[i] = eps_noise * std::cos(k * i * dx);
    } else {
        double Lref = (k_seed_Lref > 0.0) ? k_seed_Lref : Lx;
        int mmax = (k_seed_Lref > 0.0) ? 16 : std::min(Nx / 2 - 1, 32);
        for (int m = 1; m <= mmax; ++m) {
            double phase = 2.0 * PI * std::fmod(0.61803398875 * m * m + 0.314159265 * m, 1.0);
            double k = 2.0 * PI * m / Lref;
            for (int i = 0; i < Nx; ++i) {
                pert[i] += (eps_noise / std::sqrt(static_cast<double>(mmax))) * std::cos(k * i * dx + phase);
            }
        }
    }
    for (int i = 0; i < Nx; ++i) {
        double fe_fac = 1.0 + pert[i];
        double fi_fac = quasineutral_init ? (1.0 + pert[i]) : 1.0;
        for (int j = 0; j < Nve; ++j) elec.f[i * Nve + j] = fe_fac * elec.f0[j];
        for (int j = 0; j < Nvi; ++j) ions.f[i * Nvi + j] = fi_fac * ions.f0[j];
    }

    std::vector<double> ne_x(Nx), ni_x(Nx), game_x(Nx), gami_x(Nx);
    std::vector<double> dE(Nx, 0.0), E_tot(Nx, 0.0);
    std::vector<double> rho_re(Nx, 0.0), rho_im(Nx, 0.0);

    auto solve_poisson = [&]() {
        for (int i = 0; i < Nx; ++i) {
            rho_re[i] = ni_x[i] - ne_x[i];
            rho_im[i] = 0.0;
        }
        plan.transform(rho_re.data(), rho_im.data(), false);
        rho_re[0] = 0.0; rho_im[0] = 0.0;
        for (int ik = 1; ik < Nx; ++ik) {
            if (ik == Nx / 2) {
                rho_re[ik] = 0.0; rho_im[ik] = 0.0;
            } else {
                // divide by (i * kx): (a + i b)/(i k) = (b/k) - i (a/k)
                double inv_k = 1.0 / kx[ik];
                double r = rho_re[ik], m = rho_im[ik];
                rho_re[ik] = m * inv_k;
                rho_im[ik] = -r * inv_k;
            }
        }
        plan.transform(rho_re.data(), rho_im.data(), true);
        for (int i = 0; i < Nx; ++i) {
            dE[i] = rho_re[i];
            E_tot[i] = E_ext + dE[i];
        }
    };

    std::ofstream fout(out_csv);
    fout << std::setprecision(10);
    // Note on exact dimensionless units:
    //   int_Eanom_wpi = (1/sqrt(mu)) * int E_anom dt_{wpe} = int E_anom dt_{wpi}
    //                 = c_s0 * int E_anom dt_{wpe}  (has same units as Delta U_i in n_e T_e0!)
    //   int_Qi_wpe    = int Q_{i,wave} dt_{wpe}       (equals Delta U_i = 0.5*(Ti/Z - Ti0/Z) when nu_repl=0!)
    //   int_Qe_wpe    = int Q_{e,wave} dt_{wpe}       (equals Delta U_e = 0.5*(Te - Te0) when nu_repl=0!)
    //   v_ph,eff / c_s0 = int_Qi_wpe / int_Eanom_wpi  (exact dimensionless phase-speed ratio!)
    //   E_anom_e = -<dn_e dE>, E_anom_i = -<dn_i dE>  (both equal +F_{e,anom}/(e n_e) = -F_{i,anom}/(e n_e)!)
    fout << "t_wpe,t_wpi,Me,Mi,ue,ui,Ud,Te,Ti_over_Z,theta,E_wave,E_anom_e,E_anom_i,Qe_wave,Qi_wave,int_Eanom_wpi,int_Qi_wpe,int_Qe_wpe,E_tot_cons\n";

    double int_Eanom = 0.0, int_Qi = 0.0, int_Qe = 0.0, int_JE0 = 0.0;
    double K_init = 0.0;

    auto record_diag = [&](int step, bool is_init) {
        double Me, ue, Ke, Mi, ui, Ki_over_mu;
        elec.compute_moments(ne_x, game_x, Me, ue, Ke);
        ions.compute_moments(ni_x, gami_x, Mi, ui, Ki_over_mu);
        solve_poisson();

        double Ki = mu * Ki_over_mu;
        double Te = 2.0 * Ke / Me - ue * ue;
        double Ti_over_Z = mu * (2.0 * Ki_over_mu / Mi - ui * ui);
        double theta = Ti_over_Z / Te;
        double Ud = ui - ue;

        double E_wave = 0.0, E_anom_e = 0.0, E_anom_i = 0.0, Qe_wave = 0.0, Qi_wave = 0.0;
        for (int i = 0; i < Nx; ++i) {
            E_wave += 0.5 * dE[i] * dE[i];
            double dne = ne_x[i] - Me;
            double dni = ni_x[i] - Mi;
            E_anom_e += -dne * dE[i];
            E_anom_i += -dni * dE[i]; // equals E_anom_e identically by Poisson!
            Qe_wave  += -(game_x[i] - ue * ne_x[i]) * dE[i];
            Qi_wave  += +(gami_x[i] - ui * ni_x[i]) * dE[i];
        }
        E_wave /= Nx; E_anom_e /= Nx; E_anom_i /= Nx;
        Qe_wave /= Nx; Qi_wave /= Nx;

        double E_tot_now = Ke + Ki + E_wave;
        if (is_init) K_init = E_tot_now;
        double E_cons_err = E_tot_now - K_init - int_JE0;

        double t_wpe = step * dt;
        double t_wpi = t_wpe / sqrt_mu;
        fout << t_wpe << "," << t_wpi << "," << Me << "," << Mi << ","
             << ue << "," << ui << "," << Ud << "," << Te << "," << Ti_over_Z << ","
             << theta << "," << E_wave << "," << E_anom_e << "," << E_anom_i << ","
             << Qe_wave << "," << Qi_wave << ","
             << (int_Eanom / sqrt_mu) << "," << int_Qi << "," << int_Qe << ","
             << E_cons_err << "\n";
    };

    record_diag(0, true);

    for (int step = 1; step <= nsteps; ++step) {
        elec.shift_x(plan);
        ions.shift_x(plan);

        double Me, ue, Ke, Mi, ui, Ki_over_mu;
        elec.compute_moments(ne_x, game_x, Me, ue, Ke);
        ions.compute_moments(ni_x, gami_x, Mi, ui, Ki_over_mu);
        solve_poisson();

        // Midpoint-centered velocity work during V(dt):
        // During V(dt), Gamma_a(t+dt/2) = Gamma_a + 0.5*(q_a/m_a)*n_a*E_tot*dt,
        // and u_a(t+dt/2) = u_a + 0.5*(q_a/m_a)*(E_ext - E_anom)*dt!
        double E_anom_e = 0.0, Qe_w = 0.0, Qi_w = 0.0;
        for (int i = 0; i < Nx; ++i) {
            E_anom_e += -(ne_x[i] - Me) * dE[i];
        }
        E_anom_e /= Nx;
        double ue_mid = ue - 0.5 * (E_ext - E_anom_e) * dt;
        double ui_mid = ui + (0.5 / mu) * (E_ext - E_anom_e) * dt;
        for (int i = 0; i < Nx; ++i) {
            double game_mid = game_x[i] - 0.5 * ne_x[i] * E_tot[i] * dt;
            double gami_mid = gami_x[i] + (0.5 / mu) * ni_x[i] * E_tot[i] * dt;
            Qe_w += -(game_mid - ue_mid * ne_x[i]) * dE[i];
            Qi_w += +(gami_mid - ui_mid * ni_x[i]) * dE[i];
        }
        int_Eanom += E_anom_e * dt;
        int_Qi    += (Qi_w / Nx) * dt;
        int_Qe    += (Qe_w / Nx) * dt;
        int_JE0   += (ui_mid - ue_mid) * E_ext * dt;

        elec.shift_v(dt, E_tot);
        ions.shift_v(dt, E_tot);

        elec.shift_x(plan);
        ions.shift_x(plan);

        if (nu_repl > 0.0) {
            if (!repl_ions_only) elec.apply_replenishment(nu_repl * dt);
            ions.apply_replenishment(nu_repl * dt);
        }

        if (step % diag_every == 0 || step == nsteps) {
            record_diag(step, false);
        }
    }
    fout.close();

    if (!out_vdf.empty()) {
        std::ofstream fv(out_vdf);
        fv << std::setprecision(10);
        fv << "species,v,f_init,f_final\n";
        for (int j = 0; j < Nve; ++j) {
            double favg = 0.0;
            for (int i = 0; i < Nx; ++i) favg += elec.f[i * Nve + j];
            favg /= Nx;
            fv << "e," << elec.v[j] << "," << elec.f0[j] << "," << favg << "\n";
        }
        for (int j = 0; j < Nvi; ++j) {
            double favg = 0.0;
            for (int i = 0; i < Nx; ++i) favg += ions.f[i * Nvi + j];
            favg /= Nx;
            fv << "i," << ions.v[j] << "," << ions.f0[j] << "," << favg << "\n";
        }
        fv.close();
    }
    return 0;
}
