// threebody_kernels.cpp — Self-contained first-principles Newtonian 3-body scattering engine
// for PC-009009 using Mikkola & Tanikawa (1999) Logarithmic Hamiltonian (LogH) leapfrog
// with Gragg-Bulirsch-Stoer extrapolation (exact two-body collision regularization).
//
// Generates directly into --out_dir:
//   1. kernels_suite1.json  (early hierarchical 3-body collapse over (q, mu3) grid)
//   2. kernels_suite2.json  (equal-mass binary-single scattering across v_inf, j0, + tol convergence)
//   3. kernels_suite2.csv   (flat table of Suite-2 parameters)
//
// Units: G = 1, inner binary mass M_12 = m_0 + m_1 = 1, initial semi-major axis a_0 = 1.
// Build: g++ -O3 -std=c++17 -pthread threebody_kernels.cpp -o threebody_kernels
// Core budget: <= 2 threads.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

static constexpr double PI = 3.14159265358979323846;

struct RNG {
    uint64_t s[4];
    explicit RNG(uint64_t seed) {
        uint64_t z = seed + 0x9e3779b97f4a7c15ULL;
        for (int i = 0; i < 4; ++i) {
            z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
            z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
            s[i] = z ^ (z >> 31);
            z += 0x9e3779b97f4a7c15ULL;
        }
    }
    static inline uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
    inline uint64_t next_u64() {
        const uint64_t res = rotl(s[1] * 5, 7) * 9;
        const uint64_t t = s[1] << 17;
        s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3];
        s[2] ^= t; s[3] = rotl(s[3], 45);
        return res;
    }
    inline double uniform() { return (next_u64() >> 11) * (1.0 / 9007199254740992.0); }
};

struct State19 {
    double x[19]; // 0..8 = r_0..r_2, 9..17 = v_0..v_2, 18 = physical time t
};

static inline double kinetic_T(const State19 &s, const double m[3]) {
    double T = 0.0;
    for (int i = 0; i < 3; ++i) {
        double vx = s.x[9 + 3*i], vy = s.x[10 + 3*i], vz = s.x[11 + 3*i];
        T += 0.5 * m[i] * (vx*vx + vy*vy + vz*vz);
    }
    return T;
}

static inline double potential_U(const State19 &s, const double m[3]) {
    double U = 0.0;
    for (int i = 0; i < 3; ++i) {
        for (int j = i + 1; j < 3; ++j) {
            double dx = s.x[3*j] - s.x[3*i];
            double dy = s.x[3*j+1] - s.x[3*i+1];
            double dz = s.x[3*j+2] - s.x[3*i+2];
            U += m[i] * m[j] / std::max(std::sqrt(dx*dx + dy*dy + dz*dz), 1e-30);
        }
    }
    return U;
}

static inline void total_angmom(const State19 &s, const double m[3], double L[3]) {
    L[0] = L[1] = L[2] = 0.0;
    for (int i = 0; i < 3; ++i) {
        double rx = s.x[3*i], ry = s.x[3*i+1], rz = s.x[3*i+2];
        double vx = s.x[9+3*i], vy = s.x[10+3*i], vz = s.x[11+3*i];
        L[0] += m[i] * (ry*vz - rz*vy);
        L[1] += m[i] * (rz*vx - rx*vz);
        L[2] += m[i] * (rx*vy - ry*vx);
    }
}

static inline void logh_drift(State19 &s, const double m[3], double B, double ds) {
    double denom = kinetic_T(s, m) + B;
    if (denom <= 1e-30) denom = 1e-30;
    double dt = ds / denom;
    for (int i = 0; i < 9; ++i) s.x[i] += dt * s.x[9 + i];
    s.x[18] += dt;
}

static inline void logh_kick(State19 &s, const double m[3], double ds) {
    double acc[9] = {0.0};
    double U = 0.0;
    for (int i = 0; i < 3; ++i) {
        for (int j = i + 1; j < 3; ++j) {
            double dx = s.x[3*j] - s.x[3*i];
            double dy = s.x[3*j+1] - s.x[3*i+1];
            double dz = s.x[3*j+2] - s.x[3*i+2];
            double r2 = dx*dx + dy*dy + dz*dz;
            double r = std::sqrt(r2);
            if (r < 1e-15) r = 1e-15;
            U += m[i] * m[j] / r;
            double inv_r3 = 1.0 / (r * r * r);
            double fx = dx * inv_r3, fy = dy * inv_r3, fz = dz * inv_r3;
            acc[3*i]   += m[j]*fx; acc[3*i+1] += m[j]*fy; acc[3*i+2] += m[j]*fz;
            acc[3*j]   -= m[i]*fx; acc[3*j+1] -= m[i]*fy; acc[3*j+2] -= m[i]*fz;
        }
    }
    double dtw = ds / std::max(U, 1e-30);
    for (int i = 0; i < 9; ++i) s.x[9 + i] += dtw * acc[i];
}

static inline State19 logh_leapfrog(State19 s, const double m[3], double B, double H, int n_sub) {
    double h = H / n_sub;
    logh_drift(s, m, B, 0.5 * h);
    for (int k = 0; k < n_sub - 1; ++k) {
        logh_kick(s, m, h);
        logh_drift(s, m, B, h);
    }
    logh_kick(s, m, h);
    logh_drift(s, m, B, 0.5 * h);
    return s;
}

static bool bs_step(State19 &s, const double m[3], double B, double &H, double tol) {
    static constexpr int nseq[7] = {2, 4, 6, 8, 12, 16, 24};
    State19 T[7];
    double h2[7];
    for (int k = 0; k < 7; ++k) {
        T[k] = logh_leapfrog(s, m, B, H, nseq[k]);
        h2[k] = 1.0 / (double(nseq[k]) * double(nseq[k]));
        for (int j = k - 1; j >= 0; --j) {
            double fac = h2[k] / (h2[j] - h2[k]);
            for (int i = 0; i < 19; ++i) {
                T[j].x[i] = T[j + 1].x[i] + fac * (T[j + 1].x[i] - T[j].x[i]);
            }
        }
        if (k >= 1) {
            double err2 = 0.0;
            for (int i = 0; i < 18; ++i) {
                double sc = tol * 0.1 + tol * std::max(std::abs(s.x[i]), std::abs(T[0].x[i]));
                double r = (T[0].x[i] - T[1].x[i]) / sc;
                err2 += r * r;
            }
            if (std::sqrt(err2 / 18.0) <= 1.0) {
                s = T[0];
                if (k <= 2) H *= 1.5;
                else if (k >= 5) H *= 0.7;
                return true;
            }
        }
    }
    H *= 0.5;
    return false;
}

struct Outcome {
    int status = 0; // 1=escaped binary+single, 2=ionized (3 unbound), 0=unresolved, -1=badE
    int ej = -1;
    double a_fin = 0.0, j_fin = 0.0, E_fin = 0.0;
    double dj_vec2 = 0.0;
    double dE_rel_cons = 0.0, dL_abs_cons = 0.0;
    int steps = 0;
};

static bool check_termination(const State19 &s, const double m[3], double R_esc_min,
                              const double j0_vec[3], bool allow_ion, Outcome &out) {
    double Mtot = m[0] + m[1] + m[2];
    for (int k = 0; k < 3; ++k) {
        int i = (k + 1) % 3, j = (k + 2) % 3;
        double Mij = m[i] + m[j];
        double Rcm[3], Vcm[3];
        for (int d = 0; d < 3; ++d) {
            Rcm[d] = (m[i]*s.x[3*i+d] + m[j]*s.x[3*j+d]) / Mij;
            Vcm[d] = (m[i]*s.x[9+3*i+d] + m[j]*s.x[9+3*j+d]) / Mij;
        }
        double rx = s.x[3*k] - Rcm[0], ry = s.x[3*k+1] - Rcm[1], rz = s.x[3*k+2] - Rcm[2];
        double vx = s.x[9+3*k] - Vcm[0], vy = s.x[9+3*k+1] - Vcm[1], vz = s.x[9+3*k+2] - Vcm[2];
        double Rk = std::sqrt(rx*rx + ry*ry + rz*rz);
        if (rx*vx + ry*vy + rz*vz <= 0.0 || Rk < R_esc_min) continue;
        if (0.5 * (vx*vx + vy*vy + vz*vz) - Mtot / Rk <= 0.0) continue;

        double dx = s.x[3*i] - s.x[3*j], dy = s.x[3*i+1] - s.x[3*j+1], dz = s.x[3*i+2] - s.x[3*j+2];
        double dvx = s.x[9+3*i] - s.x[9+3*j], dvy = s.x[9+3*i+1] - s.x[9+3*j+1], dvz = s.x[9+3*i+2] - s.x[9+3*j+2];
        double rij = std::sqrt(dx*dx + dy*dy + dz*dz);
        double eps_ij = 0.5 * (dvx*dvx + dvy*dvy + dvz*dvz) - Mij / rij;
        if (eps_ij >= 0.0) continue;
        double a_ij = -Mij / (2.0 * eps_ij);
        if (Rk < 10.0 * a_ij) continue;
        if ((m[k] / Mij) * std::pow(a_ij / Rk, 3.0) > 5e-4) continue;

        double hx = dy*dvz - dz*dvy, hy = dz*dvx - dx*dvz, hz = dx*dvy - dy*dvx;
        double jnorm = std::sqrt(Mij * a_ij);
        double jx = hx / jnorm, jy = hy / jnorm, jz = hz / jnorm;
        out.status = 1;
        out.ej = k;
        out.a_fin = a_ij;
        out.j_fin = std::sqrt(std::clamp(jx*jx + jy*jy + jz*jz, 0.0, 1.0));
        out.E_fin = m[i] * m[j] / (2.0 * a_ij);
        if (j0_vec) {
            double djx = jx - j0_vec[0], djy = jy - j0_vec[1], djz = jz - j0_vec[2];
            out.dj_vec2 = djx*djx + djy*djy + djz*djz;
        }
        return true;
    }
    if (allow_ion) {
        bool all_unb = true;
        for (int i = 0; i < 3; ++i) {
            for (int j = i + 1; j < 3; ++j) {
                double dx = s.x[3*i] - s.x[3*j], dy = s.x[3*i+1] - s.x[3*j+1], dz = s.x[3*i+2] - s.x[3*j+2];
                double dvx = s.x[9+3*i] - s.x[9+3*j], dvy = s.x[9+3*i+1] - s.x[9+3*j+1], dvz = s.x[9+3*i+2] - s.x[9+3*j+2];
                double r = std::sqrt(dx*dx + dy*dy + dz*dz);
                if (r < R_esc_min || dx*dvx + dy*dvy + dz*dvz <= 0.0 ||
                    0.5*(dvx*dvx + dvy*dvy + dvz*dvz) - (m[i] + m[j])/r <= 0.0) {
                    all_unb = false;
                }
            }
        }
        if (all_unb) {
            out.status = 2;
            return true;
        }
    }
    return false;
}

static Outcome integrate_logh(State19 s, const double m[3], double R_esc_min,
                              const double j0_vec[3], double t_max,
                              double tol = 1e-10, int max_steps = 30000) {
    double E0 = kinetic_T(s, m) - potential_U(s, m);
    double L0[3];
    total_angmom(s, m, L0);
    double B = -E0;
    double H = 0.8;
    bool allow_ion = (E0 > 0.0);
    Outcome out;
    int rej = 0;
    for (int step = 0; step < max_steps && s.x[18] < t_max; ) {
        if (bs_step(s, m, B, H, tol)) {
            ++step;
            rej = 0;
            if (step % 4 == 0 && check_termination(s, m, R_esc_min, j0_vec, allow_ion, out)) {
                double Ef = kinetic_T(s, m) - potential_U(s, m);
                double Lf[3];
                total_angmom(s, m, Lf);
                out.dE_rel_cons = std::abs(Ef - E0) / std::max(std::abs(E0), 1e-8);
                out.dL_abs_cons = std::sqrt((Lf[0]-L0[0])*(Lf[0]-L0[0]) + (Lf[1]-L0[1])*(Lf[1]-L0[1]) + (Lf[2]-L0[2])*(Lf[2]-L0[2]));
                out.steps = step;
                if (out.dE_rel_cons > 1e-5) out.status = -1;
                return out;
            }
            if (H > 50.0) H = 50.0;
        } else {
            if (++rej > 30 || H < 1e-12) {
                out.status = -1;
                out.steps = step;
                return out;
            }
        }
    }
    double Ef = kinetic_T(s, m) - potential_U(s, m);
    out.dE_rel_cons = std::abs(Ef - E0) / std::max(std::abs(E0), 1e-8);
    out.steps = max_steps;
    return out;
}

static void kepler_orbit(double a, double e, double M_anom, double M_tot, double r_out[3], double v_out[3]) {
    double E = M_anom + e * std::sin(M_anom);
    for (int it = 0; it < 25; ++it) {
        double dE = -(E - e*std::sin(E) - M_anom) / (1.0 - e*std::cos(E));
        E += dE;
        if (std::abs(dE) < 1e-14) break;
    }
    double cE = std::cos(E), sE = std::sin(E);
    double sq = std::sqrt(std::max(0.0, 1.0 - e*e));
    double edot = std::sqrt(M_tot / (a*a*a)) / (1.0 - e*cE);
    r_out[0] = a * (cE - e); r_out[1] = a * sq * sE; r_out[2] = 0.0;
    v_out[0] = -a * sE * edot; v_out[1] = a * sq * cE * edot; v_out[2] = 0.0;
}

static void rotate_random(double v[3], double u[3], RNG &rng) {
    double ci = 2.0 * rng.uniform() - 1.0;
    double si = std::sqrt(std::max(0.0, 1.0 - ci*ci));
    double om = 2.0 * PI * rng.uniform();
    double Om = 2.0 * PI * rng.uniform();
    double co = std::cos(om), so = std::sin(om), cO = std::cos(Om), sO = std::sin(Om);
    double R[3][3] = {
        {cO*co - sO*so*ci, -cO*so - sO*co*ci,  sO*si},
        {sO*co + cO*so*ci, -sO*so + cO*co*ci, -cO*si},
        {so*si,             co*si,             ci}
    };
    auto apply = [&](double x[3]) {
        double a = R[0][0]*x[0] + R[0][1]*x[1] + R[0][2]*x[2];
        double b = R[1][0]*x[0] + R[1][1]*x[1] + R[1][2]*x[2];
        double c = R[2][0]*x[0] + R[2][1]*x[1] + R[2][2]*x[2];
        x[0] = a; x[1] = b; x[2] = c;
    };
    apply(v); apply(u);
}

static State19 init_binary_single(double q, double mu3, double j0, double v_inf,
                                  double rp, double R_start, RNG &rng, double j0_vec[3]) {
    double m[3] = {1.0 / (1.0 + q), q / (1.0 + q), mu3};
    double M12 = 1.0, Mtot = 1.0 + mu3;
    double r12[3], v12[3];
    kepler_orbit(1.0, std::sqrt(std::max(0.0, 1.0 - j0*j0)), 2.0*PI*rng.uniform(), M12, r12, v12);
    rotate_random(r12, v12, rng);
    j0_vec[0] = r12[1]*v12[2] - r12[2]*v12[1];
    j0_vec[1] = r12[2]*v12[0] - r12[0]*v12[2];
    j0_vec[2] = r12[0]*v12[1] - r12[1]*v12[0];

    double a_h = Mtot / (v_inf * v_inf);
    double e_h = 1.0 + rp / a_h;
    double chH = (R_start / a_h + 1.0) / e_h;
    double H = -std::acosh(std::max(1.0, chH));
    double shH = std::sinh(H);
    double Hdot = std::sqrt(Mtot / (a_h*a_h*a_h)) / (e_h * chH - 1.0);
    double sqh = std::sqrt(e_h*e_h - 1.0);
    double R3[3] = {a_h * (e_h - chH), a_h * sqh * shH, 0.0};
    double V3[3] = {-a_h * shH * Hdot, a_h * sqh * chH * Hdot, 0.0};

    State19 s; s.x[18] = 0.0;
    double f0 = -m[1]/M12, f1 = m[0]/M12;
    double f12 = -m[2]/Mtot, f2 = M12/Mtot;
    for (int d = 0; d < 3; ++d) {
        s.x[d]     = f12*R3[d] + f0*r12[d];
        s.x[3+d]   = f12*R3[d] + f1*r12[d];
        s.x[6+d]   = f2*R3[d];
        s.x[9+d]   = f12*V3[d] + f0*v12[d];
        s.x[12+d]  = f12*V3[d] + f1*v12[d];
        s.x[15+d]  = f2*V3[d];
    }
    return s;
}

static State19 init_early_triplet(double q, double mu3, double yt_lo, double yt_hi, RNG &rng) {
    double m[3] = {1.0 / (1.0 + q), q / (1.0 + q), mu3};
    double M12 = 1.0, Mtot = 1.0 + mu3;
    double yt = std::cbrt(yt_lo*yt_lo*yt_lo + rng.uniform() * (yt_hi*yt_hi*yt_hi - yt_lo*yt_lo*yt_lo));
    // Early tidal-torque angular momentum of inner pair: j_0 ~ min(0.3, max(0.005, 0.1 * mu3 / yt))
    double j0 = std::clamp(0.1 * std::min(mu3, 2.0) / yt, 0.005, 0.3);
    double r12[3], v12[3];
    kepler_orbit(1.0, std::sqrt(1.0 - j0*j0), 2.0*PI*rng.uniform(), M12, r12, v12);
    rotate_random(r12, v12, rng);
    double R3[3] = {yt, 0.0, 0.0};
    State19 s; s.x[18] = 0.0;
    double f0 = -m[1]/M12, f1 = m[0]/M12;
    double f12 = -m[2]/Mtot, f2 = M12/Mtot;
    for (int d = 0; d < 3; ++d) {
        s.x[d]     = f12*R3[d] + f0*r12[d];
        s.x[3+d]   = f12*R3[d] + f1*r12[d];
        s.x[6+d]   = f2*R3[d];
        s.x[9+d]   = f0*v12[d];
        s.x[12+d]  = f1*v12[d];
        s.x[15+d]  = 0.0;
    }
    return s;
}

static double fit_gamma_mle(const std::vector<double> &js) {
    if (js.empty()) return 1.0;
    double s = 0.0;
    for (double j : js) s += std::log(std::clamp(j, 1e-8, 0.999999));
    return std::clamp(-double(js.size()) / std::min(s, -1e-9), 0.15, 3.0);
}

static double quantile_sorted(const std::vector<double> &v, double q) {
    if (v.empty()) return 1.0;
    double pos = q * double(v.size() - 1);
    size_t lo = static_cast<size_t>(std::floor(pos));
    size_t hi = std::min(v.size() - 1, lo + 1);
    double f = pos - double(lo);
    return v[lo] * (1.0 - f) + v[hi] * f;
}

// ---------- Suite 1: Early 3-body hierarchical collapse ----------
struct Suite1Row {
    std::string yt_bin;
    double q, mu3;
    int n_tot, n_esc, n_badE, n_unres;
    double f_esc, p_ej[3], gamma, max_dE_cons, max_dL_cons;
    double ch_gamma[3], ch_med_E[3];
    int ch_cnt[3];
    double er_q[7];
};

static Suite1Row run_suite1_point(const std::string &yt_bin, double yt_lo, double yt_hi,
                                  double q, double mu3, int N, uint64_t seed) {
    double m[3] = {1.0 / (1.0 + q), q / (1.0 + q), mu3};
    double E0 = m[0] * m[1] / 2.0; // a0 = 1
    double R_esc = std::max(12.0, 3.0 * yt_hi);
    int n_th = (N >= 200) ? 2 : 1;
    std::vector<double> er_th[2], j_th[2];
    std::vector<double> ch_er_th[2][3], ch_j_th[2][3];
    int n_esc[2]={0,0}, n_bad[2]={0,0}, n_un[2]={0,0};
    double maxE[2]={0,0}, maxL[2]={0,0};

    auto worker = [&](int tid) {
        RNG rng(seed + uint64_t(tid) * 1000003ULL);
        for (int k = tid; k < N; k += n_th) {
            State19 s0 = init_early_triplet(q, mu3, yt_lo, yt_hi, rng);
            Outcome out = integrate_logh(s0, m, R_esc, nullptr, 25000.0, 1e-10, 30000);
            if (out.status == 1) {
                ++n_esc[tid];
                double er = out.E_fin / E0;
                er_th[tid].push_back(er);
                j_th[tid].push_back(out.j_fin);
                ch_er_th[tid][out.ej].push_back(er);
                ch_j_th[tid][out.ej].push_back(out.j_fin);
                maxE[tid] = std::max(maxE[tid], out.dE_rel_cons);
                maxL[tid] = std::max(maxL[tid], out.dL_abs_cons);
            } else if (out.status == -1) {
                ++n_bad[tid];
            } else {
                ++n_un[tid];
            }
        }
    };
    if (n_th == 2) {
        std::thread t0(worker, 0), t1(worker, 1);
        t0.join(); t1.join();
    } else {
        worker(0);
    }

    Suite1Row row;
    row.yt_bin = yt_bin; row.q = q; row.mu3 = mu3;
    row.n_tot = N;
    row.n_esc = n_esc[0] + n_esc[1];
    row.n_badE = n_bad[0] + n_bad[1];
    row.n_unres = n_un[0] + n_un[1];
    row.f_esc = double(row.n_esc) / std::max(1, N);
    row.max_dE_cons = std::max(maxE[0], maxE[1]);
    row.max_dL_cons = std::max(maxL[0], maxL[1]);

    std::vector<double> er_all = er_th[0];
    er_all.insert(er_all.end(), er_th[1].begin(), er_th[1].end());
    std::vector<double> j_all = j_th[0];
    j_all.insert(j_all.end(), j_th[1].begin(), j_th[1].end());
    std::sort(er_all.begin(), er_all.end());
    row.gamma = fit_gamma_mle(j_all);

    static constexpr double qlev[7] = {0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 0.95};
    for (int qi = 0; qi < 7; ++qi) row.er_q[qi] = quantile_sorted(er_all, qlev[qi]);

    for (int ch = 0; ch < 3; ++ch) {
        std::vector<double> cer = ch_er_th[0][ch];
        cer.insert(cer.end(), ch_er_th[1][ch].begin(), ch_er_th[1][ch].end());
        std::vector<double> cj = ch_j_th[0][ch];
        cj.insert(cj.end(), ch_j_th[1][ch].begin(), ch_j_th[1][ch].end());
        row.ch_cnt[ch] = static_cast<int>(cer.size());
        row.p_ej[ch] = (row.n_esc > 0) ? double(cer.size()) / row.n_esc : 1.0/3.0;
        if (cer.size() >= 5) {
            std::sort(cer.begin(), cer.end());
            row.ch_med_E[ch] = quantile_sorted(cer, 0.5);
            row.ch_gamma[ch] = fit_gamma_mle(cj);
        } else {
            row.ch_med_E[ch] = row.er_q[3];
            row.ch_gamma[ch] = row.gamma;
        }
    }
    return row;
}

// ---------- Suite 2: Binary-single scattering ----------
struct Suite2Row {
    std::string tag;
    double q, mu3, j0, v_inf, tol;
    int n_close, n_dist;
    double f_esc_close, f_ion_close, f_badE_close, f_unres_close;
    double max_dE_cons, max_dL_cons;
    double gamma_close, mean_dE_rel_close, med_dE_rel_close, p_ej2_close;
    double f_esc_dist, ratio_tau10_to_eq49;
    double sig_djvec2_dist, c_diff_perp; // c_diff_perp = sig_djvec2_dist / (G m a / v_inf^2)
    double c_tide_halo_equiv;            // equivalent C_tide in halo_mc: (c_diff_perp / sqrt(pi)) / (0.5 * sqrt(2*pi)) = c_diff_perp * sqrt(2)/pi
};

static Suite2Row run_suite2_point(const std::string &tag, double q, double mu3, double j0,
                                  double v_inf, int N_close, int N_dist, double tol, uint64_t seed) {
    double m[3] = {1.0 / (1.0 + q), q / (1.0 + q), mu3};
    double E0 = m[0] * m[1] / 2.0, Mtot = 1.0 + mu3;
    double bmax2 = 1.0 + 2.0 * Mtot / (v_inf * v_inf);
    double ah = Mtot / (v_inf * v_inf);

    // Part A: Close encounters (rp <= 1, uniform in b^2)
    std::vector<double> dE_th[2], j_th[2];
    int n_esc[2]={0,0}, n_ion[2]={0,0}, n_bad[2]={0,0}, n_un[2]={0,0}, ej2[2]={0,0};
    double maxE[2]={0,0}, maxL[2]={0,0};
    auto w_close = [&](int tid) {
        RNG rng(seed + uint64_t(tid) * 1000003ULL);
        for (int k = tid; k < N_close; k += 2) {
            double b2 = bmax2 * rng.uniform();
            double rp = -ah + std::sqrt(ah*ah + b2);
            double j0v[3];
            double Rst = 15.0;
            State19 s0 = init_binary_single(q, mu3, j0, v_inf, rp, Rst, rng, j0v);
            Outcome out = integrate_logh(s0, m, Rst, j0v, 30000.0, tol, 35000);
            if (out.status == 1) {
                ++n_esc[tid];
                if (out.ej == 2) ++ej2[tid];
                dE_th[tid].push_back((out.E_fin - E0) / E0);
                j_th[tid].push_back(out.j_fin);
                maxE[tid] = std::max(maxE[tid], out.dE_rel_cons);
                maxL[tid] = std::max(maxL[tid], out.dL_abs_cons);
            } else if (out.status == 2) {
                ++n_ion[tid];
            } else if (out.status == -1) {
                ++n_bad[tid];
            } else {
                ++n_un[tid];
            }
        }
    };
    { std::thread t0(w_close, 0), t1(w_close, 1); t0.join(); t1.join(); }

    Suite2Row row;
    row.tag = tag; row.q = q; row.mu3 = mu3; row.j0 = j0; row.v_inf = v_inf; row.tol = tol;
    row.n_close = N_close; row.n_dist = N_dist;
    int tot_esc = n_esc[0] + n_esc[1], tot_ion = n_ion[0] + n_ion[1];
    row.f_esc_close = double(tot_esc) / N_close;
    row.f_ion_close = double(tot_ion) / N_close;
    row.f_badE_close = double(n_bad[0] + n_bad[1]) / N_close;
    row.f_unres_close = double(n_un[0] + n_un[1]) / N_close;
    row.max_dE_cons = std::max(maxE[0], maxE[1]);
    row.max_dL_cons = std::max(maxL[0], maxL[1]);

    std::vector<double> dE = dE_th[0]; dE.insert(dE.end(), dE_th[1].begin(), dE_th[1].end());
    std::vector<double> jv = j_th[0]; jv.insert(jv.end(), j_th[1].begin(), j_th[1].end());
    if (!dE.empty()) {
        row.mean_dE_rel_close = std::accumulate(dE.begin(), dE.end(), 0.0) / dE.size();
        std::sort(dE.begin(), dE.end());
        row.med_dE_rel_close = quantile_sorted(dE, 0.5);
        row.gamma_close = fit_gamma_mle(jv);
        row.p_ej2_close = double(ej2[0] + ej2[1]) / tot_esc;
    } else {
        row.mean_dE_rel_close = 0.0; row.med_dE_rel_close = 0.0; row.gamma_close = 1.0; row.p_ej2_close = 0.0;
    }

    // Part B: Distant tidal flybys (rp in [1, rp_max]) for sig_tau10 and exact sig_djvec2
    double b_eq49 = std::pow(m[2] * Mtot, 1.0/3.0) / (std::pow(j0, 1.0/3.0) * v_inf);
    double sig_eq49 = PI * b_eq49 * b_eq49;
    double rp_max = (v_inf <= 0.3) ? 45.0 : 25.0;
    double lrp0 = std::log(1.0), lrp1 = std::log(rp_max);
    double tau0 = std::pow(j0, 7.0);
    double sig_t10[2]={0,0}, sig_djv2[2]={0,0};
    int dn_esc[2]={0,0};
    if (N_dist > 0) {
        auto w_dist = [&](int tid) {
            RNG rng(seed + 777777ULL + uint64_t(tid) * 1000003ULL);
            for (int k = tid; k < N_dist; k += 2) {
                double rp = std::exp(lrp0 + (lrp1 - lrp0) * rng.uniform());
                double wt = PI * 2.0 * (rp + ah) * rp * (lrp1 - lrp0) / N_dist;
                double Rst = std::max(15.0, 3.5 * rp);
                double j0v[3];
                State19 s0 = init_binary_single(q, mu3, j0, v_inf, rp, Rst, rng, j0v);
                Outcome out = integrate_logh(s0, m, Rst, j0v, 50000.0, tol, 35000);
                if (out.status == 1) {
                    ++dn_esc[tid];
                    double tau_f = std::pow(out.a_fin, 4.0) * std::pow(out.j_fin, 7.0);
                    if (tau_f > 10.0 * tau0 || tau_f < 0.1 * tau0) sig_t10[tid] += wt;
                    // For genuine non-exchange distant flybys (ej == 2), record |Delta j_vec|^2
                    // (cap grazing resonant captures at |dj|^2 <= 1 to keep variance clean)
                    if (out.ej == 2) {
                        sig_djv2[tid] += wt * std::min(out.dj_vec2, 2.0);
                    }
                }
            }
        };
        std::thread t0(w_dist, 0), t1(w_dist, 1); t0.join(); t1.join();
    }
    row.f_esc_dist = (N_dist > 0) ? double(dn_esc[0] + dn_esc[1]) / N_dist : 0.0;
    double sig_close = PI * bmax2;
    double sig_tau10 = sig_close + sig_t10[0] + sig_t10[1];
    row.ratio_tau10_to_eq49 = sig_tau10 / sig_eq49;
    // Add analytic Heggie-Rasio tail for rp > rp_max: int_{rp_max}^inf (1.23/rp^3) * 2*pi*(rp + ah) drp
    // = 2*pi*1.23 * [1/rp_max + ah/(2*rp_max^2)] * (1 - j0^2)
    double tail_djv2 = 2.0 * PI * 1.23 * (1.0 - j0*j0) * (1.0 / rp_max + ah / (2.0 * rp_max * rp_max));
    row.sig_djvec2_dist = sig_djv2[0] + sig_djv2[1] + tail_djv2;
    // Normalize by G * m_3 * a_0 / v_inf^2 = mu3 / v_inf^2
    row.c_diff_perp = row.sig_djvec2_dist / (mu3 / (v_inf * v_inf));
    // Note: thermally averaged D_perp = n <v_rel Sigma_perp> = (rho/m) * (c_diff_perp * G m a / (sqrt(pi) * sigma))
    // In halo_mc notation D_perp = C_tide * 0.5 * sqrt(2*pi) * G * rho * a / sigma, so
    // C_tide_equiv = (c_diff_perp / sqrt(pi)) / (0.5 * sqrt(2*pi)) = c_diff_perp * sqrt(2) / pi.
    row.c_tide_halo_equiv = row.c_diff_perp * std::sqrt(2.0) / PI;
    return row;
}

int main(int argc, char **argv) {
    std::string out_dir = "data";
    for (int i = 1; i < argc; ++i) {
        if (std::string(argv[i]) == "--out" && i + 1 < argc) out_dir = argv[++i];
    }

    std::cout << "=== [3body] Running Suite 2 (binary-single scattering, LogH+BS) ===\n" << std::flush;
    std::vector<Suite2Row> s2_rows;
    // Reference point (high statistics, tol=1e-10) + tolerance convergence (1e-9, 1e-11) + v_inf & j0 scans
    struct S2Spec { std::string tag; double j0, vinf; int nc, nd; double tol; uint64_t seed; };
    std::vector<S2Spec> s2_specs = {
        {"ref_v0.1_j0.01",      0.01, 0.1,  4000, 2500, 1e-10, 10001},
        {"conv_tol1e-9",        0.01, 0.1,  1500,  800, 1e-9,  10002},
        {"conv_tol1e-11",       0.01, 0.1,  1500,  800, 1e-11, 10003},
        {"scan_v0.03_j0.01",    0.01, 0.03, 1500,  800, 1e-10, 10004},
        {"scan_v0.3_j0.01",     0.01, 0.3,  1500,  800, 1e-10, 10005},
        {"scan_v1.0_j0.01",     0.01, 1.0,  1500,  800, 1e-10, 10006},
        {"scan_v3.0_j0.01",     0.01, 3.0,  1500,  800, 1e-10, 10007},
        {"scan_v0.1_j0.1",      0.1,  0.1,  1500, 1000, 1e-10, 10008},
        {"scan_v0.1_j0.5",      0.5,  0.1,  1500, 1000, 1e-10, 10009},
    };
    for (const auto &sp : s2_specs) {
        auto r = run_suite2_point(sp.tag, 1.0, 0.5, sp.j0, sp.vinf, sp.nc, sp.nd, sp.tol, sp.seed);
        s2_rows.push_back(r);
        std::cout << "  " << std::setw(18) << r.tag
                  << ": f_esc=" << std::fixed << std::setprecision(3) << r.f_esc_close
                  << " f_ion=" << r.f_ion_close << " f_badE=" << std::setprecision(4) << r.f_badE_close
                  << " gam=" << std::setprecision(3) << r.gamma_close
                  << " dE=" << r.mean_dE_rel_close << " (med " << r.med_dE_rel_close << ")"
                  << " p_ej2=" << r.p_ej2_close
                  << " tau10/49=" << std::setprecision(2) << r.ratio_tau10_to_eq49
                  << " C_diff=" << r.c_diff_perp << " (C_tide_eq=" << r.c_tide_halo_equiv << ")\n" << std::flush;
    }

    // Write kernels_suite2.csv and kernels_suite2.json
    {
        std::ofstream fcsv(out_dir + "/kernels_suite2.csv");
        fcsv << "tag,q,mu3,j0,v_inf,tol,n_close,n_dist,f_esc_close,f_ion_close,f_badE_close,f_unres_close,"
             << "max_dE_cons,max_dL_cons,gamma_close,mean_dE_rel_close,med_dE_rel_close,p_ej2_close,"
             << "f_esc_dist,ratio_tau10_to_eq49,sig_djvec2_dist,c_diff_perp,c_tide_halo_equiv\n";
        for (const auto &r : s2_rows) {
            fcsv << r.tag << "," << r.q << "," << r.mu3 << "," << r.j0 << "," << r.v_inf << "," << r.tol << ","
                 << r.n_close << "," << r.n_dist << "," << std::setprecision(8)
                 << r.f_esc_close << "," << r.f_ion_close << "," << r.f_badE_close << "," << r.f_unres_close << ","
                 << r.max_dE_cons << "," << r.max_dL_cons << ","
                 << r.gamma_close << "," << r.mean_dE_rel_close << "," << r.med_dE_rel_close << "," << r.p_ej2_close << ","
                 << r.f_esc_dist << "," << r.ratio_tau10_to_eq49 << "," << r.sig_djvec2_dist << ","
                 << r.c_diff_perp << "," << r.c_tide_halo_equiv << "\n";
        }
        std::ofstream fj(out_dir + "/kernels_suite2.json");
        fj << std::setprecision(8) << "{\n"
           << "  \"method\": \"Mikkola-Tanikawa (1999) Logarithmic Hamiltonian leapfrog + Gragg-Bulirsch-Stoer extrapolation, G=1, M12=1, a0=1\",\n"
           << "  \"reference\": {\n"
           << "    \"tag\": \"" << s2_rows[0].tag << "\",\n"
           << "    \"q\": 1.0, \"mu3\": 0.5, \"j0\": 0.01, \"v_inf\": 0.1,\n"
           << "    \"gamma_close\": " << s2_rows[0].gamma_close << ",\n"
           << "    \"mean_dE_rel_close\": " << s2_rows[0].mean_dE_rel_close << ",\n"
           << "    \"med_dE_rel_close\": " << s2_rows[0].med_dE_rel_close << ",\n"
           << "    \"p_ej2_close\": " << s2_rows[0].p_ej2_close << ",\n"
           << "    \"ratio_tau10_to_eq49\": " << s2_rows[0].ratio_tau10_to_eq49 << ",\n"
           << "    \"c_diff_perp\": " << s2_rows[0].c_diff_perp << ",\n"
           << "    \"c_tide_halo_equiv\": " << s2_rows[0].c_tide_halo_equiv << ",\n"
           << "    \"f_esc_close\": " << s2_rows[0].f_esc_close << ",\n"
           << "    \"f_badE_close\": " << s2_rows[0].f_badE_close << ",\n"
           << "    \"max_dE_cons\": " << s2_rows[0].max_dE_cons << ",\n"
           << "    \"max_dL_cons\": " << s2_rows[0].max_dL_cons << "\n"
           << "  },\n  \"rows\": [\n";
        for (size_t i = 0; i < s2_rows.size(); ++i) {
            const auto &r = s2_rows[i];
            fj << "    {\"tag\":\"" << r.tag << "\",\"q\":" << r.q << ",\"mu3\":" << r.mu3
               << ",\"j0\":" << r.j0 << ",\"v_inf\":" << r.v_inf << ",\"tol\":" << r.tol
               << ",\"n_close\":" << r.n_close << ",\"n_dist\":" << r.n_dist
               << ",\"f_esc_close\":" << r.f_esc_close << ",\"f_ion_close\":" << r.f_ion_close
               << ",\"f_badE_close\":" << r.f_badE_close << ",\"max_dE_cons\":" << r.max_dE_cons
               << ",\"gamma_close\":" << r.gamma_close << ",\"mean_dE_rel_close\":" << r.mean_dE_rel_close
               << ",\"med_dE_rel_close\":" << r.med_dE_rel_close << ",\"p_ej2_close\":" << r.p_ej2_close
               << ",\"ratio_tau10_to_eq49\":" << r.ratio_tau10_to_eq49
               << ",\"c_diff_perp\":" << r.c_diff_perp << ",\"c_tide_halo_equiv\":" << r.c_tide_halo_equiv
               << "}" << (i + 1 < s2_rows.size() ? "," : "") << "\n";
        }
        fj << "  ]\n}\n";
    }

    std::cout << "=== [3body] Running Suite 1 (early 3-body collapse, (q, mu3) grid) ===\n" << std::flush;
    std::vector<Suite1Row> s1_rows;
    std::vector<double> qs = {1.0, 2.0, 5.0, 15.0, 45.0};
    std::vector<double> mus = {0.05, 0.15, 0.5, 1.5, 5.0, 15.0};
    uint64_t s1_seed = 50000;
    for (double q : qs) {
        for (double mu3 : mus) {
            int N = (q == 1.0 && mu3 == 0.5) ? 3500 : 500;
            auto r = run_suite1_point("hier_1.5_4.0", 1.5, 4.0, q, mu3, N, s1_seed++);
            s1_rows.push_back(r);
            if (q == 1.0 || mu3 == 0.5) {
                std::cout << "  hier q=" << std::setw(4) << q << " mu3=" << std::setw(4) << mu3
                          << " (N=" << N << "): f_esc=" << std::setprecision(3) << r.f_esc
                          << " badE=" << r.n_badE << " gam=" << r.gamma
                          << " p=(" << r.p_ej[0] << "," << r.p_ej[1] << "," << r.p_ej[2] << ")"
                          << " medEr=" << r.er_q[3] << "\n" << std::flush;
            }
        }
    }
    // Also compute all_1.0_4.0 for equal-mass + key points
    for (double q : {1.0, 3.0, 15.0}) {
        for (double mu3 : {0.15, 0.5, 1.5, 5.0}) {
            int N = (q == 1.0 && mu3 == 0.5) ? 2000 : 400;
            auto r = run_suite1_point("all_1.0_4.0", 1.0, 4.0, q, mu3, N, s1_seed++);
            s1_rows.push_back(r);
        }
    }
    // Write kernels_suite1.json matching exact schema expected by e3_clustered.py
    {
        std::ofstream fj(out_dir + "/kernels_suite1.json");
        fj << std::setprecision(8) << "[\n";
        for (size_t i = 0; i < s1_rows.size(); ++i) {
            const auto &r = s1_rows[i];
            fj << "  {\n"
               << "    \"yt_bin\": \"" << r.yt_bin << "\",\n"
               << "    \"q\": " << r.q << ", \"mu3\": " << r.mu3 << ",\n"
               << "    \"n_tot\": " << r.n_tot << ", \"n_esc\": " << r.n_esc
               << ", \"n_badE\": " << r.n_badE << ", \"n_unres\": " << r.n_unres << ",\n"
               << "    \"f_esc\": " << r.f_esc << ", \"max_dE_cons\": " << r.max_dE_cons
               << ", \"max_dL_cons\": " << r.max_dL_cons << ",\n"
               << "    \"p_ej0\": " << r.p_ej[0] << ", \"p_ej1\": " << r.p_ej[1] << ", \"p_ej2\": " << r.p_ej[2] << ",\n"
               << "    \"gamma\": " << r.gamma << ",\n"
               << "    \"er_quantiles\": [";
            for (int qi = 0; qi < 7; ++qi) fj << r.er_q[qi] << (qi < 6 ? ", " : "");
            fj << "],\n    \"channels\": {\n";
            for (int ch = 0; ch < 3; ++ch) {
                fj << "      \"" << ch << "\": {\"count\": " << r.ch_cnt[ch]
                   << ", \"gamma\": " << r.ch_gamma[ch]
                   << ", \"med_E_ratio\": " << r.ch_med_E[ch] << "}"
                   << (ch < 2 ? "," : "") << "\n";
            }
            fj << "    }\n  }" << (i + 1 < s1_rows.size() ? "," : "") << "\n";
        }
        fj << "]\n";
    }
    std::cout << "=== [3body] Wrote kernels_suite1.json, kernels_suite2.json, kernels_suite2.csv ===\n";
    return 0;
}
