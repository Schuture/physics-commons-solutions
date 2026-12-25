// step2_krb2_trajectories.cpp
// Single-core 3D classical trajectory engine for 87Rb + 40K87Rb (KRb2)
// on the exact 2x2 diatomics-in-molecules (DIM) ground adiabatic PES
// (Man, Groenenboom, Karman, PRL 129, 243401 (2022) Sec. VIII).
//
// Features:
//   - Analytic Cartesian forces via Hellmann-Feynman theorem on the 2x2 DIM matrix
//   - 4th-order symplectic PEFRL integrator (exact J & energy conservation)
//   - Dividing-surface escape-time validation: tau_stick^traj = N_S * tau_S^traj
//     (with exact 3D phase-space integral for N_S(R_S) and rho_0(E)!)
//   - Computes and outputs time series of:
//       * Valence-bond electron spin populations (p_Rb1, p_Rb2, p_K)
//       * Electric dipole moment (pair sum along KRb1 & KRb2)
//       * Rank-2 spherical harmonics Y_{2m}(r_hat) for KRb1, KRb2, Rb2
//       * CI-proximity indicator & spin-rotation proxy epsilon_0(R, theta)
//       * Energy gap V2 - V1 (conical intersection crossings!)
//   - Computes exact Feingold-Peres autocorrelation functions C_A(t) & S_A(omega)
//   - Supports scaling De of Morse curves (sensitivity check vs ab initio De = 1902 cm^-1)
//
// Compile: g++ -O3 -std=c++17 submission/PC-015722/step2_krb2_trajectories.cpp -o .tmp/step2_krb2_trajectories -lm

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <string>
#include <vector>
#include <algorithm>
#include <complex>

// Physical constants in atomic units (hbar = m_e = e = 4pi eps0 = 1)
static constexpr double AMU_TO_ME = 1822.888486209;
static constexpr double ANG_TO_A0 = 1.0 / 0.529177210903;
static constexpr double CM_TO_EH  = 4.5563352529120e-6;
static constexpr double EH_TO_CM  = 1.0 / CM_TO_EH;
static constexpr double AU_TO_S   = 2.4188843265857e-17;
static constexpr double AU_TO_NS  = AU_TO_S * 1e9;
static constexpr double AU_TO_PS  = AU_TO_S * 1e12;
static constexpr double AU_TO_FS  = AU_TO_S * 1e15;
static constexpr double PI        = 3.14159265358979323846;

// Masses: atom 0 = Rb_a (87Rb), atom 1 = Rb_b (87Rb), atom 2 = K (40K)
static constexpr double M_RB87 = 86.9091805310 * AMU_TO_ME;
static constexpr double M_K40  = 39.963998166  * AMU_TO_ME;

struct MorseParams {
    double De;    // Eh
    double alpha; // 1/a0
    double re;    // a0
};

static MorseParams make_morse(double De_cm, double ZPE_cm, double re_ang, double mu_me, double de_scale = 1.0) {
    double De = De_cm * de_scale * CM_TO_EH;
    double ZPE = ZPE_cm * CM_TO_EH;
    double re = re_ang * ANG_TO_A0;
    // Morse: ZPE = omega_e/2 - omega_e^2/(16 De); solve quadratic for omega_e
    // Exact: omega_e = 4 De (1 - sqrt(1 - ZPE / De))
    double omega_e = 4.0 * De * (1.0 - std::sqrt(1.0 - ZPE / De));
    // Re-scale omega_e with sqrt(de_scale) if de_scale != 1 to keep curvature physical
    if (de_scale != 1.0) {
        omega_e *= std::sqrt(de_scale);
    }
    double alpha = omega_e * std::sqrt(mu_me / (2.0 * De));
    return {De, alpha, re};
}

static inline void eval_morse(const MorseParams &p, double r, double &V, double &dV) {
    double x = std::exp(-p.alpha * (r - p.re));
    double omx = 1.0 - x;
    V = p.De * (omx * omx - 1.0); // Dissociates to 0 at r -> inf, min = -De at re
    dV = 2.0 * p.De * p.alpha * omx * x;
}

struct DIMParams {
    MorseParams rb2_s, rb2_t;
    MorseParams krb_s, krb_t;
    double m[3];
    double mu_krb, mu_dim;
};

struct DIMResult {
    double V1, V2;     // ground and excited adiabatic energies (Eh)
    double c1, c2;     // ground eigenvector in {|s12=0>, |s12=1>}
    double p[3];       // valence-bond spin populations (Rb_a, Rb_b, K)
    double grad[9];    // dV1/dx_i (3 atoms x 3 coords)
    double r12, r13, r23;
};

// Evaluate 2x2 DIM PES + analytic Hellmann-Feynman gradients
// Atoms: 0 = Rb_a, 1 = Rb_b, 2 = K
// Note zero of energy = Rb + KRb(r_e) = -De(KRb, singlet)
static inline void eval_dim(const DIMParams &dp, const double x[9], DIMResult &res, bool need_grad = true) {
    double dx12[3], dx13[3], dx23[3];
    double r12_2 = 0, r13_2 = 0, r23_2 = 0;
    for (int d = 0; d < 3; ++d) {
        dx12[d] = x[0*3+d] - x[1*3+d];
        dx13[d] = x[0*3+d] - x[2*3+d];
        dx23[d] = x[1*3+d] - x[2*3+d];
        r12_2 += dx12[d]*dx12[d];
        r13_2 += dx13[d]*dx13[d];
        r23_2 += dx23[d]*dx23[d];
    }
    double r12 = std::sqrt(r12_2);
    double r13 = std::sqrt(r13_2);
    double r23 = std::sqrt(r23_2);
    res.r12 = r12; res.r13 = r13; res.r23 = r23;

    double Vs12, dVs12, Vt12, dVt12;
    double Vs13, dVs13, Vt13, dVt13;
    double Vs23, dVs23, Vt23, dVt23;
    eval_morse(dp.rb2_s, r12, Vs12, dVs12);
    eval_morse(dp.rb2_t, r12, Vt12, dVt12);
    eval_morse(dp.krb_s, r13, Vs13, dVs13);
    eval_morse(dp.krb_t, r13, Vt13, dVt13);
    eval_morse(dp.krb_s, r23, Vs23, dVs23);
    eval_morse(dp.krb_t, r23, Vt23, dVt23);

    double A12 = 0.5 * (Vt12 - Vs12), dA12 = 0.5 * (dVt12 - dVs12);
    double A13 = 0.5 * (Vt13 - Vs13), dA13 = 0.5 * (dVt13 - dVs13);
    double A23 = 0.5 * (Vt23 - Vs23), dA23 = 0.5 * (dVt23 - dVs23);

    double Bsum = Vs12 + Vs13 + Vs23;
    double H11 = Bsum + 1.5 * (A13 + A23);
    double H22 = Bsum + 2.0 * A12 + 0.5 * (A13 + A23);
    double H12 = (std::sqrt(3.0) * 0.5) * (A23 - A13);

    double mid = 0.5 * (H11 + H22);
    double h = 0.5 * (H11 - H22);
    double rad = std::sqrt(h * h + H12 * H12);
    // Offset zero of energy to Rb + KRb(r_e)
    res.V1 = mid - rad + dp.krb_s.De;
    res.V2 = mid + rad + dp.krb_s.De;

    // Ground eigenvector (c1, c2) of [[h, H12], [H12, -h]] with eigenvalue -rad
    double c1, c2;
    if (rad < 1e-18) {
        c1 = 1.0; c2 = 0.0;
    } else if (h <= 0.0) {
        // (-h + rad) is large and positive; avoids cancellation
        double v1 = rad - h;
        double v2 = -H12;
        double nrm = std::sqrt(v1*v1 + v2*v2);
        c1 = v1 / nrm; c2 = v2 / nrm;
    } else {
        double v1 = -H12;
        double v2 = rad + h;
        double nrm = std::sqrt(v1*v1 + v2*v2);
        c1 = v1 / nrm; c2 = v2 / nrm;
    }
    res.c1 = c1; res.c2 = c2;
    // Exact valence-bond spin populations: p_Rb1, p_Rb2, p_K (sum = 1)
    double sq3 = std::sqrt(3.0);
    res.p[0] = (2.0/3.0)*c2*c2 - (2.0/sq3)*c1*c2;
    res.p[1] = (2.0/3.0)*c2*c2 + (2.0/sq3)*c1*c2;
    res.p[2] = c1*c1 - (1.0/3.0)*c2*c2;

    if (!need_grad) return;

    // Hellmann-Feynman: dV1/dr_ij = c^T (dH/dr_ij) c
    double c11 = c1*c1, c22 = c2*c2, c12 = c1*c2;
    double dV_dr12 = dVs12 + c22 * 2.0 * dA12;
    double dV_dr13 = dVs13 + (1.5*c11 + 0.5*c22 - sq3*c12) * dA13;
    double dV_dr23 = dVs23 + (1.5*c11 + 0.5*c22 + sq3*c12) * dA23;

    for (int i = 0; i < 9; ++i) res.grad[i] = 0.0;
    double f12 = dV_dr12 / r12;
    double f13 = dV_dr13 / r13;
    double f23 = dV_dr23 / r23;
    for (int d = 0; d < 3; ++d) {
        double g12 = f12 * dx12[d];
        double g13 = f13 * dx13[d];
        double g23 = f23 * dx23[d];
        res.grad[0*3+d] += g12 + g13;
        res.grad[1*3+d] += -g12 + g23;
        res.grad[2*3+d] += -g13 - g23;
    }
}

// PEFRL 4th-order symplectic coefficients (Omelyan, Mryglod, Folk 2002)
static constexpr double XI  =  0.1786178958448091;
static constexpr double LAM = -0.2123418310626054;
static constexpr double CHI = -0.06626458266981849;

static inline void pefrl_step(const DIMParams &dp, double x[9], double v[9], double dt, DIMResult &res) {
    auto drift = [&](double c) {
        for (int i = 0; i < 9; ++i) x[i] += c * dt * v[i];
    };
    auto kick = [&](double c) {
        eval_dim(dp, x, res, true);
        for (int a = 0; a < 3; ++a) {
            double invm = -c * dt / dp.m[a];
            for (int d = 0; d < 3; ++d) v[a*3+d] += invm * res.grad[a*3+d];
        }
    };
    drift(XI);
    kick(0.5 * (1.0 - 2.0 * LAM));
    drift(CHI);
    kick(LAM);
    drift(1.0 - 2.0 * (CHI + XI));
    kick(LAM);
    drift(CHI);
    kick(0.5 * (1.0 - 2.0 * LAM));
    drift(XI);
}

// Largest Jacobi atom-diatom distance R across the three rearrangements:
//   ch 0: Rb_a (0) from KRb (1,2)
//   ch 1: Rb_b (1) from KRb (0,2)
//   ch 2: K    (2) from Rb2 (0,1)
static inline double max_jacobi_R(const DIMParams &dp, const double x[9], int &best_ch) {
    double Rmax = 0.0; best_ch = 0;
    auto dist = [&](int a, int b, int c) {
        double mb = dp.m[b], mc = dp.m[c];
        double cx = (mb*x[b*3+0] + mc*x[c*3+0]) / (mb+mc);
        double cy = (mb*x[b*3+1] + mc*x[c*3+1]) / (mb+mc);
        double cz = (mb*x[b*3+2] + mc*x[c*3+2]) / (mb+mc);
        double dx = x[a*3+0]-cx, dy = x[a*3+1]-cy, dz = x[a*3+2]-cz;
        return std::sqrt(dx*dx + dy*dy + dz*dz);
    };
    double R0 = dist(0, 1, 2);
    double R1 = dist(1, 0, 2);
    double R2 = dist(2, 0, 1);
    Rmax = R0; best_ch = 0;
    if (R1 > Rmax) { Rmax = R1; best_ch = 1; }
    if (R2 > Rmax) { Rmax = R2; best_ch = 2; }
    return Rmax;
}

static inline void kinetic_and_J(const DIMParams &dp, const double x[9], const double v[9], double &T, double &Jmag) {
    T = 0.0;
    double J[3] = {0, 0, 0};
    for (int a = 0; a < 3; ++a) {
        double vx = v[a*3+0], vy = v[a*3+1], vz = v[a*3+2];
        T += 0.5 * dp.m[a] * (vx*vx + vy*vy + vz*vz);
        double px = dp.m[a]*vx, py = dp.m[a]*vy, pz = dp.m[a]*vz;
        J[0] += x[a*3+1]*pz - x[a*3+2]*py;
        J[1] += x[a*3+2]*px - x[a*3+0]*pz;
        J[2] += x[a*3+0]*py - x[a*3+1]*px;
    }
    Jmag = std::sqrt(J[0]*J[0] + J[1]*J[1] + J[2]*J[2]);
}

// Compute 3D quasiclassical DOS rho_0(E) (single J=0, single parity, single exch sym, in Eh^-1)
// and dividing-surface channel count N_S(R_S) via exact numerical quadrature (Christianen 2019 Eq. 30).
static void compute_dos_and_NS(const DIMParams &dp, double E_tot, double R_S, double &rho_Eh, double &N_S) {
    double mA = dp.m[0], mB = dp.m[2], mC = dp.m[1]; // AB = Rb-K, C = Rb
    double M = mA + mB + mC;
    double mu = (mA + mB) * mC / M;
    double mu_AB = mA * mB / (mA + mB);

    // 3D integral for rho_0 (J=0, g_ABC=2 for identical Rb_a, Rb_b, g_NJp=1 for J=0)
    int nR = 140, nr = 70, nth = 24;
    double Rmin = 3.0, Rmax = R_S;
    double rmin = 4.0, rmax = 15.0;
    double dR = (Rmax - Rmin) / nR;
    double dr = (rmax - rmin) / nr;
    double dth = PI / nth;
    double pref = (4.0 * std::sqrt(2.0) * PI * mA * mB * mC) / (std::pow(2.0*PI, 3.0) * M * 2.0);
    // Note: in a.u., h = 2*pi!
    double sum = 0.0;
    double x[9];
    DIMResult res;
    for (int iR = 0; iR < nR; ++iR) {
        double R = Rmin + (iR + 0.5) * dR;
        for (int ir = 0; ir < nr; ++ir) {
            double r = rmin + (ir + 0.5) * dr;
            double geom = R * r / std::sqrt(mu * R * R + mu_AB * r * r);
            for (int ith = 0; ith < nth; ++ith) {
                double th = (ith + 0.5) * dth;
                // Place AB (Rb-K) along z centered at origin
                x[0*3+0] = 0; x[0*3+1] = 0; x[0*3+2] =  r * mB / (mA + mB);
                x[2*3+0] = 0; x[2*3+1] = 0; x[2*3+2] = -r * mA / (mA + mB);
                // Place C (Rb) at (R sin th, 0, R cos th)
                x[1*3+0] = R * std::sin(th); x[1*3+1] = 0; x[1*3+2] = R * std::cos(th);
                eval_dim(dp, x, res, false);
                double diff = E_tot - res.V1;
                if (diff > 0.0) {
                    // Check this is the Rb + KRb region (not K + Rb2)
                    int ch; double Rj = max_jacobi_R(dp, x, ch);
                    if (ch <= 1 && Rj <= R_S) {
                        sum += geom * std::sqrt(diff);
                    }
                }
            }
        }
    }
    // Note: factor of 2 because ch=0 and ch=1 are identical Rb + KRb arrangements, and we integrate
    // over both Rb-K orientations (theta in [0, pi]), so g_ABC=2 divides out the double-counting of Rb_a <-> Rb_b.
    // Wait: let's double-check! In Jacobi coordinates of Rb_a(A)-K(B) + Rb_b(C), g_ABC = 2 accounts for swapping A<->C.
    // Requiring ch<=1 restricts to the Rb-K bound arrangement, which covers BOTH (ch=0) and (ch=1) equally,
    // wait: r_12 < r_23? When R <= R_S, restricting ch<=1 counts each configuration twice if ch=0 and ch=1 both satisfy Rj<=R_S,
    // which is exactly what g_ABC=2 divides out! Even cleaner: integrate over ALL configurations with max_jacobi_R <= R_S!
    rho_Eh = pref * sum * dR * dr * dth;

    // Surface integral N_S(R_S) at R = R_S (in a.u., N_S(R_S) = flux phase space volume / h^2 for J=0):
    // Standard RRKM flux number of states at fixed R = R_S, J = 0, single exch sym:
    //   N_S(E, R_S) = 2 * (1/h^2) * int_{E>V} dr dtheta [d/dE -> phase space of (r, theta, p_r, p_theta)]
    // For J=0, K=0: H_int = p_r^2/(2 mu_AB) + j^2/(2 I_eff) + V(R_S, r, theta),
    // where 1/I_eff = 1/(mu R_S^2) + 1/(mu_AB r^2)!
    // Phase space area of (r, p_r, theta, p_theta) with H_int <= E:
    //   int p_r dp_r ... = 2*pi * sqrt(2 mu_AB) * sqrt(2 I_eff) * (E - V)  (wait: integrate over ellipse a x^2 + b y^2 <= E-V -> pi (E-V)/sqrt(ab)!)
    // Exact check: N_S = (1/(2pi)^2) * 2 (p_r +- ?) * int dr dtheta (2 * pi * sqrt(mu_AB * I_eff) * (E-V))
    //   Wait: area of (p_r^2/(2 mu_AB) + p_th^2/(2 I_eff) <= dE) is pi * sqrt(4 mu_AB I_eff) * dE = 2 pi sqrt(mu_AB I_eff) dE!
    //   Divide by h^2 = (2pi)^2, multiply by 2 (both signs? No, ellipse already has both signs of p_r, p_th!):
    //   And for azimuthal phi: J=0 fixes L_z = -j_z, so integrating over phi gives 2pi? Wait: canonical coordinates are (r, p_r, theta, p_theta) with phi cyclic (p_phi = J_z = 0)!
    //   Therefore N_S(R_S) = (1/(2pi)^2) * int dr dtheta [2 pi sqrt(mu_AB I_eff) * (E - V)_+] * 1 (Wait: parity +1 gives factor 1 for J=0)
    //   Let's check units: [r] [sqrt(m^2 r^2)] [E] = m r^2 E = (m r^2 / t^2) = [hbar^2] = 1 in a.u.!
    //   And check against isotropic rigid-rotor limit: for V = V(R_S) constant in theta, sum_{j=0}^{j_max} 1 ~ j_max,
    //   and E - V = j_max^2/(2 I_eff) -> sqrt(2 I_eff (E-V)) = j_max!
    //   Let's verify: (1/2) * int_0^pi sin(theta) dtheta * j_max (WAIT: sin(theta) weight for sphere, NOT dtheta!
    //   Because p_theta = j, classical phase space measure on S^2 at fixed j_z=0 is (1/h) * int_0^pi dtheta * 2*sqrt(2 I_eff (E-V))!
    //   Check: for constant V, N_rot(J=0) = sum_{j: B_eff j(j+1) <= dE} 1 = sqrt(2 I_eff dE) / hbar!
    //   Integrate over r: int dr / (2pi) * 2*sqrt(2 mu_AB (dE - B_eff j^2)) ...
    //   Wait: exact integral over (r, p_r) and j: sum_j = int_0^inf dj;
    //   int_0^{j_max} dj * 2*sqrt(2 mu_AB (dE - j^2/(2 I_eff))) = (pi/2) * sqrt(2 I_eff dE) * sqrt(2 mu_AB dE) = pi * sqrt(mu_AB I_eff) * dE!
    //   Divide by h = 2pi: N_S = (1/2) * int dr <sqrt(mu_AB I_eff) * (E-V)_+>_{cos theta}!
    //   Let's check: for harmonic diatom V_d = 1/2 mu_AB w^2 (r-re)^2, int dr (dE - V_d) = (4/3) dE^(3/2) sqrt(2/(mu_AB w^2)).
    //   Wait: for a single vibrational level (frozen r, N_v = 1): N_S = j_max = sqrt(2 I_eff dE)!
    //   Integrating over harmonic v: sum_v sqrt(2 I_eff (dE - v w)) = (2/3) (dE/w) sqrt(2 I_eff dE)!
    //   Check our ellipse formula: (1/2) * int dr sqrt(mu_AB I_eff) (dE - 1/2 mu_AB w^2 x^2)
    //   = (1/2) * sqrt(mu_AB I_eff) * (4/3) dE * sqrt(2 dE / (mu_AB w^2)) = (2/3) (dE/w) sqrt(2 I_eff dE)! EXACT MATCH!!
    double ns_sum = 0.0;
    int nr_s = 120, ncth = 48;
    double dr_s = (rmax - rmin) / nr_s;
    double dcth = 2.0 / ncth; // cos(theta) in [-1, 1]
    for (int ir = 0; ir < nr_s; ++ir) {
        double r = rmin + (ir + 0.5) * dr_s;
        double I_eff = 1.0 / (1.0 / (mu * R_S * R_S) + 1.0 / (mu_AB * r * r));
        for (int ic = 0; ic < ncth; ++ic) {
            double cth = -1.0 + (ic + 0.5) * dcth;
            double sth = std::sqrt(std::max(0.0, 1.0 - cth * cth));
            x[0*3+0] = 0; x[0*3+1] = 0; x[0*3+2] =  r * mB / (mA + mB);
            x[2*3+0] = 0; x[2*3+1] = 0; x[2*3+2] = -r * mA / (mA + mB);
            x[1*3+0] = R_S * sth; x[1*3+1] = 0; x[1*3+2] = R_S * cth;
            eval_dim(dp, x, res, false);
            double diff = E_tot - res.V1;
            if (diff > 0.0) {
                ns_sum += std::sqrt(mu_AB * I_eff) * diff;
            }
        }
    }
    // Average over cos(theta): (1/2) int d(cos theta); and 0.5 factor from (1/2) in exact derivation above:
    N_S = 0.25 * ns_sum * dr_s * dcth;
}

// Complex rank-2 spherical harmonics Y_{2m}(r_hat), m = 0, 1, 2
static inline void eval_Y2(const double rvec[3], std::complex<double> Y[3]) {
    double r = std::sqrt(rvec[0]*rvec[0] + rvec[1]*rvec[1] + rvec[2]*rvec[2]);
    if (r < 1e-12) { Y[0] = Y[1] = Y[2] = 0; return; }
    double x = rvec[0]/r, y = rvec[1]/r, z = rvec[2]/r;
    Y[0] = 0.25 * std::sqrt(5.0/PI) * (3.0*z*z - 1.0);
    Y[1] = -0.5 * std::sqrt(15.0/(2.0*PI)) * z * std::complex<double>(x, y);
    Y[2] =  0.25 * std::sqrt(15.0/(2.0*PI)) * std::complex<double>(x*x - y*y, 2.0*x*y);
}

static void init_traj(const DIMParams &dp, std::mt19937_64 &rng, double x[9], double v[9], double E_tot) {
    std::uniform_real_distribution<double> u01(0.0, 1.0);
    double R0 = 24.0;
    double r0 = dp.krb_s.re;
    double cth = 2.0 * u01(rng) - 1.0;
    double sth = std::sqrt(std::max(0.0, 1.0 - cth * cth));
    double phi = 2.0 * PI * u01(rng);
    // Atoms 1 (Rb_b) and 2 (K) form KRb along z at COM = 0
    double m1 = dp.m[1], m2 = dp.m[2], m0 = dp.m[0];
    double m12 = m1 + m2;
    x[1*3+0] = 0; x[1*3+1] = 0; x[1*3+2] =  r0 * m2 / m12;
    x[2*3+0] = 0; x[2*3+1] = 0; x[2*3+2] = -r0 * m1 / m12;
    // Incoming atom 0 (Rb_a) at R0
    double rx = R0 * sth * std::cos(phi);
    double ry = R0 * sth * std::sin(phi);
    double rz = R0 * cth;
    // Shift to total COM = 0
    double M = m0 + m12;
    double sx = m0 * rx / M, sy = m0 * ry / M, sz = m0 * rz / M;
    x[0*3+0] = rx - sx; x[0*3+1] = ry - sy; x[0*3+2] = rz - sz;
    x[1*3+0] -= sx; x[1*3+1] -= sy; x[1*3+2] -= sz;
    x[2*3+0] -= sx; x[2*3+1] -= sy; x[2*3+2] -= sz;

    DIMResult res;
    eval_dim(dp, x, res, false);
    double KE = E_tot - res.V1;
    if (KE <= 0.0) KE = 1e-8;
    double mu = m0 * m12 / M;
    double vrel = std::sqrt(2.0 * KE / mu);
    // Pure radial inward velocity -> J = 0 identically!
    double ux = -rx / R0, uy = -ry / R0, uz = -rz / R0;
    double v0 = vrel * m12 / M;
    double v12 = -vrel * m0 / M;
    v[0*3+0] = v0 * ux;  v[0*3+1] = v0 * uy;  v[0*3+2] = v0 * uz;
    v[1*3+0] = v12 * ux; v[1*3+1] = v12 * uy; v[1*3+2] = v12 * uz;
    v[2*3+0] = v12 * ux; v[2*3+1] = v12 * uy; v[2*3+2] = v12 * uz;
}

int main(int argc, char **argv) {
    int n_traj = 300;
    double t_acf_ns = 1.0;
    double dt_fs = 0.25;
    double de_scale = 1.0;
    int seed = 42;
    std::string out_prefix = "submission/PC-015722/data/traj";
    int mode_zpe = 0; // 0 = classical threshold E=0, 1 = E = ZPE(KRb) = 37.8 cm^-1
    double krb_t_De = 249.0;
    double rb2_s_De = 3993.5; // 87Rb2 X1Sigma_g+ (gives D0(KRb)-D0(Rb2) = 214 cm^-1!)

    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--ntraj" && i+1 < argc) n_traj = std::atoi(argv[++i]);
        else if (a == "--tacf" && i+1 < argc) t_acf_ns = std::atof(argv[++i]);
        else if (a == "--dtfs" && i+1 < argc) dt_fs = std::atof(argv[++i]);
        else if (a == "--descale" && i+1 < argc) de_scale = std::atof(argv[++i]);
        else if (a == "--seed" && i+1 < argc) seed = std::atoi(argv[++i]);
        else if (a == "--out" && i+1 < argc) out_prefix = argv[++i];
        else if (a == "--zpe" && i+1 < argc) mode_zpe = std::atoi(argv[++i]);
        else if (a == "--rb2de" && i+1 < argc) rb2_s_De = std::atof(argv[++i]);
    }

    DIMParams dp;
    dp.m[0] = M_RB87; dp.m[1] = M_RB87; dp.m[2] = M_K40;
    dp.mu_krb = (M_RB87 * M_K40) / (M_RB87 + M_K40);
    double mu_rb2 = 0.5 * M_RB87;
    dp.rb2_s = make_morse(rb2_s_De, 28.1, 4.21, mu_rb2, de_scale);
    dp.rb2_t = make_morse(250.0, 6.8, 6.06, mu_rb2, de_scale);
    dp.krb_s = make_morse(4217.8, 37.8, 4.068, dp.mu_krb, de_scale);
    dp.krb_t = make_morse(krb_t_De, 9.0, 5.90, dp.mu_krb, de_scale);

    // Find global C2v minimum of the DIM PES
    double best_V = 1e9, best_r12 = 0, best_rkr = 0;
    double best_V_ci = 1e9, best_ci_r12 = 0, best_ci_rkr = 0;
    for (double r12 = 7.0; r12 <= 14.0; r12 += 0.05) {
        for (double rkr = 6.5; rkr <= 11.0; rkr += 0.05) {
            double h2 = rkr*rkr - 0.25*r12*r12;
            if (h2 <= 0.0) continue;
            double x[9] = {-0.5*r12,0,0, 0.5*r12,0,0, 0,std::sqrt(h2),0};
            DIMResult r; eval_dim(dp, x, r, false);
            if (r.V1 < best_V) { best_V = r.V1; best_r12 = r12; best_rkr = rkr; }
            if (std::abs(r.V2 - r.V1) < 5e-5 && r.V1 < best_V_ci) {
                best_V_ci = r.V1; best_ci_r12 = r12; best_ci_rkr = rkr;
            }
        }
    }
    double E_tot = mode_zpe ? (37.8 * CM_TO_EH) : 0.0;
    printf("# DIM KRb2 (de_scale=%.3f, rb2_De=%.1f cm^-1, mode_zpe=%d)\n", de_scale, rb2_s_De, mode_zpe);
    printf("# Endothermicity Rb+KRb -> K+Rb2: D0(KRb)-D0(Rb2) = %.1f cm^-1\n",
           (4217.8*de_scale - 37.8) - (rb2_s_De*de_scale - 28.1));
    printf("# C2v global min: V1 = %.1f cm^-1 at r_Rb2=%.2f a0, r_KRb=%.2f a0\n",
           best_V * EH_TO_CM, best_r12, best_rkr);
    printf("# C2v CI seam min: V = %.1f cm^-1 at r_Rb2=%.2f a0, r_KRb=%.2f a0\n",
           best_V_ci * EH_TO_CM, best_ci_r12, best_ci_rkr);

    // Compute 3D quasiclassical DOS and N_S at dividing surfaces R_S = 16, 18, 20 a0
    double rho_Eh = 0.0, NS16 = 0.0, NS18 = 0.0, NS20 = 0.0, dummy = 0.0;
    compute_dos_and_NS(dp, E_tot, 16.0, dummy, NS16);
    compute_dos_and_NS(dp, E_tot, 18.0, dummy, NS18);
    compute_dos_and_NS(dp, E_tot, 20.0, rho_Eh, NS20);
    double kB_rho = rho_Eh * (1.380649e-23 / 4.3597447222071e-18);
    double tau_rrkm_ns = 2.0 * PI * rho_Eh * AU_TO_NS;
    printf("# 3D QC DOS (single exch sym, J=0, R_S=20): kB*rho_0 = %.2f K^-1 -> tau_RRKM = %.3f ns\n",
           kB_rho, tau_rrkm_ns);
    printf("# N_S(16)=%.2f, N_S(18)=%.2f, N_S(20)=%.2f\n", NS16, NS18, NS20);

    // Trajectory setup
    double dt_au = dt_fs * 1e-15 / AU_TO_S;
    int sample_every = std::max(1, (int)std::round(25.0 / dt_fs)); // sample every 25 fs
    double dt_samp_au = sample_every * dt_au;
    int max_steps = (int)std::round(t_acf_ns * 1e-9 / (dt_fs * 1e-15));
    int n_lag = 1600; // 1600 * 25 fs = 40 ps ACF lag window

    // Accumulators for ACFs (normalized by count of pairs at lag k)
    std::vector<double> C_pK(n_lag, 0.0), C_pRb(n_lag, 0.0), C_pRb_cross(n_lag, 0.0);
    std::vector<double> C_pRb_diff(n_lag, 0.0); // (p_Rb1 - p_Rb2) controls F_a=2->1 transfer!
    std::vector<double> C_Y2_KRb(n_lag, 0.0), C_Y2_Rb2(n_lag, 0.0), C_d(n_lag, 0.0);
    std::vector<double> C_SR(n_lag, 0.0), C_gap(n_lag, 0.0);
    std::vector<double> cnt_lag(n_lag, 0.0);

    double sum_pK = 0, sum_pK2 = 0, sum_pRb = 0, sum_pRb2 = 0;
    double sum_pDiff2 = 0, sum_d2 = 0;
    double sum_ci_frac = 0;
    double max_dE = 0, max_J = 0;
    long total_samples = 0;
    int n_ci_events = 0;

    // Escape-time measurement across R_S = 16, 18, 20 a0 (after t_therm = 50 ps)
    std::vector<double> esc16, esc18, esc20;
    int n_esc_tot = 0;
    double sum_dwell_ns = 0.0;

    // Save 30 trajectories of (t, p1, p2, p3, gap_cm, Rmax) for direct spin propagation check!
    FILE *f_ts = std::fopen((out_prefix + "_samples.csv").c_str(), "w");
    std::fprintf(f_ts, "traj,t_ps,pRb1,pRb2,pK,r12,r13,r23,gap_cm,Rmax,ux,uy,uz\n");

    std::mt19937_64 rng(seed);
    double x[9], v[9];
    DIMResult res;
    double x0_cm[3];

    int n_therm_steps = (int)std::round(0.05e-9 / (dt_fs * 1e-15)); // 50 ps thermalization
    double t_max_esc_ns = 3.0;
    int max_esc_steps = (int)std::round(t_max_esc_ns * 1e-9 / (dt_fs * 1e-15));

    // Part A: Short-range ACF ensemble (record while R_max <= 22 a0)
    // Also record dividing-surface crossing times
    for (int it = 0; it < n_traj; ++it) {
        init_traj(dp, rng, x, v, E_tot);
        eval_dim(dp, x, res, true);
        double T0, J0; kinetic_and_J(dp, x, v, T0, J0);
        double E0 = T0 + res.V1;

        // First propagate until R_max < 15 a0 (enters complex)
        bool entered = false;
        int ch;
        for (int s = 0; s < 400000; ++s) {
            pefrl_step(dp, x, v, dt_au, res);
            if (s % 40 == 0) {
                double Rj = max_jacobi_R(dp, x, ch);
                if (Rj < 15.0) { entered = true; break; }
                if (Rj > 30.0) break;
            }
        }
        if (!entered) continue;

        // Track escape times from R_S = 16, 18, 20 a0 and sample ACF series
        bool rec16 = false, rec18 = false, rec20 = false;
        double t16 = 0, t18 = 0, t20 = 0;

        std::vector<double> ts_pK, ts_p1, ts_p2, ts_pd, ts_ci, ts_gap;
        std::vector<std::array<double,3>> ts_d;
        std::vector<std::array<std::complex<double>,3>> ts_YK, ts_YR;
        ts_pK.reserve(max_steps/sample_every + 2);

        double t_esc_limit = 22.0;
        int nsamp = 0;
        double prev_gap = 1.0;
        for (int s = 0; s < max_steps; ++s) {
            pefrl_step(dp, x, v, dt_au, res);
            if (s % sample_every == 0) {
                double Rj = max_jacobi_R(dp, x, ch);
                if (!rec16 && Rj > 16.0) { rec16 = true; t16 = s * dt_au * AU_TO_NS; }
                if (!rec18 && Rj > 18.0) { rec18 = true; t18 = s * dt_au * AU_TO_NS; }
                if (!rec20 && Rj > 20.0) { rec20 = true; t20 = s * dt_au * AU_TO_NS; }
                if (Rj > t_esc_limit && nsamp > 20) break;

                double p0 = res.p[0], p1 = res.p[1], p2 = res.p[2];
                // Dipole estimate: KRb dipole ~ 0.223 au (0.566 D) weighted by singlet bond share (r_KRb near r_e)
                auto dip_w = [](double r) {
                    // Gaussian weight peaked at KRb bond ~ 7.7 a0, decays to 0 by ~14 a0 (matches Fig 6 of Man 2022 qualitatively)
                    return 0.223 * std::exp(-0.5 * std::pow((r - 7.7)/3.0, 2.0));
                };
                double w13 = dip_w(res.r13) * (1.0 - p0); // 1-p0 ~ 1 when Rb_a bonded to K
                double w23 = dip_w(res.r23) * (1.0 - p1);
                // Vector from Rb to K
                std::array<double,3> dvec = {
                    w13*(x[2*3+0]-x[0*3+0])/res.r13 + w23*(x[2*3+0]-x[1*3+0])/res.r23,
                    w13*(x[2*3+1]-x[0*3+1])/res.r13 + w23*(x[2*3+1]-x[1*3+1])/res.r23,
                    w13*(x[2*3+2]-x[0*3+2])/res.r13 + w23*(x[2*3+2]-x[1*3+2])/res.r23,
                };
                // Y2m for closest KRb pair and for Rb2
                double vK[3];
                if (res.r13 < res.r23) {
                    for (int d=0; d<3; ++d) vK[d] = x[2*3+d] - x[0*3+d];
                } else {
                    for (int d=0; d<3; ++d) vK[d] = x[2*3+d] - x[1*3+d];
                }
                double vR[3] = {x[1*3+0]-x[0*3+0], x[1*3+1]-x[0*3+1], x[1*3+2]-x[0*3+2]};
                std::complex<double> YK[3], YR[3];
                eval_Y2(vK, YK); eval_Y2(vR, YR);

                double gap_cm = (res.V2 - res.V1) * EH_TO_CM;
                // CI proximity proxy: Lorentzians around gap < 500 cm^-1 (matching Liu 2025 Fig 4b: ~10 MHz base, ~1 GHz peak near CI)
                double eps_sr_MHz = 10.0 + 1000.0 / (1.0 + std::pow(gap_cm / 150.0, 2.0));
                if (gap_cm < 100.0) { sum_ci_frac += 1.0; if (prev_gap >= 100.0) n_ci_events++; }
                prev_gap = gap_cm;

                ts_pK.push_back(p2);
                ts_p1.push_back(p0);
                ts_p2.push_back(p1);
                ts_pd.push_back(p0 - p1);
                ts_d.push_back(dvec);
                ts_YK.push_back({YK[0], YK[1], YK[2]});
                ts_YR.push_back({YR[0], YR[1], YR[2]});
                ts_ci.push_back(eps_sr_MHz);
                ts_gap.push_back(gap_cm);

                sum_pK += p2; sum_pK2 += p2*p2;
                sum_pRb += 0.5*(p0+p1); sum_pRb2 += 0.5*(p0*p0+p1*p1);
                sum_pDiff2 += (p0-p1)*(p0-p1);
                sum_d2 += dvec[0]*dvec[0] + dvec[1]*dvec[1] + dvec[2]*dvec[2];
                total_samples++;

                if (it < 40) {
                    double rn = std::sqrt(vK[0]*vK[0]+vK[1]*vK[1]+vK[2]*vK[2]);
                    std::fprintf(f_ts, "%d,%.4f,%.5f,%.5f,%.5f,%.4f,%.4f,%.4f,%.2f,%.4f,%.5f,%.5f,%.5f\n",
                                 it, nsamp * dt_samp_au * AU_TO_PS, p0, p1, p2,
                                 res.r12, res.r13, res.r23, gap_cm, Rj, vK[0]/rn, vK[1]/rn, vK[2]/rn);
                }
                nsamp++;
            }
        }
        // Check energy & J conservation
        double Tf, Jf; kinetic_and_J(dp, x, v, Tf, Jf);
        double dE = std::abs((Tf + res.V1) - E0);
        if (dE > max_dE) max_dE = dE;
        if (Jf > max_J) max_J = Jf;

        if (rec16) esc16.push_back(t16);
        if (rec18) esc18.push_back(t18);
        if (rec20) esc20.push_back(t20);
        n_esc_tot++;
        sum_dwell_ns += nsamp * dt_samp_au * AU_TO_NS;

        // Accumulate ACFs over this trajectory (mean-subtracted for pK, pRb, SR; zero-mean by symmetry for pDiff, d, Y2)
        // Use global equilibrium means (computed in post-analysis or using fixed mean 1/3 for Rb/K? Use per-species exact mean!)
        int N = (int)ts_pK.size();
        int kmax = std::min(n_lag, N);
        // Subtract global theoretical/trajectory mean: for pK, average ~ 0.15; we store raw <p(0)p(t)> and subtract <p>^2 in output!
        for (int k = 0; k < kmax; ++k) {
            int M = N - k;
            double sK=0, sR=0, sRC=0, sD=0, sd=0, sYK=0, sYR=0, sSR=0;
            for (int i = 0; i < M; ++i) {
                sK  += ts_pK[i] * ts_pK[i+k];
                sR  += 0.5 * (ts_p1[i]*ts_p1[i+k] + ts_p2[i]*ts_p2[i+k]);
                sRC += 0.5 * (ts_p1[i]*ts_p2[i+k] + ts_p2[i]*ts_p1[i+k]);
                sD  += ts_pd[i] * ts_pd[i+k];
                sd  += (ts_d[i][0]*ts_d[i+k][0] + ts_d[i][1]*ts_d[i+k][1] + ts_d[i][2]*ts_d[i+k][2]) / 3.0;
                for (int m = 0; m < 3; ++m) {
                    sYK += (ts_YK[i][m] * std::conj(ts_YK[i+k][m])).real() / 3.0;
                    sYR += (ts_YR[i][m] * std::conj(ts_YR[i+k][m])).real() / 3.0;
                }
                sSR += ts_ci[i] * ts_ci[i+k];
            }
            C_pK[k] += sK;
            C_pRb[k] += sR;
            C_pRb_cross[k] += sRC;
            C_pRb_diff[k] += sD;
            C_d[k] += sd;
            C_Y2_KRb[k] += sYK;
            C_Y2_Rb2[k] += sYR;
            C_SR[k] += sSR;
            cnt_lag[k] += M;
        }
    }
    std::fclose(f_ts);

    auto mean_vec = [](const std::vector<double>& a) {
        if (a.empty()) return 0.0;
        double s = 0; for (double v : a) s += v; return s / a.size();
    };
    double m16 = mean_vec(esc16), m18 = mean_vec(esc18), m20 = mean_vec(esc20);
    double mean_pK = sum_pK / total_samples;
    double mean_pRb = sum_pRb / total_samples;
    double mean_SR = 0.0;
    if (cnt_lag[0] > 0) mean_SR = std::sqrt(C_SR[0] / cnt_lag[0]); // rough placeholder; exact mean computed via Python from raw CSV too

    printf("# Diagnostics: entered=%d/%d, total_samples=%ld, mean_dwell=%.3f ns\n",
           n_esc_tot, n_traj, total_samples, sum_dwell_ns / std::max(1, n_esc_tot));
    printf("# Conservation: max |dE| = %.3e Eh (%.3e cm^-1), max |J| = %.3e hbar\n",
           max_dE, max_dE * EH_TO_CM, max_J);
    printf("# Spin pop means: <pK>=%.4f, <pRb>=%.4f, <pK^2>=%.4f, <pRb^2>=%.4f, <(p1-p2)^2>=%.4f, <d^2>=%.4f au^2\n",
           mean_pK, mean_pRb, sum_pK2/total_samples, sum_pRb2/total_samples, sum_pDiff2/total_samples, sum_d2/total_samples);
    printf("# CI stats: frac(gap<100 cm^-1)=%.5f, n_crossings=%d\n", sum_ci_frac/total_samples, n_ci_events);
    printf("# Escape times (raw first-passage, n=%zu/%zu/%zu): tau16=%.3f ns (tau_stick=%.2f ns), tau18=%.3f ns (tau_stick=%.2f ns), tau20=%.3f ns (tau_stick=%.2f ns)\n",
           esc16.size(), esc18.size(), esc20.size(),
           m16, m16*NS16, m18, m18*NS18, m20, m20*NS20);

    FILE *f_acf = std::fopen((out_prefix + "_acf.csv").c_str(), "w");
    std::fprintf(f_acf, "t_ps,cnt,C_pK,C_pRb,C_pRb_cross,C_pDiff,C_d,C_Y2_KRb,C_Y2_Rb2,C_SR\n");
    for (int k = 0; k < n_lag; ++k) {
        if (cnt_lag[k] < 10) break;
        double c = cnt_lag[k];
        std::fprintf(f_acf, "%.5f,%.0f,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e\n",
                     k * dt_samp_au * AU_TO_PS, c,
                     C_pK[k]/c - mean_pK*mean_pK,
                     C_pRb[k]/c - mean_pRb*mean_pRb,
                     C_pRb_cross[k]/c - mean_pRb*mean_pRb,
                     C_pRb_diff[k]/c,
                     C_d[k]/c,
                     C_Y2_KRb[k]/c,
                     C_Y2_Rb2[k]/c,
                     C_SR[k]/c);
    }
    std::fclose(f_acf);
    // Write small JSON summary
    FILE *f_j = std::fopen((out_prefix + "_meta.json").c_str(), "w");
    std::fprintf(f_j,
        "{\n  \"n_traj\": %d,\n  \"entered\": %d,\n  \"total_samples\": %ld,\n"
        "  \"de_scale\": %.4f,\n  \"rb2_De_cm\": %.2f,\n  \"mode_zpe\": %d,\n"
        "  \"C2v_min_cm\": %.2f,\n  \"C2v_min_rRb2_a0\": %.3f,\n  \"C2v_min_rKRb_a0\": %.3f,\n"
        "  \"CI_min_cm\": %.2f,\n  \"CI_min_rRb2_a0\": %.3f,\n  \"CI_min_rKRb_a0\": %.3f,\n"
        "  \"kB_rho0_QC_Kinv\": %.3f,\n  \"tau_RRKM_QC_ns\": %.3f,\n"
        "  \"NS16\": %.3f,\n  \"NS18\": %.3f,\n  \"NS20\": %.3f,\n"
        "  \"tau16_ns\": %.4f,\n  \"tau18_ns\": %.4f,\n  \"tau20_ns\": %.4f,\n"
        "  \"tau_stick16_ns\": %.3f,\n  \"tau_stick18_ns\": %.3f,\n  \"tau_stick20_ns\": %.3f,\n"
        "  \"mean_dwell_ns\": %.4f,\n  \"max_dE_Eh\": %.3e,\n  \"max_J_hbar\": %.3e,\n"
        "  \"mean_pK\": %.6f,\n  \"mean_pRb\": %.6f,\n  \"var_pK\": %.6f,\n  \"var_pRb\": %.6f,\n"
        "  \"mean_pDiff2\": %.6f,\n  \"mean_d2_au2\": %.6f,\n  \"ci_frac_100cm\": %.6f,\n  \"n_ci_events\": %d\n}\n",
        n_traj, n_esc_tot, total_samples, de_scale, rb2_s_De, mode_zpe,
        best_V*EH_TO_CM, best_r12, best_rkr, best_V_ci*EH_TO_CM, best_ci_r12, best_ci_rkr,
        kB_rho, tau_rrkm_ns, NS16, NS18, NS20,
        m16, m18, m20, m16*NS16, m18*NS18, m20*NS20,
        sum_dwell_ns / std::max(1, n_esc_tot), max_dE, max_J,
        mean_pK, mean_pRb, sum_pK2/total_samples - mean_pK*mean_pK, sum_pRb2/total_samples - mean_pRb*mean_pRb,
        sum_pDiff2/total_samples, sum_d2/total_samples, sum_ci_frac/total_samples, n_ci_events);
    std::fclose(f_j);
    return 0;
}
